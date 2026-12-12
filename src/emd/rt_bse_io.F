!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Input/output from the propagation via RT-BSE method.
!> \author Stepan Marek (08.24)
! **************************************************************************************************

MODULE rt_bse_io
   USE cp_cfm_types,                    ONLY: cp_cfm_to_fm,&
                                              cp_cfm_type,&
                                              cp_fm_to_cfm
   USE cp_control_types,                ONLY: dft_control_type,&
                                              efield_type
   USE cp_files,                        ONLY: close_file,&
                                              file_exists,&
                                              open_file
   USE cp_fm_basic_linalg,              ONLY: cp_fm_trace
   USE cp_fm_types,                     ONLY: cp_fm_read_unformatted,&
                                              cp_fm_type,&
                                              cp_fm_write_formatted,&
                                              cp_fm_write_unformatted
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_type,&
                                              cp_to_string
   USE cp_output_handling,              ONLY: cp_p_file,&
                                              cp_print_key_finished_output,&
                                              cp_print_key_generate_filename,&
                                              cp_print_key_should_output,&
                                              cp_print_key_unit_nr,&
                                              cp_printkey_is_on,&
                                              low_print_level,&
                                              medium_print_level
   USE force_env_types,                 ONLY: force_env_type
   USE input_constants,                 ONLY: &
        do_bch, do_exact, evGW0, restart_guess, rtp_bse_ham_gw, rtp_bse_ham_ks, &
        rtp_bse_ham_ks_free, rtp_bse_screening_alpha, use_rt_restart
   USE input_section_types,             ONLY: section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: default_path_length,&
                                              dp,&
                                              int_8
   USE machine,                         ONLY: m_mov,&
                                              m_unlink,&
                                              m_walltime
   USE physcon,                         ONLY: evolt,&
                                              femtoseconds
   USE qs_environment_types,            ONLY: get_qs_env
   USE rt_bse_types,                    ONLY: multiply_cfm_fm,&
                                              multiply_fm_cfm,&
                                              reference_eigenvalues,&
                                              rtbse_env_type,&
                                              rtbse_restart_marker_type
   USE rt_propagation_output,           ONLY: print_moments,&
                                              print_rt_file,&
                                              rt_file_comp_real
   USE scf_control_types,               ONLY: scf_control_type
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'rt_bse_io'

   ! bump when the header, the record layout or the meaning of any stored record changes
   INTEGER, PARAMETER, PRIVATE :: restart_trace_version = 3
   ! bump when the layout of the restart marker <base>.info changes
   INTEGER, PARAMETER, PRIVATE :: restart_marker_version = 1
   ! read_restart_marker's stat: read, no marker, the one-integer .info of an older binary, unreadable
   INTEGER, PARAMETER, PRIVATE :: marker_read = 0, marker_none = 1, marker_one_integer = 2, &
                                  marker_unreadable = 3
   ! the files of a restart set per spin, the first index of the marker's file_size
   CHARACTER(LEN=2), DIMENSION(3), PARAMETER, PRIVATE :: restart_parts = ["RE", "IM", "C "]
   ! a restart write warns once when it takes longer than this floor [s] and than this share of the
   ! RK4 time since the previous write, from which on a larger EACH saves noticeable wall time;
   ! the floor keeps millisecond writes of small systems quiet
   REAL(KIND=dp), PARAMETER, PRIVATE :: restart_slow_share = 0.1_dp, restart_slow_floor = 1.0_dp
   ! a continuation's dipole shift [at.u.] above which it warns: a reconverged SCF moves the ground-state
   ! dipole by about 1e-8, a changed moments reference point, geometry or basis by far more
   REAL(KIND=dp), PARAMETER, PRIVATE :: restart_shift_floor = 1.0e-6_dp
   ! the remedy of an RT_RESTART abort that keeps the run being continued
   CHARACTER(LEN=*), PARAMETER, PRIVATE :: restore_set_text = "restore your own copy of a complete restart set "// &
                                           "of the run being continued: the _RE and _IM files of its step, the "// &
                                           "_C files stamped with the step of the first set that run wrote, and "// &
                                           "the .info and .trace written with them"

   #:include "rt_bse_macros.fypp"

   PUBLIC :: output_moments, &
             output_field, &
             read_field, &
             output_mos_contravariant, &
             output_mos_covariant, &
             output_restart, &
             read_restart, &
             output_restart_linearized, &
             check_restart_files_before_scf, &
             read_restart_info, &
             trim_restart_marker, &
             read_restart_trace, &
             initialize_restart_moments_shift, &
             read_restart_density, &
             read_restart_C, &
             check_restart_eps_consistency, &
             restart_step_count, &
             print_etrs_info_header, &
             print_etrs_info, &
             print_timestep_info, &
             print_rk4_timestep_info, &
             print_rtbse_header_info

! **************************************************************************************************
!> \brief The RESTART.trace header and the kernel and frame records after the active eigenvalues,
!>        as write_restart_trace writes them; zero for the records the reader did not reach
! **************************************************************************************************
   TYPE restart_trace_header_type
      ! format version, spin count, active-MO count, AO count
      INTEGER                                            :: version = 0, n_spin = 0, mo_active = 0, &
                                                            n_ao = 0
      ! time step [a.u.], delta-kick direction and scale
      REAL(KIND=dp)                                      :: time_step = 0.0_dp
      REAL(KIND=dp), DIMENSION(3)                        :: kick_dir = 0.0_dp
      REAL(KIND=dp)                                      :: kick_scale = 0.0_dp
      ! active eigenvalues per spin in the record after the header
      INTEGER                                            :: n_eps = 0
      ! KERNEL header, ENERGIES and SCREENING, KERNEL%ALPHA, 1 under TDA
      INTEGER, DIMENSION(3)                              :: kernel = 0
      REAL(KIND=dp)                                      :: alpha = 0.0_dp
      INTEGER                                            :: tda = 0
      ! 1 when the delta kick was applied, number of applied-field records
      INTEGER                                            :: kick = 0, n_fields = 0
   END TYPE restart_trace_header_type

CONTAINS

! **************************************************************************************************
!> \brief Writes the header and basic info to the standard output
!> \param rtbse_env Entry point - rtbse environment
! **************************************************************************************************
   SUBROUTINE print_rtbse_header_info(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      TYPE(cp_logger_type), POINTER                      :: logger

      logger => cp_get_default_logger()

      IF (rtbse_env%unit_nr > 0) THEN
         WRITE (rtbse_env%unit_nr, *) ''
         WRITE (rtbse_env%unit_nr, '(A)') ' /-----------------------------------------------'// &
            '------------------------------\'
         WRITE (rtbse_env%unit_nr, '(A)') ' |                                               '// &
            '                              |'
         WRITE (rtbse_env%unit_nr, '(A)') ' |                    Real Time Bethe-Salpeter Propagation'// &
            '                     |'
         WRITE (rtbse_env%unit_nr, '(A)') ' |                                               '// &
            '                              |'
         WRITE (rtbse_env%unit_nr, '(A)') ' \-----------------------------------------------'// &
            '------------------------------/'
         WRITE (rtbse_env%unit_nr, *) ''

         ! Methods used
         WRITE (rtbse_env%unit_nr, '(A19)', advance="no") ' Exponential method'
         SELECT CASE (rtbse_env%mat_exp_method)
         CASE (do_bch)
            WRITE (rtbse_env%unit_nr, '(A61)') 'BCH'
         CASE (do_exact)
            WRITE (rtbse_env%unit_nr, '(A61)') 'EXACT'
         END SELECT

         WRITE (rtbse_env%unit_nr, '(A22)', advance="no") ' Reference Hamiltonian'
         SELECT CASE (rtbse_env%ham_reference_type)
         CASE (rtp_bse_ham_gw)
            IF (rtbse_env%bs_env%gw_flavour == evGW0) THEN
               WRITE (rtbse_env%unit_nr, '(A58)') 'evGW0'
            ELSE
               WRITE (rtbse_env%unit_nr, '(A58)') 'G0W0'
            END IF
         CASE (rtp_bse_ham_ks)
            WRITE (rtbse_env%unit_nr, '(A58)') 'Kohn-Sham'
         CASE (rtp_bse_ham_ks_free)
            WRITE (rtbse_env%unit_nr, '(A58)') 'Kohn-Sham Free'
         CASE DEFAULT
            CPABORT("Unknown reference Hamiltonian type descriptor in RTBSE!")
         END SELECT

         WRITE (rtbse_env%unit_nr, '(A18,L62)') ' Apply delta pulse', &
            rtbse_env%dft_control%rtp_control%apply_delta_pulse

         WRITE (rtbse_env%unit_nr, '(A)') ''
      END IF

   END SUBROUTINE print_rtbse_header_info

! **************************************************************************************************
!> \brief Writes the update after single etrs iteration - only for log level > medium
!> \param rtbse_env Entry point - rtbse environment
!> \param step Index of the ETRS iteration
!> \param metric Convergence metric of the iteration
! **************************************************************************************************
   SUBROUTINE print_etrs_info(rtbse_env, step, metric)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      INTEGER                                            :: step
      REAL(KIND=dp)                                      :: metric

      TYPE(cp_logger_type), POINTER                      :: logger

      logger => cp_get_default_logger()

      IF (logger%iter_info%print_level > medium_print_level .AND. rtbse_env%unit_nr > 0) THEN
         WRITE (rtbse_env%unit_nr, '(A7,I5, E20.8E3)') ' RTBSE|', step, metric
      END IF

   END SUBROUTINE print_etrs_info
! **************************************************************************************************
!> \brief Writes the header for the etrs iteration updates - only for log level > medium
!> \param rtbse_env Entry point - rtbse environment
! **************************************************************************************************
   SUBROUTINE print_etrs_info_header(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      TYPE(cp_logger_type), POINTER                      :: logger

      logger => cp_get_default_logger()

      IF (logger%iter_info%print_level > medium_print_level .AND. rtbse_env%unit_nr > 0) THEN
         WRITE (rtbse_env%unit_nr, '(A13, A20)') ' RTBSE| Iter.', 'Convergence'
      END IF

   END SUBROUTINE print_etrs_info_header
! **************************************************************************************************
!> \brief Writes the summary line of a completed ETRS timestep of the full RT-BSE
!> \param rtbse_env Entry point - rtbse environment
!> \param step Index of the completed timestep
!> \param electron_num_re Real part of the electron number; the first entry is printed
!> \param convergence Convergence metric reached by the ETRS iteration
!> \param etrs_num Number of ETRS iterations used in this timestep
! **************************************************************************************************
   SUBROUTINE print_timestep_info(rtbse_env, step, electron_num_re, convergence, etrs_num)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      INTEGER                                            :: step
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: electron_num_re
      REAL(KIND=dp)                                      :: convergence
      INTEGER                                            :: etrs_num

      TYPE(cp_logger_type), POINTER                      :: logger

      logger => cp_get_default_logger()

      IF (logger%iter_info%print_level > low_print_level .AND. rtbse_env%unit_nr > 0) THEN
         WRITE (rtbse_env%unit_nr, '(A23,A20,A20,A17)') " RTBSE| Simulation step", "Convergence", &
            "Electron number", "ETRS Iterations"
         WRITE (rtbse_env%unit_nr, '(A7,I16,E20.8E3,E20.8E3,I17)') ' RTBSE|', step, convergence, &
            electron_num_re(1), etrs_num
      END IF

   END SUBROUTINE print_timestep_info
! **************************************************************************************************
!> \brief Writes the summary line of a completed RK4 timestep of the linearized RT-BSE; at step 0
!>        the runtime estimate and the column header precede it
!> \param rtbse_env Entry point - rtbse environment
!> \param step Index of the completed timestep
!> \param electron_num_re Real part of the electron number, one entry per spin channel
!> \param step_walltime Wall time of this timestep, in seconds
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE print_rk4_timestep_info(rtbse_env, step, electron_num_re, step_walltime)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      INTEGER, INTENT(IN)                                :: step
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: electron_num_re
      REAL(KIND=dp), INTENT(IN)                          :: step_walltime

      CHARACTER(LEN=*), PARAMETER :: routineN = 'print_rk4_timestep_info'

      INTEGER                                            :: handle
      TYPE(cp_logger_type), POINTER                      :: logger

      CALL timeset(routineN, handle)
      logger => cp_get_default_logger()

      IF (logger%iter_info%print_level > low_print_level .AND. rtbse_env%unit_nr > 0) THEN
         ! one electron-number column per spin channel (1 = closed shell, 2 = open shell alpha/beta)
         IF (step == 0) THEN
            WRITE (rtbse_env%unit_nr, '(A45,T70,F11.3)') &
               " RTBSE| Estimated runtime for propagation [s]", &
               step_walltime*REAL(rtbse_env%sim_nsteps, dp)
            WRITE (rtbse_env%unit_nr, '(A)') &
               " RTBSE|"
            IF (SIZE(electron_num_re) == 1) THEN
               WRITE (rtbse_env%unit_nr, '(A23,T27,A13,T66,A15)') &
                  " RTBSE| Simulation step", "Step time [s]", "Electron number"
            ELSE
               ! T counts bytes, and α and β take two bytes each but one column
               WRITE (rtbse_env%unit_nr, '(A23,T27,A13,T47,A15,T68,A15)') &
                  " RTBSE| Simulation step", "Step time [s]", "El. number (α)", "El. number (β)"
            END IF
         END IF
         IF (SIZE(electron_num_re) == 1) THEN
            WRITE (rtbse_env%unit_nr, '(A7,I16,T30,F10.3,T69,E12.3E3)') &
               ' RTBSE|', step, step_walltime, electron_num_re(1)
         ELSE
            WRITE (rtbse_env%unit_nr, '(A7,I16,T30,F10.3,T49,E12.3E3,T69,E12.3E3)') &
               ' RTBSE|', step, step_walltime, electron_num_re(1), electron_num_re(2)
         END IF
      END IF

      CALL timestop(handle)
   END SUBROUTINE print_rk4_timestep_info

! **************************************************************************************************
!> \brief Outputs the matrix in MO basis for matrix coefficients corresponding to contravariant
!>        operator, i.e. density matrix
!> \param rtbse_env Entry point - rtbse environment
!> \param rho Density matrix, in the AO basis (full RT-BSE) or the active-MO basis (linearized)
!> \param print_key_section Print key section of the output files
! **************************************************************************************************
   SUBROUTINE output_mos_contravariant(rtbse_env, rho, print_key_section)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      TYPE(cp_cfm_type), DIMENSION(:), POINTER           :: rho
      TYPE(section_vals_type), POINTER                   :: print_key_section

      CHARACTER(LEN=14), DIMENSION(4)                    :: file_labels
      INTEGER                                            :: j, rho_unit_im, rho_unit_re
      TYPE(cp_logger_type), POINTER                      :: logger

      file_labels(1) = "_SPIN_A_RE.dat"
      file_labels(2) = "_SPIN_A_IM.dat"
      file_labels(3) = "_SPIN_B_RE.dat"
      file_labels(4) = "_SPIN_B_IM.dat"
      logger => cp_get_default_logger()

      ! Steps:
      !   1. Linearized: write the active-MO ρ as it is
      !   2. Full RT-BSE: transform ρ to the MO basis and write it per spin

      ! 1. Linearized: write the active-MO ρ as it is
      ! In the linearized RT-BSE active-MO path, rho is already in the MO basis
      ! restricted to the active window (sized mo_active x mo_active).  Dump it
      ! directly without the AO-side C^T S * rho * S C transformation.
      IF (rtbse_env%linearized) THEN
         DO j = 1, rtbse_env%n_spin
            rho_unit_re = cp_print_key_unit_nr(logger, print_key_section, extension=file_labels(2*j - 1))
            rho_unit_im = cp_print_key_unit_nr(logger, print_key_section, extension=file_labels(2*j))
            CALL cp_cfm_to_fm(rho(j), rtbse_env%real_workspace_mo(1), rtbse_env%real_workspace_mo(2))
            CALL cp_fm_write_formatted(rtbse_env%real_workspace_mo(1), rho_unit_re)
            CALL cp_fm_write_formatted(rtbse_env%real_workspace_mo(2), rho_unit_im)
            CALL cp_print_key_finished_output(rho_unit_re, logger, print_key_section)
            CALL cp_print_key_finished_output(rho_unit_im, logger, print_key_section)
         END DO
         RETURN
      END IF
      ! 2. Full RT-BSE: transform ρ to the MO basis and write it per spin
      ! Start by multiplying the current density by MOS
      DO j = 1, rtbse_env%n_spin
         rho_unit_re = cp_print_key_unit_nr(logger, print_key_section, extension=file_labels(2*j - 1))
         rho_unit_im = cp_print_key_unit_nr(logger, print_key_section, extension=file_labels(2*j))
         ! Transform the density matrix into molecular orbitals basis and print it out
         ! S * rho
         CALL multiply_fm_cfm("N", "N", rtbse_env%n_ao, rtbse_env%n_ao, rtbse_env%n_ao, &
                              1.0_dp, rtbse_env%S_fm, rho(j), &
                              0.0_dp, rtbse_env%rho_workspace(1))
         ! C^T * S * rho
         CALL multiply_fm_cfm("T", "N", rtbse_env%n_ao, rtbse_env%n_ao, rtbse_env%n_ao, &
                              1.0_dp, rtbse_env%bs_env%fm_mo_coeff_Gamma(j), rtbse_env%rho_workspace(1), &
                              0.0_dp, rtbse_env%rho_workspace(2))
         ! C^T * S * rho * S
         CALL multiply_cfm_fm("N", "N", rtbse_env%n_ao, rtbse_env%n_ao, rtbse_env%n_ao, &
                              1.0_dp, rtbse_env%rho_workspace(2), rtbse_env%S_fm, &
                              0.0_dp, rtbse_env%rho_workspace(1))
         ! C^T * S * rho * S * C
         CALL multiply_cfm_fm("N", "N", rtbse_env%n_ao, rtbse_env%n_ao, rtbse_env%n_ao, &
                              1.0_dp, rtbse_env%rho_workspace(1), rtbse_env%bs_env%fm_mo_coeff_Gamma(j), &
                              0.0_dp, rtbse_env%rho_workspace(2))
         ! Print real and imaginary parts separately
         CALL cp_cfm_to_fm(rtbse_env%rho_workspace(2), &
                           rtbse_env%real_workspace(1), rtbse_env%real_workspace(2))
         CALL cp_fm_write_formatted(rtbse_env%real_workspace(1), rho_unit_re)
         CALL cp_fm_write_formatted(rtbse_env%real_workspace(2), rho_unit_im)
         CALL cp_print_key_finished_output(rho_unit_re, logger, print_key_section)
         CALL cp_print_key_finished_output(rho_unit_im, logger, print_key_section)
      END DO
   END SUBROUTINE output_mos_contravariant
! **************************************************************************************************
!> \brief Outputs the matrix in MO basis for matrix components corresponding to covariant representation,
!>        i.e. the Hamiltonian matrix
!> \param rtbse_env Entry point - rtbse environment
!> \param ham Operator in the AO basis, covariant representation (e.g. the COHSEX self-energy)
!> \param print_key_section Print key section of the output files
! **************************************************************************************************
   SUBROUTINE output_mos_covariant(rtbse_env, ham, print_key_section)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      TYPE(cp_cfm_type), DIMENSION(:), POINTER           :: ham
      TYPE(section_vals_type), POINTER                   :: print_key_section

      CHARACTER(LEN=21), DIMENSION(4)                    :: file_labels
      INTEGER                                            :: j, rho_unit_im, rho_unit_re
      TYPE(cp_logger_type), POINTER                      :: logger

      file_labels(1) = "_SPIN_A_RE.dat"
      file_labels(2) = "_SPIN_A_IM.dat"
      file_labels(3) = "_SPIN_B_RE.dat"
      file_labels(4) = "_SPIN_B_IM.dat"
      logger => cp_get_default_logger()
      DO j = 1, rtbse_env%n_spin
         rho_unit_re = cp_print_key_unit_nr(logger, print_key_section, extension=file_labels(2*j - 1))
         rho_unit_im = cp_print_key_unit_nr(logger, print_key_section, extension=file_labels(2*j))
         ! C^T * cohsex
         CALL multiply_fm_cfm("T", "N", rtbse_env%n_ao, rtbse_env%n_ao, rtbse_env%n_ao, &
                              1.0_dp, rtbse_env%bs_env%fm_mo_coeff_Gamma(j), ham(j), &
                              0.0_dp, rtbse_env%rho_workspace(1))
         ! C^T * cohsex * C
         CALL multiply_cfm_fm("N", "N", rtbse_env%n_ao, rtbse_env%n_ao, rtbse_env%n_ao, &
                              1.0_dp, rtbse_env%rho_workspace(1), rtbse_env%bs_env%fm_mo_coeff_Gamma(j), &
                              0.0_dp, rtbse_env%rho_workspace(2))
         ! Print real and imaginary parts separately
         CALL cp_cfm_to_fm(rtbse_env%rho_workspace(2), &
                           rtbse_env%real_workspace(1), rtbse_env%real_workspace(2))
         CALL cp_fm_write_formatted(rtbse_env%real_workspace(1), rho_unit_re)
         CALL cp_fm_write_formatted(rtbse_env%real_workspace(2), rho_unit_im)
         CALL cp_print_key_finished_output(rho_unit_re, logger, print_key_section)
         CALL cp_print_key_finished_output(rho_unit_im, logger, print_key_section)
      END DO
   END SUBROUTINE output_mos_covariant
! **************************************************************************************************
!> \brief Prints the current field components into a file provided by input
!> \param rtbse_env Entry point - rtbse environment
!> \param append_opt .FALSE. writes the column header before the record; absent or .TRUE. appends
!>        the record alone
! **************************************************************************************************
   SUBROUTINE output_field(rtbse_env, append_opt)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      LOGICAL, OPTIONAL                                  :: append_opt

      INTEGER                                            :: field_unit, i, n
      LOGICAL                                            :: append
      TYPE(cp_logger_type), POINTER                      :: logger

      ! Figure out whether we are appending or not, true by default
      append = .TRUE.
      IF (PRESENT(append_opt)) append = append_opt

      ! First, write the current field to memory
      ! Need the absolute index
      n = rtbse_env%sim_step - rtbse_env%sim_start_orig + 1
      DO i = 1, 3
         rtbse_env%field_trace(i, n) = CMPLX(rtbse_env%field(i), 0.0, KIND=dp)
      END DO
      rtbse_env%time_trace(n) = rtbse_env%sim_time

      ! Now, continue to file output
      ! Get logger
      logger => cp_get_default_logger()
      ! Get file descriptor
      field_unit = cp_print_key_unit_nr(logger, rtbse_env%field_section, extension=".dat")
      IF (append) THEN
         CALL print_rt_file(field_unit, xvals=rtbse_env%time_trace(n:n), &
                            yvals=rtbse_env%field_trace(:, n:n), &
                            xscale_opt=femtoseconds, comp_opt=rt_file_comp_real)
      ELSE
         CALL print_rt_file(field_unit, [ &
                            "#          Time [fs]", &
                            "     field x [at.u.]", &
                            "     field y [at.u.]", &
                            "     field z [at.u.]"], &
                            rtbse_env%time_trace(n:n), rtbse_env%field_trace(:, n:n), &
                            xscale_opt=femtoseconds, comp_opt=rt_file_comp_real)
      END IF
      CALL cp_print_key_finished_output(field_unit, logger, rtbse_env%field_section)

   END SUBROUTINE output_field
! **************************************************************************************************
!> \brief Reads the field from the files provided by input - useful for the continuation run
!> \param rtbse_env Entry point - rtbse environment
! **************************************************************************************************
   SUBROUTINE read_field(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      CHARACTER(LEN=default_path_length)                 :: save_name
      INTEGER                                            :: field_unit, k, n
      REAL(KIND=dp), DIMENSION(3)                        :: real_field
      TYPE(cp_logger_type), POINTER                      :: logger

      ! Get logger
      logger => cp_get_default_logger()
      ! Get file name
      save_name = cp_print_key_generate_filename(logger, rtbse_env%field_section, extension=".dat", my_local=.FALSE.)
      IF (file_exists(save_name)) THEN
         CALL open_file(save_name, file_status="OLD", file_form="FORMATTED", file_action="READ", &
                        unit_number=field_unit)
         ! Skip the first line - it contains headers
         READ (field_unit, '()')
         DO k = rtbse_env%sim_start_orig, rtbse_env%sim_start
            n = k - rtbse_env%sim_start_orig + 1
            READ (field_unit, '(E20.8E3,E20.8E3,E20.8E3,E20.8E3)') rtbse_env%time_trace(n), &
               real_field(1), real_field(2), real_field(3)
            rtbse_env%field_trace(:, n) = CMPLX(real_field(:), 0.0, KIND=dp)
            ! Set the time units back to atomic units
            rtbse_env%time_trace(n) = rtbse_env%time_trace(n)/femtoseconds
         END DO
         CALL close_file(field_unit)
      ELSE IF (.NOT. rtbse_env%dft_control%rtp_control%apply_delta_pulse .AND. &
               rtbse_env%dft_control%rtp_control%initial_wfn == use_rt_restart) THEN
         CPWARN("Restart without RT field file - unknown field trace set to zero.")
      END IF
   END SUBROUTINE read_field

! **************************************************************************************************
!> \brief Outputs the expectation value of moments from a given density matrix
!> \param rtbse_env Entry point - rtbse environment
!> \param rho Density matrix, in the AO basis (full RT-BSE) or the active-MO basis (linearized)
!> \note  Moments matrix is provided by the rtbse_env, uses real_workspace(2), or real_workspace_mo(2)
!>        in the linearized propagation; a linearized continuation adds restart_moments_shift to the
!>        real part, see initialize_restart_moments_shift
! **************************************************************************************************
   SUBROUTINE output_moments(rtbse_env, rho)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      TYPE(cp_cfm_type), DIMENSION(:), POINTER           :: rho

      INTEGER                                            :: i, j, n
      REAL(KIND=dp), DIMENSION(3)                        :: moments_re
      TYPE(cp_fm_type), DIMENSION(:), POINTER            :: ws

      n = rtbse_env%sim_step - rtbse_env%sim_start_orig + 1

      ! In linearized RT-BSE rho and moments are MO-active sized; otherwise AO sized.
      IF (rtbse_env%linearized) THEN
         ws => rtbse_env%real_workspace_mo
      ELSE
         ws => rtbse_env%real_workspace
      END IF

      DO j = 1, rtbse_env%n_spin
         ! Tr(D ρ) = sum_mn D_mn ρ_mn as cp_fm_trace forms it: the moment matrix D is symmetric
         CALL cp_cfm_to_fm(msource=rho(j), mtargetr=ws(2))
         DO i = 1, 3
            CALL cp_fm_trace(rtbse_env%moments(i, j), ws(2), moments_re(i))
            ! Scale by spin degeneracy and electron charge
            moments_re(i) = -moments_re(i)*rtbse_env%spin_degeneracy
            ! the FT subtracts the trace's first record, the first run's ground-state dipole; a linearized
            ! continuation measures around its own ρ^0, and the shift puts it back on that dipole
            IF (rtbse_env%linearized .AND. rtbse_env%restart_extracted) THEN
               moments_re(i) = moments_re(i) + rtbse_env%restart_moments_shift(j, i)
            END IF
            rtbse_env%moments_trace(j, i, n) = CMPLX(moments_re(i), 0.0, KIND=dp)
         END DO
         ! Same for the imaginary part, which takes no shift: the ground-state dipole is real
         CALL cp_cfm_to_fm(msource=rho(j), mtargeti=ws(2))
         DO i = 1, 3
            CALL cp_fm_trace(rtbse_env%moments(i, j), ws(2), moments_re(i))
            ! Scale by spin degeneracy and electron charge
            moments_re(i) = -moments_re(i)*rtbse_env%spin_degeneracy
            rtbse_env%moments_trace(j, i, n) = rtbse_env%moments_trace(j, i, n) + CMPLX(0.0, moments_re(i), KIND=dp)
         END DO
      END DO
      ! Output to the file
      CALL print_moments(rtbse_env%moments_section, rtbse_env%unit_nr, rtbse_env%moments_trace(:, :, n), &
                         rtbse_env%sim_time, .TRUE., append_opt=(rtbse_env%sim_step /= rtbse_env%sim_start_orig))
   END SUBROUTINE output_moments

! **************************************************************************************************
!> \brief Sets and prints the shift a linearized RT-BSE continuation adds to its moments, so that they keep the
!>        first run's ground-state dipole: shift_ji = Re μ_ji(t = 0) - μ^0_ji, μ^0_ji = -g sum_mn D^i_j,mn Re ρ^0_j,mn,
!>        j the spin, i the direction, g = spin_degeneracy, D^i_j = moments(i, j) the PRINT%MOMENTS dipole matrix
!> \param rtbse_env Entry point - rtbse environment, with the trace read and rho still this run's ρ^0
!> \note  μ_ji(t = 0), the trace's first record, is the first run's dipole before its kick or field acts;
!>        ρ^0_j,mn = f_m δ_mn over the active MOs in either run, but D^i_j is in this run's MOs, so μ^0_ji can
!>        differ from μ_ji(t = 0); the shift takes that difference out; it warns above restart_shift_floor
! **************************************************************************************************
   SUBROUTINE initialize_restart_moments_shift(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'initialize_restart_moments_shift'
      CHARACTER(LEN=1), DIMENSION(2), PARAMETER          :: spin_letters = ["A", "B"]

      INTEGER                                            :: handle, i, j
      REAL(KIND=dp)                                      :: moment_rho0

      CALL timeset(routineN, handle)
      DO j = 1, rtbse_env%n_spin
         ! shift_ji = Re μ_ji(t = 0) + g sum_mn D^i_j,mn Re ρ^0_j,mn, formed with output_moments' calls so that
         ! it is exactly 0 when this run's SCF repeats the first run's
         CALL cp_cfm_to_fm(msource=rtbse_env%rho(j), mtargetr=rtbse_env%real_workspace_mo(2))
         DO i = 1, 3
            CALL cp_fm_trace(rtbse_env%moments(i, j), rtbse_env%real_workspace_mo(2), moment_rho0)
            rtbse_env%restart_moments_shift(j, i) = REAL(rtbse_env%moments_trace(j, i, 1), dp) + &
                                                    moment_rho0*rtbse_env%spin_degeneracy
         END DO
      END DO
      ! printed, since the shift absorbs a changed PRINT%MOMENTS reference point or geometry and the moments then do
      ! not show it; spins A and B as in the MOMENTS files
      IF (rtbse_env%unit_nr > 0) THEN
         WRITE (rtbse_env%unit_nr, '(A)') " RTBSE| Restart: shift added to the dipole moments [at.u.]"
         WRITE (rtbse_env%unit_nr, '(A)') &
            " RTBSE|   (the first run's dipole at t = 0 minus this run's ground-state dipole)"
         WRITE (rtbse_env%unit_nr, '(A,T13,A,T38,A,T59,A,T80,A)') " RTBSE|", "spin", "x", "y", "z"
         DO j = 1, rtbse_env%n_spin
            WRITE (rtbse_env%unit_nr, '(A,T16,A1,T18,3ES21.4)') " RTBSE|", spin_letters(j), &
               rtbse_env%restart_moments_shift(j, :)
         END DO
      END IF
      IF (MAXVAL(ABS(rtbse_env%restart_moments_shift)) > restart_shift_floor) THEN
         CALL cp_warn(__LOCATION__, &
                      "RT_RESTART: this run's ground-state dipole differs from the first run's by more than "// &
                      TRIM(ADJUSTL(cp_to_string(restart_shift_floor, '(ES8.1)')))//" at.u. (the shift printed "// &
                      "above); DFT%REAL_TIME_PROPAGATION%PRINT%MOMENTS%REFERENCE, the geometry or the basis may "// &
                      "differ from the first run; the run nevertheless continues, with the shift added to its moments")
      END IF
      CALL timestop(handle)
   END SUBROUTINE initialize_restart_moments_shift
! **************************************************************************************************
!> \brief Outputs the restart info (last finished iteration step) + restart density matrix
!> \param rtbse_env Entry point - rtbse environment, holding the restart print key section
!> \param rho Density matrix in AO basis
!> \param time_index Time index to be written into the info file
! **************************************************************************************************
   SUBROUTINE output_restart(rtbse_env, rho, time_index)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      TYPE(cp_cfm_type), DIMENSION(:), POINTER           :: rho
      INTEGER                                            :: time_index

      CHARACTER(LEN=17), DIMENSION(4)                    :: file_labels
      INTEGER                                            :: i, rho_unit_nr
      TYPE(cp_fm_type), DIMENSION(:), POINTER            :: workspace
      TYPE(cp_logger_type), POINTER                      :: logger

      ! Default labels distinguishing up to two spin species and real/imaginary parts
      file_labels(1) = "_SPIN_A_RE.matrix"
      file_labels(2) = "_SPIN_A_IM.matrix"
      file_labels(3) = "_SPIN_B_RE.matrix"
      file_labels(4) = "_SPIN_B_IM.matrix"

      logger => cp_get_default_logger()

      workspace => rtbse_env%real_workspace

      DO i = 1, rtbse_env%n_spin
         CALL cp_cfm_to_fm(rho(i), workspace(1), workspace(2))
         ! Real part
         rho_unit_nr = cp_print_key_unit_nr(logger, rtbse_env%restart_section, extension=file_labels(2*i - 1), &
                                            file_form="UNFORMATTED", file_position="REWIND")
         CALL cp_fm_write_unformatted(workspace(1), rho_unit_nr)
         CALL cp_print_key_finished_output(rho_unit_nr, logger, rtbse_env%restart_section)
         ! Imag part
         rho_unit_nr = cp_print_key_unit_nr(logger, rtbse_env%restart_section, extension=file_labels(2*i), &
                                            file_form="UNFORMATTED", file_position="REWIND")
         CALL cp_fm_write_unformatted(workspace(2), rho_unit_nr)
         CALL cp_print_key_finished_output(rho_unit_nr, logger, rtbse_env%restart_section)
         ! Info
         rho_unit_nr = cp_print_key_unit_nr(logger, rtbse_env%restart_section, extension=".info", &
                                            file_form="UNFORMATTED", file_position="REWIND")
         IF (rho_unit_nr > 0) WRITE (rho_unit_nr) time_index
         CALL cp_print_key_finished_output(rho_unit_nr, logger, rtbse_env%restart_section)
      END DO
   END SUBROUTINE output_restart
! **************************************************************************************************
!> \brief Reads the density matrix from restart files and updates the starting time
!> \param rtbse_env Entry point - rtbse environment, whose AO-basis rho and sim_start are read
! **************************************************************************************************
   SUBROUTINE read_restart(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      CHARACTER(LEN=17), DIMENSION(4)                    :: file_labels
      CHARACTER(LEN=default_path_length)                 :: save_name, save_name_2
      INTEGER                                            :: j, rho_unit_nr
      TYPE(cp_logger_type), POINTER                      :: logger

      ! This allows the delta kick and output of moment at time 0 in all cases
      ! except the case when both imaginary and real parts of the density are read
      rtbse_env%restart_extracted = .FALSE.
      logger => cp_get_default_logger()
      ! Start by probing/loading info file
      save_name = cp_print_key_generate_filename(logger, rtbse_env%restart_section, extension=".info", my_local=.FALSE.)
      IF (file_exists(save_name)) THEN
         CALL open_file(save_name, file_status="OLD", file_form="UNFORMATTED", file_action="READ", &
                        unit_number=rho_unit_nr)
         READ (rho_unit_nr) rtbse_env%sim_start
         CALL close_file(rho_unit_nr)
         IF (rtbse_env%unit_nr > 0) WRITE (rtbse_env%unit_nr, '(A31,I25,A24)') " RTBSE| Starting from timestep ", &
            rtbse_env%sim_start, ", delta kick NOT applied"
      ELSE
         CPWARN("Restart required but no info file found - starting from sim_step given in input")
      END IF

      ! Default labels distinguishing up to two spin species and real/imaginary parts
      file_labels(1) = "_SPIN_A_RE.matrix"
      file_labels(2) = "_SPIN_A_IM.matrix"
      file_labels(3) = "_SPIN_B_RE.matrix"
      file_labels(4) = "_SPIN_B_IM.matrix"
      DO j = 1, rtbse_env%n_spin
         save_name = cp_print_key_generate_filename(logger, rtbse_env%restart_section, &
                                                    extension=file_labels(2*j - 1), my_local=.FALSE.)
         save_name_2 = cp_print_key_generate_filename(logger, rtbse_env%restart_section, &
                                                      extension=file_labels(2*j), my_local=.FALSE.)
         IF (file_exists(save_name) .AND. file_exists(save_name_2)) THEN
            CALL open_file(save_name, file_status="OLD", file_form="UNFORMATTED", file_action="READ", &
                           unit_number=rho_unit_nr)
            CALL cp_fm_read_unformatted(rtbse_env%real_workspace(1), rho_unit_nr)
            CALL close_file(rho_unit_nr)
            CALL open_file(save_name_2, file_status="OLD", file_form="UNFORMATTED", file_action="READ", &
                           unit_number=rho_unit_nr)
            CALL cp_fm_read_unformatted(rtbse_env%real_workspace(2), rho_unit_nr)
            CALL close_file(rho_unit_nr)
            CALL cp_fm_to_cfm(rtbse_env%real_workspace(1), rtbse_env%real_workspace(2), &
                              rtbse_env%rho(j))
            rtbse_env%restart_extracted = .TRUE.
         ELSE
            CPWARN("Restart without some restart matrices - starting from SCF density.")
         END IF
      END DO
   END SUBROUTINE read_restart
! **************************************************************************************************
!> \brief Writes the linearized RT-BSE restart: at a step of the restart key's EACH a new set stamped
!>        with sim_step (the steps completed, the resume step), committed by the marker <base>.info,
!>        and at every other step the trace record only
!> \param rtbse_env RT-BSE environment
!> \param rho Density matrix (lab frame) to store
! **************************************************************************************************
   SUBROUTINE output_restart_linearized(rtbse_env, rho)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      TYPE(cp_cfm_type), DIMENSION(:), POINTER           :: rho

      CHARACTER(LEN=*), PARAMETER :: routineN = 'output_restart_linearized'

      CHARACTER(LEN=default_path_length)                 :: base
      INTEGER                                            :: handle, i_part, i_spin, max_runs, &
                                                            n_backup, n_hist, n_kept
      LOGICAL                                            :: first_write, ionode
      REAL(KIND=dp)                                      :: call_start, t_prop, t_set_written, &
                                                            t_write
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(rtbse_restart_marker_type)                    :: marker

      CALL timeset(routineN, handle)

      ! Steps:
      !   1. At a step the restart key skips, the trace record only
      !   2. Once per run: C_active, stamped with the step of the run's first restart set
      !   3. Per spin: the real and imaginary parts of the active-MO ρ, stamped with this step
      !   4. The trace record, then the marker naming the new set, its runs and the kept sets: the commit
      !   5. The files of the previous marker's sets that the new marker does not name
      !   6. Once per run: warn when the write took a noticeable share of the propagation

      ! 1. At a step the restart key skips, the trace record only
      logger => cp_get_default_logger()
      ! every call counts into this run's write time
      call_start = m_walltime()
      IF (.NOT. BTEST(cp_print_key_should_output(logger%iter_info, rtbse_env%restart_section), cp_p_file)) THEN
         CALL write_restart_trace(rtbse_env)
         rtbse_env%restart_run%write_time = rtbse_env%restart_run%write_time + m_walltime() - call_start
         CALL timestop(handle)
         RETURN
      END IF
      ! the source rank writes, renames and deletes, as cp_print_key_unit_nr opens on it alone
      ionode = logger%para_env%is_source()
      base = restart_base_name(logger, rtbse_env%restart_section)

      ! 2. Once per run: C_active, stamped with the step of the run's first restart set
      ! C_active, the gauge of the restart bridge, changes only with the SCF, so each run writes it once,
      ! at its first set
      first_write = rtbse_env%restart_c_stamp == 0
      IF (first_write) THEN
         DO i_spin = 1, rtbse_env%n_spin
            CALL write_restart_matrix(restart_set_file(base, i_spin, "C", rtbse_env%sim_step), &
                                      rtbse_env%C_active(i_spin), ionode)
         END DO
         rtbse_env%restart_c_stamp = rtbse_env%sim_step
      END IF

      ! 3. Per spin: the real and imaginary parts of the active-MO ρ, stamped with this step
      DO i_spin = 1, rtbse_env%n_spin
         CALL cp_cfm_to_fm(rho(i_spin), rtbse_env%real_workspace_mo(1), rtbse_env%real_workspace_mo(2))
         CALL write_restart_matrix(restart_set_file(base, i_spin, "RE", rtbse_env%sim_step), &
                                   rtbse_env%real_workspace_mo(1), ionode)
         CALL write_restart_matrix(restart_set_file(base, i_spin, "IM", rtbse_env%sim_step), &
                                   rtbse_env%real_workspace_mo(2), ionode)
      END DO

      ! 4. The trace record, then the marker naming the new set, its runs and the kept sets: the commit
      ! the trace first, so the committed step always has its record
      CALL write_restart_trace(rtbse_env)
      ! the set's row of this run counts its RE, IM and C writes and the trace record; the marker write
      ! and the deletes enter the next set's row
      t_set_written = m_walltime()
      CALL section_vals_val_get(rtbse_env%restart_section, "BACKUP_COPIES", i_val=n_backup)
      ! the BACKUP_COPIES newest sets of the previous marker stay, newest first; below 0 reads as 0
      n_kept = MIN(MAX(n_backup, 0), rtbse_env%restart_marker%n_sets)
      marker%n_spin = rtbse_env%n_spin
      marker%n_sets = 1 + n_kept
      ALLOCATE (marker%step(1 + n_kept), marker%c_stamp(1 + n_kept), &
                marker%file_size(3, rtbse_env%n_spin, 1 + n_kept))
      marker%step(1) = rtbse_env%sim_step
      marker%c_stamp(1) = rtbse_env%restart_c_stamp
      marker%file_size(:, :, 1) = 0_int_8
      ! the new set's runs: those behind the set continued from, then this run's row as of t_set_written
      ! a fresh run continues no set, so no history was read
      IF (ALLOCATED(rtbse_env%restart_history)) THEN
         n_hist = SIZE(rtbse_env%restart_history)
      ELSE
         n_hist = 0
      END IF
      ! the kept sets bring their own runs, as many rows as the previous marker's runs array holds
      IF (n_kept > 0) THEN
         max_runs = MAX(n_hist + 1, SIZE(rtbse_env%restart_marker%runs, 1))
      ELSE
         max_runs = n_hist + 1
      END IF
      ALLOCATE (marker%n_runs(1 + n_kept), marker%runs(max_runs, 1 + n_kept))
      marker%n_runs(1) = n_hist + 1
      IF (n_hist > 0) marker%runs(1:n_hist, 1) = rtbse_env%restart_history
      marker%runs(n_hist + 1, 1) = rtbse_env%restart_run
      marker%runs(n_hist + 1, 1)%last_step = rtbse_env%sim_step
      marker%runs(n_hist + 1, 1)%write_time = rtbse_env%restart_run%write_time + t_set_written - call_start
      marker%runs(n_hist + 1, 1)%propagation_time = t_set_written - rtbse_env%restart_loop_start - &
                                                    marker%runs(n_hist + 1, 1)%write_time
      ! a fresh run has no previous marker: rtbse_env%restart_marker names no set, its arrays unallocated
      IF (n_kept > 0) THEN
         marker%step(2:) = rtbse_env%restart_marker%step(1:n_kept)
         marker%c_stamp(2:) = rtbse_env%restart_marker%c_stamp(1:n_kept)
         marker%file_size(:, :, 2:) = rtbse_env%restart_marker%file_size(:, :, 1:n_kept)
         marker%n_runs(2:) = rtbse_env%restart_marker%n_runs(1:n_kept)
         marker%runs(1:SIZE(rtbse_env%restart_marker%runs, 1), 2:) = rtbse_env%restart_marker%runs(:, 1:n_kept)
      END IF
      IF (ionode) THEN
         ! the sizes as written, against which a continuation tests each file; C's from the write that
         ! made it, since a C file lost after that write would commit INQUIRE's -1 for a missing file
         DO i_spin = 1, rtbse_env%n_spin
            DO i_part = 1, 2
               INQUIRE (FILE=TRIM(restart_set_file(base, i_spin, restart_parts(i_part), rtbse_env%sim_step)), &
                        SIZE=marker%file_size(i_part, i_spin, 1))
            END DO
            IF (first_write) THEN
               INQUIRE (FILE=TRIM(restart_set_file(base, i_spin, "C", rtbse_env%restart_c_stamp)), &
                        SIZE=rtbse_env%restart_c_size(i_spin))
            END IF
            marker%file_size(3, i_spin, 1) = rtbse_env%restart_c_size(i_spin)
         END DO
         CALL write_restart_marker(base, marker)
      END IF
      CALL logger%para_env%bcast(marker%file_size(:, :, 1), logger%para_env%source)

      ! 5. The files of the previous marker's sets that the new marker does not name
      ! only after the commit, so that a kill at any point leaves a committed set whole
      IF (ionode) CALL delete_unnamed_sets(base, rtbse_env%restart_marker, marker)
      rtbse_env%restart_marker = marker

      ! 6. Once per run: warn when the write took a noticeable share of the propagation
      t_write = m_walltime() - call_start
      t_prop = rtbse_env%restart_rk4_walltime
      ! the source rank, which wrote, decides on every rank
      CALL logger%para_env%bcast(t_write, logger%para_env%source)
      CALL logger%para_env%bcast(t_prop, logger%para_env%source)
      ! a run's first write follows no write and carries the C files and the whole trace once, which
      ! EACH cannot move, so only the later writes are weighed
      IF (.NOT. first_write .AND. .NOT. rtbse_env%restart_io_warned .AND. &
          t_write > restart_slow_floor .AND. t_write > restart_slow_share*t_prop) THEN
         CALL cp_warn(__LOCATION__, &
                      "Writing the linearized RT-BSE restart files took "// &
                      TRIM(ADJUSTL(cp_to_string(t_write, '(F12.2)')))//" s, against "// &
                      TRIM(ADJUSTL(cp_to_string(t_prop, '(F12.2)')))//" s of RK4 steps since the previous "// &
                      "write; raise DFT%REAL_TIME_PROPAGATION%PRINT%RESTART%EACH%MD to write them less often")
         rtbse_env%restart_io_warned = .TRUE.
      END IF
      rtbse_env%restart_rk4_walltime = 0.0_dp
      rtbse_env%restart_run%write_time = rtbse_env%restart_run%write_time + m_walltime() - call_start

      CALL timestop(handle)
   END SUBROUTINE output_restart_linearized
! **************************************************************************************************
!> \brief Appends the current observable-trace record to RESTART.trace. Records are keyed by the
!>        observable slot n_slot = sim_step - sim_start_orig + 1 - the SAME index output_moments/
!>        output_field write (the linearized driver bumps sim_step inside solve_rk4_timestep, before
!>        the output calls run). On the first call of a run the file is rewritten from memory (header +
!>        records 1..n_slot), truncating leftovers from an aborted run; subsequent calls append one
!>        record. Ionode writes; layout matches read_restart_trace verbatim. Nothing is written
!>        while the restart print key is off.
!> \param rtbse_env RT-BSE environment
! **************************************************************************************************
   SUBROUTINE write_restart_trace(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      CHARACTER(LEN=default_path_length)                 :: save_name
      INTEGER                                            :: i_field, ispin, n, n_eps, n_fields, &
                                                            n_slot, trace_unit
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: entries
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: eps_reference
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eps_s
      TYPE(cp_logger_type), POINTER                      :: logger

      ! Steps:
      !   1. File name; nothing while the restart print key is off
      !   2. On the io rank: the whole trace on the first call, one appended record after

      ! 1. File name; nothing while the restart print key is off
      logger => cp_get_default_logger()
      ! the key's EACH is not consulted: a continuation needs every record of the trace
      IF (.NOT. cp_printkey_is_on(logger%iter_info, rtbse_env%restart_section)) RETURN
      ! the readers' name: under FILENAME =<name> the print key's own name drops the extension
      save_name = TRIM(restart_base_name(logger, rtbse_env%restart_section))//".trace"

      ! 2. On the io rank: the whole trace on the first call, one appended record after
      IF (rtbse_env%unit_nr > 0) THEN
         n_slot = rtbse_env%sim_step - rtbse_env%sim_start_orig + 1
         IF (.NOT. rtbse_env%restart_trace_written) THEN
            ! unshifted, so that a continuation may set TDA_SHIFT_TO_FIRST_PEAK differently
            n_eps = rtbse_env%mo_active
            ALLOCATE (eps_reference(n_eps, rtbse_env%n_spin))
            DO ispin = 1, rtbse_env%n_spin
               eps_s => reference_eigenvalues(rtbse_env%bs_env, rtbse_env%ham_reference_type, ispin)
               eps_reference(:, ispin) = eps_s(rtbse_env%first_active_mo:rtbse_env%last_active_mo)
            END DO
            ! through a tmp and a move, so that a kill leaves the previous run's trace whole; a tmp without
            ! its target (adopted by restart_trace_name, or partial) goes into place first, so REPLACE keeps it
            IF (.NOT. file_exists(save_name) .AND. file_exists(TRIM(save_name)//".tmp")) THEN
               CALL m_mov(TRIM(save_name)//".tmp", save_name)
            END IF
            CALL open_file(TRIM(save_name)//".tmp", file_status="REPLACE", file_form="UNFORMATTED", &
                           file_action="WRITE", unit_number=trace_unit)
            WRITE (trace_unit) restart_trace_version
            WRITE (trace_unit) rtbse_env%n_spin, rtbse_env%mo_active, rtbse_env%n_ao
            WRITE (trace_unit) rtbse_env%sim_dt
            WRITE (trace_unit) REAL(rtbse_env%dft_control%rtp_control%delta_pulse_direction, dp), &
               rtbse_env%dft_control%rtp_control%delta_pulse_scale
            WRITE (trace_unit) n_eps
            IF (n_eps > 0) WRITE (trace_unit) eps_reference
            DEALLOCATE (eps_reference)
            ! the kernel choice and the TDA/ABBA mode, which a continuation must keep
            WRITE (trace_unit) rtbse_env%dft_control%rtp_control%rtbse_kernel_header, &
               rtbse_env%dft_control%rtp_control%rtbse_energies, &
               rtbse_env%dft_control%rtp_control%rtbse_screening, &
               rtbse_env%dft_control%rtp_control%rtbse_alpha, MERGE(1, 0, rtbse_env%tda_active)
            ! the perturbation frame (kick flag and field count), then per field its length and
            ! efield_record, so that a continuation can refuse a changed or swapped perturbation
            IF (rtbse_env%dft_control%apply_efield_field) THEN
               n_fields = SIZE(rtbse_env%dft_control%efield_fields)
            ELSE
               n_fields = 0
            END IF
            WRITE (trace_unit) MERGE(1, 0, rtbse_env%dft_control%rtp_control%apply_delta_pulse), n_fields
            DO i_field = 1, n_fields
               ! ALLOCATE, not an assignment: the debug build refuses a reallocating left-hand side
               ALLOCATE (entries, SOURCE=efield_record(rtbse_env%dft_control%efield_fields(i_field)%efield))
               WRITE (trace_unit) SIZE(entries)
               WRITE (trace_unit) entries
               DEALLOCATE (entries)
            END DO
            DO n = 1, n_slot
               WRITE (trace_unit) n, rtbse_env%time_trace(n), rtbse_env%field_trace(:, n), &
                  rtbse_env%moments_trace(:, :, n)
            END DO
            CALL close_file(trace_unit)
            CALL m_mov(TRIM(save_name)//".tmp", save_name)
         ELSE
            CALL open_file(save_name, file_status="OLD", file_form="UNFORMATTED", file_action="WRITE", &
                           file_position="APPEND", unit_number=trace_unit)
            WRITE (trace_unit) n_slot, rtbse_env%time_trace(n_slot), rtbse_env%field_trace(:, n_slot), &
               rtbse_env%moments_trace(:, :, n_slot)
            CALL close_file(trace_unit)
         END IF
      END IF
      rtbse_env%restart_trace_written = .TRUE.
   END SUBROUTINE write_restart_trace
! **************************************************************************************************
!> \brief The base name of the linearized RT-BSE restart files: the name the restart print key
!>        gives without an extension
!> \param logger the logger whose iteration levels the name follows
!> \param restart_section DFT%REAL_TIME_PROPAGATION%PRINT%RESTART
!> \return the base name
!> \author Maximilian Graml
! **************************************************************************************************
   FUNCTION restart_base_name(logger, restart_section) RESULT(base)
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(section_vals_type), POINTER                   :: restart_section
      CHARACTER(LEN=default_path_length)                 :: base

      base = cp_print_key_generate_filename(logger, restart_section, extension="", my_local=.FALSE.)
   END FUNCTION restart_base_name
! **************************************************************************************************
!> \brief The file of one part of a linearized RT-BSE restart set,
!>        <base>_SPIN_<A|B>_<part>.matrix.step-<step>
!> \param base the restart base name
!> \param i_spin the spin, 1 (A) or 2 (B)
!> \param part "RE" or "IM" of the density, or "C" for C_active
!> \param step the set's step, or for "C" the step stamp of the C files
!> \return the file name
!> \author Maximilian Graml
! **************************************************************************************************
   FUNCTION restart_set_file(base, i_spin, part, step) RESULT(file_name)
      CHARACTER(LEN=*), INTENT(IN)                       :: base
      INTEGER, INTENT(IN)                                :: i_spin
      CHARACTER(LEN=*), INTENT(IN)                       :: part
      INTEGER, INTENT(IN)                                :: step
      CHARACTER(LEN=default_path_length)                 :: file_name

      CHARACTER(LEN=1), DIMENSION(2), PARAMETER          :: spin_letters = ["A", "B"]

      file_name = TRIM(base)//"_SPIN_"//spin_letters(i_spin)//"_"//TRIM(part)//".matrix.step-"// &
                  TRIM(ADJUSTL(cp_to_string(step)))
   END FUNCTION restart_set_file
! **************************************************************************************************
!> \brief The trace of the linearized RT-BSE restart, <base>.trace, or <base>.trace.tmp when only
!>        that exists: a run killed inside the move of its first trace write leaves the whole tmp
!> \param base the restart base name
!> \return the file name
!> \author Maximilian Graml
! **************************************************************************************************
   FUNCTION restart_trace_name(base) RESULT(file_name)
      CHARACTER(LEN=*), INTENT(IN)                       :: base
      CHARACTER(LEN=default_path_length)                 :: file_name

      IF (.NOT. file_exists(TRIM(base)//".trace") .AND. file_exists(TRIM(base)//".trace.tmp")) THEN
         file_name = TRIM(base)//".trace.tmp"
      ELSE
         file_name = TRIM(base)//".trace"
      END IF
   END FUNCTION restart_trace_name
! **************************************************************************************************
!> \brief The start-again clause of an RT_RESTART abort; the files go too, since a run without
!>        RT_RESTART refuses to write beside the marker
!> \param base the restart base name
!> \return the clause
!> \author Maximilian Graml
! **************************************************************************************************
   FUNCTION restart_start_again(base) RESULT(clause)
      CHARACTER(LEN=*), INTENT(IN)                       :: base
      CHARACTER(LEN=4*default_path_length)               :: clause

      clause = "to start again, remove DFT%REAL_TIME_PROPAGATION%INITIAL_WFN RT_RESTART and the restart files "// &
               TRIM(base)//".info*, "//TRIM(base)//".trace* and "//TRIM(base)//"_SPIN_*"
   END FUNCTION restart_start_again
! **************************************************************************************************
!> \brief Writes one matrix of a restart set to its own file, opened on the source rank only
!> \param file_name the file, replaced when it exists
!> \param restart_matrix the density part or C_active to write
!> \param ionode true on the rank that writes
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE write_restart_matrix(file_name, restart_matrix, ionode)
      CHARACTER(LEN=*), INTENT(IN)                       :: file_name
      TYPE(cp_fm_type), INTENT(IN)                       :: restart_matrix
      LOGICAL, INTENT(IN)                                :: ionode

      INTEGER                                            :: unit_nr

      ! cp_fm_write_unformatted gathers on every rank and writes where the unit is positive
      unit_nr = -1
      IF (ionode) CALL open_file(file_name, file_status="REPLACE", file_form="UNFORMATTED", &
                                 file_action="WRITE", unit_number=unit_nr)
      CALL cp_fm_write_unformatted(restart_matrix, unit_nr)
      IF (ionode) CALL close_file(unit_nr)
   END SUBROUTINE write_restart_matrix
! **************************************************************************************************
!> \brief Writes the marker <base>.info through <base>.info.tmp and a move, so that no reader takes a
!>        partial marker; on the source rank only
!> \param base the restart base name
!> \param marker the sets to name, newest first
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE write_restart_marker(base, marker)
      CHARACTER(LEN=*), INTENT(IN)                       :: base
      TYPE(rtbse_restart_marker_type), INTENT(IN)        :: marker

      INTEGER                                            :: i_set, unit_nr

      ! a tmp without its target was adopted by read_restart_marker, or is partial and replaced below
      ! (a fresh run with the restart key on beside it aborts before SCF); moved first, a kill during
      ! this write still leaves it
      IF (.NOT. file_exists(TRIM(base)//".info") .AND. file_exists(TRIM(base)//".info.tmp")) THEN
         CALL m_mov(TRIM(base)//".info.tmp", TRIM(base)//".info")
      END IF
      CALL open_file(TRIM(base)//".info.tmp", file_status="REPLACE", file_form="UNFORMATTED", &
                     file_action="WRITE", unit_number=unit_nr)
      WRITE (unit_nr) restart_marker_version, marker%n_sets, marker%n_spin, SIZE(marker%runs, 1)
      DO i_set = 1, marker%n_sets
         WRITE (unit_nr) marker%step(i_set), marker%c_stamp(i_set), marker%file_size(:, :, i_set), &
            marker%n_runs(i_set)
         WRITE (unit_nr) marker%runs(1:marker%n_runs(i_set), i_set)
      END DO
      CALL close_file(unit_nr)
      CALL m_mov(TRIM(base)//".info.tmp", TRIM(base)//".info")
   END SUBROUTINE write_restart_marker
! **************************************************************************************************
!> \brief Reads the marker <base>.info, or <base>.info.tmp when <base>.info is absent and the tmp
!>        reads whole: a kill inside the move leaves the whole tmp, a kill during a run's first
!>        commit a partial one, which reads as no marker
!> \param base the restart base name
!> \param marker the sets the marker names, newest first; n_sets 0 unless marker_stat is marker_read
!> \param marker_stat marker_read, marker_none, marker_one_integer or marker_unreadable
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE read_restart_marker(base, marker, marker_stat)
      CHARACTER(LEN=*), INTENT(IN)                       :: base
      TYPE(rtbse_restart_marker_type), INTENT(OUT)       :: marker
      INTEGER, INTENT(OUT)                               :: marker_stat

      IF (file_exists(TRIM(base)//".info")) THEN
         CALL read_restart_marker_file(TRIM(base)//".info", marker, marker_stat)
      ELSE IF (file_exists(TRIM(base)//".info.tmp")) THEN
         CALL read_restart_marker_file(TRIM(base)//".info.tmp", marker, marker_stat)
         IF (marker_stat /= marker_read) marker_stat = marker_none
      ELSE
         marker_stat = marker_none
      END IF
   END SUBROUTINE read_restart_marker
! **************************************************************************************************
!> \brief Reads one marker file as write_restart_marker writes it
!> \param file_name the file, which exists
!> \param marker the sets it names; n_sets 0 unless marker_stat is marker_read
!> \param marker_stat marker_read, marker_one_integer or marker_unreadable
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE read_restart_marker_file(file_name, marker, marker_stat)
      CHARACTER(LEN=*), INTENT(IN)                       :: file_name
      TYPE(rtbse_restart_marker_type), INTENT(INOUT)     :: marker
      INTEGER, INTENT(OUT)                               :: marker_stat

      INTEGER                                            :: i_set, ios, max_runs, n_sets, n_spin, &
                                                            one_integer_step, unit_nr, version
      LOGICAL                                            :: valid

      ! Steps:
      !   1. The header: version, set and spin counts and the longest history, or an older step alone
      !   2. Per set: its step, C stamp, file sizes and run count, then its runs
      !   3. Valid when every record was read and holds steps, stamps and sizes as written

      ! 1. The header: version, set and spin counts and the longest history, or an older step alone
      CALL open_file(file_name, file_status="OLD", file_form="UNFORMATTED", file_action="READ", &
                     unit_number=unit_nr)
      READ (unit_nr, IOSTAT=ios) version, n_sets, n_spin, max_runs
      IF (ios /= 0) THEN
         ! an older binary and the full RT-BSE write one integer, the step
         REWIND (unit_nr)
         one_integer_step = -1
         READ (unit_nr, IOSTAT=ios) one_integer_step
         IF (ios == 0 .AND. one_integer_step >= 0) THEN
            marker_stat = marker_one_integer
         ELSE
            marker_stat = marker_unreadable
         END IF
      ELSE IF (version /= restart_marker_version .OR. n_sets < 1 .OR. n_spin < 1 .OR. n_spin > 2 .OR. &
               max_runs < 1) THEN
         ! a marker names at least the committed set, of one or two spins, written by at least one run
         marker_stat = marker_unreadable
      ELSE
         ! 2. Per set: its step, C stamp, file sizes and run count, then its runs
         ALLOCATE (marker%step(n_sets), marker%c_stamp(n_sets), marker%file_size(3, n_spin, n_sets), &
                   marker%n_runs(n_sets), marker%runs(max_runs, n_sets))
         DO i_set = 1, n_sets
            READ (unit_nr, IOSTAT=ios) marker%step(i_set), marker%c_stamp(i_set), &
               marker%file_size(:, :, i_set), marker%n_runs(i_set)
            IF (ios /= 0) EXIT
            ! a run count outside 1 to max_runs is a damaged record, whose runs cannot be read
            IF (marker%n_runs(i_set) < 1 .OR. marker%n_runs(i_set) > max_runs) EXIT
            READ (unit_nr, IOSTAT=ios) marker%runs(1:marker%n_runs(i_set), i_set)
            IF (ios /= 0) EXIT
         END DO
         ! 3. Valid when every record was read and holds steps, stamps and sizes as written
         ! the loop runs through, to i_set = n_sets + 1, only when no record stopped it; the writer stores
         ! steps and stamps from 1 on and the sizes of files it closed, while a size of -1, INQUIRE's for
         ! a missing file, would pass the size test of a file that is missing
         IF (i_set > n_sets) THEN
            valid = ALL(marker%step >= 1) .AND. ALL(marker%c_stamp >= 1) .AND. ALL(marker%file_size >= 0)
         ELSE
            valid = .FALSE.
         END IF
         IF (valid) THEN
            marker%n_sets = n_sets
            marker%n_spin = n_spin
            marker_stat = marker_read
         ELSE
            DEALLOCATE (marker%step, marker%c_stamp, marker%file_size, marker%n_runs, marker%runs)
            marker_stat = marker_unreadable
         END IF
      END IF
      CALL close_file(unit_nr)
   END SUBROUTINE read_restart_marker_file
! **************************************************************************************************
!> \brief Deletes, on the source rank after the commit, the files of the sets the previous marker named
!>        and the new one does not, and the C files no set of the new marker uses
!> \param base the restart base name
!> \param previous_marker the marker the commit replaced
!> \param new_marker the committed marker
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE delete_unnamed_sets(base, previous_marker, new_marker)
      CHARACTER(LEN=*), INTENT(IN)                       :: base
      TYPE(rtbse_restart_marker_type), INTENT(IN)        :: previous_marker, new_marker

      INTEGER                                            :: i_set, i_spin, istat

      ! a file already gone needs no delete, so the status of m_unlink is not checked
      DO i_set = 1, previous_marker%n_sets
         DO i_spin = 1, previous_marker%n_spin
            IF (.NOT. ANY(new_marker%step == previous_marker%step(i_set))) THEN
               istat = m_unlink(restart_set_file(base, i_spin, "RE", previous_marker%step(i_set)))
               istat = m_unlink(restart_set_file(base, i_spin, "IM", previous_marker%step(i_set)))
            END IF
            IF (.NOT. ANY(new_marker%c_stamp == previous_marker%c_stamp(i_set))) THEN
               istat = m_unlink(restart_set_file(base, i_spin, "C", previous_marker%c_stamp(i_set)))
            END IF
         END DO
      END DO
      MARK_USED(istat)
   END SUBROUTINE delete_unnamed_sets
! **************************************************************************************************
!> \brief The restart set to continue from: the first set in the marker's order, newest first,
!>        whose RE, IM and C files exist with the sizes the marker recorded, and whose step n has
!>        at least n + 1 records in the trace
!> \param base the restart base name
!> \param marker the marker's sets
!> \param n_records the number of records in the trace
!> \param restart_set the set's index in the marker, 0 when no set passes
!> \param fail_name the newest set's first failing file, the trace when only its records fall short, empty when it passes
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE choose_restart_set(base, marker, n_records, restart_set, fail_name)
      CHARACTER(LEN=*), INTENT(IN)                       :: base
      TYPE(rtbse_restart_marker_type), INTENT(IN)        :: marker
      INTEGER, INTENT(IN)                                :: n_records
      INTEGER, INTENT(OUT)                               :: restart_set
      CHARACTER(LEN=*), INTENT(OUT)                      :: fail_name

      CHARACTER(LEN=default_path_length)                 :: failing_file, set_file
      INTEGER                                            :: i_part, i_spin, j_set
      INTEGER(KIND=int_8)                                :: file_size
      INTEGER, DIMENSION(3)                              :: part_step

      restart_set = 0
      fail_name = ""
      DO j_set = 1, marker%n_sets
         failing_file = ""
         part_step(:) = [marker%step(j_set), marker%step(j_set), marker%c_stamp(j_set)]
         DO i_spin = 1, marker%n_spin
            DO i_part = 1, 3
               set_file = restart_set_file(base, i_spin, restart_parts(i_part), part_step(i_part))
               ! -1 for a missing file
               INQUIRE (FILE=TRIM(set_file), SIZE=file_size)
               IF (file_size /= marker%file_size(i_part, i_spin, j_set) .AND. LEN_TRIM(failing_file) == 0) THEN
                  failing_file = set_file
               END IF
            END DO
         END DO
         ! the continuation reloads records 1 to n + 1
         IF (LEN_TRIM(failing_file) == 0 .AND. n_records < marker%step(j_set) + 1) THEN
            failing_file = restart_trace_name(base)
         END IF
         IF (j_set == 1) fail_name = failing_file
         IF (LEN_TRIM(failing_file) == 0) THEN
            restart_set = j_set
            EXIT
         END IF
      END DO
   END SUBROUTINE choose_restart_set
! **************************************************************************************************
!> \brief Reads the RESTART.trace header that write_restart_trace writes, through the n_eps record
!> \param trace_unit unit of the trace, opened for reading at its start
!> \param hdr the header; after a version other than this binary's nothing is read and the other fields stay zero
!> \param ios nonzero when a record could not be read
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE read_restart_trace_header(trace_unit, hdr, ios)
      INTEGER, INTENT(IN)                                :: trace_unit
      TYPE(restart_trace_header_type), INTENT(OUT)       :: hdr
      INTEGER, INTENT(OUT)                               :: ios

      CHARACTER(LEN=*), PARAMETER :: routineN = 'read_restart_trace_header'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)
      READ (trace_unit, IOSTAT=ios) hdr%version
      IF (ios == 0 .AND. hdr%version == restart_trace_version) THEN
         READ (trace_unit, IOSTAT=ios) hdr%n_spin, hdr%mo_active, hdr%n_ao
         IF (ios == 0) READ (trace_unit, IOSTAT=ios) hdr%time_step
         IF (ios == 0) READ (trace_unit, IOSTAT=ios) hdr%kick_dir, hdr%kick_scale
         IF (ios == 0) READ (trace_unit, IOSTAT=ios) hdr%n_eps
         ! a failed read leaves n_eps undefined, and the caller reads an eps record when it is positive
         IF (ios /= 0) hdr%n_eps = 0
      END IF
      CALL timestop(handle)
   END SUBROUTINE read_restart_trace_header
! **************************************************************************************************
!> \brief Reads the two records write_restart_trace writes after the active eigenvalues into hdr:
!>        the kernel choice with the TDA/ABBA mode, and the perturbation frame's kick flag and
!>        field count.
!> \param trace_unit unit of the trace, positioned after the active eigenvalues
!> \param hdr the header; only its kernel and frame fields are set, zero when ios is nonzero
!> \param ios nonzero when a record could not be read
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE read_restart_trace_kernel_frame(trace_unit, hdr, ios)
      INTEGER, INTENT(IN)                                :: trace_unit
      TYPE(restart_trace_header_type), INTENT(INOUT)     :: hdr
      INTEGER, INTENT(OUT)                               :: ios

      READ (trace_unit, IOSTAT=ios) hdr%kernel, hdr%alpha, hdr%tda
      IF (ios == 0) READ (trace_unit, IOSTAT=ios) hdr%kick, hdr%n_fields
      ! a failed read leaves its items undefined
      IF (ios /= 0) THEN
         hdr%kernel(:) = 0
         hdr%alpha = 0.0_dp
         hdr%tda = 0
         hdr%kick = 0
         hdr%n_fields = 0
      END IF
   END SUBROUTINE read_restart_trace_kernel_frame
! **************************************************************************************************
!> \brief Reads the field records that follow the perturbation frame: per field its length n_f,
!>        then its n_f entries in the layout of efield_record.
!> \param trace_unit unit of the trace, positioned after the frame
!> \param n_fields number of field records the frame announces
!> \param ios nonzero when a record could not be read
!> \param stored_sizes n_f per field, n_fields entries
!> \param stored_entries the records one after the other, SUM(stored_sizes) entries
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE read_restart_trace_fields(trace_unit, n_fields, ios, stored_sizes, stored_entries)
      INTEGER, INTENT(IN)                                :: trace_unit, n_fields
      INTEGER, INTENT(OUT)                               :: ios
      INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(OUT)    :: stored_sizes
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: stored_entries

      INTEGER                                            :: i_field, n_read
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: grown, record

      ALLOCATE (stored_sizes(MAX(0, n_fields)), stored_entries(0))
      stored_sizes(:) = 0
      ios = 0
      DO i_field = 1, n_fields
         READ (trace_unit, IOSTAT=ios) stored_sizes(i_field)
         ! a negative length is no record of efield_record
         IF (ios == 0 .AND. stored_sizes(i_field) < 0) ios = -1
         IF (ios /= 0) EXIT
         ALLOCATE (record(stored_sizes(i_field)))
         READ (trace_unit, IOSTAT=ios) record
         IF (ios == 0) THEN
            ! grown by hand: the debug build refuses a reallocating left-hand side
            n_read = SIZE(stored_entries)
            ALLOCATE (grown(n_read + stored_sizes(i_field)))
            grown(1:n_read) = stored_entries
            grown(n_read + 1:) = record
            CALL MOVE_ALLOC(grown, stored_entries)
         END IF
         DEALLOCATE (record)
         IF (ios /= 0) EXIT
      END DO
   END SUBROUTINE read_restart_trace_fields
! **************************************************************************************************
!> \brief The restart record of one EFIELD, [envelop_id, amplitude, wavelength, phase_offset,
!>        polarisation(1:3), envelop_r_vars(:)]: T0 and SIGMA for GAUSSIAN, the samples' time step and
!>        the samples for CUSTOM, the two envelopes linearized RT-BSE admits.
!> \param efield one field
!> \return the record
!> \author Maximilian Graml
! **************************************************************************************************
   FUNCTION efield_record(efield) RESULT(entries)
      TYPE(efield_type), POINTER                         :: efield
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: entries

      ! sized first: the debug build refuses a reallocating left-hand side
      ALLOCATE (entries(7 + SIZE(efield%envelop_r_vars)))
      entries(:) = [REAL(efield%envelop_id, dp), efield%amplitude, efield%wavelength, efield%phase_offset, &
                    efield%polarisation(1:3), efield%envelop_r_vars(:)]
   END FUNCTION efield_record
! **************************************************************************************************
!> \brief Checks the linearized RT-BSE restart files before the SCF, on every rank with the source
!>        rank's choices: the marker <base>.info and the newest complete set it names, the
!>        RESTART.trace header, kernel choice, TDA/ABBA mode, perturbation frame and EFIELD against the input
!> \param force_env the force environment, for the input and the DFT control
!> \param restart_found true when INITIAL_WFN is RT_RESTART and a committed restart set exists
!> \param restart_set the set to continue from, an index into the marker's sets; 0 without one
!> \param n_records the number of records in the trace, one per completed step and t = 0; 0 without a set
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE check_restart_files_before_scf(force_env, restart_found, restart_set, n_records)
      TYPE(force_env_type), POINTER                      :: force_env
      LOGICAL, INTENT(OUT)                               :: restart_found
      INTEGER, INTENT(OUT)                               :: restart_set, n_records

      CHARACTER(LEN=*), PARAMETER :: routineN = 'check_restart_files_before_scf'

      CHARACTER(LEN=64)                                  :: stored_alpha, stored_drive
      CHARACTER(LEN=default_path_length)                 :: base, fail_name, info_name, trace_name
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: moments_record
      COMPLEX(KIND=dp), DIMENSION(3)                     :: field_record
      INTEGER :: common_levels, handle, i_field, i_field_changed, ios, marker_stat, n_fields, &
                 n_spin, n_steps, n_steps_input, offset, record_index, sim_start, trace_unit
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: stored_sizes
      LOGICAL                                            :: alpha_changed, auto_timestep, &
                                                            count_changed, start_fresh, tda
      REAL(KIND=dp)                                      :: dt_input, time_record
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: input_entries, stored_entries
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(restart_trace_header_type)                    :: hdr
      TYPE(rtbse_restart_marker_type)                    :: marker
      TYPE(section_vals_type), POINTER                   :: input, md_section, restart_section

      CALL timeset(routineN, handle)

      ! Steps:
      !   1. Without RT_RESTART: refuse to write beside another run's marker, warn when not writing, return
      !   2. Refuse COMMON_ITERATION_LEVELS below 2 and a one-integer .info; neither marker nor trace: start fresh
      !   3. Trace header: readable, of this version and spin count
      !   4. Refuse a missing marker or trace, or an unreadable marker
      !   5. The newest complete set: its files of the sizes written, its step's trace records present
      !   6. Refuse a changed TIMESTEP or kick, or a stored step at or past STEPS
      !   7. Refuse a changed kernel choice, TDA/ABBA mode, perturbation frame or EFIELD

      NULLIFY (dft_control, input)
      ! 1. Without RT_RESTART: refuse to write beside another run's marker, warn when not writing, return
      CALL get_qs_env(force_env%qs_env, dft_control=dft_control, input=input)
      logger => cp_get_default_logger()
      restart_section => section_vals_get_subs_vals(input, "DFT%REAL_TIME_PROPAGATION%PRINT%RESTART")
      base = restart_base_name(logger, restart_section)
      restart_found = .FALSE.
      restart_set = 0
      n_records = 0
      IF (dft_control%rtp_control%initial_wfn /= use_rt_restart) THEN
         ! the tmp counts as a marker too: a continuation adopts it when it reads whole
         IF (.NOT. file_exists(TRIM(base)//".info") .AND. file_exists(TRIM(base)//".info.tmp")) THEN
            info_name = TRIM(base)//".info.tmp"
         ELSE
            info_name = TRIM(base)//".info"
         END IF
         ! a fresh run rewrites the trace at its first step, which would pair the earlier run's set with the new trace
         IF (file_exists(info_name) .AND. cp_printkey_is_on(logger%iter_info, restart_section)) THEN
            CALL cp_abort(__LOCATION__, &
                          "A restart set of an earlier run exists ("//TRIM(info_name)//"), and this run "// &
                          "would overwrite it; set DFT%REAL_TIME_PROPAGATION%INITIAL_WFN RT_RESTART to "// &
                          "continue it, choose another GLOBAL%PROJECT_NAME or "// &
                          "DFT%REAL_TIME_PROPAGATION%PRINT%RESTART%FILENAME, or remove the restart files "// &
                          TRIM(base)//".info*, "//TRIM(base)//".trace* and "//TRIM(base)//"_SPIN_*")
         ELSE IF (file_exists(info_name)) THEN
            ! a run that writes nothing leaves the earlier run's set, which a later RT_RESTART continues
            ! only when its marker reads; it does not continue a partial tmp or a one-integer .info
            CALL read_restart_marker(base, marker, marker_stat)
            IF (marker_stat == marker_read) THEN
               CALL cp_warn(__LOCATION__, &
                            "A restart set of an earlier run exists ("//TRIM(info_name)//"); this run writes "// &
                            "no restart files (DFT%REAL_TIME_PROPAGATION%PRINT%RESTART is off), so a later "// &
                            "DFT%REAL_TIME_PROPAGATION%INITIAL_WFN RT_RESTART would continue that earlier run")
            END IF
         END IF
         CALL timestop(handle)
         RETURN
      END IF
      info_name = TRIM(base)//".info"

      ! 2. Refuse COMMON_ITERATION_LEVELS below 2 and a one-integer .info; neither marker nor trace: start fresh
      ! below 2 levels a name made inside the MD iteration level carries an iteration suffix (-1):
      ! this check runs outside the level, read_restart_density and read_restart_C inside it
      CALL section_vals_val_get(restart_section, "COMMON_ITERATION_LEVELS", i_val=common_levels)
      IF (common_levels < 2) THEN
         CALL cp_abort(__LOCATION__, &
                       "RT_RESTART: DFT%REAL_TIME_PROPAGATION%PRINT%RESTART%COMMON_ITERATION_LEVELS is below 2, "// &
                       "so the restart files are named with an iteration suffix where the MD loop writes and "// &
                       "reads them, and without one where the run looks for them before the SCF; set it to 2 or "// &
                       "more (default 3); a run written with a lower value cannot be continued")
      END IF
      n_spin = dft_control%nspins
      trace_name = restart_trace_name(base)
      CALL read_restart_marker(base, marker, marker_stat)
      IF (marker_stat == marker_one_integer) THEN
         CALL cp_abort(__LOCATION__, &
                       "RT_RESTART: "//TRIM(info_name)//" holds one step index and no restart sets: it was "// &
                       "written by an earlier CP2K version or by the full RT-BSE; continue it with the CP2K "// &
                       "version and the DFT%REAL_TIME_PROPAGATION%RTBSE%LINEARIZED_BSE_PROPAGATION setting that "// &
                       "wrote it, or "//TRIM(restart_start_again(base)))
      END IF
      ! without a marker nothing was committed, so a lone trace tmp is the first trace write of a fresh
      ! run killed before its first commit
      start_fresh = marker_stat == marker_none .AND. .NOT. file_exists(TRIM(base)//".trace")
      ! the one return before the broadcast of the chosen set: every rank goes the source rank's way
      CALL logger%para_env%bcast(start_fresh, logger%para_env%source)
      IF (start_fresh) THEN
         CALL cp_warn(__LOCATION__, &
                      "INITIAL_WFN RT_RESTART was requested, but no restart set was committed ("// &
                      TRIM(info_name)//" not found); the calculation continues as a fresh run from "// &
                      "the SCF density with its delta kick or EFIELD")
         CALL timestop(handle)
         RETURN
      END IF
      ! 3. Trace header: readable, of this version and spin count
      ! the header before the marker checks: after a spin flip the marker's spin count differs too,
      ! and the trace's spin comparison names the fix
      IF (file_exists(trace_name)) THEN
         CALL open_file(trace_name, file_status="OLD", file_form="UNFORMATTED", file_action="READ", &
                        unit_number=trace_unit)
         CALL read_restart_trace_header(trace_unit, hdr, ios)
         ! the active eigenvalues, the kernel choice, the perturbation frame and the field records close the header
         IF (ios == 0 .AND. hdr%version == restart_trace_version) THEN
            IF (hdr%n_eps > 0) READ (trace_unit, IOSTAT=ios)
            IF (ios == 0) CALL read_restart_trace_kernel_frame(trace_unit, hdr, ios)
            ! the field records sit between the frame and the step records that step 5 counts
            IF (ios == 0) CALL read_restart_trace_fields(trace_unit, hdr%n_fields, ios, stored_sizes, stored_entries)
         END IF
         IF (ios /= 0) THEN
            CALL cp_abort(__LOCATION__, &
                          "RT_RESTART: cannot read the RESTART.trace header of "//TRIM(trace_name)// &
                          "; "//restore_set_text//", or "//TRIM(restart_start_again(base)))
         END IF
         IF (hdr%version /= restart_trace_version) THEN
            CALL cp_abort(__LOCATION__, &
                          "RT_RESTART: RESTART.trace format version differs from this binary's ("// &
                          TRIM(ADJUSTL(cp_to_string(hdr%version)))//" against "// &
                          TRIM(ADJUSTL(cp_to_string(restart_trace_version)))// &
                          "); continue the run with the CP2K version that wrote it")
         END IF
         IF (hdr%n_spin /= n_spin) THEN
            CALL cp_abort(__LOCATION__, &
                          "RT_RESTART: RESTART.trace was written for another number of spins ("// &
                          TRIM(ADJUSTL(cp_to_string(hdr%n_spin)))//", this input has "// &
                          TRIM(ADJUSTL(cp_to_string(n_spin)))//"); set DFT%UKS as in the run being continued")
         END IF
      END IF
      ! 4. Refuse a missing marker or trace, or an unreadable marker
      IF (marker_stat == marker_none .OR. .NOT. file_exists(trace_name)) THEN
         CALL cp_abort(__LOCATION__, &
                       "RT_RESTART: restart file not found: "// &
                       TRIM(MERGE(info_name, trace_name, marker_stat == marker_none))// &
                       "; restore the restart files of the run being continued under that name, or "// &
                       TRIM(restart_start_again(base)))
      END IF
      ! the trace's spin check above names the fix; a marker of another spin count is not this run's
      IF (marker_stat /= marker_read .OR. marker%n_spin /= n_spin) THEN
         CALL cp_abort(__LOCATION__, &
                       "RT_RESTART: "//TRIM(info_name)//" holds no valid restart step; "//restore_set_text// &
                       ", or "//TRIM(restart_start_again(base)))
      END IF

      ! 5. The newest complete set: its files of the sizes written, its step's trace records present
      ! the continuation reloads records 1 to sim_start + 1, each read with the reader's item list
      ALLOCATE (moments_record(n_spin, 3))
      DO
         READ (trace_unit, IOSTAT=ios) record_index, time_record, field_record, moments_record
         IF (ios /= 0) EXIT
         n_records = n_records + 1
      END DO
      DEALLOCATE (moments_record)
      CALL close_file(trace_unit)
      CALL choose_restart_set(base, marker, n_records, restart_set, fail_name)
      ! one choice for all ranks: the source rank's, which writes the trim
      CALL logger%para_env%bcast(restart_set, logger%para_env%source)
      IF (restart_set == 0 .AND. TRIM(fail_name) == TRIM(trace_name)) THEN
         CALL cp_abort(__LOCATION__, &
                       "RT_RESTART: RESTART.trace holds fewer records than the restart step needs ("// &
                       TRIM(ADJUSTL(cp_to_string(n_records)))//" for step "// &
                       TRIM(ADJUSTL(cp_to_string(marker%step(1))))// &
                       "); the trace is older than the marker (put back by hand, or its end lost in a crash): "// &
                       restore_set_text// &
                       ", or "//TRIM(restart_start_again(base)))
      ELSE IF (restart_set == 0) THEN
         CALL cp_abort(__LOCATION__, &
                       "RT_RESTART: no complete restart set: "//TRIM(fail_name)//" of the newest set (step "// &
                       TRIM(ADJUSTL(cp_to_string(marker%step(1))))//") is missing or differs "// &
                       "from the size "//TRIM(info_name)//" records, and no older set is complete; "// &
                       restore_set_text//", or "// &
                       TRIM(restart_start_again(base)))
      ELSE IF (restart_set > 1) THEN
         CALL cp_warn(__LOCATION__, &
                      "RT_RESTART: the newest restart set (step "//TRIM(ADJUSTL(cp_to_string(marker%step(1))))// &
                      ") is incomplete: "//TRIM(fail_name)//" is missing or differs from the size "// &
                      TRIM(info_name)//" records; "// &
                      "continuing from the older set of step "// &
                      TRIM(ADJUSTL(cp_to_string(marker%step(restart_set))))// &
                      "; the files of the newer sets are left on disk")
      END IF
      sim_start = marker%step(restart_set)
      restart_found = .TRUE.

      ! 6. Refuse a changed TIMESTEP or kick, or a stored step at or past STEPS
      md_section => section_vals_get_subs_vals(force_env%root_section, "MOTION%MD")
      CALL section_vals_val_get(md_section, "TIMESTEP", r_val=dt_input)
      CALL section_vals_val_get(md_section, "STEPS", i_val=n_steps_input)
      CALL section_vals_val_get(input, "DFT%REAL_TIME_PROPAGATION%RTBSE%AUTO_TIMESTEP", l_val=auto_timestep)
      ! AUTO_TIMESTEP inherits the stored time step instead
      IF (.NOT. auto_timestep .AND. ABS(hdr%time_step - dt_input) > 1.0e-12_dp*MAX(1.0_dp, ABS(dt_input))) THEN
         CALL cp_abort(__LOCATION__, &
                       "RT_RESTART: MOTION%MD%TIMESTEP differs from the run being continued; set it to "// &
                       TRIM(ADJUSTL(cp_to_string(hdr%time_step*femtoseconds, '(ES20.12)')))//" fs, or enable "// &
                       "DFT%REAL_TIME_PROPAGATION%RTBSE%AUTO_TIMESTEP to inherit it")
      END IF
      ! a kick's direction and scale mean something only when both runs kick
      IF (hdr%kick == 1 .AND. dft_control%rtp_control%apply_delta_pulse .AND. &
          (MAXVAL(ABS(hdr%kick_dir - REAL(dft_control%rtp_control%delta_pulse_direction, dp))) > 1.0e-12_dp .OR. &
           ABS(hdr%kick_scale - dft_control%rtp_control%delta_pulse_scale) > 1.0e-12_dp)) THEN
         CALL cp_abort(__LOCATION__, &
                       "RT_RESTART: delta kick differs from the stored kick; set "// &
                       "DFT%REAL_TIME_PROPAGATION%DELTA_PULSE_DIRECTION to "// &
                       TRIM(ADJUSTL(cp_to_string(NINT(hdr%kick_dir(1)))))//" "// &
                       TRIM(ADJUSTL(cp_to_string(NINT(hdr%kick_dir(2)))))//" "// &
                       TRIM(ADJUSTL(cp_to_string(NINT(hdr%kick_dir(3)))))//" and DELTA_PULSE_SCALE to "// &
                       TRIM(ADJUSTL(cp_to_string(hdr%kick_scale, '(ES20.12)')))//", the stored values")
      END IF
      ! with AUTO_TIMESTEP, initialize_timestep keeps the window STEPS*TIMESTEP at the stored step
      n_steps = n_steps_input
      IF (auto_timestep .AND. hdr%time_step > 0.0_dp .AND. dt_input > 0.0_dp) THEN
         n_steps = restart_step_count(n_steps_input, dt_input, hdr%time_step)
      END IF
      IF (sim_start >= n_steps) THEN
         CALL cp_abort(__LOCATION__, &
                       "RT_RESTART: the restart step is not below MOTION%MD%STEPS: the restart files hold step "// &
                       TRIM(ADJUSTL(cp_to_string(sim_start)))//", and this run ends after "// &
                       TRIM(ADJUSTL(cp_to_string(n_steps)))//" steps (MOTION%MD%STEPS, or under "// &
                       "AUTO_TIMESTEP the window STEPS*TIMESTEP in stored time steps); raise MOTION%MD%STEPS")
      END IF

      ! 7. Refuse a changed kernel choice, TDA/ABBA mode, perturbation frame or EFIELD
      CALL section_vals_val_get(input, "DFT%REAL_TIME_PROPAGATION%RTBSE%TDA", l_val=tda)
      ! ALPHA acts only under SCREENING ALPHA, so only there does a changed ALPHA change the run
      alpha_changed = dft_control%rtp_control%rtbse_screening == rtp_bse_screening_alpha .AND. &
                      ABS(hdr%alpha - dft_control%rtp_control%rtbse_alpha) > 1.0e-12_dp
      ! the RTBSE| KERNEL lines print ALPHA to four decimals, the comparison is to 1e-12
      IF (hdr%kernel(3) == rtp_bse_screening_alpha) THEN
         stored_alpha = " (that run's ALPHA is "//TRIM(ADJUSTL(cp_to_string(hdr%alpha, '(ES20.12)')))//")"
      ELSE
         stored_alpha = ""
      END IF
      IF (hdr%kernel(1) /= dft_control%rtp_control%rtbse_kernel_header .OR. &
          hdr%kernel(2) /= dft_control%rtp_control%rtbse_energies .OR. &
          hdr%kernel(3) /= dft_control%rtp_control%rtbse_screening .OR. alpha_changed) THEN
         CALL cp_abort(__LOCATION__, &
                       "RT_RESTART: DFT%REAL_TIME_PROPAGATION%RTBSE%KERNEL differs from the run being continued "// &
                       "in its header, ENERGIES, SCREENING or, under SCREENING ALPHA, ALPHA; set it as the "// &
                       "RTBSE| KERNEL lines of that run print it"//TRIM(stored_alpha)//", or "// &
                       TRIM(restart_start_again(base)))
      END IF
      IF (hdr%tda /= MERGE(1, 0, tda)) THEN
         CALL cp_abort(__LOCATION__, &
                       "RT_RESTART: DFT%REAL_TIME_PROPAGATION%RTBSE%TDA differs from the run being continued; "// &
                       "set it to "//MERGE("T", "F", hdr%tda == 1)//" as in that run, or "// &
                       TRIM(restart_start_again(base)))
      END IF
      ! the input check admits the kick or the field, never both, so a differing flag is a swap
      IF (hdr%kick /= MERGE(1, 0, dft_control%rtp_control%apply_delta_pulse)) THEN
         IF (hdr%kick == 1) THEN
            stored_drive = "the delta kick (DFT%REAL_TIME_PROPAGATION%APPLY_DELTA_PULSE T)"
         ELSE
            stored_drive = "a DFT%EFIELD (DFT%REAL_TIME_PROPAGATION%APPLY_DELTA_PULSE F)"
         END IF
         CALL cp_abort(__LOCATION__, &
                       "RT_RESTART: the run being continued was driven by "//TRIM(stored_drive)// &
                       ", and this input swaps one for the other; set APPLY_DELTA_PULSE and the EFIELD "// &
                       "sections as in that run, or "//TRIM(restart_start_again(base)))
      END IF
      ! each field's record entry by entry, within 1e-12*MAX(1, |x|)
      IF (dft_control%apply_efield_field) THEN
         n_fields = SIZE(dft_control%efield_fields)
      ELSE
         n_fields = 0
      END IF
      count_changed = hdr%n_fields /= n_fields
      ! the first section whose record differs, 0 when none does
      i_field_changed = 0
      offset = 0
      DO i_field = 1, MIN(hdr%n_fields, n_fields)
         ALLOCATE (input_entries, SOURCE=efield_record(dft_control%efield_fields(i_field)%efield))
         ! the sizes first: the subtraction needs equal lengths
         IF (SIZE(input_entries) /= stored_sizes(i_field)) THEN
            i_field_changed = i_field
         ELSE IF (ANY(ABS(input_entries - stored_entries(offset + 1:offset + stored_sizes(i_field))) > &
                      1.0e-12_dp*MAX(1.0_dp, ABS(input_entries)))) THEN
            i_field_changed = i_field
         END IF
         DEALLOCATE (input_entries)
         IF (i_field_changed > 0) EXIT
         offset = offset + stored_sizes(i_field)
      END DO
      IF (i_field_changed > 0) THEN
         CALL cp_abort(__LOCATION__, &
                       "RT_RESTART: DFT%EFIELD section "//TRIM(ADJUSTL(cp_to_string(i_field_changed)))// &
                       " differs from the run being continued; set every EFIELD section as in that run, or "// &
                       TRIM(restart_start_again(base)))
      ELSE IF (count_changed) THEN
         CALL cp_abort(__LOCATION__, &
                       "RT_RESTART: the input has "//TRIM(ADJUSTL(cp_to_string(n_fields)))// &
                       " DFT%EFIELD sections, the run being continued "//TRIM(ADJUSTL(cp_to_string(hdr%n_fields)))// &
                       "; set every EFIELD section as in that run, or "//TRIM(restart_start_again(base)))
      END IF

      CALL timestop(handle)
   END SUBROUTINE check_restart_files_before_scf
! **************************************************************************************************
!> \brief The step count of a continuation under AUTO_TIMESTEP, which keeps the input window
!>        STEPS*TIMESTEP at the stored time step: n = max(1, nint(max(0, STEPS)*TIMESTEP/dt_file)),
!>        the product taken before the division, so the pre-SCF check and initialize_timestep
!>        obtain the same integer.
!> \param n_steps_input STEPS of the input
!> \param dt_input TIMESTEP of the input, in atomic units
!> \param dt_file time step stored by the run being continued, in atomic units, positive
!> \return the number of steps of the continuation, at least 1
!> \author Maximilian Graml (11.26)
! **************************************************************************************************
   PURE FUNCTION restart_step_count(n_steps_input, dt_input, dt_file) RESULT(n_steps)
      INTEGER, INTENT(IN)                                :: n_steps_input
      REAL(KIND=dp), INTENT(IN)                          :: dt_input, dt_file
      INTEGER                                            :: n_steps

      n_steps = MAX(1, NINT(REAL(MAX(0, n_steps_input), dp)*dt_input/dt_file))
   END FUNCTION restart_step_count
! **************************************************************************************************
!> \brief Early phase of the restart read, before initialize_timestep: the marker and the starting step
!>        of the set check_restart_files_before_scf chose, the original run's dt from the RESTART.trace
!>        header (which AUTO_TIMESTEP inherits), the runs behind the set with their wall times, and an
!>        SCF_GUESS hygiene check
!> \param rtbse_env RT-BSE environment
!> \param n_records the number of records in the trace before the SCF, one per completed step and t = 0
! **************************************************************************************************
   SUBROUTINE read_restart_info(rtbse_env, n_records)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      INTEGER, INTENT(IN)                                :: n_records

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'read_restart_info'

      CHARACTER(LEN=default_path_length)                 :: base
      INTEGER                                            :: handle, ios, marker_stat, trace_unit
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(restart_trace_header_type)                    :: hdr
      TYPE(scf_control_type), POINTER                    :: scf_control

      CALL timeset(routineN, handle)

      ! Steps:
      !   1. The marker and the starting step of the chosen set
      !   2. The runs behind the set, printed with their wall times
      !   3. The original run's dt from the RESTART.trace header
      !   4. Warn without SCF_GUESS RESTART

      ! 1. The marker and the starting step of the chosen set
      logger => cp_get_default_logger()
      ! check_restart_files_before_scf read the marker and chose restart_set before the SCF
      base = restart_base_name(logger, rtbse_env%restart_section)
      CALL read_restart_marker(base, rtbse_env%restart_marker, marker_stat)
      ! a marker that no longer reads, or names no such set, fails here; a second run writing this base can
      ! change the files further without failing it
      IF (marker_stat /= marker_read .OR. rtbse_env%restart_set < 1 .OR. &
          rtbse_env%restart_set > rtbse_env%restart_marker%n_sets) THEN
         CALL cp_abort(__LOCATION__, &
                       "RT_RESTART: "//TRIM(base)//".info changed during this run's SCF and GW; "// &
                       restore_set_text//", or "//TRIM(restart_start_again(base)))
      END IF
      rtbse_env%sim_start = rtbse_env%restart_marker%step(rtbse_env%restart_set)
      IF (rtbse_env%unit_nr > 0) THEN
         IF (rtbse_env%dft_control%rtp_control%apply_delta_pulse) THEN
            WRITE (rtbse_env%unit_nr, '(A31,I25,A24)') " RTBSE| Starting from timestep ", &
               rtbse_env%sim_start, ", delta kick NOT applied"
         ELSE
            WRITE (rtbse_env%unit_nr, '(A31,I25)') " RTBSE| Starting from timestep ", rtbse_env%sim_start
         END IF
      END IF

      ! 2. The runs behind the set, printed with their wall times
      ! the runs behind the chosen set, to which every set this run writes adds this run's row
      ALLOCATE (rtbse_env%restart_history(rtbse_env%restart_marker%n_runs(rtbse_env%restart_set)))
      rtbse_env%restart_history(:) = rtbse_env%restart_marker%runs(1:SIZE(rtbse_env%restart_history), &
                                                                   rtbse_env%restart_set)
      CALL print_restart_history(rtbse_env, n_records)

      ! 3. The original run's dt from the RESTART.trace header
      ! the original run's dt, which AUTO_TIMESTEP inherits rather than recompute a window-dependent dt
      CALL open_file(restart_trace_name(base), file_status="OLD", file_form="UNFORMATTED", file_action="READ", &
                     unit_number=trace_unit)
      CALL read_restart_trace_header(trace_unit, hdr, ios)
      CALL close_file(trace_unit)
      ! check_restart_files_before_scf read this header whole before the SCF
      CPASSERT(ios == 0)
      rtbse_env%sim_dt_restart = hdr%time_step

      ! 4. Warn without SCF_GUESS RESTART
      ! Hygiene nudge only - correctness is protected by the restart basis bridge (linearized path)
      NULLIFY (scf_control)
      CALL get_qs_env(rtbse_env%qs_env, scf_control=scf_control)
      IF (scf_control%density_guess /= restart_guess) THEN
         CPWARN("RT_RESTART without SCF_GUESS RESTART - SCF may reconverge to a gauge-rotated MO basis.")
      END IF

      CALL timestop(handle)
   END SUBROUTINE read_restart_info
! **************************************************************************************************
!> \brief Prints the wall times of the runs behind the restart set continued from, one row per run with
!>        its core-hours, ranks × threads × (setup + propagation + writes) / 3600 s, and the steps that ran
!>        after the set, which this run repeats
!> \param rtbse_env RT-BSE environment, its restart_history set
!> \param n_records the number of records in the trace before the SCF, one per completed step and t = 0
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE print_restart_history(rtbse_env, n_records)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      INTEGER, INTENT(IN)                                :: n_records

      CHARACTER(LEN=14)                                  :: steps_text
      CHARACTER(LEN=16)                                  :: cores_text
      INTEGER                                            :: i_run, n_cores
      REAL(KIND=dp)                                      :: core_hours, total_core_hours
      REAL(KIND=dp), DIMENSION(3)                        :: run_time, total_time

      IF (rtbse_env%unit_nr <= 0) RETURN
      WRITE (rtbse_env%unit_nr, '(A,I0)') " RTBSE| Restart: wall time [s] of the runs behind the restart set of step ", &
         rtbse_env%sim_start
      ! steps to 13 characters, "100000-100020"; at least two blanks between labels, except before
      ! "ranks x threads", and 80 columns
      WRITE (rtbse_env%unit_nr, '(A7,A4,A14,A16,A8,A13,A9,A9)') " RTBSE|", "run", "steps", "ranks x threads", &
         "setup", "propagation", "writes", "core-h"
      total_time(:) = 0.0_dp
      total_core_hours = 0.0_dp
      DO i_run = 1, SIZE(rtbse_env%restart_history)
         run_time(:) = [rtbse_env%restart_history(i_run)%setup_time, &
                        rtbse_env%restart_history(i_run)%propagation_time, &
                        rtbse_env%restart_history(i_run)%write_time]
         n_cores = rtbse_env%restart_history(i_run)%n_ranks*rtbse_env%restart_history(i_run)%n_threads
         core_hours = SUM(run_time)*REAL(n_cores, dp)/3600.0_dp
         total_time(:) = total_time(:) + run_time(:)
         total_core_hours = total_core_hours + core_hours
         ! right-aligned under their headers; the steps the run propagated, from first_step + 1, counted as
         ! the closing line counts them
         IF (rtbse_env%restart_history(i_run)%last_step == rtbse_env%restart_history(i_run)%first_step + 1) THEN
            steps_text = TRIM(ADJUSTL(cp_to_string(rtbse_env%restart_history(i_run)%last_step)))
         ELSE
            steps_text = TRIM(ADJUSTL(cp_to_string(rtbse_env%restart_history(i_run)%first_step + 1)))//"-"// &
                         TRIM(ADJUSTL(cp_to_string(rtbse_env%restart_history(i_run)%last_step)))
         END IF
         cores_text = TRIM(ADJUSTL(cp_to_string(rtbse_env%restart_history(i_run)%n_ranks)))//" x "// &
                      TRIM(ADJUSTL(cp_to_string(rtbse_env%restart_history(i_run)%n_threads)))
         WRITE (rtbse_env%unit_nr, '(A7,I4,A14,A16,F8.1,F13.1,F9.1,F9.1)') " RTBSE|", i_run, ADJUSTR(steps_text), &
            ADJUSTR(cores_text), run_time, core_hours
      END DO
      WRITE (rtbse_env%unit_nr, '(A7,A6,T42,F8.1,F13.1,F9.1,F9.1)') " RTBSE|", "total", total_time, total_core_hours
      ! a trace record per completed step: records beyond the set's step + 1 are steps run after it
      IF (n_records == rtbse_env%sim_start + 2) THEN
         WRITE (rtbse_env%unit_nr, '(A,I0,A)') " RTBSE| Step ", rtbse_env%sim_start + 1, &
            " ran after this set and is repeated; not counted"
      ELSE IF (n_records > rtbse_env%sim_start + 2) THEN
         WRITE (rtbse_env%unit_nr, '(A,I0,A,I0,A)') " RTBSE| Steps ", rtbse_env%sim_start + 1, "-", n_records - 1, &
            " ran after this set and are repeated; not counted"
      END IF
   END SUBROUTINE print_restart_history
! **************************************************************************************************
!> \brief After a fallback, commits the marker without the newer sets before this run writes, so that a
!>        set of this run never stands under a marker naming another set of the same step
!> \param rtbse_env RT-BSE environment
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE trim_restart_marker(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'trim_restart_marker'

      CHARACTER(LEN=default_path_length)                 :: base
      INTEGER                                            :: handle, n_sets
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(rtbse_restart_marker_type)                    :: trimmed

      ! only a fallback leaves newer sets to drop
      IF (rtbse_env%restart_set <= 1) RETURN

      CALL timeset(routineN, handle)
      logger => cp_get_default_logger()
      base = restart_base_name(logger, rtbse_env%restart_section)
      ! the chosen set and the older ones: the copy output_restart_linearized makes of the kept sets,
      ! without its new leading set
      n_sets = rtbse_env%restart_marker%n_sets - rtbse_env%restart_set + 1
      trimmed%n_spin = rtbse_env%restart_marker%n_spin
      trimmed%n_sets = n_sets
      ALLOCATE (trimmed%step(n_sets), trimmed%c_stamp(n_sets), trimmed%file_size(3, trimmed%n_spin, n_sets), &
                trimmed%n_runs(n_sets), trimmed%runs(SIZE(rtbse_env%restart_marker%runs, 1), n_sets))
      trimmed%step(:) = rtbse_env%restart_marker%step(rtbse_env%restart_set:)
      trimmed%c_stamp(:) = rtbse_env%restart_marker%c_stamp(rtbse_env%restart_set:)
      trimmed%file_size(:, :, :) = rtbse_env%restart_marker%file_size(:, :, rtbse_env%restart_set:)
      trimmed%n_runs(:) = rtbse_env%restart_marker%n_runs(rtbse_env%restart_set:)
      trimmed%runs(:, :) = rtbse_env%restart_marker%runs(:, rtbse_env%restart_set:)
      ! every rank has read the previous marker in read_restart_info before the source rank replaces it
      CALL logger%para_env%sync()
      ! the newer sets' files stay: a set the size test rejected may be whole, if INQUIRE failed only
      ! this once, and a delete would lose it
      IF (logger%para_env%is_source()) CALL write_restart_marker(base, trimmed)
      rtbse_env%restart_marker = trimmed
      rtbse_env%restart_set = 1

      CALL timestop(handle)
   END SUBROUTINE trim_restart_marker
! **************************************************************************************************
!> \brief Reads the RESTART.trace prefix (records 1..sim_start) into the in-memory moment/field/
!>        time traces so the continuation FT covers the full history. check_restart_files_before_scf
!>        checked the header against the input and the record count before the SCF; this reader
!>        checks what needs the SCF: the AO and active-MO counts, and stashes the active eigenvalues.
!>        All ranks read (the traces are replicated). Record layout matches write_restart_trace verbatim.
!> \param rtbse_env RT-BSE environment
! **************************************************************************************************
   SUBROUTINE read_restart_trace(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'read_restart_trace'

      CHARACTER(LEN=default_path_length)                 :: base
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: mom_rec
      COMPLEX(KIND=dp), DIMENSION(3)                     :: field_rec
      INTEGER                                            :: handle, ios, n, trace_unit
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: stored_sizes
      LOGICAL, ALLOCATABLE, DIMENSION(:)                 :: slot_loaded
      REAL(KIND=dp)                                      :: t_rec
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: stored_entries
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: eps_file
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(restart_trace_header_type)                    :: hdr

      CALL timeset(routineN, handle)

      ! Steps:
      !   1. Open the trace and read its header
      !   2. Refuse an n_ao or active-window mismatch
      !   3. Stored active eigenvalues, kept for check_restart_eps_consistency
      !   4. Kernel choice, perturbation frame and field records, compared before the SCF
      !   5. Records up to slot sim_start + 1, each of them present

      ! 1. Open the trace and read its header
      logger => cp_get_default_logger()
      base = restart_base_name(logger, rtbse_env%restart_section)
      CALL open_file(restart_trace_name(base), file_status="OLD", file_form="UNFORMATTED", file_action="READ", &
                     unit_number=trace_unit)
      CALL read_restart_trace_header(trace_unit, hdr, ios)
      ! 2. Refuse an n_ao or active-window mismatch
      ! check_restart_files_before_scf read this header whole before the SCF
      CPASSERT(ios == 0)
      IF (hdr%n_ao /= rtbse_env%n_ao) THEN
         CALL cp_abort(__LOCATION__, &
                       "RT_RESTART: RESTART.trace was written for another number of atomic orbitals ("// &
                       TRIM(ADJUSTL(cp_to_string(hdr%n_ao)))//", this run has "// &
                       TRIM(ADJUSTL(cp_to_string(rtbse_env%n_ao)))//"); use the basis sets of the run being continued")
      END IF
      ! a continuation keeps the active window: the active-MO count must match
      IF (hdr%mo_active /= rtbse_env%mo_active) THEN
         CALL cp_abort(__LOCATION__, &
                       "RESTART.trace: active-MO count differs from the original run - same-window continuation only")
      END IF
      ! 3. Stored active eigenvalues, kept for check_restart_eps_consistency
      IF (hdr%n_eps > 0) THEN
         ! the size first: a record of another window does not fit eps_file
         IF (hdr%n_eps /= rtbse_env%mo_active) THEN
            CALL cp_abort(__LOCATION__, "RESTART.trace: active-window size mismatch")
         END IF
         ALLOCATE (eps_file(hdr%n_eps, rtbse_env%n_spin))
         READ (trace_unit) eps_file
         ! stashed for check_restart_eps_consistency, which compares the same array of this run
         ALLOCATE (rtbse_env%eps_active_restart(hdr%n_eps, rtbse_env%n_spin))
         rtbse_env%eps_active_restart(:, :) = eps_file
         DEALLOCATE (eps_file)
      END IF

      ! 4. Kernel choice, perturbation frame and field records, compared before the SCF
      CALL read_restart_trace_kernel_frame(trace_unit, hdr, ios)
      ! read past the field records, which check_restart_files_before_scf compared, to the step records
      IF (ios == 0) CALL read_restart_trace_fields(trace_unit, hdr%n_fields, ios, stored_sizes, stored_entries)
      ! check_restart_files_before_scf read and compared these records, so only a trace changed since then fails here
      IF (ios /= 0) THEN
         CALL cp_abort(__LOCATION__, &
                       "RT_RESTART: RESTART.trace changed during this run's SCF and GW; "//restore_set_text// &
                       ", or "//TRIM(restart_start_again(base)))
      END IF

      ! 5. Records up to slot sim_start + 1, each of them present
      ALLOCATE (mom_rec(rtbse_env%n_spin, 3), slot_loaded(rtbse_env%sim_start + 1))
      slot_loaded(:) = .FALSE.
      DO
         READ (trace_unit, IOSTAT=ios) n, t_rec, field_rec, mom_rec
         IF (ios /= 0) EXIT
         ! Fill through slot sim_start+1: the linearized driver bumps sim_step inside
         ! solve_rk4_timestep, so the live loop's first step writes slot sim_start+2 and slot
         ! sim_start+1 must be reloaded here.
         IF (n > rtbse_env%sim_start + 1) EXIT
         ! a corrupt header can ask for more records than the trace holds, a corrupt record for slot 0
         IF (n < 1 .OR. n > SIZE(rtbse_env%time_trace)) THEN
            CALL cp_abort(__LOCATION__, &
                          "RT_RESTART: RESTART.trace holds a record whose step lies outside this run's steps; "// &
                          restore_set_text// &
                          ", or "//TRIM(restart_start_again(base)))
         END IF
         rtbse_env%time_trace(n) = t_rec
         rtbse_env%field_trace(:, n) = field_rec
         rtbse_env%moments_trace(:, :, n) = mom_rec
         slot_loaded(n) = .TRUE.
      END DO
      DEALLOCATE (mom_rec)
      CALL close_file(trace_unit)
      ! the pre-SCF check counted the records, not their slots: a slot left zero would enter the FT
      IF (.NOT. ALL(slot_loaded)) THEN
         CALL cp_abort(__LOCATION__, &
                       "RT_RESTART: RESTART.trace lacks record "// &
                       TRIM(ADJUSTL(cp_to_string(FINDLOC(slot_loaded, .FALSE., DIM=1))))//" of the "// &
                       TRIM(ADJUSTL(cp_to_string(rtbse_env%sim_start + 1)))//" records this continuation "// &
                       "reloads; "//restore_set_text//", or "//TRIM(restart_start_again(base)))
      END IF
      DEALLOCATE (slot_loaded)

      CALL timestop(handle)
   END SUBROUTINE read_restart_trace
! **************************************************************************************************
!> \brief Compares the original run's active eigenvalues (stashed by read_restart_trace) with this
!>        run's, both unshifted by TDA_SHIFT_TO_FIRST_PEAK, as write_restart_trace stores them:
!>        max_mσ |ε^stored_mσ - ε_mσ| over the active MOs m and the spins σ. Prints it and warns above
!>        0.1 meV (GW analytic continuation gives run-to-run QP noise above FP, so the threshold is
!>        deliberately loose). Frees the stash. No-op if nothing was stashed.
!> \param rtbse_env RT-BSE environment
! **************************************************************************************************
   SUBROUTINE check_restart_eps_consistency(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'check_restart_eps_consistency'

      INTEGER                                            :: handle, ispin
      REAL(KIND=dp)                                      :: eps_dev
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: eps_reference
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eps_s

      IF (.NOT. ASSOCIATED(rtbse_env%eps_active_restart)) RETURN

      CALL timeset(routineN, handle)
      ! the array write_restart_trace stores, built from this run's reference Hamiltonian
      ALLOCATE (eps_reference(rtbse_env%mo_active, rtbse_env%n_spin))
      DO ispin = 1, rtbse_env%n_spin
         eps_s => reference_eigenvalues(rtbse_env%bs_env, rtbse_env%ham_reference_type, ispin)
         eps_reference(:, ispin) = eps_s(rtbse_env%first_active_mo:rtbse_env%last_active_mo)
      END DO
      eps_dev = MAXVAL(ABS(rtbse_env%eps_active_restart - eps_reference))
      DEALLOCATE (eps_reference)
      IF (rtbse_env%unit_nr > 0) WRITE (rtbse_env%unit_nr, '(A,T59,ES22.3)') &
         " RTBSE| Restart: largest active eigenvalue deviation [Ha]", eps_dev
      ! 0.1 meV = 1.0e-4 eV, converted to Ha via evolt (Ha -> eV factor)
      IF (eps_dev > 1.0e-4_dp/evolt) THEN
         CALL cp_warn(__LOCATION__, &
                      "RESTART.trace: active eigenvalues deviate beyond 0.1 meV - "// &
                      "Hamiltonian changed; continuation is physically inconsistent.")
      END IF

      DEALLOCATE (rtbse_env%eps_active_restart)
      NULLIFY (rtbse_env%eps_active_restart)

      CALL timestop(handle)
   END SUBROUTINE check_restart_eps_consistency
! **************************************************************************************************
!> \brief Late phase of the restart read: overwrites rho from the lab-frame restart matrices and
!>        sets restart_extracted. The matrices are MO-active; cp_fm_read_unformatted checks no sizes,
!>        so read_restart_trace refuses a changed active-MO count before.
!> \param rtbse_env RT-BSE environment
! **************************************************************************************************
   SUBROUTINE read_restart_density(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'read_restart_density'

      CHARACTER(LEN=default_path_length)                 :: base
      INTEGER                                            :: handle, j, rho_unit_nr
      TYPE(cp_logger_type), POINTER                      :: logger

      CALL timeset(routineN, handle)
      ! a loaded density makes the driver skip the delta kick and the moments at time 0
      rtbse_env%restart_extracted = .FALSE.
      logger => cp_get_default_logger()

      base = restart_base_name(logger, rtbse_env%restart_section)
      DO j = 1, rtbse_env%n_spin
         ! check_restart_files_before_scf found both files of the chosen set, of step sim_start, before the SCF
         CALL open_file(restart_set_file(base, j, "RE", rtbse_env%sim_start), file_status="OLD", &
                        file_form="UNFORMATTED", file_action="READ", unit_number=rho_unit_nr)
         CALL cp_fm_read_unformatted(rtbse_env%real_workspace_mo(1), rho_unit_nr)
         CALL close_file(rho_unit_nr)
         CALL open_file(restart_set_file(base, j, "IM", rtbse_env%sim_start), file_status="OLD", &
                        file_form="UNFORMATTED", file_action="READ", unit_number=rho_unit_nr)
         CALL cp_fm_read_unformatted(rtbse_env%real_workspace_mo(2), rho_unit_nr)
         CALL close_file(rho_unit_nr)
         CALL cp_fm_to_cfm(rtbse_env%real_workspace_mo(1), rtbse_env%real_workspace_mo(2), &
                           rtbse_env%rho(j))
         rtbse_env%restart_extracted = .TRUE.
      END DO

      CALL timestop(handle)
   END SUBROUTINE read_restart_density
! **************************************************************************************************
!> \brief Reads the C_active slabs of the run that wrote the chosen restart set (gauge reference for
!>        the restart basis bridge), the C files of the set's stamp.
!> \param rtbse_env RT-BSE environment
!> \param C_old Caller-created fm array (n_spin) on fm_struct_ao_mo_active, filled here
! **************************************************************************************************
   SUBROUTINE read_restart_C(rtbse_env, C_old)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      TYPE(cp_fm_type), DIMENSION(:), POINTER            :: C_old

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'read_restart_C'

      CHARACTER(LEN=default_path_length)                 :: base
      INTEGER                                            :: c_unit, handle, j
      TYPE(cp_logger_type), POINTER                      :: logger

      CALL timeset(routineN, handle)
      logger => cp_get_default_logger()
      base = restart_base_name(logger, rtbse_env%restart_section)
      ! check_restart_files_before_scf found every file of the chosen set before the SCF
      DO j = 1, rtbse_env%n_spin
         CALL open_file(restart_set_file(base, j, "C", rtbse_env%restart_marker%c_stamp(rtbse_env%restart_set)), &
                        file_status="OLD", file_form="UNFORMATTED", file_action="READ", unit_number=c_unit)
         CALL cp_fm_read_unformatted(C_old(j), c_unit)
         CALL close_file(c_unit)
      END DO
      CALL timestop(handle)
   END SUBROUTINE read_restart_C
END MODULE rt_bse_io
