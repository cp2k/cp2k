!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!
! **************************************************************************************************
!> \brief Input and output utilities for the SBE code
!> \author Stepan Marek
!> \date 01.2026
! **************************************************************************************************
MODULE sbe_io
   USE atomic_kind_types,               ONLY: get_atomic_kind
   USE cell_types,                      ONLY: cell_type
   USE cp_files,                        ONLY: file_exists
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_get_default_io_unit,&
                                              cp_logger_type
   USE cp_output_handling,              ONLY: cp_print_key_finished_output,&
                                              cp_print_key_generate_filename,&
                                              cp_print_key_should_output,&
                                              cp_print_key_unit_nr
   USE input_section_types,             ONLY: section_vals_type
   USE kinds,                           ONLY: default_path_length,&
                                              default_string_length,&
                                              dp
   USE kpoint_types,                    ONLY: kpoint_type
   USE particle_types,                  ONLY: particle_type
   USE physcon,                         ONLY: evolt,&
                                              femtoseconds
   USE rt_propagation_output,           ONLY: print_rt_file,&
                                              rt_file_comp_real
   USE sbe_methods,                     ONLY: nonherm_metric
   USE sbe_types,                       ONLY: sbe_env_type
   USE sbe_utils,                       ONLY: polymorphic_gather
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'sbe_io'

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: dformat = 'E20.8E3'
   CHARACTER(LEN=*), PARAMETER, PRIVATE :: col_name_format = 'A20'

   PUBLIC :: output_field, &
             output_occupation_file, &
             output_occupations_kp_file, &
             output_current, &
             output_ham_rs_restart, &
             read_ham_rs_restart, &
             output_run_info, &
             prepare_bandstructure, &
             print_bandstructure

CONTAINS
! **************************************************************************************************
!> \brief Prints the current field and vector potential components into a file provided by input
!> \param timestep current timestep
!> \param field field values
!> \param vector_potential vector potential at the same time
!> \param field_section input section corresponding to the field output
!> \param header_opt when true, prints the header to a file, defaults to false
! **************************************************************************************************
   SUBROUTINE output_field(timestep, field, vector_potential, field_section, header_opt)
      REAL(KIND=dp)                                      :: timestep
      REAL(KIND=dp), DIMENSION(3)                        :: field, vector_potential
      TYPE(section_vals_type), POINTER                   :: field_section
      LOGICAL, OPTIONAL                                  :: header_opt

      INTEGER                                            :: field_unit
      LOGICAL                                            :: header
      TYPE(cp_logger_type), POINTER                      :: logger

      logger => cp_get_default_logger()

      header = .FALSE.
      IF (PRESENT(header_opt)) header = header_opt

      field_unit = cp_print_key_unit_nr(logger, field_section, extension=".dat")

      IF (field_unit > 0) THEN
         IF (header) THEN
            WRITE (field_unit, '(7'//col_name_format//')') &
               "#          Time [fs]", "E_x[at.u.]", "E_y[at.u.]", "E_z[at.u.]", &
               "A_x[at.u.]", "A_y[at.u.]", "A_z[at.u.]"
         END IF
         WRITE (field_unit, '(7'//dformat//')') &
            timestep*femtoseconds, field(1), field(2), field(3), &
            vector_potential(1), vector_potential(2), vector_potential(3)
      END IF

      CALL cp_print_key_finished_output(field_unit, logger, field_section)
   END SUBROUTINE output_field
! **************************************************************************************************
!> \brief Prints the occupation numbers - array of complex diagonal entries of the MO density
!> \param occ_numbers Occupation numbers at the given time
!> \param time Current simulation time
!> \param occupation_print_section Section specifying the filename, iterations etc.
!> \param integrand_dist ...
!> \param header_opt when true, prints the header to a file, defaults to false
!> \param vacancy_opt Instead of occupations, print vacancies, i.e. 1-occupations. Extension change.
!> \date 07.2026
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE output_occupation_file(occ_numbers, time, occupation_print_section, integrand_dist, &
                                     header_opt, vacancy_opt)
      COMPLEX(KIND=dp), DIMENSION(:, :)                  :: occ_numbers
      REAL(KIND=dp)                                      :: time
      TYPE(section_vals_type)                            :: occupation_print_section
      INTEGER, DIMENSION(:, :), INTENT(IN)               :: integrand_dist
      LOGICAL, OPTIONAL                                  :: header_opt, vacancy_opt

      CHARACTER(LEN=10), DIMENSION(2)                    :: part_labels
      CHARACTER(LEN=2), DIMENSION(2)                     :: spin_labels
      CHARACTER(LEN=20), ALLOCATABLE, DIMENSION(:)       :: headers
      CHARACTER(LEN=21)                                  :: prefix
      CHARACTER(LEN=5)                                   :: prefix_format
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: z_occ
      INTEGER                                            :: i, integrand_nkp, ipart, ispin, n_occ, &
                                                            nspin, occ_unit
      LOGICAL                                            :: do_headers, do_prefix, do_vacancies
      REAL(KIND=dp), DIMENSION(1)                        :: a_time
      TYPE(cp_logger_type), POINTER                      :: logger

      do_headers = .FALSE.
      IF (PRESENT(header_opt)) do_headers = header_opt
      do_vacancies = .FALSE.
      IF (PRESENT(vacancy_opt)) do_vacancies = vacancy_opt

      logger => cp_get_default_logger()

      integrand_nkp = 0
      DO i = 1, SIZE(integrand_dist, 2)
         integrand_nkp = integrand_nkp + integrand_dist(2, i) - integrand_dist(1, i) + 1
      END DO

      IF (integrand_nkp <= 0) THEN
         IF (cp_print_key_should_output(logger%iter_info, occupation_print_section) /= 0) THEN
            ! Warn the user
            CPWARN("Printing of integrated observable (occupation) not possible -- no integrable k-grid.")
         END IF
         RETURN
      END IF

      a_time(1) = time

      n_occ = SIZE(occ_numbers, 2)
      nspin = SIZE(occ_numbers, 1)
      IF (nspin /= 1 .AND. nspin /= 2) CPABORT("Printing only implemented for nspin=1,2")
      ALLOCATE (z_occ(n_occ, 1))

      spin_labels(1) = "_A"
      spin_labels(2) = "_B"
      DO ispin = 1, nspin
         IF (do_vacancies) THEN
            z_occ(:, 1) = CMPLX(1.0, 0.0, KIND=dp) - occ_numbers(ispin, :)
            occ_unit = cp_print_key_unit_nr(logger, occupation_print_section, &
                                            extension=spin_labels(ispin)//"_vacant.dat")
         ELSE
            z_occ(:, 1) = occ_numbers(ispin, :)
            occ_unit = cp_print_key_unit_nr(logger, occupation_print_section, &
                                            extension=spin_labels(ispin)//".dat")
         END IF

         ! Determine, whether prefix is necessary
         prefix = ""
         prefix_format = "(A11)"
         do_prefix = .FALSE.
         IF (occ_unit == cp_logger_get_default_io_unit(logger)) THEN
            do_prefix = .TRUE.
            prefix = " SBE_OCC"//spin_labels(ispin)//"|"
            IF (do_vacancies) THEN
               prefix = " SBE_VAC"//spin_labels(ispin)//"|"
            END IF
         END IF

         IF (do_headers) THEN
            ALLOCATE (headers(2*n_occ + 1))

            WRITE (headers(1), '(A20)') "# Time [fs]         "
            part_labels(1) = "  Re     n"
            part_labels(2) = "  Im     n"
            DO i = 1, n_occ
               DO ipart = 1, 2
                  WRITE (headers(2*(i - 1) + ipart + 1), '(A10,I10)') &
                     part_labels(ipart), i
               END DO
            END DO

            IF (do_prefix) THEN
               CALL print_rt_file(occ_unit, headers, a_time, z_occ, xscale_opt=femtoseconds, &
                                  prefix=prefix, prefix_format=prefix_format)
            ELSE
               CALL print_rt_file(occ_unit, headers, a_time, z_occ, xscale_opt=femtoseconds)
            END IF

            DEALLOCATE (headers)
         ELSE
            IF (do_prefix) THEN
               CALL print_rt_file(occ_unit, xvals=a_time, yvals=z_occ, xscale_opt=femtoseconds, &
                                  prefix=prefix, prefix_format=prefix_format)
            ELSE
               CALL print_rt_file(occ_unit, xvals=a_time, yvals=z_occ, xscale_opt=femtoseconds)
            END IF
         END IF

         CALL cp_print_key_finished_output(occ_unit, logger, occupation_print_section)
      END DO

      DEALLOCATE (z_occ)

   END SUBROUTINE output_occupation_file
! **************************************************************************************************
!> \brief Prints the average current -- real and imaginary part for each
!> \param current The average current expectation value
!> \param time Current simulation time
!> \param current_print_section Section specifying the filename, iterations etc.
!> \param do_headers when true, prints the header to a file, defaults to false
!> \param prefix_opt line prefix when printed to the default unit, defaults to " SBE_CURRENT|"
!> \date 11.2026
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE output_current(current, time, current_print_section, do_headers, prefix_opt)
      COMPLEX(KIND=dp), DIMENSION(3), INTENT(IN)         :: current
      REAL(KIND=dp), INTENT(IN)                          :: time
      TYPE(section_vals_type), INTENT(IN)                :: current_print_section
      LOGICAL, INTENT(IN)                                :: do_headers
      CHARACTER(LEN=*), INTENT(IN), OPTIONAL             :: prefix_opt

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'output_current'
      INTEGER, PARAMETER                                 :: both_flags = 3, header_flag = 2, &
                                                            prefix_flag = 1

      CHARACTER(LEN=20), DIMENSION(7)                    :: headers
      CHARACTER(LEN=21)                                  :: prefix
      CHARACTER(LEN=5)                                   :: prefix_format
      COMPLEX(KIND=dp), DIMENSION(3, 1)                  :: yvals
      INTEGER                                            :: flags, handle, unit_nr
      REAL(KIND=dp), DIMENSION(1)                        :: times
      TYPE(cp_logger_type), POINTER                      :: logger

      CALL timeset(routineN, handle)

      ! Binary flags
      flags = 0
      ! Create the xvals array
      times(1) = time
      ! Create yvals array
      yvals(:, 1) = current(:)

      ! Check the output unit
      logger => cp_get_default_logger()
      unit_nr = cp_print_key_unit_nr(logger, current_print_section, extension=".dat")

      ! If this is the default unit, add distinguishing prefix
      IF (unit_nr == cp_logger_get_default_io_unit(logger)) THEN
         prefix = " SBE_CURRENT|"
         IF (PRESENT(prefix_opt)) prefix = prefix_opt
         WRITE (prefix_format, "(A2,I0,A1)") "(A", LEN_TRIM(prefix), ")"
         flags = IOR(flags, prefix_flag)
      END IF

      ! If headers are to be done, define them
      IF (do_headers) THEN
         headers(1) = "#          Time [fs]"
         headers(2) = "       Re(current)_x"
         headers(3) = "       Im(current)_x"
         headers(4) = "       Re(current)_y"
         headers(5) = "       Im(current)_y"
         headers(6) = "       Re(current)_z"
         headers(7) = "       Im(current)_z"
         flags = IOR(flags, header_flag)
      END IF

      ! Execute the call to print file
      SELECT CASE (flags)
      CASE (both_flags)
         CALL print_rt_file(unit_nr, xvals=times, yvals=yvals, xscale_opt=femtoseconds, &
                            prefix=prefix, prefix_format=prefix_format, headers=headers)
      CASE (header_flag)
         CALL print_rt_file(unit_nr, xvals=times, yvals=yvals, xscale_opt=femtoseconds, &
                            headers=headers)
      CASE (prefix_flag)
         CALL print_rt_file(unit_nr, xvals=times, yvals=yvals, xscale_opt=femtoseconds, &
                            prefix=prefix, prefix_format=prefix_format)
      CASE (0)
         CALL print_rt_file(unit_nr, xvals=times, yvals=yvals, xscale_opt=femtoseconds)
      CASE DEFAULT
         CPABORT("Unknown flag in output_current")
      END SELECT

      CALL cp_print_key_finished_output(unit_nr, logger, current_print_section)

      CALL timestop(handle)
   END SUBROUTINE output_current
! **************************************************************************************************
!> \brief Gathers the k-point resolved occupations from different MPI ranks and prints them to file
!> \param sbe_env SBE Environment (for parameters only)
!> \param local_occupations Explicitly passed local occupations, which are gathered on source rank
!> \param gathered_occupations Array of occupations at all kpoints, only valid on source rank
!> \param headers_opt ...
!> \param vacancy_opt ...
!> \date 08.2026
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE output_occupations_kp_file(sbe_env, local_occupations, gathered_occupations, headers_opt, &
                                         vacancy_opt)
      TYPE(sbe_env_type), INTENT(IN)                     :: sbe_env
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN), &
         POINTER                                         :: local_occupations
      COMPLEX(KIND=dp), DIMENSION(:, :, :), &
         INTENT(INOUT), POINTER                          :: gathered_occupations
      LOGICAL, INTENT(IN), OPTIONAL                      :: headers_opt, vacancy_opt

      CHARACTER(LEN=*), PARAMETER :: routineN = 'output_occupations_kp_file'
      CHARACTER(LEN=5), PARAMETER                        :: prefix_format = "(A14)"

      CHARACTER(LEN=2), DIMENSION(2)                     :: spin_labels
      CHARACTER(LEN=20), ALLOCATABLE, DIMENSION(:)       :: headers
      CHARACTER(LEN=21)                                  :: prefix
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: yvals
      COMPLEX(KIND=dp), DIMENSION(:), POINTER            :: gather_target
      INTEGER                                            :: handle, iband, ikp, ispin, n_ao, n_spin, &
                                                            nkp, occ_unit
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: kset_length_dist
      LOGICAL                                            :: do_headers, do_prefix, do_vacancies, &
                                                            is_source
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: xvals
      TYPE(cp_logger_type), POINTER                      :: logger

      CALL timeset(routineN, handle)

      n_spin = sbe_env%n_spin
      IF (n_spin /= 1 .AND. n_spin /= 2) CPABORT("Printing only implemented for n_spin=1,2")
      nkp = sbe_env%kset_nkp
      n_ao = sbe_env%n_ao
      do_headers = .FALSE.
      IF (PRESENT(headers_opt)) do_headers = headers_opt
      do_vacancies = .FALSE.
      IF (PRESENT(vacancy_opt)) do_vacancies = vacancy_opt
      is_source = (sbe_env%kpoints%para_env%mepos == sbe_env%kpoints%para_env%source)

      ! Check whether we should output or not
      logger => cp_get_default_logger()
      IF (cp_print_key_should_output(logger%iter_info, sbe_env%occ_kp_section) == 0) THEN
         CALL timestop(handle)
         RETURN
      END IF

      ! Exit and warn when no kset is provided
      IF (nkp <= 0) THEN
         CPWARN("Cannot provide k-resolved observable -- no KPOINT_SET.")
         CALL timestop(handle)
         RETURN
      END IF

      ! Determine the length distribution
      ALLOCATE (kset_length_dist(SIZE(sbe_env%kset_dist, 2)), source=0)
      DO ikp = 1, SIZE(kset_length_dist, 1)
         kset_length_dist(ikp) = sbe_env%kset_dist(2, ikp) - sbe_env%kset_dist(1, ikp) + 1
      END DO

      ! Carry out the gather
      DO ispin = 1, n_spin
         DO iband = 1, n_ao
            IF (is_source) THEN
               gather_target => gathered_occupations(:, ispin, iband)
            ELSE
               NULLIFY (gather_target)
            END IF
            CALL polymorphic_gather(local_occupations(:, ispin, iband), &
                                    gather_target, &
                                    sbe_env%kpoints%para_env, &
                                    kset_length_dist)
         END DO
      END DO

      IF (do_headers) THEN
         ! Prepare the headers
         ALLOCATE (headers(n_ao + 1))
         headers(1) = "#                ikp"
         DO iband = 1, n_ao
            WRITE (headers(iband + 1), "(A14,I6)") &
               "     occ. band", iband
         END DO
      END IF

      ALLOCATE (xvals(nkp), source=REAL(0.0, KIND=dp))
      ALLOCATE (yvals(n_ao, nkp, n_spin), source=CMPLX(0.0, 0.0, KIND=dp))
      DO ikp = 1, nkp
         xvals(ikp) = REAL(ikp, KIND=dp)
         DO iband = 1, n_ao
            DO ispin = 1, n_spin
               IF (is_source) THEN
                  IF (do_vacancies) THEN
                     yvals(iband, ikp, ispin) = CMPLX(1.0, 0.0, KIND=dp) &
                                                - gathered_occupations(ikp, ispin, iband)
                  ELSE
                     yvals(iband, ikp, ispin) = gathered_occupations(ikp, ispin, iband)
                  END IF
               END IF
            END DO
         END DO
      END DO
      ! Print the reshaped array
      spin_labels(1) = "_A"
      spin_labels(2) = "_B"
      DO ispin = 1, n_spin

         ! Open the file
         IF (do_vacancies) THEN
            occ_unit = cp_print_key_unit_nr(logger, sbe_env%occ_kp_section, &
                                            extension=spin_labels(ispin)//"_vacant.dat")
         ELSE
            occ_unit = cp_print_key_unit_nr(logger, sbe_env%occ_kp_section, &
                                            extension=spin_labels(ispin)//".dat")
         END IF

         ! Determine prefix
         do_prefix = .FALSE.
         prefix = ""
         IF (occ_unit == cp_logger_get_default_io_unit(logger)) THEN
            do_prefix = .TRUE.
            IF (do_vacancies) THEN
               prefix = " SBE_VAC_KP"//spin_labels(ispin)//"|"
            ELSE
               prefix = " SBE_OCC_KP"//spin_labels(ispin)//"|"
            END IF
         END IF

         IF (do_headers) THEN
            IF (do_prefix) THEN
               CALL print_rt_file(occ_unit, xvals=xvals, &
                                  yvals=yvals(:, :, ispin), &
                                  headers=headers, comp_opt=rt_file_comp_real, &
                                  prefix=prefix, prefix_format=prefix_format)
            ELSE
               CALL print_rt_file(occ_unit, xvals=xvals, &
                                  yvals=yvals(:, :, ispin), &
                                  headers=headers, comp_opt=rt_file_comp_real)
            END IF
            DEALLOCATE (headers)
         ELSE
            IF (do_prefix) THEN
               CALL print_rt_file(occ_unit, xvals=xvals, &
                                  yvals=yvals(:, :, ispin), &
                                  comp_opt=rt_file_comp_real, &
                                  prefix=prefix, prefix_format=prefix_format)
            ELSE
               CALL print_rt_file(occ_unit, xvals=xvals, &
                                  yvals=yvals(:, :, ispin), &
                                  comp_opt=rt_file_comp_real)
            END IF
         END IF

         CALL cp_print_key_finished_output(occ_unit, logger, sbe_env%occ_kp_section)
      END DO

      DEALLOCATE (xvals)
      DEALLOCATE (yvals)
      DEALLOCATE (kset_length_dist)

      CALL timestop(handle)
   END SUBROUTINE output_occupations_kp_file
! **************************************************************************************************
!> \brief Prints the RS KS Hamiltonian into unformatted matrix for restart
!> \param restart_section Printkey section for the restart
!> \param ham_rs The images of the Hamiltonian in RS
!> \param cell The simulation cell, stored for the compatibility check on read
!> \param particle_set The particles, positions and labels (atomic number and kind name)
!>        stored for the compatibility check on read
!> \date 08.2026
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE output_ham_rs_restart(restart_section, ham_rs, cell, particle_set)
      TYPE(section_vals_type)                            :: restart_section
      REAL(KIND=dp), DIMENSION(:, :, :, :)               :: ham_rs
      TYPE(cell_type), POINTER                           :: cell
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      CHARACTER(LEN=default_string_length), &
         ALLOCATABLE, DIMENSION(:)                       :: kind_names
      INTEGER                                            :: i_atom, i_spin, icol, irow, n_atom, &
                                                            n_img, n_spin, ncols, nrows, &
                                                            restart_unit
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atomic_numbers
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: positions
      TYPE(cp_logger_type), POINTER                      :: logger

      logger => cp_get_default_logger()
      restart_unit = cp_print_key_unit_nr(logger, restart_section, extension=".rs", &
                                          file_form="UNFORMATTED", file_position="REWIND")
      n_spin = SIZE(ham_rs, 1)
      nrows = SIZE(ham_rs, 2)
      ncols = SIZE(ham_rs, 3)
      n_img = SIZE(ham_rs, 4)
      n_atom = SIZE(particle_set)
      IF (restart_unit > 0) THEN
         ! The header contains the dimensions of the stored matrix and the number of atoms
         !  - n_spin, nrows, ncols, n_img, n_atom
         !  - present on all ranks, only io rank writes
         WRITE (restart_unit) n_spin, nrows, ncols, n_img, n_atom
         ! Followed by the cell matrix and the atomic positions (both in bohr)
         WRITE (restart_unit) cell%hmat(:, :)
         ALLOCATE (positions(3, n_atom))
         DO i_atom = 1, n_atom
            positions(:, i_atom) = particle_set(i_atom)%r(:)
         END DO
         WRITE (restart_unit) positions(:, :)
         DEALLOCATE (positions)
         ! Followed by the atomic labels - atomic numbers and kind names
         ! Distinguishes exchanges of atoms on identical positions
         ALLOCATE (atomic_numbers(n_atom), kind_names(n_atom))
         DO i_atom = 1, n_atom
            CALL get_atomic_kind(particle_set(i_atom)%atomic_kind, z=atomic_numbers(i_atom), &
                                 name=kind_names(i_atom))
         END DO
         WRITE (restart_unit) atomic_numbers(:)
         WRITE (restart_unit) kind_names(:)
         DEALLOCATE (atomic_numbers, kind_names)
         ! rs matrices are also present on every rank, can output just on the io rank
         ! Note - records must be less than 2G, since record header is I4
         DO i_spin = 1, n_spin
            DO irow = 1, nrows
               DO icol = 1, ncols
                  WRITE (restart_unit) ham_rs(i_spin, irow, icol, :)
               END DO
            END DO
         END DO
      END IF
      CALL cp_print_key_finished_output(restart_unit, logger, restart_section)
   END SUBROUTINE output_ham_rs_restart
! **************************************************************************************************
!> \brief Reads the RS KS Hamiltonian from the unformatted restart file
!> \param restart_section Printkey section for the restart
!> \param ham_rs Target for the RS Hamiltonian images read from the restart file
!> \param cell The current simulation cell, compared to the one stored in the file
!> \param particle_set The current particles, positions and labels (atomic number and kind name)
!>        compared to the ones stored in the file
!> \param error Report if the reading is not possible/results in an error
!>              0 - success, 1 - file not found, 2 - mismatched dimensions or unreadable header,
!>              3 - mismatched cell, 4 - mismatched atomic positions, 5 - mismatched atomic labels
!> \date 08.2026
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE read_ham_rs_restart(restart_section, ham_rs, cell, particle_set, error)
      TYPE(section_vals_type), POINTER                   :: restart_section
      REAL(KIND=dp), DIMENSION(:, :, :, :)               :: ham_rs
      TYPE(cell_type), POINTER                           :: cell
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      INTEGER                                            :: error

      REAL(KIND=dp), PARAMETER                           :: geometry_eps = 1.0E-6_dp

      CHARACTER(LEN=default_path_length)                 :: filename
      CHARACTER(LEN=default_string_length)               :: kind_name
      CHARACTER(LEN=default_string_length), &
         ALLOCATABLE, DIMENSION(:)                       :: kind_names
      INTEGER :: atomic_number, i_atom, i_spin, icol, io_stat, irow, n_atom, n_img, n_spin, ncols, &
         nrows, restart_unit, target_n_atom, target_n_img, target_n_spin, target_ncols, &
         target_nrows
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atomic_numbers
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: positions
      REAL(KIND=dp), DIMENSION(3, 3)                     :: hmat
      TYPE(cp_logger_type), POINTER                      :: logger

      logger => cp_get_default_logger()
      error = 0

      ! Check whether the file exists
      filename = cp_print_key_generate_filename(logger, restart_section, extension=".rs", &
                                                my_local=.FALSE.)
      IF (.NOT. file_exists(filename)) THEN
         error = 1
         RETURN
      END IF

      ! The file exists - read header and figure out whether we are compatible
      restart_unit = cp_print_key_unit_nr(logger, restart_section, extension=".rs", &
                                          file_form="UNFORMATTED", file_position="REWIND", file_action="READ")

      target_n_spin = SIZE(ham_rs, 1)
      target_nrows = SIZE(ham_rs, 2)
      target_ncols = SIZE(ham_rs, 3)
      target_n_img = SIZE(ham_rs, 4)
      target_n_atom = SIZE(particle_set)
      n_spin = 0
      nrows = 0
      ncols = 0
      n_img = 0
      n_atom = 0
      io_stat = 0
      ! Read the header on io rank only
      ! Failed read (e.g. file in an older format) results in a mismatch
      IF (restart_unit > 0) THEN
         READ (restart_unit, IOSTAT=io_stat) n_spin, nrows, ncols, n_img, n_atom
      END IF
      ! Broadcast to other ranks
      CALL logger%para_env%bcast(io_stat, logger%para_env%source)
      CALL logger%para_env%bcast(n_spin, logger%para_env%source)
      CALL logger%para_env%bcast(nrows, logger%para_env%source)
      CALL logger%para_env%bcast(ncols, logger%para_env%source)
      CALL logger%para_env%bcast(n_img, logger%para_env%source)
      CALL logger%para_env%bcast(n_atom, logger%para_env%source)
      ! The comparison is done on all ranks
      IF (io_stat /= 0 .OR. target_n_spin /= n_spin .OR. target_nrows /= nrows .OR. &
          target_ncols /= ncols .OR. target_n_img /= n_img .OR. target_n_atom /= n_atom) THEN
         error = 2
      END IF

      ! Compare the cell
      IF (error == 0) THEN
         hmat(:, :) = 0.0_dp
         IF (restart_unit > 0) READ (restart_unit, IOSTAT=io_stat) hmat(:, :)
         CALL logger%para_env%bcast(io_stat, logger%para_env%source)
         CALL logger%para_env%bcast(hmat, logger%para_env%source)
         IF (io_stat /= 0) THEN
            error = 2
         ELSE IF (ANY(ABS(hmat(:, :) - cell%hmat(:, :)) > geometry_eps)) THEN
            error = 3
         END IF
      END IF

      ! Compare the atomic positions
      IF (error == 0) THEN
         ALLOCATE (positions(3, n_atom))
         positions(:, :) = 0.0_dp
         IF (restart_unit > 0) READ (restart_unit, IOSTAT=io_stat) positions(:, :)
         CALL logger%para_env%bcast(io_stat, logger%para_env%source)
         CALL logger%para_env%bcast(positions, logger%para_env%source)
         IF (io_stat /= 0) THEN
            error = 2
         ELSE
            DO i_atom = 1, n_atom
               IF (ANY(ABS(positions(:, i_atom) - particle_set(i_atom)%r(:)) > geometry_eps)) THEN
                  error = 4
                  EXIT
               END IF
            END DO
         END IF
         DEALLOCATE (positions)
      END IF

      ! Compare the atomic labels - atomic numbers and kind names
      IF (error == 0) THEN
         ALLOCATE (atomic_numbers(n_atom), kind_names(n_atom))
         atomic_numbers(:) = 0
         kind_names(:) = ""
         IF (restart_unit > 0) THEN
            READ (restart_unit, IOSTAT=io_stat) atomic_numbers(:)
            IF (io_stat == 0) READ (restart_unit, IOSTAT=io_stat) kind_names(:)
         END IF
         CALL logger%para_env%bcast(io_stat, logger%para_env%source)
         CALL logger%para_env%bcast(atomic_numbers, logger%para_env%source)
         CALL logger%para_env%bcast(kind_names, logger%para_env%source)
         IF (io_stat /= 0) THEN
            error = 2
         ELSE
            DO i_atom = 1, n_atom
               CALL get_atomic_kind(particle_set(i_atom)%atomic_kind, z=atomic_number, name=kind_name)
               IF (atomic_numbers(i_atom) /= atomic_number .OR. kind_names(i_atom) /= kind_name) THEN
                  error = 5
                  EXIT
               END IF
            END DO
         END IF
         DEALLOCATE (atomic_numbers, kind_names)
      END IF

      ! The data should be compatible, proceed with the read on io rank
      IF (error == 0) THEN
         DO i_spin = 1, n_spin
            DO irow = 1, nrows
               DO icol = 1, ncols
                  IF (restart_unit > 0) READ (restart_unit) ham_rs(i_spin, irow, icol, :)
                  ! Broadcast to other ranks
                  CALL logger%para_env%bcast(ham_rs(i_spin, irow, icol, :), logger%para_env%source)
               END DO
            END DO
         END DO
      END IF
      CALL cp_print_key_finished_output(restart_unit, logger, restart_section)
   END SUBROUTINE read_ham_rs_restart

! **************************************************************************************************
!> \brief Prepares the arrays for logging bandstructure during initial density matrix setup
!> \param n_spin number of spin species
!> \param n_mo number of molecular orbitals
!> \param kset_dist Distribution over the KPOINT_SET subset (which is used for bandstructure)
!> \param kset_nkp ...
!> \param kpoints kpoints type, including valid para_env
!> \param local_eigvals energies at given mpi-local kpoints, allocated here
!> \param global_eigvals array of energies for all kset kpoints, allocated here only on source
!> \date 11.2026
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE prepare_bandstructure(n_spin, n_mo, kset_dist, kset_nkp, kpoints, local_eigvals, global_eigvals)
      INTEGER, INTENT(IN)                                :: n_spin, n_mo
      INTEGER, DIMENSION(:, :), INTENT(IN)               :: kset_dist
      INTEGER, INTENT(IN)                                :: kset_nkp
      TYPE(kpoint_type)                                  :: kpoints
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :), &
         INTENT(OUT)                                     :: local_eigvals
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(OUT), &
         POINTER                                         :: global_eigvals

      INTEGER                                            :: local_nkp, mepos

      mepos = kpoints%para_env%mepos + 1

      local_nkp = kset_dist(2, mepos) - kset_dist(1, mepos) + 1

      ! Contiguous in the first dimension
      ALLOCATE (local_eigvals(local_nkp, n_mo, n_spin), source=0.0_dp)

      NULLIFY (global_eigvals)
      IF (kpoints%para_env%mepos == kpoints%para_env%source) THEN
         ! Allocate the global eigvals as well
         ALLOCATE (global_eigvals(kset_nkp, n_mo, n_spin), source=0.0_dp)
      END IF
   END SUBROUTINE prepare_bandstructure
! **************************************************************************************************
!> \brief Prints the initial bandstructure before propagation
!> \param bandstructure_section The printkey section for bandstructure printing
!> \param kpoints kpoints type, including valid para_env
!> \param kset_dist Distribution over the KPOINT_SET subset (which is used for bandstructure)
!> \param xkp kpoint coordinates for kpoints in kset (in kset indexing)
!> \param local_eigvals energies at given mpi-local kpoints, populated elsewhere
!> \param global_eigvals array of energies for all kset kpoints, allocated only on source
!> \date 11.2026
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE print_bandstructure(bandstructure_section, &
                                  kpoints, kset_dist, xkp, local_eigvals, global_eigvals)
      TYPE(section_vals_type), POINTER                   :: bandstructure_section
      TYPE(kpoint_type)                                  :: kpoints
      INTEGER, DIMENSION(:, :)                           :: kset_dist
      REAL(KIND=dp), DIMENSION(:, :)                     :: xkp
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :), &
         INTENT(INOUT)                                   :: local_eigvals
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(INOUT), &
         POINTER                                         :: global_eigvals

      INTEGER                                            :: i, j, k, n_mo, n_spin, nkp, unit_nr
      REAL(KIND=dp), DIMENSION(:), POINTER               :: gather_target
      TYPE(cp_logger_type), POINTER                      :: logger

      ! If no output, return
      logger => cp_get_default_logger()
      IF (cp_print_key_should_output(logger%iter_info, bandstructure_section) == 0) THEN
         ! Deallocate arrays
         DEALLOCATE (local_eigvals)
         IF (ASSOCIATED(global_eigvals)) DEALLOCATE (global_eigvals)
         RETURN
      END IF

      n_spin = SIZE(local_eigvals, 3)
      n_mo = SIZE(local_eigvals, 2)

      DO k = 1, n_spin
         DO j = 1, n_mo
            IF (kpoints%para_env%mepos == kpoints%para_env%source) THEN
               gather_target => global_eigvals(:, j, k)
            ELSE
               NULLIFY (gather_target)
            END IF
            CALL polymorphic_gather(local_eigvals(:, j, k), &
                                    gather_target, &
                                    kpoints%para_env, &
                                    kset_dist)
         END DO
      END DO

      ! Global eigvals now valid on source rank
      unit_nr = cp_print_key_unit_nr(logger, bandstructure_section, extension=".dat", file_position="REWIND")

      IF (unit_nr > 0) THEN
         WRITE (unit_nr, "(A10,A14,A14,A14,A5,A11,A20)") "# kp index", "k_x [b_x]", "k_y [b_y]", "k_z [b_z]", &
            "spin", "band index", "energy [eV]"

         nkp = SIZE(global_eigvals, 1)

         DO i = 1, nkp
            DO j = 1, n_mo
               DO k = 1, n_spin
                  WRITE (unit_nr, "(I10,E14.6E2,E14.6E2,E14.6E2,I5,I11,E20.8E3)") &
                     i, xkp(:, i), k, j, global_eigvals(i, j, k)*evolt
               END DO
            END DO
         END DO
         CALL cp_print_key_finished_output(unit_nr, logger, bandstructure_section)

         DEALLOCATE (global_eigvals)
      END IF

      DEALLOCATE (local_eigvals)
   END SUBROUTINE print_bandstructure
! **************************************************************************************************
!> \brief Prints various updated about the current loop
!> \param sbe_env SBE environment
!> \param max_nonidempot Maximum idempotency deviation within the kpoints controlled by this rank
!> \date 09.2026
!> \author Stepan Marek
!> \note The idempotency is given as argument since it requires S matrix, which is only kept on a
!>       per-kpoint basis. Hence, the maximum deviation is calculated during the propagation step,
!>       in order to not recalculate S matrix at each kpoint
! **************************************************************************************************
   SUBROUTINE output_run_info(sbe_env, max_nonidempot)
      TYPE(sbe_env_type), INTENT(IN)                     :: sbe_env
      REAL(KIND=dp), INTENT(INOUT)                       :: max_nonidempot

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'output_run_info'

      INTEGER                                            :: handle, ikp_local, ispin, unit_nr
      REAL(KIND=dp)                                      :: buffer, max_herm, total_n
      TYPE(cp_logger_type), POINTER                      :: logger

      ! Get the logger
      logger => cp_get_default_logger()

      ! Only proceed if the print-key should output
      IF (cp_print_key_should_output(logger%iter_info, sbe_env%run_info_section) == 0) RETURN

      CALL timeset(routineN, handle)

      ! Get the output unit
      unit_nr = cp_print_key_unit_nr(logger, sbe_env%run_info_section, extension=".runinfo")

      ! Determine the Hermiticity deviation
      ! NOTE : Hermiticity deviation is from starting (not propagated) density
      ! Within this rank
      max_herm = 0.0_dp
      DO ispin = 1, sbe_env%n_spin
         DO ikp_local = 1, sbe_env%local_nkp
            buffer = nonherm_metric(sbe_env%densmat(ispin, :, :, ikp_local))
            IF (buffer > max_herm) max_herm = buffer
         END DO
      END DO

      ! Across all ranks
      CALL sbe_env%kpoints%para_env%max(max_herm)
      CALL sbe_env%kpoints%para_env%max(max_nonidempot)

      ! Get the total number of electrons
      total_n = 0.0_dp
      IF (sbe_env%integrand_nkp > 0) THEN
         DO ispin = 1, sbe_env%n_spin

            ! Scale by spin degeneracy
            total_n = total_n + REAL(SUM(sbe_env%occ_numbers(ispin, :)), KIND=dp) &
                      *REAL(3 - sbe_env%n_spin, KIND=dp)

         END DO
      END IF

      ! Proceed to printing
      IF (unit_nr > 0) WRITE (unit_nr, "(A15,I12,A6,"//dformat//",A7,"//dformat//")") &
         " SBE| Timestep ", sbe_env%sim_step, &
         " time ", sbe_env%sim_time*femtoseconds, &
         " dN ", total_n - REAL(sbe_env%n_elec_ref, KIND=dp)
      IF (unit_nr > 0) WRITE (unit_nr, "(A20,"//dformat//",A20,"//dformat//")") &
         " SBE| idempot. dev. ", max_nonidempot, &
         " herm. dev. ", max_herm

      CALL cp_print_key_finished_output(unit_nr, logger, sbe_env%run_info_section)

      CALL timestop(handle)
   END SUBROUTINE output_run_info
END MODULE sbe_io
