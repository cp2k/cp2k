!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Calculation and writing of density of  states
!> \par History
!>      -
!> \author JGH
! **************************************************************************************************
MODULE qs_dos
   USE cp_array_utils,                  ONLY: cp_1d_r_p_type
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_get_default_io_unit,&
                                              cp_logger_type
   USE cp_output_handling,              ONLY: cp_p_file,&
                                              cp_print_key_finished_output,&
                                              cp_print_key_should_output,&
                                              cp_print_key_unit_nr
   USE input_section_types,             ONLY: section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: default_string_length,&
                                              dp
   USE kpoint_types,                    ONLY: kpoint_release,&
                                              kpoint_type
   USE message_passing,                 ONLY: mp_para_env_type
   USE qs_band_structure,               ONLY: calculate_kp_orbitals
   USE qs_dos_utils,                    ONLY: &
        add_broadened_peak, broadening_cutoff, dos_density_scale, dos_energy_label, &
        dos_energy_scale, dos_energy_unit_ev, dos_energy_zero_absolute, dos_energy_zero_auto, &
        dos_energy_zero_hoco, dos_energy_zero_label, dos_resolve_energy_zero, write_broadening_info
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_mo_types,                     ONLY: get_mo_set,&
                                              mo_set_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'qs_dos'

   PUBLIC :: calculate_dos, calculate_dos_kp

! **************************************************************************************************

CONTAINS

! **************************************************************************************************
!> \brief Compute and write density of states
!> \param mos ...
!> \param dft_section ...
!> \param unoccupied_evals ...
!> \param smearing_enabled ...
!> \param write_curve_output ...
!> \date    26.02.2008
!> \par History:
!> \author  JGH
!> \version 1.0
! **************************************************************************************************
   SUBROUTINE calculate_dos(mos, dft_section, unoccupied_evals, smearing_enabled, write_curve_output)

      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(section_vals_type), POINTER                   :: dft_section
      TYPE(cp_1d_r_p_type), DIMENSION(:), OPTIONAL, &
         POINTER                                         :: unoccupied_evals
      LOGICAL, INTENT(IN), OPTIONAL                      :: smearing_enabled, write_curve_output

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'calculate_dos'

      CHARACTER(LEN=16)                                  :: energy_label
      CHARACTER(LEN=20)                                  :: fmtstr_data
      CHARACTER(LEN=32)                                  :: zero_label
      CHARACTER(LEN=default_string_length)               :: my_act, my_pos
      INTEGER :: broaden_type, energy_unit, energy_zero, handle, i, iounit, ispin, iterstep, iv, &
         iw, ndigits, nhist, nmo(2), nspins, nstates(2), nvirt(2), resolved_energy_zero
      LOGICAL                                            :: append, do_broaden, &
                                                            fractional_occupation, ionode, &
                                                            should_output, smear_on
      REAL(KIND=dp) :: broaden_cutoff, broaden_width, de, density_factor, e1, e2, e_fermi(2), &
         emax, emin, energy_factor, energy_ref(2), ev_factor, eval, hoco(2), out_density, out_occ, &
         voigt_mixing
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: ehist, hist, occval
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eigenvalues, occupation_numbers
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(mo_set_type), POINTER                         :: mo_set

      NULLIFY (logger)
      logger => cp_get_default_logger()
      ionode = logger%para_env%is_source()
      should_output = BTEST(cp_print_key_should_output(logger%iter_info, dft_section, &
                                                       "PRINT%DOS"), cp_p_file)
      iounit = cp_logger_get_default_io_unit(logger)
      IF ((.NOT. should_output)) RETURN

      CALL timeset(routineN, handle)
      iterstep = logger%iter_info%iteration(logger%iter_info%n_rlevel)

      IF (iounit > 0) WRITE (UNIT=iounit, FMT='(/,(T3,A,T61,I10))') &
         " Calculate DOS at iteration step ", iterstep

      CALL section_vals_val_get(dft_section, "PRINT%DOS%DELTA_E", r_val=de)
      CALL section_vals_val_get(dft_section, "PRINT%DOS%APPEND", l_val=append)
      CALL section_vals_val_get(dft_section, "PRINT%DOS%NDIGITS", i_val=ndigits)
      CALL section_vals_val_get(dft_section, "PRINT%DOS%CURVE%ENERGY_UNIT", i_val=energy_unit)
      CALL section_vals_val_get(dft_section, "PRINT%DOS%CURVE%ENERGY_ZERO", i_val=energy_zero)
      CALL section_vals_val_get(dft_section, "PRINT%DOS%CURVE%BROADEN%TYPE", i_val=broaden_type)
      CALL section_vals_val_get(dft_section, "PRINT%DOS%CURVE%BROADEN%WIDTH", r_val=broaden_width)
      CALL section_vals_val_get(dft_section, "PRINT%DOS%CURVE%BROADEN%VOIGT_MIXING", r_val=voigt_mixing)
      IF (append .AND. iterstep > 1) THEN
         my_pos = "APPEND"
      ELSE
         my_pos = "REWIND"
      END IF
      ndigits = MIN(MAX(ndigits, 1), 10)
      IF (PRESENT(write_curve_output)) THEN
         IF (write_curve_output .AND. de <= 0.0_dp) THEN
            CPWARN("Broadened DOS output requires DELTA_E > 0 and will be skipped")
            CALL timestop(handle)
            RETURN
         END IF
         IF (write_curve_output .AND. broaden_width <= 0.0_dp) THEN
            CPWARN("Broadened DOS output requires a finite WIDTH and will be skipped")
            CALL timestop(handle)
            RETURN
         END IF
      END IF
      do_broaden = .FALSE.
      IF (PRESENT(write_curve_output)) do_broaden = write_curve_output
      do_broaden = do_broaden .AND. (broaden_width > 0.0_dp)
      IF (do_broaden) de = MAX(de, 0.00001_dp)

      emin = 1.e10_dp
      emax = -1.e10_dp
      nspins = SIZE(mos)
      nmo(:) = 0
      nvirt(:) = 0
      nstates(:) = 0
      hoco(:) = -HUGE(0.0_dp)
      fractional_occupation = .FALSE.
      smear_on = .FALSE.
      IF (PRESENT(smearing_enabled)) smear_on = smearing_enabled

      DO ispin = 1, nspins
         mo_set => mos(ispin)
         CALL get_mo_set(mo_set=mo_set, nmo=nmo(ispin), mu=e_fermi(ispin))
         eigenvalues => mo_set%eigenvalues
         occupation_numbers => mo_set%occupation_numbers
         DO i = 1, nmo(ispin)
            IF (occupation_numbers(i) > 1.0e-10_dp) hoco(ispin) = MAX(hoco(ispin), eigenvalues(i))
            IF (ABS(occupation_numbers(i) - REAL(NINT(occupation_numbers(i)), KIND=dp)) > &
                1.0e-8_dp) fractional_occupation = .TRUE.
         END DO
         IF (hoco(ispin) < -0.5_dp*HUGE(0.0_dp)) hoco(ispin) = e_fermi(ispin)
         IF (PRESENT(unoccupied_evals)) THEN
            IF (ASSOCIATED(unoccupied_evals(ispin)%array)) nvirt(ispin) = SIZE(unoccupied_evals(ispin)%array)
         END IF
         nstates(ispin) = nmo(ispin) + nvirt(ispin)
         e1 = MINVAL(eigenvalues(1:nmo(ispin)))
         e2 = MAXVAL(eigenvalues(1:nmo(ispin)))
         IF (nvirt(ispin) > 0) THEN
            e1 = MIN(e1, MINVAL(unoccupied_evals(ispin)%array(1:nvirt(ispin))))
            e2 = MAX(e2, MAXVAL(unoccupied_evals(ispin)%array(1:nvirt(ispin))))
         END IF
         emin = MIN(emin, e1)
         emax = MAX(emax, e2)
      END DO

      IF (do_broaden) THEN
         broaden_cutoff = broadening_cutoff(broaden_type, broaden_width)
         emin = emin - broaden_cutoff
         emax = emax + broaden_cutoff
         nhist = NINT((emax - emin)/de) + 1
         ALLOCATE (hist(nhist, nspins), occval(nhist, nspins), ehist(nhist, nspins))
         hist = 0.0_dp
         occval = 0.0_dp
         ehist = 0.0_dp
         DO ispin = 1, nspins
            mo_set => mos(ispin)
            occupation_numbers => mo_set%occupation_numbers
            eigenvalues => mo_set%eigenvalues
            DO i = 1, nmo(ispin)
               CALL add_broadened_peak(hist(:, ispin), occval(:, ispin), emin, de, eigenvalues(i), &
                                       occupation_numbers(i), 1.0_dp, broaden_type, broaden_width, &
                                       voigt_mixing)
            END DO
            DO i = 1, nvirt(ispin)
               CALL add_broadened_peak(hist(:, ispin), occval(:, ispin), emin, de, &
                                       unoccupied_evals(ispin)%array(i), 0.0_dp, 1.0_dp, &
                                       broaden_type, broaden_width, voigt_mixing)
            END DO
         END DO
         DO i = 1, nhist
            ehist(i, 1:nspins) = emin + (i - 1)*de
         END DO
      ELSE IF (de > 0.0_dp) THEN
         nhist = NINT((emax - emin)/de) + 1
         ALLOCATE (hist(nhist, nspins), occval(nhist, nspins), ehist(nhist, nspins))
         hist = 0.0_dp
         occval = 0.0_dp
         ehist = 0.0_dp
         DO ispin = 1, nspins
            mo_set => mos(ispin)
            occupation_numbers => mo_set%occupation_numbers
            eigenvalues => mo_set%eigenvalues
            DO i = 1, nmo(ispin)
               eval = eigenvalues(i) - emin
               iv = NINT(eval/de) + 1
               CPASSERT((iv > 0) .AND. (iv <= nhist))
               hist(iv, ispin) = hist(iv, ispin) + 1.0_dp
               occval(iv, ispin) = occval(iv, ispin) + occupation_numbers(i)
            END DO
            DO i = 1, nvirt(ispin)
               eval = unoccupied_evals(ispin)%array(i) - emin
               iv = NINT(eval/de) + 1
               CPASSERT((iv > 0) .AND. (iv <= nhist))
               hist(iv, ispin) = hist(iv, ispin) + 1.0_dp
            END DO
            hist(:, ispin) = hist(:, ispin)/REAL(nstates(ispin), KIND=dp)
         END DO
         DO i = 1, nhist
            ehist(i, 1:nspins) = emin + (i - 1)*de
         END DO
      ELSE
         nhist = MAXVAL(nstates)
         ALLOCATE (hist(nhist, nspins), occval(nhist, nspins), ehist(nhist, nspins))
         hist = 0.0_dp
         occval = 0.0_dp
         ehist = 0.0_dp
         DO ispin = 1, nspins
            mo_set => mos(ispin)
            occupation_numbers => mo_set%occupation_numbers
            eigenvalues => mo_set%eigenvalues
            DO i = 1, nmo(ispin)
               ehist(i, ispin) = eigenvalues(i)
               hist(i, ispin) = 1.0_dp
               occval(i, ispin) = occupation_numbers(i)
            END DO
            DO i = 1, nvirt(ispin)
               ehist(nmo(ispin) + i, ispin) = unoccupied_evals(ispin)%array(i)
               hist(nmo(ispin) + i, ispin) = 1.0_dp
            END DO
            hist(:, ispin) = hist(:, ispin)/REAL(nstates(ispin), KIND=dp)
         END DO
      END IF

      resolved_energy_zero = dos_resolve_energy_zero(energy_zero, smear_on, fractional_occupation)
      SELECT CASE (resolved_energy_zero)
      CASE (dos_energy_zero_absolute)
         energy_ref(:) = 0.0_dp
      CASE (dos_energy_zero_hoco)
         energy_ref(:) = MAXVAL(hoco(1:nspins))
      CASE DEFAULT
         energy_ref(:) = MAXVAL(e_fermi(1:nspins))
      END SELECT
      IF (.NOT. do_broaden) energy_ref(:) = 0.0_dp
      energy_factor = MERGE(dos_energy_scale(energy_unit), 1.0_dp, do_broaden)
      density_factor = MERGE(dos_density_scale(energy_unit), 1.0_dp, do_broaden)
      energy_label = dos_energy_label(MERGE(energy_unit, 1, do_broaden))
      zero_label = dos_energy_zero_label(resolved_energy_zero)
      IF (energy_zero == dos_energy_zero_auto) zero_label = "AUTO -> "//TRIM(zero_label)
      ev_factor = dos_energy_scale(dos_energy_unit_ev)

      my_act = "WRITE"
      IF (do_broaden) THEN
         iw = cp_print_key_unit_nr(logger, dft_section, "PRINT%DOS", &
                                   extension=".dos", file_position=my_pos, file_action=my_act, &
                                   file_form="FORMATTED", middle_name="curve")
      ELSE
         iw = cp_print_key_unit_nr(logger, dft_section, "PRINT%DOS", &
                                   extension=".dos", file_position=my_pos, file_action=my_act, &
                                   file_form="FORMATTED")
      END IF
      IF (iw > 0) THEN
         WRITE (UNIT=iw, FMT="(A,I0)") "# DOS at iteration step i = ", iterstep
         IF (nspins == 2) THEN
            WRITE (UNIT=iw, FMT="(A,2F12.6,A,2F12.6,A)") &
               "# E(Fermi) = ", e_fermi(1:2), " a.u. = ", e_fermi(1:2)*ev_factor, " eV"
            WRITE (UNIT=iw, FMT="(A,2F12.6,A,2F12.6,A)") &
               "# E(HOCO)  = ", hoco(1:2), " a.u. = ", hoco(1:2)*ev_factor, " eV"
            IF (do_broaden) THEN
               WRITE (UNIT=iw, FMT="(A,A)") "# Energy zero: ", TRIM(zero_label)
               CALL write_broadening_info(iw, broaden_type, broaden_width, voigt_mixing)
            END IF
            IF (do_broaden .OR. de > 0.0_dp) THEN
               WRITE (UNIT=iw, FMT="(A,A,A)") "#  "//TRIM(energy_label)//"  Alpha_Density    Occupation", &
                  "    Beta_Density     Occupation"
               WRITE (UNIT=fmtstr_data, FMT="(A,I0,A)") "(F15.8,4F20.", ndigits, ")"
            ELSE
               WRITE (UNIT=iw, FMT="(A,A,A)") "#  "//TRIM(energy_label)//"  Alpha_Density    Occupation", &
                  "    "//TRIM(energy_label), "  Beta_Density     Occupation"
               WRITE (UNIT=fmtstr_data, FMT="(A,I0,A)") "(2(F15.8,2F20.", ndigits, "))"
            END IF
         ELSE
            WRITE (UNIT=iw, FMT="(A,F12.6,A,F12.6,A)") &
               "# E(Fermi) = ", e_fermi(1), " a.u. = ", e_fermi(1)*ev_factor, " eV"
            WRITE (UNIT=iw, FMT="(A,F12.6,A,F12.6,A)") &
               "# E(HOCO)  = ", hoco(1), " a.u. = ", hoco(1)*ev_factor, " eV"
            IF (do_broaden) THEN
               WRITE (UNIT=iw, FMT="(A,A)") "# Energy zero: ", TRIM(zero_label)
               CALL write_broadening_info(iw, broaden_type, broaden_width, voigt_mixing)
            END IF
            WRITE (UNIT=iw, FMT="(A,A)") "# "//TRIM(energy_label), "       Density     Occupation"
            ! (F15.8,2F20.ndigits)
            WRITE (UNIT=fmtstr_data, FMT="(A,I0,A)") "(F15.8,2F20.", ndigits, ")"
         END IF
         DO i = 1, nhist
            IF (nspins == 2) THEN
               IF (do_broaden) THEN
                  eval = (ehist(i, 1) - energy_ref(1))*energy_factor
                  WRITE (UNIT=iw, FMT=fmtstr_data) eval, hist(i, 1)*density_factor, &
                     occval(i, 1)*density_factor, hist(i, 2)*density_factor, &
                     occval(i, 2)*density_factor
               ELSE IF (de > 0.0_dp) THEN
                  IF (hist(i, 1) == 0.0_dp .AND. occval(i, 1) == 0.0_dp .AND. &
                      hist(i, 2) == 0.0_dp .AND. occval(i, 2) == 0.0_dp) CYCLE
                  eval = ehist(i, 1)
                  WRITE (UNIT=iw, FMT=fmtstr_data) eval, hist(i, 1), occval(i, 1), &
                     hist(i, 2), occval(i, 2)
               ELSE
                  e1 = ehist(i, 1)
                  e2 = ehist(i, 2)
                  WRITE (UNIT=iw, FMT=fmtstr_data) e1, hist(i, 1), occval(i, 1), &
                     e2, hist(i, 2), occval(i, 2)
               END IF
            ELSE
               eval = (ehist(i, 1) - energy_ref(1))*energy_factor
               ! fmtstr_data == "(F15.8,2F20.xx)"
               IF (do_broaden) THEN
                  out_density = hist(i, 1)*density_factor
                  out_occ = occval(i, 1)*density_factor
               ELSE
                  out_density = hist(i, 1)
                  out_occ = occval(i, 1)
                  IF (out_density == 0.0_dp .AND. out_occ == 0.0_dp) CYCLE
               END IF
               WRITE (UNIT=iw, FMT=fmtstr_data) eval, out_density, out_occ
            END IF
         END DO
      END IF
      CALL cp_print_key_finished_output(iw, logger, dft_section, "PRINT%DOS")
      DEALLOCATE (hist, occval, ehist)

      CALL timestop(handle)

   END SUBROUTINE calculate_dos

! **************************************************************************************************
!> \brief Compute and write density of states (kpoints)
!> \param qs_env ...
!> \param dft_section ...
!> \param write_curve_output ...
!> \date    26.02.2008
!> \par History:
!> \author  JGH
!> \version 1.0
! **************************************************************************************************
   SUBROUTINE calculate_dos_kp(qs_env, dft_section, write_curve_output)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(section_vals_type), POINTER                   :: dft_section
      LOGICAL, INTENT(IN), OPTIONAL                      :: write_curve_output

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'calculate_dos_kp'

      CHARACTER(LEN=16)                                  :: energy_label, fmtstr_data
      CHARACTER(LEN=32)                                  :: zero_label
      CHARACTER(LEN=default_string_length)               :: err, my_act, my_pos
      INTEGER :: broaden_type, energy_unit, energy_zero, fractional_occupation_int, handle, i, ik, &
         iounit, ispin, iterstep, iv, iw, ndigits, nhist, nmo(2), nmo_kp, nspins, &
         resolved_energy_zero
      INTEGER, DIMENSION(:), POINTER                     :: nkp_grid
      LOGICAL                                            :: append, do_broaden, explicit, &
                                                            fractional_occupation, ionode, &
                                                            should_output
      REAL(KIND=dp) :: broaden_cutoff, broaden_width, de, density_factor, e1, e2, e_fermi(2), &
         emax, emin, energy_factor, energy_ref(2), ev_factor, eval, hoco(2), out_density, out_occ, &
         voigt_mixing, wkp
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: ehist, hist, occval
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eigenvalues, occupation_numbers
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(mo_set_type), POINTER                         :: mo_set
      TYPE(mp_para_env_type), POINTER                    :: para_env

      NULLIFY (logger, kpoints)
      logger => cp_get_default_logger()
      ionode = logger%para_env%is_source()
      should_output = BTEST(cp_print_key_should_output(logger%iter_info, dft_section, &
                                                       "PRINT%DOS"), cp_p_file)
      iounit = cp_logger_get_default_io_unit(logger)
      IF ((.NOT. should_output)) RETURN

      CALL timeset(routineN, handle)
      iterstep = logger%iter_info%iteration(logger%iter_info%n_rlevel)

      ! check whether the user requested a different MP grid for the DOS
      CALL section_vals_val_get(dft_section, "PRINT%DOS%MP_GRID", i_vals=nkp_grid, explicit=explicit)

      IF (explicit) THEN
         ! make sure is a valid grid
         DO i = 1, 3
            IF (nkp_grid(i) < 1) THEN
               WRITE (UNIT=err, FMT='(T4,A,I3,A,I1)') &
                  "Invalid kpoint grid for DOS ", nkp_grid(i), " in dimension ", i
               CPABORT(TRIM(err))
            END IF
         END DO
         ! calculate orbitals and energies
         CALL calculate_kp_orbitals(qs_env, kpoints, "MONKHORST-PACK", 0, nkp_grid)
      ELSE
         ! use the kpoints from the environment
         CALL get_qs_env(qs_env, kpoints=kpoints)
      END IF

      IF (iounit > 0) WRITE (UNIT=iounit, FMT='(/,(T3,A,T61,I10))') &
         " Calculate DOS at iteration step ", iterstep
      IF (iounit > 0) WRITE (UNIT=iounit, FMT='((T3,A,3I3,A))') &
         " Using a", kpoints%nkp_grid(:), ' '//TRIM(kpoints%kp_scheme)//' grid'

      CALL section_vals_val_get(dft_section, "PRINT%DOS%DELTA_E", r_val=de)
      CALL section_vals_val_get(dft_section, "PRINT%DOS%APPEND", l_val=append)
      CALL section_vals_val_get(dft_section, "PRINT%DOS%NDIGITS", i_val=ndigits)
      CALL section_vals_val_get(dft_section, "PRINT%DOS%CURVE%ENERGY_UNIT", i_val=energy_unit)
      CALL section_vals_val_get(dft_section, "PRINT%DOS%CURVE%ENERGY_ZERO", i_val=energy_zero)
      CALL section_vals_val_get(dft_section, "PRINT%DOS%CURVE%BROADEN%TYPE", i_val=broaden_type)
      CALL section_vals_val_get(dft_section, "PRINT%DOS%CURVE%BROADEN%WIDTH", r_val=broaden_width)
      CALL section_vals_val_get(dft_section, "PRINT%DOS%CURVE%BROADEN%VOIGT_MIXING", r_val=voigt_mixing)
      IF (append .AND. iterstep > 1) THEN
         my_pos = "APPEND"
      ELSE
         my_pos = "REWIND"
      END IF
      ndigits = MIN(MAX(ndigits, 1), 10)
      IF (PRESENT(write_curve_output)) THEN
         IF (write_curve_output .AND. de <= 0.0_dp) THEN
            CPWARN("Broadened k-point DOS output requires DELTA_E > 0 and will be skipped")
            CALL timestop(handle)
            IF (explicit) CALL kpoint_release(kpoints)
            RETURN
         END IF
         IF (write_curve_output .AND. broaden_width <= 0.0_dp) THEN
            CPWARN("Broadened k-point DOS output requires a finite WIDTH and will be skipped")
            CALL timestop(handle)
            IF (explicit) CALL kpoint_release(kpoints)
            RETURN
         END IF
      ELSE IF (de <= 0.0_dp) THEN
         CPWARN("K-point DOS output requires DELTA_E > 0 and will be skipped")
         CALL timestop(handle)
         IF (explicit) CALL kpoint_release(kpoints)
         RETURN
      END IF
      ! ensure a lower value for the DOS grid width
      de = MAX(de, 0.00001_dp)
      do_broaden = .FALSE.
      IF (PRESENT(write_curve_output)) do_broaden = write_curve_output
      do_broaden = do_broaden .AND. (broaden_width > 0.0_dp)

      CALL get_qs_env(qs_env, dft_control=dft_control)
      nspins = dft_control%nspins
      para_env => kpoints%para_env_inter_kp

      emin = 1.e10_dp
      emax = -1.e10_dp
      nmo(:) = 0
      e_fermi(:) = -HUGE(0.0_dp)
      hoco(:) = -HUGE(0.0_dp)
      fractional_occupation = .FALSE.
      IF (kpoints%nkp /= 0) THEN
         DO ik = 1, SIZE(kpoints%kp_env)
            ! Band points with zero integration weight do not set the DOS energy grid.
            IF (kpoints%kp_env(ik)%wkp == 0.0_dp) CYCLE
            mos => kpoints%kp_env(ik)%mos
            CPASSERT(ASSOCIATED(mos))
            DO ispin = 1, nspins
               mo_set => mos(ispin)
               CALL get_mo_set(mo_set=mo_set, nmo=nmo_kp, mu=e_fermi(ispin))
               eigenvalues => mo_set%eigenvalues
               occupation_numbers => mo_set%occupation_numbers
               DO i = 1, nmo_kp
                  IF (occupation_numbers(i) > 1.0e-10_dp) hoco(ispin) = MAX(hoco(ispin), eigenvalues(i))
                  IF (ABS(occupation_numbers(i) - REAL(NINT(occupation_numbers(i)), KIND=dp)) > &
                      1.0e-8_dp) fractional_occupation = .TRUE.
               END DO
               e1 = MINVAL(eigenvalues(1:nmo_kp))
               e2 = MAXVAL(eigenvalues(1:nmo_kp))
               emin = MIN(emin, e1)
               emax = MAX(emax, e2)
               nmo(ispin) = MAX(nmo(ispin), nmo_kp)
            END DO
         END DO
      END IF
      CALL para_env%min(emin)
      CALL para_env%max(emax)
      CALL para_env%max(nmo)
      CALL para_env%max(e_fermi)
      CALL para_env%max(hoco)
      fractional_occupation_int = MERGE(1, 0, fractional_occupation)
      CALL para_env%max(fractional_occupation_int)
      fractional_occupation = (fractional_occupation_int /= 0)
      DO ispin = 1, nspins
         IF (hoco(ispin) < -0.5_dp*HUGE(0.0_dp)) hoco(ispin) = e_fermi(ispin)
      END DO

      IF (do_broaden) THEN
         broaden_cutoff = broadening_cutoff(broaden_type, broaden_width)
         emin = emin - broaden_cutoff
         emax = emax + broaden_cutoff
      END IF
      nhist = NINT((emax - emin)/de) + 1
      ALLOCATE (hist(nhist, nspins), occval(nhist, nspins), ehist(nhist, nspins))
      hist = 0.0_dp
      occval = 0.0_dp
      ehist = 0.0_dp

      IF (kpoints%nkp /= 0) THEN
         DO ik = 1, SIZE(kpoints%kp_env)
            wkp = kpoints%kp_env(ik)%wkp
            IF (wkp == 0.0_dp) CYCLE
            mos => kpoints%kp_env(ik)%mos
            DO ispin = 1, nspins
               mo_set => mos(ispin)
               occupation_numbers => mo_set%occupation_numbers
               eigenvalues => mo_set%eigenvalues
               IF (do_broaden) THEN
                  DO i = 1, nmo(ispin)
                     CALL add_broadened_peak(hist(:, ispin), occval(:, ispin), emin, de, eigenvalues(i), &
                                             occupation_numbers(i), wkp, broaden_type, broaden_width, &
                                             voigt_mixing)
                  END DO
               ELSE
                  DO i = 1, nmo(ispin)
                     eval = eigenvalues(i) - emin
                     iv = NINT(eval/de) + 1
                     CPASSERT((iv > 0) .AND. (iv <= nhist))
                     hist(iv, ispin) = hist(iv, ispin) + wkp
                     occval(iv, ispin) = occval(iv, ispin) + wkp*occupation_numbers(i)
                  END DO
               END IF
            END DO
         END DO
      END IF
      CALL para_env%sum(hist)
      CALL para_env%sum(occval)
      IF (.NOT. do_broaden) THEN
         DO ispin = 1, nspins
            hist(:, ispin) = hist(:, ispin)/REAL(nmo(ispin), KIND=dp)
         END DO
      END IF
      DO i = 1, nhist
         ehist(i, 1:nspins) = emin + (i - 1)*de
      END DO

      resolved_energy_zero = dos_resolve_energy_zero(energy_zero, dft_control%smear, fractional_occupation)
      SELECT CASE (resolved_energy_zero)
      CASE (dos_energy_zero_absolute)
         energy_ref(:) = 0.0_dp
      CASE (dos_energy_zero_hoco)
         energy_ref(:) = MAXVAL(hoco(1:nspins))
      CASE DEFAULT
         energy_ref(:) = MAXVAL(e_fermi(1:nspins))
      END SELECT
      IF (.NOT. do_broaden) energy_ref(:) = 0.0_dp
      energy_factor = MERGE(dos_energy_scale(energy_unit), 1.0_dp, do_broaden)
      density_factor = MERGE(dos_density_scale(energy_unit), 1.0_dp, do_broaden)
      energy_label = dos_energy_label(MERGE(energy_unit, 1, do_broaden))
      zero_label = dos_energy_zero_label(resolved_energy_zero)
      IF (energy_zero == dos_energy_zero_auto) zero_label = "AUTO -> "//TRIM(zero_label)
      ev_factor = dos_energy_scale(dos_energy_unit_ev)

      my_act = "WRITE"
      IF (do_broaden) THEN
         iw = cp_print_key_unit_nr(logger, dft_section, "PRINT%DOS", &
                                   extension=".dos", file_position=my_pos, file_action=my_act, &
                                   file_form="FORMATTED", middle_name="curve")
      ELSE
         iw = cp_print_key_unit_nr(logger, dft_section, "PRINT%DOS", &
                                   extension=".dos", file_position=my_pos, file_action=my_act, &
                                   file_form="FORMATTED")
      END IF
      IF (iw > 0) THEN
         WRITE (UNIT=iw, FMT="(A,I0)") "# DOS at iteration step i = ", iterstep
         IF (nspins == 2) THEN
            WRITE (UNIT=iw, FMT="(A,2F12.6,A,2F12.6,A)") &
               "# E(Fermi) = ", e_fermi(1:2), " a.u. = ", e_fermi(1:2)*ev_factor, " eV"
            WRITE (UNIT=iw, FMT="(A,2F12.6,A,2F12.6,A)") &
               "# E(HOCO)  = ", hoco(1:2), " a.u. = ", hoco(1:2)*ev_factor, " eV"
            IF (do_broaden) THEN
               WRITE (UNIT=iw, FMT="(A,A)") "# Energy zero: ", TRIM(zero_label)
               CALL write_broadening_info(iw, broaden_type, broaden_width, voigt_mixing)
            END IF
            WRITE (UNIT=iw, FMT="(A,A)") "#  "//TRIM(energy_label)//"  Alpha_Density    Occupation", &
               "   Beta_Density     Occupation"
            ! (F15.8,4F20.ndigits)
            WRITE (UNIT=fmtstr_data, FMT="(A,I0,A)") "(F15.8,4F20.", ndigits, ")"
         ELSE
            WRITE (UNIT=iw, FMT="(A,F12.6,A,F12.6,A)") &
               "# E(Fermi) = ", e_fermi(1), " a.u. = ", e_fermi(1)*ev_factor, " eV"
            WRITE (UNIT=iw, FMT="(A,F12.6,A,F12.6,A)") &
               "# E(HOCO)  = ", hoco(1), " a.u. = ", hoco(1)*ev_factor, " eV"
            IF (do_broaden) THEN
               WRITE (UNIT=iw, FMT="(A,A)") "# Energy zero: ", TRIM(zero_label)
               CALL write_broadening_info(iw, broaden_type, broaden_width, voigt_mixing)
            END IF
            WRITE (UNIT=iw, FMT="(A,A)") "#  "//TRIM(energy_label), "       Density     Occupation"
            ! (F15.8,2F20.ndigits)
            WRITE (UNIT=fmtstr_data, FMT="(A,I0,A)") "(F15.8,2F20.", ndigits, ")"
         END IF
         DO i = 1, nhist
            eval = (ehist(i, 1) - energy_ref(1))*energy_factor
            IF (nspins == 2) THEN
               ! fmtstr_data == "(F15.8,4F20.xx)"
               IF (do_broaden) THEN
                  WRITE (UNIT=iw, FMT=fmtstr_data) eval, hist(i, 1)*density_factor, &
                     occval(i, 1)*density_factor, hist(i, 2)*density_factor, occval(i, 2)*density_factor
               ELSE
                  IF (hist(i, 1) == 0.0_dp .AND. occval(i, 1) == 0.0_dp .AND. &
                      hist(i, 2) == 0.0_dp .AND. occval(i, 2) == 0.0_dp) CYCLE
                  WRITE (UNIT=iw, FMT=fmtstr_data) eval, hist(i, 1), occval(i, 1), &
                     hist(i, 2), occval(i, 2)
               END IF
            ELSE
               ! fmtstr_data == "(F15.8,2F20.xx)"
               IF (do_broaden) THEN
                  out_density = hist(i, 1)*density_factor
                  out_occ = occval(i, 1)*density_factor
               ELSE
                  out_density = hist(i, 1)
                  out_occ = occval(i, 1)
                  IF (out_density == 0.0_dp .AND. out_occ == 0.0_dp) CYCLE
               END IF
               WRITE (UNIT=iw, FMT=fmtstr_data) eval, out_density, out_occ
            END IF
         END DO
      END IF
      CALL cp_print_key_finished_output(iw, logger, dft_section, "PRINT%DOS")
      DEALLOCATE (hist, occval, ehist)

      ! destroy the extra k-point set if it was created
      IF (explicit) THEN
         CALL kpoint_release(kpoints)
      END IF

      CALL timestop(handle)

   END SUBROUTINE calculate_dos_kp

END MODULE qs_dos
