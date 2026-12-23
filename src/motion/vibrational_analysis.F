!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Module performing a vibrational analysis
!> \note
!>      Numerical accuracy for parallel runs:
!>       Each replica starts the SCF run from the one optimized
!>       in a previous run. It may happen then energies and derivatives
!>       of a serial run and a parallel run could be slightly different
!>       'cause of a different starting density matrix.
!>       Exact results are obtained using:
!>          EXTRAPOLATION USE_GUESS in QS section (Teo 08.2006)
!> \author Teodoro Laino 08.2006
! **************************************************************************************************
MODULE vibrational_analysis
   USE atomic_kind_types,               ONLY: get_atomic_kind
   USE cell_types,                      ONLY: cell_type
   USE cp_blacs_env,                    ONLY: cp_blacs_env_create,&
                                              cp_blacs_env_release,&
                                              cp_blacs_env_type
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_release,&
                                              cp_fm_set_all,&
                                              cp_fm_set_element,&
                                              cp_fm_type,&
                                              cp_fm_write_unformatted
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_get_default_io_unit,&
                                              cp_logger_type
   USE cp_output_handling,              ONLY: cp_print_key_finished_output,&
                                              cp_print_key_unit_nr
   USE cp_result_methods,               ONLY: get_results,&
                                              test_for_result
   USE cp_subsys_types,                 ONLY: cp_subsys_get,&
                                              cp_subsys_type
   USE f77_interface,                   ONLY: f_env_add_defaults,&
                                              f_env_rm_defaults,&
                                              f_env_type
   USE force_env_types,                 ONLY: force_env_get,&
                                              force_env_type,&
                                              use_qs_force
   USE global_types,                    ONLY: global_environment_type
   USE grrm_utils,                      ONLY: write_grrm
   USE header,                          ONLY: vib_header
   USE input_constants,                 ONLY: do_rep_blocked
   USE input_section_types,             ONLY: section_type,&
                                              section_vals_get,&
                                              section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: default_string_length,&
                                              dp
   USE mathconstants,                   ONLY: pi
   USE mathlib,                         ONLY: diamat_all
   USE message_passing,                 ONLY: mp_para_env_type
   USE mode_selective,                  ONLY: ms_vb_anal
   USE molden_utils,                    ONLY: write_vibrations_molden
   USE molecule_kind_list_types,        ONLY: molecule_kind_list_type
   USE molecule_kind_types,             ONLY: fixd_constraint_type,&
                                              get_molecule_kind,&
                                              molecule_kind_type
   USE molsym,                          ONLY: get_symmetry_number,&
                                              molecular_symmetry,&
                                              molsym_type,&
                                              release_molsym
   USE motion_utils,                    ONLY: rot_ana,&
                                              thrs_motion
   USE particle_list_types,             ONLY: particle_list_type
   USE particle_methods,                ONLY: write_particle_matrix
   USE particle_types,                  ONLY: particle_type
   USE physcon,                         ONLY: &
        a_bohr, angstrom, bohr, boltzmann, c_light, debye, e_mass, h_bar, hertz, joule, kelvin, &
        kjmol, massunit, n_avogadro, pascal, vibfac, wavenumbers
   USE qs_environment_types,            ONLY: get_qs_env
   USE replica_methods,                 ONLY: rep_env_calc_e_f,&
                                              rep_env_create
   USE replica_types,                   ONLY: rep_env_release,&
                                              replica_env_type
   USE scine_utils,                     ONLY: write_scine
   USE util,                            ONLY: sort
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'vibrational_analysis'
   LOGICAL, PARAMETER                   :: debug_this_module = .FALSE.
   ! A molecule counts as linear if no atom is further away than 0.1 angstrom [bohr] from the principal axis
   ! of its smallest moment of inertia: also a linear molecule with slightly inaccurate coordinates, whose
   ! atoms are at most 0.03 angstrom away after a geometry optimisation with the default thresholds. An atom
   ! of H2O or HNCO is at least 0.5 angstrom away; CO2 bent to 170 degrees (0.07 angstrom) counts as linear
   REAL(KIND=dp), PARAMETER, PRIVATE    :: max_distance_from_axis_of_linear_molecule = 0.1_dp/angstrom

   PUBLIC :: vb_anal

CONTAINS

! **************************************************************************************************
!> \brief Module performing a vibrational analysis
!> \param input ...
!> \param input_declaration ...
!> \param para_env ...
!> \param globenv ...
!> \author Teodoro Laino 08.2006
! **************************************************************************************************
   SUBROUTINE vb_anal(input, input_declaration, para_env, globenv)
      TYPE(section_vals_type), POINTER                   :: input
      TYPE(section_type), POINTER                        :: input_declaration
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(global_environment_type), POINTER             :: globenv

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'vb_anal'
      CHARACTER(LEN=1), DIMENSION(3), PARAMETER          :: lab = ["X", "Y", "Z"]

      CHARACTER(LEN=default_string_length)               :: description_d, description_p
      INTEGER :: handle, i, icoord, icoordm, icoordp, ierr, imap, iounit, ip1, ip2, iparticle1, &
         iparticle2, iseq, iw, j, k, n_rotational_dof, natoms, ncoord, nfrozen, nrep, nres, &
         nRotTrM, nvib, output_unit, output_unit_eig, prep, print_grrm, print_namd, print_scine, &
         proc_dist_type, spin_multiplicity
      INTEGER, DIMENSION(:), POINTER                     :: Clist, Mlist
      LOGICAL :: calc_intens, calc_thchdata, do_mode_tracking, intens_ir, intens_raman, &
         keep_rotations, row_force, something_frozen
      REAL(KIND=dp)                                      :: a1, a2, a3, conver, dummy, dx, eps_sym, &
                                                            inertia(3), minimum_energy, norm, &
                                                            tc_press, tc_temp, tmp
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: H_eigval1, H_eigval2, HeigvalDfull, &
                                                            konst, mass, pos0, rmass
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: Hessian, Hessian_umw, Hint1, Hint2, &
                                                            Hint2Dfull, MatM
      REAL(KIND=dp), DIMENSION(3)                        :: D_deriv, d_print
      REAL(KIND=dp), DIMENSION(3, 3)                     :: P_deriv, p_print
      REAL(KIND=dp), DIMENSION(:), POINTER               :: depol_p, depol_u, depp, depu, din, &
                                                            intensities_d, intensities_p, pin
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: D, Dfull, dip_deriv, RotTrM
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: polar_deriv, tmp_dip
      REAL(KIND=dp), DIMENSION(:, :, :, :), POINTER      :: tmp_polar
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(cp_subsys_type), POINTER                      :: subsys
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(f_env_type), POINTER                          :: f_env
      TYPE(particle_type), DIMENSION(:), POINTER         :: particles
      TYPE(replica_env_type), POINTER                    :: rep_env
      TYPE(section_vals_type), POINTER                   :: force_env_section, &
                                                            mode_tracking_section, print_section, &
                                                            vib_section

      CALL timeset(routineN, handle)
      NULLIFY (D, RotTrM, cell, logger, subsys, f_env, particles, rep_env, intensities_d, intensities_p, &
               vib_section, print_section, depol_p, depol_u)
      logger => cp_get_default_logger()
      vib_section => section_vals_get_subs_vals(input, "VIBRATIONAL_ANALYSIS")
      print_section => section_vals_get_subs_vals(vib_section, "PRINT")
      output_unit = cp_print_key_unit_nr(logger, &
                                         print_section, &
                                         "PROGRAM_RUN_INFO", &
                                         extension=".vibLog")
      iounit = cp_logger_get_default_io_unit(logger)
      ! for output of cartesian frequencies and eigenvectors of the
      ! Hessian that can be used for initialisation of MD calculations
      output_unit_eig = cp_print_key_unit_nr(logger, &
                                             print_section, &
                                             "CARTESIAN_EIGS", &
                                             extension=".eig", &
                                             file_status="REPLACE", &
                                             file_action="WRITE", &
                                             do_backup=.TRUE., &
                                             file_form="UNFORMATTED")

      CALL section_vals_val_get(vib_section, "DX", r_val=dx)
      CALL section_vals_val_get(vib_section, "NPROC_REP", i_val=prep)
      CALL section_vals_val_get(vib_section, "PROC_DIST_TYPE", i_val=proc_dist_type)
      row_force = (proc_dist_type == do_rep_blocked)
      CALL section_vals_val_get(vib_section, "FULLY_PERIODIC", l_val=keep_rotations)
      CALL section_vals_val_get(vib_section, "INTENSITIES", l_val=calc_intens)
      CALL section_vals_val_get(vib_section, "THERMOCHEMISTRY", l_val=calc_thchdata)
      CALL section_vals_val_get(vib_section, "TC_TEMPERATURE", r_val=tc_temp)
      CALL section_vals_val_get(vib_section, "TC_PRESSURE", r_val=tc_press)
      CALL section_vals_val_get(vib_section, "EPS_SYMMETRY", r_val=eps_sym)

      tc_temp = tc_temp*kelvin
      tc_press = tc_press*pascal

      intens_ir = .FALSE.
      intens_raman = .FALSE.

      mode_tracking_section => section_vals_get_subs_vals(vib_section, "MODE_SELECTIVE")
      CALL section_vals_get(mode_tracking_section, explicit=do_mode_tracking)
      nrep = MAX(1, para_env%num_pe/prep)
      prep = para_env%num_pe/nrep
      iw = cp_print_key_unit_nr(logger, print_section, "BANNER", extension=".vibLog")
      CALL vib_header(iw, nrep, prep)
      CALL cp_print_key_finished_output(iw, logger, print_section, "BANNER")
      ! Just one force_env allowed
      force_env_section => section_vals_get_subs_vals(input, "FORCE_EVAL")
      ! Create Replica Environments
      CALL rep_env_create(rep_env, para_env=para_env, input=input, &
                          input_declaration=input_declaration, nrep=nrep, prep=prep, row_force=row_force)
      IF (ASSOCIATED(rep_env)) THEN
         CALL f_env_add_defaults(f_env_id=rep_env%f_env_id, f_env=f_env)
         CALL force_env_get(f_env%force_env, subsys=subsys)
         CALL cp_subsys_get(subsys, cell=cell)
         particles => subsys%particles%els
         ! Decide which kind of Vibrational Analysis to perform
         IF (do_mode_tracking) THEN
            CALL ms_vb_anal(input, rep_env, para_env, globenv, particles, &
                            nrep, calc_intens, dx, output_unit, logger, cell)
            CALL f_env_rm_defaults(f_env, ierr)
         ELSE
            CALL get_moving_atoms(force_env=f_env%force_env, Ilist=Mlist)
            something_frozen = SIZE(particles) /= SIZE(Mlist)
            natoms = SIZE(Mlist)
            ncoord = natoms*3
            ALLOCATE (Clist(ncoord))
            ALLOCATE (mass(natoms))
            ALLOCATE (pos0(ncoord))
            ALLOCATE (Hessian(ncoord, ncoord))
            ALLOCATE (Hessian_umw(ncoord, ncoord))
            IF (calc_intens) THEN
               description_d = '[DIPOLE]'
               ALLOCATE (tmp_dip(ncoord, 3, 2))
               tmp_dip = 0._dp
               description_p = '[POLAR]'
               ALLOCATE (tmp_polar(ncoord, 3, 3, 2))
               tmp_polar = 0._dp
            END IF
            Clist = 0
            DO i = 1, natoms
               imap = Mlist(i)
               Clist((i - 1)*3 + 1) = (imap - 1)*3 + 1
               Clist((i - 1)*3 + 2) = (imap - 1)*3 + 2
               Clist((i - 1)*3 + 3) = (imap - 1)*3 + 3
               mass(i) = particles(imap)%atomic_kind%mass
               CPASSERT(mass(i) > 0.0_dp)
               mass(i) = SQRT(mass(i))
               pos0((i - 1)*3 + 1) = particles(imap)%r(1)
               pos0((i - 1)*3 + 2) = particles(imap)%r(2)
               pos0((i - 1)*3 + 3) = particles(imap)%r(3)
            END DO
            !
            ! Determine the principal axes of inertia.
            ! Generation of coordinates in the rotating and translating frame
            !
            IF (something_frozen) THEN
               nRotTrM = 0
               ALLOCATE (RotTrM(natoms*3, nRotTrM))
            ELSE
               CALL rot_ana(particles, RotTrM, nRotTrM, print_section, &
                            keep_rotations, mass_weighted=.TRUE., natoms=natoms, &
                            rot_dof=n_rotational_dof, inertia=inertia, &
                            max_distance_from_axis_without_rotation=max_distance_from_axis_of_linear_molecule)
            END IF
            ! Generate the suitable rototranslating basis set
            nvib = 3*natoms - nRotTrM
            IF (.FALSE.) THEN !option full in build_D_matrix, at the moment not enabled
               !but dimensions of D must be adjusted in this case
               ALLOCATE (D(3*natoms, 3*natoms))
            ELSE
               ALLOCATE (D(3*natoms, nvib))
            END IF
            CALL build_D_matrix(RotTrM, nRotTrM, D, full=.FALSE., &
                                natoms=natoms)
            !
            ! Loop on atoms and coordinates
            !
            Hessian = HUGE(0.0_dp)
            Hessian_umw = HUGE(0.0_dp)
            IF (output_unit > 0) WRITE (output_unit, '(/,T2,A)') "VIB| Vibrational Analysis Info"
            DO icoordp = 1, ncoord, nrep
               icoord = icoordp - 1
               DO j = 1, nrep
                  DO i = 1, ncoord
                     imap = Clist(i)
                     rep_env%r(imap, j) = pos0(i)
                  END DO
                  IF (icoord + j <= ncoord) THEN
                     imap = Clist(icoord + j)
                     rep_env%r(imap, j) = rep_env%r(imap, j) + Dx
                  END IF
               END DO
               CALL rep_env_calc_e_f(rep_env, calc_f=.TRUE.)

               DO j = 1, nrep
                  IF (calc_intens) THEN
                     IF (icoord + j <= ncoord) THEN
                        IF (test_for_result(results=rep_env%results(j)%results, &
                                            description=description_d)) THEN
                           CALL get_results(results=rep_env%results(j)%results, &
                                            description=description_d, &
                                            n_rep=nres)
                           CALL get_results(results=rep_env%results(j)%results, &
                                            description=description_d, &
                                            values=tmp_dip(icoord + j, :, 1), &
                                            nval=nres)
                           intens_ir = .TRUE.
                           d_print(:) = tmp_dip(icoord + j, :, 1)
                        END IF
                        IF (test_for_result(results=rep_env%results(j)%results, &
                                            description=description_p)) THEN
                           CALL get_results(results=rep_env%results(j)%results, &
                                            description=description_p, &
                                            n_rep=nres)
                           CALL get_results(results=rep_env%results(j)%results, &
                                            description=description_p, &
                                            values=tmp_polar(icoord + j, :, :, 1), &
                                            nval=nres)
                           intens_raman = .TRUE.
                           p_print(:, :) = tmp_polar(icoord + j, :, :, 1)
                        END IF
                     END IF
                  END IF
                  IF (icoord + j <= ncoord) THEN
                     DO i = 1, ncoord
                        imap = Clist(i)
                        Hessian(i, icoord + j) = rep_env%f(imap, j)
                     END DO
                     imap = Clist(icoord + j)
                     ! Dump Info
                     IF (output_unit > 0) THEN
                        iparticle1 = imap/3
                        IF (MOD(imap, 3) /= 0) iparticle1 = iparticle1 + 1
                        WRITE (output_unit, '(T2,A,I5,A,I5,3A)') &
                           "VIB| REPLICA Nr.", j, "- Energy and Forces for particle:", &
                           iparticle1, "  coordinate: ", lab(imap - (iparticle1 - 1)*3), &
                           " + D"//TRIM(lab(imap - (iparticle1 - 1)*3))
                        WRITE (output_unit, '(T2,A,T43,A,T57,F24.12)') &
                           "VIB|", "Total energy:", rep_env%f(rep_env%ndim + 1, j)
                        WRITE (output_unit, '(T2,"VIB|",T10,"ATOM",T33,3(9X,A,7X))') lab(1), lab(2), lab(3)
                        DO i = 1, natoms
                           imap = Mlist(i)
                           WRITE (output_unit, '(T2,"VIB|",T12,A,T30,3(2X,F15.9))') &
                              particles(imap)%atomic_kind%name, &
                              rep_env%f((imap - 1)*3 + 1:(imap - 1)*3 + 3, j)
                        END DO
                        IF (intens_ir) THEN
                           WRITE (output_unit, '(T3,A)') 'Dipole moment [Debye]'
                           WRITE (output_unit, '(T5,3(A,F14.8,1X),T60,A,T67,F14.8)') &
                              'X=', d_print(1)*debye, 'Y=', d_print(2)*debye, 'Z=', d_print(3)*debye, &
                              'Total=', SQRT(SUM(d_print(1:3)**2))*debye
                        END IF
                        IF (intens_raman) THEN
                           WRITE (output_unit, '(T2,A)') &
                              'POLAR| Polarizability tensor [a.u.]'
                           WRITE (output_unit, '(T2,A,T24,3(1X,F18.12))') &
                              'POLAR| xx,yy,zz', p_print(1, 1), p_print(2, 2), p_print(3, 3)
                           WRITE (output_unit, '(T2,A,T24,3(1X,F18.12))') &
                              'POLAR| xy,xz,yz', p_print(1, 2), p_print(1, 3), p_print(2, 3)
                           WRITE (output_unit, '(T2,A,T24,3(1X,F18.12),/)') &
                              'POLAR| yx,zx,zy', p_print(2, 1), p_print(3, 1), p_print(3, 2)
                        END IF
                     END IF
                  END IF
               END DO
            END DO
            DO icoordm = 1, ncoord, nrep
               icoord = icoordm - 1
               DO j = 1, nrep
                  DO i = 1, ncoord
                     imap = Clist(i)
                     rep_env%r(imap, j) = pos0(i)
                  END DO
                  IF (icoord + j <= ncoord) THEN
                     imap = Clist(icoord + j)
                     rep_env%r(imap, j) = rep_env%r(imap, j) - Dx
                  END IF
               END DO
               CALL rep_env_calc_e_f(rep_env, calc_f=.TRUE.)

               DO j = 1, nrep
                  IF (calc_intens) THEN
                     IF (icoord + j <= ncoord) THEN
                        k = (icoord + j + 2)/3
                        IF (test_for_result(results=rep_env%results(j)%results, &
                                            description=description_d)) THEN
                           CALL get_results(results=rep_env%results(j)%results, &
                                            description=description_d, &
                                            n_rep=nres)
                           CALL get_results(results=rep_env%results(j)%results, &
                                            description=description_d, &
                                            values=tmp_dip(icoord + j, :, 2), &
                                            nval=nres)
                           tmp_dip(icoord + j, :, 1) = (tmp_dip(icoord + j, :, 1) - &
                                                        tmp_dip(icoord + j, :, 2))/(2.0_dp*Dx*mass(k))
                           d_print(:) = tmp_dip(icoord + j, :, 1)
                        END IF
                        IF (test_for_result(results=rep_env%results(j)%results, &
                                            description=description_p)) THEN
                           CALL get_results(results=rep_env%results(j)%results, &
                                            description=description_p, &
                                            n_rep=nres)
                           CALL get_results(results=rep_env%results(j)%results, &
                                            description=description_p, &
                                            values=tmp_polar(icoord + j, :, :, 2), &
                                            nval=nres)
                           tmp_polar(icoord + j, :, :, 1) = (tmp_polar(icoord + j, :, :, 1) - &
                                                             tmp_polar(icoord + j, :, :, 2))/(2.0_dp*Dx*mass(k))
                           p_print(:, :) = tmp_polar(icoord + j, :, :, 1)
                        END IF
                     END IF
                  END IF
                  IF (icoord + j <= ncoord) THEN
                     imap = Clist(icoord + j)
                     iparticle1 = imap/3
                     IF (MOD(imap, 3) /= 0) iparticle1 = iparticle1 + 1
                     ip1 = (icoord + j)/3
                     IF (MOD(icoord + j, 3) /= 0) ip1 = ip1 + 1
                     ! Dump Info
                     IF (output_unit > 0) THEN
                        WRITE (output_unit, '(T2,A,I5,A,I5,3A)') &
                           "VIB| REPLICA Nr.", j, "- Energy and Forces for particle:", &
                           iparticle1, "  coordinate: ", lab(imap - (iparticle1 - 1)*3), &
                           " - D"//TRIM(lab(imap - (iparticle1 - 1)*3))
                        WRITE (output_unit, '(T2,A,T43,A,T57,F24.12)') &
                           "VIB|", "Total energy:", rep_env%f(rep_env%ndim + 1, j)
                        WRITE (output_unit, '(T2,"VIB|",T10,"ATOM",T33,3(9X,A,7X))') lab(1), lab(2), lab(3)
                        DO i = 1, natoms
                           imap = Mlist(i)
                           WRITE (output_unit, '(T2,"VIB|",T12,A,T30,3(2X,F15.9))') &
                              particles(imap)%atomic_kind%name, &
                              rep_env%f((imap - 1)*3 + 1:(imap - 1)*3 + 3, j)
                        END DO
                        IF (intens_ir) THEN
                           WRITE (output_unit, '(T3,A)') 'Dipole moment [Debye]'
                           WRITE (output_unit, '(T5,3(A,F14.8,1X),T60,A,T67,F14.8)') &
                              'X=', d_print(1)*debye, 'Y=', d_print(2)*debye, 'Z=', d_print(3)*debye, &
                              'Total=', SQRT(SUM(d_print(1:3)**2))*debye
                        END IF
                        IF (intens_raman) THEN
                           WRITE (output_unit, '(T2,A)') &
                              'POLAR| Polarizability tensor [a.u.]'
                           WRITE (output_unit, '(T2,A,T24,3(1X,F18.12))') &
                              'POLAR| xx,yy,zz', p_print(1, 1), p_print(2, 2), p_print(3, 3)
                           WRITE (output_unit, '(T2,A,T24,3(1X,F18.12))') &
                              'POLAR| xy,xz,yz', p_print(1, 2), p_print(1, 3), p_print(2, 3)
                           WRITE (output_unit, '(T2,A,T24,3(1X,F18.12),/)') &
                              'POLAR| yx,zx,zy', p_print(2, 1), p_print(3, 1), p_print(3, 2)
                        END IF
                     END IF
                     DO iseq = 1, ncoord
                        imap = Clist(iseq)
                        iparticle2 = imap/3
                        IF (MOD(imap, 3) /= 0) iparticle2 = iparticle2 + 1
                        ip2 = iseq/3
                        IF (MOD(iseq, 3) /= 0) ip2 = ip2 + 1
                        tmp = Hessian(iseq, icoord + j) - rep_env%f(imap, j)
                        ! Un-mass-weighted Hessian_umw and mass-weighted Hessian
                        ! are both stored to make isotope post-processing easier
                        Hessian_umw(iseq, icoord + j) = -tmp/(2.0_dp*Dx)
                        Hessian(iseq, icoord + j) = Hessian_umw(iseq, icoord + j)*1E6_dp/(mass(ip1)*mass(ip2))
                     END DO
                  END IF
               END DO
            END DO

            ! restore original particle positions for output
            DO i = 1, natoms
               imap = Mlist(i)
               particles(imap)%r(1:3) = pos0((i - 1)*3 + 1:(i - 1)*3 + 3)
            END DO
            DO j = 1, nrep
               DO i = 1, ncoord
                  imap = Clist(i)
                  rep_env%r(imap, j) = pos0(i)
               END DO
            END DO
            CALL rep_env_calc_e_f(rep_env, calc_f=.TRUE.)
            j = 1
            minimum_energy = rep_env%f(rep_env%ndim + 1, j)
            IF (output_unit > 0) THEN
               WRITE (output_unit, '(T2,A)') &
                  "VIB| ", " Minimum Structure - Energy and Forces:"
               WRITE (output_unit, '(T2,A,T43,A,T57,F24.12)') &
                  "VIB|", "Total energy:", rep_env%f(rep_env%ndim + 1, j)
               WRITE (output_unit, '(T2,"VIB|",T10,"ATOM",T33,3(9X,A,7X))') lab(1), lab(2), lab(3)
               DO i = 1, natoms
                  imap = Mlist(i)
                  WRITE (output_unit, '(T2,"VIB|",T12,A,T30,3(2X,F15.9))') &
                     particles(imap)%atomic_kind%name, &
                     rep_env%f((imap - 1)*3 + 1:(imap - 1)*3 + 3, j)
               END DO
            END IF

            ! Dump Info
            IF (output_unit > 0) THEN
               WRITE (output_unit, '(/,T2,A)') &
                  "VIB| Hessian (before multiplying by 1E6/(sqrt(mass_i)*sqrt(mass_j)))"
               CALL write_particle_matrix(Hessian_umw, particles, output_unit, el_per_part=3, &
                                          Ilist=Mlist)
               WRITE (output_unit, '(/,T2,A)') &
                  "VIB| Hessian in cartesian coordinates (mass weighted)"
               CALL write_particle_matrix(Hessian, particles, output_unit, el_per_part=3, &
                                          Ilist=Mlist)
            END IF

            CALL write_va_hessian(vib_section, para_env, ncoord, globenv, Hessian, logger)

            ! Enforce symmetry in the Hessian
            DO i = 1, ncoord
               DO j = i, ncoord
                  ! Take the upper diagonal part
                  Hessian(j, i) = Hessian(i, j)
               END DO
            END DO
            !
            ! Print GRMM interface file
            print_grrm = cp_print_key_unit_nr(logger, force_env_section, "PRINT%GRRM", &
                                              file_position="REWIND", extension=".rrm")
            IF (print_grrm > 0) THEN
               DO i = 1, natoms
                  imap = Mlist(i)
                  particles(imap)%f(1:3) = rep_env%f((imap - 1)*3 + 1:(imap - 1)*3 + 3, 1)
               END DO
               ALLOCATE (Hint1(ncoord, ncoord), rmass(ncoord))
               DO i = 1, natoms
                  imap = Mlist(i)
                  rmass(3*(imap - 1) + 1:3*(imap - 1) + 3) = mass(imap)
               END DO
               DO i = 1, ncoord
                  DO j = 1, ncoord
                     Hint1(j, i) = Hessian(j, i)*rmass(i)*rmass(j)*1.0E-6_dp
                  END DO
               END DO
               nfrozen = SIZE(particles) - natoms
               CALL write_grrm(print_grrm, f_env%force_env, particles, minimum_energy, &
                               hessian=Hint1, fixed_atoms=nfrozen)
               DEALLOCATE (Hint1, rmass)
            END IF
            CALL cp_print_key_finished_output(print_grrm, logger, force_env_section, "PRINT%GRRM")
            !
            ! Print SCINE interface file
            print_scine = cp_print_key_unit_nr(logger, force_env_section, "PRINT%SCINE", &
                                               file_position="REWIND", extension=".scine")
            IF (print_scine > 0) THEN
               DO i = 1, natoms
                  imap = Mlist(i)
                  particles(imap)%f(1:3) = rep_env%f((imap - 1)*3 + 1:(imap - 1)*3 + 3, 1)
               END DO
               nfrozen = SIZE(particles) - natoms
               CPASSERT(nfrozen == 0)
               CALL write_scine(print_scine, f_env%force_env, particles, minimum_energy, hessian=Hessian)
            END IF
            CALL cp_print_key_finished_output(print_scine, logger, force_env_section, "PRINT%SCINE")
            !
            ! Print NEWTONX interface file
            print_namd = cp_print_key_unit_nr(logger, print_section, "NAMD_PRINT", &
                                              extension=".eig", file_status="REPLACE", &
                                              file_action="WRITE", do_backup=.TRUE., &
                                              file_form="UNFORMATTED")
            IF (print_namd > 0) THEN
               ! NewtonX requires normalized Cartesian frequencies and eigenvectors
               ! in full matrix format (ncoord x ncoord)
               NULLIFY (Dfull)
               ALLOCATE (Dfull(ncoord, ncoord))
               ALLOCATE (Hint2Dfull(SIZE(Dfull, 2), SIZE(Dfull, 2)))
               ALLOCATE (HeigvalDfull(SIZE(Dfull, 2)))
               ALLOCATE (MatM(ncoord, ncoord))
               ALLOCATE (rmass(SIZE(Dfull, 2)))
               Dfull = 0.0_dp
               ! Dfull in dimension of degrees of freedom
               CALL build_D_matrix(RotTrM, nRotTrM, Dfull, full=.TRUE., natoms=natoms)
               ! TEST MatM = MATMUL(TRANSPOSE(Dfull),Dfull)= 1
               ! Hessian in MWC -> Hessian in INT (Hint2Dfull)
               Hint2Dfull(:, :) = MATMUL(TRANSPOSE(Dfull), MATMUL(Hessian, Dfull))
               ! Heig = L^T Hint2Dfull L
               CALL diamat_all(Hint2Dfull, HeigvalDfull)
               ! TEST  MatM = MATMUL(TRANSPOSE(Hint2Dfull),Hint2Dfull) = 1
               ! TEST MatM=MATMUL(TRANSPOSE(MATMUL(Dfull,Hint2Dfull)),MATMUL(Dfull,Hint2Dfull)) = 1
               MatM = 0.0_dp
               DO i = 1, natoms
                  DO j = 1, 3
                     MatM((i - 1)*3 + j, (i - 1)*3 + j) = 1.0_dp/mass(i) ! mass is sqrt(mass)
                  END DO
               END DO
               ! Dfull = Cartesian displacements of the normal modes
               Dfull = MATMUL(MatM, MATMUL(Dfull, Hint2Dfull))  !Dfull=D L / sqrt(m)
               DO i = 1, ncoord
                  ! Renormalize displacements
                  norm = 1.0_dp/SUM(Dfull(:, i)*Dfull(:, i))
                  rmass(i) = norm/massunit
                  Dfull(:, i) = SQRT(norm)*(Dfull(:, i))
               END DO
               CALL write_eigs_unformatted(print_namd, ncoord, HeigvalDfull, Dfull)
               DEALLOCATE (HeigvalDfull)
               DEALLOCATE (Hint2Dfull)
               DEALLOCATE (Dfull)
               DEALLOCATE (MatM)
               DEALLOCATE (rmass)
            END IF !print_namd
            !
            nvib = ncoord - nRotTrM
            ALLOCATE (H_eigval1(ncoord))
            ALLOCATE (H_eigval2(SIZE(D, 2)))
            ALLOCATE (Hint1(ncoord, ncoord))
            ALLOCATE (Hint2(SIZE(D, 2), SIZE(D, 2)))
            ALLOCATE (rmass(SIZE(D, 2)))
            ALLOCATE (konst(SIZE(D, 2)))
            IF (calc_intens) THEN
               ALLOCATE (dip_deriv(3, SIZE(D, 2)))
               dip_deriv = 0.0_dp
               ALLOCATE (polar_deriv(3, 3, SIZE(D, 2)))
               polar_deriv = 0.0_dp
            END IF
            ALLOCATE (intensities_d(SIZE(D, 2)))
            ALLOCATE (intensities_p(SIZE(D, 2)))
            ALLOCATE (depol_p(SIZE(D, 2)))
            ALLOCATE (depol_u(SIZE(D, 2)))
            intensities_d = 0._dp
            intensities_p = 0._dp
            depol_p = 0._dp
            depol_u = 0._dp
            Hint1(:, :) = Hessian
            CALL diamat_all(Hint1, H_eigval1)
            IF (output_unit > 0) THEN
               WRITE (output_unit, '(/,T2,A)') "VIB| Cartesian Low frequencies ---"
               DO i = 1, ncoord, 5
                  WRITE (output_unit, '(T2,A,T6,5(1X,ES14.7E2))') &
                     "VIB|", H_eigval1(i:MIN(i + 4, ncoord))
               END DO
               WRITE (output_unit, '(/,T2,A)') "VIB| Eigenvectors before removal of rotations and translations"
               CALL write_particle_matrix(Hint1, particles, output_unit, el_per_part=3, &
                                          Ilist=Mlist)
            END IF
            ! write frequencies and eigenvectors to cartesian eig file
            IF (output_unit_eig > 0) THEN
               CALL write_eigs_unformatted(output_unit_eig, ncoord, H_eigval1, Hint1)
            END IF
            IF (nvib /= 0) THEN
               Hint2(:, :) = MATMUL(TRANSPOSE(D), MATMUL(Hessian, D))
               IF (calc_intens) THEN
                  DO i = 1, 3
                     dip_deriv(i, :) = MATMUL(tmp_dip(:, i, 1), D)
                  END DO
                  DO i = 1, 3
                     DO j = 1, 3
                        polar_deriv(i, j, :) = MATMUL(tmp_polar(:, i, j, 1), D)
                     END DO
                  END DO
               END IF
               CALL diamat_all(Hint2, H_eigval2)
               IF (output_unit > 0) THEN
                  WRITE (output_unit, '(/,T2,"VIB| Frequencies after removal of the rotations and translations")')
                  ! Frequency at the moment are in a.u
                  WRITE (output_unit, '(/,T2,A)') "VIB| Internal  Low frequencies ---"
                  DO i = 1, SIZE(D, 2), 5
                     WRITE (output_unit, '(T2,A,T6,5(1X,ES14.7E2))') &
                        "VIB|", H_eigval2(i:MIN(i + 4, SIZE(D, 2)))
                  END DO
               END IF
               Hessian = 0.0_dp
               DO i = 1, natoms
                  DO j = 1, 3
                     Hessian((i - 1)*3 + j, (i - 1)*3 + j) = 1.0_dp/mass(i)
                  END DO
               END DO
               ! Cartesian displacements of the normal modes
               D = MATMUL(Hessian, MATMUL(D, Hint2))
               DO i = 1, nvib
                  norm = 1.0_dp/SUM(D(:, i)*D(:, i))
                  ! Reduced Masess
                  rmass(i) = norm/massunit
                  ! Renormalize displacements and convert in Angstrom
                  D(:, i) = SQRT(norm)*D(:, i)
                  IF (calc_intens) THEN
                     D_deriv = 0._dp
                     DO j = 1, nvib
                        D_deriv(:) = D_deriv(:) + dip_deriv(:, j)*Hint2(j, i)
                     END DO
                     intensities_d(i) = NORM2(D_deriv)
                     P_deriv = 0._dp
                     DO j = 1, nvib
                        ! P_deriv has units bohr^2/sqrt(a.u.)
                        P_deriv(:, :) = P_deriv(:, :) + polar_deriv(:, :, j)*Hint2(j, i)
                     END DO
                     ! P_deriv now has units A^2/sqrt(amu)
                     conver = angstrom**2*SQRT(massunit)
                     P_deriv(:, :) = P_deriv(:, :)*conver
                     ! this is wron, just for testing
                     a1 = (P_deriv(1, 1) + P_deriv(2, 2) + P_deriv(3, 3))/3.0_dp
                     a2 = (P_deriv(1, 1) - P_deriv(2, 2))**2 + &
                          (P_deriv(2, 2) - P_deriv(3, 3))**2 + &
                          (P_deriv(3, 3) - P_deriv(1, 1))**2
                     a3 = (P_deriv(1, 2)**2 + P_deriv(2, 3)**2 + P_deriv(3, 1)**2)
                     intensities_p(i) = 45.0_dp*a1*a1 + 7.0_dp/2.0_dp*(a2 + 6.0_dp*a3)
                     ! to avoid division by zero:
                     dummy = 45.0_dp*a1*a1 + 4.0_dp/2.0_dp*(a2 + 6.0_dp*a3)
                     IF (dummy > 5.E-7_dp) THEN
                        ! depolarization of plane polarized incident light
                        depol_p(i) = 3.0_dp/2.0_dp*(a2 + 6.0_dp*a3)/(45.0_dp*a1*a1 + &
                                                                     4.0_dp/2.0_dp*(a2 + 6.0_dp*a3))
                        ! depolarization of unpolarized (natural) incident light
                        depol_u(i) = 6.0_dp/2.0_dp*(a2 + 6.0_dp*a3)/(45.0_dp*a1*a1 + &
                                                                     7.0_dp/2.0_dp*(a2 + 6.0_dp*a3))
                     ELSE
                        depol_p(i) = -1.0_dp
                        depol_u(i) = -1.0_dp
                     END IF
                  END IF
                  ! Convert frequencies to cm^-1
                  H_eigval2(i) = SIGN(1.0_dp, H_eigval2(i))*SQRT(ABS(H_eigval2(i))*massunit)*vibfac/1000.0_dp
                  ! Force constant in au, conversion to mdyne/A is 15.57
                  konst(i) = SIGN(1.0_dp, H_eigval2(i))*rmass(i)*massunit*(2.0_dp*pi*c_light*100*ABS(H_eigval2(i))*h_bar/joule)**2
               END DO
               IF (calc_intens) THEN
                  IF (iounit > 0) THEN
                     IF (.NOT. intens_ir) THEN
                        WRITE (iounit, '(T2,"VIB| No IR intensities available. Check input")')
                     END IF
                     IF (.NOT. intens_raman) THEN
                        WRITE (iounit, '(T2,"VIB| No Raman intensities available. Check input")')
                     END IF
                  END IF
               END IF
               ! Dump Info
               iw = cp_logger_get_default_io_unit(logger)
               IF (iw > 0) THEN
                  NULLIFY (din, pin, depp, depu)
                  IF (intens_ir) din => intensities_d
                  IF (intens_raman) pin => intensities_p
                  IF (intens_raman) depp => depol_p
                  IF (intens_raman) depu => depol_u
                  CALL vib_out(iw, nvib, D, konst, rmass, H_eigval2, particles, Mlist, din, pin, depp, depu)
               END IF
               IF (.NOT. something_frozen .AND. calc_thchdata) THEN
                  ! Spin multiplicity for the electronic entropy (Quickstep only, 1 for all other methods)
                  spin_multiplicity = 1
                  IF (f_env%force_env%in_use == use_qs_force) THEN
                     CALL get_qs_env(f_env%force_env%qs_env, dft_control=dft_control)
                     spin_multiplicity = dft_control%multiplicity
                  END IF
                  CALL get_thch_values(H_eigval2, iw, mass, nvib, inertia, n_rotational_dof, spin_multiplicity, &
                                       minimum_energy, tc_temp, tc_press, get_particles_sym_num(particles, eps_sym))
               END IF
               CALL write_vibrations_molden(input, particles, H_eigval2, D, intensities_d, calc_intens, &
                                            dump_only_positive=.FALSE., logger=logger, list=Mlist, cell=cell)
            ELSE
               IF (output_unit > 0) THEN
                  WRITE (output_unit, '(T2,"VIB| No further vibrational info. Detected a single atom")')
               END IF
            END IF
            ! Deallocate working arrays
            DEALLOCATE (RotTrM)
            DEALLOCATE (Clist)
            DEALLOCATE (Mlist)
            DEALLOCATE (H_eigval1)
            DEALLOCATE (H_eigval2)
            DEALLOCATE (Hint1)
            DEALLOCATE (Hint2)
            DEALLOCATE (rmass)
            DEALLOCATE (konst)
            DEALLOCATE (mass)
            DEALLOCATE (pos0)
            DEALLOCATE (D)
            DEALLOCATE (Hessian)
            DEALLOCATE (Hessian_umw)
            IF (calc_intens) THEN
               DEALLOCATE (dip_deriv)
               DEALLOCATE (polar_deriv)
               DEALLOCATE (tmp_dip)
               DEALLOCATE (tmp_polar)
            END IF
            DEALLOCATE (intensities_d)
            DEALLOCATE (intensities_p)
            DEALLOCATE (depol_p)
            DEALLOCATE (depol_u)
            CALL f_env_rm_defaults(f_env, ierr)
         END IF
      END IF
      CALL cp_print_key_finished_output(output_unit, logger, print_section, "PROGRAM_RUN_INFO")
      CALL cp_print_key_finished_output(output_unit_eig, logger, print_section, "CARTESIAN_EIGS")
      CALL rep_env_release(rep_env)
      CALL timestop(handle)
   END SUBROUTINE vb_anal

! **************************************************************************************************
!> \brief give back a list of moving atoms
!> \param force_env ...
!> \param Ilist ...
!> \author Teodoro Laino 08.2006
! **************************************************************************************************
   SUBROUTINE get_moving_atoms(force_env, Ilist)
      TYPE(force_env_type), POINTER                      :: force_env
      INTEGER, DIMENSION(:), POINTER                     :: Ilist

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'get_moving_atoms'

      INTEGER                                            :: handle, i, ii, ikind, j, ndim, &
                                                            nfixed_atoms, nfixed_atoms_total, nkind
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: ifixd_list, work
      TYPE(cp_subsys_type), POINTER                      :: subsys
      TYPE(fixd_constraint_type), DIMENSION(:), POINTER  :: fixd_list
      TYPE(molecule_kind_list_type), POINTER             :: molecule_kinds
      TYPE(molecule_kind_type), DIMENSION(:), POINTER    :: molecule_kind_set
      TYPE(molecule_kind_type), POINTER                  :: molecule_kind
      TYPE(particle_list_type), POINTER                  :: particles
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      CALL timeset(routineN, handle)
      CALL force_env_get(force_env=force_env, subsys=subsys)

      CALL cp_subsys_get(subsys=subsys, particles=particles, &
                         molecule_kinds=molecule_kinds)

      nkind = molecule_kinds%n_els
      molecule_kind_set => molecule_kinds%els
      particle_set => particles%els

      ! Count the number of fixed atoms
      nfixed_atoms_total = 0
      DO ikind = 1, nkind
         molecule_kind => molecule_kind_set(ikind)
         CALL get_molecule_kind(molecule_kind, nfixd=nfixed_atoms)
         nfixed_atoms_total = nfixed_atoms_total + nfixed_atoms
      END DO
      ndim = SIZE(particle_set) - nfixed_atoms_total
      CPASSERT(ndim >= 0)
      ALLOCATE (Ilist(ndim))

      IF (nfixed_atoms_total /= 0) THEN
         ALLOCATE (ifixd_list(nfixed_atoms_total))
         ALLOCATE (work(nfixed_atoms_total))
         nfixed_atoms_total = 0
         DO ikind = 1, nkind
            molecule_kind => molecule_kind_set(ikind)
            CALL get_molecule_kind(molecule_kind, fixd_list=fixd_list)
            IF (ASSOCIATED(fixd_list)) THEN
               DO ii = 1, SIZE(fixd_list)
                  IF (.NOT. fixd_list(ii)%restraint%active) THEN
                     nfixed_atoms_total = nfixed_atoms_total + 1
                     ifixd_list(nfixed_atoms_total) = fixd_list(ii)%fixd
                  END IF
               END DO
            END IF
         END DO
         CALL sort(ifixd_list, nfixed_atoms_total, work)

         ndim = 0
         j = 1
         Loop_count: DO i = 1, SIZE(particle_set)
            DO WHILE (i > ifixd_list(j))
               j = j + 1
               IF (j > nfixed_atoms_total) EXIT Loop_count
            END DO
            IF (i /= ifixd_list(j)) THEN
               ndim = ndim + 1
               Ilist(ndim) = i
            END IF
         END DO Loop_count
         DEALLOCATE (ifixd_list)
         DEALLOCATE (work)
      ELSE
         i = 1
         ndim = 0
      END IF
      DO j = i, SIZE(particle_set)
         ndim = ndim + 1
         Ilist(ndim) = j
      END DO
      CALL timestop(handle)

   END SUBROUTINE get_moving_atoms

! **************************************************************************************************
!> \brief Dumps results of the vibrational analysis
!> \param iw ...
!> \param nvib ...
!> \param D ...
!> \param k ...
!> \param m ...
!> \param freq ...
!> \param particles ...
!> \param Mlist ...
!> \param intensities_d ...
!> \param intensities_p ...
!> \param depol_p ...
!> \param depol_u ...
!> \author Teodoro Laino 08.2006
! **************************************************************************************************
   SUBROUTINE vib_out(iw, nvib, D, k, m, freq, particles, Mlist, intensities_d, intensities_p, &
                      depol_p, depol_u)
      INTEGER, INTENT(IN)                                :: iw, nvib
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: D
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: k, m, freq
      TYPE(particle_type), DIMENSION(:), POINTER         :: particles
      INTEGER, DIMENSION(:), POINTER                     :: Mlist
      REAL(KIND=dp), DIMENSION(:), POINTER               :: intensities_d, intensities_p, depol_p, &
                                                            depol_u

      CHARACTER(LEN=2)                                   :: element_symbol
      INTEGER                                            :: from, iatom, icol, j, jatom, katom, &
                                                            natom, to
      REAL(KIND=dp)                                      :: fint, pint

      fint = 42.255_dp*massunit*debye**2*bohr**2
      pint = 1.0_dp
      natom = SIZE(D, 1)
      WRITE (UNIT=iw, FMT="(/,T2,'VIB|',T30,'NORMAL MODES - CARTESIAN DISPLACEMENTS')")
      WRITE (UNIT=iw, FMT="(T2,'VIB|')")
      DO jatom = 1, nvib, 3
         from = jatom
         to = MIN(from + 2, nvib)
         WRITE (UNIT=iw, FMT="(T2,'VIB|',13X,3(8X,I5,8X))") &
            (icol, icol=from, to)
         WRITE (UNIT=iw, FMT="(T2,'VIB|Frequency (cm^-1)',3(1X,ES17.10E2,2X))") &
            (freq(icol), icol=from, to)
         IF (ASSOCIATED(intensities_d)) THEN
            WRITE (UNIT=iw, FMT="(T2,'VIB|IR int (KM/Mole) ',3(1X,ES17.10E2,2X))") &
               (fint*intensities_d(icol)**2, icol=from, to)
         END IF
         IF (ASSOCIATED(intensities_p)) THEN
            WRITE (UNIT=iw, FMT="(T2,'VIB|Raman (A^4/amu)  ',3(1X,ES17.10E2,2X))") &
               (pint*intensities_p(icol), icol=from, to)
            WRITE (UNIT=iw, FMT="(T2,'VIB|Depol Ratio (P)  ',3(1X,ES17.10E2,2X))") &
               (depol_p(icol), icol=from, to)
            WRITE (UNIT=iw, FMT="(T2,'VIB|Depol Ratio (U)  ',3(1X,ES17.10E2,2X))") &
               (depol_u(icol), icol=from, to)
         END IF
         WRITE (UNIT=iw, FMT="(T2,'VIB|Red.Masses (a.u.)',3(1X,ES17.10E2,2X))") &
            (m(icol), icol=from, to)
         WRITE (UNIT=iw, FMT="(T2,'VIB|Frc consts (a.u.)',3(1X,ES17.10E2,2X))") &
            (k(icol), icol=from, to)
         WRITE (UNIT=iw, FMT="(T2,' ATOM',2X,'EL',10X,3(3X,'  X  ',1X,'  Y  ',1X,'  Z  '))")
         DO iatom = 1, natom, 3
            katom = iatom/3
            IF (MOD(iatom, 3) /= 0) katom = katom + 1
            CALL get_atomic_kind(atomic_kind=particles(Mlist(katom))%atomic_kind, &
                                 element_symbol=element_symbol)
            WRITE (UNIT=iw, FMT="(T2,I5,2X,A2,10X,3(3X,2(F5.2,1X),F5.2))") &
               Mlist(katom), element_symbol, &
               ((D(iatom + j, icol), j=0, 2), icol=from, to)
         END DO
         WRITE (UNIT=iw, FMT="(/)")
      END DO

   END SUBROUTINE vib_out

! **************************************************************************************************
!> \brief Generates the transformation matrix from hessian in cartesian into
!>      internal coordinates (based on Gram-Schmidt orthogonalization)
!> \param mat ...
!> \param dof ...
!> \param Dout ...
!> \param full ...
!> \param natoms ...
!> \author Teodoro Laino 08.2006
! **************************************************************************************************
   SUBROUTINE build_D_matrix(mat, dof, Dout, full, natoms)
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: mat
      INTEGER, INTENT(IN)                                :: dof
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: Dout
      LOGICAL, OPTIONAL                                  :: full
      INTEGER, INTENT(IN)                                :: natoms

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'build_D_matrix'

      INTEGER                                            :: handle, i, ifound, iseq, j, nvib
      LOGICAL                                            :: my_full
      REAL(KIND=dp)                                      :: norm
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: work
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: D

      CALL timeset(routineN, handle)
      my_full = .TRUE.
      IF (PRESENT(full)) my_full = full
      ! Generate the missing vectors of the orthogonal basis set
      nvib = 3*natoms - dof
      ALLOCATE (work(3*natoms))
      ALLOCATE (D(3*natoms, 3*natoms))
      ! Check First orthogonality in the first element of the basis set
      DO i = 1, dof
         D(:, i) = mat(:, i)
         DO j = i + 1, dof
            norm = DOT_PRODUCT(mat(:, i), mat(:, j))
            IF (ABS(norm) > thrs_motion) THEN
               CPWARN("Orthogonality error in transformation matrix")
            END IF
         END DO
      END DO
      ! Generate the nvib orthogonal vectors
      iseq = 0
      ifound = 0
      DO WHILE (ifound /= nvib)
         iseq = iseq + 1
         CPASSERT(iseq <= 3*natoms)
         work = 0.0_dp
         work(iseq) = 1.0_dp
         ! Gram Schmidt orthogonalization
         DO i = 1, dof + ifound
            norm = DOT_PRODUCT(work, D(:, i))
            work(:) = work - norm*D(:, i)
         END DO
         ! Check norm of the new generated vector
         norm = NORM2(work)
         IF (norm >= 10E4_dp*thrs_motion) THEN
            ! Accept new vector
            ifound = ifound + 1
            D(:, dof + ifound) = work/norm
         END IF
      END DO
      CPASSERT(dof + ifound == 3*natoms)
      IF (my_full) THEN
         Dout = D
      ELSE
         Dout = D(:, dof + 1:)
      END IF
      DEALLOCATE (work)
      DEALLOCATE (D)
      CALL timestop(handle)
   END SUBROUTINE build_D_matrix

! **************************************************************************************************
!> \brief Calculate a few thermochemical  properties from vibrational analysis
!>         It is supposed to work for molecules in the gas phase and without constraints
!> \param freqs ...
!> \param iw ...
!> \param mass ...
!> \param nvib ...
!> \param inertia principal moments of inertia in atomic units
!> \param n_rotational_dof number of rotations removed from the Hessian matrix: 3 for a non-linear
!>        molecule, 2 for a linear molecule, 0 with FULLY_PERIODIC
!> \param spin spin multiplicity
!> \param totene ...
!> \param temp ...
!> \param pressure ...
!> \param sym_num ...
!> \author MI 10:2015
! **************************************************************************************************

   SUBROUTINE get_thch_values(freqs, iw, mass, nvib, inertia, n_rotational_dof, spin, totene, temp, &
                              pressure, sym_num)

      REAL(KIND=dp), DIMENSION(:)                        :: freqs
      INTEGER, INTENT(IN)                                :: iw
      REAL(KIND=dp), DIMENSION(:)                        :: mass
      INTEGER, INTENT(IN)                                :: nvib
      REAL(KIND=dp), INTENT(IN)                          :: inertia(3)
      INTEGER, INTENT(IN)                                :: n_rotational_dof, spin
      REAL(KIND=dp), INTENT(IN)                          :: totene, temp, pressure
      INTEGER, INTENT(IN)                                :: sym_num

      INTEGER                                            :: i, n_freqs_left_out, natoms
      REAL(KIND=dp) :: el_entropy, entropy, exp_min_one, fact, fact2, freq_arg, freq_arg2, &
         freqsum, Gibbs, heat_capacity, mass_tot, one_min_exp, partition_function, rot_cv, &
         rot_energy, rot_entropy, rot_part_func, rotvibtra, tran_cv, tran_energy, tran_enthalpy, &
         tran_entropy, tran_part_func, vib_cv, vib_energy, vib_entropy, vib_part_func, zpe
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: mass_kg

!    temp = 273.150_dp ! in Kelvin
!    pressure = 101325.0_dp ! in Pascal

!   Imaginary frequencies (printed as negative numbers) and zero frequencies are left out
      n_freqs_left_out = COUNT(freqs(1:nvib) <= 0.0_dp)
      freqsum = SUM(freqs(1:nvib), MASK=freqs(1:nvib) > 0.0_dp)

!   ZPE
      zpe = 0.5_dp*(h_bar*2._dp*pi)*freqsum*(hertz/wavenumbers)*n_avogadro

      el_entropy = (n_avogadro*boltzmann)*LOG(REAL(spin, KIND=dp))
!
      natoms = SIZE(mass)
      ALLOCATE (mass_kg(natoms))
      mass_kg(:) = mass(:)**2*e_mass
      mass_tot = SUM(mass_kg)

!   ROTATIONAL: Partition function and Entropy
!   fact*I = 2*I*k_B*T/h_bar**2 for a moment of inertia I in atomic units
      fact = temp*2.0_dp*boltzmann/(h_bar*h_bar)*e_mass*a_bohr**2
      SELECT CASE (n_rotational_dof)
      CASE (3)
         ! non-linear molecule
         rot_part_func = SQRT(pi*fact**3*PRODUCT(inertia))/REAL(sym_num, KIND=dp)
      CASE (2)
         ! linear molecule: one moment of inertia is nearly zero, the other two are equal
         rot_part_func = fact*MAXVAL(inertia)/REAL(sym_num, KIND=dp)
      CASE (0)
         ! FULLY_PERIODIC: the rotations are among the vibrations; translation as for an ideal gas
         rot_part_func = 1.0_dp
      CASE DEFAULT
         CPABORT("Thermochemistry needs three rotations, two (linear molecule) or none (FULLY_PERIODIC).")
      END SELECT
!   Each rotation contributes R/2 to the heat capacity and R*T/2 to the energy
      rot_cv = 0.5_dp*REAL(n_rotational_dof, KIND=dp)*n_avogadro*boltzmann
      rot_energy = rot_cv*temp
      rot_entropy = n_avogadro*boltzmann*LOG(rot_part_func) + rot_cv

!   TRANSLATIONAL: Partition function and Entropy
      tran_part_func = (boltzmann*temp)**2.5_dp/(pressure*(h_bar*2.0_dp*pi)**3.0_dp)*(2.0_dp*pi*mass_tot)**1.5_dp
      tran_entropy = n_avogadro*boltzmann*(LOG(tran_part_func) + 2.5_dp)
      tran_energy = 1.5_dp*n_avogadro*boltzmann*temp
      tran_enthalpy = 2.5_dp*n_avogadro*boltzmann*temp
      tran_cv = 2.5_dp*n_avogadro*boltzmann

!   VIBRATIONAL:  Partition function and Entropy
      vib_part_func = 1.0_dp
      vib_energy = 0.0_dp
      vib_entropy = 0.0_dp
      vib_cv = 0.0_dp
      fact = 2.0_dp*pi*h_bar/boltzmann/temp*hertz/wavenumbers
      fact2 = 2.0_dp*pi*h_bar*hertz/wavenumbers
      DO i = 1, nvib
         IF (freqs(i) <= 0.0_dp) CYCLE
         freq_arg = fact*freqs(i)
         freq_arg2 = fact2*freqs(i)
         exp_min_one = EXP(freq_arg) - 1.0_dp
         one_min_exp = 1.0_dp - EXP(-freq_arg)
!dbg
!  write(*,*) 'freq ', i, freqs(i), exp_min_one , one_min_exp
!  note: this is based on the rigid-rotor harmonic oscillator (RRHO) model, which
!  behaves badly with very low frequencies that make exp_min_one and one_min_exp
!  numerically close to 0 and cause divergence of the vib_entropy term; perhaps
!  implementing the quasi-RRHO methods (Grimme/Minenkov) can address this problem.
!      vib_part_func = vib_part_func*(1.0_dp/(1.0_dp - exp(-fact*freqs(i))))
         vib_part_func = vib_part_func*(1.0_dp/one_min_exp)
!      vib_energy = vib_energy + fact2*freqs(i)*0.5_dp+fact2*freqs(i)/(exp(fact*freqs(i))-1.0_dp)
         vib_energy = vib_energy + freq_arg2*0.5_dp + freq_arg2/exp_min_one
!      vib_entropy = vib_entropy +fact*freqs(i)/(exp(fact*freqs(i))-1.0_dp)-log(1.0_dp - exp(-fact*freqs(i)))
         vib_entropy = vib_entropy + freq_arg/exp_min_one - LOG(one_min_exp)
!      vib_cv = vib_cv + fact*fact*freqs(i)*freqs(i)*exp(fact*freqs(i))/(exp(fact*freqs(i))-1.0_dp)/(exp(fact*freqs(i))-1.0_dp)
         vib_cv = vib_cv + freq_arg*freq_arg*EXP(freq_arg)/exp_min_one/exp_min_one
      END DO
      vib_energy = vib_energy*n_avogadro ! it contains already ZPE
      vib_entropy = vib_entropy*(n_avogadro*boltzmann)
      vib_cv = vib_cv*(n_avogadro*boltzmann)

!   SUMMARY
!dbg
!    write(*,*) 'part ', rot_part_func,tran_part_func,vib_part_func
      partition_function = rot_part_func*tran_part_func*vib_part_func
!dbg
!    write(*,*) 'entropy ', el_entropy,rot_entropy,tran_entropy,vib_entropy

      entropy = el_entropy + rot_entropy + tran_entropy + vib_entropy
!dbg
!    write(*,*) 'energy ', rot_energy , tran_enthalpy , vib_energy, totene*kjmol*1000.0_dp

      rotvibtra = rot_energy + tran_enthalpy + vib_energy
!dbg
!    write(*,*) 'cv ', rot_cv, tran_cv, vib_cv
      heat_capacity = vib_cv + tran_cv + rot_cv

!   Free energy in J/mol: internal energy + PV - TS
      Gibbs = vib_energy + rot_energy + tran_enthalpy - temp*entropy

      DEALLOCATE (mass_kg)

      IF (iw > 0) THEN
         WRITE (UNIT=iw, FMT="(/,T2,'VIB|',T30,'NORMAL MODES - THERMOCHEMICAL DATA')")
         WRITE (UNIT=iw, FMT="(T2,'VIB|',T16,'[q = gamma only, rigid-rotor harmonic oscillator (RRHO) model]')")

         WRITE (UNIT=iw, FMT="(/,T2,'VIB|', T10, 'Symmetry number:',T65,I16)") sym_num
         WRITE (UNIT=iw, FMT="(T2,'VIB|', T10, 'Spin multiplicity:',T65,I16)") spin
         WRITE (UNIT=iw, FMT="(T2,'VIB|', T10, 'Number of rotations:',T65,I16)") n_rotational_dof
         IF (n_rotational_dof == 0) THEN
            WRITE (UNIT=iw, FMT="(T2,'VIB|', T10, 'No rotational part; translational part as for an ideal gas')")
         END IF
         IF (n_freqs_left_out > 0) THEN
            WRITE (UNIT=iw, FMT="(T2,'VIB|', T10, 'Imaginary or zero frequencies left out:',T65,I16)") n_freqs_left_out
         END IF
         WRITE (UNIT=iw, FMT="(T2,'VIB|', T10, 'Temperature [K]:',T65,F16.2)") temp
         WRITE (UNIT=iw, FMT="(T2,'VIB|', T10, 'Pressure [Pa]:',T65,F16.2)") pressure

         WRITE (UNIT=iw, FMT="(/,T2,'VIB|', T10, 'Electronic energy (U) [kJ/mol]:',T55,F26.8)") totene*kjmol
         WRITE (UNIT=iw, FMT="(T2,'VIB|', T10, 'Zero-point correction [kJ/mol]:',T55,F26.8)") zpe/1000.0_dp
         WRITE (UNIT=iw, FMT="(T2,'VIB|', T10, 'Entropy [kJ/(mol K)]:',T55,F26.8)") entropy/1000.0_dp
         WRITE (UNIT=iw, FMT="(T2,'VIB|', T10, 'Enthalpy correction (H-U) [kJ/mol]:',T55,F26.8)") rotvibtra/1000.0_dp
         WRITE (UNIT=iw, FMT="(T2,'VIB|', T10, 'Gibbs energy correction [kJ/mol]:',T55,F26.8)") Gibbs/1000.0_dp
         WRITE (UNIT=iw, FMT="(T2,'VIB|', T10, 'Heat capacity [kJ/(mol*K)]:',T65,F16.8)") heat_capacity/1000.0_dp
         WRITE (UNIT=iw, FMT="(/)")
      END IF

   END SUBROUTINE get_thch_values

! **************************************************************************************************
!> \brief Rotational symmetry number of the molecule from its point group.
!> \param particles ...
!> \param eps_sym accuracy for the detection of the symmetry
!> \return ...
! **************************************************************************************************
   FUNCTION get_particles_sym_num(particles, eps_sym) RESULT(sym_num)
      TYPE(particle_type), DIMENSION(:), INTENT(IN)      :: particles
      REAL(KIND=dp), INTENT(IN)                          :: eps_sym
      INTEGER                                            :: sym_num

      INTEGER                                            :: i, natom
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atype
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: weight
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: coord
      TYPE(molsym_type), POINTER                         :: mol_sym

      NULLIFY (mol_sym)
      natom = SIZE(particles)
      ALLOCATE (coord(3, natom), atype(natom), weight(natom))
      DO i = 1, natom
         CALL get_atomic_kind(atomic_kind=particles(i)%atomic_kind, kind_number=atype(i), mass=weight(i))
         coord(1:3, i) = particles(i)%r(1:3)
      END DO
      weight(:) = weight(:)/massunit

      CALL molecular_symmetry(mol_sym, eps_sym, coord, atype, weight)
      sym_num = get_symmetry_number(mol_sym)
      CALL release_molsym(mol_sym)

      DEALLOCATE (coord, atype, weight)

   END FUNCTION get_particles_sym_num

! **************************************************************************************************
!> \brief write out the non-orthogalized, i.e. without rotation and translational symmetry removed,
!>        eigenvalues and eigenvectors of the Cartesian Hessian in unformatted binary file
!> \param unit : the output unit to write to
!> \param dof  : total degrees of freedom, i.e. the rank of the Hessian matrix
!> \param eigenvalues  : eigenvalues of the Hessian matrix
!> \param eigenvectors : matrix with each column being the eigenvectors of the Hessian matrix
!> \author Lianheng Tong - 2016/04/20
! **************************************************************************************************
   SUBROUTINE write_eigs_unformatted(unit, dof, eigenvalues, eigenvectors)
      INTEGER, INTENT(IN)                                :: unit, dof
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: eigenvalues
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: eigenvectors

      CHARACTER(LEN=*), PARAMETER :: routineN = 'write_eigs_unformatted'

      INTEGER                                            :: handle, jj

      CALL timeset(routineN, handle)
      IF (unit > 0) THEN
         ! degrees of freedom, i.e. the rank
         WRITE (unit) dof
         ! eigenvalues in one record
         WRITE (unit) eigenvalues(1:dof)
         ! eigenvectors: each record contains an eigenvector
         DO jj = 1, dof
            WRITE (unit) eigenvectors(1:dof, jj)
         END DO
      END IF
      CALL timestop(handle)

   END SUBROUTINE write_eigs_unformatted

!**************************************************************************************************
!> \brief Write the Hessian matrix into a (unformatted) binary file
!> \param vib_section vibrational analysis section
!> \param para_env mpi environment
!> \param ncoord 3 times the number of atoms
!> \param globenv global environment
!> \param Hessian the Hessian matrix
!> \param logger the logger
! **************************************************************************************************
   SUBROUTINE write_va_hessian(vib_section, para_env, ncoord, globenv, Hessian, logger)

      TYPE(section_vals_type), POINTER                   :: vib_section
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER                                            :: ncoord
      TYPE(global_environment_type), POINTER             :: globenv
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: Hessian
      TYPE(cp_logger_type), POINTER                      :: logger

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'write_va_hessian'

      INTEGER                                            :: handle, hesunit, i, j, ndf
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct_hes
      TYPE(cp_fm_type)                                   :: hess_mat

      CALL timeset(routineN, handle)

      hesunit = cp_print_key_unit_nr(logger, vib_section, "PRINT%HESSIAN", &
                                     extension=".hess", file_form="UNFORMATTED", file_action="WRITE", &
                                     file_position="REWIND")

      NULLIFY (blacs_env)
      CALL cp_blacs_env_create(blacs_env, para_env, globenv%blacs_grid_layout, &
                               globenv%blacs_repeatable)
      ndf = ncoord
      CALL cp_fm_struct_create(fm_struct_hes, para_env=para_env, context=blacs_env, &
                               nrow_global=ndf, ncol_global=ndf)
      CALL cp_fm_create(hess_mat, fm_struct_hes, name="hess_mat")
      CALL cp_fm_set_all(hess_mat, alpha=0.0_dp, beta=0.0_dp)

      DO i = 1, ncoord
         DO j = 1, ncoord
            CALL cp_fm_set_element(hess_mat, i, j, Hessian(i, j))
         END DO
      END DO
      CALL cp_fm_write_unformatted(hess_mat, hesunit)

      CALL cp_print_key_finished_output(hesunit, logger, vib_section, "PRINT%HESSIAN")

      CALL cp_fm_struct_release(fm_struct_hes)
      CALL cp_fm_release(hess_mat)
      CALL cp_blacs_env_release(blacs_env)

      CALL timestop(handle)

   END SUBROUTINE write_va_hessian

END MODULE vibrational_analysis
