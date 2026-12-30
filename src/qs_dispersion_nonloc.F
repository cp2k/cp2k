!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Calculation of non local dispersion functionals
!>  Some routines adapted from:
!>  Copyright (C) 2001-2009 Quantum ESPRESSO group
!>  Copyright (C) 2009 Brian Kolb, Timo Thonhauser - Wake Forest University
!>  This file is distributed under the terms of the
!>  GNU General Public License. See the file `License'
!>  in the root directory of the present distribution,
!>  or http://www.gnu.org/copyleft/gpl.txt .
!> \author JGH
! **************************************************************************************************
MODULE qs_dispersion_nonloc
   USE bibliography,                    ONLY: Dion2004,&
                                              Romanperez2009,&
                                              Sabatini2013,&
                                              cite_reference
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_files,                        ONLY: close_file,&
                                              open_file
   USE input_constants,                 ONLY: vdw_nl_DRSLL,&
                                              vdw_nl_LMKLL,&
                                              vdw_nl_RVV10,&
                                              xc_vdw_fun_nonloc
   USE input_section_types,             ONLY: section_get_ival,&
                                              section_get_rval,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: default_path_length,&
                                              dp,&
                                              int_8
   USE mathconstants,                   ONLY: pi,&
                                              rootpi
   USE message_passing,                 ONLY: mp_para_env_type
   USE pw_env_types,                    ONLY: pw_env_get,&
                                              pw_env_type
   USE pw_grid_types,                   ONLY: FULLSPACE,&
                                              HALFSPACE,&
                                              pw_grid_type
   USE pw_grids,                        ONLY: pw_grid_compare
   USE pw_methods,                      ONLY: pw_axpy,&
                                              pw_copy,&
                                              pw_derive,&
                                              pw_scale,&
                                              pw_transfer,&
                                              pw_zero
   USE pw_pool_types,                   ONLY: pw_pool_type
   USE pw_types,                        ONLY: pw_c1d_gs_type,&
                                              pw_r3d_rs_type
   USE qs_dispersion_types,             ONLY: qs_dispersion_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE virial_types,                    ONLY: virial_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   REAL(KIND=dp), PARAMETER :: epsr = 1.e-12_dp
   INTEGER, DIMENSION(3, 3), PARAMETER :: nd = RESHAPE([1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'qs_dispersion_nonloc'

   PUBLIC :: qs_dispersion_nonloc_init, calculate_vxc_nlvdw
   PUBLIC :: qs_fxc_nlvdw_fdiff, qs_fxc_nlvdw_apply
   PUBLIC :: prepare_nlvdw_density, return_nlvdw_potential

! **************************************************************************************************

CONTAINS

! **************************************************************************************************
!> \brief ...
!> \param dispersion_env ...
!> \param para_env ...
! **************************************************************************************************
   SUBROUTINE qs_dispersion_nonloc_init(dispersion_env, para_env)
      TYPE(qs_dispersion_type), POINTER                  :: dispersion_env
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'qs_dispersion_nonloc_init'

      CHARACTER(LEN=default_path_length)                 :: filename
      INTEGER                                            :: funit, handle, ipair, itable, nqs, &
                                                            nr_points, vdw_type

      CALL timeset(routineN, handle)

      SELECT CASE (dispersion_env%nl_type)
      CASE DEFAULT
         CPABORT("Unknown vdW-DF functional")
      CASE (vdw_nl_DRSLL, vdw_nl_LMKLL)
         CALL cite_reference(Dion2004)
      CASE (vdw_nl_RVV10)
         CALL cite_reference(Sabatini2013)
      END SELECT
      CALL cite_reference(RomanPerez2009)

      vdw_type = dispersion_env%type
      SELECT CASE (vdw_type)
      CASE DEFAULT
         ! do nothing
      CASE (xc_vdw_fun_nonloc)
         ! setup information on non local functionals
         filename = dispersion_env%kernel_file_name
         IF (para_env%is_source()) THEN
            ! Read the kernel information from file "filename"
            CALL open_file(file_name=filename, unit_number=funit, file_form="FORMATTED")
            READ (funit, *) nqs, nr_points
            READ (funit, *) dispersion_env%r_max
         END IF
         CALL para_env%bcast(nqs)
         CALL para_env%bcast(nr_points)
         CALL para_env%bcast(dispersion_env%r_max)
         ALLOCATE (dispersion_env%q_mesh(nqs), dispersion_env%kernel_table(nqs*(nqs + 1)/2, 0:nr_points, 2))
         dispersion_env%nqs = nqs
         dispersion_env%nr_points = nr_points
         IF (para_env%is_source()) THEN
            !! Read in the values of the q points used to generate this kernel
            READ (funit, "(1p, 4e23.14)") dispersion_env%q_mesh
            ! The file stores kernel values followed by second derivatives, both in
            ! lower-triangular pair order. Keep this immutable table in packed form.
            DO itable = 1, 2
               DO ipair = 1, nqs*(nqs + 1)/2
                  READ (funit, "(1p, 4e23.14)") dispersion_env%kernel_table(ipair, 0:nr_points, itable)
               END DO
            END DO
            CALL close_file(unit_number=funit)
         END IF
         CALL para_env%bcast(dispersion_env%q_mesh)
         CALL para_env%bcast(dispersion_env%kernel_table)
         ! 2nd derivates for interpolation
         ALLOCATE (dispersion_env%d2y_dx2(nqs, nqs))
         CALL initialize_spline_interpolation(dispersion_env%q_mesh, dispersion_env%d2y_dx2)
         !
         dispersion_env%q_cut = dispersion_env%q_mesh(nqs)
         dispersion_env%q_min = dispersion_env%q_mesh(1)
         dispersion_env%dk = 2.0_dp*pi/dispersion_env%r_max

      END SELECT

      CALL timestop(handle)

   END SUBROUTINE qs_dispersion_nonloc_init

! **************************************************************************************************
!> \brief Calculates the non-local vdW functional using the method of Soler
!>        For spin polarized cases we use E(a,b) = E(a+b), i.e. total density
!> \param vxc_r ...
!> \param rho ...
!> \param drho ...
!> \param edispersion ...
!> \param dispersion_env ...
!> \param energy_only ...
!> \param pw_pool ...
!> \param para_env ...
!> \param virial ...
! **************************************************************************************************
   SUBROUTINE calculate_vxc_nlvdw(vxc_r, rho, drho, edispersion, &
                                  dispersion_env, energy_only, pw_pool, para_env, virial)
      TYPE(pw_r3d_rs_type)                               :: vxc_r
      REAL(KIND=dp), DIMENSION(:)                        :: rho
      REAL(KIND=dp), DIMENSION(:, :)                     :: drho
      REAL(KIND=dp), INTENT(OUT)                         :: edispersion
      TYPE(qs_dispersion_type), POINTER                  :: dispersion_env
      LOGICAL, INTENT(IN)                                :: energy_only
      TYPE(pw_pool_type), POINTER                        :: pw_pool
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(virial_type), OPTIONAL, POINTER               :: virial

      CHARACTER(LEN=*), PARAMETER :: routineN = 'calculate_vxc_nlvdw'

      INTEGER                                            :: handle, handle_fft, i, i_grid, idir, &
                                                            nl_type, np, nqs, s
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: q_low
      LOGICAL                                            :: use_virial
      REAL(KIND=dp)                                      :: b_value, beta, Ec_nl, sumnp
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: dq0_dgradrho, dq0_drho, hpot, inv_dq, &
                                                            q0, theta_scale
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: poly_c
      REAL(KIND=dp), CONTIGUOUS, POINTER                 :: tmp_1d(:), vxc_1d(:)
      REAL(KIND=dp), DIMENSION(:), POINTER               :: q_mesh
      TYPE(pw_c1d_gs_type)                               :: tmp_g
      TYPE(pw_c1d_gs_type), ALLOCATABLE, DIMENSION(:)    :: thetas_g
      TYPE(pw_grid_type), POINTER                        :: grid
      TYPE(pw_r3d_rs_type)                               :: tmp_r

      CALL timeset(routineN, handle)

      IF (PRESENT(virial)) THEN
         use_virial = virial%pv_calculate .AND. (.NOT. virial%pv_numer)
      ELSE
         use_virial = .FALSE.
      END IF
      IF (use_virial) THEN
         CPASSERT(.NOT. energy_only)
      END IF

      nl_type = dispersion_env%nl_type

      b_value = dispersion_env%b_value
      beta = 0.03125_dp*(3.0_dp/(b_value**2.0_dp))**0.75_dp

      CALL pw_pool%create_pw(tmp_g)
      CALL pw_pool%create_pw(tmp_r)
      np = SIZE(tmp_r%array)
      tmp_1d(1:np) => tmp_r%array

      !! ---------------------------------------------------------------------------------
      !! Find the value of q0 for all assigned grid points.  q is defined in equations
      !! 11 and 12 of DION and q0 is the saturated version of q defined in equation
      !! 5 of SOLER.  This routine also returns the derivatives of the q0s with respect
      !! to the charge-density and the gradient of the charge-density.  These are needed
      !! for the potential calculated below.
      !! ---------------------------------------------------------------------------------

      IF (energy_only) THEN
         ALLOCATE (q0(np))
         SELECT CASE (nl_type)
         CASE DEFAULT
            CPABORT("Unknown vdW-DF functional")
         CASE (vdw_nl_DRSLL, vdw_nl_LMKLL)
            CALL get_q0_on_grid_eo_vdw(rho, drho, q0, dispersion_env)
         CASE (vdw_nl_RVV10)
            CALL get_q0_on_grid_eo_rvv10(rho, drho, q0, dispersion_env)
         END SELECT
      ELSE
         ALLOCATE (q0(np), dq0_drho(np), dq0_dgradrho(np))
         SELECT CASE (nl_type)
         CASE DEFAULT
            CPABORT("Unknown vdW-DF functional")
         CASE (vdw_nl_DRSLL, vdw_nl_LMKLL)
            CALL get_q0_on_grid_vdw(rho, drho, q0, dq0_drho, dq0_dgradrho, dispersion_env)
         CASE (vdw_nl_RVV10)
            CALL get_q0_on_grid_rvv10(rho, drho, q0, dq0_drho, dq0_dgradrho, dispersion_env)
         END SELECT
      END IF

      ! Generate one theta channel directly in the FFT workspace using compact local cubic
      ! polynomial tables. Keep theta_scale only for rVV10 (DRSLL/LMKLL uses rho directly).
      nqs = dispersion_env%nqs
      q_mesh => dispersion_env%q_mesh
      ALLOCATE (q_low(np), inv_dq(nqs - 1), poly_c(4, nqs - 1, nqs))
      CALL build_spline_poly_tables(q_mesh, dispersion_env%d2y_dx2, inv_dq, poly_c)
      IF (nl_type == vdw_nl_RVV10) THEN
         ALLOCATE (theta_scale(np))
         CALL find_spline_intervals(q0, rho, dispersion_env, q_low, theta_scale)
      ELSE
         CALL find_spline_intervals(q0, rho, dispersion_env, q_low)
      END IF
      ALLOCATE (thetas_g(nqs))
      CALL timeset("vdW_theta_forward", handle_fft)
      DO i = 1, nqs
         IF (nl_type == vdw_nl_RVV10) THEN
            CALL build_theta(i, q_low, q0, theta_scale, inv_dq, poly_c, q_mesh, tmp_1d)
         ELSE
            CALL build_theta(i, q_low, q0, rho, inv_dq, poly_c, q_mesh, tmp_1d)
         END IF
         CALL pw_pool%create_pw(thetas_g(i))
         CALL pw_transfer(tmp_r, thetas_g(i))
      END DO
      CALL timestop(handle_fft)
      IF (nl_type == vdw_nl_RVV10) DEALLOCATE (theta_scale)
      grid => thetas_g(1)%pw_grid
      !! ---------------------------------------------------------------------------------------------
      !! Carry out the integration in equation 8 of SOLER.  This also turns the thetas array into the
      !! precursor to the u_i(k) array which is inverse fourier transformed to get the u_i(r) functions
      !! of SOLER equation 11.  Add the energy we find to the output variable etxc.
      !! --------------------------------------------------------------------------------------------------
      sumnp = np
      CALL para_env%sum(sumnp)
      IF (use_virial) THEN
         ! calculates kernel contribution to stress
         CALL vdW_energy(thetas_g, dispersion_env, Ec_nl, energy_only, virial)
         SELECT CASE (nl_type)
         CASE (vdw_nl_RVV10)
            Ec_nl = 0.5_dp*Ec_nl + beta*SUM(rho(:))*grid%vol/sumnp
         END SELECT
         ! calculates energy contribution to stress
         ! potential contribution to stress is calculated together with other potentials (Hxc)
         DO idir = 1, 3
            virial%pv_xc(idir, idir) = virial%pv_xc(idir, idir) + Ec_nl
         END DO
      ELSE
         CALL vdW_energy(thetas_g, dispersion_env, Ec_nl, energy_only)
         SELECT CASE (nl_type)
         CASE (vdw_nl_RVV10)
            Ec_nl = 0.5_dp*Ec_nl + beta*SUM(rho(:))*grid%vol/sumnp
         END SELECT
      END IF
      CALL para_env%sum(Ec_nl)
      IF (nl_type == vdw_nl_RVV10) Ec_nl = Ec_nl*dispersion_env%scale_rvv10
      edispersion = Ec_nl

      IF (energy_only) THEN
         DO i = 1, nqs
            CALL pw_pool%give_back_pw(thetas_g(i))
         END DO
         DEALLOCATE (q0, q_low, inv_dq, poly_c)
      ELSE
         ! Accumulate U_p directly into vxc_r and U_p' into hpot as each inverse FFT
         ! finishes, returning each thetas_g channel immediately. Preserve the original
         ! potential-side knot convention at interior mesh knots.
         vxc_1d(1:np) => vxc_r%array
         ALLOCATE (hpot(np))
!$OMP PARALLEL DO DEFAULT(NONE) SHARED(np, nqs, q_low, q0, q_mesh, vxc_1d, hpot) PRIVATE(s)
         DO i_grid = 1, np
            s = q_low(i_grid)
            IF (s > 0 .AND. s < nqs - 1) THEN
               IF (q0(i_grid) == q_mesh(s + 1)) q_low(i_grid) = s + 1
            END IF
            vxc_1d(i_grid) = 0.0_dp
            hpot(i_grid) = 0.0_dp
         END DO
!$OMP END PARALLEL DO
         CALL timeset("vdW_theta_inverse", handle_fft)
         DO i = 1, nqs
            CALL pw_transfer(thetas_g(i), tmp_r)
            CALL pw_pool%give_back_pw(thetas_g(i))
            CALL accumulate_potential(i, q_low, q0, inv_dq, poly_c, q_mesh, tmp_1d, vxc_1d, hpot)
         END DO
         CALL timestop(handle_fft)
         DEALLOCATE (q_low, inv_dq, poly_c)

         ! Finalize vxc_1d and hpot in-place from their accumulated spline contractions.
         IF (use_virial) THEN
            grid => tmp_g%pw_grid
            CALL get_potential(q0, dq0_drho, dq0_dgradrho, rho, vxc_1d, hpot, &
                               dispersion_env, drho, grid%dvol, virial)
         ELSE
            CALL get_potential(q0, dq0_drho, dq0_dgradrho, rho, vxc_1d, hpot, &
                               dispersion_env)
         END IF
         DEALLOCATE (q0, dq0_drho, dq0_dgradrho)
         SELECT CASE (nl_type)
         CASE (vdw_nl_RVV10)
!$OMP PARALLEL DO DEFAULT(NONE) SHARED(np, vxc_1d, hpot, beta, dispersion_env)
            DO i_grid = 1, np
               vxc_1d(i_grid) = (0.5_dp*vxc_1d(i_grid) + beta)*dispersion_env%scale_rvv10
               hpot(i_grid) = 0.5_dp*dispersion_env%scale_rvv10*hpot(i_grid)
            END DO
!$OMP END PARALLEL DO
         END SELECT
         NULLIFY (vxc_1d)

         CALL combine_nlvdw_potential(vxc_r, drho, hpot, tmp_r, tmp_g, pw_pool)

      END IF

      NULLIFY (tmp_1d)

      CALL pw_pool%give_back_pw(tmp_r)
      CALL pw_pool%give_back_pw(tmp_g)

      DEALLOCATE (thetas_g)

      CALL timestop(handle)

   END SUBROUTINE calculate_vxc_nlvdw

! **************************************************************************************************
!> \brief Second derivative of nl-vdW potential
!> \param qs_env ...
!> \param xc_section ...
!> \param dispersion_env ...
!> \param rho0_r ...
!> \param rho1_r ...
!> \param fxc_rho ...
!> \param virial_xc if present: the stress of the nl-vdW kernel applied to rho1_r is added, as
!>        virial_xc of qs_fxc_apply
! **************************************************************************************************
   SUBROUTINE qs_fxc_nlvdw_apply(qs_env, xc_section, dispersion_env, rho0_r, rho1_r, fxc_rho, &
                                 virial_xc)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(section_vals_type), POINTER                   :: xc_section
      TYPE(qs_dispersion_type), POINTER                  :: dispersion_env
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: rho0_r, rho1_r, fxc_rho
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(INOUT), &
         OPTIONAL                                        :: virial_xc

      CHARACTER(LEN=*), PARAMETER :: routineN = 'qs_fxc_nlvdw_apply'

      INTEGER                                            :: handle, ispin, nspins, nsteps, order, vdw
      LOGICAL                                            :: vdW_nl
      REAL(KIND=dp)                                      :: eps_delta
      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(pw_pool_type), POINTER                        :: auxbas_pw_pool
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: fxc_vdw

      CALL timeset(routineN, handle)

      ! nonlocal vdW functionals
      vdW_nl = .FALSE.
      CALL section_vals_val_get(xc_section, "VDW_POTENTIAL%POTENTIAL_TYPE", i_val=vdw)
      vdW_nl = (vdw == xc_vdw_fun_nonloc)
      IF (vdW_nl) THEN
         nsteps = section_get_ival(xc_section, "NSTEPS")
         order = 2*nsteps
         eps_delta = section_get_rval(xc_section, "STEP_SIZE")
         nspins = SIZE(rho0_r)
         CALL get_qs_env(qs_env, pw_env=pw_env)
         CALL pw_env_get(pw_env, auxbas_pw_pool=auxbas_pw_pool)
         ALLOCATE (fxc_vdw(nspins))
         DO ispin = 1, nspins
            CALL auxbas_pw_pool%create_pw(fxc_vdw(ispin))
         END DO
         CALL qs_fxc_nlvdw_fdiff(qs_env, dispersion_env, rho0_r, rho1_r, &
                                 order, eps_delta, fxc_vdw, virial_xc)
         DO ispin = 1, nspins
            CALL pw_axpy(fxc_vdw(ispin), fxc_rho(ispin), 1.0_dp)
            CALL auxbas_pw_pool%give_back_pw(fxc_vdw(ispin))
         END DO
         DEALLOCATE (fxc_vdw)

      END IF

      CALL timestop(handle)

   END SUBROUTINE qs_fxc_nlvdw_apply

! **************************************************************************************************
!> \brief Second derivative of nl-vdW potential using finite differences
!> \param qs_env ...
!> \param dispersion_env ...
!> \param rho0_r ...
!> \param rho1_r ...
!> \param accuracy ...
!> \param epsrho ...
!> \param fxc_rho ...
!> \param virial_xc if present: the derivative of the gradient and kernel terms of the nl-vdW stress
!>        of calculate_vxc_nlvdw in the direction rho1_r is added (sign of qs_fxc_apply)
!>
!>
!>  https://en.wikipedia.org/wiki/Finite_difference_coefficient
!>  ---------------------------------------------------------------------------------------------------
!>  Derivative    Accuracy            4       3       2       1       0       1       2      3       4
!>  ---------------------------------------------------------------------------------------------------
!>      1             2                                    -1/2       0     1/2
!>                    4                            1/12    -2/3       0     2/3   -1/12
!>                    6                   -1/60    3/20    -3/4       0     3/4   -3/20   1/60
!>                    8           1/280  -4/105     1/5    -4/5       0     4/5    -1/5  4/105  -1/280
!>  ---------------------------------------------------------------------------------------------------
!>      2             2                                       1      -2       1
!>                    4                           -1/12     4/3    -5/2     4/3   -1/12
!>                    6                    1/90   -3/20     3/2  -49/18     3/2   -3/20   1/90
!>                    8          -1/560   8/315    -1/5     8/5 -205/72     8/5    -1/5  8/315  -1/560
!>  ---------------------------------------------------------------------------------------------------
! **************************************************************************************************
   SUBROUTINE qs_fxc_nlvdw_fdiff(qs_env, dispersion_env, rho0_r, rho1_r, accuracy, epsrho, fxc_rho, &
                                 virial_xc)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(qs_dispersion_type), POINTER                  :: dispersion_env
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: rho0_r, rho1_r
      INTEGER, INTENT(IN)                                :: accuracy
      REAL(KIND=dp), INTENT(IN)                          :: epsrho
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: fxc_rho
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(INOUT), &
         OPTIONAL                                        :: virial_xc

      CHARACTER(LEN=*), PARAMETER :: routineN = 'qs_fxc_nlvdw_fdiff'

      INTEGER                                            :: handle, idir, ispin, istep, np, nspins, &
                                                            nstep
      REAL(KIND=dp)                                      :: beta, edisp, oeps1
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: rho, rho1, rhonl
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: drho, drho1, drhonl
      REAL(KIND=dp), DIMENSION(-4:4)                     :: ak
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(pw_pool_type), POINTER                        :: pw_pool, vdw_pw_pool
      TYPE(pw_r3d_rs_type)                               :: vxcnl
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: vxc00
      TYPE(virial_type), POINTER                         :: virial_step

      CALL timeset(routineN, handle)

      ak = 0.0_dp
      SELECT CASE (accuracy)
      CASE (:4)
         nstep = 2
         ak(-2:2) = [1.0_dp, -8.0_dp, 0.0_dp, 8.0_dp, -1.0_dp]/12.0_dp
      CASE (5:7)
         nstep = 3
         ak(-3:3) = [-1.0_dp, 9.0_dp, -45.0_dp, 0.0_dp, 45.0_dp, -9.0_dp, 1.0_dp]/60.0_dp
      CASE (8:)
         nstep = 4
         ak(-4:4) = [1.0_dp, -32.0_dp/3.0_dp, 56.0_dp, -224.0_dp, 0.0_dp, &
                     224.0_dp, -56.0_dp, 32.0_dp/3.0_dp, -1.0_dp]/280.0_dp
      END SELECT

      CALL get_qs_env(qs_env, dft_control=dft_control, &
                      pw_env=pw_env, para_env=para_env)
      CALL pw_env_get(pw_env, auxbas_pw_pool=pw_pool)
      CALL pw_env_get(pw_env, vdw_pw_pool=vdw_pw_pool)

      nspins = dft_control%nspins

      ALLOCATE (vxc00(nspins))
      DO ispin = 1, nspins
         CALL pw_pool%create_pw(vxc00(ispin))
         CALL pw_zero(fxc_rho(ispin))
      END DO

      np = PRODUCT(vdw_pw_pool%pw_grid%npts_local)
      ALLOCATE (rho(np), drho(np, 3))
      CALL prepare_nlvdw_density(rho0_r, rho, drho, vdw_pw_pool, pw_pool)
      ALLOCATE (rho1(np), drho1(np, 3))
      CALL prepare_nlvdw_density(rho1_r, rho1, drho1, vdw_pw_pool, pw_pool)
      ALLOCATE (rhonl(np), drhonl(np, 3))
      NULLIFY (virial_step)
      IF (PRESENT(virial_xc)) THEN
         ALLOCATE (virial_step)
         virial_step%pv_calculate = .TRUE.
      END IF

      DO istep = -nstep, nstep

         IF (ak(istep) /= 0.0_dp) THEN
            beta = REAL(istep, KIND=dp)*epsrho
            rhonl(:) = rho(:) + beta*rho1(:)
            drhonl(:, :) = drho(:, :) + beta*drho1(:, :)
            CALL vdw_pw_pool%create_pw(vxcnl)
            IF (PRESENT(virial_xc)) THEN
               virial_step%pv_xc = 0.0_dp
               CALL calculate_vxc_nlvdw(vxcnl, rhonl, drhonl, edisp, dispersion_env, &
                                        .FALSE., vdw_pw_pool, para_env, virial_step)
               ! pv_xc holds E_nl on the diagonal (summed over the ranks): not part of the kernel
               DO idir = 1, 3
                  virial_step%pv_xc(idir, idir) = virial_step%pv_xc(idir, idir) - &
                                                  edisp/REAL(para_env%num_pe, dp)
               END DO
               virial_xc(:, :) = virial_xc - ak(istep)/epsrho*virial_step%pv_xc
            ELSE
               CALL calculate_vxc_nlvdw(vxcnl, rhonl, drhonl, edisp, dispersion_env, &
                                        .FALSE., vdw_pw_pool, para_env)
            END IF
            DO ispin = 1, nspins
               CALL pw_zero(vxc00(ispin))
            END DO
            CALL return_nlvdw_potential(vxc00, vxcnl, vdw_pw_pool, pw_pool)
            CALL vdw_pw_pool%give_back_pw(vxcnl)
            DO ispin = 1, nspins
               CALL pw_axpy(vxc00(ispin), fxc_rho(ispin), ak(istep))
            END DO
         END IF

      END DO

      DEALLOCATE (rho, drho)
      DEALLOCATE (rho1, drho1)
      DEALLOCATE (rhonl, drhonl)
      IF (PRESENT(virial_xc)) DEALLOCATE (virial_step)
      DO ispin = 1, nspins
         CALL pw_pool%give_back_pw(vxc00(ispin))
      END DO
      DEALLOCATE (vxc00)

      oeps1 = 1.0_dp/epsrho
      DO ispin = 1, nspins
         CALL pw_scale(fxc_rho(ispin), oeps1)
      END DO

      CALL timestop(handle)

   END SUBROUTINE qs_fxc_nlvdw_fdiff

! **************************************************************************************************
!> \brief Check whether R -> G -> R between pw_pool and xc_pw_pool is an identity in exact arithmetic
!> \param pw_pool ...
!> \param xc_pw_pool ...
!> \return ...
! **************************************************************************************************
   FUNCTION is_same_lossless_grid(pw_pool, xc_pw_pool) RESULT(res)
      TYPE(pw_pool_type), INTENT(IN)                     :: pw_pool, xc_pw_pool
      LOGICAL                                            :: res

      ASSOCIATE (grid => pw_pool%pw_grid)
         res = pw_grid_compare(grid, xc_pw_pool%pw_grid) .AND. .NOT. grid%spherical .AND. &
               ((grid%grid_span == FULLSPACE .AND. grid%ngpts_cut == grid%ngpts) .OR. &
                (grid%grid_span == HALFSPACE .AND. &
                 ALL(grid%bounds(2, :) == -grid%bounds(1, :)) .AND. &
                 2_int_8*grid%ngpts_cut - 1_int_8 == grid%ngpts))
      END ASSOCIATE
   END FUNCTION is_same_lossless_grid

! **************************************************************************************************
!> \brief Transform the input density to a 1d grid used by the nl-vdW routines
!> \param rho_r ...
!> \param rho ...
!> \param drho ...
!> \param pw_pool ...
!> \param xc_pw_pool ...
!> \param rho_g optional reciprocal-space spin density matching rho_r on xc_pw_pool
! **************************************************************************************************
   SUBROUTINE prepare_nlvdw_density(rho_r, rho, drho, pw_pool, xc_pw_pool, rho_g)
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: rho_r
      REAL(KIND=dp), DIMENSION(:)                        :: rho
      REAL(KIND=dp), DIMENSION(:, :)                     :: drho
      TYPE(pw_pool_type), POINTER                        :: pw_pool, xc_pw_pool
      TYPE(pw_c1d_gs_type), DIMENSION(:), OPTIONAL, &
         POINTER                                         :: rho_g

      CHARACTER(LEN=*), PARAMETER :: routineN = 'prepare_nlvdw_density'

      INTEGER                                            :: handle, i, idir, ispin, np, nspins, p, &
                                                            q, r, s
      INTEGER, DIMENSION(3)                              :: hi, lo, n
      LOGICAL                                            :: have_rho_g, skip_r_roundtrip
      TYPE(pw_c1d_gs_type)                               :: rho_g_tmp, rho_tot_g, tmp_g
      TYPE(pw_r3d_rs_type)                               :: tmp_r

      CALL timeset(routineN, handle)

      nspins = SIZE(rho_r)
      have_rho_g = .FALSE.
      IF (PRESENT(rho_g)) have_rho_g = ASSOCIATED(rho_g)
      skip_r_roundtrip = is_same_lossless_grid(pw_pool, xc_pw_pool)

      CALL pw_pool%create_pw(tmp_g)
      CALL pw_pool%create_pw(tmp_r)
      CALL pw_pool%create_pw(rho_tot_g)

      ! Sum the spin densities on the vdW grid
      ! before transforming or differentiating.
      IF (skip_r_roundtrip) THEN
         CALL pw_copy(rho_r(1), tmp_r)
         DO ispin = 2, nspins
            CALL pw_axpy(rho_r(ispin), tmp_r, 1._dp)
         END DO
         IF (have_rho_g) THEN
            CALL pw_copy(rho_g(1), rho_tot_g)
            DO ispin = 2, nspins
               CALL pw_axpy(rho_g(ispin), rho_tot_g, 1._dp)
            END DO
         ELSE
            CALL pw_transfer(tmp_r, rho_tot_g)
         END IF
      ELSE
         CALL xc_pw_pool%create_pw(rho_g_tmp)
         CALL pw_zero(rho_tot_g)
         DO ispin = 1, nspins
            CALL pw_transfer(rho_r(ispin), rho_g_tmp)
            CALL pw_copy(rho_g_tmp, tmp_g)
            CALL pw_axpy(tmp_g, rho_tot_g, 1._dp)
         END DO
         CALL pw_transfer(rho_tot_g, tmp_r)
         CALL xc_pw_pool%give_back_pw(rho_g_tmp)
      END IF

      np = SIZE(tmp_r%array)
      CPASSERT(np == SIZE(rho))
      CPASSERT(np == SIZE(drho, 1))
      DO i = 1, 3
         lo(i) = LBOUND(tmp_r%array, i)
         hi(i) = UBOUND(tmp_r%array, i)
         n(i) = hi(i) - lo(i) + 1
      END DO
!$OMP PARALLEL DO DEFAULT(NONE) &
!$OMP             SHARED(n, lo, rho, tmp_r) PRIVATE(s) COLLAPSE(3)
      DO r = 0, n(3) - 1
         DO q = 0, n(2) - 1
            DO p = 0, n(1) - 1
               s = r*n(2)*n(1) + q*n(1) + p + 1
               rho(s) = tmp_r%array(p + lo(1), q + lo(2), r + lo(3))
            END DO
         END DO
      END DO
!$OMP END PARALLEL DO
      DO idir = 1, 3
         CALL pw_derive(tmp_g, rho_tot_g, nd(:, idir))
         CALL pw_transfer(tmp_g, tmp_r)
!$OMP PARALLEL DO DEFAULT(NONE) &
!$OMP             SHARED(idir, n, lo, drho, tmp_r) PRIVATE(s) COLLAPSE(3)
         DO r = 0, n(3) - 1
            DO q = 0, n(2) - 1
               DO p = 0, n(1) - 1
                  s = r*n(2)*n(1) + q*n(1) + p + 1
                  drho(s, idir) = tmp_r%array(p + lo(1), q + lo(2), r + lo(3))
               END DO
            END DO
         END DO
!$OMP END PARALLEL DO
      END DO
      CALL pw_pool%give_back_pw(rho_tot_g)
      CALL pw_pool%give_back_pw(tmp_r)
      CALL pw_pool%give_back_pw(tmp_g)

      CALL timestop(handle)

   END SUBROUTINE prepare_nlvdw_density

! **************************************************************************************************
!> \brief Finalizes the potential calculation
!> \param vxc_r ...
!> \param drho ...
!> \param hpot ...
!> \param tmp_r ...
!> \param tmp_g ...
!> \param pw_pool ...
! **************************************************************************************************
   SUBROUTINE combine_nlvdw_potential(vxc_r, drho, hpot, tmp_r, tmp_g, pw_pool)
      TYPE(pw_r3d_rs_type)                               :: vxc_r
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: drho
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: hpot
      TYPE(pw_r3d_rs_type)                               :: tmp_r
      TYPE(pw_c1d_gs_type)                               :: tmp_g
      TYPE(pw_pool_type), POINTER                        :: pw_pool

      CHARACTER(LEN=*), PARAMETER :: routineN = 'combine_nlvdw_potential'

      INTEGER                                            :: handle, i, idir, np, p, q, r, s
      INTEGER, DIMENSION(1:3)                            :: hi, lo, n
      REAL(KIND=dp), CONTIGUOUS, POINTER                 :: tmp_1d(:)
      TYPE(pw_c1d_gs_type)                               :: div_g

      CALL timeset(routineN, handle)

      np = SIZE(tmp_r%array)
      tmp_1d(1:np) => tmp_r%array
      DO i = 1, 3
         lo(i) = LBOUND(tmp_r%array, i)
         hi(i) = UBOUND(tmp_r%array, i)
         n(i) = hi(i) - lo(i) + 1
      END DO

      ! Sum the derivatives before the inverse FFT. Keep the real-space projection
      ! before transferring the potential to a possibly different XC grid.
      CALL pw_pool%create_pw(div_g)
      CALL pw_zero(div_g)
      DO idir = 1, 3
!$OMP PARALLEL DO DEFAULT(NONE) &
!$OMP             SHARED(n, lo, tmp_r, hpot, drho, idir) PRIVATE(s) COLLAPSE(3)
         DO r = 0, n(3) - 1
            DO q = 0, n(2) - 1
               DO p = 0, n(1) - 1
                  s = r*n(2)*n(1) + q*n(1) + p + 1
                  tmp_r%array(p + lo(1), q + lo(2), r + lo(3)) = hpot(s)*drho(s, idir)
               END DO
            END DO
         END DO
!$OMP END PARALLEL DO
         CALL pw_transfer(tmp_r, tmp_g)
         CALL pw_derive(tmp_g, nd(:, idir))
         CALL pw_axpy(tmp_g, div_g, 1._dp)
      END DO

      CALL pw_transfer(div_g, tmp_r)
      CALL pw_axpy(tmp_r, vxc_r, -1._dp)

      CALL pw_pool%give_back_pw(div_g)

      CALL timestop(handle)

   END SUBROUTINE combine_nlvdw_potential

! **************************************************************************************************
!> \brief Take the nl-vdW potential and return it on the XC grid and for all spin channels
!> \param vxc_rho ...
!> \param vxc_r ...
!> \param pw_pool ...
!> \param xc_pw_pool ...
! **************************************************************************************************
   SUBROUTINE return_nlvdw_potential(vxc_rho, vxc_r, pw_pool, xc_pw_pool)
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: vxc_rho
      TYPE(pw_r3d_rs_type)                               :: vxc_r
      TYPE(pw_pool_type), POINTER                        :: pw_pool, xc_pw_pool

      CHARACTER(LEN=*), PARAMETER :: routineN = 'return_nlvdw_potential'

      INTEGER                                            :: handle, ispin, nspins
      TYPE(pw_c1d_gs_type)                               :: tmp_g, vxc_g
      TYPE(pw_r3d_rs_type)                               :: tmp_r

      CALL timeset(routineN, handle)

      nspins = SIZE(vxc_rho)

      IF (is_same_lossless_grid(pw_pool, xc_pw_pool)) THEN
         DO ispin = 1, nspins
            CALL pw_axpy(vxc_r, vxc_rho(ispin), 1._dp)
         END DO
         CALL timestop(handle)
         RETURN
      END IF

      CALL pw_pool%create_pw(tmp_g)
      CALL pw_transfer(vxc_r, tmp_g)
      CALL xc_pw_pool%create_pw(vxc_g)
      CALL pw_copy(tmp_g, vxc_g)
      CALL xc_pw_pool%create_pw(tmp_r)
      CALL pw_transfer(vxc_g, tmp_r)
      DO ispin = 1, nspins
         CALL pw_axpy(tmp_r, vxc_rho(ispin), 1._dp)
      END DO
      CALL pw_pool%give_back_pw(tmp_g)
      CALL xc_pw_pool%give_back_pw(vxc_g)
      CALL xc_pw_pool%give_back_pw(tmp_r)

      CALL timestop(handle)

   END SUBROUTINE return_nlvdw_potential

! **************************************************************************************************
!> \brief This routine carries out the integration of equation 8 of SOLER.  It returns the non-local
!> exchange-correlation energy and the u_alpha(k) arrays used to find the u_alpha(r) arrays via
!> equations 11 and 12 in SOLER.
!> energy contribution to stress is added in qs_force
!> \param thetas_g ...
!> \param dispersion_env ...
!> \param vdW_xc_energy ...
!> \param energy_only ...
!> \param virial ...
!> \par History
!>    OpenMP added: Aug 2016  MTucker
! **************************************************************************************************
   SUBROUTINE vdW_energy(thetas_g, dispersion_env, vdW_xc_energy, energy_only, virial)
      TYPE(pw_c1d_gs_type), DIMENSION(:), INTENT(IN)     :: thetas_g
      TYPE(qs_dispersion_type), POINTER                  :: dispersion_env
      REAL(KIND=dp), INTENT(OUT)                         :: vdW_xc_energy
      LOGICAL, INTENT(IN)                                :: energy_only
      TYPE(virial_type), OPTIONAL, POINTER               :: virial

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'vdW_energy'
      REAL(KIND=dp), PARAMETER                           :: eps_g2 = 1.0E-10_dp

      INTEGER                                            :: handle, ig, iq, l, m, nl_type, nqs, &
                                                            q1_i, q2_i
      LOGICAL                                            :: use_virial
      REAL(KIND=dp)                                      :: g, g2, g2_last, g_multiplier, gm
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: theta_im, theta_re, u_im, u_re
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: dkernel_of_dk, kernel_of_k
      REAL(KIND=dp), DIMENSION(3, 3)                     :: virial_thread
      TYPE(pw_grid_type), POINTER                        :: grid

      CALL timeset(routineN, handle)
      nqs = dispersion_env%nqs

      use_virial = PRESENT(virial)
      virial_thread(:, :) = 0.0_dp ! always initialize to avoid floating point exceptions in OMP REDUCTION

      vdW_xc_energy = 0._dp
      grid => thetas_g(1)%pw_grid

      IF (grid%grid_span == HALFSPACE) THEN
         g_multiplier = 2._dp
      ELSE
         g_multiplier = 1._dp
      END IF

      nl_type = dispersion_env%nl_type

!$OMP PARALLEL DEFAULT(NONE) &
!$OMP          SHARED(nqs, energy_only, grid, dispersion_env, use_virial, thetas_g, &
!$OMP                 g_multiplier, nl_type) &
!$OMP          PRIVATE(g2_last, kernel_of_k, dkernel_of_dk, theta_re, theta_im, &
!$OMP                  g2, g, iq, q2_i, u_re, u_im, q1_i, gm, l, m) &
!$OMP          REDUCTION(+:vdW_xc_energy, virial_thread)

      g2_last = HUGE(0._dp)

      ALLOCATE (kernel_of_k(nqs, nqs))
      IF (use_virial) ALLOCATE (dkernel_of_dk(nqs, nqs))
      ALLOCATE (theta_re(nqs), theta_im(nqs), u_re(nqs), u_im(nqs))

!$OMP DO
      DO ig = 1, grid%ngpts_cut_local
         g2 = grid%gsq(ig)
         IF (ABS(g2 - g2_last) > eps_g2) THEN
            g2_last = g2
            g = SQRT(g2)
            IF (use_virial) THEN
               CALL interpolate_kernel(g, kernel_of_k, dispersion_env, dispersion_env%kernel_table, dkernel_of_dk)
            ELSE
               CALL interpolate_kernel(g, kernel_of_k, dispersion_env, dispersion_env%kernel_table)
            END IF
         END IF
         ! Save all inputs before in-place output. Vectorize over output channels;
         ! the input-channel accumulation order remains unchanged for every output.
         DO iq = 1, nqs
            theta_re(iq) = REAL(thetas_g(iq)%array(ig), KIND=dp)
            theta_im(iq) = AIMAG(thetas_g(iq)%array(ig))
         END DO
         u_re(:) = 0.0_dp
         u_im(:) = 0.0_dp
         DO q1_i = 1, nqs
!$OMP SIMD
            DO q2_i = 1, nqs
               u_re(q2_i) = u_re(q2_i) + kernel_of_k(q2_i, q1_i)*theta_re(q1_i)
               u_im(q2_i) = u_im(q2_i) + kernel_of_k(q2_i, q1_i)*theta_im(q1_i)
            END DO
!$OMP END SIMD
         END DO
         DO q2_i = 1, nqs
            IF (ig < grid%first_gne0) THEN
               vdW_xc_energy = vdW_xc_energy + (u_re(q2_i)*theta_re(q2_i) + u_im(q2_i)*theta_im(q2_i))
            ELSE
               vdW_xc_energy = vdW_xc_energy &
                               + g_multiplier*(u_re(q2_i)*theta_re(q2_i) + u_im(q2_i)*theta_im(q2_i))
            END IF
            IF (.NOT. energy_only) thetas_g(q2_i)%array(ig) = CMPLX(u_re(q2_i), u_im(q2_i), KIND=dp)
         END DO

         IF (use_virial .AND. ig >= grid%first_gne0) THEN
            ! Reduce over all channel pairs before assembling the stress tensor.
            gm = 0.0_dp
            DO q2_i = 1, nqs
!$OMP SIMD REDUCTION(+:gm)
               DO q1_i = 1, nqs
                  gm = gm + dkernel_of_dk(q1_i, q2_i) &
                       *(theta_re(q1_i)*theta_re(q2_i) + theta_im(q1_i)*theta_im(q2_i))
               END DO
!$OMP END SIMD
            END DO
            gm = 0.5_dp*g_multiplier*grid%vol*gm
            IF (nl_type == vdw_nl_RVV10) gm = 0.5_dp*gm
            DO l = 1, 3
               DO m = 1, l
                  virial_thread(l, m) = virial_thread(l, m) - gm*(grid%g(l, ig)*grid%g(m, ig))/g
               END DO
            END DO
         END IF
      END DO
!$OMP END DO

      DEALLOCATE (theta_re, theta_im, u_re, u_im, kernel_of_k)
      IF (use_virial) DEALLOCATE (dkernel_of_dk)

!$OMP END PARALLEL

      vdW_xc_energy = vdW_xc_energy*grid%vol*0.5_dp

      IF (use_virial) THEN
         DO l = 1, 3
            DO m = 1, (l - 1)
               virial%pv_xc(l, m) = virial%pv_xc(l, m) + virial_thread(l, m)
               virial%pv_xc(m, l) = virial%pv_xc(l, m)
            END DO
            m = l
            virial%pv_xc(l, m) = virial%pv_xc(l, m) + virial_thread(l, m)
         END DO
      END IF

      CALL timestop(handle)

   END SUBROUTINE vdW_energy

! **************************************************************************************************
!> \brief Finalizes the non-local correlation potential and gradient prefactor in-place
!>        (SOLER equations 10 and 13) from the accumulated spline contractions
!>        U_p = sum_j u_j P_j(q0) and U_p' = sum_j u_j dP_j/dq0(q0).
!> \param q0 ...
!> \param dq0_drho ...
!> \param dq0_dgradrho ...
!> \param total_rho ...
!> \param potential On entry U_p; on exit local correlation potential
!> \param h_prefactor On entry U_p'; on exit gradient prefactor (zeroed when saturated)
!> \param dispersion_env ...
!> \param drho ...
!> \param dvol ...
!> \param virial ...
!> \par History
!> OpenMP added: Aug 2016  MTucker
! **************************************************************************************************
   SUBROUTINE get_potential(q0, dq0_drho, dq0_dgradrho, total_rho, potential, h_prefactor, &
                            dispersion_env, drho, dvol, virial)

      REAL(dp), DIMENSION(:), INTENT(IN)                 :: q0, dq0_drho, dq0_dgradrho, total_rho
      REAL(dp), DIMENSION(:), INTENT(INOUT)              :: potential, h_prefactor
      TYPE(qs_dispersion_type), POINTER                  :: dispersion_env
      REAL(dp), DIMENSION(:, :), INTENT(IN), OPTIONAL    :: drho
      REAL(dp), INTENT(IN), OPTIONAL                     :: dvol
      TYPE(virial_type), OPTIONAL, POINTER               :: virial

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'get_potential'

      INTEGER                                            :: handle, i_grid, l, m, nl_type
      LOGICAL                                            :: use_virial
      REAL(dp)                                           :: b_value, const, prefactor, q_max, &
                                                            tmp_1_2, tmp_1_4, tmp_3_4, u_dp_dq0, &
                                                            u_p
      REAL(dp), DIMENSION(3, 3)                          :: virial_thread

      CALL timeset(routineN, handle)

      use_virial = PRESENT(virial)
      CPASSERT(.NOT. use_virial .OR. PRESENT(drho))
      CPASSERT(.NOT. use_virial .OR. PRESENT(dvol))

      virial_thread(:, :) = 0.0_dp ! always initialize to avoid floating point exceptions in OMP REDUCTION
      b_value = dispersion_env%b_value
      const = 1.0_dp/(3.0_dp*b_value**(3.0_dp/2.0_dp)*pi**(5.0_dp/4.0_dp))

      q_max = dispersion_env%q_mesh(dispersion_env%nqs)
      nl_type = dispersion_env%nl_type

!$OMP PARALLEL DEFAULT(NONE) &
!$OMP          SHARED(q_max, q0, nl_type, potential, h_prefactor, &
!$OMP                 dq0_drho, dq0_dgradrho, total_rho, const, use_virial, drho, dvol, virial) &
!$OMP          PRIVATE(u_p, u_dp_dq0, prefactor, l, m, tmp_1_2, tmp_1_4, tmp_3_4) &
!$OMP          REDUCTION(+:virial_thread)

!$OMP DO
      DO i_grid = 1, SIZE(q0)
         IF (nl_type == vdw_nl_RVV10 .AND. total_rho(i_grid) <= epsr) THEN
            potential(i_grid) = 0.0_dp
            h_prefactor(i_grid) = 0.0_dp
            CYCLE
         END IF
         u_p = potential(i_grid)
         u_dp_dq0 = h_prefactor(i_grid)

         !! The first term in equation 13 of SOLER
         SELECT CASE (nl_type)
         CASE DEFAULT
            CPABORT("Unknown vdW-DF functional")
         CASE (vdw_nl_DRSLL, vdw_nl_LMKLL)
            potential(i_grid) = u_p + u_dp_dq0*dq0_drho(i_grid)
            prefactor = u_dp_dq0*dq0_dgradrho(i_grid)
         CASE (vdw_nl_RVV10)
            tmp_1_2 = SQRT(total_rho(i_grid))
            tmp_1_4 = SQRT(tmp_1_2)
            tmp_3_4 = tmp_1_4*tmp_1_4*tmp_1_4
            potential(i_grid) = const*0.75_dp/tmp_1_4*u_p + const*tmp_3_4*u_dp_dq0*dq0_drho(i_grid)
            prefactor = const*tmp_3_4*u_dp_dq0*dq0_dgradrho(i_grid)
         END SELECT
         IF (q0(i_grid) /= q_max) THEN
            h_prefactor(i_grid) = prefactor
         ELSE
            h_prefactor(i_grid) = 0.0_dp
         END IF

         ! The saturation guard applies only to h_prefactor, not to the virial.
         IF (use_virial .AND. ABS(prefactor) > 0.0_dp) THEN
            IF (nl_type == vdw_nl_RVV10) prefactor = 0.5_dp*prefactor
            prefactor = prefactor*dvol
            DO l = 1, 3
               DO m = 1, l
                  virial_thread(l, m) = virial_thread(l, m) - prefactor*drho(i_grid, l)*drho(i_grid, m)
               END DO
            END DO
         END IF
      END DO ! i_grid = 1, SIZE(q0)
!$OMP END DO

!$OMP END PARALLEL

      IF (use_virial) THEN
         DO l = 1, 3
            DO m = 1, (l - 1)
               virial%pv_xc(l, m) = virial%pv_xc(l, m) + virial_thread(l, m)
               virial%pv_xc(m, l) = virial%pv_xc(l, m)
            END DO
            m = l
            virial%pv_xc(l, m) = virial%pv_xc(l, m) + virial_thread(l, m)
         END DO
      END IF

      CALL timestop(handle)
   END SUBROUTINE get_potential

! **************************************************************************************************
!> \brief calculates exponent = sum(from i=1 to hi, ((alpha)**i)/i) ) without <<< calling power >>>
!> \param hi = upper index for sum
!> \param alpha ...
!> \param exponent = output value
!> \par History
!>     Created:  MTucker, Aug 2016
! **************************************************************************************************
   ELEMENTAL SUBROUTINE calculate_exponent(hi, alpha, exponent)
      INTEGER, INTENT(IN)                                :: hi
      REAL(dp), INTENT(IN)                               :: alpha
      REAL(dp), INTENT(OUT)                              :: exponent

      INTEGER                                            :: i
      REAL(dp)                                           :: multiplier

      multiplier = alpha
      exponent = alpha

      DO i = 2, hi
         multiplier = multiplier*alpha
         exponent = exponent + (multiplier/i)
      END DO
   END SUBROUTINE calculate_exponent

! **************************************************************************************************
!> \brief calculate exponent = sum(from i=1 to hi, ((alpha)**i)/i) )  without calling power
!>        also calculates derivative using similar series
!> \param hi = upper index for sum
!> \param alpha ...
!> \param exponent = output value
!> \param derivative ...
!> \par History
!>     Created:  MTucker, Aug 2016
! **************************************************************************************************
   ELEMENTAL SUBROUTINE calculate_exponent_derivative(hi, alpha, exponent, derivative)
      INTEGER, INTENT(IN)                                :: hi
      REAL(dp), INTENT(IN)                               :: alpha
      REAL(dp), INTENT(OUT)                              :: exponent, derivative

      INTEGER                                            :: i
      REAL(dp)                                           :: multiplier

      derivative = 0.0d0
      multiplier = 1.0d0
      exponent = 0.0d0

      DO i = 1, hi
         derivative = derivative + multiplier
         multiplier = multiplier*alpha
         exponent = exponent + (multiplier/i)
      END DO
   END SUBROUTINE calculate_exponent_derivative

   !! This routine first calculates the q value defined in (DION equations 11 and 12), then
   !! saturates it according to (SOLER equation 5).
! **************************************************************************************************
!> \brief This routine first calculates the q value defined in (DION equations 11 and 12), then
!> saturates it according to (SOLER equation 5).
!> \param total_rho ...
!> \param gradient_rho ...
!> \param q0 ...
!> \param dq0_drho ...
!> \param dq0_dgradrho ...
!> \param dispersion_env ...
! **************************************************************************************************
   SUBROUTINE get_q0_on_grid_vdw(total_rho, gradient_rho, q0, dq0_drho, dq0_dgradrho, dispersion_env)
      !!
      !! more specifically it calculates the following
      !!
      !!     q0(ir) = q0 as defined above
      !!     dq0_drho(ir) = total_rho * d q0 /d rho
      !!     dq0_dgradrho = total_rho / |gradient_rho| * d q0 / d |gradient_rho|
      !!
      REAL(dp), INTENT(IN)                               :: total_rho(:), gradient_rho(:, :)
      REAL(dp), INTENT(OUT)                              :: q0(:), dq0_drho(:), dq0_dgradrho(:)
      TYPE(qs_dispersion_type), POINTER                  :: dispersion_env

      INTEGER, PARAMETER                                 :: m_cut = 12
      REAL(dp), PARAMETER :: LDA_A = 0.031091_dp, LDA_a1 = 0.2137_dp, LDA_b1 = 7.5957_dp, &
         LDA_b2 = 3.5876_dp, LDA_b3 = 1.6382_dp, LDA_b4 = 0.49294_dp

      INTEGER                                            :: i_grid
      REAL(dp)                                           :: dq0_dq, exponent, gradient_correction, &
                                                            kF, LDA_1, LDA_2, q, q__q_cut, q_cut, &
                                                            q_min, r_s, sqrt_r_s, Z_ab

      q_cut = dispersion_env%q_cut
      q_min = dispersion_env%q_min
      SELECT CASE (dispersion_env%nl_type)
      CASE DEFAULT
         CPABORT("Unknown vdW-DF functional")
      CASE (vdw_nl_DRSLL)
         Z_ab = -0.8491_dp
      CASE (vdw_nl_LMKLL)
         Z_ab = -1.887_dp
      END SELECT

!$OMP PARALLEL DO DEFAULT(NONE) &
!$OMP             SHARED(total_rho, gradient_rho, q0, dq0_drho, dq0_dgradrho, q_cut, q_min, Z_ab) &
!$OMP             PRIVATE(dq0_dq, exponent, gradient_correction, kF, LDA_1, LDA_2, q, q__q_cut, r_s, sqrt_r_s) &
!$OMP             SCHEDULE(STATIC)
      DO i_grid = 1, SIZE(total_rho)
         q0(i_grid) = q_cut
         dq0_drho(i_grid) = 0.0_dp
         dq0_dgradrho(i_grid) = 0.0_dp

         !! This prevents numerical problems.  If the charge density is negative (an
         !! unphysical situation), we simply treat it as very small.  In that case,
         !! q0 will be very large and will be saturated.  For a saturated q0 the derivative
         !! dq0_dq will be 0 so we set q0 = q_cut and dq0_drho = dq0_dgradrho = 0 and go on
         !! to the next point.
         !! ------------------------------------------------------------------------------------
         IF (total_rho(i_grid) < epsr) CYCLE
         !! ------------------------------------------------------------------------------------
         !! Calculate some intermediate values needed to find q
         !! ------------------------------------------------------------------------------------
         kF = (3.0_dp*pi*pi*total_rho(i_grid))**(1.0_dp/3.0_dp)
         r_s = (3.0_dp/(4.0_dp*pi*total_rho(i_grid)))**(1.0_dp/3.0_dp)
         sqrt_r_s = SQRT(r_s)

         gradient_correction = -Z_ab/(36.0_dp*kF*total_rho(i_grid)**2) &
                               *(gradient_rho(i_grid, 1)**2 + gradient_rho(i_grid, 2)**2 + gradient_rho(i_grid, 3)**2)

         LDA_1 = 8.0_dp*pi/3.0_dp*(LDA_A*(1.0_dp + LDA_a1*r_s))
         LDA_2 = 2.0_dp*LDA_A*(LDA_b1*sqrt_r_s + LDA_b2*r_s + LDA_b3*r_s*sqrt_r_s + LDA_b4*r_s*r_s)
         !! ---------------------------------------------------------------
         !! This is the q value defined in equations 11 and 12 of DION
         !! ---------------------------------------------------------------
         q = kF + LDA_1*LOG(1.0_dp + 1.0_dp/LDA_2) + gradient_correction
         !! ---------------------------------------------------------------
         !! Here, we calculate q0 by saturating q according to equation 5 of SOLER.  Also, we find
         !! the derivative dq0_dq needed for the derivatives dq0_drho and dq0_dgradrh0 discussed below.
         !! ---------------------------------------------------------------------------------------
         q__q_cut = q/q_cut
         CALL calculate_exponent_derivative(m_cut, q__q_cut, exponent, dq0_dq)
         q0(i_grid) = q_cut*(1.0_dp - EXP(-exponent))
         dq0_dq = dq0_dq*EXP(-exponent)
         !! ---------------------------------------------------------------------------------------
         !! This is to handle a case with q0 too small.  We simply set it to the smallest q value in
         !! out q_mesh.  Hopefully this doesn't get used often (ever)
         !! ---------------------------------------------------------------------------------------
         IF (q0(i_grid) < q_min) THEN
            q0(i_grid) = q_min
         END IF
         !! ---------------------------------------------------------------------------------------
         !! Here we find derivatives.  These are actually the density times the derivative of q0 with respect
         !! to rho and gradient_rho.  The density factor comes in since we are really differentiating
         !! theta = (rho)*P(q0) with respect to density (or its gradient) which will be
         !! dtheta_drho = P(q0) + dP_dq0 * [rho * dq0_dq * dq_drho]   and
         !! dtheta_dgradient_rho =  dP_dq0  * [rho * dq0_dq * dq_dgradient_rho]
         !! The parts in square brackets are what is calculated here.  The dP_dq0 term will be interpolated
         !! later.  There should actually be a factor of the magnitude of the gradient in the gradient_rho derivative
         !! but that cancels out when we differentiate the magnitude of the gradient with respect to a particular
         !! component.
         !! ------------------------------------------------------------------------------------------------

         dq0_drho(i_grid) = dq0_dq*(kF/3.0_dp - 7.0_dp/3.0_dp*gradient_correction &
                                    - 8.0_dp*pi/9.0_dp*LDA_A*LDA_a1*r_s*LOG(1.0_dp + 1.0_dp/LDA_2) &
                                    + LDA_1/(LDA_2*(1.0_dp + LDA_2)) &
                                    *(2.0_dp*LDA_A*(LDA_b1/6.0_dp*sqrt_r_s + LDA_b2/3.0_dp*r_s + LDA_b3/2.0_dp*r_s*sqrt_r_s &
                                                    + 2.0_dp*LDA_b4/3.0_dp*r_s**2)))

         dq0_dgradrho(i_grid) = total_rho(i_grid)*dq0_dq*2.0_dp*(-Z_ab)/(36.0_dp*kF*total_rho(i_grid)**2)

      END DO
!$OMP END PARALLEL DO

   END SUBROUTINE get_q0_on_grid_vdw

! **************************************************************************************************
!> \brief ...
!> \param total_rho ...
!> \param gradient_rho ...
!> \param q0 ...
!> \param dq0_drho ...
!> \param dq0_dgradrho ...
!> \param dispersion_env ...
! **************************************************************************************************
   SUBROUTINE get_q0_on_grid_rvv10(total_rho, gradient_rho, q0, dq0_drho, dq0_dgradrho, dispersion_env)
      !!
      !! more specifically it calculates the following
      !!
      !!     q0(ir) = q0 as defined above
      !!     dq0_drho(ir) = total_rho * d q0 /d rho
      !!     dq0_dgradrho = total_rho / |gradient_rho| * d q0 / d |gradient_rho|
      !!
      REAL(dp), INTENT(IN)                               :: total_rho(:), gradient_rho(:, :)
      REAL(dp), INTENT(OUT)                              :: q0(:), dq0_drho(:), dq0_dgradrho(:)
      TYPE(qs_dispersion_type), POINTER                  :: dispersion_env

      INTEGER, PARAMETER                                 :: m_cut = 12

      INTEGER                                            :: i_grid
      REAL(dp)                                           :: b_value, C_value, dk_dn, dq0_dq, dw0_dn, &
                                                            exponent, gmod2, k, mod_grad, q, &
                                                            q__q_cut, q_cut, q_min, w0, wg2, wp2

      q_cut = dispersion_env%q_cut
      q_min = dispersion_env%q_min
      b_value = dispersion_env%b_value
      C_value = dispersion_env%c_value

!$OMP PARALLEL DO DEFAULT(NONE) &
!$OMP             SHARED(total_rho, gradient_rho, q0, dq0_drho, dq0_dgradrho, q_cut, q_min, b_value, C_value) &
!$OMP             PRIVATE(dk_dn, dq0_dq, dw0_dn, exponent, gmod2, k, mod_grad, q, q__q_cut, w0, wg2, wp2) &
!$OMP             SCHEDULE(STATIC)
      DO i_grid = 1, SIZE(total_rho)
         q0(i_grid) = q_cut
         dq0_drho(i_grid) = 0.0_dp
         dq0_dgradrho(i_grid) = 0.0_dp

         gmod2 = gradient_rho(i_grid, 1)**2 + gradient_rho(i_grid, 2)**2 + gradient_rho(i_grid, 3)**2

         !if (total_rho(i_grid) > epsr .and. gmod2 > epsr) cycle
         IF (total_rho(i_grid) > epsr) THEN

            !! Calculate some intermediate values needed to find q
            !! ------------------------------------------------------------------------------------
            mod_grad = SQRT(gmod2)

            wp2 = 16.0_dp*pi*total_rho(i_grid)
            wg2 = 4_dp*C_value*(mod_grad/total_rho(i_grid))**4

            k = b_value*3.0_dp*pi*((total_rho(i_grid)/(9.0_dp*pi))**(1.0_dp/6.0_dp))
            w0 = SQRT(wg2 + wp2/3.0_dp)

            q = w0/k

            !! Here, we calculate q0 by saturating q according
            !! ---------------------------------------------------------------------------------------
            q__q_cut = q/q_cut
            CALL calculate_exponent_derivative(m_cut, q__q_cut, exponent, dq0_dq)
            q0(i_grid) = q_cut*(1.0_dp - EXP(-exponent))
            dq0_dq = dq0_dq*EXP(-exponent)

            !! ---------------------------------------------------------------------------------------
            IF (q0(i_grid) < q_min) THEN
               q0(i_grid) = q_min
            END IF

            !!---------------------------------Final values---------------------------------
            dw0_dn = 1.0_dp/(2.0_dp*w0)*(16.0_dp/3.0_dp*pi - 4.0_dp*wg2/total_rho(i_grid))
            dk_dn = k/(6.0_dp*total_rho(i_grid))

            dq0_drho(i_grid) = dq0_dq*1.0_dp/(k**2)*(dw0_dn*k - dk_dn*w0)
            ! wg2 is proportional to |gradient_rho|**4, so this limit is zero.
            IF (gmod2 > 0.0_dp) THEN
               dq0_dgradrho(i_grid) = dq0_dq*1.0_dp/(2.0_dp*k*w0)*4.0_dp*wg2/gmod2
            END IF
         END IF

      END DO
!$OMP END PARALLEL DO

   END SUBROUTINE get_q0_on_grid_rvv10

! **************************************************************************************************
!> \brief ...
!> \param total_rho ...
!> \param gradient_rho ...
!> \param q0 ...
!> \param dispersion_env ...
! **************************************************************************************************
   SUBROUTINE get_q0_on_grid_eo_vdw(total_rho, gradient_rho, q0, dispersion_env)

      REAL(dp), INTENT(IN)                               :: total_rho(:), gradient_rho(:, :)
      REAL(dp), INTENT(OUT)                              :: q0(:)
      TYPE(qs_dispersion_type), POINTER                  :: dispersion_env

      INTEGER, PARAMETER                                 :: m_cut = 12
      REAL(dp), PARAMETER :: LDA_A = 0.031091_dp, LDA_a1 = 0.2137_dp, LDA_b1 = 7.5957_dp, &
         LDA_b2 = 3.5876_dp, LDA_b3 = 1.6382_dp, LDA_b4 = 0.49294_dp

      INTEGER                                            :: i_grid
      REAL(dp)                                           :: exponent, gradient_correction, kF, &
                                                            LDA_1, LDA_2, q, q__q_cut, q_cut, &
                                                            q_min, r_s, sqrt_r_s, Z_ab

      q_cut = dispersion_env%q_cut
      q_min = dispersion_env%q_min
      SELECT CASE (dispersion_env%nl_type)
      CASE DEFAULT
         CPABORT("Unknown vdW-DF functional")
      CASE (vdw_nl_DRSLL)
         Z_ab = -0.8491_dp
      CASE (vdw_nl_LMKLL)
         Z_ab = -1.887_dp
      END SELECT

!$OMP PARALLEL DO DEFAULT(NONE) &
!$OMP             SHARED(total_rho, gradient_rho, q0, q_cut, q_min, Z_ab) &
!$OMP             PRIVATE(exponent, gradient_correction, kF, LDA_1, LDA_2, q, q__q_cut, r_s, sqrt_r_s) &
!$OMP             SCHEDULE(STATIC)
      DO i_grid = 1, SIZE(total_rho)
         q0(i_grid) = q_cut
         !! This prevents numerical problems.  If the charge density is negative (an
         !! unphysical situation), we simply treat it as very small.  In that case,
         !! q0 will be very large and will be saturated.  For a saturated q0 the derivative
         !! dq0_dq will be 0 so we set q0 = q_cut and dq0_drho = dq0_dgradrho = 0 and go on
         !! to the next point.
         !! ------------------------------------------------------------------------------------
         IF (total_rho(i_grid) < epsr) CYCLE
         !! ------------------------------------------------------------------------------------
         !! Calculate some intermediate values needed to find q
         !! ------------------------------------------------------------------------------------
         kF = (3.0_dp*pi*pi*total_rho(i_grid))**(1.0_dp/3.0_dp)
         r_s = (3.0_dp/(4.0_dp*pi*total_rho(i_grid)))**(1.0_dp/3.0_dp)
         sqrt_r_s = SQRT(r_s)

         gradient_correction = -Z_ab/(36.0_dp*kF*total_rho(i_grid)**2) &
                               *(gradient_rho(i_grid, 1)**2 + gradient_rho(i_grid, 2)**2 + gradient_rho(i_grid, 3)**2)

         LDA_1 = 8.0_dp*pi/3.0_dp*(LDA_A*(1.0_dp + LDA_a1*r_s))
         LDA_2 = 2.0_dp*LDA_A*(LDA_b1*sqrt_r_s + LDA_b2*r_s + LDA_b3*r_s*sqrt_r_s + LDA_b4*r_s*r_s)
         !! ------------------------------------------------------------------------------------
         !! This is the q value defined in equations 11 and 12 of DION
         !! ---------------------------------------------------------------
         q = kF + LDA_1*LOG(1.0_dp + 1.0_dp/LDA_2) + gradient_correction

         !! ---------------------------------------------------------------
         !! Here, we calculate q0 by saturating q according to equation 5 of SOLER.  Also, we find
         !! the derivative dq0_dq needed for the derivatives dq0_drho and dq0_dgradrh0 discussed below.
         !! ---------------------------------------------------------------------------------------
         q__q_cut = q/q_cut
         CALL calculate_exponent(m_cut, q__q_cut, exponent)
         q0(i_grid) = q_cut*(1.0_dp - EXP(-exponent))

         !! ---------------------------------------------------------------------------------------
         !! This is to handle a case with q0 too small.  We simply set it to the smallest q value in
         !! out q_mesh.  Hopefully this doesn't get used often (ever)
         !! ---------------------------------------------------------------------------------------
         IF (q0(i_grid) < q_min) THEN
            q0(i_grid) = q_min
         END IF
      END DO
!$OMP END PARALLEL DO

   END SUBROUTINE get_q0_on_grid_eo_vdw

! **************************************************************************************************
!> \brief ...
!> \param total_rho ...
!> \param gradient_rho ...
!> \param q0 ...
!> \param dispersion_env ...
! **************************************************************************************************
   SUBROUTINE get_q0_on_grid_eo_rvv10(total_rho, gradient_rho, q0, dispersion_env)

      REAL(dp), INTENT(IN)                               :: total_rho(:), gradient_rho(:, :)
      REAL(dp), INTENT(OUT)                              :: q0(:)
      TYPE(qs_dispersion_type), POINTER                  :: dispersion_env

      INTEGER, PARAMETER                                 :: m_cut = 12

      INTEGER                                            :: i_grid
      REAL(dp)                                           :: b_value, C_value, exponent, gmod2, k, q, &
                                                            q__q_cut, q_cut, q_min, w0, wg2, wp2

      q_cut = dispersion_env%q_cut
      q_min = dispersion_env%q_min
      b_value = dispersion_env%b_value
      C_value = dispersion_env%c_value

!$OMP PARALLEL DO DEFAULT(NONE) &
!$OMP             SHARED(total_rho, gradient_rho, q0, q_cut, q_min, b_value, C_value) &
!$OMP             PRIVATE(exponent, gmod2, k, q, q__q_cut, w0, wg2, wp2) &
!$OMP             SCHEDULE(STATIC)
      DO i_grid = 1, SIZE(total_rho)
         q0(i_grid) = q_cut

         gmod2 = gradient_rho(i_grid, 1)**2 + gradient_rho(i_grid, 2)**2 + gradient_rho(i_grid, 3)**2

         !if (total_rho(i_grid) > epsr .and. gmod2 > epsr) cycle
         IF (total_rho(i_grid) > epsr) THEN

            !! Calculate some intermediate values needed to find q
            !! ------------------------------------------------------------------------------------
            wp2 = 16.0_dp*pi*total_rho(i_grid)
            wg2 = 4_dp*C_value*(gmod2*gmod2)/(total_rho(i_grid)**4)

            k = b_value*3.0_dp*pi*((total_rho(i_grid)/(9.0_dp*pi))**(1.0_dp/6.0_dp))
            w0 = SQRT(wg2 + wp2/3.0_dp)

            q = w0/k

            !! Here, we calculate q0 by saturating q according
            !! ---------------------------------------------------------------------------------------
            q__q_cut = q/q_cut
            CALL calculate_exponent(m_cut, q__q_cut, exponent)
            q0(i_grid) = q_cut*(1.0_dp - EXP(-exponent))

            IF (q0(i_grid) < q_min) THEN
               q0(i_grid) = q_min
            END IF

         END IF

      END DO
!$OMP END PARALLEL DO

   END SUBROUTINE get_q0_on_grid_eo_rvv10

! **************************************************************************************************
!> \brief Precompute inverse interval widths and local cubic polynomial coefficients for each
!>        spline basis channel P_iq(t) = c0 + t*(c1 + t*(c2 + t*c3)), t = (q0 - q_l)/dq_l.
!> \param q_mesh Spline mesh points
!> \param d2y_dx2 Basis spline second derivatives indexed by (channel, knot)
!> \param inv_dq Inverse interval widths 1 / (q_{l+1} - q_l)
!> \param poly_c Polynomial coefficients indexed by (power+1, interval, channel)
! **************************************************************************************************
   SUBROUTINE build_spline_poly_tables(q_mesh, d2y_dx2, inv_dq, poly_c)
      REAL(dp), INTENT(IN)                               :: q_mesh(:), d2y_dx2(:, :)
      REAL(dp), INTENT(OUT)                              :: inv_dq(:), poly_c(:, :, :)

      INTEGER                                            :: iq, l, nqs
      REAL(dp)                                           :: a_jl, b_jl, delta_l, delta_lp1, dq, dq2_6

      nqs = SIZE(q_mesh)
      CPASSERT(nqs >= 2)
      DO l = 1, nqs - 1
         dq = q_mesh(l + 1) - q_mesh(l)
         inv_dq(l) = 1.0_dp/dq
         dq2_6 = dq*dq/6.0_dp
         DO iq = 1, nqs
            delta_l = MERGE(1.0_dp, 0.0_dp, iq == l)
            delta_lp1 = MERGE(1.0_dp, 0.0_dp, iq == l + 1)
            a_jl = dq2_6*d2y_dx2(iq, l)
            b_jl = dq2_6*d2y_dx2(iq, l + 1)
            poly_c(1, l, iq) = delta_l
            poly_c(2, l, iq) = (delta_lp1 - delta_l) - 2.0_dp*a_jl - b_jl
            poly_c(3, l, iq) = 3.0_dp*a_jl
            poly_c(4, l, iq) = b_jl - a_jl
         END DO
      END DO
   END SUBROUTINE build_spline_poly_tables

! **************************************************************************************************
!> \brief Locate spline intervals for each grid point and optionally compute rVV10 theta scaling.
!> \param q0 Saturated interpolation points
!> \param rho Total density
!> \param dispersion_env Non-local functional parameters
!> \param q_low Lower spline endpoint; zero denotes an inactive rVV10 point
!> \param theta_scale Optional rVV10 density factor multiplying the interpolated spline
! **************************************************************************************************
   SUBROUTINE find_spline_intervals(q0, rho, dispersion_env, q_low, theta_scale)
      REAL(dp), INTENT(IN)                               :: q0(:), rho(:)
      TYPE(qs_dispersion_type), POINTER                  :: dispersion_env
      INTEGER, INTENT(OUT)                               :: q_low(:)
      REAL(dp), INTENT(OUT), OPTIONAL                    :: theta_scale(:)

      INTEGER                                            :: i, j, lower, nqs, upper
      LOGICAL                                            :: rvv10
      REAL(dp)                                           :: const
      REAL(dp), POINTER                                  :: q_mesh(:)

      q_mesh => dispersion_env%q_mesh
      nqs = dispersion_env%nqs
      CPASSERT(nqs >= 2)
      rvv10 = dispersion_env%nl_type == vdw_nl_RVV10
!$OMP PARALLEL DO DEFAULT(NONE) &
!$OMP             SHARED(q0, rho, q_mesh, nqs, rvv10, q_low) &
!$OMP             PRIVATE(j, lower, upper) SCHEDULE(STATIC)
      DO i = 1, SIZE(q0)
         IF (rvv10 .AND. rho(i) <= epsr) THEN
            q_low(i) = 0
            CYCLE
         END IF
         lower = 1
         upper = nqs
         DO WHILE (upper - lower > 1)
            j = (upper + lower)/2
            IF (q0(i) > q_mesh(j)) THEN
               lower = j
            ELSE
               upper = j
            END IF
         END DO
         q_low(i) = lower
      END DO
!$OMP END PARALLEL DO
      IF (rvv10) THEN
         CPASSERT(PRESENT(theta_scale))
         const = 1.0_dp/(3.0_dp*rootpi*dispersion_env%b_value**1.5_dp)/(pi**0.75_dp)
!$OMP PARALLEL DO DEFAULT(NONE) &
!$OMP             SHARED(rho, const, theta_scale) SCHEDULE(STATIC)
         DO i = 1, SIZE(rho)
            IF (rho(i) <= epsr) THEN
               theta_scale(i) = 0.0_dp
            ELSE
               theta_scale(i) = const*rho(i)**0.75_dp
            END IF
         END DO
!$OMP END PARALLEL DO
      END IF
   END SUBROUTINE find_spline_intervals

! **************************************************************************************************
!> \brief Generate one real-space theta channel directly in the existing FFT workspace.
!> \param iq Channel index
!> \param q_low Lower spline endpoint
!> \param q0 Saturated interpolation points
!> \param theta_scale Density factor (rho for DRSLL/LMKLL, precomputed factor for rVV10)
!> \param inv_dq Inverse spline interval widths
!> \param poly_c Precomputed local cubic polynomial coefficients
!> \param q_mesh Spline mesh points
!> \param theta FFT input, viewed as a contiguous one-dimensional array
! **************************************************************************************************
   SUBROUTINE build_theta(iq, q_low, q0, theta_scale, inv_dq, poly_c, q_mesh, theta)
      INTEGER, INTENT(IN)                                :: iq, q_low(:)
      REAL(dp), INTENT(IN)                               :: q0(:), theta_scale(:), inv_dq(:), &
                                                            poly_c(:, :, :), q_mesh(:)
      REAL(dp), INTENT(OUT)                              :: theta(:)

      INTEGER                                            :: i, lower
      REAL(dp)                                           :: p_val, t

!$OMP PARALLEL DO SIMD DEFAULT(NONE) &
!$OMP             SHARED(iq, q_low, q0, theta_scale, inv_dq, poly_c, q_mesh, theta) &
!$OMP             PRIVATE(lower, t, p_val) SCHEDULE(STATIC)
      DO i = 1, SIZE(theta)
         lower = q_low(i)
         theta(i) = 0.0_dp
         IF (lower == 0) CYCLE
         t = MAX(0.0_dp, MIN(1.0_dp, (q0(i) - q_mesh(lower))*inv_dq(lower)))
         IF (q0(i) == q_mesh(lower + 1)) t = 1.0_dp
         p_val = poly_c(1, lower, iq) &
                 + t*(poly_c(2, lower, iq) + t*(poly_c(3, lower, iq) + t*poly_c(4, lower, iq)))
         theta(i) = p_val*theta_scale(i)
      END DO
!$OMP END PARALLEL DO SIMD
   END SUBROUTINE build_theta

! **************************************************************************************************
!> \brief Accumulate one inverse-transformed channel directly into U_p and U_p'.
!> \param iq Channel index
!> \param q_low Lower spline endpoint, using the potential-side knot convention
!> \param q0 Saturated interpolation points
!> \param inv_dq Inverse spline interval widths
!> \param poly_c Precomputed local cubic polynomial coefficients
!> \param q_mesh Spline mesh points
!> \param u Inverse FFT output
!> \param u_p Accumulated value contraction U_p = sum_j u_j P_j(q0)
!> \param u_dp Accumulated derivative contraction U_p' = sum_j u_j dP_j/dq0(q0)
! **************************************************************************************************
   SUBROUTINE accumulate_potential(iq, q_low, q0, inv_dq, poly_c, q_mesh, u, u_p, u_dp)
      INTEGER, INTENT(IN)                                :: iq, q_low(:)
      REAL(dp), INTENT(IN)                               :: q0(:), inv_dq(:), poly_c(:, :, :), &
                                                            q_mesh(:), u(:)
      REAL(dp), INTENT(INOUT)                            :: u_p(:), u_dp(:)

      INTEGER                                            :: i, lower
      REAL(dp)                                           :: c1, c2, c3, dp_val, inv_dql, p_val, t

!$OMP PARALLEL DO SIMD DEFAULT(NONE) &
!$OMP             SHARED(iq, q_low, q0, inv_dq, poly_c, q_mesh, u, u_p, u_dp) &
!$OMP             PRIVATE(lower, inv_dql, t, c1, c2, c3, p_val, dp_val) SCHEDULE(STATIC)
      DO i = 1, SIZE(u)
         lower = q_low(i)
         IF (lower == 0) CYCLE
         inv_dql = inv_dq(lower)
         t = MAX(0.0_dp, MIN(1.0_dp, (q0(i) - q_mesh(lower))*inv_dql))
         IF (q0(i) == q_mesh(lower + 1)) t = 1.0_dp
         c1 = poly_c(2, lower, iq)
         c2 = poly_c(3, lower, iq)
         c3 = poly_c(4, lower, iq)
         p_val = poly_c(1, lower, iq) + t*(c1 + t*(c2 + t*c3))
         dp_val = (c1 + t*(2.0_dp*c2 + 3.0_dp*t*c3))*inv_dql
         u_p(i) = u_p(i) + u(i)*p_val
         u_dp(i) = u_dp(i) + u(i)*dp_val
      END DO
!$OMP END PARALLEL DO SIMD
   END SUBROUTINE accumulate_potential

! **************************************************************************************************
!> \brief This routine is modeled after an algorithm from "Numerical Recipes in C" by Cambridge
!> University Press, pages 96-97.  It was adapted for Fortran and for the problem at hand.
!> \param x ...
!> \param d2y_dx2 ...
!> \par History
!>     OpenMP added: Aug 2016  MTucker
! **************************************************************************************************
   SUBROUTINE initialize_spline_interpolation(x, d2y_dx2)

      REAL(dp), INTENT(IN)                               :: x(:)
      REAL(dp), INTENT(INOUT)                            :: d2y_dx2(:, :)

      INTEGER                                            :: index, Nx, P_i
      REAL(dp)                                           :: temp1, temp2
      REAL(dp), ALLOCATABLE                              :: temp_array(:), y(:)

      Nx = SIZE(x)

!$OMP PARALLEL DEFAULT( NONE )                  &
!$OMP           SHARED( x, d2y_dx2, Nx )        &
!$OMP          PRIVATE( temp_array, y           &
!$OMP                 , index, temp1, temp2     &
!$OMP                 )

      ALLOCATE (temp_array(Nx), y(Nx))

!$OMP DO
      DO P_i = 1, Nx
         !! In the Soler method, the polynomials that are interpolated are Kronecker delta functions
         !! at a particular q point.  So, we set all y values to 0 except the one corresponding to
         !! the particular function P_i.
         !! ----------------------------------------------------------------------------------------
         y = 0.0_dp
         y(P_i) = 1.0_dp
         !! ----------------------------------------------------------------------------------------

         d2y_dx2(P_i, 1) = 0.0_dp
         temp_array(1) = 0.0_dp
         DO index = 2, Nx - 1
            temp1 = (x(index) - x(index - 1))/(x(index + 1) - x(index - 1))
            temp2 = temp1*d2y_dx2(P_i, index - 1) + 2.0_dp
            d2y_dx2(P_i, index) = (temp1 - 1.0_dp)/temp2
            temp_array(index) = (y(index + 1) - y(index))/(x(index + 1) - x(index)) &
                                - (y(index) - y(index - 1))/(x(index) - x(index - 1))
            temp_array(index) = (6.0_dp*temp_array(index)/(x(index + 1) - x(index - 1)) &
                                 - temp1*temp_array(index - 1))/temp2
         END DO
         d2y_dx2(P_i, Nx) = 0.0_dp
         DO index = Nx - 1, 1, -1
            d2y_dx2(P_i, index) = d2y_dx2(P_i, index)*d2y_dx2(P_i, index + 1) + temp_array(index)
         END DO
      END DO
!$OMP END DO

      DEALLOCATE (temp_array, y)
!$OMP END PARALLEL

   END SUBROUTINE initialize_spline_interpolation

! **************************************************************************************************
!> \brief Interpolate the symmetric kernel and optionally its radial derivative from packed tables.
!> \param k Reciprocal-vector length
!> \param kernel_of_k Interpolated kernel matrix
!> \param dispersion_env Radial mesh and channel count
!> \param kernel_table Packed channel pairs, radial points, and value/second derivative
!> \param dkernel_of_dk Optional derivative matrix for the kernel virial
! **************************************************************************************************
   SUBROUTINE interpolate_kernel(k, kernel_of_k, dispersion_env, kernel_table, dkernel_of_dk)
      REAL(dp), INTENT(IN)                               :: k
      REAL(dp), INTENT(OUT)                              :: kernel_of_k(:, :)
      TYPE(qs_dispersion_type), POINTER                  :: dispersion_env
      REAL(dp), INTENT(IN)                               :: kernel_table(:, 0:, :)
      REAL(dp), INTENT(OUT), OPTIONAL                    :: dkernel_of_dk(:, :)

      INTEGER                                            :: ipair, k_i, k_raw, q1_i, q2_i
      LOGICAL                                            :: on_mesh
      REAL(dp)                                           :: a, b, c, d, da, db, dc, dd, dk, dk_6, &
                                                            value

      dk = dispersion_env%dk
      CPASSERT(dispersion_env%nr_points >= 1)
      CPASSERT(k < dispersion_env%nr_points*dk)
      k_raw = INT(k/dk)
      k_i = MIN(MAX(k_raw, 0), dispersion_env%nr_points - 1)
      on_mesh = (MOD(k, dk) == 0.0_dp) .AND. (k_raw == k_i)
      a = (dk*(k_i + 1.0_dp) - k)/dk
      b = (k - dk*k_i)/dk
      c = (a**3 - a)*(dk*dk/6.0_dp)
      d = (b**3 - b)*(dk*dk/6.0_dp)
      DO q1_i = 1, dispersion_env%nqs
!$OMP SIMD PRIVATE(ipair, value)
         DO q2_i = 1, q1_i
            ipair = q1_i*(q1_i - 1)/2 + q2_i
            IF (on_mesh) THEN
               value = kernel_table(ipair, k_i, 1)
            ELSE
               value = a*kernel_table(ipair, k_i, 1) + b*kernel_table(ipair, k_i + 1, 1) &
                       + (c*kernel_table(ipair, k_i, 2) + d*kernel_table(ipair, k_i + 1, 2))
            END IF
            kernel_of_k(q2_i, q1_i) = value
            kernel_of_k(q1_i, q2_i) = value
         END DO
!$OMP END SIMD
      END DO
      IF (PRESENT(dkernel_of_dk)) THEN
         dk_6 = dk/6.0_dp
         da = -1.0_dp/dk
         db = 1.0_dp/dk
         dc = -(3*a**2 - 1.0_dp)*dk_6
         dd = (3*b**2 - 1.0_dp)*dk_6
         DO q1_i = 1, dispersion_env%nqs
!$OMP SIMD PRIVATE(ipair, value)
            DO q2_i = 1, q1_i
               ipair = q1_i*(q1_i - 1)/2 + q2_i
               value = da*kernel_table(ipair, k_i, 1) + db*kernel_table(ipair, k_i + 1, 1) &
                       + dc*kernel_table(ipair, k_i, 2) + dd*kernel_table(ipair, k_i + 1, 2)
               dkernel_of_dk(q2_i, q1_i) = value
               dkernel_of_dk(q1_i, q2_i) = value
            END DO
!$OMP END SIMD
         END DO
      END IF
   END SUBROUTINE interpolate_kernel

! **************************************************************************************************

END MODULE qs_dispersion_nonloc
