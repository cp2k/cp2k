!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
MODULE surface_dipole

   USE cp_control_types,                ONLY: dft_control_type
   USE kahan_sum,                       ONLY: accurate_sum
   USE kinds,                           ONLY: dp
   USE mathconstants,                   ONLY: pi
   USE physcon,                         ONLY: bohr,&
                                              evolt
   USE pw_env_types,                    ONLY: pw_env_get,&
                                              pw_env_type
   USE pw_grid_types,                   ONLY: PW_MODE_LOCAL
   USE pw_methods,                      ONLY: pw_axpy,&
                                              pw_integral_ab,&
                                              pw_scale,&
                                              pw_transfer
   USE pw_pool_types,                   ONLY: pw_pool_p_type,&
                                              pw_pool_type
   USE pw_types,                        ONLY: pw_c1d_gs_type,&
                                              pw_r3d_rs_type
   USE qs_energy_types,                 ONLY: qs_energy_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_rho_types,                    ONLY: qs_rho_get,&
                                              qs_rho_type
   USE qs_subsys_types,                 ONLY: qs_subsys_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'surface_dipole'

   PUBLIC :: calc_dipsurf_potential

CONTAINS

! **************************************************************************************************
!> \brief compute the surface dipole and the correction to the hartree potential
!> \param qs_env the qs environment
!> \param energy ...
!> \par History
!>      01.2014 created [MI]
!> \author MI
!> \author Soumya Ghosh added SURF_DIP_POS 19.11.2018
! **************************************************************************************************

   SUBROUTINE calc_dipsurf_potential(qs_env, energy)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(qs_energy_type), POINTER                      :: energy

      CHARACTER(LEN=*), PARAMETER :: routineN = 'calc_dipsurf_potential'
      REAL(dp), PARAMETER                                :: rhoav_vacuum = 1.E-5_dp

      INTEGER :: handle, i, i_above, i_below, idir_surfdip, ilayer_min, ilow, index_step_up, &
         ispin, isurf, iup, j, j_top, jsurf, nvac, nvac_max, width
      INTEGER, DIMENSION(3)                              :: ngrid
      INTEGER, DIMENSION(:, :), POINTER                  :: bo
      REAL(dp)                                           :: dh(3, 3), dip_hh, height_min, rhoav_min, &
                                                            vac_above, vac_below, vac_fac, vdip, &
                                                            vdip_fac
      REAL(dp), ALLOCATABLE, DIMENSION(:)                :: rhoavsurf, smoothed_height
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(pw_c1d_gs_type), POINTER                      :: rho0_s_gs, rho_core, rhoz_cneo_s_gs
      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(pw_pool_p_type), DIMENSION(:), POINTER        :: pw_pools
      TYPE(pw_pool_type), POINTER                        :: auxbas_pw_pool
      TYPE(pw_r3d_rs_type)                               :: vdip_r, wf_r
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: rho_r
      TYPE(pw_r3d_rs_type), POINTER                      :: v_hartree_rspace
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(qs_subsys_type), POINTER                      :: subsys

      CALL timeset(routineN, handle)
      NULLIFY (dft_control, rho, pw_env, auxbas_pw_pool, &
               pw_pools, subsys, v_hartree_rspace, rho_r, rhoz_cneo_s_gs)

      CALL get_qs_env(qs_env, &
                      dft_control=dft_control, &
                      rho=rho, &
                      rho_core=rho_core, &
                      rho0_s_gs=rho0_s_gs, &
                      rhoz_cneo_s_gs=rhoz_cneo_s_gs, &
                      pw_env=pw_env, &
                      subsys=subsys, &
                      v_hartree_rspace=v_hartree_rspace)

      CALL pw_env_get(pw_env, auxbas_pw_pool=auxbas_pw_pool, &
                      pw_pools=pw_pools)
      CALL auxbas_pw_pool%create_pw(wf_r)
      CALL auxbas_pw_pool%create_pw(vdip_r)

      IF (dft_control%qs_control%gapw) THEN
         IF (dft_control%qs_control%gapw_control%nopaw_as_gpw) THEN
            CALL pw_axpy(rho_core, rho0_s_gs)
            IF (ASSOCIATED(rhoz_cneo_s_gs)) THEN
               CALL pw_axpy(rhoz_cneo_s_gs, rho0_s_gs)
            END IF
            CALL pw_transfer(rho0_s_gs, wf_r)
            CALL pw_axpy(rho_core, rho0_s_gs, -1.0_dp)
            IF (ASSOCIATED(rhoz_cneo_s_gs)) THEN
               CALL pw_axpy(rhoz_cneo_s_gs, rho0_s_gs, -1.0_dp)
            END IF
         ELSE
            IF (ASSOCIATED(rhoz_cneo_s_gs)) THEN
               CALL pw_axpy(rhoz_cneo_s_gs, rho0_s_gs)
            END IF
            CALL pw_transfer(rho0_s_gs, wf_r)
            IF (ASSOCIATED(rhoz_cneo_s_gs)) THEN
               CALL pw_axpy(rhoz_cneo_s_gs, rho0_s_gs, -1.0_dp)
            END IF
         END IF
      ELSE
         CALL pw_transfer(rho_core, wf_r)
      END IF
      CALL qs_rho_get(rho, rho_r=rho_r)
      DO ispin = 1, dft_control%nspins
         CALL pw_axpy(rho_r(ispin), wf_r)
      END DO

      ngrid(1:3) = wf_r%pw_grid%npts(1:3)
      idir_surfdip = dft_control%dir_surf_dip

      width = 4

      DO i = 1, 3
         IF (i /= idir_surfdip) THEN
            IF (ABS(wf_r%pw_grid%dh(idir_surfdip, i)) > 1.E-7_dp) THEN
               ! stop surface dipole defined only for slab perpendigular to one of the Cartesian axis
               CALL cp_abort(__LOCATION__, &
                             "Dipole correction only for surface perpendicular to one Cartesian axis")
            END IF
         END IF
      END DO

      ilow = wf_r%pw_grid%bounds(1, idir_surfdip)
      iup = wf_r%pw_grid%bounds(2, idir_surfdip)

      ALLOCATE (rhoavsurf(ilow:iup))
      rhoavsurf = 0.0_dp

      bo => wf_r%pw_grid%bounds_local
      dh = wf_r%pw_grid%dh

      CALL pw_scale(wf_r, wf_r%pw_grid%vol)
      IF (idir_surfdip == 3) THEN
         isurf = 1
         jsurf = 2

         DO i = bo(1, 3), bo(2, 3)
            rhoavsurf(i) = accurate_sum(wf_r%array(bo(1, 1):bo(2, 1), bo(1, 2):bo(2, 2), i))
         END DO

      ELSE IF (idir_surfdip == 2) THEN
         isurf = 3
         jsurf = 1

         DO i = bo(1, 2), bo(2, 2)
            rhoavsurf(i) = accurate_sum(wf_r%array(bo(1, 1):bo(2, 1), i, bo(1, 3):bo(2, 3)))
         END DO
      ELSE
         isurf = 2
         jsurf = 3

         DO i = bo(1, 1), bo(2, 1)
            rhoavsurf(i) = accurate_sum(wf_r%array(i, bo(1, 2):bo(2, 2), bo(1, 3):bo(2, 3)))
         END DO
      END IF
      CALL pw_scale(wf_r, 1.0_dp/wf_r%pw_grid%vol)
      rhoavsurf = rhoavsurf/wf_r%pw_grid%vol

      IF (wf_r%pw_grid%para%mode /= PW_MODE_LOCAL) THEN
         CALL wf_r%pw_grid%para%group%sum(rhoavsurf)
      END IF
      rhoavsurf = rhoavsurf/REAL(ngrid(isurf)*ngrid(jsurf), dp)

      ! locate where the vacuum is, and set the reference point for the calculation of the dipole
      ! Note: rhosurf has the same dimension as rho
      ! the grid index decreases with height if the cell vector points along the negative axis
      index_step_up = NINT(SIGN(1.0_dp, dh(idir_surfdip, idir_surfdip)))
      IF (dft_control%pos_dir_surf_dip < 0.0_dp) THEN
         ! Center of the widest region with negligible density, also across the cell boundary.
         ! The position of the minimum is numerical noise there. If it moves between the last SCF step
         ! and the forces, the zero of the potential changes and the forces are wrong.
         j_top = 0
         nvac = 0
         nvac_max = 0
         DO j = 0, 2*ngrid(idir_surfdip) - 1
            i = ilow + MODULO(j*index_step_up, ngrid(idir_surfdip))
            nvac = MERGE(nvac + 1, 0, ABS(rhoavsurf(i)) < rhoav_vacuum)
            IF (nvac > nvac_max) THEN
               nvac_max = nvac
               j_top = j
            END IF
         END DO
         ilayer_min = ilow + MODULO((j_top - nvac_max/2)*index_step_up, ngrid(idir_surfdip))
      ELSE
         ilayer_min = ilow + MODULO(NINT(dft_control%pos_dir_surf_dip*bohr/dh(idir_surfdip, idir_surfdip)), &
                                    ngrid(idir_surfdip))
      END IF
      rhoav_min = ABS(rhoavsurf(ilayer_min))
      IF (rhoav_min >= rhoav_vacuum) THEN
         CPABORT(" Dipole correction needs more vacuum space above the surface ")
      END IF

      height_min = REAL((ilayer_min - ilow), dp)*dh(idir_surfdip, idir_surfdip)

!   Height of the grid planes relative to the point opposite the dipole correction plane, smoothed to
!   zero within width grid points on both sides of this plane. The dipole and the dipole potential
!   use the same height, so that the potential is the derivative of the energy.
      ALLOCATE (smoothed_height(ilow:iup))
      DO i = ilow, iup
         j = MODULO(i - ilayer_min, ngrid(idir_surfdip))
         smoothed_height(i) = (REAL(j, dp) - 0.5_dp*REAL(ngrid(idir_surfdip), dp))*dh(idir_surfdip, idir_surfdip)* &
                              SIN(0.5_dp*pi*REAL(MIN(j, ngrid(idir_surfdip) - j, width), dp)/REAL(width, dp))
      END DO

!   surface dipole from average rhoavsurf
      dip_hh = SUM(rhoavsurf*smoothed_height)*wf_r%pw_grid%vol/REAL(ngrid(idir_surfdip), dp)

      DEALLOCATE (rhoavsurf)
! for printing purposes [SGh]
      qs_env%surface_dipole_moment = dip_hh/bohr
      qs_env%surface_dipole_ref_pos = height_min/bohr

!    Calculation of the dipole potential as a function of the perpendicular coordinate
      vdip_fac = 4.0_dp*pi*dip_hh/wf_r%pw_grid%vol*v_hartree_rspace%pw_grid%dvol

      DO i = bo(1, idir_surfdip), bo(2, idir_surfdip)
         vdip = vdip_fac*smoothed_height(i)
         IF (idir_surfdip == 3) THEN
            vdip_r%array(bo(1, 1):bo(2, 1), bo(1, 2):bo(2, 2), i) = vdip
         ELSE IF (idir_surfdip == 2) THEN
            vdip_r%array(bo(1, 1):bo(2, 1), i, bo(1, 3):bo(2, 3)) = vdip
         ELSE
            vdip_r%array(i, bo(1, 2):bo(2, 2), bo(1, 3):bo(2, 3)) = vdip
         END IF
      END DO
      DEALLOCATE (smoothed_height)

!    Dipole correction contribution to the energy
      energy%surf_dipole = 0.5_dp*pw_integral_ab(vdip_r, wf_r, just_sum=.TRUE.)

!    Add the dipole potential to the hartree potential on the realspace grid
      CALL pw_axpy(vdip_r, v_hartree_rspace)

!    Vacuum level (plane-averaged, corrected Hartree potential) below and above the dipole correction
!    reference plane, at the nearest grid points where the dipole potential is not smoothed.
!    Note: v_hartree_rspace does not carry the GAPW one-center (hard/soft) corrections, but those are
!    localized on the atoms and vanish at these sampling points if the vacuum is wide enough.
      i_below = ilow + MODULO(ilayer_min - width*index_step_up - ilow, ngrid(idir_surfdip))
      i_above = ilow + MODULO(ilayer_min + width*index_step_up - ilow, ngrid(idir_surfdip))

      vac_below = 0.0_dp
      vac_above = 0.0_dp
      IF (idir_surfdip == 3) THEN
         IF (i_below >= bo(1, 3) .AND. i_below <= bo(2, 3)) THEN
            vac_below = accurate_sum(v_hartree_rspace%array(bo(1, 1):bo(2, 1), bo(1, 2):bo(2, 2), i_below))
         END IF
         IF (i_above >= bo(1, 3) .AND. i_above <= bo(2, 3)) THEN
            vac_above = accurate_sum(v_hartree_rspace%array(bo(1, 1):bo(2, 1), bo(1, 2):bo(2, 2), i_above))
         END IF
      ELSE IF (idir_surfdip == 2) THEN
         IF (i_below >= bo(1, 2) .AND. i_below <= bo(2, 2)) THEN
            vac_below = accurate_sum(v_hartree_rspace%array(bo(1, 1):bo(2, 1), i_below, bo(1, 3):bo(2, 3)))
         END IF
         IF (i_above >= bo(1, 2) .AND. i_above <= bo(2, 2)) THEN
            vac_above = accurate_sum(v_hartree_rspace%array(bo(1, 1):bo(2, 1), i_above, bo(1, 3):bo(2, 3)))
         END IF
      ELSE
         IF (i_below >= bo(1, 1) .AND. i_below <= bo(2, 1)) THEN
            vac_below = accurate_sum(v_hartree_rspace%array(i_below, bo(1, 2):bo(2, 2), bo(1, 3):bo(2, 3)))
         END IF
         IF (i_above >= bo(1, 1) .AND. i_above <= bo(2, 1)) THEN
            vac_above = accurate_sum(v_hartree_rspace%array(i_above, bo(1, 2):bo(2, 2), bo(1, 3):bo(2, 3)))
         END IF
      END IF

      IF (wf_r%pw_grid%para%mode /= PW_MODE_LOCAL) THEN
         CALL wf_r%pw_grid%para%group%sum(vac_below)
         CALL wf_r%pw_grid%para%group%sum(vac_above)
      END IF

      ! v_hartree_rspace is the Hartree potential times dvol
      vac_fac = evolt/(REAL(ngrid(isurf)*ngrid(jsurf), dp)*v_hartree_rspace%pw_grid%dvol)
      qs_env%vacuum_level_below = vac_below*vac_fac
      qs_env%vacuum_level_above = vac_above*vac_fac

      CALL auxbas_pw_pool%give_back_pw(wf_r)
      CALL auxbas_pw_pool%give_back_pw(vdip_r)

      CALL timestop(handle)

   END SUBROUTINE calc_dipsurf_potential

END MODULE surface_dipole
