!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Input of the real-space resolution of the identity (RI-RS) and its defaults, shared by
!>        GW, RPA and Hartree-Fock exchange
! **************************************************************************************************
MODULE ri_rs_input
   USE input_constants,                 ONLY: do_potential_short,&
                                              ri_rs_d_lP_analytic,&
                                              ri_rs_d_lP_numeric
   USE input_section_types,             ONLY: section_vals_get,&
                                              section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: dp
   USE mathlib,                         ONLY: erfc_cutoff
   USE ri_rs_types,                     ONLY: ri_rs_env,&
                                              ri_rs_grid_opt_type
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_input'

   PUBLIC :: read_ri_rs_input, set_ri_rs_gamma_ri_metric, set_ri_rs_kp_defaults

   ! Value of erfc(ω r)/r at the range of the erfc RI metric
   REAL(KIND=dp), PARAMETER, PRIVATE :: eps_ri_metric_range = 1.0E-10_dp
   ! Default ω (bohr⁻¹) of the erfc RI metric without k-points: a smaller ω reduces the RI error of a
   ! molecule, a larger one makes the metric short-ranged
   REAL(KIND=dp), PARAMETER, PRIVATE :: omega_ri_metric_molecule = 0.2_dp, &
                                        omega_ri_metric_periodic = 0.8_dp
   ! Defaults with k-points: ω (bohr⁻¹), TIKHONOV and REGULARIZATION_RI
   REAL(KIND=dp), PARAMETER, PRIVATE :: omega_ri_metric_kpoints = 0.3_dp, tikhonov_kpoints = 1.0E-6_dp, &
                                        regularization_energies_forces = 1.0E-6_dp, &
                                        regularization_gw = 1.0E-4_dp
   ! Energies, forces and stress with k-points cut the AO values at the radius of this factor times EPS_FILTER
   REAL(KIND=dp), PARAMETER, PRIVATE :: ao_radius_factor_forces = 1.0E-2_dp

CONTAINS

! **************************************************************************************************
!> \brief Defaults of the periodic RI-RS with k-points for the input values that are negative:
!>        RI metric erfc(ω r)/r, v(k) = 4 π (1 - exp(-k²/4ω²))/k², with ω = 0.3 bohr^-1 and the
!>        range where it drops below 1.0E-10 (screening); TIKHONOV 1.0E-6; REGULARIZATION_RI (ε of
!>        the smooth inverse λ/(λ²+μ²), μ = ε Tr(M)/n, of the RI metric M(q)) 1.0E-6 for energies,
!>        forces and stress, 1.0E-4 for GW, whose analytic continuation needs the larger value.
!>        Energies, forces and stress cut the AO values at the radius of 0.01*EPS_FILTER: with the
!>        radius of EPS_FILTER, grid points that cross it when the cell changes give steps of
!>        1E-7 Ha in E_c (Si cc-pVTZ: stress 100 bar off the finite difference, 5 bar with
!>        0.01*EPS_FILTER).
!> \param ri_rs RI-RS parameters, TIKHONOV read from the input
!> \param ri_metric RI metric, RI_CUTOFF_ATTENUATION read into omega
!> \param regularization_RI REGULARIZATION_RI of the input, the default if negative
!> \param do_gw GW instead of energies, forces and stress (RPA, Hartree-Fock exchange)
! **************************************************************************************************
   SUBROUTINE set_ri_rs_kp_defaults(ri_rs, ri_metric, regularization_RI, do_gw)
      TYPE(ri_rs_env), INTENT(INOUT)                     :: ri_rs
      TYPE(coulomb_operator_type), INTENT(INOUT)         :: ri_metric
      REAL(KIND=dp), INTENT(INOUT)                       :: regularization_RI
      LOGICAL, INTENT(IN)                                :: do_gw

      IF (.NOT. (ri_metric%omega > 0.0_dp)) ri_metric%omega = omega_ri_metric_kpoints
      ri_metric%potential_type = do_potential_short
      CALL erfc_cutoff(eps_ri_metric_range, ri_metric%omega, ri_metric%cutoff_radius)
      ri_metric%filename = ""
      IF (ri_rs%tikhonov < 0.0_dp) ri_rs%tikhonov = tikhonov_kpoints
      IF (regularization_RI < 0.0_dp) THEN
         regularization_RI = MERGE(regularization_gw, regularization_energies_forces, do_gw)
      END IF
      IF (.NOT. do_gw) ri_rs%ao_radius_factor = ao_radius_factor_forces

   END SUBROUTINE set_ri_rs_kp_defaults

! **************************************************************************************************
!> \brief RI metric without k-points: erfc(ω r)/r with the default ω if none is given
!> \param ri_metric RI metric, RI_CUTOFF_ATTENUATION read into omega
!> \param periodic periodic cell, else a molecule
! **************************************************************************************************
   SUBROUTINE set_ri_rs_gamma_ri_metric(ri_metric, periodic)
      TYPE(coulomb_operator_type), INTENT(INOUT)         :: ri_metric
      LOGICAL, INTENT(IN)                                :: periodic

      IF (.NOT. (ri_metric%omega > 0.0_dp)) THEN
         ri_metric%omega = MERGE(omega_ri_metric_periodic, omega_ri_metric_molecule, periodic)
      END IF
      ri_metric%potential_type = do_potential_short
      CALL erfc_cutoff(eps_ri_metric_range, ri_metric%omega, ri_metric%cutoff_radius)
      ri_metric%filename = ""

   END SUBROUTINE set_ri_rs_gamma_ri_metric

! **************************************************************************************************
!> \brief Reads the input section RI_RS and its subsection GRID_OPTIMIZATION.
!> \param ri_rs RI-RS parameters
!> \param ri_rs_sec RI_RS section of GW, RI_RS_RPA or HF
! **************************************************************************************************
   SUBROUTINE read_ri_rs_input(ri_rs, ri_rs_sec)
      TYPE(ri_rs_env), INTENT(INOUT), TARGET             :: ri_rs
      TYPE(section_vals_type), POINTER                   :: ri_rs_sec

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'read_ri_rs_input'

      INTEGER                                            :: handle
      TYPE(ri_rs_grid_opt_type), POINTER                 :: grid_opt
      TYPE(section_vals_type), POINTER                   :: grid_opt_sec

      CALL timeset(routineN, handle)

      NULLIFY (grid_opt_sec)
      grid_opt_sec => section_vals_get_subs_vals(ri_rs_sec, "GRID_OPTIMIZATION")

      CALL section_vals_val_get(ri_rs_sec, "TIKHONOV", r_val=ri_rs%tikhonov)
      CALL section_vals_val_get(ri_rs_sec, "GRID_SELECT", i_val=ri_rs%grid_select)
      CALL section_vals_val_get(ri_rs_sec, "D_LP_COMPUTATION", i_val=ri_rs%d_lP_computation)
      ! later geometries of an MD or optimisation compute d_lP as the first geometry
      IF (ri_rs%use_grid_of_first_geometry) THEN
         ri_rs%d_lP_computation = MERGE(ri_rs_d_lP_numeric, ri_rs_d_lP_analytic, &
                                        ri_rs%d_lP_by_quadrature)
      END IF
      CALL section_vals_val_get(ri_rs_sec, "CUTOFF_RADIUS_RL_AO", r_val=ri_rs%cutoff_radius_ri_ao)
      CALL section_vals_val_get(ri_rs_sec, "CUTOFF_RADIUS_RL_W", r_val=ri_rs%cutoff_radius_v_w)

      CALL section_vals_get(grid_opt_sec, explicit=ri_rs%grid_opt%enabled)
      IF (.NOT. ri_rs%grid_opt%enabled) THEN
         CALL timestop(handle)
         RETURN
      END IF

      NULLIFY (grid_opt)
      grid_opt => ri_rs%grid_opt

      CALL section_vals_val_get(grid_opt_sec, "CUTOFF_ATOMIC_CLUSTER", r_val=grid_opt%cutoff_atomic_cluster)
      CALL section_vals_val_get(grid_opt_sec, "MAX_ITER", i_val=grid_opt%max_iter)
      CALL section_vals_val_get(grid_opt_sec, "RS_AO_RATIO", r_val=grid_opt%rs_ao_ratio)
      ! forces and stress: with fewer grid points the grid optimisation often ends at a grid set
      ! by round-off
      IF (ri_rs%forces_in_run) grid_opt%default_rs_ao_ratio = 16.0_dp

      CALL timestop(handle)

   END SUBROUTINE read_ri_rs_input

END MODULE ri_rs_input
