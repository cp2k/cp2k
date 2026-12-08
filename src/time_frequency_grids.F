!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Definition and construction of time/frequency grids for correlation methods.
!> \par History
!>      05.2019 Refactored from rpa_ri_gpw [Frederick Stein]
! **************************************************************************************************
MODULE time_frequency_grids
   USE cp_log_handling,                 ONLY: cp_to_string
   USE greenx_interface,                ONLY: greenx_get_minimax_grid
   USE input_section_types,             ONLY: section_vals_type,&
                                              section_vals_val_get,&
                                              section_vals_val_set
   USE kinds,                           ONLY: dp
   USE mathconstants,                   ONLY: pi,&
                                              z_zero
   USE minimax_exp,                     ONLY: get_exp_minimax_coeff
   USE minimax_exp_gw,                  ONLY: get_exp_minimax_coeff_gw
   USE minimax_rpa,                     ONLY: get_rpa_minimax_coeff,&
                                              get_rpa_minimax_coeff_larger_grid
   USE minimax_rpa_finite_temperature,  ONLY: get_rpa_minimax_coeff_finite_temperature
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'time_frequency_grids'

   TYPE time_frequency_grid_type
      REAL(KIND=dp), DIMENSION(:), ALLOCATABLE :: frequency
      REAL(KIND=dp), DIMENSION(:), ALLOCATABLE :: frequency_weights
      REAL(KIND=dp), DIMENSION(:), ALLOCATABLE :: imaginary_time
      REAL(KIND=dp), DIMENSION(:), ALLOCATABLE :: time_weights_at_zero_frequency
      ! Complete discrete transforms, including cosine/sine factors.
      ! Matrix rows index output grid points, columns index input grid points.
      REAL(KIND=dp), DIMENSION(:, :), ALLOCATABLE :: cosine_time_to_frequency
      REAL(KIND=dp), DIMENSION(:, :), ALLOCATABLE :: cosine_frequency_to_time
      REAL(KIND=dp), DIMENSION(:, :), ALLOCATABLE :: sine_time_to_frequency
   END TYPE time_frequency_grid_type

   INTEGER, PARAMETER :: cosine_time_to_frequency = 1, &
                         sine_time_to_frequency = 2, &
                         cosine_frequency_to_time = 3
   INTEGER, PARAMETER, PUBLIC :: positive_time = 1, negative_time = 2

   PUBLIC :: build_clenshaw_grid, build_finite_temperature_minimax_grid, &
             build_minimax_time_frequency_grid, minimax_energy_range_kept_in_input, &
             test_least_square_ft, time_frequency_grid_release, &
             time_frequency_grid_type, transform_time_to_frequency

CONTAINS

! **************************************************************************************************
!> \brief Release all data owned by a time_frequency_grid_type object.
!> \param grid The grid object to release.
! **************************************************************************************************
   SUBROUTINE time_frequency_grid_release(grid)

      TYPE(time_frequency_grid_type), INTENT(INOUT)      :: grid

      IF (ALLOCATED(grid%frequency)) DEALLOCATE (grid%frequency)
      IF (ALLOCATED(grid%frequency_weights)) DEALLOCATE (grid%frequency_weights)
      IF (ALLOCATED(grid%imaginary_time)) DEALLOCATE (grid%imaginary_time)
      IF (ALLOCATED(grid%time_weights_at_zero_frequency)) DEALLOCATE (grid%time_weights_at_zero_frequency)
      IF (ALLOCATED(grid%cosine_time_to_frequency)) DEALLOCATE (grid%cosine_time_to_frequency)
      IF (ALLOCATED(grid%cosine_frequency_to_time)) DEALLOCATE (grid%cosine_frequency_to_time)
      IF (ALLOCATED(grid%sine_time_to_frequency)) DEALLOCATE (grid%sine_time_to_frequency)

   END SUBROUTINE time_frequency_grid_release

! **************************************************************************************************
!> \brief Transform real positive/negative-time samples to complex positive-frequency values.
!>        The even part uses the cosine transform and the odd part the sine transform.
!> \param grid Valid grid with complete cosine/sine time-to-frequency matrices of matching dimensions.
!> \param samples_tau Real samples indexed (state, time, branch), with branches
!>        positive_time and negative_time. The samples include their physical signs.
!> \param values_omega Complex output indexed (state, frequency), evaluated at the leading
!>        SIZE(values_omega, 2) positive-frequency nodes of grid.
! **************************************************************************************************
   SUBROUTINE transform_time_to_frequency(grid, samples_tau, values_omega)
      TYPE(time_frequency_grid_type), INTENT(IN)         :: grid
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: samples_tau
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(OUT)     :: values_omega

      CHARACTER(LEN=*), PARAMETER :: routineN = 'transform_time_to_frequency'

      INTEGER                                            :: handle, ifreq, itime, nstate
      REAL(KIND=dp)                                      :: weight_cos, weight_sin
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: samples_even, samples_odd

      CALL timeset(routineN, handle)

      nstate = SIZE(samples_tau, 1)
      CPASSERT(SIZE(samples_tau, 3) == 2)
      CPASSERT(SIZE(values_omega, 1) == nstate)
      CPASSERT(SIZE(samples_tau, 2) == SIZE(grid%cosine_time_to_frequency, 2))
      CPASSERT(SIZE(values_omega, 2) <= SIZE(grid%cosine_time_to_frequency, 1))

      ALLOCATE (samples_even(nstate), samples_odd(nstate))
      values_omega = z_zero
      DO itime = 1, SIZE(samples_tau, 2)
         samples_even(:) = 0.5_dp*(samples_tau(:, itime, positive_time) + samples_tau(:, itime, negative_time))
         samples_odd(:) = 0.5_dp*(samples_tau(:, itime, positive_time) - samples_tau(:, itime, negative_time))
         DO ifreq = 1, SIZE(values_omega, 2)
            weight_cos = grid%cosine_time_to_frequency(ifreq, itime)
            weight_sin = grid%sine_time_to_frequency(ifreq, itime)
            values_omega(:, ifreq) = values_omega(:, ifreq) + &
                                     CMPLX(weight_cos*samples_even, weight_sin*samples_odd, KIND=dp)
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE transform_time_to_frequency

! **************************************************************************************************
!> \brief Build a Clenshaw-Curtis frequency grid.
!> \param num_points Number of integration points.
!> \param grid Grid object to fill.
! **************************************************************************************************
   SUBROUTINE build_clenshaw_grid(num_points, grid)

      INTEGER, INTENT(IN)                                :: num_points
      TYPE(time_frequency_grid_type), INTENT(OUT)        :: grid

      CHARACTER(LEN=*), PARAMETER :: routineN = 'build_clenshaw_grid'

      INTEGER                                            :: handle, jquad

      CALL timeset(routineN, handle)

      CPASSERT(num_points > 0)

      ALLOCATE (grid%frequency(num_points), grid%frequency_weights(num_points))

      DO jquad = 1, num_points - 1
         grid%frequency(jquad) = jquad*pi/(2.0_dp*num_points)
         grid%frequency_weights(jquad) = pi/(num_points*SIN(grid%frequency(jquad))**2)
      END DO
      grid%frequency(num_points) = pi/2.0_dp
      grid%frequency_weights(num_points) = &
         pi/(2.0_dp*num_points*SIN(grid%frequency(num_points))**2)

      CALL timestop(handle)

   END SUBROUTINE build_clenshaw_grid

! **************************************************************************************************
!> \brief Energy range [E_min_grid, E_max_grid] of the minimax grids of RPA, SOS-MP2 and GW from WF_CORRELATION.
!>        The grids have to be the same for all geometries of an optimisation or a trajectory, as forces
!>        and stress do not contain their derivative. At the first geometry, the range is E_min divided by
!>        MINIMAX_ENERGY_SAFETY_FACTOR to E_max multiplied by this factor, so that it covers E_min and E_max
!>        of later geometries as long as they change by less than this factor. The range is stored in the
!>        input as E_GAP and E_RANGE, which are written to the restart file. Later geometries and
!>        restarts use the stored range; E_RANGE is only increased / E_GAP only decreased if E_min or
!>        E_max of the present geometry lies outside of it.
!> \param input FORCE_EVAL section
!> \param E_min smallest energy difference between an empty and an occupied state of the present geometry
!> \param E_max largest energy difference between an empty and an occupied state of the present geometry
!> \param apply_safety_factor false for GW, which has no forces: range [E_min, E_max] of the first geometry
!> \param E_min_grid lower end of the energy range of the minimax grids
!> \param E_max_grid upper end of the energy range of the minimax grids
!> \param unit_nr output unit
! **************************************************************************************************
   SUBROUTINE minimax_energy_range_kept_in_input(input, E_min, E_max, apply_safety_factor, &
                                                 E_min_grid, E_max_grid, unit_nr)

      TYPE(section_vals_type), POINTER                   :: input
      REAL(KIND=dp), INTENT(IN)                          :: E_min, E_max
      LOGICAL, INTENT(IN)                                :: apply_safety_factor
      REAL(KIND=dp), INTENT(OUT)                         :: E_min_grid, E_max_grid
      INTEGER, INTENT(IN)                                :: unit_nr

      LOGICAL                                            :: first_geometry
      REAL(KIND=dp)                                      :: E_range, safety_factor

      safety_factor = 1.0_dp
      IF (apply_safety_factor) THEN
         CALL section_vals_val_get(input, "DFT%XC%WF_CORRELATION%MINIMAX_ENERGY_SAFETY_FACTOR", &
                                   r_val=safety_factor)
         IF (safety_factor < 1.0_dp) THEN
            CPABORT("WF_CORRELATION%MINIMAX_ENERGY_SAFETY_FACTOR must not be smaller than 1.0")
         END IF
      END IF
      IF (E_min <= 0.0_dp) THEN
         CALL cp_abort(__LOCATION__, &
                       "The energy gap between occupied and empty states is zero or negative, a minimax grid "// &
                       "cannot be built. Metals need RI_RS_RPA with SCF%SMEAR METHOD FERMI_DIRAC.")
      END IF

      CALL section_vals_val_get(input, "DFT%XC%WF_CORRELATION%E_GAP", r_val=E_min_grid)
      CALL section_vals_val_get(input, "DFT%XC%WF_CORRELATION%E_RANGE", r_val=E_range)
      E_max_grid = E_min_grid*E_range
      first_geometry = E_min_grid <= 0.0_dp .OR. E_range <= 1.0_dp

      IF (.NOT. first_geometry .AND. (E_min < E_min_grid .OR. E_max > E_max_grid)) THEN
         CALL cp_warn(__LOCATION__, &
                      "The energy differences between empty and occupied states of this geometry ("// &
                      TRIM(cp_to_string(E_min))//" to "//TRIM(cp_to_string(E_max))//" Hartree) lie outside the "// &
                      "energy range of the minimax grids ("//TRIM(cp_to_string(E_min_grid))//" to "// &
                      TRIM(cp_to_string(E_max_grid))//" Hartree). New minimax grids are built for a larger "// &
                      "range, so the energy is not continuous with the previous geometries. A larger "// &
                      "MINIMAX_ENERGY_SAFETY_FACTOR avoids this.")
      END IF
      IF (first_geometry .OR. E_min < E_min_grid) E_min_grid = E_min/safety_factor
      IF (first_geometry .OR. E_max > E_max_grid) E_max_grid = E_max*safety_factor

      CALL section_vals_val_set(input, "DFT%XC%WF_CORRELATION%E_GAP", r_val=E_min_grid)
      CALL section_vals_val_set(input, "DFT%XC%WF_CORRELATION%E_RANGE", r_val=E_max_grid/E_min_grid)

      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T2,A,T56,ES25.16)') 'Minimax grid: WF_CORRELATION%E_GAP (Hartree)', E_min_grid
         WRITE (unit_nr, '(T2,A,T56,ES25.16)') 'Minimax grid: WF_CORRELATION%E_RANGE', E_max_grid/E_min_grid
      END IF

   END SUBROUTINE minimax_energy_range_kept_in_input

! **************************************************************************************************
!> \brief Build a minimax time/frequency grid through the common backend boundary.
!> \param num_points Number of minimax points.
!> \param energy_min Lower end of the physical energy interval.
!> \param energy_max Upper end of the physical energy interval.
!> \param regularization Regularization used for the fitted transform weights.
!> \param num_points_per_magnitude Number of fitting points per decade.
!> \param grid Grid object to fill.
!> \param build_frequency Whether to construct the frequency components.
!> \param build_time Whether to construct the imaginary-time components.
!> \param build_transforms Whether to construct the complete time/frequency transform matrices.
!> \param build_sine Whether to construct the sine time-to-frequency matrix.
!> \param time_scaling Scaling applied to the imaginary-time abscissas.
!> \param time_weight_scaling Scaling applied to the imaginary-time weights.
!> \param max_fit_error Maximum fitting error across all requested transforms.
!> \param print_warning Whether the minimax coefficient routine prints warnings.
!> \param unit_nr Output unit used by an external backend.
!> \param prefer_external_backend Whether to try an available external backend first.
!> \param used_external_backend Whether the external backend supplied the grid.
!> \param rcond If present and > 0, relative SVD cutoff of the fitted transform weights, used
!>        instead of the regularization.
!> \param fit_energy_max If present, upper end of the fitting interval of the weights τ -> ω; the
!>        time and frequency points stay those of [energy_min, energy_max]
! **************************************************************************************************
   SUBROUTINE build_minimax_time_frequency_grid(num_points, energy_min, energy_max, regularization, &
                                                num_points_per_magnitude, grid, build_frequency, build_time, &
                                                build_transforms, build_sine, time_scaling, time_weight_scaling, &
                                                max_fit_error, print_warning, unit_nr, prefer_external_backend, &
                                                used_external_backend, rcond, fit_energy_max)

      INTEGER, INTENT(IN)                                :: num_points
      REAL(KIND=dp), INTENT(IN)                          :: energy_min, energy_max, regularization
      INTEGER, INTENT(IN)                                :: num_points_per_magnitude
      TYPE(time_frequency_grid_type), INTENT(OUT)        :: grid
      LOGICAL, INTENT(IN)                                :: build_frequency, build_time, &
                                                            build_transforms, build_sine
      REAL(KIND=dp), INTENT(IN)                          :: time_scaling, time_weight_scaling
      REAL(KIND=dp), INTENT(OUT)                         :: max_fit_error
      LOGICAL, INTENT(IN)                                :: print_warning
      INTEGER, INTENT(IN)                                :: unit_nr
      LOGICAL, INTENT(IN)                                :: prefer_external_backend
      LOGICAL, INTENT(OUT), OPTIONAL                     :: used_external_backend
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: rcond, fit_energy_max

      CHARACTER(LEN=*), PARAMETER :: routineN = 'build_minimax_time_frequency_grid'

      INTEGER                                            :: external_ierr, handle, ierr
      REAL(KIND=dp)                                      :: e_range, max_error, t_to_w_max
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: points_and_weights

      CALL timeset(routineN, handle)

      IF (PRESENT(used_external_backend)) used_external_backend = .FALSE.
      IF (prefer_external_backend) THEN
         CALL greenx_get_minimax_grid(unit_nr, num_points, energy_min, energy_max, regularization, &
                                      grid%imaginary_time, grid%time_weights_at_zero_frequency, &
                                      grid%frequency, grid%frequency_weights, &
                                      grid%cosine_time_to_frequency, &
                                      grid%cosine_frequency_to_time, &
                                      grid%sine_time_to_frequency, external_ierr)
         IF (external_ierr == 0) THEN
            max_fit_error = 0.0_dp
            IF (PRESENT(used_external_backend)) used_external_backend = .TRUE.
            CALL timestop(handle)
            RETURN
         END IF
         CALL time_frequency_grid_release(grid)
      END IF

      CPASSERT(num_points > 0)
      CPASSERT(energy_min > 0.0_dp)
      CPASSERT(energy_max >= energy_min)
      CPASSERT(time_scaling > 0.0_dp)
      CPASSERT(time_weight_scaling > 0.0_dp)
      CPASSERT(.NOT. build_transforms .OR. (build_frequency .AND. build_time))
      CPASSERT(.NOT. build_sine .OR. build_transforms)
      max_error = 0.0_dp

      t_to_w_max = energy_max
      IF (PRESENT(fit_energy_max)) t_to_w_max = fit_energy_max
      CPASSERT(t_to_w_max >= energy_max)

      e_range = energy_max/energy_min
      ALLOCATE (points_and_weights(2*num_points))

      IF (build_frequency) THEN
         IF (num_points <= 20) THEN
            CALL get_rpa_minimax_coeff(num_points, e_range, points_and_weights, ierr, print_warning)
         ELSE
            CALL get_rpa_minimax_coeff_larger_grid(num_points, e_range, points_and_weights)
         END IF

         ALLOCATE (grid%frequency(num_points))
         ALLOCATE (grid%frequency_weights(num_points))
         grid%frequency(:) = points_and_weights(1:num_points)*energy_min
         grid%frequency_weights(:) = points_and_weights(num_points + 1:)*energy_min
         IF (num_points > 20) grid%frequency_weights(:) = grid%frequency_weights(:)*4.0_dp
      END IF

      IF (build_time) THEN
         IF (num_points <= 20) THEN
            CALL get_exp_minimax_coeff(num_points, e_range, points_and_weights)
         ELSE
            CALL get_exp_minimax_coeff_gw(num_points, e_range, points_and_weights)
         END IF

         ALLOCATE (grid%imaginary_time(num_points))
         ALLOCATE (grid%time_weights_at_zero_frequency(num_points))
         grid%imaginary_time(:) = points_and_weights(1:num_points)/time_scaling/energy_min
         grid%time_weights_at_zero_frequency(:) = points_and_weights(num_points + 1:)/time_weight_scaling/energy_min

         IF (build_transforms) THEN
            ALLOCATE (grid%cosine_time_to_frequency(num_points, num_points))
            CALL fit_l_sq_weights(cosine_time_to_frequency, num_points, grid%imaginary_time, &
                                  grid%cosine_time_to_frequency, grid%frequency, energy_min, t_to_w_max, &
                                  max_error, num_points_per_magnitude, regularization, rcond)

            ALLOCATE (grid%cosine_frequency_to_time(num_points, num_points))
            CALL fit_l_sq_weights(cosine_frequency_to_time, num_points, grid%imaginary_time, &
                                  grid%cosine_frequency_to_time, grid%frequency, energy_min, energy_max, &
                                  max_error, num_points_per_magnitude, regularization, rcond)

            IF (build_sine) THEN
               ALLOCATE (grid%sine_time_to_frequency(num_points, num_points))
               CALL fit_l_sq_weights(sine_time_to_frequency, num_points, grid%imaginary_time, &
                                     grid%sine_time_to_frequency, grid%frequency, energy_min, t_to_w_max, &
                                     max_error, num_points_per_magnitude, regularization, rcond)
            END IF
         END IF
      END IF

      max_fit_error = max_error

      CALL timestop(handle)

   END SUBROUTINE build_minimax_time_frequency_grid

! **************************************************************************************************
!> \brief Minimax time and frequency grid of the RPA grand potential at the electronic temperature
!>        k_B T, computed with the minimax optimisation of Phys. Rev. B 101, 205145 (2020) and tabulated in
!>        minimax_rpa_finite_temperature.F. With x = |ε_m - ε_n|/k_BT, a pair (n,m) contributes
!>        A u_t(x) to χ(τ = t/k_BT) and A ũ_y(x)/k_BT to χ(iω = i k_BT y), A = 2|f_n - f_m|/tanh(x/2), where
!>        u_t(x) = cosh[x(1/2-t)]/(2 cosh(x/2)) and ũ_y(x) = x tanh(x/2)/(x²+y²). The tables hold, for x_max,
!>        the times t_k ∈ (0,1/2), frequencies y_j and weights λ_j of the minimax approximation on [0, x_max]
!>        of the Matsubara sum over the frequencies 2πm k_BT. In CP2K units τ_k = t_k/k_BT and ω_j = k_BT y_j;
!>        the frequency weights 4π k_BT λ_j turn the T = 0 energy sum Σ_j w_j Tr[ln(1-vχ)+vχ]/(8π) of
!>        compute_W0 into Ω_c = (k_BT/2) Σ_j λ_j Tr[ln(1-vχ)+vχ]. The cosine transform is the least-squares
!>        fit ũ_{y_j}(x) = Σ_k g_jk u_{t_k}(x) on [0, x_max], cosine_time_to_frequency(j,k) = g_jk/k_BT.
!> \param num_points number of time and frequency points, one of 5, 6, 8, 10, ..., 32
!> \param kT k_B T
!> \param energy_span largest minus smallest orbital energy of all bands and k points
!> \param grid grid object to fill
!> \param x_max_table x_max of the selected table grid, the smallest tabulated x_max >= energy_span/k_BT
!> \param table_errors maximum minimax errors of the time and of the frequency grid on [0, x_max]
!> \param max_fit_error maximum error of the fitted cosine transform on [0, x_max]
! **************************************************************************************************
   SUBROUTINE build_finite_temperature_minimax_grid(num_points, kT, energy_span, grid, x_max_table, &
                                                    table_errors, max_fit_error)

      INTEGER, INTENT(IN)                                :: num_points
      REAL(KIND=dp), INTENT(IN)                          :: kT, energy_span
      TYPE(time_frequency_grid_type), INTENT(OUT)        :: grid
      REAL(KIND=dp), INTENT(OUT)                         :: x_max_table, table_errors(2), &
                                                            max_fit_error

      CHARACTER(LEN=*), PARAMETER :: routineN = 'build_finite_temperature_minimax_grid'
      INTEGER, PARAMETER                                 :: n_nodes = 3001

      INTEGER                                            :: handle, i, info, n, n_iwork, rank
      INTEGER, ALLOCATABLE                               :: iwork(:)
      REAL(KIND=dp)                                      :: x_needed
      REAL(KIND=dp), ALLOCATABLE :: basis_copy(:, :), fitted(:, :), frequency_basis(:, :), &
         lambda(:), singular_values(:), t(:), time_basis(:, :), work(:), x(:), y(:)

      CALL timeset(routineN, handle)

      CPASSERT(kT > 0.0_dp .AND. energy_span > 0.0_dp)
      x_needed = energy_span/kT
      ALLOCATE (t(num_points), y(num_points), lambda(num_points))
      CALL get_rpa_minimax_coeff_finite_temperature(num_points, x_needed, x_max_table, t, y, lambda, table_errors)
      IF (x_max_table == 0.0_dp) THEN
         CALL cp_abort(__LOCATION__, "The electronic temperature is too low for the finite-temperature "// &
                       "minimax grids: (largest - smallest orbital energy)/(k_B T) = "// &
                       TRIM(ADJUSTL(cp_to_string(x_needed)))//" exceeds the largest tabulated x_max = 1E+07")
      END IF

      ALLOCATE (grid%imaginary_time(num_points), grid%frequency(num_points), grid%frequency_weights(num_points))
      grid%imaginary_time(:) = t/kT
      grid%frequency(:) = kT*y
      grid%frequency_weights(:) = 4.0_dp*pi*kT*lambda

      ALLOCATE (x(n_nodes), time_basis(n_nodes, num_points), frequency_basis(n_nodes, num_points))
      x(1) = 0.0_dp
      DO i = 2, n_nodes
         x(i) = 1.0E-4_dp*(x_max_table/1.0E-4_dp)**(REAL(i - 2, dp)/REAL(n_nodes - 2, dp))
      END DO
      DO n = 1, num_points
         time_basis(:, n) = 0.5_dp*(EXP(-x*t(n)) + EXP(-x*(1.0_dp - t(n))))/(1.0_dp + EXP(-x))
         frequency_basis(2:, n) = x(2:)*TANH(0.5_dp*x(2:))/(x(2:)**2 + y(n)**2)
         frequency_basis(1, n) = MERGE(0.5_dp, 0.0_dp, y(n) == 0.0_dp)
      END DO
      ! least squares by SVD: g(k,j) = fitted(k,j), singular values below n_nodes ε_mach s_max discarded
      ALLOCATE (fitted, SOURCE=frequency_basis)
      ALLOCATE (basis_copy, SOURCE=time_basis)
      ALLOCATE (singular_values(num_points), work(1), iwork(1))
      CALL DGELSD(n_nodes, num_points, num_points, basis_copy, n_nodes, fitted, n_nodes, singular_values, &
                  REAL(n_nodes, dp)*EPSILON(1.0_dp), rank, work, -1, iwork, info)
      CPASSERT(info == 0)
      n = INT(work(1))
      n_iwork = MAX(1, iwork(1))
      DEALLOCATE (work, iwork)
      ALLOCATE (work(n), iwork(n_iwork))
      CALL DGELSD(n_nodes, num_points, num_points, basis_copy, n_nodes, fitted, n_nodes, singular_values, &
                  REAL(n_nodes, dp)*EPSILON(1.0_dp), rank, work, n, iwork, info)
      CPASSERT(info == 0)
      ALLOCATE (grid%cosine_time_to_frequency(num_points, num_points))
      grid%cosine_time_to_frequency(:, :) = TRANSPOSE(fitted(1:num_points, :))/kT
      max_fit_error = MAXVAL(ABS(MATMUL(time_basis, fitted(1:num_points, :)) - frequency_basis))
      DEALLOCATE (basis_copy, fitted, frequency_basis, iwork, lambda, singular_values, t, time_basis, work, x, y)

      CALL timestop(handle)

   END SUBROUTINE build_finite_temperature_minimax_grid

! **************************************************************************************************
!> \brief Calculate a complete least-squares time/frequency transform matrix.
!> \param transform_kind Type of transform to fit.
!> \param num_integ_points Number of integration points.
!> \param tau_tj Imaginary-time integration points.
!> \param weights Complete transform coefficients, including cosine/sine factors.
!>        Rows index output grid points, columns index input grid points.
!> \param omega_tj Frequency integration points.
!> \param E_min Lower end of the fitting interval.
!> \param E_max Upper end of the fitting interval.
!> \param max_error Maximum fitting error.
!> \param num_points_per_magnitude Number of fitting points per decade.
!> \param regularization Regularization parameter for the pseudoinverse.
!> \param rcond If present and > 0, singular values below rcond times the largest one are discarded
!>        (truncated SVD) instead of applying the regularization.
! **************************************************************************************************
   SUBROUTINE fit_l_sq_weights(transform_kind, num_integ_points, tau_tj, weights, omega_tj, E_min, E_max, &
                               max_error, num_points_per_magnitude, regularization, rcond)

      INTEGER, INTENT(IN)                                :: transform_kind, num_integ_points
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: tau_tj
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: weights
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: omega_tj
      REAL(KIND=dp), INTENT(IN)                          :: E_min, E_max
      REAL(KIND=dp), INTENT(OUT)                         :: max_error
      INTEGER, INTENT(IN)                                :: num_points_per_magnitude
      REAL(KIND=dp), INTENT(IN)                          :: regularization
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: rcond

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'fit_l_sq_weights'

      INTEGER                                            :: handle, iii, info, jjj, jquad, lwork, &
                                                            num_x_nodes
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: iwork
      LOGICAL                                            :: sine_transform, time_to_frequency
      REAL(KIND=dp)                                      :: func_val, max_error_tmp, multiplicator, &
                                                            my_rcond, omega, s_cut, tau, x_value
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: sing_values, vec_UTy, weight_work, work, &
                                                            x_values, y_values
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: mat_A, mat_SinvVSinvSigma, &
                                                            mat_SinvVSinvT, mat_U

      CALL timeset(routineN, handle)

      CPASSERT(transform_kind >= cosine_time_to_frequency)
      CPASSERT(transform_kind <= cosine_frequency_to_time)
      CPASSERT(SIZE(tau_tj) == num_integ_points)
      CPASSERT(SIZE(omega_tj) == num_integ_points)
      CPASSERT(SIZE(weights, 1) == num_integ_points)
      CPASSERT(SIZE(weights, 2) == num_integ_points)

      time_to_frequency = transform_kind /= cosine_frequency_to_time
      sine_transform = transform_kind == sine_time_to_frequency

      my_rcond = 0.0_dp
      IF (PRESENT(rcond)) my_rcond = rcond

      ! take num_points_per_magnitude points per 10-interval
      num_x_nodes = (INT(LOG10(E_max/E_min)) + 1)*num_points_per_magnitude

      ! take at least as many x points as integration points to have clear
      ! input for the singular value decomposition
      num_x_nodes = MAX(num_x_nodes, num_integ_points)

      ALLOCATE (x_values(num_x_nodes), y_values(num_x_nodes), mat_A(num_x_nodes, num_integ_points), &
                weight_work(num_integ_points), sing_values(num_integ_points), mat_U(num_x_nodes, num_x_nodes), &
                mat_SinvVSinvT(num_x_nodes, num_integ_points), work(8*num_integ_points*num_integ_points + &
                                                                  12*num_integ_points + 2*num_x_nodes), iwork(8*num_integ_points), &
                mat_SinvVSinvSigma(num_integ_points, num_x_nodes), vec_UTy(num_x_nodes))
      mat_SinvVSinvSigma = 0.0_dp

      ! double the value nessary for 'A' to achieve good performance
      lwork = SIZE(work)

      multiplicator = (E_max/E_min)**(1.0_dp/(REAL(num_x_nodes, KIND=dp) - 1.0_dp))
      DO iii = 1, num_x_nodes
         x_values(iii) = E_min*multiplicator**(iii - 1)
      END DO

      max_error = 0.0_dp

      DO jquad = 1, num_integ_points

         IF (time_to_frequency) THEN
            omega = omega_tj(jquad)

            IF (sine_transform) THEN
               ! y=2*omega/(x^2+omega^2)
               DO iii = 1, num_x_nodes
                  y_values(iii) = 2.0_dp*omega/(x_values(iii)**2 + omega**2)
               END DO
            ELSE
               ! y=2*x/(x^2+omega^2)
               DO iii = 1, num_x_nodes
                  y_values(iii) = 2.0_dp*x_values(iii)/(x_values(iii)**2 + omega**2)
               END DO
            END IF

            DO jjj = 1, num_integ_points
               DO iii = 1, num_x_nodes
                  IF (sine_transform) THEN
                     mat_A(iii, jjj) = SIN(omega*tau_tj(jjj))*EXP(-x_values(iii)*tau_tj(jjj))
                  ELSE
                     mat_A(iii, jjj) = COS(omega*tau_tj(jjj))*EXP(-x_values(iii)*tau_tj(jjj))
                  END IF
               END DO
            END DO
         ELSE
            tau = tau_tj(jquad)

            ! y=exp(-x*|tau|)
            DO iii = 1, num_x_nodes
               y_values(iii) = EXP(-x_values(iii)*tau)
            END DO

            DO jjj = 1, num_integ_points
               omega = omega_tj(jjj)
               DO iii = 1, num_x_nodes
                  x_value = x_values(iii)
                  mat_A(iii, jjj) = COS(tau*omega)*2.0_dp*x_value/(x_value**2 + omega**2)
               END DO
            END DO
         END IF

         ! Singular value decomposition of mat_A
         CALL DGESDD('A', num_x_nodes, num_integ_points, mat_A, num_x_nodes, sing_values, mat_U, num_x_nodes, &
                     mat_SinvVSinvT, num_x_nodes, work, lwork, iwork, info)
         CPASSERT(info == 0)

         ! integration weights = V Sigma U^T y; with rcond > 0, singular values below
         ! rcond*s_max are discarded (truncated SVD) instead of the Tikhonov regularization
         IF (my_rcond > 0.0_dp) THEN
            s_cut = my_rcond*sing_values(1)
            DO jjj = 1, num_integ_points
               DO iii = 1, num_integ_points
                  IF (sing_values(jjj) > s_cut) THEN
                     mat_SinvVSinvSigma(iii, jjj) = mat_SinvVSinvT(jjj, iii)/sing_values(jjj)
                  ELSE
                     mat_SinvVSinvSigma(iii, jjj) = 0.0_dp
                  END IF
               END DO
            END DO
         ELSE
            DO jjj = 1, num_integ_points
               DO iii = 1, num_integ_points
                  mat_SinvVSinvSigma(iii, jjj) = mat_SinvVSinvT(jjj, iii)*sing_values(jjj) &
                                                 /(regularization**2 + sing_values(jjj)**2)
               END DO
            END DO
         END IF

         CALL DGEMM('T', 'N', num_x_nodes, 1, num_x_nodes, 1.0_dp, mat_U, num_x_nodes, y_values, num_x_nodes, &
                    0.0_dp, vec_UTy, num_x_nodes)
         CALL DGEMM('N', 'N', num_integ_points, 1, num_x_nodes, 1.0_dp, mat_SinvVSinvSigma, num_integ_points, &
                    vec_UTy, num_x_nodes, 0.0_dp, weight_work, num_integ_points)

         IF (sine_transform) THEN
            weights(jquad, :) = weight_work(:)*SIN(omega*tau_tj(:))
         ELSE IF (time_to_frequency) THEN
            weights(jquad, :) = weight_work(:)*COS(omega*tau_tj(:))
         ELSE
            weights(jquad, :) = weight_work(:)*COS(tau*omega_tj(:))
         END IF

         max_error_tmp = 0.0_dp
         DO iii = 1, num_x_nodes
            func_val = 0.0_dp
            IF (time_to_frequency) THEN
               DO jjj = 1, num_integ_points
                  func_val = func_val + weights(jquad, jjj)*EXP(-x_values(iii)*tau_tj(jjj))
               END DO
            ELSE
               DO jjj = 1, num_integ_points
                  omega = omega_tj(jjj)
                  func_val = func_val + weights(jquad, jjj)*2.0_dp*x_values(iii) &
                             /(x_values(iii)**2 + omega**2)
               END DO
            END IF
            max_error_tmp = MAX(max_error_tmp, ABS(y_values(iii) - func_val))
         END DO
         max_error = MAX(max_error, max_error_tmp)

      END DO

      CALL timestop(handle)

   END SUBROUTINE fit_l_sq_weights

! **************************************************************************************************
!> \brief test the singular value decomposition for the computation of integration weights for the
!>         Fourier transform between time and frequency grid in cubic-scaling RPA
!> \param nR ...
!> \param iw ...
! **************************************************************************************************
   SUBROUTINE test_least_square_ft(nR, iw)
      INTEGER, INTENT(IN)                                :: nR, iw

      REAL(KIND=dp), PARAMETER                           :: Rc_max = 1.0E+07_dp

      INTEGER                                            :: ierr, iR, num_integ_points
      REAL(KIND=dp)                                      :: max_error, multiplicator, Rc
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: tau_tj, tj, x_tw
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: weights_cos_tf_t_to_w

      multiplicator = Rc_max**(1.0_dp/(REAL(nR, KIND=dp) - 1.0_dp))

      DO num_integ_points = 1, 20

         ALLOCATE (x_tw(2*num_integ_points))
         x_tw = 0.0_dp
         ALLOCATE (tau_tj(num_integ_points))
         tau_tj = 0.0_dp
         ALLOCATE (weights_cos_tf_t_to_w(num_integ_points, num_integ_points))
         weights_cos_tf_t_to_w = 0.0_dp
         ALLOCATE (tj(num_integ_points))
         tj = 0.0_dp

         DO iR = 0, nR - 1

            Rc = 2.0_dp*multiplicator**iR

            ierr = 0
            CALL get_rpa_minimax_coeff(num_integ_points, Rc, x_tw, ierr, print_warning=.FALSE.)

            tj(:) = x_tw(1:num_integ_points)

            x_tw = 0.0_dp

            CALL get_exp_minimax_coeff(num_integ_points, Rc, x_tw)

            tau_tj(:) = x_tw(1:num_integ_points)/2.0_dp

            CALL fit_l_sq_weights(cosine_time_to_frequency, num_integ_points, tau_tj, &
                                  weights_cos_tf_t_to_w, tj, 1.0_dp, Rc, max_error, 200, 0.0_dp)

            IF (iw > 0) THEN
               WRITE (iw, '(T2, I3, F12.1, ES12.3)') num_integ_points, Rc, max_error
            END IF

         END DO

         DEALLOCATE (x_tw, tau_tj, weights_cos_tf_t_to_w, tj)

      END DO

   END SUBROUTINE test_least_square_ft

END MODULE time_frequency_grids
