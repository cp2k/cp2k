!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Peak-weighted G0W0 and evGW0 with EXACT_RPA_DIAG: the energy of an orbital is the mean
!>        E = ∫ω A(ω)^γ dω / ∫A(ω)^γ dω of its spectral function. The RPA modes (W0) are computed once
!>        from the SCF energies; only the orbital energies in G change between the cycles.
!> \par History
!>      12.2026 created
! **************************************************************************************************
MODULE rpa_gw_peak_weighted
   USE cp_files,                        ONLY: close_file,&
                                              open_file
   USE cp_fm_types,                     ONLY: cp_fm_type
   USE input_constants,                 ONLY: soc_none
   USE kinds,                           ONLY: dp
   USE mathconstants,                   ONLY: pi
   USE message_passing,                 ONLY: mp_para_env_type
   USE mp2_types,                       ONLY: mp2_type,&
                                              ri_g0w0_type
   USE physcon,                         ONLY: evolt
   USE rpa_gw,                          ONLY: &
        contract_exact_rpa_orbital, evaluate_exact_rpa, exact_rpa_modes_type, &
        exact_rpa_orbital_spectrum, prepare_exact_rpa_modes, release_exact_rpa_modes, &
        setup_gw_dos, shift_unshifted_levels, write_gw_dos, write_gw_level_self_energy
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'rpa_gw_peak_weighted'

   ! largest number of grid intervals on either side of the grid center
   INTEGER, PARAMETER, PRIVATE :: max_half_grid = 100000000

   PUBLIC :: check_peak_weighted_gw, compute_peak_weighted_gw

CONTAINS

! **************************************************************************************************
!> \brief Input checks of peak-weighted GW, called before the integrals are computed. The check
!>        that all occupied orbitals are corrected is made in rpa_main, where their number is known.
!> \param mp2_env Settings of the correlation method.
!> \param nspins Number of spin channels of the SCF reference.
!> \param perd Periodicity of the simulation cell in each direction.
! **************************************************************************************************
   SUBROUTINE check_peak_weighted_gw(mp2_env, nspins, perd)
      TYPE(mp2_type), INTENT(IN)                         :: mp2_env
      INTEGER, INTENT(IN)                                :: nspins
      INTEGER, DIMENSION(3), INTENT(IN)                  :: perd

      ASSOCIATE (gw => mp2_env%ri_g0w0, pw => mp2_env%ri_g0w0%peak_weighted)
         IF (.NOT. gw%exact_rpa_diag%enabled) CPABORT("PEAK_WEIGHTED_GW requires EXACT_RPA_DIAG")
         IF (nspins /= 1) CPABORT("PEAK_WEIGHTED_GW requires a closed-shell calculation")
         IF (ANY(perd /= 0)) THEN
            CPABORT("PEAK_WEIGHTED_GW requires a non-periodic cell (CELL/PERIODIC NONE)")
         END IF
         IF (mp2_env%do_im_time) CPABORT("PEAK_WEIGHTED_GW is not available with LOW_SCALING")
         IF (gw%do_kpoints_Sigma) THEN
            CPABORT("PEAK_WEIGHTED_GW is not available with KPOINTS_SELF_ENERGY or KPOINT_SET")
         END IF
         IF (gw%do_periodic) CPABORT("PEAK_WEIGHTED_GW is not available with PERIODIC_CORRECTION")
         IF (gw%do_static_cohsex) CPABORT("PEAK_WEIGHTED_GW is not available with COHSEX")
         IF (gw%do_hedin_shift) CPABORT("PEAK_WEIGHTED_GW is not available with HEDIN_SHIFT")
         IF (gw%soc_type /= soc_none) CPABORT("PEAK_WEIGHTED_GW with SOC is not implemented")
         IF (gw%do_ic_model .OR. gw%ic_corr_list(1)%array(1) > 0.0_dp) THEN
            CPABORT("PEAK_WEIGHTED_GW with image charge corrections is not implemented")
         END IF
         ! W0 is fixed: the cycles are those of SC_GW0_ITER
         IF (gw%iter_evGW /= 1) CPABORT("PEAK_WEIGHTED_GW requires EV_GW_ITER 1")
         IF (gw%iter_sc_GW0 < 1) CPABORT("PEAK_WEIGHTED_GW requires SC_GW0_ITER of at least 1")
         IF (.NOT. gw%exact_rpa_diag%broadening_eta > 0.0_dp) THEN
            CPABORT("BROADENING_ETA must be positive")
         END IF
         ! for an exponent of 1 or less the integral of ω A(ω)^γ does not converge absolutely
         IF (.NOT. pw%exponent > 1.0_dp) THEN
            CPABORT("PEAK_WEIGHTED_GW: EXPONENT must be larger than 1")
         END IF
         IF (.NOT. pw%energy_step > 0.0_dp) THEN
            CPABORT("PEAK_WEIGHTED_GW: ENERGY_STEP must be positive")
         END IF
         IF (.NOT. pw%energy_window > 0.0_dp) THEN
            CPABORT("PEAK_WEIGHTED_GW: ENERGY_WINDOW must be positive")
         END IF
         IF (.NOT. 0.5_dp*pw%energy_window/pw%energy_step <= REAL(max_half_grid, KIND=dp)) THEN
            CPABORT("PEAK_WEIGHTED_GW: too many grid points, increase ENERGY_STEP")
         END IF
         ! The grids move with the orbital energies. A step that does not resolve the broadening makes
         ! the trapezoidal means depend on the position of the grid points relative to the peaks.
         IF (pw%energy_step > 0.5_dp*gw%exact_rpa_diag%broadening_eta) THEN
            CALL cp_warn(__LOCATION__, "PEAK_WEIGHTED_GW: ENERGY_STEP is larger than half of "// &
                         "EXACT_RPA_DIAG/BROADENING_ETA. The spectral means then depend on the position "// &
                         "of the frequency grids and the cycles may not converge.")
         END IF
      END ASSOCIATE

   END SUBROUTINE check_peak_weighted_gw

! **************************************************************************************************
!> \brief Peak-weighted G0W0 (one cycle) or evGW0: in every cycle the spectral means of all corrected
!>        orbitals are computed with the same energies in G and then replace them together. W0, the
!>        bare term of the Dyson equation and the occupations are those of the SCF reference.
!> \param fm_S RI factors B_P,ia for occupied-virtual transitions.
!> \param fm_S_gw RI factors B_P,nm for GW orbital pairs.
!> \param eigenval_scf SCF orbital energies in atomic units.
!> \param eigenval Orbital energies in G in atomic units: SCF energies on entry, energies after the
!>        last cycle on exit.
!> \param eigenval_last Orbital energies in G of the last cycle.
!> \param homo Number of occupied orbitals, all of them corrected.
!> \param gw_corr_lev_virt Number of corrected virtual orbitals.
!> \param gw GW settings and static exchange correction.
!> \param para_env Parallel environment for distributed matrices and reductions.
!> \param unit_nr Main output unit; nonpositive values disable text output.
! **************************************************************************************************
   SUBROUTINE compute_peak_weighted_gw(fm_S, fm_S_gw, eigenval_scf, eigenval, eigenval_last, homo, &
                                       gw_corr_lev_virt, gw, para_env, unit_nr)
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_S, fm_S_gw
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: eigenval_scf
      REAL(KIND=dp), DIMENSION(:), INTENT(INOUT)         :: eigenval, eigenval_last
      INTEGER, INTENT(IN)                                :: homo, gw_corr_lev_virt
      TYPE(ri_g0w0_type), INTENT(IN)                     :: gw
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(IN)                                :: unit_nr

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_peak_weighted_gw'

      INTEGER                                            :: gw_cycle, handle, n_corr
      LOGICAL                                            :: converged
      REAL(KIND=dp)                                      :: max_update
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: one_shot_energies, &
                                                            peak_weighted_energies, spectral
      TYPE(exact_rpa_modes_type)                         :: modes

      CALL timeset(routineN, handle)

      n_corr = homo + gw_corr_lev_virt
      converged = .FALSE.
      max_update = 0.0_dp
      ALLOCATE (peak_weighted_energies(n_corr), one_shot_energies(n_corr))
      CALL setup_gw_dos(gw, spectral)
      ! W0: the RPA modes are built once from the SCF energies and reused in every cycle
      CALL prepare_exact_rpa_modes(fm_S, eigenval_scf, homo, gw, para_env, modes)
      DO gw_cycle = 1, gw%iter_sc_GW0
         IF (ALLOCATED(spectral)) spectral(:) = 0.0_dp
         ! all means of a cycle are evaluated with the incoming energies in G, which are also the
         ! centers of the frequency grids
         CALL compute_exact_rpa_peak_weighted(fm_S_gw, modes, eigenval_scf, eigenval, homo, gw, para_env, &
                                              unit_nr, gw_cycle, peak_weighted_energies, spectral)
         CALL print_and_update_peak_weighted(peak_weighted_energies, one_shot_energies, eigenval, &
                                             eigenval_last, eigenval_scf, gw_corr_lev_virt, homo, gw, &
                                             unit_nr, gw_cycle, converged, max_update)
         ! as in conventional evGW0, the virtual orbitals without correction follow the mean change of
         ! the corrected ones
         CALL shift_unshifted_levels(eigenval, eigenval_last, homo, gw_corr_lev_virt, homo, SIZE(eigenval))
         CALL write_gw_dos(gw, spectral)
         IF (converged) EXIT
      END DO
      CALL release_exact_rpa_modes(modes)

      ! a single cycle is the one-shot calculation: there is nothing to converge
      IF (.NOT. converged .AND. gw%iter_sc_GW0 > 1) THEN
         IF (unit_nr > 0) THEN
            WRITE (unit_nr, '(T3,A,I4,A)') 'Peak-weighted evGW0 NOT converged after', gw%iter_sc_GW0, ' cycles'
            WRITE (unit_nr, '(T3,A,T69,ES12.5)') 'Largest absolute update in the last cycle (eV):', &
               max_update*evolt
            WRITE (unit_nr, '(T3,A,T69,ES12.5)') 'It is not below EPS_ITER (eV):', gw%eps_iter*evolt
         END IF
         CPWARN("Peak-weighted evGW0 not converged: the last update is not below EPS_ITER")
      END IF

      CALL timestop(handle)

   END SUBROUTINE compute_peak_weighted_gw

! **************************************************************************************************
!> \brief Number of grid intervals on either side of the grid center: half of the requested window,
!>        rounded up to a multiple of the step. The factor below 1 keeps a window that is a multiple of
!>        the step up to the roundoff of the unit conversion from getting an additional interval.
!> \param energy_step Spacing of the frequency grid.
!> \param energy_window Requested full width of the frequency grid.
!> \return Number of grid intervals between the center and either end of the frequency grid.
! **************************************************************************************************
   PURE FUNCTION peak_weighted_half_grid(energy_step, energy_window) RESULT(nhalf)
      REAL(KIND=dp), INTENT(IN)                          :: energy_step, energy_window
      INTEGER                                            :: nhalf

      nhalf = CEILING(0.5_dp*energy_window/energy_step*(1.0_dp - 10.0_dp*EPSILON(1.0_dp)))

   END FUNCTION peak_weighted_half_grid

! **************************************************************************************************
!> \brief Equidistant frequency grid center - nhalf*step, ..., center, ..., center + nhalf*step.
!> \param center Grid center; it is grid point nhalf + 1.
!> \param energy_step Spacing of the frequency grid.
!> \param nhalf Number of grid intervals between the center and either end of the frequency grid.
!> \param omega Grid points; 2*nhalf + 1 of them.
! **************************************************************************************************
   PURE SUBROUTINE peak_weighted_grid(center, energy_step, nhalf, omega)
      REAL(KIND=dp), INTENT(IN)                          :: center, energy_step
      INTEGER, INTENT(IN)                                :: nhalf
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: omega

      INTEGER                                            :: iw

      omega(:) = [(center + REAL(iw - nhalf - 1, KIND=dp)*energy_step, iw=1, 2*nhalf + 1)]

   END SUBROUTINE peak_weighted_grid

! **************************************************************************************************
!> \brief Spectral mean E = ∫ω A(ω)^γ dω / ∫A(ω)^γ dω by the trapezoidal rule on an equidistant grid,
!>        A(ω) = Γ/π/((ω-ε-Δ_x-Re Σ(ω))²+Γ²) with Γ = η - Im Σ(ω) for a retarded self-energy Σ.
!>        The mean is a finite-window quantity: it depends on the grid center and on the width of
!>        the grid until both integrals have converged.
!> \param omega Equidistant frequency grid.
!> \param center Reference frequency of the mean, a number close to the grid center; the mean is
!>        accumulated relative to it.
!> \param scf_energy SCF orbital energy ε of the bare term of the Dyson equation.
!> \param sigma_x_minus_vxc Static exchange correction Δ_x of the bare term.
!> \param sigma Retarded correlation self-energy on the grid.
!> \param eta Broadening η of the Green function.
!> \param exponent Exponent γ.
!> \param e_mean Spectral mean.
!> \param valid Whether the weight integral is positive and the mean is finite. The caller decides
!>        what an invalid mean means; no fallback value is substituted here.
! **************************************************************************************************
   PURE SUBROUTINE peak_weighted_mean(omega, center, scf_energy, sigma_x_minus_vxc, sigma, &
                                      eta, exponent, e_mean, valid)
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: omega
      REAL(KIND=dp), INTENT(IN)                          :: center, scf_energy, sigma_x_minus_vxc
      COMPLEX(KIND=dp), DIMENSION(:), INTENT(IN)         :: sigma
      REAL(KIND=dp), INTENT(IN)                          :: eta, exponent
      REAL(KIND=dp), INTENT(OUT)                         :: e_mean
      LOGICAL, INTENT(OUT)                               :: valid

      INTEGER                                            :: iw, nfreq
      REAL(KIND=dp)                                      :: denominator, gamma, numerator, weight
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: spectral

      nfreq = SIZE(omega)
      ALLOCATE (spectral(nfreq))
      DO iw = 1, nfreq
         gamma = eta - AIMAG(sigma(iw))
         spectral(iw) = gamma/((omega(iw) - scf_energy - sigma_x_minus_vxc - REAL(sigma(iw), dp))**2 + gamma**2)/pi
      END DO
      ! the common factor 1/MAXVAL cancels in the mean and keeps A^γ in range for any exponent
      spectral(:) = spectral(:)/MAXVAL(spectral)
      numerator = 0.0_dp
      denominator = 0.0_dp
      DO iw = 1, nfreq
         weight = spectral(iw)**exponent
         IF (iw == 1 .OR. iw == nfreq) weight = 0.5_dp*weight
         numerator = numerator + weight*(omega(iw) - center)
         denominator = denominator + weight
      END DO
      e_mean = center
      IF (denominator > 0.0_dp) e_mean = center + numerator/denominator
      ! every comparison with NaN is false
      valid = (denominator > 0.0_dp .AND. ABS(e_mean) <= HUGE(e_mean))
      DEALLOCATE (spectral)

   END SUBROUTINE peak_weighted_mean

! **************************************************************************************************
!> \brief One cycle of peak-weighted evGW0: spectral means of all corrected orbitals from fixed RPA modes.
!> \param fm_S_gw RI factors B_P,nm for GW orbital pairs.
!> \param modes RPA modes of the SCF reference (W0); only the one-orbital workspaces are overwritten.
!> \param eigenval_scf SCF orbital energies in atomic units: bare Dyson term of every orbital.
!> \param eigenval_g Orbital energies in G of this cycle in atomic units; the same for all orbitals.
!>        The frequency grid of an orbital is centered on its own entry.
!> \param homo Number of occupied orbitals.
!> \param gw GW settings and static exchange correction.
!> \param para_env Parallel environment for distributed matrices and reductions.
!> \param unit_nr Main output unit; nonpositive values disable text output.
!> \param gw_cycle Index of the evGW0 cycle.
!> \param peak_weighted_energies Spectral means of the corrected orbitals in atomic units, by orbital
!>        index.
!> \param spectral Summed orbital spectral function on the GW_DOS grid.
! **************************************************************************************************
   SUBROUTINE compute_exact_rpa_peak_weighted(fm_S_gw, modes, eigenval_scf, eigenval_g, homo, gw, para_env, &
                                              unit_nr, gw_cycle, peak_weighted_energies, spectral)
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_S_gw
      TYPE(exact_rpa_modes_type), INTENT(INOUT)          :: modes
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: eigenval_scf, eigenval_g
      INTEGER, INTENT(IN)                                :: homo
      TYPE(ri_g0w0_type), INTENT(IN)                     :: gw
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(IN)                                :: unit_nr, gw_cycle
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: peak_weighted_energies
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(INOUT)                                   :: spectral

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_exact_rpa_peak_weighted'

      INTEGER                                            :: handle, ilevel, nhalf

      CALL timeset(routineN, handle)

      nhalf = peak_weighted_half_grid(gw%peak_weighted%energy_step, gw%peak_weighted%energy_window)
      IF (unit_nr > 0 .AND. gw_cycle == 1) THEN
         WRITE (unit_nr, '(T3,A)') 'GW| Self-energy method: EXACT_RPA_DIAG'
         WRITE (unit_nr, '(T3,A,T74,I7)') 'GW| RPA matrix dimension:', homo*(SIZE(eigenval_scf) - homo)
         WRITE (unit_nr, '(T3,A,T69,F12.5)') 'GW| Self-energy broadening eta [eV]:', &
            gw%exact_rpa_diag%broadening_eta*evolt
         WRITE (unit_nr, '(T3,A,T69,F12.5)') 'GW| Peak-weighting exponent:', gw%peak_weighted%exponent
         WRITE (unit_nr, '(T3,A,T69,F12.5)') 'GW| Peak-weighting energy step [eV]:', &
            gw%peak_weighted%energy_step*evolt
         WRITE (unit_nr, '(T3,A,T69,F12.5)') 'GW| Peak-weighting energy window [eV]:', &
            REAL(2*nhalf, KIND=dp)*gw%peak_weighted%energy_step*evolt
         WRITE (unit_nr, '(T3,A,T72,I9)') 'GW| Peak-weighting grid points per orbital:', 2*nhalf + 1
      END IF
      DO ilevel = 1, SIZE(peak_weighted_energies)
         CALL contract_exact_rpa_orbital(fm_S_gw, ilevel, modes)
         CALL exact_rpa_peak_weighted_energy(modes, eigenval_scf, eigenval_g, homo, ilevel, nhalf, gw, &
                                             para_env, unit_nr, gw_cycle, peak_weighted_energies(ilevel))
         ! optional summed spectrum on the PRINT/GW_DOS grid; it does not enter the means
         CALL exact_rpa_orbital_spectrum(modes, eigenval_scf, homo, ilevel, gw, para_env, unit_nr, spectral, &
                                         eigenval_g=eigenval_g)
      END DO

      CALL timestop(handle)

   END SUBROUTINE compute_exact_rpa_peak_weighted

! **************************************************************************************************
!> \brief Spectral mean of one orbital, E = ∫ω A_n(ω)^γ dω / ∫A_n(ω)^γ dω, by the trapezoidal rule on
!>        the equidistant grid E_n - W/2, ..., E_n, ..., E_n + W/2 around the energy E_n of this
!>        orbital in the incoming G, which is its SCF energy ε_n in the first cycle.
!>        A_n(ω) = Γ/π/((ω-ε_n-Δ_x-Re Σ(ω))²+Γ²) with Γ = η - Im Σ(ω); Σ has the poles of G at eigenval_g
!>        and the bare term ε_n + Δ_x stays at its SCF value. The orbital file of PRINT_SELF_ENERGY
!>        is written on the same grid.
!> \param modes Distributed RPA modes (W0) and the contraction of orbital ilevel.
!> \param eigenval_scf SCF orbital energies in atomic units: bare Dyson term.
!> \param eigenval_g Orbital energies in G of this cycle in atomic units; entry ilevel is the grid
!>        center.
!> \param homo Number of occupied orbitals.
!> \param ilevel Index of the output orbital n.
!> \param nhalf Number of grid intervals between the center and either end of the frequency grid.
!> \param gw GW settings and static exchange correction.
!> \param para_env Parallel environment for distributed matrices and reductions.
!> \param unit_nr Main output unit; nonpositive values disable file output.
!> \param gw_cycle Index of the evGW0 cycle, for the name of the orbital file.
!> \param e_peak_weighted Spectral mean in atomic units.
! **************************************************************************************************
   SUBROUTINE exact_rpa_peak_weighted_energy(modes, eigenval_scf, eigenval_g, homo, ilevel, nhalf, gw, &
                                             para_env, unit_nr, gw_cycle, e_peak_weighted)
      TYPE(exact_rpa_modes_type), INTENT(IN)             :: modes
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: eigenval_scf, eigenval_g
      INTEGER, INTENT(IN)                                :: homo, ilevel, nhalf
      TYPE(ri_g0w0_type), INTENT(IN)                     :: gw
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(IN)                                :: unit_nr, gw_cycle
      REAL(KIND=dp), INTENT(OUT)                         :: e_peak_weighted

      CHARACTER(LEN=12)                                  :: label
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: sigma
      INTEGER                                            :: nfreq
      LOGICAL                                            :: valid
      REAL(KIND=dp)                                      :: center, delta_x, eta
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: omega

      nfreq = 2*nhalf + 1
      ALLOCATE (omega(nfreq), sigma(nfreq))
      ! The grid follows the orbital: it is centered on the energy of this orbital in the incoming G,
      ! the SCF energy in the first cycle. Grid point nhalf+1 is that energy itself.
      center = eigenval_g(ilevel)
      CALL peak_weighted_grid(center, gw%peak_weighted%energy_step, nhalf, omega)
      ! one broadening η for the poles of Σ and for G; Γ = η - Im Σ > 0 for the retarded self-energy
      eta = gw%exact_rpa_diag%broadening_eta
      CALL evaluate_exact_rpa(modes, eigenval_g, homo, eta, omega, para_env, sigma)
      ! the bare term of the Dyson equation stays at the SCF energy in all cycles
      delta_x = gw%vec_Sigma_x_minus_vxc_gw(ilevel, 1, 1)
      CALL peak_weighted_mean(omega, center, eigenval_scf(ilevel), delta_x, sigma, eta, &
                              gw%peak_weighted%exponent, e_peak_weighted, valid)
      ! no fallback: a weight integral that is not positive or a mean that is not finite stops the
      ! calculation
      IF (.NOT. valid) THEN
         WRITE (label, '(I0)') ilevel
         CALL cp_abort(__LOCATION__, "PEAK_WEIGHTED_GW: no valid spectral mean for MO "//TRIM(label))
      END IF
      ! the orbital file holds the self-energy and the spectral function on the grid of the mean
      IF (unit_nr > 0 .AND. (gw%print_self_energy .OR. gw%max_level_self_energy > 0) .AND. &
          ilevel >= gw%min_level_self_energy .AND. &
          (gw%max_level_self_energy == 0 .OR. ilevel <= gw%max_level_self_energy)) THEN
         CALL write_gw_level_self_energy(ilevel, gw_cycle, 'EXACT_RPA_DIAG', eigenval_scf(ilevel), delta_x, &
                                         eta, omega*evolt, REAL(sigma, dp), AIMAG(sigma), .TRUE.)
      END IF

   END SUBROUTINE exact_rpa_peak_weighted_energy

! **************************************************************************************************
!> \brief Print the spectral means of one cycle and use them as energies in G of the next cycle. All
!>        means were evaluated with the incoming energies; they replace the energies of the corrected
!>        MOs together and by MO index. Energies are not sorted and occupations stay as in the SCF
!>        reference, also if levels cross.
!> \param peak_weighted_energies Spectral means of the corrected MOs 1, ..., homo+gw_corr_lev_virt in
!>        atomic units.
!> \param one_shot_energies Spectral means of the first cycle: set in the first cycle, printed later.
!> \param Eigenval Orbital energies in G: incoming energies on entry; on exit the corrected MOs have
!>        their spectral means.
!> \param Eigenval_last Incoming orbital energies in G on exit.
!> \param Eigenval_scf SCF orbital energies in atomic units.
!> \param gw_corr_lev_virt Number of corrected virtual MOs.
!> \param homo Number of occupied orbitals, all of them corrected.
!> \param gw GW settings: convergence threshold and the request for the energy file.
!> \param unit_nr Main output unit; nonpositive values disable text output.
!> \param gw_cycle Index of the evGW0 cycle.
!> \param converged Whether the largest absolute update is smaller than EPS_ITER.
!> \param max_update Largest absolute update of a corrected MO in atomic units.
! **************************************************************************************************
   SUBROUTINE print_and_update_peak_weighted(peak_weighted_energies, one_shot_energies, Eigenval, &
                                             Eigenval_last, Eigenval_scf, gw_corr_lev_virt, homo, gw, &
                                             unit_nr, gw_cycle, converged, max_update)
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: peak_weighted_energies
      REAL(KIND=dp), DIMENSION(:), INTENT(INOUT)         :: one_shot_energies, Eigenval, &
                                                            Eigenval_last
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: Eigenval_scf
      INTEGER, INTENT(IN)                                :: gw_corr_lev_virt, homo
      TYPE(ri_g0w0_type), INTENT(IN)                     :: gw
      INTEGER, INTENT(IN)                                :: unit_nr, gw_cycle
      LOGICAL, INTENT(OUT)                               :: converged
      REAL(KIND=dp), INTENT(OUT)                         :: max_update

      CHARACTER(LEN=*), PARAMETER :: energy_file = 'GW_peak_weighted_energies.dat'

      CHARACTER(4)                                       :: occ_virt
      INTEGER                                            :: i_occ, i_virt, iunit, n_corr, n_level
      LOGICAL                                            :: one_shot
      REAL(KIND=dp)                                      :: gap

      n_corr = homo + gw_corr_lev_virt
      CPASSERT(SIZE(peak_weighted_energies) == n_corr)
      CPASSERT(SIZE(one_shot_energies) == n_corr)
      CPASSERT(n_corr <= SIZE(Eigenval))

      Eigenval_last(:) = Eigenval(:)
      Eigenval(1:n_corr) = peak_weighted_energies(1:n_corr)
      IF (gw_cycle == 1) one_shot_energies(:) = peak_weighted_energies(:)

      max_update = MAXVAL(ABS(Eigenval(1:n_corr) - Eigenval_last(1:n_corr)))
      converged = (max_update < gw%eps_iter)
      ! a single cycle is the one-shot calculation (peak-weighted G0W0)
      one_shot = (gw%iter_sc_GW0 == 1)

      ! gap of the corrected MOs: lowest corrected virtual MO and highest occupied MO, by energy
      i_occ = MAXLOC(Eigenval(1:homo), DIM=1)
      i_virt = 0
      gap = 0.0_dp
      IF (gw_corr_lev_virt > 0) THEN
         i_virt = homo + MINLOC(Eigenval(homo + 1:n_corr), DIM=1)
         gap = Eigenval(i_virt) - Eigenval(i_occ)
      END IF

      IF (unit_nr > 0) THEN
         IF (gw_cycle == 1) THEN
            WRITE (unit_nr, *) ' '
            WRITE (unit_nr, '(T3,A)') '******************************************************************************'
            WRITE (unit_nr, '(T3,A)') '**                                                                          **'
            WRITE (unit_nr, '(T3,A)') '**                    PEAK-WEIGHTED GW ORBITAL ENERGIES                     **'
            WRITE (unit_nr, '(T3,A)') '**                                                                          **'
            WRITE (unit_nr, '(T3,A)') '******************************************************************************'
            WRITE (unit_nr, '(T3,A)') ' '
            WRITE (unit_nr, '(T3,A)') 'E_pw = int w A_n(w)^EXPONENT dw / int A_n(w)^EXPONENT dw'
         END IF
         WRITE (unit_nr, *) ' '
         IF (one_shot) THEN
            WRITE (unit_nr, '(T3,A)') 'Peak-weighted G0W0'
            WRITE (unit_nr, '(T3,A)') ' '
            WRITE (unit_nr, '(T3,A,T23,A,T46,A)') ' MO', 'E_SCF (eV)', 'E_pw (eV)'
         ELSE
            WRITE (unit_nr, '(T3,A,I4)') 'Peak-weighted evGW0 cycle: ', gw_cycle
            WRITE (unit_nr, '(T3,A)') ' '
            IF (gw_cycle == 1) THEN
               WRITE (unit_nr, '(T3,A,T23,A,T37,A)') ' MO', 'E_SCF (eV)', 'E_pw, cycle 1 (eV)'
            ELSE
               WRITE (unit_nr, '(T3,A,T23,A,T37,A,T57,A,I4,A)') ' MO', 'E_SCF (eV)', 'E_pw, cycle 1 (eV)', &
                  'E_pw, cycle', gw_cycle, ' (eV)'
            END IF
         END IF
         DO n_level = 1, n_corr
            occ_virt = 'vir'
            IF (n_level <= homo) occ_virt = 'occ'
            IF (gw_cycle == 1) THEN
               WRITE (unit_nr, '(T3,I4,3A,F18.3,F22.3)') n_level, ' ( ', occ_virt, ')', &
                  Eigenval_scf(n_level)*evolt, Eigenval(n_level)*evolt
            ELSE
               WRITE (unit_nr, '(T3,I4,3A,F18.3,2F22.3)') n_level, ' ( ', occ_virt, ')', &
                  Eigenval_scf(n_level)*evolt, one_shot_energies(n_level)*evolt, Eigenval(n_level)*evolt
            END IF
         END DO
         WRITE (unit_nr, '(T3,A)') ' '
         IF (gw_corr_lev_virt > 0) THEN
            WRITE (unit_nr, '(T3,A,I5,A,I5,A,F12.3)') 'E(lowest corrected virtual MO', i_virt, &
               ') - E(highest occupied MO', i_occ, ') (eV)', gap*evolt
         END IF
         IF (converged .AND. .NOT. one_shot) THEN
            WRITE (unit_nr, '(T3,A,I4)') 'Peak-weighted evGW0 converged in cycle', gw_cycle
         END IF

         ! record of every cycle with 14 significant digits
         IF (gw%peak_weighted%print_energies) THEN
            IF (gw_cycle == 1) THEN
               CALL open_file(energy_file, unit_number=iunit, file_status='REPLACE', file_action='WRITE')
               IF (one_shot) THEN
                  WRITE (iunit, '(A)') '# Peak-weighted G0W0 orbital energies in eV, one cycle'
               ELSE
                  WRITE (iunit, '(A)') '# Peak-weighted evGW0 orbital energies in eV, appended after every cycle'
               END IF
               WRITE (iunit, '(A,T24,ES21.13)') '# Exponent:', gw%peak_weighted%exponent
               WRITE (iunit, '(A,T24,ES21.13)') '# Energy_step_eV:', gw%peak_weighted%energy_step*evolt
               WRITE (iunit, '(A,T24,ES21.13)') '# Energy_window_eV:', gw%peak_weighted%energy_step*evolt* &
                  REAL(2*peak_weighted_half_grid(gw%peak_weighted%energy_step, gw%peak_weighted%energy_window), KIND=dp)
               WRITE (iunit, '(A,T24,ES21.13)') '# Broadening_eV:', gw%exact_rpa_diag%broadening_eta*evolt
               WRITE (iunit, '(A,T24,ES21.13)') '# EPS_ITER_eV:', gw%eps_iter*evolt
               WRITE (iunit, '(A,T24,ES21.13)') '# Hartree_in_eV:', evolt
               WRITE (iunit, '(A,3I8)') '# Corrected_MOs Occupied_MOs All_MOs:', n_corr, homo, SIZE(Eigenval)
               WRITE (iunit, '(A)') '# E_G is the energy of the MO in G of the cycle and the center of its grid'
               WRITE (iunit, '(A)') '# Cycle  MO occ  E_SCF_eV  E_G_eV  E_pw_eV'
            ELSE
               CALL open_file(energy_file, unit_number=iunit, file_status='OLD', file_action='WRITE', &
                              file_position='APPEND')
            END IF
            DO n_level = 1, n_corr
               occ_virt = 'vir'
               IF (n_level <= homo) occ_virt = 'occ'
               WRITE (iunit, '(I5,I7,1X,A3,3ES21.13)') gw_cycle, n_level, occ_virt, &
                  Eigenval_scf(n_level)*evolt, Eigenval_last(n_level)*evolt, Eigenval(n_level)*evolt
            END DO
            WRITE (iunit, '(A,I6,A,ES21.13)') '# Largest_update_eV cycle', gw_cycle, ':', max_update*evolt
            IF (gw_corr_lev_virt > 0) THEN
               WRITE (iunit, '(A,I6,A,ES21.13,2(A,I6))') '# Gap_eV cycle', gw_cycle, ':', gap*evolt, &
                  '  vir MO', i_virt, '  occ MO', i_occ
            END IF
            IF (converged .AND. .NOT. one_shot) WRITE (iunit, '(A,I6)') '# Converged in cycle', gw_cycle
            CALL close_file(iunit)
         END IF
      END IF

   END SUBROUTINE print_and_update_peak_weighted

END MODULE rpa_gw_peak_weighted
