!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Peak-weighted orbital energies of GW: the frequency grid of one orbital and the spectral
!>        mean E = ∫ω A(ω)^γ dω / ∫A(ω)^γ dω of its spectral function on that grid.
!>        The routines only see the self-energy on the grid; they do not depend on how it was
!>        computed.
!> \par History
!>      12.2026 created
! **************************************************************************************************
MODULE gw_peak_weighted
   USE kinds,                           ONLY: dp
   USE mathconstants,                   ONLY: pi
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'gw_peak_weighted'

   PUBLIC :: peak_weighted_grid, peak_weighted_grid_size, peak_weighted_mean

CONTAINS

! **************************************************************************************************
!> \brief Check the settings of the spectral mean and return the number of grid intervals on each
!>        side of the grid center.
!> \param exponent Exponent γ of the spectral function in the weight of the mean.
!> \param energy_step Spacing of the frequency grid.
!> \param energy_window Full width of the frequency grid.
!> \param nhalf Number of grid intervals between the center and either end of the frequency grid.
! **************************************************************************************************
   SUBROUTINE peak_weighted_grid_size(exponent, energy_step, energy_window, nhalf)
      REAL(KIND=dp), INTENT(IN)                          :: exponent, energy_step, energy_window
      INTEGER, INTENT(OUT)                               :: nhalf

      REAL(KIND=dp)                                      :: ratio

      IF (.NOT. exponent > 0.0_dp) THEN
         CPABORT("PEAK_WEIGHTED_GW: EXPONENT must be positive")
      END IF
      IF (.NOT. energy_step > 0.0_dp) THEN
         CPABORT("PEAK_WEIGHTED_GW: ENERGY_STEP must be positive")
      END IF
      IF (.NOT. energy_window > 0.0_dp) THEN
         CPABORT("PEAK_WEIGHTED_GW: ENERGY_WINDOW must be positive")
      END IF
      ratio = 0.5_dp*energy_window/energy_step
      IF (.NOT. ratio < 1.0E8_dp) THEN
         CPABORT("PEAK_WEIGHTED_GW: too many grid points, increase ENERGY_STEP")
      END IF
      nhalf = NINT(ratio)
      ! both end points and the grid center are grid points only for an even number of intervals
      IF (nhalf < 1 .OR. ABS(ratio - REAL(nhalf, KIND=dp)) > 1.0E-6_dp*ratio) THEN
         CPABORT("PEAK_WEIGHTED_GW: ENERGY_WINDOW must be an even multiple of ENERGY_STEP")
      END IF

   END SUBROUTINE peak_weighted_grid_size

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
!> \param sigma_re Real part of the correlation self-energy on the grid.
!> \param sigma_im Imaginary part of the retarded correlation self-energy on the grid.
!> \param eta Broadening η of the Green function.
!> \param exponent Exponent γ.
!> \param e_mean Spectral mean.
!> \param valid Whether the weight integral is positive and the mean is finite. The caller decides
!>        what an invalid mean means; no fallback value is substituted here.
! **************************************************************************************************
   PURE SUBROUTINE peak_weighted_mean(omega, center, scf_energy, sigma_x_minus_vxc, sigma_re, sigma_im, &
                                      eta, exponent, e_mean, valid)
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: omega
      REAL(KIND=dp), INTENT(IN)                          :: center, scf_energy, sigma_x_minus_vxc
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: sigma_re, sigma_im
      REAL(KIND=dp), INTENT(IN)                          :: eta, exponent
      REAL(KIND=dp), INTENT(OUT)                         :: e_mean
      LOGICAL, INTENT(OUT)                               :: valid

      INTEGER                                            :: iw, nfreq
      REAL(KIND=dp)                                      :: denominator, gamma, numerator, weight
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: spectral

      nfreq = SIZE(omega)
      ALLOCATE (spectral(nfreq))
      DO iw = 1, nfreq
         gamma = eta - sigma_im(iw)
         spectral(iw) = gamma/((omega(iw) - scf_energy - sigma_x_minus_vxc - sigma_re(iw))**2 + gamma**2)/pi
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

END MODULE gw_peak_weighted
