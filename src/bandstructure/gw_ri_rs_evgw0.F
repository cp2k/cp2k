!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Bookkeeping of eigenvalue-self-consistent evGW0 in the RI-RS GW drivers (molecules and
!>        periodic cells at the Γ-point): start of the cycle, eigenvalues of G, printed band edges
!>        and convergence, and the DFT reference restored at the end.
! **************************************************************************************************
MODULE gw_ri_rs_evgw0
   USE cp_fm_types,                     ONLY: cp_fm_release,&
                                              cp_fm_type
   USE input_constants,                 ONLY: evGW0
   USE kinds,                           ONLY: dp
   USE physcon,                         ONLY: evolt
   USE post_scf_bandstructure_types,    ONLY: post_scf_bandstructure_type
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'gw_ri_rs_evgw0'

   PUBLIC :: init_evGW0, print_evGW0_band_edges, reset_and_clean_bs_env, update_eigenvalues_G

CONTAINS

! **************************************************************************************************
!> \brief Sets up the evGW0 eigenvalue self-consistency loop: the cycle count, the eigenvalues
!>        the first Green's function is built from, and the DFT reference that the loop
!>        overwrites. A G0W0 run reduces to a single cycle and needs none of it.
!> \param bs_env ...
!> \param n_iter ...
!> \param band_prev ...
!> \param eigenval_scf_Gamma_dft ...
!> \param e_fermi_dft ...
! **************************************************************************************************
   SUBROUTINE init_evGW0(bs_env, n_iter, band_prev, eigenval_scf_Gamma_dft, e_fermi_dft)

      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(OUT)                               :: n_iter
      REAL(KIND=dp), DIMENSION(3, 2), INTENT(OUT)        :: band_prev
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: eigenval_scf_Gamma_dft
      REAL(KIND=dp), DIMENSION(2), INTENT(OUT)           :: e_fermi_dft

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'init_evGW0'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      n_iter = bs_env%evgw0_n_iter
      band_prev(:, :) = 0.0_dp
      e_fermi_dft(:) = 0.0_dp

      IF (bs_env%gw_flavour == evGW0) THEN

         ! eigenvalues currently in G; the first cycle starts is a plain G0W0 step
         bs_env%eigenval_evGW0(:, :, :) = bs_env%eigenval_scf(:, :, :)
         ! the loop overwrites these; post-GW printing expects the DFT values back
         ALLOCATE (eigenval_scf_Gamma_dft, SOURCE=bs_env%eigenval_scf_Gamma)
         e_fermi_dft(:) = bs_env%e_fermi(:)
      END IF

      CALL timestop(handle)

   END SUBROUTINE init_evGW0

! **************************************************************************************************
!> \brief Feeds the quasiparticle energies of the current evGW0 cycle back into the Green's
!>        function used by the next one, and re-centres the Fermi level between the new
!>        quasiparticle HOMO and LUMO.
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE update_eigenvalues_G(bs_env)

      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'update_eigenvalues_G'

      INTEGER                                            :: handle, i_mo, ispin

      CALL timeset(routineN, handle)

      ! record this cycle's evGW0 result; it is also what the next Green's function is built from
      bs_env%eigenval_evGW0(:, :, :) = bs_env%eigenval_GW(:, :, :)

      DO ispin = 1, bs_env%n_spin
         ! Update all physical states; exclude linear-dependency placeholders.
         DO i_mo = 1, bs_env%n_mo_retained
            bs_env%eigenval_scf_Gamma(i_mo, ispin) = bs_env%eigenval_GW(i_mo, 1, ispin)
         END DO
         bs_env%e_fermi(ispin) = &
            0.5_dp*(bs_env%eigenval_GW(bs_env%n_occ(ispin), 1, ispin) + &
                    bs_env%eigenval_GW(bs_env%n_occ(ispin) + 1, 1, ispin))
      END DO

      CALL timestop(handle)

   END SUBROUTINE update_eigenvalues_G

! **************************************************************************************************
!> \brief Print the quasiparticle HOMO, LUMO and HOMO-LUMO gap of the current evGW0 cycle
!> \param bs_env ...
!> \param band_prev ...
!> \param i_iter ...
!> \param n_iter ...
!> \param converged ...
! **************************************************************************************************
   SUBROUTINE print_evGW0_band_edges(bs_env, band_prev, i_iter, n_iter, converged)

      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), DIMENSION(3, 2), INTENT(INOUT)      :: band_prev
      INTEGER, INTENT(IN)                                :: i_iter, n_iter
      LOGICAL, INTENT(OUT)                               :: converged

      CHARACTER(LEN=*), PARAMETER :: routineN = 'print_evGW0_band_edges'
      CHARACTER(LEN=6), DIMENSION(2), PARAMETER :: spin_name = [" alpha", " beta "]

      CHARACTER(LEN=6)                                   :: spin
      INTEGER                                            :: handle, homo, ispin, u
      REAL(KIND=dp)                                      :: max_delta
      REAL(KIND=dp), DIMENSION(3)                        :: band

      CALL timeset(routineN, handle)

      u = bs_env%unit_nr

      converged = (i_iter > 1)
      max_delta = 0.0_dp

      IF (u > 0) THEN
         WRITE (u, '(A)') ' '
         WRITE (u, '(T2,A)') REPEAT('-', 79)
         WRITE (u, '(T2,A,I4,A,I4)') 'evGW0 cycle', i_iter, ' /', n_iter
         WRITE (u, '(T2,A)') REPEAT('-', 79)
      END IF

      DO ispin = 1, bs_env%n_spin

         homo = bs_env%n_occ(ispin)
         band(1) = bs_env%eigenval_GW(homo, 1, ispin)
         band(2) = bs_env%eigenval_GW(homo + 1, 1, ispin)
         band(3) = band(2) - band(1)

         IF (i_iter > 1) THEN
            max_delta = MAX(max_delta, MAXVAL(ABS(band(:) - band_prev(:, ispin))))
         END IF

         IF (u > 0) THEN
            ! open shell: the lines carry the name of the spin channel
            spin = ''
            IF (bs_env%n_spin == 2) spin = spin_name(ispin)
            WRITE (u, '(T2,3A,T61,F20.3)') 'evGW0', TRIM(spin), ' HOMO (eV)', band(1)*evolt
            WRITE (u, '(T2,3A,T61,F20.3)') 'evGW0', TRIM(spin), ' LUMO (eV)', band(2)*evolt
            WRITE (u, '(T2,3A,T61,F20.3)') 'evGW0', TRIM(spin), ' HOMO-LUMO gap (eV)', band(3)*evolt
         END IF

         band_prev(:, ispin) = band(:)

      END DO

      IF (i_iter > 1) THEN
         converged = (max_delta < bs_env%evgw0_eps_iter)
         IF (u > 0) WRITE (u, '(T2,A,T61,F20.6)') 'Max. change to previous cycle (eV)', &
            max_delta*evolt
      END IF

      IF (u > 0) WRITE (u, '(T2,A)') REPEAT('-', 79)

      IF (converged) THEN
         IF (u > 0) THEN
            WRITE (u, '(A)') ' '
            WRITE (u, '(T2,A,I4,A)') &
               'evGW0 eigenvalue self-consistency reached in', i_iter, ' cycles.'
            WRITE (u, '(A)') ' '
         END IF
      ELSE IF (i_iter == n_iter) THEN
         CALL cp_warn(__LOCATION__, &
                      "The evGW0 eigenvalue self-consistency cycle did not converge "// &
                      "within MAX_ITER cycles. The reported quasiparticle energies are "// &
                      "those of the last cycle.")
      END IF

      CALL timestop(handle)

   END SUBROUTINE print_evGW0_band_edges

! **************************************************************************************************
!> \brief Restores the DFT reference that the evGW0 loop overwrote and cleanup
!> \param bs_env ...
!> \param eigenval_scf_Gamma_dft ...
!> \param e_fermi_dft ...
!> \param fm_Sigma_x_Gamma ..
! **************************************************************************************************
   SUBROUTINE reset_and_clean_bs_env(bs_env, eigenval_scf_Gamma_dft, e_fermi_dft, fm_Sigma_x_Gamma)

      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(INOUT)                                   :: eigenval_scf_Gamma_dft
      REAL(KIND=dp), DIMENSION(2), INTENT(IN)            :: e_fermi_dft
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fm_Sigma_x_Gamma

      CHARACTER(LEN=*), PARAMETER :: routineN = 'reset_and_clean_bs_env'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      IF (bs_env%gw_flavour == evGW0) THEN
         ! Update array with final evGW0 result
         bs_env%eigenval_evGW0(:, :, :) = bs_env%eigenval_GW(:, :, :)
         ! put the DFT reference back for the post-GW DOS/band-edge printing
         bs_env%eigenval_scf_Gamma(:, :) = eigenval_scf_Gamma_dft(:, :)
         bs_env%e_fermi(:) = e_fermi_dft(:)
         DEALLOCATE (eigenval_scf_Gamma_dft)
         CALL cp_fm_release(fm_Sigma_x_Gamma)
      END IF

      CALL timestop(handle)

   END SUBROUTINE reset_and_clean_bs_env

END MODULE gw_ri_rs_evgw0
