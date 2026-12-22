!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!
! **************************************************************************************************
!> \brief   Driver for self-consistent minimum tracking linear response U and J calculations.
!> \author  Ziwei Chai
!> \date    29.07.2026
!> \version 1.0
! **************************************************************************************************
MODULE mtlr_u_j_methods

   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_operations,             ONLY: copy_fm_to_dbcsr
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_get_default_io_unit,&
                                              cp_logger_type
   USE force_env_methods,               ONLY: force_env_calc_energy_force
   USE force_env_types,                 ONLY: force_env_type
   USE input_constants,                 ONLY: restart_guess
   USE kinds,                           ONLY: dp
   USE physcon,                         ONLY: evolt
   USE qs_environment_types,            ONLY: get_qs_env
   USE qs_kind_types,                   ONLY: qs_kind_type
   USE qs_mo_types,                     ONLY: deallocate_mo_set,&
                                              duplicate_mo_set,&
                                              mo_set_type,&
                                              reassign_allocated_mos
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE
   PUBLIC :: do_mtlr_u_j

CONTAINS
! **************************************************************************************************
!> \brief Fit all selected sites at fixed U and J, then update their KINDs together.
!> \param[in,out] force_env ...
!> \date          29.07.2026
!> \author        Ziwei Chai
!> \version       1.0
! **************************************************************************************************
   SUBROUTINE do_mtlr_u_j(force_env)

      TYPE(force_env_type), INTENT(INOUT), POINTER       :: force_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'do_mtlr_u_j'

      INTEGER                                            :: handle, i, ikind, iset, iter, ntarget, &
                                                            output_unit
      INTEGER, ALLOCATABLE                               :: targets(:)
      LOGICAL                                            :: converged
      REAL(KIND=dp)                                      :: delta(2)
      REAL(KIND=dp), ALLOCATABLE                         :: old(:, :), uj(:, :)
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(mo_set_type), ALLOCATABLE                     :: reference_mos(:)
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL timeset(routineN, handle)
      logger => cp_get_default_logger()
      output_unit = cp_logger_get_default_io_unit(logger)
      CALL get_qs_env(force_env%qs_env, qs_kind_set=qs_kind_set, dft_control=dft_control, mos=mos)

      ALLOCATE (targets(SIZE(qs_kind_set)))
      ntarget = 0
      DO ikind = 1, SIZE(qs_kind_set)
         IF (.NOT. ASSOCIATED(qs_kind_set(ikind)%dft_plus_u)) CYCLE
         ASSOCIATE (site => qs_kind_set(ikind)%dft_plus_u%mtlr)
            IF (.NOT. ALLOCATED(site%strength)) CYCLE
            IF (SIZE(site%strength) < 3 .OR. SIZE(site%strength) > 9) THEN
               CPABORT("PERTURBATION_STRENGTH must contain between 3 and 9 values.")
            END IF
            IF (MAXVAL(site%strength) - MINVAL(site%strength) <= 100.0_dp*EPSILON(1.0_dp)) THEN
               CPABORT("MTLR perturbation strengths must contain distinct values.")
            END IF
         END ASSOCIATE
         ntarget = ntarget + 1
         targets(ntarget) = ikind
      END DO
      IF (ntarget == 0) CPABORT("RUN_TYPE MTLR requires at least one DFT%MTLR%TARGET.")
      ALLOCATE (old(2, ntarget), uj(2, ntarget))
      DO i = 1, ntarget
         ASSOCIATE (hubbard => qs_kind_set(targets(i))%dft_plus_u)
            old(:, i) = [hubbard%u_minus_j + hubbard%hund_j, hubbard%hund_j]
         END ASSOCIATE
      END DO

      ASSOCIATE (mtlr => dft_control%mtlr)
         IF (output_unit > 0) THEN
            WRITE (output_unit, '(/,T2,A)') "MTLR| SCF initialization"
            WRITE (output_unit, '(T2,A,T66,I13)') "MTLR| Maximum U/J iterations:", mtlr%max_iter
            WRITE (output_unit, '(T2,A,T66,ES13.5)') "MTLR| Convergence threshold [eV]:", mtlr%eps_u_j*evolt
            IF (mtlr%reference_scf) THEN
               WRITE (output_unit, '(T2,A,T66,A13)') "MTLR| Reference SCF:", "ON"
               WRITE (output_unit, '(T2,A,T66,A13)') "MTLR| Reference SCF initial guess:", &
                  MERGE("RESTART", " ATOMIC", force_env%qs_env%scf_control%density_guess == restart_guess)
               WRITE (output_unit, '(T2,A,T66,A13)') "MTLR| Perturbation initial guess:", "REFERENCE MOs"
            ELSE
               WRITE (output_unit, '(T2,A,T66,A13)') "MTLR| Reference SCF:", "OFF"
               WRITE (output_unit, '(T2,A,T66,A13)') "MTLR| Perturbation initial guess:", "ATOMIC"
            END IF
         END IF

         converged = .FALSE.
         DO iter = 1, mtlr%max_iter
            IF (mtlr%reference_scf) THEN
               IF (output_unit > 0) WRITE (output_unit, '(T2,A)') "MTLR| Starting the unperturbed reference SCF."
               CALL force_env_calc_energy_force(force_env, calc_force=.FALSE.)
               IF (.NOT. ALLOCATED(reference_mos)) THEN
                  ALLOCATE (reference_mos(SIZE(mos)))
                  DO iset = 1, SIZE(mos)
                     CALL duplicate_mo_set(reference_mos(iset), mos(iset))
                  END DO
               ELSE
                  DO iset = 1, SIZE(mos)
                     CALL reassign_allocated_mos(reference_mos(iset), mos(iset))
                  END DO
               END IF
            END IF

            DO i = 1, ntarget
               ikind = targets(i)
               ASSOCIATE (site => qs_kind_set(ikind)%dft_plus_u%mtlr)
                  mtlr%ikind = ikind
                  mtlr%atom = site%atom
                  CALL evaluate_target(force_env, reference_mos, site%strength, iter, output_unit, uj(:, i))
               END ASSOCIATE
            END DO
            mtlr%ikind = 0
            mtlr%atom = 0
            mtlr%shift = 0.0_dp
            IF (mtlr%reference_scf) CALL restore_reference_mos(mos, reference_mos)

            delta = MAXVAL(ABS(uj - old), DIM=2)
            DO i = 1, ntarget
               ikind = targets(i)
               ASSOCIATE (hubbard => qs_kind_set(ikind)%dft_plus_u)
                  hubbard%u_minus_j = uj(1, i) - uj(2, i)
                  hubbard%u_minus_j_target = hubbard%u_minus_j
                  hubbard%hund_j = uj(2, i)
               END ASSOCIATE
               IF (output_unit > 0) THEN
                  WRITE (output_unit, '(/,T2,A,I0,A,I0,A)') "MTLR| U/J iteration ", iter, " results for KIND ", ikind, "."
                  WRITE (output_unit, '(T2,A,T22,A16,T43,A16,T64,A16)') &
                     "MTLR| Parameter", "Old [eV]", "New [eV]", "Change [eV]"
                  WRITE (output_unit, '(T2,A,T22,ES16.8,T43,ES16.8,T64,ES16.8)') &
                     "MTLR| Hubbard U", old(1, i)*evolt, uj(1, i)*evolt, (uj(1, i) - old(1, i))*evolt, &
                     "MTLR| Hund J", old(2, i)*evolt, uj(2, i)*evolt, (uj(2, i) - old(2, i))*evolt
               END IF
            END DO
            IF (output_unit > 0) THEN
               WRITE (output_unit, '(T2,A,ES16.8,A)') "MTLR| Maximum change in U:          ", delta(1)*evolt, " eV", &
                  "MTLR| Maximum change in J:          ", delta(2)*evolt, " eV"
            END IF
            converged = ALL(delta < mtlr%eps_u_j)
            IF (converged) EXIT
            old(:, :) = uj
         END DO

         IF (output_unit > 0) THEN
            IF (converged) THEN
               WRITE (output_unit, '(T2,A,I0,A)') "MTLR| U and J converged after ", iter, " iterations."
            ELSE
               WRITE (output_unit, '(T2,A,I0,A)') "MTLR| U and J did not converge within the maximum of ", &
                  mtlr%max_iter, " iterations."
               WRITE (output_unit, '(T2,A)') "MTLR| Results from the final iteration will be reported."
            END IF
            WRITE (output_unit, '(T2,A,ES16.8,A)') "MTLR| Maximum change over U and J: ", MAXVAL(delta)*evolt, " eV"
            DO i = 1, ntarget
               WRITE (output_unit, '(/,T2,A,I0,A)') "MTLR| Final parameters for KIND ", targets(i), ":"
               WRITE (output_unit, '(T2,A,F16.8,A)') "MTLR| Calculated Hubbard U:      ", uj(1, i)*evolt, " eV", &
                  "MTLR| Calculated Hund J:         ", uj(2, i)*evolt, " eV"
               WRITE (output_unit, '(T2,A)') "MTLR| Recommended CP2K input parameters:"
               WRITE (output_unit, '(T2,A,F16.8)') "MTLR|   U_MINUS_J [eV]           ", (uj(1, i) - uj(2, i))*evolt, &
                  "MTLR|   J         [eV]           ", uj(2, i)*evolt
            END DO
         END IF
      END ASSOCIATE

      IF (ALLOCATED(reference_mos)) THEN
         DO iset = 1, SIZE(reference_mos)
            CALL deallocate_mo_set(reference_mos(iset))
         END DO
      END IF
      CALL force_env_calc_energy_force(force_env, calc_force=.FALSE.)
      CALL timestop(handle)
   END SUBROUTINE do_mtlr_u_j

! **************************************************************************************************
!> \brief Evaluate the charge and spin responses of a single representative atom.
!> \param force_env ...
!> \param reference_mos ...
!> \param strength ...
!> \param iter ...
!> \param unit ...
!> \param uj ...
! **************************************************************************************************
   SUBROUTINE evaluate_target(force_env, reference_mos, strength, iter, unit, uj)
      TYPE(force_env_type), INTENT(INOUT), POINTER       :: force_env
      TYPE(mo_set_type), DIMENSION(:), INTENT(INOUT), &
         OPTIONAL                                        :: reference_mos
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: strength
      INTEGER, INTENT(IN)                                :: iter, unit
      REAL(KIND=dp), DIMENSION(2), INTENT(OUT)           :: uj

      INTEGER                                            :: i
      REAL(KIND=dp)                                      :: residual(2), v(SIZE(strength), 2), &
                                                            q(SIZE(strength), 2)
      TYPE(dft_control_type), POINTER                    :: dft_control

      CALL get_qs_env(force_env%qs_env, dft_control=dft_control)
      ASSOCIATE (mtlr => dft_control%mtlr)
         DO i = 1, SIZE(strength)
            IF (unit > 0) THEN
               WRITE (unit, '(/,T2,A,T72,I8)') "MTLR| U/J iteration:", iter
               WRITE (unit, '(T2,A,T74,I1,A4,I1)') "MTLR| Perturbation SCF:", i, " of ", SIZE(strength)
               WRITE (unit, '(T2,A,T72,I8)') "MTLR| Target KIND index:", mtlr%ikind, "MTLR| Target atom index:", mtlr%atom
               WRITE (unit, '(T2,A,T63,F14.8,A3)') "MTLR| Perturbation strength:", strength(i)*evolt, " eV"
            END IF
            mtlr%shift = [0.9_dp, 1.1_dp]*strength(i)
            IF (PRESENT(reference_mos)) CALL restore_reference_mos(force_env%qs_env%mos, reference_mos)
            CALL force_env_calc_energy_force(force_env, calc_force=.FALSE.)
            q(i, :) = [SUM(mtlr%trq), mtlr%trq(1) - mtlr%trq(2)]
            v(i, :) = [SUM(mtlr%vhxc), mtlr%vhxc(1) - mtlr%vhxc(2)]
         END DO
      END ASSOCIATE

      CALL fit_response(strength, q(:, 1), v(:, 1), "+", unit, uj(1), residual(1))
      CALL fit_response(strength, q(:, 2), v(:, 2), "-", unit, uj(2), residual(2))
      uj = [0.5_dp, -0.5_dp]*uj
      IF (unit > 0) WRITE (unit, '(T2,A,T61,ES16.8,A3)') &
         "MTLR| U fit residual:", 0.5_dp*residual(1)*evolt, " eV", "MTLR| J fit residual:", 0.5_dp*residual(2)*evolt, " eV"
   END SUBROUTINE evaluate_target

! **************************************************************************************************
!> \brief Fit the projected Hartree-XC potential against the subspace occupation.
!> \param strength ...
!> \param q ...
!> \param v ...
!> \param channel ...
!> \param unit ...
!> \param slope ...
!> \param residual ...
! **************************************************************************************************
   SUBROUTINE fit_response(strength, q, v, channel, unit, slope, residual)
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: strength, q, v
      CHARACTER, INTENT(IN)                              :: channel
      INTEGER, INTENT(IN)                                :: unit
      REAL(KIND=dp), INTENT(OUT)                         :: slope, residual

      INTEGER                                            :: i
      REAL(KIND=dp)                                      :: denominator, intercept, n, fit(SIZE(q))

      n = REAL(SIZE(q), dp)
      denominator = n*DOT_PRODUCT(q, q) - SUM(q)**2
      IF (ABS(denominator) < 100.0_dp*EPSILON(1.0_dp)) CPABORT("MTLR regression is singular.")
      slope = (n*DOT_PRODUCT(q, v) - SUM(q)*SUM(v))/denominator
      intercept = (SUM(v) - slope*SUM(q))/n
      fit = slope*q + intercept
      residual = SQRT(SUM((v - fit)**2)/(n - 2.0_dp))
      IF (unit > 0) THEN
         WRITE (unit, '(T2,A)') "MTLR| Linear-regression data for "//MERGE("Hubbard U", "Hund J   ", channel == "+")
         WRITE (unit, '(T2,A3,T8,A10,T22,A12,T37,A13,T52,A13,T67,A13)') "Pt", "Pert.[eV]", &
            "trq("//channel//")", "vhxc("//channel//")[eV]", "vhxc("//channel//")-fit", "vhxc("//channel//")-resid"
         DO i = 1, SIZE(q)
            WRITE (unit, '(T2,I3,T8,F10.4,T22,ES12.4,T37,ES13.5,T52,ES13.5,T67,ES13.4)') &
               i, strength(i)*evolt, q(i), v(i)*evolt, fit(i)*evolt, (v(i) - fit(i))*evolt
         END DO
      END IF
   END SUBROUTINE fit_response

! **************************************************************************************************
!> \brief Restore the fixed reference MOs before an MTLR perturbation.
!> \param[in,out] mos ...
!> \param[in,out] reference_mos ...
! **************************************************************************************************
   SUBROUTINE restore_reference_mos(mos, reference_mos)

      TYPE(mo_set_type), DIMENSION(:), INTENT(INOUT)     :: mos, reference_mos

      INTEGER                                            :: iset

      CPASSERT(SIZE(mos) == SIZE(reference_mos))

      DO iset = 1, SIZE(mos)
         CPASSERT(mos(iset)%use_mo_coeff_b .EQV. reference_mos(iset)%use_mo_coeff_b)
         CALL reassign_allocated_mos(mos(iset), reference_mos(iset))
         IF (mos(iset)%use_mo_coeff_b) THEN
            CPASSERT(ASSOCIATED(mos(iset)%mo_coeff_b))
            CALL copy_fm_to_dbcsr(mos(iset)%mo_coeff, mos(iset)%mo_coeff_b)
         END IF
      END DO

   END SUBROUTINE restore_reference_mos

END MODULE mtlr_u_j_methods
