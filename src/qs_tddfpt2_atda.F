!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief A posteriori Tamm-Dancoff approximation (ATDA) to second-order TDDFT.
!>
!>        The full linear response equations are solved first and give the excitation energies ω and
!>        the transition dipoles from the ground state,
!>
!>          <0|r|n> = Σ_ai r_ai (X+Y)_ai
!>
!>        Only then is Y removed, and the formula of configuration interaction singles (CIS) is used
!>        with amplitudes X' (see AMPLITUDES) for the dipoles between the excited states m and n,
!>
!>          <m|r|n> - δ_mn <0|r|0> = Σ_iab X'^m_ai r_ab X'^n_bi - Σ_ija X'^m_ai r_ij X'^n_aj
!>
!>        Doubly excited states |mn> are products of two single excitations, with the energy ω_m + ω_n,
!>        <m|r|mn> = <0|r|n>, <n|r|mn> = <0|r|m>, and <k|r|mn> = 0 for all other k. The dipole <0|r|mn>
!>        vanishes, because the product of two matrices that contain only an occupied-virtual block is zero.
!>
!>        In the AO basis with X_µi, no virtual orbitals are needed:
!>
!>          <m|r|n> = Σ_µi X^m_µi W^n_µi   with   W^n = r X^n - S X^n (C^T r C)
!>
!>        The two terms contain the same multiple of the origin of r, which therefore cancels.
!> \note I. A. Mikhailov, S. Tafur, A. E. Masunov, Phys. Rev. A 77, 012510 (2008), Eqs 6, 14, 15
!>       I. H. Nayyar, A. E. Masunov, S. Tretiak, J. Phys. Chem. C 117, 18170 (2013), Eq 19
! **************************************************************************************************
MODULE qs_tddfpt2_atda
   USE cell_types,                      ONLY: cell_type
   USE cp_control_types,                ONLY: tddfpt2_control_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_copy,&
                                              dbcsr_init_p,&
                                              dbcsr_p_type
   USE cp_dbcsr_operations,             ONLY: cp_dbcsr_sm_fm_multiply,&
                                              dbcsr_allocate_matrix_set,&
                                              dbcsr_deallocate_matrix_set
   USE cp_fm_basic_linalg,              ONLY: cp_fm_contracted_trace,&
                                              cp_fm_scale_and_add,&
                                              cp_fm_trace
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_info,&
                                              cp_fm_release,&
                                              cp_fm_to_fm,&
                                              cp_fm_type
   USE input_constants,                 ONLY: tddfpt_abba,&
                                              tddfpt_atda_eq19,&
                                              tddfpt_atda_unit,&
                                              tddfpt_atda_x,&
                                              tddfpt_atda_x_plus_y,&
                                              use_mom_ref_com
   USE kinds,                           ONLY: dp
   USE machine,                         ONLY: m_flush
   USE moments_utils,                   ONLY: get_reference_point
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE physcon,                         ONLY: evolt
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_moments,                      ONLY: build_local_moment_matrix
   USE qs_tddfpt2_types,                ONLY: tddfpt_ground_state_mos
   USE util,                            ONLY: sort
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'qs_tddfpt2_atda'

   ! number of Cartesian components of the dipole operator
   INTEGER, PARAMETER, PRIVATE          :: ndir = 3

   PUBLIC :: tddfpt_atda

CONTAINS

! **************************************************************************************************
!> \brief Computes and prints the dipoles of ATDA.
!> \param log_unit output unit
!> \param X excitation amplitudes X_µi, indexed (spin, state)
!> \param Y de-excitation amplitudes Y_µi, indexed (spin, state); used only for full TDDFT (ABBA)
!> \param evals excitation energies
!> \param gs_mos molecular orbitals of the ground state
!> \param mult multiplicity of the excited states
!> \param tddfpt_control TDDFPT control parameters
!> \param qs_env Quickstep environment
! **************************************************************************************************
   SUBROUTINE tddfpt_atda(log_unit, X, Y, evals, gs_mos, mult, tddfpt_control, qs_env)
      INTEGER, INTENT(IN)                                :: log_unit
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(IN)      :: X
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(IN)                                      :: Y
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: evals
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         INTENT(IN)                                      :: gs_mos
      INTEGER, INTENT(IN)                                :: mult
      TYPE(tddfpt2_control_type), POINTER                :: tddfpt_control
      TYPE(qs_environment_type), POINTER                 :: qs_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'tddfpt_atda'

      INTEGER                                            :: handle, nspins, nstates
      LOGICAL                                            :: has_Y
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: factor, norm2_X, norm2_Y
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: dipole_0n
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: dipole_mn
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: X_plus_Y
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_r, matrix_s

      CALL timeset(routineN, handle)

      nspins = SIZE(X, 1)
      nstates = SIZE(X, 2)
      has_Y = (tddfpt_control%tamm_dancoff_or_abba == tddfpt_abba)
      IF (has_Y) THEN
         CPASSERT(ALLOCATED(Y))
      END IF

      NULLIFY (matrix_r, matrix_s)
      CALL get_qs_env(qs_env, matrix_s=matrix_s)
      CALL create_position_operator(matrix_r, matrix_s, qs_env)

      ! |X|² and |Y|² of every state, summed over the spins
      ALLOCATE (norm2_X(nstates), norm2_Y(nstates))
      CALL squared_norms(X, matrix_s, norm2_X)
      norm2_Y(:) = 0.0_dp
      IF (has_Y) CALL squared_norms(Y, matrix_s, norm2_Y)

      ! X+Y gives the transition dipoles from the ground state
      CALL create_X_plus_Y(X, Y, has_Y, X_plus_Y)
      ALLOCATE (dipole_0n(ndir, nstates))
      CALL ground_to_excited_dipoles(X_plus_Y, gs_mos, matrix_r, mult, dipole_0n)

      ! CIS formula with X' = factor * X, or with X' = X+Y
      ALLOCATE (factor(nstates), dipole_mn(ndir, nstates, nstates))
      factor(:) = 1.0_dp
      SELECT CASE (tddfpt_control%atda_amplitudes)
      CASE (tddfpt_atda_eq19)
         factor(:) = SQRT(norm2_X + norm2_Y)
         CALL excited_to_excited_dipoles(X, factor, gs_mos, matrix_r, matrix_s, dipole_mn)
      CASE (tddfpt_atda_x)
         CALL excited_to_excited_dipoles(X, factor, gs_mos, matrix_r, matrix_s, dipole_mn)
      CASE (tddfpt_atda_unit)
         factor(:) = 1.0_dp/SQRT(norm2_X)
         CALL excited_to_excited_dipoles(X, factor, gs_mos, matrix_r, matrix_s, dipole_mn)
      CASE (tddfpt_atda_x_plus_y)
         CALL excited_to_excited_dipoles(X_plus_Y, factor, gs_mos, matrix_r, matrix_s, dipole_mn)
      CASE DEFAULT
         CPABORT("Unknown amplitudes for ATDA")
      END SELECT
      ! the average of both spins instead of their sum
      IF (tddfpt_control%atda_one_spin) dipole_mn(:, :, :) = 0.5_dp*dipole_mn

      IF (log_unit > 0) THEN
         CALL print_header(log_unit, tddfpt_control, has_Y)
         CALL print_state_norms(log_unit, norm2_X, norm2_Y, dipole_0n, evals)
         CALL print_permanent_dipoles(log_unit, evals, dipole_mn)
         CALL print_state_to_state_dipoles(log_unit, evals, dipole_mn)
         IF (tddfpt_control%atda_double_excitations) THEN
            IF (nspins == 1 .AND. mult == 3) THEN
               CALL cp_warn(__LOCATION__, "ATDA: no doubly excited states are printed, "// &
                            "product of two triplet excitations is "// &
                            "a mixture of singlet, triplet and quintet states.")
            ELSE
               CALL print_doubly_excited_states(log_unit, evals, dipole_0n)
            END IF
         END IF
         CALL m_flush(log_unit)
      END IF

      CALL cp_fm_release(X_plus_Y)
      CALL dbcsr_deallocate_matrix_set(matrix_r)
      DEALLOCATE (dipole_0n, dipole_mn, factor, norm2_X, norm2_Y)

      CALL timestop(handle)

   END SUBROUTINE tddfpt_atda

! **************************************************************************************************
!> \brief Matrix elements r_µν of the position operator (length form). ATDA does not depend on the
!>        reference point, for which the center of mass is used.
!> \param matrix_r r_µν for x, y and z, created here
!> \param matrix_s overlap matrix
!> \param qs_env Quickstep environment
! **************************************************************************************************
   SUBROUTINE create_position_operator(matrix_r, matrix_s, qs_env)
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_r, matrix_s
      TYPE(qs_environment_type), POINTER                 :: qs_env

      INTEGER                                            :: idir
      REAL(KIND=dp), DIMENSION(3)                        :: reference_point
      TYPE(cell_type), POINTER                           :: cell

      NULLIFY (cell)
      CALL get_qs_env(qs_env, cell=cell)
      IF (ANY(cell%perd /= 0)) THEN
         CALL cp_warn(__LOCATION__, &
                      "ATDA uses the length form of the dipole operator. In a periodic cell, this is "// &
                      "meaningful only for a molecule that is not cut by the boundaries of the cell.")
      END IF

      CALL dbcsr_allocate_matrix_set(matrix_r, ndir)
      DO idir = 1, ndir
         CALL dbcsr_init_p(matrix_r(idir)%matrix)
         CALL dbcsr_copy(matrix_r(idir)%matrix, matrix_s(1)%matrix)
      END DO
      CALL get_reference_point(reference_point, qs_env=qs_env, reference=use_mom_ref_com)
      CALL build_local_moment_matrix(qs_env, matrix_r, 1, ref_point=reference_point, all_images=.TRUE.)

   END SUBROUTINE create_position_operator

! **************************************************************************************************
!> \brief <V_n|S|V_n> of every state n, summed over the spins.
!> \param V vectors V_n, indexed (spin, n)
!> \param matrix_s overlap matrix
!> \param norm2 <V_n|S|V_n>
! **************************************************************************************************
   SUBROUTINE squared_norms(V, matrix_s, norm2)
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(IN)      :: V
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: norm2

      INTEGER                                            :: ispin, istate, nactive
      REAL(KIND=dp)                                      :: trace
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct
      TYPE(cp_fm_type)                                   :: S_V

      norm2(:) = 0.0_dp
      DO ispin = 1, SIZE(V, 1)
         CALL cp_fm_get_info(V(ispin, 1), matrix_struct=fm_struct, ncol_global=nactive)
         CALL cp_fm_create(S_V, fm_struct)
         DO istate = 1, SIZE(V, 2)
            CALL cp_dbcsr_sm_fm_multiply(matrix_s(1)%matrix, V(ispin, istate), S_V, ncol=nactive, &
                                         alpha=1.0_dp, beta=0.0_dp)
            CALL cp_fm_trace(V(ispin, istate), S_V, trace)
            norm2(istate) = norm2(istate) + trace
         END DO
         CALL cp_fm_release(S_V)
      END DO

   END SUBROUTINE squared_norms

! **************************************************************************************************
!> \brief X+Y, or X within the Tamm-Dancoff approximation.
!> \param X excitation amplitudes, indexed (spin, state)
!> \param Y de-excitation amplitudes, indexed (spin, state)
!> \param has_Y Y is available
!> \param X_plus_Y X+Y, created here
! **************************************************************************************************
   SUBROUTINE create_X_plus_Y(X, Y, has_Y, X_plus_Y)
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(IN)      :: X
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(IN)                                      :: Y
      LOGICAL, INTENT(IN)                                :: has_Y
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: X_plus_Y

      INTEGER                                            :: ispin, istate

      ALLOCATE (X_plus_Y(SIZE(X, 1), SIZE(X, 2)))
      DO istate = 1, SIZE(X, 2)
         DO ispin = 1, SIZE(X, 1)
            CALL cp_fm_create(X_plus_Y(ispin, istate), X(ispin, istate)%matrix_struct)
            CALL cp_fm_to_fm(X(ispin, istate), X_plus_Y(ispin, istate))
            IF (has_Y) THEN
               CALL cp_fm_scale_and_add(1.0_dp, X_plus_Y(ispin, istate), 1.0_dp, Y(ispin, istate))
            END IF
         END DO
      END DO

   END SUBROUTINE create_X_plus_Y

! **************************************************************************************************
!> \brief <0|r|n> = Σ_µi (X+Y)_µi (r C)_µi. For closed shells, the amplitudes of both spins are
!>        X/√2, which gives the prefactor √2 for singlets and zero for triplets.
!> \param X_plus_Y X+Y, indexed (spin, state)
!> \param gs_mos molecular orbitals of the ground state
!> \param matrix_r position operator
!> \param mult multiplicity of the excited states
!> \param dipole_0n <0|r|n>, indexed (direction, state)
! **************************************************************************************************
   SUBROUTINE ground_to_excited_dipoles(X_plus_Y, gs_mos, matrix_r, mult, dipole_0n)
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(IN)      :: X_plus_Y
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         INTENT(IN)                                      :: gs_mos
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_r
      INTEGER, INTENT(IN)                                :: mult
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: dipole_0n

      INTEGER                                            :: idir, ispin, istate, nactive, nspins
      REAL(KIND=dp)                                      :: trace
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct
      TYPE(cp_fm_type)                                   :: r_C

      dipole_0n(:, :) = 0.0_dp
      nspins = SIZE(X_plus_Y, 1)
      IF (nspins == 1 .AND. mult == 3) RETURN

      DO ispin = 1, nspins
         CALL cp_fm_get_info(X_plus_Y(ispin, 1), matrix_struct=fm_struct, ncol_global=nactive)
         CALL cp_fm_create(r_C, fm_struct)
         DO idir = 1, ndir
            CALL cp_dbcsr_sm_fm_multiply(matrix_r(idir)%matrix, gs_mos(ispin)%mos_active, r_C, &
                                         ncol=nactive, alpha=1.0_dp, beta=0.0_dp)
            DO istate = 1, SIZE(X_plus_Y, 2)
               CALL cp_fm_trace(X_plus_Y(ispin, istate), r_C, trace)
               dipole_0n(idir, istate) = dipole_0n(idir, istate) + trace
            END DO
         END DO
         CALL cp_fm_release(r_C)
      END DO
      IF (nspins == 1) dipole_0n(:, :) = SQRT(2.0_dp)*dipole_0n

   END SUBROUTINE ground_to_excited_dipoles

! **************************************************************************************************
!> \brief CIS formula <m|r|n> - δ_mn <0|r|0> = f_m f_n Σ_µi V^m_µi W^n_µi, with
!>        W^n = r V^n - S V^n (C^T r C). It holds for singlets and triplets of closed shells
!>        (amplitudes V/√2 of both spins) and for open shells (sum over the spins).
!> \param V X or X+Y, indexed (spin, state)
!> \param factor f_n
!> \param gs_mos molecular orbitals of the ground state
!> \param matrix_r position operator
!> \param matrix_s overlap matrix
!> \param dipole_mn <m|r|n> - δ_mn <0|r|0>, indexed (direction, m, n)
! **************************************************************************************************
   SUBROUTINE excited_to_excited_dipoles(V, factor, gs_mos, matrix_r, matrix_s, dipole_mn)
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(IN)      :: V
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: factor
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         INTENT(IN)                                      :: gs_mos
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_r, matrix_s
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(OUT)     :: dipole_mn

      CHARACTER(LEN=*), PARAMETER :: routineN = 'excited_to_excited_dipoles'

      INTEGER                                            :: handle, idir, ispin, istate, jstate, &
                                                            nactive, nao, nspins, nstates
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: trace
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct, fm_struct_occ
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: r_C, r_occ
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: S_V, W

      CALL timeset(routineN, handle)

      nspins = SIZE(V, 1)
      nstates = SIZE(V, 2)
      ALLOCATE (S_V(nspins, nstates), W(nspins, nstates), r_C(nspins), r_occ(nspins), &
                trace(nstates, nstates))

      DO ispin = 1, nspins
         NULLIFY (fm_struct, fm_struct_occ)
         CALL cp_fm_get_info(V(ispin, 1), matrix_struct=fm_struct, ncol_global=nactive)
         CALL cp_fm_struct_create(fm_struct_occ, nrow_global=nactive, ncol_global=nactive, &
                                  template_fmstruct=fm_struct)
         CALL cp_fm_create(r_occ(ispin), fm_struct_occ)
         CALL cp_fm_struct_release(fm_struct_occ)
         CALL cp_fm_create(r_C(ispin), fm_struct)
         DO istate = 1, nstates
            CALL cp_fm_create(W(ispin, istate), fm_struct)
            CALL cp_fm_create(S_V(ispin, istate), fm_struct)
            CALL cp_dbcsr_sm_fm_multiply(matrix_s(1)%matrix, V(ispin, istate), S_V(ispin, istate), &
                                         ncol=nactive, alpha=1.0_dp, beta=0.0_dp)
         END DO
      END DO

      DO idir = 1, ndir
         DO ispin = 1, nspins
            CALL cp_fm_get_info(V(ispin, 1), nrow_global=nao, ncol_global=nactive)
            ! r_ij = C^T r C
            CALL cp_dbcsr_sm_fm_multiply(matrix_r(idir)%matrix, gs_mos(ispin)%mos_active, r_C(ispin), &
                                         ncol=nactive, alpha=1.0_dp, beta=0.0_dp)
            CALL parallel_gemm('T', 'N', nactive, nactive, nao, 1.0_dp, gs_mos(ispin)%mos_active, &
                               r_C(ispin), 0.0_dp, r_occ(ispin))
            DO istate = 1, nstates
               ! W = r V - S V r_ij
               CALL cp_dbcsr_sm_fm_multiply(matrix_r(idir)%matrix, V(ispin, istate), W(ispin, istate), &
                                            ncol=nactive, alpha=1.0_dp, beta=0.0_dp)
               CALL parallel_gemm('N', 'N', nao, nactive, nactive, -1.0_dp, S_V(ispin, istate), &
                                  r_occ(ispin), 1.0_dp, W(ispin, istate))
            END DO
         END DO
         ! sum over the spins
         CALL cp_fm_contracted_trace(V, W, trace, accurate=.FALSE.)
         DO jstate = 1, nstates
            DO istate = 1, nstates
               dipole_mn(idir, istate, jstate) = 0.5_dp*factor(istate)*factor(jstate)* &
                                                 (trace(istate, jstate) + trace(jstate, istate))
            END DO
         END DO
      END DO

      CALL cp_fm_release(S_V)
      CALL cp_fm_release(W)
      CALL cp_fm_release(r_C)
      CALL cp_fm_release(r_occ)
      DEALLOCATE (trace)

      CALL timestop(handle)

   END SUBROUTINE excited_to_excited_dipoles

! **************************************************************************************************
!> \brief Prints the title and the chosen amplitudes.
!> \param log_unit output unit
!> \param tddfpt_control TDDFPT control parameters
!> \param has_Y full TDDFT instead of the Tamm-Dancoff approximation
! **************************************************************************************************
   SUBROUTINE print_header(log_unit, tddfpt_control, has_Y)
      INTEGER, INTENT(IN)                                :: log_unit
      TYPE(tddfpt2_control_type), POINTER                :: tddfpt_control
      LOGICAL, INTENT(IN)                                :: has_Y

      CHARACTER(LEN=30)                                  :: amplitudes

      SELECT CASE (tddfpt_control%atda_amplitudes)
      CASE (tddfpt_atda_eq19)
         amplitudes = "X*SQRT(|X|^2+|Y|^2)"
      CASE (tddfpt_atda_x)
         amplitudes = "X"
      CASE (tddfpt_atda_unit)
         amplitudes = "X/|X|"
      CASE (tddfpt_atda_x_plus_y)
         amplitudes = "X+Y"
      END SELECT

      WRITE (log_unit, '(/,T2,A)') "ATDA| A posteriori Tamm-Dancoff approximation"
      WRITE (log_unit, '(T2,A,T51,A30)') "ATDA| Amplitudes X'", ADJUSTR(amplitudes)
      IF (tddfpt_control%atda_one_spin) THEN
         WRITE (log_unit, '(T2,A,T73,A8)') "ATDA| Contribution of the spins", "one spin"
      ELSE
         WRITE (log_unit, '(T2,A,T71,A10)') "ATDA| Contribution of the spins", "both spins"
      END IF
      IF (.NOT. has_Y) THEN
         WRITE (log_unit, '(T2,A)') "ATDA| TAMM_DANCOFF_OR_ABBA is TAMM_DANCOFF, thus Y=0: regular formula of CIS/TDA"
      END IF

   END SUBROUTINE print_header

! **************************************************************************************************
!> \brief Prints the norms of X and Y and the transition dipoles from the ground state.
!> \param log_unit output unit
!> \param norm2_X |X|²
!> \param norm2_Y |Y|²
!> \param dipole_0n <0|r|n>
!> \param evals excitation energies
! **************************************************************************************************
   SUBROUTINE print_state_norms(log_unit, norm2_X, norm2_Y, dipole_0n, evals)
      INTEGER, INTENT(IN)                                :: log_unit
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: norm2_X, norm2_Y
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: dipole_0n
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: evals

      INTEGER                                            :: n

      WRITE (log_unit, '(/,T2,A)') "ATDA| Linear response: transition dipoles <0|r|n> from X+Y (a.u., length form)"
      WRITE (log_unit, '(T2,A,T10,A,T22,A,T30,A,T42,A,T53,A,T64,A,T74,A)') &
         "State", "E (eV)", "|X|^2", "|Y|^2", "x", "y", "z", "|<0|r|n>|"
      DO n = 1, SIZE(evals)
         WRITE (log_unit, '(T2,I5,F10.4,2F9.4,4F11.4)') n, evals(n)*evolt, norm2_X(n), norm2_Y(n), &
            dipole_0n(:, n), NORM2(dipole_0n(:, n))
      END DO

   END SUBROUTINE print_state_norms

! **************************************************************************************************
!> \brief Prints the change of the permanent dipole moment upon excitation. It contains the charge of
!>        the electron and has to be added to the dipole moment of the ground state.
!> \param log_unit output unit
!> \param evals excitation energies
!> \param dipole_mn <m|r|n> - δ_mn <0|r|0>
! **************************************************************************************************
   SUBROUTINE print_permanent_dipoles(log_unit, evals, dipole_mn)
      INTEGER, INTENT(IN)                                :: log_unit
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: evals
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: dipole_mn

      INTEGER                                            :: n

      WRITE (log_unit, '(/,T2,A)') &
         "ATDA| Dipole moment of the excited state minus that of the ground state (a.u.)"
      WRITE (log_unit, '(T2,A,T10,A,T25,A,T36,A,T47,A,T56,A)') "State", "E (eV)", "x", "y", "z", "Total"
      DO n = 1, SIZE(evals)
         WRITE (log_unit, '(T2,I5,F10.4,4F11.4)') n, evals(n)*evolt, -dipole_mn(:, n, n), &
            NORM2(dipole_mn(:, n, n))
      END DO

   END SUBROUTINE print_permanent_dipoles

! **************************************************************************************************
!> \brief Prints the transition dipoles between the excited states.
!> \param log_unit output unit
!> \param evals excitation energies
!> \param dipole_mn <m|r|n> - δ_mn <0|r|0>
! **************************************************************************************************
   SUBROUTINE print_state_to_state_dipoles(log_unit, evals, dipole_mn)
      INTEGER, INTENT(IN)                                :: log_unit
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: evals
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: dipole_mn

      INTEGER                                            :: m, n
      REAL(KIND=dp)                                      :: d, delta_e

      IF (SIZE(evals) < 2) RETURN

      WRITE (log_unit, '(/,T2,A)') "ATDA| Transition dipoles <m|r|n> between excited states (a.u.)"
      WRITE (log_unit, '(T6,A,T11,A,T15,A,T30,A,T41,A,T52,A,T58,A,T69,A)') &
         "m", "n", "dE (eV)", "x", "y", "z", "|<m|r|n>|", "Osc. str."
      DO m = 1, SIZE(evals) - 1
         DO n = m + 1, SIZE(evals)
            d = NORM2(dipole_mn(:, m, n))
            delta_e = evals(n) - evals(m)
            WRITE (log_unit, '(T2,2I5,F10.4,5F11.4)') m, n, delta_e*evolt, dipole_mn(:, m, n), d, &
               2.0_dp/3.0_dp*delta_e*d**2
         END DO
      END DO

   END SUBROUTINE print_state_to_state_dipoles

! **************************************************************************************************
!> \brief Prints the doubly excited states |mn> in the order of their energy.
!> \param log_unit output unit
!> \param evals excitation energies
!> \param dipole_0n <0|r|n>
! **************************************************************************************************
   SUBROUTINE print_doubly_excited_states(log_unit, evals, dipole_0n)
      INTEGER, INTENT(IN)                                :: log_unit
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: evals
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: dipole_0n

      INTEGER                                            :: ipair, m, n, npairs, nstates
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: indices
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: pairs
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: energies

      nstates = SIZE(evals)
      npairs = nstates*(nstates + 1)/2
      ALLOCATE (energies(npairs), indices(npairs), pairs(2, npairs))
      ipair = 0
      DO m = 1, nstates
         DO n = m, nstates
            ipair = ipair + 1
            pairs(:, ipair) = [m, n]
            energies(ipair) = evals(m) + evals(n)
         END DO
      END DO
      CALL sort(energies, npairs, indices)

      WRITE (log_unit, '(/,T2,A)') "ATDA| Doubly excited states |mn>, <m|r|mn> = <0|r|n>, <0|r|mn> = 0 (a.u.)"
      WRITE (log_unit, '(T6,A,T11,A,T16,A,T26,A,T41,A)') "m", "n", "E (eV)", "|<m|r|mn>|", "|<n|r|mn>|"
      DO ipair = 1, npairs
         m = pairs(1, indices(ipair))
         n = pairs(2, indices(ipair))
         WRITE (log_unit, '(T2,2I5,F10.4,T22,F14.4,T37,F14.4)') m, n, energies(ipair)*evolt, &
            NORM2(dipole_0n(:, n)), NORM2(dipole_0n(:, m))
      END DO

      DEALLOCATE (energies, indices, pairs)

   END SUBROUTINE print_doubly_excited_states

END MODULE qs_tddfpt2_atda
