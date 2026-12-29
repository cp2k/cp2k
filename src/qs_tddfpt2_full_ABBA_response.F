!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief TDDFPT with the matrices A and B (ABBA) for real orbitals:
!>
!>        ( A  B ) (X)       ( S  0 ) (X)
!>        ( B  A ) (Y)  =  ω ( 0 -S ) (Y)
!>
!>        The sum and the difference of the two rows are the equations that are solved:
!>
!>        (A+B) (X+Y) = ω S (X-Y)   and   (A-B) (X-Y) = ω S (X+Y)
!>
!>        with the normalisation <X|S|X> - <Y|S|Y> = 1. X_µi and Y_µi are the excitation and
!>        de-excitation amplitudes (AO µ, occupied orbital i), S is the overlap matrix.
!> \note R. E. Stratmann, G. E. Scuseria, M. J. Frisch, J. Chem. Phys. 109, 8218 (1998)
! **************************************************************************************************
MODULE qs_tddfpt2_full_ABBA_response
   USE bse_davidson,                    ONLY: abba_indefinite,&
                                              abba_ok,&
                                              solve_reduced_paired
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_control_types,                ONLY: tddfpt2_control_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_p_type,&
                                              dbcsr_type
   USE cp_dbcsr_operations,             ONLY: cp_dbcsr_sm_fm_multiply
   USE cp_external_control,             ONLY: external_control
   USE cp_fm_basic_linalg,              ONLY: cp_fm_contracted_trace,&
                                              cp_fm_frobenius_norm,&
                                              cp_fm_scale,&
                                              cp_fm_scale_and_add,&
                                              cp_fm_trace
   USE cp_fm_pool_types,                ONLY: fm_pool_create_fm,&
                                              fm_pool_give_back_fm
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_info,&
                                              cp_fm_release,&
                                              cp_fm_set_all,&
                                              cp_fm_set_submatrix,&
                                              cp_fm_to_fm,&
                                              cp_fm_type
   USE cp_log_handling,                 ONLY: cp_logger_type,&
                                              cp_to_string
   USE cp_output_handling,              ONLY: cp_iterate
   USE input_constants,                 ONLY: tddfpt_dipole_berry,&
                                              tddfpt_dipole_length,&
                                              tddfpt_dipole_scf_moment,&
                                              tddfpt_dipole_velocity,&
                                              tddfpt_dipole_velocity_old,&
                                              tddfpt_four_centre_exchange,&
                                              tddfpt_no_exchange,&
                                              tddfpt_ri_rs_exchange
   USE input_section_types,             ONLY: section_vals_type
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE machine,                         ONLY: m_flush,&
                                              m_walltime
   USE memory_utilities,                ONLY: reallocate
   USE message_passing,                 ONLY: mp_para_env_type
   USE physcon,                         ONLY: evolt
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_kernel_types,                 ONLY: kernel_env_type
   USE qs_tddfpt2_eigensolver,          ONLY: tddfpt_compute_residual_vects,&
                                              tddfpt_orthogonalize_psi1_psi0
   USE qs_tddfpt2_fhxc,                 ONLY: tddfpt_apply_hxc_kernel
   USE qs_tddfpt2_operators,            ONLY: tddfpt_apply_energy_diff,&
                                              tddfpt_apply_hfx
   USE qs_tddfpt2_restart,              ONLY: tddfpt_write_restart
   USE qs_tddfpt2_ri_rs_exchange,       ONLY: ri_rs_exchange_ABBA
   USE qs_tddfpt2_subgroups,            ONLY: tddfpt_subgroup_env_type
   USE qs_tddfpt2_types,                ONLY: tddfpt_ABBA_env_type,&
                                              tddfpt_ground_state_mos,&
                                              tddfpt_work_matrices
   USE qs_tddfpt2_utils,                ONLY: tddfpt_guess_vectors,&
                                              tddfpt_total_number_of_states
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'qs_tddfpt2_full_ABBA_response'

   ! after a restart the trial vectors are X and Y of every state; δX and δY must still fit
   INTEGER, PARAMETER, PRIVATE :: min_vectors_per_state = 4
   ! number of orbital pairs per state that are added to the start vectors in abba%X. One per state is
   ! not enough: the pairs with the lowest energy differences can lack the symmetry of one of the
   ! lowest excitations, which would then not be found
   INTEGER, PARAMETER, PRIVATE :: orbital_pairs_per_state = 2
   ! a second Gram-Schmidt orthogonalisation reduces the rounding errors of the first one
   INTEGER, PARAMETER, PRIVATE :: n_orthogonalisations = 2
   ! a vector that keeps less than this part of its norm in the orthogonalisation is treated as
   ! linearly dependent on the trial vectors; its normalisation would amplify the rounding errors by
   ! the inverse of this number
   REAL(KIND=dp), PARAMETER, PRIVATE :: linear_dependence_threshold = 1.0E-6_dp
   ! if no new trial vectors are found, the solver has failed if the norm of a δX or δY is larger than
   ! this number (the norm of X is about 1)
   REAL(KIND=dp), PARAMETER, PRIVATE :: stagnation_threshold = 1.0E-4_dp

   PUBLIC :: create_ABBA_env, ABBA_davidson_solver, transition_vectors_of_ABBA, &
             copy_Y_of_ABBA, release_ABBA_env

CONTAINS

! **************************************************************************************************
!> \brief Davidson solver for (A+B) (X+Y) = ω S (X-Y), (A-B) (X-Y) = ω S (X+Y). X and Y are expanded
!>        in the same S-orthonormal trial vectors V_k.
!> \param abba input data, trial vectors and solution
! **************************************************************************************************
   SUBROUTINE ABBA_davidson_solver(abba)
      TYPE(tddfpt_ABBA_env_type), INTENT(INOUT)          :: abba

      CHARACTER(LEN=*), PARAMETER :: routineN = 'ABBA_davidson_solver'

      INTEGER                                            :: handle, iter

      CALL timeset(routineN, handle)

      ! V_k: vectors of a restart file and occupied-virtual pairs with the lowest energy differences
      CALL start_trial_vectors(abba)

      DO
         CALL cp_iterate(abba%logger%iter_info, iter_nr_out=iter)
         abba%t_start = m_walltime()

         ! (A+B) V_k and (A-B) V_k
         CALL multiply_trial_vectors_with_ApB_and_AmB(abba)

         ! V_kᵀ (A+B) V_l and V_kᵀ (A-B) V_l
         CALL extend_reduced_ApB_and_AmB(abba)

         ! (A+B) (x+y) = ω (x-y), (A-B) (x-y) = ω (x+y) in the space of the V_k
         CALL solve_reduced_ABBA_equation(abba)

         ! X = Σ_k V_k x_k, Y = Σ_k V_k y_k
         CALL X_and_Y_from_trial_vectors(abba)

         CALL print_ABBA_iteration(abba, iter)
         CALL tddfpt_write_restart(abba%X, abba%omega, abba%gs_mos, abba%logger, &
                                   abba%tddfpt_print_section)
         IF (ABBA_iterations_finished(abba, iter)) EXIT

         ! δX = (A X + B Y - ω S X)/(e_a - e_i - ω), δY = (B X + A Y + ω S Y)/(e_a - e_i + ω)
         CALL corrections_of_X_and_Y(abba)

         ! V_k = δX, δY, orthonormalised
         CALL append_corrections_to_trial_vectors(abba)
      END DO

      CALL print_deexcitation_weights(abba)

      CALL timestop(handle)

   END SUBROUTINE ABBA_davidson_solver

! **************************************************************************************************
!> \brief Sets the input data of the ABBA solver and allocates its vectors.
!> \param abba created here
!> \param evects start vectors, S-orthonormal; excitation amplitudes X after the solver
!> \param evals excitation energies after the solver
!> \param gs_mos molecular orbitals of the ground state
!> \param tddfpt_control TDDFPT control parameters
!> \param matrix_ks Kohn-Sham matrix
!> \param matrix_s overlap matrix S
!> \param qs_env Quickstep environment
!> \param kernel_env kernel environment
!> \param sub_env parallel (sub)group environment
!> \param work_matrices work matrices of TDDFPT
!> \param logger CP2K logger
!> \param tddfpt_print_section print section of TDDFPT
!> \param iter_unit output unit of the iterations
!> \param energy_unit output unit of the energies of every iteration
! **************************************************************************************************
   SUBROUTINE create_ABBA_env(abba, evects, evals, gs_mos, tddfpt_control, matrix_ks, matrix_s, qs_env, &
                              kernel_env, sub_env, work_matrices, logger, tddfpt_print_section, &
                              iter_unit, energy_unit)
      TYPE(tddfpt_ABBA_env_type), INTENT(OUT)            :: abba
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(INOUT), &
         TARGET                                          :: evects
      REAL(KIND=dp), DIMENSION(:), INTENT(INOUT), TARGET :: evals
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         POINTER                                         :: gs_mos
      TYPE(tddfpt2_control_type), POINTER                :: tddfpt_control
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_ks
      TYPE(dbcsr_type), POINTER                          :: matrix_s
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kernel_env_type), INTENT(IN), TARGET          :: kernel_env
      TYPE(tddfpt_subgroup_env_type), INTENT(IN), TARGET :: sub_env
      TYPE(tddfpt_work_matrices), INTENT(INOUT), TARGET  :: work_matrices
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(section_vals_type), POINTER                   :: tddfpt_print_section
      INTEGER, INTENT(IN)                                :: iter_unit, energy_unit

      INTEGER                                            :: max_vectors

      abba%X => evects
      abba%omega => evals
      abba%omega(:) = 0.0_dp ! the first iteration has no excitation energies to compare with
      abba%gs_mos => gs_mos
      abba%tddfpt_control => tddfpt_control
      abba%matrix_ks => matrix_ks
      abba%matrix_s => matrix_s
      abba%qs_env => qs_env
      abba%kernel_env => kernel_env
      abba%sub_env => sub_env
      abba%work_matrices => work_matrices
      abba%logger => logger
      abba%tddfpt_print_section => tddfpt_print_section
      abba%iter_unit = iter_unit
      abba%energy_unit = energy_unit

      abba%nspins = SIZE(evects, 1)
      abba%n_states = SIZE(evects, 2)
      abba%n_orbital_pairs = tddfpt_total_number_of_states(tddfpt_control, gs_mos)
      ! at least min_vectors_per_state for every state, at most the number of all orbital pairs
      max_vectors = MAX(tddfpt_control%nkvs, min_vectors_per_state*abba%n_states)
      abba%max_vectors = INT(MIN(INT(max_vectors, int_8), abba%n_orbital_pairs))
      IF (iter_unit > 0 .AND. abba%max_vectors > tddfpt_control%nkvs) THEN
         WRITE (iter_unit, '(T2,A,T73,I8)') "TDDFPT| Max. number of Krylov space vectors raised to", &
            abba%max_vectors
      END IF

      ALLOCATE (abba%V(abba%nspins, abba%max_vectors), abba%S_V(abba%nspins, abba%max_vectors), &
                abba%ApB_V(abba%nspins, abba%max_vectors), abba%AmB_V(abba%nspins, abba%max_vectors), &
                abba%Y(abba%nspins, abba%n_states), abba%delta_X(abba%nspins, abba%n_states), &
                abba%delta_Y(abba%nspins, abba%n_states), abba%AX_plus_BY(abba%nspins, abba%n_states), &
                abba%BX_plus_AY(abba%nspins, abba%n_states), abba%omega_previous(abba%n_states), &
                abba%x_coeff(abba%max_vectors, abba%n_states), &
                abba%y_coeff(abba%max_vectors, abba%n_states))
      CALL create_vectors_like_X(abba%Y, work_matrices)
      CALL create_vectors_like_X(abba%delta_X, work_matrices)
      CALL create_vectors_like_X(abba%delta_Y, work_matrices)
      CALL create_vectors_like_X(abba%AX_plus_BY, work_matrices)
      CALL create_vectors_like_X(abba%BX_plus_AY, work_matrices)

   END SUBROUTINE create_ABBA_env

! **************************************************************************************************
!> \brief Releases everything that create_ABBA_env and the solver have allocated.
!> \param abba environment of the ABBA solver
! **************************************************************************************************
   SUBROUTINE release_ABBA_env(abba)
      TYPE(tddfpt_ABBA_env_type), INTENT(INOUT)          :: abba

      CALL release_trial_vectors(abba)
      CALL release_vectors_like_X(abba%Y, abba%work_matrices)
      CALL release_vectors_like_X(abba%delta_X, abba%work_matrices)
      CALL release_vectors_like_X(abba%delta_Y, abba%work_matrices)
      CALL release_vectors_like_X(abba%AX_plus_BY, abba%work_matrices)
      CALL release_vectors_like_X(abba%BX_plus_AY, abba%work_matrices)
      DEALLOCATE (abba%V, abba%S_V, abba%ApB_V, abba%AmB_V, abba%V_ApB_V, abba%V_AmB_V)
      DEALLOCATE (abba%Y, abba%delta_X, abba%delta_Y, abba%AX_plus_BY, abba%BX_plus_AY)
      DEALLOCATE (abba%x_coeff, abba%y_coeff, abba%omega_previous)

   END SUBROUTINE release_ABBA_env

! **************************************************************************************************
!> \brief First trial vectors: the start vectors of the Tamm-Dancoff approximation in abba%X (they can
!>        come from a restart file) and further excitations from one occupied to one virtual orbital,
!>        those with the lowest orbital energy differences.
!> \param abba environment of the ABBA solver
! **************************************************************************************************
   SUBROUTINE start_trial_vectors(abba)
      TYPE(tddfpt_ABBA_env_type), INTENT(INOUT)          :: abba

      INTEGER                                            :: n_start
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: energy_differences
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: orbital_pairs

      CALL append_orthonormal_vectors(abba, abba%X)

      n_start = MIN(orbital_pairs_per_state*abba%n_states, abba%max_vectors)
      ALLOCATE (orbital_pairs(abba%nspins, n_start), energy_differences(n_start))
      CALL tddfpt_guess_vectors(evects=orbital_pairs, evals=energy_differences, gs_mos=abba%gs_mos, &
                                log_unit=0, tddfpt_control=abba%tddfpt_control, &
                                fm_pool_ao_mo_active=abba%work_matrices%fm_pool_ao_mo_active, &
                                qs_env=abba%qs_env, nspins=abba%nspins)
      ! remove the part in the space of the occupied orbitals, to which the virtual orbitals are orthogonal
      ! only within the accuracy of the SCF
      CALL tddfpt_orthogonalize_psi1_psi0(orbital_pairs, abba%work_matrices%S_C0_C0T, abba%qs_env, &
                                          abba%gs_mos, energy_differences, abba%tddfpt_control, &
                                          abba%work_matrices%S_C0)
      ! orbital pairs that are already contained in abba%X are left out as linearly dependent
      CALL append_orthonormal_vectors(abba, orbital_pairs)
      CALL release_vectors_like_X(orbital_pairs, abba%work_matrices)

   END SUBROUTINE start_trial_vectors

! **************************************************************************************************
!> \brief Multiplies the new trial vectors V_k with A+B and A-B, formulas in multiply_batch_with_ApB_and_AmB.
!> \param abba environment of the ABBA solver
! **************************************************************************************************
   SUBROUTINE multiply_trial_vectors_with_ApB_and_AmB(abba)
      TYPE(tddfpt_ABBA_env_type), INTENT(INOUT)          :: abba

      CHARACTER(LEN=*), PARAMETER :: routineN = 'multiply_trial_vectors_with_ApB_and_AmB'

      INTEGER                                            :: first, handle, last

      CALL timeset(routineN, handle)

      ! in batches, because the work matrices of the kernel are made for n_states vectors
      DO first = abba%n_multiplied + 1, abba%n_vectors, abba%n_states
         last = MIN(first + abba%n_states - 1, abba%n_vectors)
         CALL multiply_batch_with_ApB_and_AmB(abba, abba%V(:, first:last), abba%S_V(:, first:last), &
                                              abba%ApB_V(:, first:last), abba%AmB_V(:, first:last))
      END DO

      CALL timestop(handle)

   END SUBROUTINE multiply_trial_vectors_with_ApB_and_AmB

! **************************************************************************************************
!> \brief Multiplies trial vectors V with A+B and A-B. With the transition density matrix
!>        D_µν = Σ_i V_µi C_νi, the Hartree and xc kernel K_Hxc, the exact exchange K_x (contains its sign
!>        and fraction), the Kohn-Sham matrix F and the energies e of the occupied orbitals:
!>
!>          A V = K_Hxc[D] C + K_x[D]  C + F V - S V e
!>          B V = K_Hxc[D] C + K_x[Dᵀ] C
!>
!>        and therefore, with D^± = (D ± Dᵀ)/2,
!>
!>          (A+B) V = 2 K_Hxc[D] C + 2 K_x[D^+] C + F V - S V e
!>          (A-B) V =                2 K_x[D^-] C + F V - S V e
!>
!> \param abba environment of the ABBA solver
!> \param V trial vectors, indexed (spin, vector)
!> \param S_V S V
!> \param ApB_V (A+B) V, created here
!> \param AmB_V (A-B) V, created here
! **************************************************************************************************
   SUBROUTINE multiply_batch_with_ApB_and_AmB(abba, V, S_V, ApB_V, AmB_V)
      TYPE(tddfpt_ABBA_env_type), INTENT(INOUT)          :: abba
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(IN)      :: V, S_V
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(INOUT)   :: ApB_V, AmB_V

      CALL create_vectors_like_X(ApB_V, abba%work_matrices)
      CALL create_vectors_like_X(AmB_V, abba%work_matrices)

      ! (A+B) V <- K_Hxc[D] C
      CALL tddfpt_apply_hxc_kernel(ApB_V, V, abba%tddfpt_control%do_hfx, abba%tddfpt_control, &
                                   abba%qs_env, abba%kernel_env, abba%sub_env, abba%work_matrices)

      ! (A+B) V += K_x[D^+] C and (A-B) V <- K_x[D^-] C
      CALL add_exact_exchange(abba, V, ApB_V, AmB_V)

      ! prefactor 2 of K_Hxc and K_x
      CALL scale_vectors(2.0_dp, ApB_V)
      CALL scale_vectors(2.0_dp, AmB_V)

      ! += F V - S V e for both
      CALL tddfpt_apply_energy_diff(ApB_V, V, S_V, abba%gs_mos, abba%matrix_ks, abba%tddfpt_control)
      CALL tddfpt_apply_energy_diff(AmB_V, V, S_V, abba%gs_mos, abba%matrix_ks, abba%tddfpt_control)

   END SUBROUTINE multiply_batch_with_ApB_and_AmB

! **************************************************************************************************
!> \brief Adds K_x[D^+] C to (A+B) V and K_x[D^-] C to (A-B) V; nothing without exact exchange.
!> \param abba environment of the ABBA solver
!> \param V trial vectors
!> \param ApB_V (A+B) V (modified on exit)
!> \param AmB_V (A-B) V (modified on exit)
! **************************************************************************************************
   SUBROUTINE add_exact_exchange(abba, V, ApB_V, AmB_V)
      TYPE(tddfpt_ABBA_env_type), INTENT(INOUT)          :: abba
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(IN)      :: V
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(INOUT)   :: ApB_V, AmB_V

      ASSOCIATE (work => abba%work_matrices)
         SELECT CASE (abba%tddfpt_control%exact_exchange)
         CASE (tddfpt_no_exchange)
            ! nothing to add
         CASE (tddfpt_four_centre_exchange)
            CALL tddfpt_apply_hfx(ApB_V, V, abba%gs_mos, abba%tddfpt_control%do_admm, abba%qs_env, &
                                  sign_of_transpose=1.0_dp, work_matrices=work)
            CALL tddfpt_apply_hfx(AmB_V, V, abba%gs_mos, abba%tddfpt_control%do_admm, abba%qs_env, &
                                  sign_of_transpose=-1.0_dp, work_matrices=work)
         CASE (tddfpt_ri_rs_exchange)
            CALL ri_rs_exchange_ABBA(work%ri_rs_exchange, V, ApB_V, AmB_V)
         END SELECT
      END ASSOCIATE

   END SUBROUTINE add_exact_exchange

! **************************************************************************************************
!> \brief Extends V_kᵀ (A+B) V_l and V_kᵀ (A-B) V_l by the new trial vectors.
!> \param abba environment of the ABBA solver
! **************************************************************************************************
   SUBROUTINE extend_reduced_ApB_and_AmB(abba)
      TYPE(tddfpt_ABBA_env_type), INTENT(INOUT)          :: abba

      ASSOCIATE (V => abba%V(:, 1:abba%n_vectors))
         CALL extend_reduced_matrix(abba%V_ApB_V, V, abba%ApB_V(:, 1:abba%n_vectors), abba%n_multiplied)
         CALL extend_reduced_matrix(abba%V_AmB_V, V, abba%AmB_V(:, 1:abba%n_vectors), abba%n_multiplied)
      END ASSOCIATE
      ! only now, because both calls need the number of vectors that the reduced matrices contained before
      abba%n_multiplied = abba%n_vectors

   END SUBROUTINE extend_reduced_ApB_and_AmB

! **************************************************************************************************
!> \brief Extends the reduced matrix V_kᵀ M V_l of a symmetric matrix M by the rows and columns of the
!>        new trial vectors.
!> \param reduced_matrix V_kᵀ M V_l (modified on exit)
!> \param V all trial vectors V_k, indexed (spin, k)
!> \param M_V M V_k
!> \param n_old number of trial vectors that the reduced matrix already contains
! **************************************************************************************************
   SUBROUTINE extend_reduced_matrix(reduced_matrix, V, M_V, n_old)
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: reduced_matrix
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(IN)      :: V, M_V
      INTEGER, INTENT(IN)                                :: n_old

      INTEGER                                            :: n
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: new_rows

      n = SIZE(V, 2)
      IF (n == n_old) RETURN
      CALL reallocate(reduced_matrix, 1, n, 1, n)
      ALLOCATE (new_rows(n - n_old, n))
      CALL cp_fm_contracted_trace(M_V(:, n_old + 1:n), V, new_rows, accurate=.FALSE.)
      reduced_matrix(n_old + 1:n, :) = new_rows
      reduced_matrix(:, n_old + 1:n) = TRANSPOSE(new_rows)

   END SUBROUTINE extend_reduced_matrix

! **************************************************************************************************
!> \brief Solves (A+B) (x+y) = ω (x-y), (A-B) (x-y) = ω (x+y) with (x+y)ᵀ (x-y) = 1 in the space of
!>        the trial vectors, with the routine of the Bethe-Salpeter equation.
!> \param abba environment of the ABBA solver
! **************************************************************************************************
   SUBROUTINE solve_reduced_ABBA_equation(abba)
      TYPE(tddfpt_ABBA_env_type), INTENT(INOUT)          :: abba

      CHARACTER(LEN=*), PARAMETER :: routineN = 'solve_reduced_ABBA_equation'

      INTEGER                                            :: handle, status
      REAL(KIND=dp)                                      :: lowest_eigenvalue_AmB
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: x_minus_y, x_plus_y
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_type)                                   :: fm_AmB, fm_ApB
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      CALL get_qs_env(abba%qs_env, blacs_env=blacs_env, para_env=para_env)
      CALL distribute_reduced_matrix(abba%V_ApB_V, blacs_env, fm_ApB)
      CALL distribute_reduced_matrix(abba%V_AmB_V, blacs_env, fm_AmB)

      abba%omega_previous(:) = abba%omega
      ALLOCATE (x_plus_y(abba%n_vectors, abba%n_states), x_minus_y(abba%n_vectors, abba%n_states))
      status = abba_ok
      ! gives first x+y, then x-y
      CALL solve_reduced_paired(fm_ApB, fm_AmB, abba%n_vectors, abba%n_states, para_env, abba%omega, &
                                x_plus_y, x_minus_y, lowest_eigenvalue_AmB, status, blacs_env)
      IF (status == abba_indefinite) THEN
         CALL cp_abort(__LOCATION__, &
                       "TDDFPT with TAMM_DANCOFF_OR_ABBA ABBA: the matrix A-B is not positive definite, "// &
                       "its lowest eigenvalue in the space of the trial vectors is "// &
                       cp_to_string(lowest_eigenvalue_AmB*evolt)//" eV. Possible reasons are an "// &
                       "unstable or degenerate ground state, or trial vectors that lost their "// &
                       "orthonormality.")
      END IF
      abba%x_coeff(1:abba%n_vectors, :) = 0.5_dp*(x_plus_y + x_minus_y)
      abba%y_coeff(1:abba%n_vectors, :) = 0.5_dp*(x_plus_y - x_minus_y)
      abba%largest_change_of_omega = MAXVAL(ABS(abba%omega - abba%omega_previous))

      CALL cp_fm_release(fm_ApB)
      CALL cp_fm_release(fm_AmB)

      CALL timestop(handle)

   END SUBROUTINE solve_reduced_ABBA_equation

! **************************************************************************************************
!> \brief Creates a distributed matrix with the elements of a reduced matrix.
!> \param reduced_matrix V_kᵀ (A+B) V_l or V_kᵀ (A-B) V_l, complete on every process
!> \param blacs_env process grid
!> \param fm the distributed matrix, created here
! **************************************************************************************************
   SUBROUTINE distribute_reduced_matrix(reduced_matrix, blacs_env, fm)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: reduced_matrix
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_type), INTENT(OUT)                      :: fm

      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct

      CALL cp_fm_struct_create(fm_struct, context=blacs_env, nrow_global=SIZE(reduced_matrix, 1), &
                               ncol_global=SIZE(reduced_matrix, 2))
      CALL cp_fm_create(fm, fm_struct)
      CALL cp_fm_struct_release(fm_struct)
      CALL cp_fm_set_submatrix(fm, reduced_matrix)

   END SUBROUTINE distribute_reduced_matrix

! **************************************************************************************************
!> \brief X = Σ_k V_k x_k and Y = Σ_k V_k y_k for all states.
!> \param abba environment of the ABBA solver
! **************************************************************************************************
   SUBROUTINE X_and_Y_from_trial_vectors(abba)
      TYPE(tddfpt_ABBA_env_type), INTENT(INOUT)          :: abba

      ASSOCIATE (n => abba%n_vectors)
         CALL trial_vectors_times_coefficients(abba%V(:, 1:n), abba%x_coeff(1:n, :), 0.0_dp, abba%X)
         CALL trial_vectors_times_coefficients(abba%V(:, 1:n), abba%y_coeff(1:n, :), 0.0_dp, abba%Y)
      END ASSOCIATE

   END SUBROUTINE X_and_Y_from_trial_vectors

! **************************************************************************************************
!> \brief Prints the excitation energies and the convergence of an iteration.
!> \param abba environment of the ABBA solver
!> \param iter number of the iteration
! **************************************************************************************************
   SUBROUTINE print_ABBA_iteration(abba, iter)
      TYPE(tddfpt_ABBA_env_type), INTENT(IN)             :: abba
      INTEGER, INTENT(IN)                                :: iter

      INTEGER                                            :: istate, n_converged

      IF (abba%energy_unit > 0) THEN
         WRITE (abba%energy_unit, '(/,4X,A,T14,A,T36,A)') &
            "State", "Exc. energy (eV)", "Convergence (eV)"
         DO istate = 1, abba%n_states
            WRITE (abba%energy_unit, '(1X,I8,T12,F14.7,T38,ES11.4)') istate, abba%omega(istate)*evolt, &
               (abba%omega(istate) - abba%omega_previous(istate))*evolt
         END DO
         WRITE (abba%energy_unit, *)
         CALL m_flush(abba%energy_unit)
      END IF
      IF (abba%iter_unit > 0) THEN
         n_converged = COUNT(ABS(abba%omega - abba%omega_previous) <= abba%tddfpt_control%conv)
         WRITE (abba%iter_unit, '(T7,I8,T24,F7.1,T40,ES11.4,T66,I8)') &
            iter, m_walltime() - abba%t_start, abba%largest_change_of_omega, n_converged
         CALL m_flush(abba%iter_unit)
      END IF

   END SUBROUTINE print_ABBA_iteration

! **************************************************************************************************
!> \brief Whether the iterations end: the excitation energies are converged, MAX_ITER is reached, or
!>        WALLTIME or an EXIT file ends the calculation (the last X and Y are still analysed).
!> \param abba environment of the ABBA solver
!> \param iter number of the iteration
!> \return the iterations end
! **************************************************************************************************
   FUNCTION ABBA_iterations_finished(abba, iter) RESULT(finished)
      TYPE(tddfpt_ABBA_env_type), INTENT(IN)             :: abba
      INTEGER, INTENT(IN)                                :: iter
      LOGICAL                                            :: finished

      LOGICAL                                            :: should_stop

      CALL external_control(should_stop, "TDDFPT", target_time=abba%qs_env%target_time, &
                            start_time=abba%qs_env%start_time)
      finished = (iter > 1 .AND. abba%largest_change_of_omega <= abba%tddfpt_control%conv) .OR. &
                 iter >= abba%tddfpt_control%niters .OR. should_stop

   END FUNCTION ABBA_iterations_finished

! **************************************************************************************************
!> \brief Corrections of X and Y: the residuals of the two rows of the TDDFPT equation, divided by the
!>        orbital energy differences minus or plus ω:
!>
!>        δX = (A X + B Y - ω S X)/(e_a - e_i - ω),   δY = (B X + A Y + ω S Y)/(e_a - e_i + ω)
!>
!> \param abba environment of the ABBA solver
! **************************************************************************************************
   SUBROUTINE corrections_of_X_and_Y(abba)
      TYPE(tddfpt_ABBA_env_type), INTENT(INOUT)          :: abba

      CHARACTER(LEN=*), PARAMETER :: routineN = 'corrections_of_X_and_Y'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      ! A X + B Y and B X + A Y
      CALL multiply_X_and_Y_with_A_and_B(abba)

      ! δX = (A X + B Y - ω S X)/(e_a - e_i - ω)
      CALL residual_over_energy_differences(abba, abba%X, abba%AX_plus_BY, abba%omega, abba%delta_X)

      ! δY = (B X + A Y + ω S Y)/(e_a - e_i + ω)
      CALL residual_over_energy_differences(abba, abba%Y, abba%BX_plus_AY, -abba%omega, abba%delta_Y)

      CALL timestop(handle)

   END SUBROUTINE corrections_of_X_and_Y

! **************************************************************************************************
!> \brief Computes A X + B Y and B X + A Y from the products of the trial vectors with A+B and A-B:
!>
!>        A X + B Y = [(A+B) (X+Y) + (A-B) (X-Y)]/2,   B X + A Y = [(A+B) (X+Y) - (A-B) (X-Y)]/2
!>
!>        with (A+B) (X+Y) = Σ_k (A+B) V_k (x+y)_k and (A-B) (X-Y) = Σ_k (A-B) V_k (x-y)_k.
!> \param abba environment of the ABBA solver
! **************************************************************************************************
   SUBROUTINE multiply_X_and_Y_with_A_and_B(abba)
      TYPE(tddfpt_ABBA_env_type), INTENT(INOUT)          :: abba

      INTEGER                                            :: ispin, istate

      ASSOCIATE (n => abba%n_vectors, P => abba%AX_plus_BY, M => abba%BX_plus_AY)
         ! P = (A+B) (X+Y)/2 and M = (A-B) (X-Y)/2
         CALL trial_vectors_times_coefficients(abba%ApB_V(:, 1:n), &
                                               0.5_dp*(abba%x_coeff(1:n, :) + abba%y_coeff(1:n, :)), 0.0_dp, P)
         CALL trial_vectors_times_coefficients(abba%AmB_V(:, 1:n), &
                                               0.5_dp*(abba%x_coeff(1:n, :) - abba%y_coeff(1:n, :)), 0.0_dp, M)
         DO istate = 1, abba%n_states
            DO ispin = 1, abba%nspins
               ! A X + B Y = P + M
               CALL cp_fm_scale_and_add(1.0_dp, P(ispin, istate), 1.0_dp, M(ispin, istate))
               ! B X + A Y = P - M = (P + M) - 2 M
               CALL cp_fm_scale_and_add(-2.0_dp, M(ispin, istate), 1.0_dp, P(ispin, istate))
            END DO
         END DO
      END ASSOCIATE

   END SUBROUTINE multiply_X_and_Y_with_A_and_B

! **************************************************************************************************
!> \brief δZ = (M_Z - λ S Z)/(e_a - e_i - λ), projected on the virtual orbitals, for Z = X with λ = ω and for
!>        Z = Y with λ = -ω.
!> \param abba environment of the ABBA solver
!> \param Z X or Y
!> \param M_Z A X + B Y or B X + A Y
!> \param lambda ω or -ω
!> \param delta_Z δX or δY, the matrix elements are overwritten
! **************************************************************************************************
   SUBROUTINE residual_over_energy_differences(abba, Z, M_Z, lambda, delta_Z)
      TYPE(tddfpt_ABBA_env_type), INTENT(IN)             :: abba
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(IN)      :: Z, M_Z
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: lambda
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(IN)      :: delta_Z

      CALL tddfpt_compute_residual_vects(residual_vects=delta_Z, evals=lambda, ritz_vects=Z, &
                                         Aop_ritz=M_Z, gs_mos=abba%gs_mos, matrix_s=abba%matrix_s, &
                                         tddfpt_control=abba%tddfpt_control)
      ! project on the virtual orbitals
      CALL tddfpt_orthogonalize_psi1_psi0(delta_Z, abba%work_matrices%S_C0_C0T, abba%qs_env, &
                                          abba%gs_mos, lambda, abba%tddfpt_control, &
                                          abba%work_matrices%S_C0)

   END SUBROUTINE residual_over_energy_differences

! **************************************************************************************************
!> \brief Appends δX and δY to the trial vectors.
!> \param abba environment of the ABBA solver
! **************************************************************************************************
   SUBROUTINE append_corrections_to_trial_vectors(abba)
      TYPE(tddfpt_ABBA_env_type), INTENT(INOUT)          :: abba

      INTEGER                                            :: n_vectors_before

      ! without space for δX and δY: V_k = X, Y, orthonormalised
      CALL restart_from_X_and_Y_if_full(abba)
      n_vectors_before = abba%n_vectors

      ! V_k = δX, δY, orthonormalised
      CALL append_orthonormal_vectors(abba, abba%delta_X)
      CALL append_orthonormal_vectors(abba, abba%delta_Y)

      IF (abba%n_vectors == n_vectors_before) CALL abort_if_iterations_stagnate(abba)

   END SUBROUTINE append_corrections_to_trial_vectors

! **************************************************************************************************
!> \brief Replaces the trial vectors by X and Y of all states if there is no space for δX and δY.
!> \param abba environment of the ABBA solver
! **************************************************************************************************
   SUBROUTINE restart_from_X_and_Y_if_full(abba)
      TYPE(tddfpt_ABBA_env_type), INTENT(INOUT)          :: abba

      ! δX and δY fit
      IF (abba%n_vectors + 2*abba%n_states <= abba%max_vectors) RETURN
      ! there is space for all orbital pairs, thus for all linearly independent vectors
      IF (abba%max_vectors == abba%n_orbital_pairs) RETURN

      IF (abba%iter_unit > 0) THEN
         WRITE (abba%iter_unit, '(1X,25("-"),1X,A,1X,25("-"))') "Restart Davidson iterations"
      END IF
      CALL release_trial_vectors(abba)
      CALL append_orthonormal_vectors(abba, abba%X)
      CALL append_orthonormal_vectors(abba, abba%Y)

   END SUBROUTINE restart_from_X_and_Y_if_full

! **************************************************************************************************
!> \brief Called if all δX and δY are linear combinations of the trial vectors, so that ω does not
!>        change any more. This is the converged solution if δX and δY are zero within rounding
!>        errors or if the trial vectors span all orbital pairs; otherwise the solver has failed.
!> \param abba environment of the ABBA solver
! **************************************************************************************************
   SUBROUTINE abort_if_iterations_stagnate(abba)
      TYPE(tddfpt_ABBA_env_type), INTENT(IN)             :: abba

      INTEGER                                            :: ispin, istate
      REAL(KIND=dp)                                      :: largest_norm

      ! the trial vectors span all orbital pairs
      IF (abba%n_vectors == abba%n_orbital_pairs) RETURN

      largest_norm = 0.0_dp
      DO istate = 1, abba%n_states
         DO ispin = 1, abba%nspins
            largest_norm = MAX(largest_norm, cp_fm_frobenius_norm(abba%delta_X(ispin, istate)), &
                               cp_fm_frobenius_norm(abba%delta_Y(ispin, istate)))
         END DO
      END DO
      IF (largest_norm > stagnation_threshold) THEN
         CALL cp_abort(__LOCATION__, &
                       "The Davidson solver of TDDFPT finds no new trial vectors, "// &
                       "but the excitations are not converged. Another NSTATES gives other start vectors "// &
                       "and may help.")
      END IF

   END SUBROUTINE abort_if_iterations_stagnate

! **************************************************************************************************
!> \brief Appends vectors q to the S-orthonormal trial vectors V_k: Gram-Schmidt orthogonalisation
!>        q - Σ_k V_k <V_k|S|q>, done twice against rounding errors, and normalisation. Vectors that
!>        depend linearly on the V_k are left out, e.g. δY if Y is already converged or if δX and δY
!>        are nearly parallel.
!> \param abba environment of the ABBA solver
!> \param vectors vectors q, indexed (spin, vector)
! **************************************************************************************************
   SUBROUTINE append_orthonormal_vectors(abba, vectors)
      TYPE(tddfpt_ABBA_env_type), INTENT(INOUT)          :: abba
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(IN)      :: vectors

      CHARACTER(LEN=*), PARAMETER :: routineN = 'append_orthonormal_vectors'

      INTEGER                                            :: handle, i_orth, ispin, ivect, k
      REAL(KIND=dp)                                      :: norm, norm_before

      CALL timeset(routineN, handle)

      DO ivect = 1, SIZE(vectors, 2)
         IF (abba%n_vectors == abba%max_vectors) EXIT
         k = abba%n_vectors + 1
         ASSOCIATE (V => abba%V(:, 1:k - 1), S_V => abba%S_V(:, 1:k - 1), &
                    q => abba%V(:, k:k), S_q => abba%S_V(:, k:k))
            CALL create_vectors_like_X(q, abba%work_matrices)
            CALL create_vectors_like_X(S_q, abba%work_matrices)
            DO ispin = 1, abba%nspins
               CALL cp_fm_to_fm(vectors(ispin, ivect), q(ispin, 1))
            END DO

            CALL S_times_vector_and_norm(abba%matrix_s, q(:, 1), S_q(:, 1), norm_before)
            DO i_orth = 1, n_orthogonalisations
               CALL subtract_projection_on_trial_vectors(V, S_V, q)
            END DO
            CALL S_times_vector_and_norm(abba%matrix_s, q(:, 1), S_q(:, 1), norm)

            IF (norm > linear_dependence_threshold*norm_before) THEN
               CALL scale_vectors(1.0_dp/norm, q)
               CALL scale_vectors(1.0_dp/norm, S_q)
               abba%n_vectors = k
            ELSE
               CALL release_vectors_like_X(q, abba%work_matrices)
               CALL release_vectors_like_X(S_q, abba%work_matrices)
            END IF
         END ASSOCIATE
      END DO

      CALL timestop(handle)

   END SUBROUTINE append_orthonormal_vectors

! **************************************************************************************************
!> \brief q <- q - Σ_k V_k <V_k|S|q>
!> \param V S-orthonormal trial vectors V_k, indexed (spin, k)
!> \param S_V S V_k
!> \param q vector q, indexed (spin, 1) (modified on exit)
! **************************************************************************************************
   SUBROUTINE subtract_projection_on_trial_vectors(V, S_V, q)
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(IN)      :: V, S_V
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(INOUT)   :: q

      REAL(KIND=dp), DIMENSION(SIZE(V, 2), 1)            :: overlap

      IF (SIZE(V, 2) == 0) RETURN ! the first trial vector
      CALL cp_fm_contracted_trace(S_V, q, overlap, accurate=.FALSE.)
      CALL trial_vectors_times_coefficients(V, -overlap, 1.0_dp, q)

   END SUBROUTINE subtract_projection_on_trial_vectors

! **************************************************************************************************
!> \brief Computes S q and the norm <q|S|q>^(1/2) of a vector.
!> \param matrix_s overlap matrix S
!> \param vector vector q, indexed (spin)
!> \param S_vector S q (modified on exit)
!> \param norm <q|S|q>^(1/2), all spins
! **************************************************************************************************
   SUBROUTINE S_times_vector_and_norm(matrix_s, vector, S_vector, norm)
      TYPE(dbcsr_type), POINTER                          :: matrix_s
      TYPE(cp_fm_type), DIMENSION(:), INTENT(IN)         :: vector
      TYPE(cp_fm_type), DIMENSION(:), INTENT(INOUT)      :: S_vector
      REAL(KIND=dp), INTENT(OUT)                         :: norm

      INTEGER                                            :: ispin, nactive
      REAL(KIND=dp), DIMENSION(SIZE(vector))             :: norm_squared

      DO ispin = 1, SIZE(vector)
         CALL cp_fm_get_info(vector(ispin), ncol_global=nactive)
         CALL cp_dbcsr_sm_fm_multiply(matrix_s, vector(ispin), S_vector(ispin), ncol=nactive)
      END DO
      CALL cp_fm_trace(vector, S_vector, norm_squared, accurate=.FALSE.)
      norm = SQRT(MAX(SUM(norm_squared), 0.0_dp))

   END SUBROUTINE S_times_vector_and_norm

! **************************************************************************************************
!> \brief W_n = β W_n + Σ_k V_k c_kn
!> \param V vectors V_k, indexed (spin, k)
!> \param coefficients c_kn
!> \param beta β
!> \param W vectors W_n, indexed (spin, n) (modified on exit)
! **************************************************************************************************
   SUBROUTINE trial_vectors_times_coefficients(V, coefficients, beta, W)
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(IN)      :: V
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: coefficients
      REAL(KIND=dp), INTENT(IN)                          :: beta
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(INOUT)   :: W

      INTEGER                                            :: ispin, k, n

!$OMP PARALLEL DO DEFAULT(NONE) PRIVATE(ispin, k, n) COLLAPSE(2) SHARED(beta, V, coefficients, W)
      DO n = 1, SIZE(W, 2)
         DO ispin = 1, SIZE(W, 1)
            CALL cp_fm_scale(beta, W(ispin, n))
            DO k = 1, SIZE(V, 2)
               CALL cp_fm_scale_and_add(1.0_dp, W(ispin, n), coefficients(k, n), V(ispin, k))
            END DO
         END DO
      END DO
!$OMP END PARALLEL DO

   END SUBROUTINE trial_vectors_times_coefficients

! **************************************************************************************************
!> \brief a_n <- factor a_n
!> \param factor factor
!> \param a vectors a_n, indexed (spin, n) (modified on exit)
! **************************************************************************************************
   SUBROUTINE scale_vectors(factor, a)
      REAL(KIND=dp), INTENT(IN)                          :: factor
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(INOUT)   :: a

      INTEGER                                            :: ispin, n

      DO n = 1, SIZE(a, 2)
         DO ispin = 1, SIZE(a, 1)
            CALL cp_fm_scale(factor, a(ispin, n))
         END DO
      END DO

   END SUBROUTINE scale_vectors

! **************************************************************************************************
!> \brief Creates vectors in the shape of X_µi with the matrix pools of TDDFPT, all elements zero.
!> \param vectors vectors, indexed (spin, vector)
!> \param work_matrices contains the matrix pools
! **************************************************************************************************
   SUBROUTINE create_vectors_like_X(vectors, work_matrices)
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(INOUT)   :: vectors
      TYPE(tddfpt_work_matrices), INTENT(IN)             :: work_matrices

      INTEGER                                            :: ispin, ivect

      DO ivect = 1, SIZE(vectors, 2)
         DO ispin = 1, SIZE(vectors, 1)
            CALL fm_pool_create_fm(work_matrices%fm_pool_ao_mo_active(ispin)%pool, vectors(ispin, ivect))
            CALL cp_fm_set_all(vectors(ispin, ivect), 0.0_dp)
         END DO
      END DO

   END SUBROUTINE create_vectors_like_X

! **************************************************************************************************
!> \brief Gives vectors back to the matrix pools of TDDFPT.
!> \param vectors vectors, indexed (spin, vector)
!> \param work_matrices contains the matrix pools
! **************************************************************************************************
   SUBROUTINE release_vectors_like_X(vectors, work_matrices)
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(INOUT)   :: vectors
      TYPE(tddfpt_work_matrices), INTENT(IN)             :: work_matrices

      INTEGER                                            :: ispin, ivect

      DO ivect = 1, SIZE(vectors, 2)
         DO ispin = 1, SIZE(vectors, 1)
            CALL fm_pool_give_back_fm(work_matrices%fm_pool_ao_mo_active(ispin)%pool, &
                                      vectors(ispin, ivect))
         END DO
      END DO

   END SUBROUTINE release_vectors_like_X

! **************************************************************************************************
!> \brief Gives all trial vectors V_k, S V_k, (A+B) V_k and (A-B) V_k back to the matrix pools.
!> \param abba environment of the ABBA solver
! **************************************************************************************************
   SUBROUTINE release_trial_vectors(abba)
      TYPE(tddfpt_ABBA_env_type), INTENT(INOUT)          :: abba

      CALL release_vectors_like_X(abba%V(:, 1:abba%n_vectors), abba%work_matrices)
      CALL release_vectors_like_X(abba%S_V(:, 1:abba%n_vectors), abba%work_matrices)
      CALL release_vectors_like_X(abba%ApB_V(:, 1:abba%n_multiplied), abba%work_matrices)
      CALL release_vectors_like_X(abba%AmB_V(:, 1:abba%n_multiplied), abba%work_matrices)
      abba%n_vectors = 0
      abba%n_multiplied = 0

   END SUBROUTINE release_trial_vectors

! **************************************************************************************************
!> \brief Prints the weight of the de-excitations <Y|S|Y> = Σ_k y_k² of every state.
!> \param abba environment of the ABBA solver
! **************************************************************************************************
   SUBROUTINE print_deexcitation_weights(abba)
      TYPE(tddfpt_ABBA_env_type), INTENT(IN)             :: abba

      INTEGER                                            :: istate

      IF (abba%iter_unit > 0) THEN
         WRITE (abba%iter_unit, '(/,T2,A)') &
            "TDDFPT| State number and weight of the de-excitations <Y|S|Y>, with <X|S|X> - <Y|S|Y> = 1"
         DO istate = 1, abba%n_states
            WRITE (abba%iter_unit, '(T2,A,I8,T71,F10.6)') "TDDFPT|", istate, &
               SUM(abba%y_coeff(1:abba%n_vectors, istate)**2)
         END DO
         WRITE (abba%iter_unit, '(T2,A)') &
            "TDDFPT| The excitation analysis and the natural transition orbitals contain only X"
      END IF

   END SUBROUTINE print_deexcitation_weights

! **************************************************************************************************
!> \brief Vectors for the transition dipoles. The matrix elements of the position operator r and of the
!>        Berry phase are symmetric, <0|r|n> = Σ_ai r_ai (X+Y)_ai; those of the gradient are
!>        antisymmetric, <0|∇|n> = Σ_ai ∇_ai (X-Y)_ai (velocity form). The old velocity form uses
!>        ∇_ai/(e_a - e_i) in place of r_ai, thus X+Y.
!> \param abba environment of the ABBA solver
!> \param X_plus_or_minus_Y X+Y or X-Y, indexed (spin, state), created here
! **************************************************************************************************
   SUBROUTINE transition_vectors_of_ABBA(abba, X_plus_or_minus_Y)
      TYPE(tddfpt_ABBA_env_type), INTENT(IN)             :: abba
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: X_plus_or_minus_Y

      INTEGER                                            :: ispin, istate
      REAL(KIND=dp)                                      :: sign_of_Y

      SELECT CASE (abba%tddfpt_control%dipole_form)
      CASE (tddfpt_dipole_berry, tddfpt_dipole_length, tddfpt_dipole_velocity_old, &
            tddfpt_dipole_scf_moment)
         sign_of_Y = 1.0_dp
      CASE (tddfpt_dipole_velocity)
         sign_of_Y = -1.0_dp
      CASE DEFAULT
         CPABORT("Unknown form of the dipole operator")
      END SELECT

      ALLOCATE (X_plus_or_minus_Y(abba%nspins, abba%n_states))
      DO istate = 1, abba%n_states
         DO ispin = 1, abba%nspins
            CALL cp_fm_create(X_plus_or_minus_Y(ispin, istate), abba%X(ispin, istate)%matrix_struct)
            CALL cp_fm_to_fm(abba%X(ispin, istate), X_plus_or_minus_Y(ispin, istate))
            CALL cp_fm_scale_and_add(1.0_dp, X_plus_or_minus_Y(ispin, istate), sign_of_Y, abba%Y(ispin, istate))
         END DO
      END DO

   END SUBROUTINE transition_vectors_of_ABBA

! **************************************************************************************************
!> \brief Copies the de-excitation amplitudes Y, which are needed after the release of the solver.
!> \param abba environment of the ABBA solver
!> \param Y de-excitation amplitudes, indexed (spin, state), created here
! **************************************************************************************************
   SUBROUTINE copy_Y_of_ABBA(abba, Y)
      TYPE(tddfpt_ABBA_env_type), INTENT(IN)             :: abba
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: Y

      INTEGER                                            :: ispin, istate

      ALLOCATE (Y(abba%nspins, abba%n_states))
      DO istate = 1, abba%n_states
         DO ispin = 1, abba%nspins
            CALL cp_fm_create(Y(ispin, istate), abba%Y(ispin, istate)%matrix_struct)
            CALL cp_fm_to_fm(abba%Y(ispin, istate), Y(ispin, istate))
         END DO
      END DO

   END SUBROUTINE copy_Y_of_ABBA

END MODULE qs_tddfpt2_full_ABBA_response
