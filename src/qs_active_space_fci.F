!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Local FCI solver interface for active-space embedding.
! **************************************************************************************************
MODULE qs_active_space_fci
   USE ISO_C_BINDING, ONLY: C_PTR, C_NULL_PTR
#if defined(__LIBFCI_ENSEMBLE)
   USE ISO_C_BINDING, ONLY: C_F_POINTER, C_ASSOCIATED
#if defined(__HAS_IEEE_EXCEPTIONS)
   USE ieee_exceptions, ONLY: ieee_divide_by_zero, ieee_get_status, ieee_invalid, &
                              ieee_set_halting_mode, ieee_set_status, ieee_status_type
#endif
#endif
#if defined(__LIBFCI)
   USE ISO_C_BINDING, ONLY: C_CHAR, &
                            C_DOUBLE, &
                            C_INT, &
                            C_NULL_CHAR
#endif
   USE kinds, ONLY: dp
   USE message_passing, ONLY: mp_para_env_type
   USE qs_active_space_types, ONLY: active_space_type
#if defined(__LIBFCI)
   USE qs_active_space_utils, ONLY: eri_to_array, &
                                    subspace_matrix_to_array
#endif
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'qs_active_space_fci'

   TYPE, PUBLIC :: fci_ensemble_type
      TYPE(C_PTR) :: ctx = C_NULL_PTR
      REAL(KIND=dp) :: gap = 0.0_dp, width = 0.0_dp, residual = 0.0_dp
      LOGICAL :: verified = .FALSE.
      INTEGER :: cluster_size = 0
      REAL(KIND=dp), DIMENSION(:), ALLOCATABLE :: weights
   END TYPE fci_ensemble_type

   PUBLIC :: solve_active_space_fci, solve_fci_ensemble, release_fci_ensemble

#if defined(__LIBFCI)
   INTERFACE
      FUNCTION libfci_solve(nspins, norb, nelec, ms2, h1_a, h1_b, eri_aa, eri_ab, eri_bb, &
                            max_iter, threshold, pspace, project_spin, verbose, energy, &
                            rdm1_a, rdm1_b, err_msg, err_msg_len) RESULT(status) &
         BIND(C, name="libfci_solve")
         IMPORT :: C_CHAR, C_DOUBLE, C_INT
         INTEGER(C_INT), VALUE                         :: nspins, norb, nelec, ms2
         REAL(C_DOUBLE), DIMENSION(*), INTENT(IN)      :: h1_a, h1_b, eri_aa, eri_ab, eri_bb
         INTEGER(C_INT), VALUE                         :: max_iter, pspace, project_spin, verbose
         REAL(C_DOUBLE), VALUE                         :: threshold
         REAL(C_DOUBLE), INTENT(OUT)                   :: energy
         REAL(C_DOUBLE), DIMENSION(*), INTENT(OUT)     :: rdm1_a, rdm1_b
         CHARACTER(KIND=C_CHAR), DIMENSION(*), INTENT(OUT) :: err_msg
         INTEGER(C_INT), VALUE                         :: err_msg_len
         INTEGER(C_INT)                                :: status
      END FUNCTION libfci_solve
#if defined(__LIBFCI_ENSEMBLE)
      FUNCTION ensemble_create(ctx, nspins, restricted, norb, nelec, ms2, eri, gap, error, nerr) RESULT(status) &
         BIND(C, name="libfci_ensemble_create_blocks")
         IMPORT :: C_CHAR, C_DOUBLE, C_INT, C_PTR
         TYPE(C_PTR), INTENT(OUT) :: ctx
         INTEGER(C_INT), VALUE :: nspins, restricted, norb, nelec, ms2, nerr
         REAL(C_DOUBLE), DIMENSION(*), INTENT(IN) :: eri
         REAL(C_DOUBLE), VALUE :: gap
         CHARACTER(KIND=C_CHAR), DIMENSION(*), INTENT(OUT) :: error
         INTEGER(C_INT) :: status
      END FUNCTION ensemble_create

      FUNCTION ensemble_step(ctx, h, p, inactive, eps_e, eps_p, energy, density, verified, residual, nstates, &
                             width, weights, error, nerr) RESULT(status) BIND(C, name="libfci_ensemble_step")
         IMPORT :: C_CHAR, C_DOUBLE, C_INT, C_PTR
         TYPE(C_PTR), VALUE :: ctx
         REAL(C_DOUBLE), DIMENSION(*), INTENT(IN) :: h, p
         REAL(C_DOUBLE), VALUE :: inactive, eps_e, eps_p
         REAL(C_DOUBLE), INTENT(OUT) :: energy, residual, width
         REAL(C_DOUBLE), DIMENSION(*), INTENT(OUT) :: density
         INTEGER(C_INT), INTENT(OUT) :: verified, nstates
         TYPE(C_PTR), INTENT(OUT) :: weights
         CHARACTER(KIND=C_CHAR), DIMENSION(*), INTENT(OUT) :: error
         INTEGER(C_INT), VALUE :: nerr
         INTEGER(C_INT) :: status
      END FUNCTION ensemble_step

      SUBROUTINE ensemble_destroy(ctx) BIND(C, name="libfci_ensemble_destroy")
         IMPORT :: C_PTR
         TYPE(C_PTR), VALUE :: ctx
      END SUBROUTINE ensemble_destroy
#endif
   END INTERFACE
#endif

CONTAINS

! **************************************************************************************************
!> \brief Take one ensemble step in the current CP2K field. Only a verified step returns a raw 1-RDM.
!> \param state Persistent solver context for this orbital basis
!> \param env Active space environment
!> \param para_env Parallel environment
!> \param eps_e Energy threshold
!> \param eps_p Density threshold
!> \param density_a Proposed or verified alpha or spin-summed density
!> \param density_b Proposed or verified beta density for two spin channels
! **************************************************************************************************
   SUBROUTINE solve_fci_ensemble(state, env, para_env, eps_e, eps_p, density_a, density_b)
      TYPE(fci_ensemble_type), INTENT(INOUT)             :: state
      TYPE(active_space_type), POINTER                   :: env
      TYPE(mp_para_env_type), POINTER                    :: para_env
      REAL(KIND=dp), INTENT(IN)                          :: eps_e, eps_p
      REAL(KIND=dp), DIMENSION(:), ALLOCATABLE, INTENT(OUT) :: density_a, density_b

#if defined(__LIBFCI_ENSEMBLE)
      CHARACTER(KIND=C_CHAR), DIMENSION(512)             :: error
      CHARACTER(LEN=512)                                 :: message
      INTEGER                                            :: n, status, ispin, neri
      INTEGER(C_INT)                                     :: verified, nstates
      REAL(KIND=dp), DIMENSION(:, :), ALLOCATABLE        :: h, p, eri, density
      REAL(C_DOUBLE), DIMENSION(:), POINTER              :: weights
      TYPE(C_PTR)                                        :: ptr
#if defined(__HAS_IEEE_EXCEPTIONS)
      TYPE(ieee_status_type)                             :: fp_status
#endif

      n = env%nmo_active
      ALLOCATE (h(n*n, env%nspins), p(n*n, env%nspins), density(n*n, env%nspins))
      DO ispin = 1, env%nspins
         ASSOCIATE (idx => env%active_orbitals(:, ispin))
            CALL subspace_matrix_to_array(env%fock_sub(ispin), h(:, ispin), idx, idx)
            CALL subspace_matrix_to_array(env%p_active(ispin), p(:, ispin), idx, idx)
         END ASSOCIATE
      END DO

      status = 0
      message = ""
      IF (state%cluster_size == 0) THEN
         neri = MERGE(3, 1, env%nspins == 2 .AND. .NOT. env%restricted_orbitals)
         ALLOCATE (eri(n**4, neri))
         CALL eri_to_array(env%eri, eri(:, 1), env%active_orbitals, 1, 1)
         IF (neri == 3) THEN
            CALL eri_to_array(env%eri, eri(:, 2), env%active_orbitals, 1, 2)
            CALL eri_to_array(env%eri, eri(:, 3), env%active_orbitals, 2, 2)
         END IF
         IF (para_env%is_source()) THEN
            status = ensemble_create(state%ctx, INT(env%nspins, C_INT), MERGE(1_C_INT, 0_C_INT, neri == 1), &
                                     INT(n, C_INT), INT(env%nelec_active, C_INT), INT(env%multiplicity - 1, C_INT), &
                                     eri, state%gap, error, INT(SIZE(error), C_INT))
         END IF
      END IF
      IF (para_env%is_source()) THEN
         IF (status == 0) THEN
#if defined(__HAS_IEEE_EXCEPTIONS)
            ! LAPACK's DSYEVR probes infinity and NaN arithmetic in IEEECK.
            CALL ieee_get_status(fp_status)
            CALL ieee_set_halting_mode([ieee_divide_by_zero, ieee_invalid], .FALSE.)
#endif
            status = ensemble_step(state%ctx, h, p, env%energy_inactive, eps_e, eps_p, env%energy_active, density, &
                                   verified, state%residual, nstates, state%width, ptr, error, INT(SIZE(error), C_INT))
#if defined(__HAS_IEEE_EXCEPTIONS)
            CALL ieee_set_status(fp_status)
#endif
         END IF
         IF (status /= 0) THEN
            message = c_string(error)
         ELSE
            state%verified = verified /= 0
            state%cluster_size = nstates
         END IF
      END IF
      CALL para_env%bcast(status, para_env%source)
      IF (status /= 0) THEN
         CALL para_env%bcast(message, para_env%source)
         CPABORT("LibFCI ensemble failed: "//TRIM(message))
      END IF
      CALL para_env%bcast(env%energy_active, para_env%source)
      CALL para_env%bcast(density, para_env%source)
      ALLOCATE (density_a(n*n), SOURCE=density(:, 1))
      IF (env%nspins == 2) ALLOCATE (density_b(n*n), SOURCE=density(:, 2))
      CALL para_env%bcast(state%verified, para_env%source)
      CALL para_env%bcast(state%cluster_size, para_env%source)
      CALL para_env%bcast(state%residual, para_env%source)
      CALL para_env%bcast(state%width, para_env%source)
      IF (state%verified) THEN
         IF (ALLOCATED(state%weights)) DEALLOCATE (state%weights)
         ALLOCATE (state%weights(state%cluster_size))
         IF (para_env%is_source()) THEN
            CALL C_F_POINTER(ptr, weights, [state%cluster_size])
            state%weights(:) = weights
         END IF
         CALL para_env%bcast(state%weights, para_env%source)
      END IF
#else
      MARK_USED(state)
      MARK_USED(env)
      MARK_USED(para_env)
      MARK_USED(eps_e)
      MARK_USED(eps_p)
      MARK_USED(density_a)
      MARK_USED(density_b)
      CALL cp_abort(__LOCATION__, "AS_SOLVER FCI with FCI_ENSEMBLE requires LIBFCI_ENABLE_ENSEMBLE=ON. "// &
                    "Alternatively use AS_SOLVER SOCKET with an ensemble client.")
#endif
   END SUBROUTINE solve_fci_ensemble

! **************************************************************************************************
!> \brief Release the ensemble after the last embedding step.
!> \param state Persistent solver context
! **************************************************************************************************
   SUBROUTINE release_fci_ensemble(state)
      TYPE(fci_ensemble_type), INTENT(INOUT)             :: state

#if defined(__LIBFCI_ENSEMBLE)
      IF (C_ASSOCIATED(state%ctx)) CALL ensemble_destroy(state%ctx)
#endif
      state%ctx = C_NULL_PTR
   END SUBROUTINE release_fci_ensemble

! **************************************************************************************************
!> \brief Solve the current active-space Hamiltonian with the local FCI kernel.
!> \param active_space_env active-space environment
!> \param para_env parallel environment
!> \param p_act_mo_a alpha or spin-summed active-space 1-RDM
!> \param p_act_mo_b beta active-space 1-RDM for unrestricted calculations
! **************************************************************************************************
   SUBROUTINE solve_active_space_fci(active_space_env, para_env, p_act_mo_a, p_act_mo_b)
      TYPE(active_space_type), INTENT(INOUT), POINTER    :: active_space_env
      TYPE(mp_para_env_type), INTENT(IN), POINTER        :: para_env
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: p_act_mo_a
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT), OPTIONAL                           :: p_act_mo_b

#if defined(__LIBFCI)
      CHARACTER(KIND=C_CHAR), DIMENSION(512)             :: c_error
      CHARACTER(LEN=512)                                 :: error_text
      INTEGER                                            :: max_iter, ms2, n2, n4, nmo_active, &
                                                            nspins, status
      LOGICAL                                            :: ionode, restricted_orbitals
      REAL(KIND=dp)                                      :: energy_active, threshold
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eri_aa, eri_ab, eri_bb, fock_a, fock_b, &
                                                            p_beta

      nmo_active = active_space_env%nmo_active
      nspins = active_space_env%nspins
      restricted_orbitals = active_space_env%restricted_orbitals
      n2 = nmo_active*nmo_active
      n4 = n2*n2
      ionode = para_env%is_source()

      ALLOCATE (fock_a(n2), eri_aa(n4), p_act_mo_a(n2))
      ALLOCATE (fock_b(MAX(1, n2)), eri_ab(MAX(1, n4)), eri_bb(MAX(1, n4)), p_beta(MAX(1, n2)))
      fock_b(:) = 0.0_dp
      eri_ab(:) = 0.0_dp
      eri_bb(:) = 0.0_dp
      p_beta(:) = 0.0_dp

      ASSOCIATE (act_indices => active_space_env%active_orbitals(:, 1))
         CALL subspace_matrix_to_array(active_space_env%fock_sub(1), fock_a, act_indices, act_indices)
      END ASSOCIATE
      CALL eri_to_array(active_space_env%eri, eri_aa, active_space_env%active_orbitals, 1, 1)

      IF (nspins == 2) THEN
         IF (.NOT. PRESENT(p_act_mo_b)) THEN
            CPABORT("Missing beta output buffer for local active-space FCI solver.")
         END IF
         ALLOCATE (p_act_mo_b(n2))
         ASSOCIATE (act_indices => active_space_env%active_orbitals(:, 2))
            CALL subspace_matrix_to_array(active_space_env%fock_sub(2), fock_b(1:n2), act_indices, act_indices)
         END ASSOCIATE
         IF (restricted_orbitals) THEN
            eri_ab(1:n4) = eri_aa
            eri_bb(1:n4) = eri_aa
         ELSE
            CALL eri_to_array(active_space_env%eri, eri_ab(1:n4), active_space_env%active_orbitals, 1, 2)
            CALL eri_to_array(active_space_env%eri, eri_bb(1:n4), active_space_env%active_orbitals, 2, 2)
         END IF
      END IF

      status = 0
      energy_active = 0.0_dp
      error_text = ""
      c_error(:) = C_NULL_CHAR
      ms2 = active_space_env%multiplicity - 1
      max_iter = 2048
      ! LibFCI tests the squared residual norm, not the energy error.
      threshold = active_space_env%eps_fci

      IF (ionode) THEN
         status = libfci_solve(INT(nspins, C_INT), INT(nmo_active, C_INT), &
                               INT(active_space_env%nelec_active, C_INT), INT(ms2, C_INT), &
                               fock_a, fock_b, eri_aa, eri_ab, eri_bb, INT(max_iter, C_INT), &
                               REAL(threshold, C_DOUBLE), INT(200, C_INT), INT(1, C_INT), INT(0, C_INT), &
                               energy_active, p_act_mo_a, p_beta, c_error, INT(SIZE(c_error), C_INT))
         error_text = c_string(c_error)
      END IF

      CALL para_env%bcast(status, para_env%source)
      CALL para_env%bcast(error_text, para_env%source)
      IF (status /= 0) THEN
         IF (LEN_TRIM(error_text) > 0) THEN
            CPABORT("Local active-space FCI solver failed: "//TRIM(error_text))
         ELSE
            CPABORT("Local active-space FCI solver failed.")
         END IF
      END IF

      CALL para_env%bcast(energy_active, para_env%source)
      CALL para_env%bcast(p_act_mo_a, para_env%source)
      active_space_env%energy_active = energy_active
      IF (nspins == 2) THEN
         p_act_mo_b(:) = p_beta(1:n2)
         CALL para_env%bcast(p_act_mo_b, para_env%source)
      END IF

      DEALLOCATE (fock_a, fock_b, eri_aa, eri_ab, eri_bb, p_beta)
#else
      MARK_USED(active_space_env)
      MARK_USED(para_env)
      MARK_USED(p_act_mo_a)
      IF (PRESENT(p_act_mo_b)) THEN
         MARK_USED(p_act_mo_b)
      END IF
      CPABORT("AS_SOLVER FCI requires CP2K to be built with LibFCI support.")
#endif

   END SUBROUTINE solve_active_space_fci

#if defined(__LIBFCI)
! **************************************************************************************************
!> \brief Convert a C null-terminated string buffer to a Fortran string.
!> \param buffer ...
!> \return ...
! **************************************************************************************************
   FUNCTION c_string(buffer) RESULT(text)
      CHARACTER(KIND=C_CHAR), DIMENSION(:), INTENT(IN)   :: buffer
      CHARACTER(LEN=512)                                 :: text

      INTEGER                                            :: i

      text = ""
      DO i = 1, MIN(SIZE(buffer), LEN(text))
         IF (buffer(i) == C_NULL_CHAR) EXIT
         text(i:i) = buffer(i)
      END DO
   END FUNCTION c_string
#endif

END MODULE qs_active_space_fci
