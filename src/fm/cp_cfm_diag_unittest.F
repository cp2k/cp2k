!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!
PROGRAM cp_cfm_diag_unittest
   USE ISO_C_BINDING, ONLY: C_ASSOCIATED
   USE cp_blacs_env, ONLY: cp_blacs_env_create, cp_blacs_env_release, cp_blacs_env_type
   USE cp_cfm_basic_linalg, ONLY: cp_cfm_column_scale
   USE cp_cfm_diag, ONLY: cp_cfm_geeig, cp_cfm_heevd, cp_cfm_power
   USE cp_cfm_types, ONLY: cp_cfm_create, cp_cfm_get_submatrix, cp_cfm_release, &
                           cp_cfm_set_submatrix, cp_cfm_type
   USE cp_fm_diag, ONLY: FM_DIAG_LOCAL, FM_DIAG_TYPE_CUSOLVER, FM_DIAG_TYPE_DEFAULT, FM_DIAG_TYPE_SCALAPACK, cusolver_n_min, &
                         cp_fm_power, diag_type, direct_generalized_diagonalization
   USE cp_fm_struct, ONLY: cp_fm_struct_create, cp_fm_struct_release, cp_fm_struct_type
   USE cp_fm_types, ONLY: cp_fm_create, cp_fm_get_submatrix, cp_fm_release, cp_fm_set_submatrix, cp_fm_type
   USE cp_log_handling, ONLY: cp_add_default_logger, cp_logger_create, cp_logger_release, cp_logger_type, cp_rm_default_logger
   USE ISO_FORTRAN_ENV, ONLY: output_unit
   USE kinds, ONLY: dp
   USE message_passing, ONLY: cp2k_is_parallel, mp_para_env_type, mp_world_finalize, mp_world_init
#if defined(__CUSOLVER) || defined(__CUSOLVERMP)
   USE offload_api, ONLY: offload_get_device_count, offload_set_chosen_device
#endif

   IMPLICIT NONE

   INTEGER :: device_count
   TYPE(mp_para_env_type), POINTER :: para_env

   ALLOCATE (para_env)
   CALL mp_world_init(para_env)
   diag_type = FM_DIAG_TYPE_DEFAULT
   device_count = 0
#if defined(__CUSOLVER) || defined(__CUSOLVERMP)
   diag_type = FM_DIAG_TYPE_CUSOLVER
   device_count = offload_get_device_count()
   IF (device_count > 0) CALL offload_set_chosen_device(MOD(para_env%mepos, device_count))
#endif
   direct_generalized_diagonalization = .FALSE.
   cusolver_n_min = 64
   CALL check_solve(cusolver_n_min - 1, .FALSE.)
   CALL check_solve(cusolver_n_min, .FALSE.)
   CALL check_solve(cusolver_n_min, .TRUE.)
   direct_generalized_diagonalization = .TRUE.
   CALL check_solve(cusolver_n_min, .TRUE., cusolver_n_min - 3)
   CALL check_solve(cusolver_n_min, .TRUE.)
   ! A solver already selected by the SCF driver must also be used on a GPU build.
   IF (para_env%num_pe == 1) CALL check_solve(cusolver_n_min, .TRUE., selected_backend=FM_DIAG_LOCAL)
   ! The standalone test does not initialize ELPA, which can be the default real eigensolver.
   diag_type = FM_DIAG_TYPE_SCALAPACK
   CALL check_power()
   CALL mp_world_finalize()
   DEALLOCATE (para_env)

CONTAINS

! **************************************************************************************************
!> \brief Check both power routines on a known spectrum and on non-diagonal blocks.
! **************************************************************************************************
   SUBROUTINE check_power()
      INTEGER, PARAMETER                                 :: n = 8, discarded(4) = [2, 3, 2, n]
      REAL(KIND=dp), PARAMETER :: cutoff(4) = [0.0_dp, 1.0_dp, 0.25_dp, 32.0_dp], &
         power(4) = [-1.0_dp, 0.0_dp, 0.5_dp, -0.5_dp], &
         spectrum(n) = [-2.0_dp, 0.0_dp, 0.25_dp, 1.0_dp, 2.0_dp, 4.0_dp, 9.0_dp, 16.0_dp], &
         tol = 1.0E-11_dp

      COMPLEX(KIND=dp)                                   :: h(n, n), z(n, n)
      INTEGER                                            :: i, k, ndep
      REAL(KIND=dp)                                      :: actual(n, n), bounds(2), diagonal(n, n), &
                                                            expected(n, n)
      TYPE(cp_blacs_env_type), POINTER                   :: grid
      TYPE(cp_cfm_type)                                  :: b, scratch
      TYPE(cp_fm_struct_type), POINTER                   :: layout
      TYPE(cp_fm_type)                                   :: a, work
      TYPE(cp_logger_type), POINTER                      :: logger

      NULLIFY (grid, layout)
      CALL cp_logger_create(logger, para_env, default_global_unit_nr=output_unit, close_global_unit_on_dealloc=.FALSE.)
      CALL cp_add_default_logger(logger)
      CALL cp_blacs_env_create(grid, para_env)
      CALL cp_fm_struct_create(layout, nrow_global=n, ncol_global=n, context=grid, &
                               nrow_block=2, ncol_block=2, force_block=.TRUE.)
      CALL cp_fm_create(a, layout)
      CALL cp_fm_create(work, layout)
      CALL cp_cfm_create(b, layout)
      CALL cp_cfm_create(scratch, layout)

      diagonal = 0.0_dp
      DO i = 1, n
         diagonal(i, i) = spectrum(i)
      END DO
      DO k = 1, SIZE(cutoff)
         expected = 0.0_dp
         DO i = discarded(k) + 1, n
            expected(i, i) = spectrum(i)**power(k)
         END DO
         CALL cp_fm_set_submatrix(a, diagonal)
         CALL cp_fm_power(a, work, power(k), cutoff(k), ndep, eigvals=bounds)
         CALL cp_fm_get_submatrix(a, actual)
         IF (ndep /= discarded(k)) ERROR STOP "Wrong FM mode count"
         IF (.NOT. ALL(ABS(bounds - spectrum([1, n])) < tol)) ERROR STOP "Wrong FM spectral bounds"
         IF (.NOT. ALL(ABS(actual - expected) < tol)) ERROR STOP "Wrong FM power"

         CALL cp_cfm_set_submatrix(b, CMPLX(diagonal, KIND=dp))
         CALL cp_cfm_power(b, scratch, power(k), cutoff(k), ndep, eigvals=bounds)
         CALL cp_cfm_get_submatrix(b, z)
         IF (ndep /= discarded(k)) ERROR STOP "Wrong CFM mode count"
         IF (.NOT. ALL(ABS(bounds - spectrum([1, n])) < tol)) ERROR STOP "Wrong CFM spectral bounds"
         IF (.NOT. ALL(ABS(z - expected) < tol)) ERROR STOP "Wrong CFM power"
      END DO

      h = ABS(diagonal)
      h(2, 2) = 2.0_dp
      h(2, 5) = (0.0_dp, 1.0_dp)
      h(5, 2) = CONJG(h(2, 5))

      CALL cp_fm_set_submatrix(a, ABS(h))
      CALL cp_fm_power(a, work, 2.0_dp, 0.0_dp, ndep)
      CALL cp_fm_get_submatrix(a, actual)
      expected = MATMUL(ABS(h), ABS(h))
      IF (.NOT. ALL(ABS(actual - expected) < tol)) ERROR STOP "Wrong symmetric reconstruction"

      CALL cp_cfm_set_submatrix(b, h)
      CALL cp_cfm_power(b, exponent=1.0_dp, threshold=0.0_dp)
      CALL cp_cfm_get_submatrix(b, z)
      IF (.NOT. ALL(ABS(z - h) < tol)) ERROR STOP "Wrong Hermitian reconstruction"

      CALL cp_cfm_set_submatrix(scratch, 2.0_dp*h)
      CALL cp_cfm_column_scale(b, [2.0_dp, -1.0_dp], first_col=4, source=scratch)
      CALL cp_cfm_column_scale(b, [(0.0_dp, 1.0_dp)], first_col=5)
      h(:, 4) = 4.0_dp*h(:, 4)
      h(:, 5) = (0.0_dp, -2.0_dp)*h(:, 5)
      CALL cp_cfm_get_submatrix(b, z)
      IF (.NOT. ALL(ABS(z - h) < tol)) ERROR STOP "Wrong CFM column scaling"

      CALL cp_cfm_release(scratch)
      CALL cp_cfm_release(b)
      CALL cp_fm_release(work)
      CALL cp_fm_release(a)
      CALL cp_fm_struct_release(layout)
      CALL cp_blacs_env_release(grid)
      CALL cp_rm_default_logger()
      CALL cp_logger_release(logger)
   END SUBROUTINE check_power

! **************************************************************************************************
!> \brief Check the selected backend and the returned eigenpairs on a fresh BLACS grid.
!> \param n matrix order
!> \param generalized solve the generalized eigenproblem
!> \param nvec number of requested eigenvectors, all by default
!> \param selected_backend solver already chosen by the caller
! **************************************************************************************************
   SUBROUTINE check_solve(n, generalized, nvec, selected_backend)
      INTEGER, INTENT(IN)                                :: n
      LOGICAL, INTENT(IN)                                :: generalized
      INTEGER, INTENT(IN), OPTIONAL                      :: nvec, selected_backend

      REAL(KIND=dp), PARAMETER                           :: tol = 1.0E-11_dp

      INTEGER                                            :: i, nev
      COMPLEX(KIND=dp), DIMENSION(n, n)                  :: h, s, sz, z
      LOGICAL                                            :: expect_gpu, upper_only
      REAL(KIND=dp), DIMENSION(n)                        :: eval
      TYPE(cp_blacs_env_type), POINTER                   :: grid
      TYPE(cp_cfm_type)                                  :: a, b, vec, work
      TYPE(cp_fm_struct_type), POINTER                   :: layout, vector_layout

      NULLIFY (grid, layout, vector_layout)
      nev = n
      IF (PRESENT(nvec)) nev = nvec
      CALL cp_blacs_env_create(grid, para_env)
      CALL cp_fm_struct_create(layout, nrow_global=n, ncol_global=n, context=grid, &
                               nrow_block=8, ncol_block=8, force_block=.TRUE.)
      CALL cp_cfm_create(a, layout)
      IF (cp2k_is_parallel .AND. .NOT. generalized) THEN
         CALL cp_fm_struct_create(vector_layout, template_fmstruct=layout, &
                                  local_leading_dimension=layout%local_leading_dimension + 2, force_block=.TRUE.)
         CALL cp_cfm_create(vec, vector_layout)
         CALL cp_fm_struct_release(vector_layout)
      ELSE
         CALL cp_cfm_create(vec, layout)
      END IF
      h = 0.0_dp
      s = 0.0_dp
      DO i = 1, n
         h(i, i) = 2.0_dp + REAL(i, dp)/n
         s(i, i) = 1.0_dp
      END DO
      DO i = 1, n - 1
         h(i, i + 1) = (0.25_dp, 0.5_dp)
         h(i + 1, i) = CONJG(h(i, i + 1))
      END DO
      IF (generalized) THEN
         DO i = 1, n
            s(i, i) = 1.0_dp + REAL(i, dp)/n
         END DO
         DO i = 1, n - 1
            s(i, i + 1) = (0.04_dp, -0.07_dp)
            s(i + 1, i) = CONJG(s(i, i + 1))
         END DO
         IF (cp2k_is_parallel .AND. nev < n) THEN
            CALL cp_fm_struct_create(vector_layout, template_fmstruct=layout, &
                                     local_leading_dimension=layout%local_leading_dimension + 2, force_block=.TRUE.)
            CALL cp_cfm_create(b, vector_layout)
            CALL cp_cfm_create(work, vector_layout)
            CALL cp_fm_struct_release(vector_layout)
         ELSE
            CALL cp_cfm_create(b, layout)
            CALL cp_cfm_create(work, layout)
         END IF
         upper_only = direct_generalized_diagonalization .AND. &
                      (diag_type == FM_DIAG_TYPE_CUSOLVER .OR. diag_type == FM_DIAG_TYPE_SCALAPACK)
         z = h
         sz = s
         IF (upper_only) THEN
            ! The lower halves are not inputs to a native solve. Keep h and s for the residual.
            DO i = 1, n - 1
               z(i + 1:n, i) = (9.0_dp, -3.0_dp)
               sz(i + 1:n, i) = (-6.0_dp, 2.0_dp)
            END DO
         END IF
         CALL cp_cfm_set_submatrix(a, z)
         CALL cp_cfm_set_submatrix(b, sz)
         CALL cp_cfm_geeig(a, b, vec, eval(:nev), work, selected_backend=selected_backend)
         CALL cp_cfm_release(work)
         CALL cp_cfm_release(b)
      ELSE
         ! Only the upper triangle is part of the standard solver's input.
         z = h
         DO i = 1, n - 1
            z(i + 1:n, i) = (9.0_dp, -3.0_dp)
         END DO
         CALL cp_cfm_set_submatrix(a, z)
         CALL cp_cfm_heevd(a, vec, eval)
      END IF

      expect_gpu = diag_type == FM_DIAG_TYPE_CUSOLVER .AND. n >= cusolver_n_min .AND. device_count > 0
      IF (expect_gpu .AND. para_env%num_pe > 1) expect_gpu = grid%cusolver_devices_ok == 1
#if defined(__CUSOLVER) && !defined(__CUSOLVERMP)
      IF (para_env%num_pe > 1) expect_gpu = .FALSE.
#endif
      IF (PRESENT(selected_backend)) expect_gpu = selected_backend == FM_DIAG_TYPE_CUSOLVER
      IF (C_ASSOCIATED(grid%cusolver_context) .NEQV. expect_gpu) ERROR STOP "Wrong complex eigensolver"
      CALL cp_cfm_get_submatrix(vec, z(:, :nev))
      sz(:, :nev) = MATMUL(s, z(:, :nev))
      IF (ANY(eval(2:nev) < eval(:nev - 1))) ERROR STOP "Eigenvalues are not ordered"
      IF (.NOT. ALL(ABS(MATMUL(h, z(:, :nev)) - sz(:, :nev)*SPREAD(eval(:nev), 1, n)) < tol)) ERROR STOP "Large eigenpair residual"
      s(:nev, :nev) = MATMUL(CONJG(TRANSPOSE(z(:, :nev))), sz(:, :nev))
      DO i = 1, nev
         s(i, i) = s(i, i) - 1.0_dp
      END DO
      IF (.NOT. ALL(ABS(s(:nev, :nev)) < tol)) ERROR STOP "Eigenvectors are not S-orthonormal"

      CALL cp_cfm_release(vec)
      CALL cp_cfm_release(a)
      CALL cp_fm_struct_release(layout)
      CALL cp_blacs_env_release(grid)
   END SUBROUTINE check_solve
END PROGRAM cp_cfm_diag_unittest
