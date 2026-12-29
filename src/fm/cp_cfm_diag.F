!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief used for collecting diagonalization schemes available for cp_cfm_type
!> \note
!>      first version : only one routine right now
!> \author Joost VandeVondele (2003-09)
! **************************************************************************************************
MODULE cp_cfm_diag
   USE cp_blacs_env, ONLY: cp_blacs_env_type
   USE cp_cfm_cholesky, ONLY: cp_cfm_cholesky_decompose
   USE cp_cfm_basic_linalg, ONLY: cp_cfm_gemm, &
                                  cp_cfm_column_scale, &
                                  cp_cfm_scale, &
                                  cp_cfm_triangular_invert, &
                                  cp_cfm_triangular_multiply, cp_cfm_uplo_to_full
   USE cp_cfm_types, ONLY: cp_cfm_create, &
                           cp_cfm_get_info, &
                           cp_cfm_release, &
                           cp_cfm_set_element, &
                           cp_cfm_to_cfm, &
                           cp_cfm_type
   USE cp_fm_diag, ONLY: diag_check_requested, &
                         local_gvd_fits, lapack_query_size, &
                         diag_check_warning_threshold, &
                         diag_lib_explicit, &
                         diag_type, direct_generalized_diagonalization, &
                         aligned_columns, cusolver_selected, generalized_backend, generalized_backend_name, &
                         FM_DIAG_LOCAL, FM_DIAG_REDUCED, &
                         elpa_neigvec_min, &
                         FM_DIAG_TYPE_CUSOLVER, &
                         FM_DIAG_TYPE_ELPA, &
                         FM_DIAG_TYPE_SCALAPACK, &
                         set_removed_eigval_to
   USE cp_cfm_elpa, ONLY: cp_cfm_diag_elpa, &
                          is_elpa_c_broken
   USE cp_fm_cusolver_api, ONLY: cp_cfm_general_cusolver, &
                                 cp_fm_cusolver_uses_dense
   USE cp_fm_struct, ONLY: cp_fm_struct_type
#if defined(__CUSOLVER) || defined(__CUSOLVERMP)
   USE cp_fm_cusolver_api, ONLY: cp_cfm_diag_cusolver
#endif
#if defined(__DLAF)
   USE cp_cfm_dlaf_api, ONLY: cp_cfm_diag_gen_dlaf, &
                              cp_cfm_diag_dlaf
   USE cp_dlaf_utils_api, ONLY: cp_dlaf_initialize, cp_dlaf_create_grid
   USE cp_fm_diag, ONLY: dlaf_neigvec_min, FM_DIAG_TYPE_DLAF
#endif
   USE cp_log_handling, ONLY: cp_logger_get_default_unit_nr, &
                              cp_to_string
   USE kinds, ONLY: dp
   USE machine, ONLY: default_output_unit
   USE mathconstants, ONLY: z_one, &
                            z_zero
   USE mathlib, ONLY: diag_complex
   USE parallel_gemm_api, ONLY: parallel_gemm
#if defined (__HAS_IEEE_EXCEPTIONS)
   USE ieee_exceptions, ONLY: ieee_get_halting_mode, &
                              ieee_set_halting_mode, &
                              IEEE_ALL
#endif
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'cp_cfm_diag'

   PUBLIC :: cp_cfm_heevd, cp_cfm_power, cp_cfm_geeig, cp_cfm_geeig_canon, &
             cp_cfm_geeig_local, cp_cfm_geeig_canon_local

   ! Caller-owned LAPACK scratch: no module SAVE state and no cross-worker sharing.
   TYPE, PUBLIC :: cp_cfm_diag_workspace_type
      INTEGER :: n = 0
      LOGICAL :: generalized = .FALSE., use_hegv = .FALSE.
      COMPLEX(KIND=dp), ALLOCATABLE :: work(:)
      REAL(KIND=dp), ALLOCATABLE :: evals(:), rwork(:)
      INTEGER, ALLOCATABLE :: iwork(:)
   END TYPE cp_cfm_diag_workspace_type
   PUBLIC :: cp_cfm_heevd_local, cp_cfm_local_workspace_prepare
   PUBLIC :: cp_cfm_local_diag_layout, cp_cfm_heevd_array

CONTAINS

! **************************************************************************************************
!> \brief Perform a diagonalisation of a complex matrix
!> \param matrix ...
!> \param eigenvectors ...
!> \param eigenvalues ...
!> \par History
!>      12.2024 Added DLA-Future support [Rocco Meli]
!>      08.2026 Added ELPA support
!> \author Joost VandeVondele
! **************************************************************************************************
   SUBROUTINE cp_cfm_heevd(matrix, eigenvectors, eigenvalues)

      TYPE(cp_cfm_type), INTENT(IN)                      :: matrix, eigenvectors
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: eigenvalues

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'cp_cfm_heevd'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      ! cp_cfm_heevd computes the full spectrum; a short eigenvalues array would leave
      ! eigenvector columns undefined under the DLA-Future partial-spectrum path.
      CPASSERT(SIZE(eigenvalues) == matrix%matrix_struct%nrow_global)

#if defined(__CUSOLVER) || defined(__CUSOLVERMP)
      IF (cusolver_selected(matrix%matrix_struct, eigenvectors%matrix_struct)) THEN
         CALL cp_cfm_diag_cusolver(matrix, eigenvectors, eigenvalues)
         CALL timestop(handle)
         RETURN
      END IF
#endif
#if defined(__DLAF)
      IF (diag_type == FM_DIAG_TYPE_DLAF .AND. matrix%matrix_struct%nrow_global >= dlaf_neigvec_min) THEN
         ! Initialize DLA-Future on-demand; if already initialized, does nothing
         CALL cp_dlaf_initialize()

         ! Create DLAF grid from BLACS context; if already present, does nothing
         CALL cp_dlaf_create_grid(matrix%matrix_struct%context%get_handle())

         CALL cp_cfm_diag_dlaf(matrix, eigenvectors, eigenvalues)
      ELSE
#endif
         ! We don't trust ELPA with very small matrices and use it for complex matrices
         ! only when the diagonalization library was requested explicitly.
         ! A runtime correctness check may have disabled ELPA for mis-compiled BLOCK2 kernels.
         IF (diag_type == FM_DIAG_TYPE_ELPA .AND. diag_lib_explicit .AND. &
             .NOT. is_elpa_c_broken() .AND. &
             matrix%matrix_struct%nrow_global >= elpa_neigvec_min) THEN
            CALL cp_cfm_diag_elpa(matrix, eigenvectors, eigenvalues)
         ELSE
            CALL cp_cfm_heevd_base(matrix, eigenvectors, eigenvalues)
         END IF
#if defined(__DLAF)
      END IF
#endif

      CALL timestop(handle)

   END SUBROUTINE cp_cfm_heevd

! **************************************************************************************************
!> \brief Select the single-device solver before a loop over local Hermitian problems.
!> \param layout Square matrix on a single-rank communicator
!> \return The borrowed layout for a single device, or a null pointer for threaded LAPACK loops
! **************************************************************************************************
   FUNCTION cp_cfm_local_diag_layout(layout) RESULT(selected)
      TYPE(cp_fm_struct_type), INTENT(IN), TARGET        :: layout
      TYPE(cp_fm_struct_type), POINTER                   :: selected

      NULLIFY (selected)
      IF (.NOT. cp_fm_cusolver_uses_dense(layout)) RETURN
      IF (cusolver_selected(layout)) selected => layout
   END FUNCTION cp_cfm_local_diag_layout

! **************************************************************************************************
!> \brief Solve a local Hermitian problem, keeping the input intact.
!> \param matrix Input matrix
!> \param vectors Eigenvectors
!> \param values Eigenvalues
!> \param layout Single-rank layout selected by cp_cfm_local_diag_layout, absent for LAPACK
! **************************************************************************************************
   SUBROUTINE cp_cfm_heevd_array(matrix, vectors, values, layout)
      COMPLEX(KIND=dp), INTENT(IN)                       :: matrix(:, :)
      COMPLEX(KIND=dp), INTENT(OUT)                      :: vectors(:, :)
      REAL(KIND=dp), INTENT(OUT)                         :: values(:)
      TYPE(cp_fm_struct_type), INTENT(IN), OPTIONAL, &
         TARGET                                          :: layout

      TYPE(cp_cfm_type)                                  :: a, z

      IF (PRESENT(layout)) THEN
         CALL cp_cfm_create(a, layout, set_zero=.FALSE.)
         CALL cp_cfm_create(z, layout, set_zero=.FALSE.)
         a%local_data(:, :) = matrix
         CALL cp_cfm_heevd(a, z, values)
         vectors(:, :) = z%local_data
         CALL cp_cfm_release(z)
         CALL cp_cfm_release(a)
      ELSE
         CALL diag_complex(matrix, vectors, values)
      END IF
   END SUBROUTINE cp_cfm_heevd_array

! **************************************************************************************************
!> \brief Perform a diagonalisation of a complex matrix
!> \param matrix ...
!> \param eigenvectors ...
!> \param eigenvalues ...
!> \par History
!>      - (De)Allocation checks updated (15.02.2011,MK)
!> \author Joost VandeVondele
! **************************************************************************************************
   SUBROUTINE cp_cfm_heevd_base(matrix, eigenvectors, eigenvalues)

      TYPE(cp_cfm_type), INTENT(IN)                      :: matrix, eigenvectors
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: eigenvalues

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'cp_cfm_heevd_base'

      COMPLEX(KIND=dp), DIMENSION(:), POINTER            :: work
      COMPLEX(KIND=dp), DIMENSION(:, :), &
         POINTER                               :: m
      INTEGER                                  :: handle, info, liwork, &
                                                  lrwork, lwork, n
      INTEGER, DIMENSION(:), POINTER                     :: iwork
      REAL(KIND=dp), DIMENSION(:), POINTER               :: rwork
#if defined(__parallel)
      ! Largest allowed relative difference between the norms of the matrix and of its eigenvalues
      REAL(KIND=dp), PARAMETER :: max_norm_difference = 1.0E-8_dp
      INTEGER, DIMENSION(9)                              :: descm, descv
      COMPLEX(KIND=dp), DIMENSION(:, :), &
         POINTER                               :: v
      REAL(KIND=dp)                                      :: matrix_norm
      REAL(KIND=dp), EXTERNAL                            :: pzlanhe
#endif
#if defined (__HAS_IEEE_EXCEPTIONS)
      LOGICAL, DIMENSION(5)                              :: halt
#endif

      CALL timeset(routineN, handle)

      n = matrix%matrix_struct%nrow_global
      m => matrix%local_data
      ALLOCATE (iwork(1), rwork(1), work(1))
      ! work space query
      lwork = -1
      lrwork = -1
      liwork = -1

#if defined(__parallel)
      v => eigenvectors%local_data
      descm(:) = matrix%matrix_struct%descriptor(:)
      descv(:) = eigenvectors%matrix_struct%descriptor(:)
      CALL pzheevd('V', 'U', n, m(1, 1), 1, 1, descm, eigenvalues(1), v(1, 1), 1, 1, descv, &
                   work(1), lwork, rwork(1), lrwork, iwork(1), liwork, info)
      ! The work space query for lwork does not return always sufficiently large values.
      ! Let's add some margin to avoid crashes.
      lwork = CEILING(REAL(work(1), KIND=dp)) + 1000
      ! needed to correct for a bug in scalapack, unclear how much the right number is
      lrwork = CEILING(rwork(1)) + 1000000
      liwork = iwork(1)
#else
      CALL zheevd('V', 'U', n, m(1, 1), SIZE(m, 1), eigenvalues(1), &
                  work(1), lwork, rwork(1), lrwork, iwork(1), liwork, info)
      lwork = CEILING(REAL(work(1), KIND=dp))
      lrwork = CEILING(rwork(1))
      liwork = iwork(1)
#endif

      DEALLOCATE (iwork, rwork, work)
      ALLOCATE (iwork(liwork), rwork(lrwork), work(lwork))

! (Sca-)LAPACK takes advantage of IEEE754 exceptions for speedup.
! Therefore, we disable floating point traps temporarily.
#if defined (__HAS_IEEE_EXCEPTIONS)
      CALL ieee_get_halting_mode(IEEE_ALL, halt)
      CALL ieee_set_halting_mode(IEEE_ALL, .FALSE.)
#endif
#if defined(__parallel)
      matrix_norm = pzlanhe('F', 'U', n, m(1, 1), 1, 1, descm, rwork(1))
      CALL pzheevd('V', 'U', n, m(1, 1), 1, 1, descm, eigenvalues(1), v(1, 1), 1, 1, descv, &
                   work(1), lwork, rwork(1), lrwork, iwork(1), liwork, info)
#else
      CALL zheevd('V', 'U', n, m(1, 1), SIZE(m, 1), eigenvalues(1), &
                  work(1), lwork, rwork(1), lrwork, iwork(1), liwork, info)
      eigenvectors%local_data = matrix%local_data
#endif
#if defined (__HAS_IEEE_EXCEPTIONS)
      CALL ieee_set_halting_mode(IEEE_ALL, halt)
#endif

      DEALLOCATE (iwork, rwork, work)
      IF (info /= 0) CPABORT("Diagonalisation of a complex matrix failed")
#if defined(__parallel)
      ! PZHEEVD can return info = 0 with wrong eigenvalues if LAPACK's DLAED4 does not converge.
      ! For correct eigenvalues e_i of the matrix A: SUM_ij |A_ij|^2 = SUM_i e_i^2
      IF (.NOT. (ABS(NORM2(eigenvalues) - matrix_norm) <= max_norm_difference*matrix_norm)) &
         CPABORT("PZHEEVD returned wrong eigenvalues. Try PREFERRED_DIAG_LIBRARY ELPA.")
#endif

      CALL timestop(handle)

   END SUBROUTINE cp_cfm_heevd_base

! **************************************************************************************************
!> \brief Raise the positive spectral part of a Hermitian matrix to a real power.
!>        Eigenmodes with eigenvalues below the nonnegative threshold,
!>        and all non-positive eigenvalues, are discarded. This routine does not
!>        implement a general matrix power for indefinite Hermitian matrices.
!> \param matrix input/output matrix; its upper triangle defines the Hermitian input
!> \param work optional scratch matrix with the same size and distribution as matrix;
!>        must not alias matrix; overwritten during reconstruction;
!>        allocated internally when omitted
!> \param exponent matrix exponent
!> \param threshold nonnegative lower bound for retained eigenvalues
!> \param n_dependent optional number of discarded eigenvalues
!> \param verbose optional flag to print spectral diagnostics (default false)
!> \param eigvals optional smallest and largest eigenvalues before filtering
! **************************************************************************************************
   SUBROUTINE cp_cfm_power(matrix, work, exponent, threshold, n_dependent, verbose, eigvals)
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: matrix
      TYPE(cp_cfm_type), INTENT(INOUT), OPTIONAL, TARGET :: work
      REAL(KIND=dp), INTENT(IN)                          :: exponent, threshold
      INTEGER, INTENT(OUT), OPTIONAL                     :: n_dependent
      LOGICAL, INTENT(IN), OPTIONAL                      :: verbose
      REAL(KIND=dp), DIMENSION(2), INTENT(OUT), OPTIONAL :: eigvals

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'cp_cfm_power'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: eigenvalue_scales
      INTEGER                                            :: handle, i, ncol_global, ndep, nrow_global
      LOGICAL                                            :: my_verbose
      REAL(KIND=dp)                                      :: condition_number, sqrt_power_eval
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eigenvalues
      TYPE(cp_cfm_type), POINTER                         :: cfm_work
      TYPE(cp_cfm_type), TARGET                          :: local_work

      CALL timeset(routineN, handle)

      CALL cp_cfm_get_info(matrix, nrow_global=nrow_global, ncol_global=ncol_global)
      CPASSERT(nrow_global == ncol_global)
      CPASSERT(threshold >= 0.0_dp)
      IF (PRESENT(work)) THEN
         cfm_work => work
      ELSE
         CALL cp_cfm_create(local_work, matrix%matrix_struct, set_zero=.TRUE.)
         cfm_work => local_work
      END IF
      ALLOCATE (eigenvalues(nrow_global), eigenvalue_scales(nrow_global))

      CALL cp_cfm_heevd(matrix, cfm_work, eigenvalues)
      IF (PRESENT(eigvals)) eigvals = [eigenvalues(1), eigenvalues(nrow_global)]

      ! Reconstruct matrix**exponent as X*X^H, where
      ! X = U*diag(eigenvalues**(exponent/2)) on the retained modes.
      ndep = 0
      DO i = 1, nrow_global
         ! Keep zero modes quenched, including inverse powers with threshold=0.
         IF (eigenvalues(i) < threshold .OR. eigenvalues(i) <= 0.0_dp) THEN
            sqrt_power_eval = 0.0_dp
            ndep = ndep + 1
         ELSE
            sqrt_power_eval = eigenvalues(i)**(0.5_dp*exponent)
         END IF
         eigenvalue_scales(i) = CMPLX(sqrt_power_eval, 0.0_dp, KIND=dp)
      END DO
      IF (PRESENT(n_dependent)) n_dependent = ndep

      CALL cp_cfm_column_scale(cfm_work, eigenvalue_scales)

      ! X*X^H = U*diag(eigenvalues**exponent)*U^H on the retained modes.
      CALL parallel_gemm("N", "C", nrow_global, nrow_global, nrow_global, z_one, &
                         cfm_work, cfm_work, z_zero, matrix)

      my_verbose = .FALSE.
      IF (PRESENT(verbose)) my_verbose = verbose
      IF (matrix%matrix_struct%para_env%is_source() .AND. my_verbose) THEN
         condition_number = HUGE(0.0_dp)
         IF (eigenvalues(1) /= 0.0_dp) condition_number = ABS(eigenvalues(nrow_global)/eigenvalues(1))
         WRITE (UNIT=cp_logger_get_default_unit_nr(), FMT="(/,(T2,A,ES15.6))") &
            "CP_CFM_POWER: smallest eigenvalue:", eigenvalues(1), &
            "CP_CFM_POWER: largest eigenvalue: ", eigenvalues(nrow_global), &
            "CP_CFM_POWER: condition number:   ", condition_number
         IF (eigenvalues(1) <= 0.0_dp) THEN
            WRITE (UNIT=cp_logger_get_default_unit_nr(), FMT="(/,T2,A)") &
               "WARNING: matrix has a non-positive eigenvalue, tighten EPS_DEFAULT"
         END IF
         IF (condition_number > 1.0E12_dp) THEN
            WRITE (UNIT=cp_logger_get_default_unit_nr(), FMT="(/,T2,A)") &
               "WARNING: high condition number => possibly ill-conditioned matrix"
         END IF
      END IF

      DEALLOCATE (eigenvalues, eigenvalue_scales)

      IF (.NOT. PRESENT(work)) CALL cp_cfm_release(local_work)

      CALL timestop(handle)

   END SUBROUTINE cp_cfm_power

! **************************************************************************************************
!> \brief   Check C^H*S*C = I for a generalized complex eigenvalue problem.
!> \param overlap original overlap matrix S; used as work matrix and overwritten
!> \param eigenvectors eigenvectors C to be checked
!> \param scratch work matrix
!> \param nvec ...
!> \param backend selected generalized solver
! **************************************************************************************************
   SUBROUTINE check_generalized_diag(overlap, eigenvectors, scratch, nvec, backend)

      TYPE(cp_cfm_type), INTENT(IN)                      :: eigenvectors
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: overlap, scratch
      INTEGER, INTENT(IN)                                :: nvec, backend

      CHARACTER(LEN=*), PARAMETER :: routineN = 'check_generalized_diag'

      COMPLEX(KIND=dp)                                   :: gold, test
      INTEGER                                            :: handle, i, j, ncol, nrow, output_unit
      REAL(KIND=dp)                                      :: eps, eps_abort, eps_warning
#if defined(__parallel)
      TYPE(cp_blacs_env_type), POINTER                   :: context
      INTEGER                                            :: il, jl, ipcol, iprow, &
                                                            mypcol, myprow, npcol, nprow
      INTEGER, DIMENSION(9)                              :: desca
#endif

      CALL timeset(routineN, handle)

      IF (.NOT. diag_check_requested()) THEN
         CALL timestop(handle)
         RETURN
      END IF

      output_unit = default_output_unit
      eps_warning = diag_check_warning_threshold()
      eps_abort = 10.0_dp*eps_warning

      nrow = eigenvectors%matrix_struct%nrow_global
      ncol = MIN(eigenvectors%matrix_struct%ncol_global, nvec)

      CALL cp_cfm_gemm("N", "N", nrow, ncol, nrow, z_one, overlap, eigenvectors, z_zero, scratch)
      CALL cp_cfm_gemm("C", "N", ncol, ncol, nrow, z_one, eigenvectors, scratch, z_zero, overlap)

      gold = z_zero
      test = z_zero
      eps = 0.0_dp

#if defined(__parallel)
      context => overlap%matrix_struct%context
      myprow = context%mepos(1)
      mypcol = context%mepos(2)
      nprow = context%num_pe(1)
      npcol = context%num_pe(2)
      desca(:) = overlap%matrix_struct%descriptor(:)
      outer: DO j = 1, ncol
         DO i = 1, ncol
            CALL infog2l(i, j, desca, nprow, npcol, myprow, mypcol, il, jl, iprow, ipcol)
            IF ((iprow == myprow) .AND. (ipcol == mypcol)) THEN
               gold = MERGE(z_zero, z_one, i /= j)
               test = overlap%local_data(il, jl)
               eps = ABS(test - gold)
               IF (eps > eps_warning) EXIT outer
            END IF
         END DO
      END DO outer
#else
      outer: DO j = 1, ncol
         DO i = 1, ncol
            gold = MERGE(z_zero, z_one, i /= j)
            test = overlap%local_data(i, j)
            eps = ABS(test - gold)
            IF (eps > eps_warning) EXIT outer
         END DO
      END DO outer
#endif

      IF (eps > eps_warning) THEN
         WRITE (UNIT=output_unit, FMT="(/,T2,A,/,T2,A,I0,A,I0,A,ES10.3,/,T2,A,F0.0,A,ES10.3)") &
            "The generalized eigenvectors returned by "//TRIM(generalized_backend_name(backend))//" are not S-orthonormal", &
            "Absolute deviation of matrix element (", i, ", ", j, ") is ", eps, &
            "The deviation from the expected value ", REAL(gold, KIND=dp), " is", eps
         IF (eps > eps_abort) THEN
            CALL cp_abort(__LOCATION__, &
                          "ERROR in "//routineN//": Check of generalized matrix diagonalization failed")
         ELSE
            CPWARN("Check of generalized matrix diagonalization failed in routine "//routineN)
         END IF
      END IF

      CALL timestop(handle)

   END SUBROUTINE check_generalized_diag

! **************************************************************************************************
!> \brief General Eigenvalue Problem  AX = BXE
!>        Select a native generalized driver or reduce with a Cholesky decomposition of B.
!> \param amatrix Hermitian operator, may be overwritten
!> \param bmatrix positive definite overlap, may be overwritten
!> \param eigenvectors lowest eigenvectors as columns
!> \param eigenvalues requested prefix of the spectrum in ascending order
!> \param work square workspace for solvers that cannot write directly into the MO layout
!> \param lowest_subset compute only the requested lowest eigenpairs with ScaLAPACK when available
!> \param selected_backend backend already selected for these matrix layouts
!> \par History
!>      12.2024 Added DLA-Future support [Rocco Meli]
! **************************************************************************************************
   SUBROUTINE cp_cfm_geeig(amatrix, bmatrix, eigenvectors, eigenvalues, work, lowest_subset, selected_backend)

      TYPE(cp_cfm_type), INTENT(IN)                      :: amatrix, bmatrix
      TYPE(cp_cfm_type), INTENT(IN), TARGET              :: eigenvectors
      REAL(KIND=dp), DIMENSION(:)                        :: eigenvalues
      TYPE(cp_cfm_type), INTENT(IN), TARGET              :: work
      LOGICAL, INTENT(IN), OPTIONAL                      :: lowest_subset
      INTEGER, INTENT(IN), OPTIONAL                      :: selected_backend

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'cp_cfm_geeig'

      INTEGER                                            :: backend, handle, nmo
      LOGICAL                                            :: check_eigenvectors
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: evals
      TYPE(cp_cfm_diag_workspace_type)                   :: local_ws
      TYPE(cp_cfm_type)                                  :: overlap_check, scratch_check
      TYPE(cp_cfm_type), POINTER                         :: vectors

      CALL timeset(routineN, handle)

      nmo = SIZE(eigenvalues)
      IF (PRESENT(selected_backend)) THEN
         backend = selected_backend
      ELSE
         backend = generalized_backend(amatrix%matrix_struct, bmatrix%matrix_struct, work%matrix_struct)
      END IF
#if defined(__parallel)
      IF (PRESENT(lowest_subset)) THEN
         IF (lowest_subset .AND. nmo < amatrix%matrix_struct%nrow_global) backend = FM_DIAG_TYPE_SCALAPACK
      END IF
#else
      MARK_USED(lowest_subset)
#endif
      vectors => work
      IF (backend == FM_DIAG_LOCAL .OR. backend == FM_DIAG_TYPE_CUSOLVER) THEN
         IF (aligned_columns(amatrix%matrix_struct, eigenvectors%matrix_struct, nmo)) vectors => eigenvectors
      END IF
      check_eigenvectors = backend /= FM_DIAG_REDUCED .AND. diag_check_requested()
      IF (check_eigenvectors) THEN
         CALL cp_cfm_create(overlap_check, bmatrix%matrix_struct)
         CALL cp_cfm_create(scratch_check, bmatrix%matrix_struct)
         CALL cp_cfm_to_cfm(bmatrix, overlap_check)
         CALL cp_cfm_uplo_to_full(overlap_check, scratch_check)
      END IF

      SELECT CASE (backend)
      CASE (FM_DIAG_LOCAL)
         CALL cp_cfm_geeig_local(amatrix, bmatrix, vectors, eigenvalues, local_ws)
      CASE (FM_DIAG_TYPE_CUSOLVER)
         CALL cp_cfm_general_cusolver(amatrix, bmatrix, vectors, eigenvalues)
#if defined(__parallel)
      CASE (FM_DIAG_TYPE_SCALAPACK)
         CALL cp_cfm_geeig_scalapack(amatrix, bmatrix, work, eigenvalues)
#endif
#if defined(__DLAF)
      CASE (FM_DIAG_TYPE_DLAF)
         CALL cp_dlaf_initialize()
         CALL cp_cfm_diag_gen_dlaf(amatrix, bmatrix, work, eigenvalues)
#endif
      CASE (FM_DIAG_REDUCED)
         ! A requested native solve may have supplied only the upper triangle.
         IF (direct_generalized_diagonalization) THEN
            IF (ASSOCIATED(amatrix%matrix_struct, work%matrix_struct)) THEN
               CALL cp_cfm_uplo_to_full(amatrix, work)
            ELSE
               CALL cp_cfm_uplo_to_full(amatrix)
            END IF
         END IF
         ALLOCATE (evals(amatrix%matrix_struct%nrow_global))
         ! Cholesky decompose S=U(T)U
         CALL cp_cfm_cholesky_decompose(bmatrix)
         ! Invert to get U^(-1)
         CALL cp_cfm_triangular_invert(bmatrix)
         ! Reduce to get U^(-T) * H * U^(-1)
         CALL cp_cfm_triangular_multiply(bmatrix, amatrix, side="R")
         CALL cp_cfm_triangular_multiply(bmatrix, amatrix, transa_tr="C")
         ! Diagonalize
         CALL cp_cfm_heevd(matrix=amatrix, eigenvectors=work, eigenvalues=evals)
         ! Restore vectors C = U^(-1) * C*
         CALL cp_cfm_triangular_multiply(bmatrix, work, n_cols=nmo)
         eigenvalues = evals(1:nmo)
         DEALLOCATE (evals)
      END SELECT

      IF (check_eigenvectors) THEN
         CALL check_generalized_diag(overlap_check, vectors, scratch_check, nmo, backend)
         CALL cp_cfm_release(scratch_check)
         CALL cp_cfm_release(overlap_check)
      END IF
      IF (.NOT. ASSOCIATED(vectors, eigenvectors)) CALL cp_cfm_to_cfm(work, eigenvectors, nmo)
      CALL timestop(handle)

   END SUBROUTINE cp_cfm_geeig

! **************************************************************************************************
!> \brief General Eigenvalue Problem AX = BXE using ScaLAPACK PZHEGVX.
!> \param amatrix ...
!> \param bmatrix ...
!> \param eigenvectors ...
!> \param eigenvalues ...
! **************************************************************************************************
   SUBROUTINE cp_cfm_geeig_scalapack(amatrix, bmatrix, eigenvectors, eigenvalues)

      TYPE(cp_cfm_type), INTENT(IN)                      :: amatrix, bmatrix, eigenvectors
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: eigenvalues

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cp_cfm_geeig_scalapack'

#if defined(__parallel)
      REAL(KIND=dp), PARAMETER                           :: orfac = -1.0_dp, &
                                                            vl = 0.0_dp, &
                                                            vu = 0.0_dp

      COMPLEX(KIND=dp), DIMENSION(:), ALLOCATABLE        :: work
      COMPLEX(KIND=dp), DIMENSION(:, :), POINTER         :: a, b, z
      INTEGER                                            :: handle, info, liwork, lwork, lrwork, &
                                                            m, n, nb, neig, npcol, nprow, nz
      INTEGER, DIMENSION(9)                              :: desca, descb, descz
      INTEGER, DIMENSION(:), ALLOCATABLE                 :: iclustr, ifail, iwork
      REAL(KIND=dp)                                      :: abstol
      REAL(KIND=dp), DIMENSION(:), ALLOCATABLE           :: gap, rwork, w

      INTEGER                                            :: mq0, nn, np0, npe
      INTEGER, EXTERNAL                                  :: iceil, numroc
      REAL(KIND=dp), EXTERNAL                            :: dlamch
#if defined (__HAS_IEEE_EXCEPTIONS)
      LOGICAL, DIMENSION(5)                              :: halt
#endif
#else
      INTEGER                                            :: handle
#endif

      CALL timeset(routineN, handle)

#if defined(__parallel)
      n = amatrix%matrix_struct%nrow_global
      neig = MIN(SIZE(eigenvalues), n)

      IF (neig == 0) THEN
         CALL timestop(handle)
         RETURN
      END IF

      IF (amatrix%matrix_struct%nrow_block /= amatrix%matrix_struct%ncol_block) THEN
         CPABORT("ERROR in "//routineN//": Invalid blocksize (no square blocks) found")
      END IF

      a => amatrix%local_data
      b => bmatrix%local_data
      z => eigenvectors%local_data
      desca(:) = amatrix%matrix_struct%descriptor(:)
      descb(:) = bmatrix%matrix_struct%descriptor(:)
      descz(:) = eigenvectors%matrix_struct%descriptor(:)

      nprow = amatrix%matrix_struct%context%num_pe(1)
      npcol = amatrix%matrix_struct%context%num_pe(2)
      npe = nprow*npcol
      nb = amatrix%matrix_struct%nrow_block
      nn = MAX(n, nb, 2)
      np0 = numroc(nn, nb, 0, 0, nprow)
      mq0 = MAX(numroc(nn, nb, 0, 0, npcol), nb)

      lwork = n + (np0 + mq0 + nb)*nb
      lrwork = 4*n + MAX(5*nn, np0*mq0) + iceil(neig, npe)*nn + MAX(0, neig - 1)*n
      liwork = 6*MAX(n, npe + 1, 4)

      ALLOCATE (gap(npe))
      gap = 0.0_dp
      ALLOCATE (iclustr(2*npe))
      iclustr = 0
      ALLOCATE (ifail(n))
      ifail = 0
      ALLOCATE (iwork(liwork))
      ALLOCATE (rwork(lrwork))
      ALLOCATE (w(n))
      ALLOCATE (work(lwork))

      abstol = 2.0_dp*dlamch("S")

#if defined (__HAS_IEEE_EXCEPTIONS)
      CALL ieee_get_halting_mode(IEEE_ALL, halt)
      CALL ieee_set_halting_mode(IEEE_ALL, .FALSE.)
#endif
      CALL pzhegvx(1, "V", "I", "U", n, a(1, 1), 1, 1, desca, b(1, 1), 1, 1, descb, &
                   vl, vu, 1, neig, abstol, m, nz, w(1), orfac, z(1, 1), 1, 1, descz, &
                   work(1), lwork, rwork(1), lrwork, iwork(1), liwork, ifail(1), &
                   iclustr(1), gap(1), info)
#if defined (__HAS_IEEE_EXCEPTIONS)
      CALL ieee_set_halting_mode(IEEE_ALL, halt)
#endif

      IF (info /= 0 .OR. m < neig .OR. nz < neig) THEN
         CPABORT("ERROR in PZHEGVX (ScaLAPACK), info="//TRIM(cp_to_string(info)))
      END IF

      eigenvalues(:) = 0.0_dp
      eigenvalues(1:neig) = w(1:neig)

      DEALLOCATE (gap, iclustr, ifail, iwork, rwork, w, work)
#else
      MARK_USED(amatrix)
      MARK_USED(bmatrix)
      MARK_USED(eigenvectors)
      MARK_USED(eigenvalues)
      CPABORT("ERROR in "//routineN//": PZHEGVX requested without ScaLAPACK support")
#endif

      CALL timestop(handle)

   END SUBROUTINE cp_cfm_geeig_scalapack

! **************************************************************************************************
!> \brief General Eigenvalue Problem  AX = BXE
!>        Use canonical orthogonalization
!> \param amatrix ...
!> \param bmatrix ...
!> \param eigenvectors ...
!> \param eigenvalues ...
!> \param work ...
!> \param epseig ...
!> \param nmo_retained ...
! **************************************************************************************************
   SUBROUTINE cp_cfm_geeig_canon(amatrix, bmatrix, eigenvectors, eigenvalues, work, epseig, &
                                 nmo_retained)

      TYPE(cp_cfm_type), INTENT(INOUT)                   :: amatrix, bmatrix, eigenvectors
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: eigenvalues
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: work
      REAL(KIND=dp), INTENT(IN)                          :: epseig
      INTEGER, INTENT(OUT), OPTIONAL                     :: nmo_retained

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cp_cfm_geeig_canon'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: cevals
      INTEGER                                            :: handle, i, icol, irow, nao, nc, ncol, &
                                                            nmo, nx
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: evals

      CALL timeset(routineN, handle)

      ! Test sizes
      CALL cp_cfm_get_info(amatrix, nrow_global=nao)
      nmo = SIZE(eigenvalues)
      ALLOCATE (evals(nao), cevals(nao))

      ! Diagonalize -S matrix, this way the NULL space is at the end of the spectrum
      CALL cp_cfm_scale(-z_one, bmatrix)
      CALL cp_cfm_heevd(bmatrix, work, evals)
      evals(:) = -evals(:)
      nc = nao
      DO i = 1, nao
         IF (evals(i) < epseig) THEN
            nc = i - 1
            EXIT
         END IF
      END DO
      CPASSERT(nc /= 0)

      IF (nc /= nao) THEN
         IF (nc < nmo) THEN
            ! Copy NULL space definition to last vectors of eigenvectors (if needed)
            ncol = nmo - nc
            CALL cp_cfm_to_cfm(work, eigenvectors, ncol, nc + 1, nc + 1)
         END IF
         ! Set NULL space in eigenvector matrix of S to zero
         DO icol = nc + 1, nao
            DO irow = 1, nao
               CALL cp_cfm_set_element(work, irow, icol, z_zero)
            END DO
         END DO
         ! Set small eigenvalues to a dummy save value
         evals(nc + 1:nao) = 1.0_dp
      END IF
      ! Calculate U*s**(-1/2)
      cevals(:) = CMPLX(1.0_dp/SQRT(evals(:)), 0.0_dp, KIND=dp)
      CALL cp_cfm_column_scale(work, cevals)
      ! Reduce to get U^(-C) * H * U^(-1)
      CALL cp_cfm_gemm("C", "N", nao, nao, nao, z_one, work, amatrix, z_zero, bmatrix)
      CALL cp_cfm_gemm("N", "N", nao, nao, nao, z_one, bmatrix, work, z_zero, amatrix)
      IF (nc /= nao) THEN
         ! set diagonal values to save large value
         DO icol = nc + 1, nao
            CALL cp_cfm_set_element(amatrix, icol, icol, &
                                    CMPLX(set_removed_eigval_to, 0.0_dp, KIND=dp))
         END DO
      END IF
      ! Diagonalize
      CALL cp_cfm_heevd(amatrix, bmatrix, evals)
      eigenvalues(1:nmo) = evals(1:nmo)
      nx = MIN(nc, nmo)
      ! Restore vectors C = U^(-1) * C*
      CALL cp_cfm_gemm("N", "N", nao, nx, nc, z_one, work, bmatrix, z_zero, eigenvectors)

      ! Number of basis modes that survived the linear-dependency filter. The remaining
      ! nao - nc entries of eigenvalues(:) are the placeholders set above.
      IF (PRESENT(nmo_retained)) nmo_retained = nc

      DEALLOCATE (evals)

      CALL timestop(handle)

   END SUBROUTINE cp_cfm_geeig_canon

! **************************************************************************************************
!> \brief Solve a generalized complex eigenproblem using the local LAPACK backend.
!>        This routine is restricted to a one-rank BLACS grid.  It deliberately
!>        avoids ScaLAPACK so independent k-points can be evaluated concurrently
!>        without making overlapping MPI calls from OpenMP worker threads.
!> \param amatrix Hamiltonian, overwritten
!> \param bmatrix overlap matrix, overwritten
!> \param eigenvectors eigenvectors
!> \param eigenvalues eigenvalues
!> \param ws reusable private LAPACK scratch
! **************************************************************************************************
   SUBROUTINE cp_cfm_geeig_local(amatrix, bmatrix, eigenvectors, eigenvalues, ws)

      TYPE(cp_cfm_type), INTENT(IN)                      :: amatrix, bmatrix, eigenvectors
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: eigenvalues
      TYPE(cp_cfm_diag_workspace_type), INTENT(INOUT)    :: ws

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cp_cfm_geeig_local'

      COMPLEX(KIND=dp), DIMENSION(:, :), POINTER         :: a, b, z
      INTEGER                                            :: handle, info, n, nmo
#if defined (__HAS_IEEE_EXCEPTIONS)
      LOGICAL, DIMENSION(5)                              :: halt
#endif

      CALL timeset(routineN, handle)

      CPASSERT(PRODUCT(amatrix%matrix_struct%context%num_pe) == 1)
      n = amatrix%matrix_struct%nrow_global
      nmo = MIN(n, SIZE(eigenvalues))
      a => amatrix%local_data
      b => bmatrix%local_data
      z => eigenvectors%local_data

      CALL cp_cfm_local_workspace_prepare(ws, n, a, b)

#if defined (__HAS_IEEE_EXCEPTIONS)
      CALL ieee_get_halting_mode(IEEE_ALL, halt)
      CALL ieee_set_halting_mode(IEEE_ALL, .FALSE.)
#endif
      IF (ws%use_hegv) THEN
         CALL zhegv(1, 'V', 'U', n, a(1, 1), SIZE(a, 1), b(1, 1), SIZE(b, 1), ws%evals(1), &
                    ws%work(1), SIZE(ws%work), ws%rwork(1), info)
      ELSE
         CALL zhegvd(1, 'V', 'U', n, a(1, 1), SIZE(a, 1), b(1, 1), SIZE(b, 1), ws%evals(1), &
                     ws%work(1), SIZE(ws%work), ws%rwork(1), SIZE(ws%rwork), ws%iwork(1), SIZE(ws%iwork), info)
      END IF
#if defined (__HAS_IEEE_EXCEPTIONS)
      CALL ieee_set_halting_mode(IEEE_ALL, halt)
#endif
      IF (info /= 0) THEN
         CALL cp_abort(__LOCATION__, "Local "//TRIM(MERGE("ZHEGV ", "ZHEGVD", ws%use_hegv))// &
                       " failed, info="//TRIM(cp_to_string(info)))
      END IF

      eigenvalues(1:nmo) = ws%evals(1:nmo)
      z(1:n, 1:nmo) = a(1:n, 1:nmo)

      CALL timestop(handle)

   END SUBROUTINE cp_cfm_geeig_local

! **************************************************************************************************
!> \brief Canonical generalized complex diagonalization on a one-rank BLACS grid.
!> \param amatrix Hamiltonian, overwritten
!> \param bmatrix overlap matrix, overwritten and used as work storage
!> \param eigenvectors eigenvectors
!> \param eigenvalues eigenvalues
!> \param work work matrix
!> \param epseig overlap eigenvalue threshold
!> \param ws reusable private LAPACK scratch
! **************************************************************************************************
   SUBROUTINE cp_cfm_geeig_canon_local(amatrix, bmatrix, eigenvectors, eigenvalues, work, epseig, ws)

      TYPE(cp_cfm_type), INTENT(IN)                      :: amatrix, bmatrix, eigenvectors
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: eigenvalues
      TYPE(cp_cfm_type), INTENT(IN)                      :: work
      REAL(KIND=dp), INTENT(IN)                          :: epseig
      TYPE(cp_cfm_diag_workspace_type), INTENT(INOUT)    :: ws

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cp_cfm_geeig_canon_local'

      COMPLEX(KIND=dp), DIMENSION(:, :), POINTER         :: a, b, u, z
      INTEGER                                            :: handle, i, info, n, nc, nmo, nx

      CALL timeset(routineN, handle)

      CPASSERT(PRODUCT(amatrix%matrix_struct%context%num_pe) == 1)
      n = amatrix%matrix_struct%nrow_global
      nmo = MIN(n, SIZE(eigenvalues))
      a => amatrix%local_data
      b => bmatrix%local_data
      u => work%local_data
      z => eigenvectors%local_data
      CALL cp_cfm_local_workspace_prepare(ws, n, b)

      b(1:n, 1:n) = -b(1:n, 1:n)
      CALL cp_cfm_heevd_local(b, u, info, ws)
      IF (info /= 0) THEN
         CALL cp_abort(__LOCATION__, "Local overlap ZHEEVD failed, info="//TRIM(cp_to_string(info)))
      END IF
      ws%evals(:) = -ws%evals(:)
      nc = n
      DO i = 1, n
         IF (ws%evals(i) < epseig) THEN
            nc = i - 1
            EXIT
         END IF
      END DO
      CPASSERT(nc /= 0)

      IF (nc < n) THEN
         IF (nc < nmo) z(1:n, nc + 1:nmo) = u(1:n, nc + 1:nmo)
         u(1:n, nc + 1:n) = z_zero
         ws%evals(nc + 1:n) = 1.0_dp
      END IF
      DO i = 1, n
         u(1:n, i) = u(1:n, i)/SQRT(ws%evals(i))
      END DO

      CALL zgemm('C', 'N', n, n, n, z_one, u(1, 1), SIZE(u, 1), a(1, 1), SIZE(a, 1), &
                 z_zero, b(1, 1), SIZE(b, 1))
      CALL zgemm('N', 'N', n, n, n, z_one, b(1, 1), SIZE(b, 1), u(1, 1), SIZE(u, 1), &
                 z_zero, a(1, 1), SIZE(a, 1))
      IF (nc < n) THEN
         DO i = nc + 1, n
            a(i, i) = CMPLX(10000.0_dp, 0.0_dp, KIND=dp)
         END DO
      END IF

      CALL cp_cfm_heevd_local(a, b, info, ws)
      IF (info /= 0) THEN
         CALL cp_abort(__LOCATION__, "Local Hamiltonian ZHEEVD failed, info="//TRIM(cp_to_string(info)))
      END IF
      eigenvalues(1:nmo) = ws%evals(1:nmo)
      nx = MIN(nc, nmo)
      CALL zgemm('N', 'N', n, nx, nc, z_one, u(1, 1), SIZE(u, 1), b(1, 1), SIZE(b, 1), &
                 z_zero, z(1, 1), SIZE(z, 1))

      CALL timestop(handle)

   END SUBROUTINE cp_cfm_geeig_canon_local

! **************************************************************************************************
!> \brief Local LAPACK ZHEEVD with prepared scratch, without allocation or communication.
!> \param matrix input matrix, overwritten by eigenvectors
!> \param vectors optional copy of the eigenvectors
!> \param info ...
!> \param ws prepared private LAPACK scratch
! **************************************************************************************************
   SUBROUTINE cp_cfm_heevd_local(matrix, vectors, info, ws)

      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(INOUT)   :: matrix
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(INOUT), OPTIONAL :: vectors
      INTEGER, INTENT(OUT)                               :: info

      TYPE(cp_cfm_diag_workspace_type), INTENT(INOUT)    :: ws
      INTEGER                                            :: n
#if defined (__HAS_IEEE_EXCEPTIONS)
      LOGICAL, DIMENSION(5)                              :: halt
#endif

      n = ws%n
#if defined (__HAS_IEEE_EXCEPTIONS)
      CALL ieee_get_halting_mode(IEEE_ALL, halt)
      CALL ieee_set_halting_mode(IEEE_ALL, .FALSE.)
#endif
      CALL zheevd('V', 'U', n, matrix(1, 1), SIZE(matrix, 1), ws%evals(1), &
                  ws%work(1), SIZE(ws%work), ws%rwork(1), SIZE(ws%rwork), ws%iwork(1), SIZE(ws%iwork), info)
#if defined (__HAS_IEEE_EXCEPTIONS)
      CALL ieee_set_halting_mode(IEEE_ALL, halt)
#endif
      IF (PRESENT(vectors)) vectors(1:n, 1:n) = matrix(1:n, 1:n)

   END SUBROUTINE cp_cfm_heevd_local

! **************************************************************************************************
!> \brief Query LAPACK once per matrix order/solver and retain private scratch across k points.
!> \param ws caller-owned workspace
!> \param n matrix order
!> \param a query matrix; workspace queries do not read its values
!> \param b optional overlap selects a generalized driver; otherwise query ZHEEVD
! **************************************************************************************************
   SUBROUTINE cp_cfm_local_workspace_prepare(ws, n, a, b)
      TYPE(cp_cfm_diag_workspace_type), INTENT(INOUT)    :: ws
      INTEGER, INTENT(IN)                                :: n
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: a(:, :)
      COMPLEX(KIND=dp), INTENT(INOUT), OPTIONAL          :: b(:, :)

      COMPLEX(KIND=dp)                                   :: work(1)
      INTEGER                                            :: info, iwork(1), lrwork, lwork
      REAL(KIND=dp)                                      :: rwork(1)

      IF (ws%n == n .AND. (ws%generalized .EQV. PRESENT(b))) RETURN
      IF (ALLOCATED(ws%work)) DEALLOCATE (ws%work, ws%rwork, ws%iwork, ws%evals)
      ALLOCATE (ws%evals(n))
      ws%use_hegv = .FALSE.
      IF (PRESENT(b)) THEN
         ws%use_hegv = .NOT. local_gvd_fits(n, .TRUE.)
         IF (.NOT. ws%use_hegv) THEN
            CALL zhegvd(1, 'V', 'U', n, a(1, 1), SIZE(a, 1), b(1, 1), SIZE(b, 1), ws%evals(1), &
                        work(1), -1, rwork(1), -1, iwork(1), -1, info)
            CPASSERT(info == 0)
            lwork = lapack_query_size(REAL(work(1), dp))
            lrwork = lapack_query_size(rwork(1))
            ws%use_hegv = MIN(lwork, lrwork, iwork(1)) <= 0
         END IF
         IF (ws%use_hegv) THEN
            CPASSERT(n <= HUGE(n)/3)
            CALL zhegv(1, 'V', 'U', n, a(1, 1), SIZE(a, 1), b(1, 1), SIZE(b, 1), ws%evals(1), &
                       work(1), -1, rwork(1), info)
            CPASSERT(info == 0)
            lwork = MAX(1, 2*n - 1, lapack_query_size(REAL(work(1), dp)))
            lrwork = MAX(1, 3*n - 2)
            iwork(1) = 1
         END IF
      ELSE
         CALL zheevd('V', 'U', n, a(1, 1), SIZE(a, 1), ws%evals(1), work(1), -1, rwork(1), -1, iwork(1), -1, info)
         IF (info /= 0) THEN
            CALL cp_abort(__LOCATION__, "Local ZHEEVD workspace query failed, info="//TRIM(cp_to_string(info)))
         END IF
         lwork = MAX(1, CEILING(REAL(work(1), dp)))
         lrwork = MAX(1, CEILING(rwork(1)))
      END IF
      ALLOCATE (ws%work(lwork), ws%rwork(lrwork), ws%iwork(MAX(1, iwork(1))))
      ws%n = n
      ws%generalized = PRESENT(b)
   END SUBROUTINE cp_cfm_local_workspace_prepare

END MODULE cp_cfm_diag
