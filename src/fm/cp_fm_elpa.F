!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Wrapper for ELPA (diagonalization and Cholesky decomposition)
!> \author Ole Schuett
! **************************************************************************************************
MODULE cp_fm_elpa
   USE cp_log_handling, ONLY: cp_to_string
   USE machine, ONLY: m_cpuid_static, &
                      MACHINE_CPU_GENERIC, &
                      MACHINE_X86_SSE4, &
                      MACHINE_X86_AVX, &
                      MACHINE_X86_AVX2, &
                      MACHINE_X86_AVX512
   USE cp_blacs_env, ONLY: cp_blacs_env_type
   USE cp_fm_basic_linalg, ONLY: cp_fm_uplo_to_full
   USE cp_fm_diag_utils, ONLY: cp_fm_redistribute_start, &
                               cp_fm_redistribute_end, &
                               cp_fm_redistribute_info
   USE cp_fm_struct, ONLY: cp_fm_struct_get
   USE cp_fm_types, ONLY: cp_fm_type, &
                          cp_fm_to_fm, &
                          cp_fm_release, &
                          cp_fm_create, &
                          cp_fm_write_info
   USE cp_log_handling, ONLY: cp_get_default_logger, &
                              cp_logger_get_default_io_unit, &
                              cp_logger_type
   USE kinds, ONLY: default_string_length, dp
   USE message_passing, ONLY: mp_comm_type
   USE OMP_LIB, ONLY: omp_get_max_threads
#if defined(__HAS_IEEE_EXCEPTIONS)
   USE ieee_exceptions, ONLY: ieee_get_halting_mode, &
                              ieee_set_halting_mode, &
                              IEEE_ALL
#endif
#include "../base/base_uses.f90"

#if defined(__ELPA)
   USE elpa_constants, ONLY: ELPA_SOLVER_1STAGE, ELPA_SOLVER_2STAGE, ELPA_OK, &
                             ELPA_2STAGE_REAL_INVALID, &
                             ELPA_2STAGE_REAL_DEFAULT, &
                             ELPA_2STAGE_REAL_GENERIC, &
                             ELPA_2STAGE_REAL_GENERIC_SIMPLE, &
                             ELPA_2STAGE_REAL_BGP, &
                             ELPA_2STAGE_REAL_BGQ, &
                             ELPA_2STAGE_REAL_SSE_ASSEMBLY, &
                             ELPA_2STAGE_REAL_SSE_BLOCK2, &
                             ELPA_2STAGE_REAL_SSE_BLOCK4, &
                             ELPA_2STAGE_REAL_SSE_BLOCK6, &
                             ELPA_2STAGE_REAL_AVX_BLOCK2, &
                             ELPA_2STAGE_REAL_AVX_BLOCK4, &
                             ELPA_2STAGE_REAL_AVX_BLOCK6, &
                             ELPA_2STAGE_REAL_AVX2_BLOCK2, &
                             ELPA_2STAGE_REAL_AVX2_BLOCK4, &
                             ELPA_2STAGE_REAL_AVX2_BLOCK6, &
                             ELPA_2STAGE_REAL_AVX512_BLOCK2, &
                             ELPA_2STAGE_REAL_AVX512_BLOCK4, &
                             ELPA_2STAGE_REAL_AVX512_BLOCK6, &
                             ELPA_2STAGE_REAL_NVIDIA_GPU, &
                             ELPA_2STAGE_REAL_AMD_GPU, &
                             ELPA_2STAGE_REAL_INTEL_GPU_SYCL

   USE elpa, ONLY: elpa_t, elpa_init, elpa_uninit, &
                   elpa_allocate, elpa_deallocate
#endif

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'cp_fm_elpa'

#if defined(__ELPA)
   INTEGER, DIMENSION(21), PARAMETER :: elpa_kernel_ids = [ &
                                        ELPA_2STAGE_REAL_INVALID, & ! auto
                                        ELPA_2STAGE_REAL_GENERIC, &
                                        ELPA_2STAGE_REAL_GENERIC_SIMPLE, &
                                        ELPA_2STAGE_REAL_BGP, &
                                        ELPA_2STAGE_REAL_BGQ, &
                                        ELPA_2STAGE_REAL_SSE_ASSEMBLY, &
                                        ELPA_2STAGE_REAL_SSE_BLOCK2, &
                                        ELPA_2STAGE_REAL_SSE_BLOCK4, &
                                        ELPA_2STAGE_REAL_SSE_BLOCK6, &
                                        ELPA_2STAGE_REAL_AVX_BLOCK2, &
                                        ELPA_2STAGE_REAL_AVX_BLOCK4, &
                                        ELPA_2STAGE_REAL_AVX_BLOCK6, &
                                        ELPA_2STAGE_REAL_AVX2_BLOCK2, &
                                        ELPA_2STAGE_REAL_AVX2_BLOCK4, &
                                        ELPA_2STAGE_REAL_AVX2_BLOCK6, &
                                        ELPA_2STAGE_REAL_AVX512_BLOCK2, &
                                        ELPA_2STAGE_REAL_AVX512_BLOCK4, &
                                        ELPA_2STAGE_REAL_AVX512_BLOCK6, &
                                        ELPA_2STAGE_REAL_NVIDIA_GPU, &
                                        ELPA_2STAGE_REAL_AMD_GPU, &
                                        ELPA_2STAGE_REAL_INTEL_GPU_SYCL]

   CHARACTER(LEN=14), DIMENSION(SIZE(elpa_kernel_ids)), PARAMETER :: &
      elpa_kernel_names = [CHARACTER(LEN=14) :: &
                           "AUTO", &
                           "GENERIC", &
                           "GENERIC_SIMPLE", &
                           "BGP", &
                           "BGQ", &
                           "SSE", &
                           "SSE_BLOCK2", &
                           "SSE_BLOCK4", &
                           "SSE_BLOCK6", &
                           "AVX_BLOCK2", &
                           "AVX_BLOCK4", &
                           "AVX_BLOCK6", &
                           "AVX2_BLOCK2", &
                           "AVX2_BLOCK4", &
                           "AVX2_BLOCK6", &
                           "AVX512_BLOCK2", &
                           "AVX512_BLOCK4", &
                           "AVX512_BLOCK6", &
                           "NVIDIA_GPU", &
                           "AMD_GPU", &
                           "INTEL_GPU"]

   CHARACTER(LEN=44), DIMENSION(SIZE(elpa_kernel_ids)), PARAMETER :: &
      elpa_kernel_descriptions = [CHARACTER(LEN=44) :: &
                                  "Automatically selected kernel", &
                                  "Generic kernel", &
                                  "Simplified generic kernel", &
                                  "Kernel optimized for IBM BGP", &
                                  "Kernel optimized for IBM BGQ", &
                                  "Kernel optimized for x86_64/SSE", &
                                  "Kernel optimized for x86_64/SSE (block=2)", &
                                  "Kernel optimized for x86_64/SSE (block=4)", &
                                  "Kernel optimized for x86_64/SSE (block=6)", &
                                  "Kernel optimized for Intel AVX (block=2)", &
                                  "Kernel optimized for Intel AVX (block=4)", &
                                  "Kernel optimized for Intel AVX (block=6)", &
                                  "Kernel optimized for Intel AVX2 (block=2)", &
                                  "Kernel optimized for Intel AVX2 (block=4)", &
                                  "Kernel optimized for Intel AVX2 (block=6)", &
                                  "Kernel optimized for Intel AVX-512 (block=2)", &
                                  "Kernel optimized for Intel AVX-512 (block=4)", &
                                  "Kernel optimized for Intel AVX-512 (block=6)", &
                                  "Kernel targeting Nvidia GPUs", &
                                  "Kernel targeting AMD GPUs", &
                                  "Kernel targeting Intel GPUs"]
#else
   INTEGER, DIMENSION(1), PARAMETER :: elpa_kernel_ids = [-1]
   CHARACTER(LEN=14), DIMENSION(1), PARAMETER :: elpa_kernel_names = ["AUTO"]
   CHARACTER(LEN=44), DIMENSION(1), PARAMETER :: elpa_kernel_descriptions = ["Automatically selected kernel"]
#endif

#if defined(__ELPA)
   INTEGER, SAVE :: elpa_kernel = elpa_kernel_ids(1) ! auto
#endif
   LOGICAL, SAVE :: elpa_library_initialized = .FALSE.

   ! elpa_qr_unsafe: disable block size limitations
   LOGICAL, SAVE :: elpa_qr_unsafe = .TRUE., &
                    elpa_print = .FALSE., &
                    elpa_qr = .FALSE.

   LOGICAL, SAVE :: elpa_one_stage = .FALSE.
   LOGICAL, SAVE :: elpa_auto_stage = .FALSE., elpa_gpu_available = .TRUE.

#if defined(__ELPA)
   ! Cached ELPA object for Cholesky decompositions, keyed by the matrix geometry
   ! and communicator. Setting up an ELPA GPU object is expensive and must not be
   ! repeated for every decomposition (e.g. per SCF step).
   CLASS(elpa_t), POINTER, SAVE :: cached_cholesky_elpa_obj => NULL()
   INTEGER, SAVE :: cache_na = -1, cache_local_nrows = -1, cache_local_ncols = -1, &
                    cache_nblk = -1, cache_comm = -1, cache_prow = -1, cache_pcol = -1, &
                    cache_gpu_kind = -1
#endif

   PUBLIC :: cp_fm_diag_elpa, &
             cp_fm_cholesky_elpa, &
             cp_fm_cholesky_invert_elpa, &
             cp_fm_elpa_cholesky_usable, &
             cp_fm_elpa_cholesky_finalize, &
             set_elpa_kernel, &
             set_elpa_options, &
             elpa_one_stage, &
             elpa_auto_stage, elpa_gpu_available, elpa_select_one_stage, &
             elpa_print, &
             elpa_qr, &
             elpa_kernel_ids, &
             elpa_kernel_names, &
             elpa_kernel_descriptions, &
             initialize_elpa_library, &
             finalize_elpa_library, &
             ensure_elpa_initialized, &
             elpa_cholesky_gpu_kind

CONTAINS

! **************************************************************************************************
!> \brief Choose the ELPA stage after redistribution, using the active kernel and communicator.
!> \param n matrix order
!> \param nev number of requested eigenvectors
!> \param nranks ranks participating in this solve
!> \param is_complex complex rather than real matrix
!> \param nvidia NVIDIA GPU kernel
!> \param intel Intel GPU kernel
!> \param generic generic CPU kernel
!> \return Whether to use the one-stage algorithm
! **************************************************************************************************
   LOGICAL FUNCTION elpa_select_one_stage(n, nev, nranks, is_complex, nvidia, intel, generic) RESULT(one_stage)
      INTEGER, INTENT(IN)                                :: n, nev, nranks
      LOGICAL, INTENT(IN)                                :: is_complex, nvidia, intel, generic

      one_stage = elpa_one_stage
      IF (.NOT. elpa_auto_stage) RETURN
      one_stage = intel
      IF (nranks == 1 .AND. (nvidia .OR. generic)) THEN
         ! With one rank the NVIDIA crossover occurs earlier for Hermitian
         ! matrices. On the CPU the cost of backtransforming the requested
         ! eigenvectors weighs more heavily than the matrix order alone.
         IF (is_complex) THEN
            one_stage = (nvidia .AND. n >= 1024) .OR. (generic .AND. nev >= n - nev)
         ELSE IF (nvidia) THEN
            one_stage = n >= 2048 .AND. nev >= n - nev
         ELSE IF (n >= 512 .AND. n <= 2048) THEN
            one_stage = nev == n .OR. (n <= 1024 .AND. nev >= n - nev)
         END IF
      END IF
   END FUNCTION elpa_select_one_stage

#if defined(__ELPA)
! **************************************************************************************************
!> \brief Return a printable name for an ELPA real kernel.
!> \param kernel ELPA real kernel id
!> \return ...
! **************************************************************************************************
   FUNCTION get_elpa_kernel_name(kernel) RESULT(kernel_name)
      INTEGER, INTENT(IN)                                :: kernel
      CHARACTER(LEN=default_string_length)               :: kernel_name

      INTEGER                                            :: i

      kernel_name = "id: "//TRIM(ADJUSTL(cp_to_string(kernel)))
      DO i = 1, SIZE(elpa_kernel_ids)
         IF (elpa_kernel_ids(i) == kernel) THEN
            kernel_name = elpa_kernel_names(i)
            EXIT
         END IF
      END DO
   END FUNCTION get_elpa_kernel_name
#endif

! **************************************************************************************************
!> \brief Initialize the ELPA library
! **************************************************************************************************
   SUBROUTINE initialize_elpa_library()
#if defined(__ELPA)
      IF (elpa_library_initialized) RETURN
      IF (elpa_init(20180525) /= ELPA_OK) THEN
         CPABORT("The linked ELPA library does not support the required API version")
      END IF
      elpa_library_initialized = .TRUE.
#else
      CPABORT("Initialization of ELPA library requested but not enabled during build")
#endif
   END SUBROUTINE initialize_elpa_library

! **************************************************************************************************
!> \brief Set options for the current input, independently of library initialization.
!> \param one_stage explicit stage selection
!> \param qr enable the two-stage QR variant on suitable real matrices
!> \param should_print print diagonalization information
!> \param auto_stage select the stage for each solve
!> \param gpu_available every participating rank has a device
! **************************************************************************************************
   SUBROUTINE set_elpa_options(one_stage, qr, should_print, auto_stage, gpu_available)
      LOGICAL, INTENT(IN)                                :: one_stage, qr, should_print
      LOGICAL, INTENT(IN), OPTIONAL                      :: auto_stage, gpu_available

      elpa_one_stage = one_stage
      elpa_qr = qr
      elpa_print = should_print
      elpa_auto_stage = .FALSE.
      IF (PRESENT(auto_stage)) elpa_auto_stage = auto_stage
      elpa_gpu_available = .TRUE.
      IF (PRESENT(gpu_available)) elpa_gpu_available = gpu_available
   END SUBROUTINE set_elpa_options

! **************************************************************************************************
!> \brief Finalize the ELPA library
! **************************************************************************************************
   SUBROUTINE finalize_elpa_library()
#if defined(__ELPA)
      IF (.NOT. elpa_library_initialized) RETURN
      CALL elpa_uninit()
      elpa_library_initialized = .FALSE.
#else
      CPABORT("Finalization of ELPA library requested but not enabled during build")
#endif
   END SUBROUTINE finalize_elpa_library

! **************************************************************************************************
!> \brief Initialize the ELPA library if it has not been initialized yet.
!>        This allows ELPA users besides the diagonalization library
!>        (e.g. the ELPA Cholesky backend) to initialize ELPA on demand
!>        without interfering with the diagonalization library setup.
! **************************************************************************************************
   SUBROUTINE ensure_elpa_initialized()
      CALL initialize_elpa_library()
   END SUBROUTINE ensure_elpa_initialized

! **************************************************************************************************
!> \brief Return the GPU kind selected for ELPA Cholesky decompositions.
!> \return 0 if no GPU ELPA kernel is selected (or ELPA GPU support is unavailable),
!>         1 for NVIDIA, 2 for AMD, and 3 for Intel GPUs.
!> \note A return value of 0 means the CPU path of ELPA's Cholesky decomposition is used.
! **************************************************************************************************
   INTEGER FUNCTION elpa_cholesky_gpu_kind() RESULT(kind)
      kind = 0
#if defined(__ELPA) && !defined(__NO_OFFLOAD_ELPA)
      IF (.NOT. elpa_gpu_available) RETURN
      SELECT CASE (elpa_kernel)
      CASE (ELPA_2STAGE_REAL_NVIDIA_GPU)
#if defined(__OFFLOAD_CUDA)
         kind = 1
#endif
      CASE (ELPA_2STAGE_REAL_AMD_GPU)
#if defined(__OFFLOAD_HIP)
         kind = 2
#endif
      CASE (ELPA_2STAGE_REAL_INTEL_GPU_SYCL)
#if defined(__OFFLOAD_OPENCL)
         kind = 3
#endif
      END SELECT
#endif
   END FUNCTION elpa_cholesky_gpu_kind

! **************************************************************************************************
!> \brief Sets the active ELPA kernel.
!> \param requested_kernel one of the elpa_kernel_ids
! **************************************************************************************************
   SUBROUTINE set_elpa_kernel(requested_kernel)
      INTEGER, INTENT(IN)                                :: requested_kernel

#if defined(__ELPA)
      INTEGER                                            :: cpuid

      elpa_kernel = requested_kernel

      ! Resolve AUTO kernel.
      IF (elpa_kernel == ELPA_2STAGE_REAL_INVALID) THEN
         cpuid = m_cpuid_static()
         SELECT CASE (cpuid)
         CASE (MACHINE_CPU_GENERIC)
            elpa_kernel = ELPA_2STAGE_REAL_GENERIC
         CASE (MACHINE_X86_SSE4)
            elpa_kernel = ELPA_2STAGE_REAL_SSE_BLOCK4
         CASE (MACHINE_X86_AVX)
            elpa_kernel = ELPA_2STAGE_REAL_AVX_BLOCK4
         CASE (MACHINE_X86_AVX2)
            elpa_kernel = ELPA_2STAGE_REAL_AVX2_BLOCK4
         CASE (MACHINE_X86_AVX512)
            elpa_kernel = ELPA_2STAGE_REAL_AVX512_BLOCK4
         END SELECT

         ! Prefer GPU kernel if available.
#if !defined(__NO_OFFLOAD_ELPA)
#if defined(__OFFLOAD_CUDA)
         IF (elpa_gpu_available) elpa_kernel = ELPA_2STAGE_REAL_NVIDIA_GPU
#endif
#if defined(__OFFLOAD_HIP)
         IF (elpa_gpu_available) elpa_kernel = ELPA_2STAGE_REAL_AMD_GPU
#endif
#if defined(__OFFLOAD_OPENCL)
         IF (elpa_gpu_available) elpa_kernel = ELPA_2STAGE_REAL_INTEL_GPU_SYCL
#endif
#endif
         ! If we could not find a suitable kernel then use ELPA_2STAGE_REAL_DEFAULT.
         IF (elpa_kernel == ELPA_2STAGE_REAL_INVALID) THEN
            elpa_kernel = ELPA_2STAGE_REAL_DEFAULT
         END IF
      END IF
#else
      MARK_USED(requested_kernel)
#endif
   END SUBROUTINE set_elpa_kernel

#if defined(__ELPA)
! **************************************************************************************************
!> \brief Configure the basic matrix handle options on an ELPA object and run setup().
!>        Shared by the diagonalization and Cholesky ELPA backends.
!> \param elpa_obj the ELPA object, already allocated
!> \param n global matrix order
!> \param nev number of eigenvectors (0 for Cholesky)
!> \param n_rows local rows
!> \param n_cols local columns
!> \param n_blk block size
!> \param group communicator
!> \param myprow process row coordinate in the 2D grid
!> \param mypcol process column coordinate in the 2D grid
! **************************************************************************************************
   SUBROUTINE elpa_set_matrix_handle(elpa_obj, n, nev, n_rows, n_cols, n_blk, group, myprow, mypcol)
      CLASS(elpa_t), INTENT(INOUT), POINTER              :: elpa_obj
      INTEGER, INTENT(IN)                                :: n, nev, n_rows, n_cols, n_blk
      TYPE(mp_comm_type), INTENT(IN)                     :: group
      INTEGER, INTENT(IN)                                :: myprow, mypcol

      INTEGER                                            :: success

      CALL elpa_obj%set("na", n, success)
      CPASSERT(success == ELPA_OK)

      CALL elpa_obj%set("nev", nev, success)
      CPASSERT(success == ELPA_OK)

      CALL elpa_obj%set("local_nrows", n_rows, success)
      CPASSERT(success == ELPA_OK)

      CALL elpa_obj%set("local_ncols", n_cols, success)
      CPASSERT(success == ELPA_OK)

      CALL elpa_obj%set("nblk", n_blk, success)
      CPASSERT(success == ELPA_OK)

      CALL elpa_obj%set("mpi_comm_parent", group%get_handle(), success)
      CPASSERT(success == ELPA_OK)

      CALL elpa_obj%set("process_row", myprow, success)
      CPASSERT(success == ELPA_OK)

      CALL elpa_obj%set("process_col", mypcol, success)
      CPASSERT(success == ELPA_OK)

      success = elpa_obj%setup()
      CPASSERT(success == ELPA_OK)
   END SUBROUTINE elpa_set_matrix_handle
#endif

! **************************************************************************************************
!> \brief Driver routine to diagonalize a FM matrix with the ELPA library.
!> \param matrix the matrix that is diagonalized
!> \param eigenvectors eigenvectors of the input matrix
!> \param eigenvalues eigenvalues of the input matrix
! **************************************************************************************************
   SUBROUTINE cp_fm_diag_elpa(matrix, eigenvectors, eigenvalues)
      TYPE(cp_fm_type), INTENT(IN)                       :: matrix, eigenvectors
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: eigenvalues

#if defined(__ELPA)
      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'cp_fm_diag_elpa'

      INTEGER                                            :: handle
      TYPE(cp_fm_type)                                   :: eigenvectors_new, matrix_new
      TYPE(cp_fm_redistribute_info)                      :: rdinfo

      CALL timeset(routineN, handle)

      ! Determine if the input matrix needs to be redistributed before diagonalization.
      ! Heuristics are used to determine the optimal number of CPUs for diagonalization.
      ! The redistributed matrix is stored in matrix_new, which is just a pointer
      ! to the original matrix if no redistribution is required.
      ! With ELPA, we have to make sure that all processor columns have nonzero width
      CALL cp_fm_redistribute_start(matrix, eigenvectors, matrix_new, eigenvectors_new, &
                                    caller_is_elpa=.TRUE., redist_info=rdinfo)

      ! Call ELPA on CPUs that hold the new matrix
      IF (ASSOCIATED(matrix_new%matrix_struct)) THEN
         CALL cp_fm_diag_elpa_base(matrix_new, eigenvectors_new, eigenvalues, rdinfo)
      END IF

      ! Redistribute results and clean up
      CALL cp_fm_redistribute_end(matrix, eigenvectors, eigenvalues, matrix_new, eigenvectors_new)

      CALL timestop(handle)
#else
      eigenvalues = 0
      MARK_USED(matrix)
      MARK_USED(eigenvectors)

      CPABORT("CP2K compiled without the ELPA library.")
#endif
   END SUBROUTINE cp_fm_diag_elpa

#if defined(__ELPA)
! **************************************************************************************************
!> \brief Actual routine that calls ELPA to diagonalize a FM matrix.
!> \param matrix the matrix that is diagonalized
!> \param eigenvectors eigenvectors of the input matrix
!> \param eigenvalues eigenvalues of the input matrix
!> \param rdinfo ...
! **************************************************************************************************
   SUBROUTINE cp_fm_diag_elpa_base(matrix, eigenvectors, eigenvalues, rdinfo)

      TYPE(cp_fm_type), INTENT(IN)                       :: matrix, eigenvectors
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: eigenvalues
      TYPE(cp_fm_redistribute_info), INTENT(IN)          :: rdinfo

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cp_fm_diag_elpa_base'

      INTEGER                                            :: handle

      CLASS(elpa_t), POINTER                             :: elpa_obj
      CHARACTER(LEN=default_string_length)               :: kernel_name, message
      TYPE(mp_comm_type)                                 :: group
      INTEGER                                  :: fallback_kernel, &
                                                  mypcol, myprow, n, &
                                                  n_rows, n_cols, &
                                                  nblk, neig, io_unit, &
                                                  success, debug_value
      LOGICAL                                            :: use_qr, check_eigenvalues, one_stage
      REAL(KIND=dp), DIMENSION(:), ALLOCATABLE           :: eval, eval_noqr
      TYPE(cp_blacs_env_type), POINTER                   :: context
      TYPE(cp_fm_type)                                   :: matrix_noqr, eigenvectors_noqr
      TYPE(cp_logger_type), POINTER                      :: logger
      REAL(KIND=dp), PARAMETER                           :: th = 1.0E-14_dp
      INTEGER, DIMENSION(:), POINTER                     :: ncol_locals
#if defined(__HAS_IEEE_EXCEPTIONS)
      LOGICAL, DIMENSION(5)                              :: halt
#endif

      CALL timeset(routineN, handle)
      NULLIFY (logger)
      NULLIFY (ncol_locals)

      check_eigenvalues = .FALSE.

      logger => cp_get_default_logger()
      io_unit = cp_logger_get_default_io_unit(logger)

      n = matrix%matrix_struct%nrow_global
      context => matrix%matrix_struct%context
      group = matrix%matrix_struct%para_env

      myprow = context%mepos(1)
      mypcol = context%mepos(2)

      ! elpa needs the full matrix
      CALL cp_fm_uplo_to_full(matrix, eigenvectors)

      CALL cp_fm_struct_get(matrix%matrix_struct, &
                            local_leading_dimension=n_rows, &
                            ncol_local=n_cols, &
                            nrow_block=nblk, &
                            ncol_locals=ncol_locals)

      ! ELPA will fail in 'solve_tridi', with no useful error message, fail earlier
      IF (io_unit > 0 .AND. ANY(ncol_locals == 0)) THEN
         CALL rdinfo%write(io_unit)
         CALL cp_fm_write_info(matrix, io_unit)
         CPABORT("ELPA [pre-fail]: Problem contains processor column with zero width.")
      END IF

      neig = SIZE(eigenvalues, 1)
      ! Decide if matrix is suitable for ELPA to use QR
      ! The definition of what is considered a suitable matrix depends on the ELPA version
      ! The relevant ELPA files to check are
      !     - Proper matrix order:  src/elpa2/elpa2_template.F90
      !     - Proper block size:    test/Fortran/test.F90
      ! Note that the names of these files might change in different ELPA versions
      ! Matrix order must be even
      use_qr = elpa_qr .AND. (MODULO(n, 2) == 0)
      ! Matrix order and block size must be greater than or equal to 64
      IF (.NOT. elpa_qr_unsafe) THEN
         use_qr = use_qr .AND. (n >= 64) .AND. (nblk >= 64)
      END IF
      one_stage = elpa_select_one_stage(n, neig, group%num_pe, .FALSE., elpa_kernel == ELPA_2STAGE_REAL_NVIDIA_GPU, &
                                        elpa_kernel == ELPA_2STAGE_REAL_INTEL_GPU_SYCL, elpa_kernel == ELPA_2STAGE_REAL_GENERIC)
      IF (elpa_auto_stage .AND. use_qr) one_stage = .FALSE.
      IF (one_stage) use_qr = .FALSE.

      ! Check if eigenvalues computed with elpa_qr_unsafe should be verified
      IF (use_qr .AND. elpa_qr_unsafe .AND. elpa_print) THEN
         check_eigenvalues = .TRUE.
      END IF

      CALL matrix%matrix_struct%para_env%bcast(check_eigenvalues)

      IF (check_eigenvalues) THEN
         ! Allocate and initialize needed temporaries to compute eigenvalues without ELPA QR
         ALLOCATE (eval_noqr(n))
         CALL cp_fm_create(matrix=matrix_noqr, matrix_struct=matrix%matrix_struct)
         CALL cp_fm_to_fm(matrix, matrix_noqr)
         CALL cp_fm_create(matrix=eigenvectors_noqr, matrix_struct=eigenvectors%matrix_struct)
         CALL cp_fm_uplo_to_full(matrix_noqr, eigenvectors_noqr)
      END IF

      IF (io_unit > 0 .AND. elpa_print) THEN
         WRITE (UNIT=io_unit, FMT="(/,T2,A)") &
            "ELPA| Matrix diagonalization information"

         kernel_name = get_elpa_kernel_name(elpa_kernel)
         WRITE (UNIT=io_unit, FMT="(T2,A,T71,I10)") "ELPA| Solver stages ", MERGE(1, 2, one_stage)

         WRITE (UNIT=io_unit, FMT="(T2,A,T71,I10)") &
            "ELPA| Matrix order (NA) ", n, &
            "ELPA| Matrix block size (NBLK) ", nblk, &
            "ELPA| Number of eigenvectors (NEV) ", neig, &
            "ELPA| Local rows (LOCAL_NROWS) ", n_rows, &
            "ELPA| Local columns (LOCAL_NCOLS) ", n_cols
         WRITE (UNIT=io_unit, FMT="(T2,A,T61,A20)") &
            "ELPA| Kernel ", ADJUSTR(TRIM(kernel_name))
         IF (elpa_qr) THEN
            WRITE (UNIT=io_unit, FMT="(T2,A,T78,A3)") &
               "ELPA| QR step requested ", "YES"
         ELSE
            WRITE (UNIT=io_unit, FMT="(T2,A,T79,A2)") &
               "ELPA| QR step requested ", "NO"
         END IF

         IF (elpa_qr) THEN
            IF (use_qr) THEN
               WRITE (UNIT=io_unit, FMT="(T2,A,T78,A3)") &
                  "ELPA| Matrix is suitable for QR ", "YES"
            ELSE
               WRITE (UNIT=io_unit, FMT="(T2,A,T79,A2)") &
                  "ELPA| Matrix is suitable for QR ", "NO"
            END IF
            IF (.NOT. use_qr) THEN
               IF (MODULO(n, 2) /= 0) THEN
                  WRITE (UNIT=io_unit, FMT="(T2,A)") &
                     "ELPA| Matrix order is NOT even"
               END IF
               IF ((nblk < 64) .AND. (.NOT. elpa_qr_unsafe)) THEN
                  WRITE (UNIT=io_unit, FMT="(T2,A)") &
                     "ELPA| Matrix block size is NOT 64 or greater"
               END IF
            ELSE
               IF ((nblk < 64) .AND. elpa_qr_unsafe) THEN
                  WRITE (UNIT=io_unit, FMT="(T2,A)") &
                     "ELPA| Matrix block size check was bypassed"
               END IF
            END IF
         END IF
      END IF

      ! the full eigenvalues vector is needed
      ALLOCATE (eval(n))

      elpa_obj => elpa_allocate()

      CALL elpa_set_matrix_handle(elpa_obj, n, neig, n_rows, n_cols, nblk, group, myprow, mypcol)

      CALL elpa_obj%set("solver", &
                        MERGE(ELPA_SOLVER_1STAGE, ELPA_SOLVER_2STAGE, one_stage), &
                        success)
      IF (success /= ELPA_OK) THEN
         CPABORT("Setting solver for ELPA failed")
      END IF

      ! enabling the GPU must happen before setting the kernel
      SELECT CASE (elpa_kernel)
      CASE (ELPA_2STAGE_REAL_NVIDIA_GPU)
         CALL elpa_obj%set("nvidia-gpu", 1, success)
         CPASSERT(success == ELPA_OK)
      CASE (ELPA_2STAGE_REAL_AMD_GPU)
         CALL elpa_obj%set("amd-gpu", 1, success)
         CPASSERT(success == ELPA_OK)
      CASE (ELPA_2STAGE_REAL_INTEL_GPU_SYCL)
         CALL elpa_obj%set("intel-gpu", 1, success)
         CPASSERT(success == ELPA_OK)
      END SELECT

      ! Finalize GPU setup when a GPU kernel is used. Ensure ELPA does not flood output with
      ! debug messages by temporarily turning debug off
      CALL elpa_obj%get("debug", debug_value, success)
      CPASSERT(success == ELPA_OK)

      CALL elpa_obj%set("debug", 0, success)
      CPASSERT(success == ELPA_OK)

      success = elpa_obj%setup_gpu()
      CPASSERT(success == ELPA_OK)

      CALL elpa_obj%set("debug", debug_value, success)
      CPASSERT(success == ELPA_OK)

      IF (.NOT. one_stage) THEN
         ! Keep ELPA's configured default in case the requested kernel is unavailable.
         CALL elpa_obj%get("real_kernel", fallback_kernel, success)
         CPASSERT(success == ELPA_OK)

         CALL elpa_obj%set("real_kernel", elpa_kernel, success)
         IF (success /= ELPA_OK) THEN
            message = "Requested ELPA real kernel "//TRIM(get_elpa_kernel_name(elpa_kernel))// &
                      " is unavailable; falling back to "//TRIM(get_elpa_kernel_name(fallback_kernel))
            CPWARN(TRIM(message))
            CALL elpa_obj%set("real_kernel", fallback_kernel, success)
            CPASSERT(success == ELPA_OK)
            ! Avoid retrying the unavailable kernel for every subsequent diagonalization.
            elpa_kernel = fallback_kernel
         END IF

         IF (use_qr) THEN
            CALL elpa_obj%set("qr", 1, success)
            CPASSERT(success == ELPA_OK)
         END IF
      END IF

      ! Set number of threads only when ELPA was built with OpenMP support.
      IF (elpa_obj%can_set("omp_threads", omp_get_max_threads()) == ELPA_OK) THEN
         CALL elpa_obj%set("omp_threads", omp_get_max_threads(), success)
         CPASSERT(success == ELPA_OK)
      END IF

      ! ELPA solver: calculate the Eigenvalues/vectors
#if defined(__HAS_IEEE_EXCEPTIONS)
      CALL ieee_get_halting_mode(IEEE_ALL, halt)
      CALL ieee_set_halting_mode(IEEE_ALL, .FALSE.)
#endif
      CALL elpa_obj%eigenvectors(matrix%local_data, eval, eigenvectors%local_data, success)
#if defined(__HAS_IEEE_EXCEPTIONS)
      CALL ieee_set_halting_mode(IEEE_ALL, halt)
#endif

      IF (success /= ELPA_OK) THEN
         CPABORT("ELPA failed to diagonalize a matrix")
      END IF

      IF (check_eigenvalues) THEN
         ! run again without QR
         CALL elpa_obj%set("qr", 0, success)
         CPASSERT(success == ELPA_OK)

         CALL elpa_obj%eigenvectors(matrix_noqr%local_data, eval_noqr, eigenvectors_noqr%local_data, success)
         IF (success /= ELPA_OK) THEN
            CPABORT("ELPA failed to diagonalize a matrix even without QR decomposition")
         END IF

         IF (ANY(ABS(eval(1:neig) - eval_noqr(1:neig)) > th)) THEN
            CPABORT("ELPA failed to calculate Eigenvalues with ELPA's QR decomposition")
         END IF

         DEALLOCATE (eval_noqr)
         CALL cp_fm_release(matrix_noqr)
         CALL cp_fm_release(eigenvectors_noqr)
      END IF

      CALL elpa_deallocate(elpa_obj, success)
      CPASSERT(success == ELPA_OK)

      eigenvalues(1:neig) = eval(1:neig)
      DEALLOCATE (eval)

      CALL timestop(handle)

   END SUBROUTINE cp_fm_diag_elpa_base
#endif

! **************************************************************************************************
!> \brief Check whether a matrix can be handled by the ELPA Cholesky backend.
!>        Requires ELPA support and non-zero local dimensions on all ranks
!>        (ELPA does not support processor rows or columns of zero width).
!> \param matrix the matrix to be decomposed or inverted
!> \return .TRUE. if the matrix is eligible for the ELPA Cholesky backend
! **************************************************************************************************
   LOGICAL FUNCTION cp_fm_elpa_cholesky_usable(matrix) RESULT(usable)
      TYPE(cp_fm_type), INTENT(IN)                       :: matrix

      INTEGER                                            :: flag, ncol_local, nrow_local

      usable = .FALSE.
#if defined(__ELPA)
      CALL cp_fm_struct_get(matrix%matrix_struct, nrow_local=nrow_local, ncol_local=ncol_local)
      flag = MERGE(1, 0, nrow_local > 0 .AND. ncol_local > 0)
      CALL matrix%matrix_struct%para_env%min(flag)
      usable = (flag /= 0)
#else
      MARK_USED(matrix)
      MARK_USED(flag)
      MARK_USED(nrow_local)
      MARK_USED(ncol_local)
#endif
   END FUNCTION cp_fm_elpa_cholesky_usable

! **************************************************************************************************
!> \brief Driver routine to perform a Cholesky decomposition with ELPA.
!> \param matrix the matrix to be decomposed, overwritten by the upper Cholesky factor
!>               (full size; leading principal submatrices are not supported)
!> \param info 0 if factorization completed normally, 1 if the matrix is not positive definite
! **************************************************************************************************
   SUBROUTINE cp_fm_cholesky_elpa(matrix, info)
      TYPE(cp_fm_type), INTENT(IN)                       :: matrix
      INTEGER, INTENT(OUT)                               :: info

      CALL cp_fm_cholesky_elpa_base(matrix, .FALSE., info)
   END SUBROUTINE cp_fm_cholesky_elpa

! **************************************************************************************************
!> \brief Driver routine to invert an upper Cholesky factor with ELPA.
!> \param matrix the upper triangular matrix to be inverted (full size)
!> \param info 0 if inversion completed normally, 1 otherwise
! **************************************************************************************************
   SUBROUTINE cp_fm_cholesky_invert_elpa(matrix, info)
      TYPE(cp_fm_type), INTENT(IN)                       :: matrix
      INTEGER, INTENT(OUT)                               :: info

      CALL cp_fm_cholesky_elpa_base(matrix, .TRUE., info)
   END SUBROUTINE cp_fm_cholesky_invert_elpa

#if defined(__ELPA)
! **************************************************************************************************
!> \brief Actual routine that calls ELPA to decompose or invert a FM matrix.
!> \param matrix the matrix to be processed, full size
!> \param invert .FALSE. for Cholesky decomposition, .TRUE. for triangular inversion
!> \param info 0 on success, 1 on failure
! **************************************************************************************************
   SUBROUTINE cp_fm_cholesky_elpa_base(matrix, invert, info)
      TYPE(cp_fm_type), INTENT(IN)                       :: matrix
      LOGICAL, INTENT(IN)                                :: invert
      INTEGER, INTENT(OUT)                               :: info

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cp_fm_cholesky_elpa_base'

      INTEGER                                            :: handle, ncol_local, nrow_local, &
                                                            success
#if defined(__HAS_IEEE_EXCEPTIONS)
      LOGICAL, DIMENSION(5)                              :: halt
#endif
      CLASS(elpa_t), POINTER                             :: elpa_obj

      CALL timeset(routineN, handle)

      CALL cp_fm_struct_get(matrix%matrix_struct, nrow_local=nrow_local, ncol_local=ncol_local)
      CALL setup_elpa_cholesky_handle(matrix, elpa_obj)

#if defined(__HAS_IEEE_EXCEPTIONS)
      CALL ieee_get_halting_mode(IEEE_ALL, halt)
      CALL ieee_set_halting_mode(IEEE_ALL, .FALSE.)
#endif
      IF (invert) THEN
         CALL elpa_obj%invert_triangular(matrix%local_data(1:nrow_local, 1:ncol_local), success)
      ELSE
         CALL elpa_obj%cholesky(matrix%local_data(1:nrow_local, 1:ncol_local), success)
      END IF
#if defined(__HAS_IEEE_EXCEPTIONS)
      CALL ieee_set_halting_mode(IEEE_ALL, halt)
#endif

      IF (success == ELPA_OK) THEN
         info = 0
      ELSE
         info = 1
      END IF

      ! The ELPA object is owned by the handle cache and deallocated on reuse/finalize.
      CALL timestop(handle)
   END SUBROUTINE cp_fm_cholesky_elpa_base
#else
! **************************************************************************************************
!> \brief ...
!> \param matrix ...
!> \param invert ...
!> \param info ...
! **************************************************************************************************
   SUBROUTINE cp_fm_cholesky_elpa_base(matrix, invert, info)
      TYPE(cp_fm_type), INTENT(IN)                       :: matrix
      LOGICAL, INTENT(IN)                                :: invert
      INTEGER, INTENT(OUT)                               :: info

      MARK_USED(matrix)
      MARK_USED(invert)
      info = 1
      CPABORT("CP2K compiled without the ELPA library.")
   END SUBROUTINE cp_fm_cholesky_elpa_base
#endif

! **************************************************************************************************
!> \brief Deallocate the cached ELPA object used for Cholesky decompositions.
!>        Must be called before the ELPA library is finalized.
! **************************************************************************************************
   SUBROUTINE cp_fm_elpa_cholesky_finalize()
#if defined(__ELPA)
      INTEGER                                            :: success
      IF (ASSOCIATED(cached_cholesky_elpa_obj)) THEN
         CALL elpa_deallocate(cached_cholesky_elpa_obj, success)
         CPASSERT(success == ELPA_OK)
         NULLIFY (cached_cholesky_elpa_obj)
      END IF
      cache_na = -1
#endif
   END SUBROUTINE cp_fm_elpa_cholesky_finalize

#if defined(__ELPA)
! **************************************************************************************************
!> \brief Set up an ELPA object for a Cholesky decomposition (or triangular inversion)
!>        of the given matrix, including GPU setup when a GPU kernel is selected.
!> \param matrix the matrix to be decomposed or inverted (full size)
!> \param elpa_obj the ELPA object, allocated and set up for the given matrix
! **************************************************************************************************
   SUBROUTINE setup_elpa_cholesky_handle(matrix, elpa_obj)
      TYPE(cp_fm_type), INTENT(IN)                       :: matrix
      CLASS(elpa_t), INTENT(OUT), POINTER                :: elpa_obj

      INTEGER                                            :: debug_value, gpu_kind, mypcol, myprow, &
                                                            n, n_cols, n_rows, nblk, success
      TYPE(cp_blacs_env_type), POINTER                   :: context
      TYPE(mp_comm_type)                                 :: group

      CALL ensure_elpa_initialized()

      n = matrix%matrix_struct%nrow_global
      context => matrix%matrix_struct%context
      group = matrix%matrix_struct%para_env
      myprow = context%mepos(1)
      mypcol = context%mepos(2)

      ! ELPA needs the local dimensions actually owned by this rank; the caller
      ! passes an array section of shape (nrow_local, ncol_local), which also
      ! handles a local leading dimension larger than nrow_local.
      CALL cp_fm_struct_get(matrix%matrix_struct, &
                            nrow_local=n_rows, &
                            ncol_local=n_cols, &
                            nrow_block=nblk)

      ! Reuse the cached ELPA object if it was set up for the same matrix geometry.
      IF (ASSOCIATED(cached_cholesky_elpa_obj)) THEN
         IF (cache_na == n .AND. cache_local_nrows == n_rows .AND. cache_local_ncols == n_cols .AND. &
             cache_nblk == nblk .AND. cache_comm == group%get_handle() .AND. &
             cache_prow == myprow .AND. cache_pcol == mypcol .AND. &
             cache_gpu_kind == elpa_cholesky_gpu_kind()) THEN
            elpa_obj => cached_cholesky_elpa_obj
            RETURN
         END IF
         CALL elpa_deallocate(cached_cholesky_elpa_obj, success)
         CPASSERT(success == ELPA_OK)
         NULLIFY (cached_cholesky_elpa_obj)
      END IF

      elpa_obj => elpa_allocate()

      CALL elpa_set_matrix_handle(elpa_obj, n, 0, n_rows, n_cols, nblk, group, myprow, mypcol)

      ! Set up the GPU only when a GPU kernel is active; otherwise ELPA runs on the CPU.
      ! Enabling the GPU must happen before setting up the GPU.
      gpu_kind = elpa_cholesky_gpu_kind()
      IF (gpu_kind > 0) THEN
         SELECT CASE (gpu_kind)
         CASE (1)
            CALL elpa_obj%set("nvidia-gpu", 1, success)
         CASE (2)
            CALL elpa_obj%set("amd-gpu", 1, success)
         CASE (3)
            CALL elpa_obj%set("intel-gpu", 1, success)
         END SELECT
         CPASSERT(success == ELPA_OK)

         CALL elpa_obj%set("gpu_cholesky", 1, success)
         CPASSERT(success == ELPA_OK)

         ! Finalize GPU setup. Ensure ELPA does not flood output with debug messages
         ! by temporarily turning debug off (mirrors the diagonalization setup).
         CALL elpa_obj%get("debug", debug_value, success)
         CPASSERT(success == ELPA_OK)

         CALL elpa_obj%set("debug", 0, success)
         CPASSERT(success == ELPA_OK)

         success = elpa_obj%setup_gpu()
         CPASSERT(success == ELPA_OK)

         CALL elpa_obj%set("debug", debug_value, success)
         CPASSERT(success == ELPA_OK)
      END IF

      ! Set number of threads only when ELPA was built with OpenMP support.
      IF (elpa_obj%can_set("omp_threads", omp_get_max_threads()) == ELPA_OK) THEN
         CALL elpa_obj%set("omp_threads", omp_get_max_threads(), success)
         CPASSERT(success == ELPA_OK)
      END IF

      cached_cholesky_elpa_obj => elpa_obj
      cache_na = n; cache_local_nrows = n_rows; cache_local_ncols = n_cols
      cache_nblk = nblk; cache_comm = group%get_handle()
      cache_prow = myprow; cache_pcol = mypcol
      cache_gpu_kind = elpa_cholesky_gpu_kind()
   END SUBROUTINE setup_elpa_cholesky_handle
#endif

END MODULE cp_fm_elpa
