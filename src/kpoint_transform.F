!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Prepared real-space/reciprocal-space transforms and distributed AO adapters.
!>        Routes fix geometry and ownership. Captured source rows own numerical
!>        values; cached evaluation reads them without communication or SCF state.
! **************************************************************************************************
MODULE kpoint_transform
   USE cp_cfm_types,                    ONLY: cp_cfm_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_get_block_p,&
                                              dbcsr_get_info,&
                                              dbcsr_get_readonly_block_p,&
                                              dbcsr_p_type,&
                                              dbcsr_set,&
                                              dbcsr_type
   USE cp_fm_struct,                    ONLY: cp_fm_struct_equivalent,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_retain,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_type
   USE input_constants,                 ONLY: rskp_backend_fft,&
                                              rskp_backend_gemm
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE kpoint_lattice_fft,              ONLY: cell_to_k_grid_fft,&
                                              cell_to_k_grid_prepare,&
                                              cell_to_k_grid_release,&
                                              cell_to_k_grid_work_type,&
                                              k_grid_to_cell_execute,&
                                              k_grid_to_cell_prepare,&
                                              k_grid_to_cell_release,&
                                              k_grid_to_cell_work_type
   USE local_gemm_api,                  ONLY: local_gemm_ctxt_type
   USE mathconstants,                   ONLY: twopi,&
                                              z_zero
   USE message_passing,                 ONLY: mp_para_env_type
   USE qs_neighbor_list_types,          ONLY: get_iterator_info,&
                                              get_neighbor_list_set_p,&
                                              neighbor_list_iterate,&
                                              neighbor_list_iterator_create,&
                                              neighbor_list_iterator_p_type,&
                                              neighbor_list_iterator_release,&
                                              neighbor_list_set_p_type
   USE util,                            ONLY: locate,&
                                              sort

!$ USE omp_lib, ONLY: omp_get_max_threads, omp_get_thread_num
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'kpoint_transform'
   INTEGER(KIND=int_8), PARAMETER :: fft_batch_bytes = 32_int_8*1024_int_8**2
   INTEGER(KIND=int_8), PARAMETER :: rskp_panel_bytes = 64_int_8*1024_int_8**2
   INTEGER(KIND=int_8), PARAMETER, PRIVATE :: rskp_gemm_bytes = 1000_int_8*1024_int_8**2, &
                                              dbcsr_batch_bytes = 1000_int_8*1024_int_8**2
   ! Exchange of the real-space values in rskp_capture:
   ! tiles:  all values of a tile to the first group, which sends them to the others
   ! pieces: equally long pieces to all ranks, then all pieces to every rank (GEMM with groups of
   !         one rank, which all need the whole matrix)
   ! slices: to every rank only the values that it transforms (FFT with several groups)
   INTEGER, PARAMETER, PRIVATE :: rskp_exchange_tiles = 1, rskp_exchange_pieces = 2, &
                                  rskp_exchange_slices = 3
   PUBLIC :: k_grid_to_cell_phase_type
   PUBLIC :: kp_transform_plan_type, kp_transform_plan_create, rskp_route_type, rskp_values_type
   PUBLIC :: rskp_route_create, rskp_route_release, rskp_capture, rskp_compatible, &
             rskp_values_release
   PUBLIC :: rskp_backend_gemm, rskp_backend_fft, cell_to_k_backend_prepare
   PUBLIC :: rskp_batch_size, cell_to_k_backend_evaluate_batch
   PUBLIC :: rskp_dbcsr_transform_batch
   PUBLIC :: rskp_prepared_transform_type, rskp_transform_prepare
   PUBLIC :: rskp_transform_evaluate, rskp_transform_next_kpoints, rskp_transform_release
   PUBLIC :: rskp_transform
   PUBLIC :: cell_to_k_sparse_fft, k_grid_to_cell_contract, rskp_phase_factors, rskp_work_matrix
   PUBLIC :: k_grid_to_cell_phase_prepare, k_grid_to_cell_contract_fft
   PUBLIC :: cell_to_k_transform

   ! Borrowed storage for one Bloch matrix in either direction of the transform.
   TYPE, PUBLIC :: kp_matrix_view_type
      TYPE(cp_fm_struct_type), POINTER :: matrix_struct => NULL()
      REAL(dp), CONTIGUOUS, POINTER :: re(:, :) => NULL()
      COMPLEX(dp), CONTIGUOUS, POINTER :: z(:, :) => NULL()
   END TYPE kp_matrix_view_type

   ! Source of one target AO pair for a symmetry operation. A zero row means no contribution.
   TYPE, PUBLIC :: k_grid_to_cell_block_type
      INTEGER :: pair(2) = 0, offset(2) = 0, shift(3) = 0
      LOGICAL :: trans = .FALSE., time_reversal = .FALSE.
      REAL(dp), POINTER :: left(:, :) => NULL(), right(:, :) => NULL()
   END TYPE k_grid_to_cell_block_type

   ! Unweighted one-dimensional phases for the local star members.
   TYPE :: k_grid_to_cell_phase_type
      INTEGER :: first(4) = 1
      INTEGER, ALLOCATABLE :: coordinate(:)
      REAL(KIND=dp), ALLOCATABLE :: cosine(:, :), sine(:, :)
   END TYPE k_grid_to_cell_phase_type

   TYPE :: kp_transform_plan_type
      INTEGER :: nentry = 0, ngroup = 0
      LOGICAL :: symmetric = .FALSE.
      INTEGER, ALLOCATABLE, DIMENSION(:) :: col, col_offset, group_start, image, row, row_offset
      INTEGER, ALLOCATABLE, DIMENSION(:, :) :: cell
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:) :: symmetry_sign
      REAL(KIND=dp), ALLOCATABLE :: add_weight(:) ! Optional multiplier per output block
   END TYPE kp_transform_plan_type

   ! Numerical plans borrow no FM, DBCSR or SCF objects.
   TYPE rskp_backend_plan_type
      INTEGER :: backend = rskp_backend_gemm
      INTEGER, ALLOCATABLE :: packed_first(:), fold_map(:, :)
      INTEGER, ALLOCATABLE :: phase_index(:), phase_cells(:, :), phase_count(:, :), phase_first(:)
      INTEGER(KIND=int_8) :: max_per_k = 0_int_8
      REAL(KIND=dp), ALLOCATABLE :: phases(:, :, :)
      TYPE(cell_to_k_grid_work_type) :: fft_work = cell_to_k_grid_work_type()
   END TYPE rskp_backend_plan_type

   ! Stable canonical AO route and destination mapping, shared by both backends.
   TYPE rskp_route_type
      TYPE(cp_fm_struct_type), POINTER :: matrix_struct => NULL()
      TYPE(mp_para_env_type), POINTER :: world => NULL(), group => NULL(), inter => NULL()
      TYPE(kp_transform_plan_type) :: traversal = kp_transform_plan_type()
      TYPE(neighbor_list_set_p_type), POINTER :: source_sab(:) => NULL()
      TYPE(rskp_backend_plan_type) :: transform = rskp_backend_plan_type()
      INTEGER :: nrow = 0, ncol = 0, nimage = 0, nvalue = 0
      LOGICAL :: world_target = .FALSE.
      INTEGER :: exchange = rskp_exchange_tiles
      INTEGER(KIND=int_8) :: storage = 0_int_8
      INTEGER, ALLOCATABLE :: entry(:, :), block_first(:), block_order(:), element_first(:)
      INTEGER(KIND=int_8), ALLOCATABLE :: element_offset(:, :)
      INTEGER, ALLOCATABLE :: row_size(:), col_size(:), first(:)
      INTEGER, ALLOCATABLE :: send_entry(:), send_first(:), scount(:, :), rcount(:, :), &
                              sdisp(:, :), rdisp(:, :), send_element(:)
      ! GEMM with single-rank groups: the values of all ranks cut into nearly equally long pieces,
      ! one per rank
      INTEGER, ALLOCATABLE :: piece_size(:), piece_first(:)
      ! Canonical elements: the matrix elements of all atom pairs that a tile needs, directly or as
      ! transposed ones, each counted once. FFT with several groups: they are cut into one slice for
      ! every group; a group gets and transforms the real-space values of its slice only
      INTEGER :: slice(2) = [1, 0]
      ! Each column: start in the values packed by block, length, start in the values packed by rank
      INTEGER, ALLOCATABLE :: send_slice(:, :)
   END TYPE rskp_route_type

   ! One source row: backend payload plus the source identity used by adapters.
   TYPE rskp_values_type
      REAL(KIND=dp), ALLOCATABLE :: packed(:)
      LOGICAL, ALLOCATABLE :: active(:, :)
      ! Canonical elements x local k; mirrors and FM padding are not stored.
      COMPLEX(KIND=dp), ALLOCATABLE :: fft_values(:, :)
      TYPE(dbcsr_p_type), POINTER :: source(:, :) => NULL()
      INTEGER :: matrix_row = 0, mirror_sign = 1
   END TYPE rskp_values_type

   ! Slot-free owner for captured source rows sharing one target-local R-to-K map.
   TYPE :: rskp_prepared_transform_type
      PRIVATE
      TYPE(rskp_route_type) :: route = rskp_route_type()
      TYPE(rskp_values_type), ALLOCATABLE :: values(:)
      INTEGER, ALLOCATABLE :: kp_dist(:, :)
      ! FFT: k points per group whose values are in memory at the same time, and those before them
      INTEGER :: nkp_in_memory = 0, nkp_finished = 0
      REAL(KIND=dp), ALLOCATABLE :: work(:)
   END TYPE rskp_prepared_transform_type

CONTAINS

! **************************************************************************************************
!> \brief Transform local real matrix panels with the selected RSKP backend.
!>        GEMM reuses the prepared parity folding and block contraction. FFT reuses one geometry
!>        across bounded matrix tiles. Both accept rectangular panels and regular-grid subsets.
!>        Input and output may be strided; only the internal GEMM panels are contiguous.
!>        Call outside OpenMP worker regions; this service owns its numerical workspace.
!> \param values_rs real matrices, with one image per third-dimension column
!> \param cells lattice translations of the images
!> \param xkp requested reciprocal coordinates, in output order
!> \param nkp_grid mesh dimensions for FFT
!> \param values_k complex transformed matrices
!> \param backend GEMM or FFT
!> \param accumulate add this image panel to an existing output
! **************************************************************************************************
   SUBROUTINE cell_to_k_transform(values_rs, cells, xkp, nkp_grid, values_k, backend, accumulate)
      REAL(KIND=dp), INTENT(IN)                          :: values_rs(:, :, :)
      INTEGER, INTENT(IN)                                :: cells(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: xkp(:, :)
      INTEGER, INTENT(IN)                                :: nkp_grid(3)
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: values_k(:, :, :)
      INTEGER, INTENT(IN)                                :: backend
      LOGICAL, INTENT(IN), OPTIONAL                      :: accumulate

      INTEGER :: column, count, first_column, first_row, handle, i, image, kfirst, last, &
         last_column, matrix_rows, nk, nphase, nrow, ntile, nworkers, odd, offset, panels(4), pos, &
         row, sense, start, width
      INTEGER(KIND=int_8)                                :: cache_bytes, ifirst, nvalues, &
                                                            worker_bytes
      LOGICAL                                            :: active(4), add
      REAL(KIND=dp), ALLOCATABLE                         :: factors(:, :), packed(:), RESULT(:, :)
      TYPE(rskp_backend_plan_type)                       :: plan

      CALL timeset('cell_to_k_transform', handle)
      CPASSERT(SIZE(cells, 1) == 3 .AND. SIZE(xkp, 1) == 3)
      CPASSERT(SIZE(cells, 2) == SIZE(values_rs, 3))
      CPASSERT(SIZE(values_k, 1) == SIZE(values_rs, 1))
      CPASSERT(SIZE(values_k, 2) == SIZE(values_rs, 2))
      nk = SIZE(xkp, 2)
      CPASSERT(SIZE(values_k, 3) == nk)
      add = .FALSE.
      IF (PRESENT(accumulate)) add = accumulate
      ! A nonempty FFT overwrites its output; GEMM and empty image sums need zeros.
      IF (.NOT. add .AND. (backend /= rskp_backend_fft .OR. SIZE(values_rs, KIND=int_8) == 0)) values_k = z_zero
      IF (SIZE(values_rs, KIND=int_8) == 0 .OR. nk == 0) THEN
         CALL timestop(handle)
         RETURN
      END IF
      SELECT CASE (backend)
      CASE (rskp_backend_fft)
         CALL cell_to_k_grid_fft(values_rs, cells, xkp, nkp_grid, values_k, require_fft=.TRUE., accumulate=add)
      CASE (rskp_backend_gemm)
         nvalues = SIZE(values_rs, 1, KIND=int_8)*SIZE(values_rs, 2, KIND=int_8)
         matrix_rows = SIZE(values_rs, 1)
         nworkers = 1
!$       nworkers = omp_get_max_threads()
         worker_bytes = rskp_panel_bytes/(2*nworkers)
         ntile = INT(MIN(nvalues, 4096_int_8, &
                         MAX(1_int_8, worker_bytes/(16_int_8*(SIZE(cells, 2, KIND=int_8) + 1)))))
         CALL cell_to_k_phase_prepare(plan, cells, [1, SIZE(cells, 2) + 1], &
                                      [(image, image=1, SIZE(cells, 2))], [1, ntile + 1], &
                                      xkp, rskp_panel_bytes/2, 0_int_8)
         cache_bytes = 0_int_8
         IF (ALLOCATED(plan%phases)) cache_bytes = 8_int_8*SIZE(plan%phases, KIND=int_8)
         worker_bytes = (rskp_panel_bytes - cache_bytes)/nworkers - &
                        8_int_8*(plan%packed_first(2) - 1)
         width = INT(MIN(INT(nk, int_8), MAX(1_int_8, worker_bytes/(16_int_8*plan%max_per_k))))
         nphase = MAXVAL(plan%phase_count(1:2, 1))
         panels = plan%phase_count([1, 1, 2, 3], 1)
!$OMP PARALLEL DEFAULT(NONE) &
!$OMP SHARED(values_rs, values_k, matrix_rows, nvalues, xkp, plan, ntile, nphase, panels, nk, width) &
!$OMP PRIVATE(packed, factors, result, ifirst, last, nrow, image, pos, odd, sense, start, active, i, kfirst) &
!$OMP PRIVATE(first_row, first_column, last_column, column, row, count, offset)
         ALLOCATE (packed(plan%packed_first(2) - 1), factors(nphase, 2*width), RESULT(ntile, 2*width))
!$OMP DO SCHEDULE(STATIC)
         DO ifirst = 1, nvalues, ntile
            nrow = INT(MIN(INT(ntile, int_8), nvalues - ifirst + 1))
            first_row = INT(MODULO(ifirst - 1, INT(matrix_rows, int_8))) + 1
            first_column = INT((ifirst - 1)/INT(matrix_rows, int_8)) + 1
            last_column = INT((ifirst + INT(nrow, int_8) - 2)/INT(matrix_rows, int_8)) + 1
            packed(:) = 0.0_dp
            DO image = 1, SIZE(values_rs, 3)
               pos = plan%fold_map(1, image)
               odd = ABS(plan%fold_map(2, image))
               sense = SIGN(1, plan%fold_map(2, image))
               ! Split the flattened tile into column-local row spans. Array descriptors
               ! retain the caller's strides, including a partial first-dimension chunk.
               offset = 0
               row = first_row
               DO column = first_column, last_column
                  count = MIN(nrow - offset, matrix_rows - row + 1)
                  packed(pos + offset:pos + offset + count - 1) = &
                     packed(pos + offset:pos + offset + count - 1) + values_rs(row:row + count - 1, column, image)
                  IF (odd > 0) THEN
                     packed(odd + offset:odd + offset + count - 1) = &
                        packed(odd + offset:odd + offset + count - 1) + &
                        REAL(sense, dp)*values_rs(row:row + count - 1, column, image)
                  END IF
                  offset = offset + count
                  row = 1
               END DO
            END DO
            active = .FALSE.
            start = 1
            DO i = 1, 4
               IF (panels(i) > 0) active(i) = ANY(packed(start:start + ntile*panels(i) - 1) /= 0.0_dp)
               start = start + ntile*panels(i)
            END DO
            DO kfirst = 1, nk, width
               last = MIN(kfirst + width - 1, nk)
               CALL cell_to_k_block_gemm(packed, plan, 1, xkp(:, kfirst:last), kfirst, &
                                         factors(:, 1:2*(last - kfirst + 1)), &
                                         RESULT(:, 1:2*(last - kfirst + 1)), active)
               offset = 0
               row = first_row
               DO column = first_column, last_column
                  count = MIN(nrow - offset, matrix_rows - row + 1)
                  values_k(row:row + count - 1, column, kfirst:last) = &
                     values_k(row:row + count - 1, column, kfirst:last) + &
                     CMPLX(RESULT(offset + 1:offset + count, 1:last - kfirst + 1), &
                           RESULT(offset + 1:offset + count, last - kfirst + 2:2*(last - kfirst + 1)), KIND=dp)
                  offset = offset + count
                  row = 1
               END DO
            END DO
         END DO
!$OMP END DO
         DEALLOCATE (packed, factors, RESULT)
!$OMP END PARALLEL
      CASE DEFAULT
         CPABORT('Unknown R-to-K backend')
      END SELECT
      CALL timestop(handle)
   END SUBROUTINE cell_to_k_transform

! **************************************************************************************************
!> \brief Transformation of real space matrices to a kpoint
!> \param rmatrix  Real part of kpoint matrix
!> \param cmatrix  Complex part of kpoint matrix (optional)
!> \param rsmat    Real space matrices
!> \param ispin    Spin index
!> \param xkp      Kpoint coordinates
!> \param cell_to_index   mapping of cell indices to RS index
!> \param sab_nl   Defining neighbor list
!> \param is_complex  Matrix to be transformed is imaginary
!> \param rs_sign  Matrix to be transformed is csaled by rs_sign
! **************************************************************************************************
   SUBROUTINE rskp_transform(rmatrix, cmatrix, rsmat, ispin, &
                             xkp, cell_to_index, sab_nl, is_complex, rs_sign)

      TYPE(dbcsr_type)                                   :: rmatrix
      TYPE(dbcsr_type), OPTIONAL                         :: cmatrix
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rsmat
      INTEGER, INTENT(IN)                                :: ispin
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: xkp
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      LOGICAL, INTENT(IN), OPTIONAL                      :: is_complex
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: rs_sign

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'rskp_transform'

      INTEGER                                            :: handle, iatom, ic, icol, irow, jatom, &
                                                            nimg
      INTEGER, DIMENSION(3)                              :: cell
      LOGICAL                                            :: do_symmetric, found, my_complex, &
                                                            wfn_real_only
      REAL(KIND=dp)                                      :: arg, coskl, fsign, fsym, sinkl
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: cblock, rblock, rsblock
      TYPE(neighbor_list_iterator_p_type), &
         DIMENSION(:), POINTER                           :: nl_iterator

      CALL timeset(routineN, handle)

      my_complex = .FALSE.
      IF (PRESENT(is_complex)) my_complex = is_complex

      fsign = 1.0_dp
      IF (PRESENT(rs_sign)) fsign = rs_sign

      wfn_real_only = .TRUE.
      IF (PRESENT(cmatrix)) wfn_real_only = .FALSE.

      nimg = SIZE(rsmat, 2)

      CALL get_neighbor_list_set_p(neighbor_list_sets=sab_nl, symmetric=do_symmetric)

      CALL neighbor_list_iterator_create(nl_iterator, sab_nl)
      DO WHILE (neighbor_list_iterate(nl_iterator) == 0)
         CALL get_iterator_info(nl_iterator, iatom=iatom, jatom=jatom, cell=cell)

         ! fsym = +- 1 is due to real space matrices being non-symmetric (although in a symmtric type)
         ! with the link S_mu^0,nu^b = S_nu^0,mu^-b, and the KP matrices beeing Hermitian
         fsym = 1.0_dp
         irow = iatom
         icol = jatom
         IF (do_symmetric .AND. (iatom > jatom)) THEN
            irow = jatom
            icol = iatom
            fsym = -1.0_dp
         END IF

         ic = cell_to_index(cell(1), cell(2), cell(3))
         IF (ic < 1 .OR. ic > nimg) CYCLE

         arg = REAL(cell(1), dp)*xkp(1) + REAL(cell(2), dp)*xkp(2) + REAL(cell(3), dp)*xkp(3)
         IF (my_complex) THEN
            coskl = fsign*fsym*COS(twopi*arg)
            sinkl = fsign*SIN(twopi*arg)
         ELSE
            coskl = fsign*COS(twopi*arg)
            sinkl = fsign*fsym*SIN(twopi*arg)
         END IF

         CALL dbcsr_get_block_p(matrix=rsmat(ispin, ic)%matrix, row=irow, col=icol, &
                                block=rsblock, found=found)
         IF (.NOT. found) CYCLE

         IF (wfn_real_only) THEN
            CALL dbcsr_get_block_p(matrix=rmatrix, row=irow, col=icol, &
                                   block=rblock, found=found)
            IF (.NOT. found) CYCLE
            rblock = rblock + coskl*rsblock
         ELSE
            CALL dbcsr_get_block_p(matrix=rmatrix, row=irow, col=icol, &
                                   block=rblock, found=found)
            IF (.NOT. found) CYCLE
            CALL dbcsr_get_block_p(matrix=cmatrix, row=irow, col=icol, &
                                   block=cblock, found=found)
            IF (.NOT. found) CYCLE
            rblock = rblock + coskl*rsblock
            cblock = cblock + sinkl*rsblock
         END IF

      END DO
      CALL neighbor_list_iterator_release(nl_iterator)

      CALL timestop(handle)

   END SUBROUTINE rskp_transform

! **************************************************************************************************
!> \brief Prepare source rows for a generic group- or world-distributed target.
!>        GEMM retains sparse snapshots and sizes k tiles against a workspace target.
!>        Own route, snapshots, singleton scratch and any FFT cache without SCF slots.
!> \param prepared transform handle to initialize
!> \param source real-space source rows and images
!> \param source_rows source rows sharing the route/backend plan
!> \param source_sab neighbor-list geometry of source
!> \param cell_to_index translation-to-image map
!> \param target_struct output matrix layout
!> \param world source-matrix communicator
!> \param group optional target-group communicator; omit for a world target
!> \param inter optional communicator joining equivalent group ranks; omit for a world target
!> \param backend selected GEMM or FFT backend
!> \param xkp full global k-point coordinates
!> \param nkp_grid regular-grid dimensions
!> \param kp_dist optional global k ranges by inter-group rank; omit for a world target
!> \param mirror_sign transpose parity (+1 Hermitian, -1 anti-Hermitian)
!> \param nkp_in_memory FFT for groups: number of k points per group whose values are in memory at
!>        the same time, the next ones with rskp_transform_next_kpoints; default all k points
! **************************************************************************************************
   SUBROUTINE rskp_transform_prepare(prepared, source, source_rows, source_sab, cell_to_index, target_struct, &
                                     world, group, inter, backend, xkp, nkp_grid, kp_dist, mirror_sign, &
                                     nkp_in_memory)

      TYPE(rskp_prepared_transform_type), INTENT(INOUT)  :: prepared
      TYPE(dbcsr_p_type), POINTER                        :: source(:, :)
      INTEGER, INTENT(IN)                                :: source_rows(:)
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: source_sab
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index
      TYPE(cp_fm_struct_type), POINTER                   :: target_struct
      TYPE(mp_para_env_type), POINTER                    :: world
      TYPE(mp_para_env_type), OPTIONAL, POINTER          :: group, inter
      INTEGER, INTENT(IN)                                :: backend
      REAL(KIND=dp), INTENT(IN)                          :: xkp(:, :)
      INTEGER, INTENT(IN)                                :: nkp_grid(3)
      INTEGER, INTENT(IN), OPTIONAL                      :: kp_dist(:, :), mirror_sign, nkp_in_memory

      CHARACTER(LEN=*), PARAMETER :: routineN = 'rskp_transform_prepare'

      INTEGER                                            :: first, handle, irow
      INTEGER(KIND=int_8)                                :: max_backend_bytes
      INTEGER, ALLOCATABLE                               :: eval_kp_dist(:, :)
      LOGICAL                                            :: ready
      REAL(KIND=dp), ALLOCATABLE                         :: phase_xkp(:, :)
      TYPE(mp_para_env_type), POINTER                    :: eval_group, eval_inter

      CALL timeset(routineN, handle)
      CALL rskp_transform_release(prepared)
      CPASSERT(SIZE(source_rows) > 0)
      CPASSERT(ALL(source_rows >= 1) .AND. ALL(source_rows <= SIZE(source, 1)))
      CPASSERT(SIZE(xkp, 1) == 3 .AND. SIZE(xkp, 2) > 0)
      CPASSERT(ASSOCIATED(target_struct) .AND. ASSOCIATED(world))
      IF (PRESENT(group) .EQV. PRESENT(inter)) THEN
         IF (PRESENT(group)) THEN
            CPASSERT(PRESENT(kp_dist))
            CPASSERT(ASSOCIATED(group) .AND. ASSOCIATED(inter))
            eval_group => group
            eval_inter => inter
         ELSE
            CPASSERT(.NOT. PRESENT(kp_dist))
            CPASSERT(ASSOCIATED(target_struct%para_env, world))
            eval_group => world
            eval_inter => world
         END IF
      ELSE
         CPABORT("R-to-K group and inter communicators must be supplied together")
      END IF
      IF (PRESENT(kp_dist)) THEN
         CPASSERT(SIZE(kp_dist, 1) == 2)
         ALLOCATE (eval_kp_dist, source=kp_dist)
      ELSE
         ALLOCATE (eval_kp_dist(2, 1))
         eval_kp_dist(:, 1) = [1, SIZE(xkp, 2)]
      END IF
      max_backend_bytes = rskp_gemm_bytes
      IF (backend == rskp_backend_fft) max_backend_bytes = rskp_panel_bytes
      ALLOCATE (prepared%kp_dist, source=eval_kp_dist)
      prepared%nkp_finished = 0
      prepared%nkp_in_memory = SIZE(xkp, 2)
      IF (PRESENT(nkp_in_memory)) THEN
         CPASSERT(PRESENT(kp_dist) .AND. nkp_in_memory > 0)
         prepared%nkp_in_memory = nkp_in_memory
      END IF
      ALLOCATE (prepared%values(SIZE(source_rows)))
      CALL rskp_route_create(source, source_sab, cell_to_index, target_struct, world, eval_group, eval_inter, backend, &
                             prepared%route, ready)
      IF (.NOT. ready) THEN
         CPABORT("R-to-K route has an incompatible source or target layout")
      END IF
      IF (PRESENT(nkp_in_memory)) THEN
         CPASSERT(.NOT. prepared%route%world_target .OR. SIZE(eval_kp_dist, 2) == 1)
      END IF

      IF (backend == rskp_backend_fft .OR. prepared%route%world_target) THEN
         CALL cell_to_k_backend_prepare(prepared%route, xkp, nkp_grid, max_backend_bytes)
      ELSE
         first = eval_kp_dist(1, eval_inter%mepos + 1)
         ALLOCATE (phase_xkp, source=xkp(:, first:eval_kp_dist(2, eval_inter%mepos + 1)))
         CALL cell_to_k_backend_prepare(prepared%route, phase_xkp, nkp_grid, max_backend_bytes)
      END IF
      ! FFT: the real-space values of a row are released as soon as all k points are transformed
      DO irow = 1, SIZE(source_rows)
         CALL rskp_capture(source, source_rows(irow), prepared%route, prepared%values(irow), mirror_sign)
         IF (backend == rskp_backend_fft) THEN
            CALL fft_of_kpoints_in_memory(prepared, irow, xkp, nkp_grid)
         END IF
      END DO
      IF (backend == rskp_backend_fft) THEN
         ALLOCATE (prepared%work(0))
      ELSE
         ALLOCATE (prepared%work(2_int_8*prepared%route%transform%max_per_k))
      END IF
      CALL timestop(handle)
   END SUBROUTINE rskp_transform_prepare

! **************************************************************************************************
!> \brief Evaluate one k point directly into a real or complex FM.
!>        The handle owns mutable scratch; concurrent evaluations need separate handles.
!>        Evaluation uses the batch backend with width one and no communication.
!>        Groups that do not own the requested global k point leave outputs unchanged.
!> \param prepared initialized transform handle
!> \param source_index one-based source row index supplied at preparation
!> \param k global k-point index
!> \param xkp full global k-point coordinates
!> \param fm_re real output matrix
!> \param cfm optional complex full-matrix output
! **************************************************************************************************
   SUBROUTINE rskp_transform_evaluate(prepared, source_index, k, xkp, fm_re, cfm)
      TYPE(rskp_prepared_transform_type), INTENT(INOUT)  :: prepared
      INTEGER, INTENT(IN)                                :: source_index, k
      REAL(KIND=dp), INTENT(IN)                          :: xkp(:, :)
      TYPE(cp_fm_type), INTENT(INOUT), OPTIONAL, TARGET  :: fm_re
      TYPE(cp_cfm_type), INTENT(INOUT), OPTIONAL, TARGET :: cfm

      INTEGER                                            :: first_local
      TYPE(kp_matrix_view_type)                          :: output(1)

      CPASSERT(ALLOCATED(prepared%values))
      CPASSERT(source_index >= 1 .AND. source_index <= SIZE(prepared%values))
      CPASSERT(PRESENT(fm_re) .NEQV. PRESENT(cfm))
      CPASSERT(ALLOCATED(prepared%work))
      CPASSERT(k >= 1 .AND. k <= SIZE(xkp, 2))
      first_local = local_kpoint_index(prepared, k)
      IF (first_local == 0) RETURN
      CPASSERT(first_local >= 1)
      IF (PRESENT(cfm)) THEN
         output(1)%matrix_struct => cfm%matrix_struct
         output(1)%z => cfm%local_data
      ELSE
         output(1)%matrix_struct => fm_re%matrix_struct
         output(1)%re => fm_re%local_data
      END IF
      CALL cell_to_k_backend_evaluate_batch(prepared%values(source_index), prepared%route, &
                                            xkp(:, k:k), first_local, prepared%work, output)
   END SUBROUTINE rskp_transform_evaluate

! **************************************************************************************************
!> \brief FFT: replace the values of the k points in memory by those of the next ones of each group.
!>        Nothing to do for GEMM. Not to be called after the last k points.
!>        Collective: all groups call it equally often, also groups without further k points.
!> \param prepared transform handle prepared with nkp_in_memory
!> \param xkp full global k-point coordinates
!> \param nkp_grid regular-grid dimensions
! **************************************************************************************************
   SUBROUTINE rskp_transform_next_kpoints(prepared, xkp, nkp_grid)
      TYPE(rskp_prepared_transform_type), INTENT(INOUT)  :: prepared
      REAL(KIND=dp), INTENT(IN)                          :: xkp(:, :)
      INTEGER, INTENT(IN)                                :: nkp_grid(3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'rskp_transform_next_kpoints'

      INTEGER                                            :: handle, irow

      CALL timeset(routineN, handle)
      SELECT CASE (prepared%route%transform%backend)
      CASE (rskp_backend_gemm)
         ! keeps the real-space values, no values by k point
      CASE (rskp_backend_fft)
         prepared%nkp_finished = prepared%nkp_finished + prepared%nkp_in_memory
         DO irow = 1, SIZE(prepared%values)
            DEALLOCATE (prepared%values(irow)%fft_values)
            CALL fft_of_kpoints_in_memory(prepared, irow, xkp, nkp_grid)
         END DO
      CASE DEFAULT
         CPABORT("Unknown R-to-K backend")
      END SELECT
      CALL timestop(handle)
   END SUBROUTINE rskp_transform_next_kpoints

! **************************************************************************************************
!> \brief FFT of one source row for the k points of each group that are in memory at the same time.
!>        The real-space values are released after the last k points.
!> \param prepared transform handle
!> \param irow source row
!> \param xkp full global k-point coordinates
!> \param nkp_grid regular-grid dimensions
! **************************************************************************************************
   SUBROUTINE fft_of_kpoints_in_memory(prepared, irow, xkp, nkp_grid)
      TYPE(rskp_prepared_transform_type), INTENT(INOUT)  :: prepared
      INTEGER, INTENT(IN)                                :: irow
      REAL(KIND=dp), INTENT(IN)                          :: xkp(:, :)
      INTEGER, INTENT(IN)                                :: nkp_grid(3)

      INTEGER :: kp_range(2, SIZE(prepared%kp_dist, 2))

      ! An empty range is [last k point + 1, last k point]
      kp_range(1, :) = MIN(prepared%kp_dist(1, :) + prepared%nkp_finished, prepared%kp_dist(2, :) + 1)
      kp_range(2, :) = MIN(kp_range(1, :) + prepared%nkp_in_memory - 1, prepared%kp_dist(2, :))
      CALL cell_to_k_sparse_fft(prepared%values(irow), prepared%route, xkp, nkp_grid, kp_range, &
                                prepared%route%inter, rskp_panel_bytes)
      IF (ALL(kp_range(2, :) == prepared%kp_dist(2, :))) DEALLOCATE (prepared%values(irow)%packed)
   END SUBROUTINE fft_of_kpoints_in_memory

! **************************************************************************************************
!> \brief Index of a global k point among the k points of this group, for FFT among those in memory.
!> \param prepared transform handle
!> \param k global k-point index
!> \return local index, 0 if the group does not own the k point, -1 if its values were replaced by
!>         those of the next k points (an error of the caller)
! **************************************************************************************************
   PURE FUNCTION local_kpoint_index(prepared, k) RESULT(local_k)
      TYPE(rskp_prepared_transform_type), INTENT(IN)     :: prepared
      INTEGER, INTENT(IN)                                :: k
      INTEGER                                            :: local_k

      INTEGER                                            :: first_k

      first_k = 1
      IF (.NOT. prepared%route%world_target) THEN
         ASSOCIATE (kp_range => prepared%kp_dist(:, prepared%route%inter%mepos + 1))
            first_k = kp_range(1)
            IF (k < kp_range(1) .OR. k > kp_range(2)) THEN
               local_k = 0
               RETURN
            END IF
         END ASSOCIATE
      END IF
      local_k = k - first_k + 1 - prepared%nkp_finished
      IF (local_k < 1) local_k = -1
   END FUNCTION local_kpoint_index

! **************************************************************************************************
!> \brief Release the route, snapshot and cached backend state of a prepared transform.
!> \param prepared transform handle to release
! **************************************************************************************************
   SUBROUTINE rskp_transform_release(prepared)
      TYPE(rskp_prepared_transform_type), INTENT(INOUT)  :: prepared

      INTEGER                                            :: irow

      IF (ALLOCATED(prepared%values)) THEN
         DO irow = 1, SIZE(prepared%values)
            CALL rskp_values_release(prepared%values(irow))
         END DO
         DEALLOCATE (prepared%values)
      END IF
      CALL rskp_route_release(prepared%route)
      IF (ALLOCATED(prepared%kp_dist)) DEALLOCATE (prepared%kp_dist)
      IF (ALLOCATED(prepared%work)) DEALLOCATE (prepared%work)
   END SUBROUTINE rskp_transform_release

! **************************************************************************************************
!> \brief Transform real-space spin rows to selected k points in distributed DBCSR matrices.
!>        The real and imaginary output blocks retain their caller-provided sparsity and
!>        distribution. GEMM contracts all images of an AO block together; FFT transforms
!>        element tiles while reusing one prepared lattice geometry.
!> \param source real-space image matrices, by spin and image
!> \param real_k symmetric real output matrices, by spin and k point
!> \param imag_k antisymmetric imaginary output matrices, by spin and k point
!> \param xkp requested k points
!> \param cell_to_index translation-to-image map
!> \param sab_nl neighbor-list geometry of source
!> \param nkp_grid dimensions of the regular reciprocal grid
!> \param backend selected bulk R-to-K backend
! **************************************************************************************************
   SUBROUTINE rskp_dbcsr_transform_batch(source, real_k, imag_k, xkp, cell_to_index, sab_nl, nkp_grid, backend)

      TYPE(dbcsr_p_type), INTENT(IN)                     :: source(:, :), real_k(:, :), imag_k(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: xkp(:, :)
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      INTEGER, INTENT(IN)                                :: nkp_grid(3), backend

      CHARACTER(LEN=*), PARAMETER :: routineN = 'rskp_dbcsr_transform_batch'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: fft_output(:, :, :)
      INTEGER :: col, first, first_k, g, handle, i, ik, ispin, last, max_images, max_nelem, ncol, &
         nelem, nentry, nfold, ngroup, nimages, nk, nphase, nrow, nspin, odd, offset, panels(4), &
         pos, row_first, row_last, tile_first, tile_size, tile_width, width
      INTEGER(KIND=int_8)                                :: available_bytes, fft_tile_budget, &
                                                            nfactor, panel_bytes, per_k_bytes, &
                                                            per_tile_bytes
      INTEGER, ALLOCATABLE                               :: element_first(:), group_first(:), &
                                                            order(:), signed_cells(:, :)
      INTEGER, DIMENSION(:), POINTER                     :: col_size, row_size
      LOGICAL                                            :: active(4), found, found_im, found_re
      REAL(KIND=dp), ALLOCATABLE, TARGET                 :: packed(:), work(:)
      REAL(KIND=dp), CONTIGUOUS, POINTER                 :: factors(:, :), fft_input(:, :, :), &
                                                            image_re(:, :), RESULT(:, :)
      REAL(KIND=dp), POINTER                             :: iblock(:, :), rblock(:, :), &
                                                            result_block(:, :), rsblock(:, :)
      TYPE(cell_to_k_grid_work_type)                     :: fft_work
      TYPE(kp_transform_plan_type)                       :: plan
      TYPE(rskp_backend_plan_type)                       :: transform

      CALL timeset(routineN, handle)
      nspin = SIZE(source, 1)
      nk = SIZE(xkp, 2)
      CPASSERT(nk > 0)
      IF (backend /= rskp_backend_gemm .AND. backend /= rskp_backend_fft) THEN
         CPABORT("Unknown R-to-K backend")
      END IF
      CPASSERT(nspin > 0 .AND. SIZE(real_k, 1) == nspin .AND. SIZE(imag_k, 1) == nspin)
      CPASSERT(SIZE(real_k, 2) == nk .AND. SIZE(imag_k, 2) == nk)
      CPASSERT(SIZE(source, 2) > 0)
      CPASSERT(ASSOCIATED(sab_nl) .AND. ASSOCIATED(cell_to_index))
      DO ik = 1, nk
         DO ispin = 1, nspin
            CALL dbcsr_set(real_k(ispin, ik)%matrix, 0.0_dp)
            CALL dbcsr_set(imag_k(ispin, ik)%matrix, 0.0_dp)
         END DO
      END DO

      CALL kp_transform_plan_create(plan, sab_nl, cell_to_index, SIZE(source, 2), group_entries=.TRUE.)
      nentry = plan%nentry
      IF (nentry == 0) THEN
         CALL timestop(handle)
         RETURN
      END IF
      CALL dbcsr_get_info(source(1, 1)%matrix, row_blk_size=row_size, col_blk_size=col_size)
      ALLOCATE (group_first(nentry + 1), element_first(nentry + 1), order(nentry), signed_cells(3, nentry))
      DO i = 1, nentry
         order(i) = i
         signed_cells(:, i) = NINT(plan%symmetry_sign(i))*plan%cell(:, i)
      END DO
      max_images = 0
      max_nelem = 0
      ngroup = 0
      element_first(1) = 1
      first = 1
      DO WHILE (first <= nentry)
         last = first
         DO WHILE (last < nentry)
            IF (plan%row(last + 1) /= plan%row(first) .OR. plan%col(last + 1) /= plan%col(first)) EXIT
            last = last + 1
         END DO
         ngroup = ngroup + 1
         group_first(ngroup) = first
         panel_bytes = INT(row_size(plan%row(first)), int_8)*col_size(plan%col(first))*nspin
         IF (panel_bytes + element_first(ngroup) > HUGE(nelem)) THEN
            CPABORT("R-to-K DBCSR panel offsets exceed the integer range")
         END IF
         element_first(ngroup + 1) = element_first(ngroup) + INT(panel_bytes)
         max_nelem = MAX(max_nelem, INT(panel_bytes))
         max_images = MAX(max_images, last - first + 1)
         first = last + 1
      END DO
      group_first(ngroup + 1) = nentry + 1
      panel_bytes = 8_int_8*max_nelem*max_images
      available_bytes = dbcsr_batch_bytes - panel_bytes
      IF (backend == rskp_backend_gemm) THEN
         ! The raw image panel is retained; the budget sizes optional phases and k tiles.
         available_bytes = MAX(0_int_8, available_bytes)
         CALL cell_to_k_phase_prepare(transform, signed_cells, group_first(1:ngroup + 1), order, &
                                      element_first(1:ngroup + 1), xkp, available_bytes, 0_int_8)
         IF (ALLOCATED(transform%phases)) THEN
            available_bytes = available_bytes - 8_int_8*SIZE(transform%phases, KIND=int_8)
         END IF
         per_k_bytes = 16_int_8*transform%max_per_k
         tile_width = INT(MIN(INT(nk, int_8), MAX(1_int_8, available_bytes/MAX(1_int_8, per_k_bytes))))
         ALLOCATE (work(per_k_bytes/8*tile_width))
      ELSE
         fft_tile_budget = fft_batch_bytes
         CALL cell_to_k_grid_prepare(fft_work, signed_cells, xkp, nkp_grid)
         IF (.NOT. fft_work%regular) THEN
            CPABORT("Forced lattice FFT needs a supported regular grid or subset")
         END IF
      END IF
      ALLOCATE (packed(panel_bytes/8))

      DO g = 1, ngroup
         first = group_first(g)
         last = group_first(g + 1) - 1
         nimages = last - first + 1
         nrow = row_size(plan%row(first))
         ncol = col_size(plan%col(first))
         nelem = nrow*ncol
         IF (backend == rskp_backend_gemm) THEN
            panels = transform%phase_count([1, 1, 2, 3], g)
            nfold = SUM(panels)
         ELSE
            nfold = nimages
         END IF
         image_re(1:nelem*nspin, 1:nfold) => packed(1:INT(nelem, int_8)*INT(nspin, int_8)*INT(nfold, int_8))
         image_re = 0.0_dp
         DO i = first, last
            pos = i - first + 1
            odd = 0
            IF (backend == rskp_backend_gemm) THEN
               pos = (transform%fold_map(1, i) - transform%packed_first(g))/(nelem*nspin) + 1
               IF (transform%fold_map(2, i) /= 0) THEN
                  odd = (ABS(transform%fold_map(2, i)) - transform%packed_first(g))/(nelem*nspin) + 1
               END IF
            END IF
            DO ispin = 1, nspin
               CALL dbcsr_get_readonly_block_p(source(ispin, plan%image(i))%matrix, plan%row(first), plan%col(first), &
                                               rsblock, found)
               IF (.NOT. found) CYCLE
               CPASSERT(SIZE(rsblock, 1) == nrow .AND. SIZE(rsblock, 2) == ncol)
               image_re((ispin - 1)*nelem + 1:ispin*nelem, pos) = &
                  image_re((ispin - 1)*nelem + 1:ispin*nelem, pos) + RESHAPE(rsblock, [nelem])
               IF (odd == 0) CYCLE
               image_re((ispin - 1)*nelem + 1:ispin*nelem, odd) = &
                  image_re((ispin - 1)*nelem + 1:ispin*nelem, odd) + &
                  REAL(SIGN(1, transform%fold_map(2, i)), dp)*RESHAPE(rsblock, [nelem])
            END DO
         END DO
         IF (.NOT. ANY(image_re /= 0.0_dp)) CYCLE

         IF (backend == rskp_backend_gemm) THEN
            pos = 1
            DO i = 1, 4
               active(i) = ANY(image_re(:, pos:pos + panels(i) - 1) /= 0.0_dp)
               pos = pos + panels(i)
            END DO
            nphase = MAXVAL(transform%phase_count(1:2, g))
            DO first_k = 1, nk, tile_width
               width = MIN(tile_width, nk - first_k + 1)
               nfactor = 2_int_8*nphase*width
               factors(1:nphase, 1:2*width) => work(1:nfactor)
               RESULT(1:nelem*nspin, 1:2*width) => work(nfactor + 1:nfactor + 2_int_8*nelem*nspin*width)
               CALL cell_to_k_block_gemm(packed(1:nelem*nspin*nfold), transform, g, &
                                         xkp(:, first_k:first_k + width - 1), first_k, factors, RESULT, active)
               DO ik = 1, width
                  DO ispin = 1, nspin
                     CALL dbcsr_get_block_p(real_k(ispin, first_k + ik - 1)%matrix, plan%row(first), plan%col(first), &
                                            rblock, found)
                     IF (found) THEN
                        CPASSERT(SIZE(rblock, 1) == nrow .AND. SIZE(rblock, 2) == ncol)
                        result_block(1:nrow, 1:ncol) => RESULT((ispin - 1)*nelem + 1:ispin*nelem, ik)
                        rblock = result_block
                     END IF
                     CALL dbcsr_get_block_p(imag_k(ispin, first_k + ik - 1)%matrix, plan%row(first), plan%col(first), &
                                            iblock, found)
                     IF (found) THEN
                        CPASSERT(SIZE(iblock, 1) == nrow .AND. SIZE(iblock, 2) == ncol)
                        result_block(1:nrow, 1:ncol) => RESULT((ispin - 1)*nelem + 1:ispin*nelem, width + ik)
                        iblock = result_block
                     END IF
                  END DO
               END DO
            END DO
         ELSE
            per_tile_bytes = 16_int_8*nspin*nk
            IF (INT(nspin, int_8)*INT(nk, int_8) > INT(HUGE(0), int_8)) THEN
               CPABORT("R-to-K DBCSR FFT tile exceeds the integer range")
            END IF
            tile_width = MIN(nelem, INT(MAX(1_int_8, MIN(fft_tile_budget/per_tile_bytes, &
                                                         INT(HUGE(0), int_8)/(INT(nspin, int_8)*INT(nk, int_8))))))
            fft_input(1:nelem, 1:nspin, 1:nimages) => packed(1:INT(nelem, int_8)*INT(nspin, int_8)*INT(nimages, int_8))
            ALLOCATE (fft_output(tile_width, nspin, nk))
            DO tile_first = 1, nelem, tile_width
               tile_size = MIN(tile_width, nelem - tile_first + 1)
               CALL cell_to_k_grid_fft(fft_input(tile_first:tile_first + tile_size - 1, :, :), &
                                       signed_cells(:, first:last), xkp, &
                                       nkp_grid, fft_output(1:tile_size, :, :), require_fft=.TRUE., work=fft_work, &
                                       cell_first=first)
               DO ik = 1, nk
                  DO ispin = 1, nspin
                     CALL dbcsr_get_block_p(real_k(ispin, ik)%matrix, plan%row(first), plan%col(first), &
                                            rblock, found_re)
                     IF (found_re) THEN
                        CPASSERT(SIZE(rblock, 1) == nrow .AND. SIZE(rblock, 2) == ncol)
                     END IF
                     CALL dbcsr_get_block_p(imag_k(ispin, ik)%matrix, plan%row(first), plan%col(first), &
                                            iblock, found_im)
                     IF (found_im) THEN
                        CPASSERT(SIZE(iblock, 1) == nrow .AND. SIZE(iblock, 2) == ncol)
                     END IF
                     IF (.NOT. (found_re .OR. found_im)) CYCLE
                     ! Write each column segment directly; FFT tiles may split a column.
                     DO col = (tile_first - 1)/nrow + 1, (tile_first + tile_size - 2)/nrow + 1
                        offset = (col - 1)*nrow
                        row_first = MAX(1, tile_first - offset)
                        row_last = MIN(nrow, tile_first + tile_size - 1 - offset)
                        pos = offset + row_first - tile_first + 1
                        IF (found_re) rblock(row_first:row_last, col) = &
                           REAL(fft_output(pos:pos + row_last - row_first, ispin, ik), dp)
                        IF (found_im) iblock(row_first:row_last, col) = &
                           AIMAG(fft_output(pos:pos + row_last - row_first, ispin, ik))
                     END DO
                  END DO
               END DO
            END DO
            DEALLOCATE (fft_output)
         END IF
      END DO
      CALL cell_to_k_grid_release(fft_work)
      CALL timestop(handle)
   END SUBROUTINE rskp_dbcsr_transform_batch

! **************************************************************************************************
!> \brief Build the immutable neighbor-list traversal shared by R-to-K and K-to-R transforms.
!> \param plan ...
!> \param sab_nl ...
!> \param cell_to_index ...
!> \param nimg ...
!> \param block_template ...
!> \param group_entries ...
!> \param add_weights optional multipliers in neighbor-list order, one per entry
! **************************************************************************************************
   SUBROUTINE kp_transform_plan_create(plan, sab_nl, cell_to_index, nimg, block_template, group_entries, add_weights)

      TYPE(kp_transform_plan_type), INTENT(OUT)          :: plan
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index
      INTEGER, INTENT(IN)                                :: nimg
      TYPE(dbcsr_type), INTENT(IN), OPTIONAL             :: block_template
      LOGICAL, INTENT(IN), OPTIONAL                      :: group_entries
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: add_weights(:)

      INTEGER                                            :: i, iatom, icell, icol, igroup, irow, &
                                                            jatom, nblock
      INTEGER(KIND=int_8), ALLOCATABLE, DIMENSION(:)     :: key
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: order
      INTEGER, DIMENSION(3)                              :: cell
      INTEGER, DIMENSION(:), POINTER                     :: col_offsets, row_offsets
      LOGICAL                                            :: do_grouping, do_symmetric, store_offsets
      TYPE(neighbor_list_iterator_p_type), &
         DIMENSION(:), POINTER                           :: iterator

      CALL get_neighbor_list_set_p(neighbor_list_sets=sab_nl, symmetric=do_symmetric)
      plan%symmetric = do_symmetric
      do_grouping = .FALSE.
      IF (PRESENT(group_entries)) do_grouping = group_entries
      store_offsets = PRESENT(block_template)
      IF (store_offsets) THEN
         CALL dbcsr_get_info(block_template, row_blk_offset=row_offsets, col_blk_offset=col_offsets)
      END IF
      CALL neighbor_list_iterator_create(iterator, sab_nl)
      DO WHILE (neighbor_list_iterate(iterator) == 0)
         CALL get_iterator_info(iterator, cell=cell)
         icell = cell_to_index(cell(1), cell(2), cell(3))
         IF (icell >= 1 .AND. icell <= nimg) plan%nentry = plan%nentry + 1
      END DO
      CALL neighbor_list_iterator_release(iterator)

      ALLOCATE (plan%row(plan%nentry), plan%col(plan%nentry), plan%image(plan%nentry), &
                plan%cell(3, plan%nentry), plan%symmetry_sign(plan%nentry))
      IF (store_offsets) THEN
         ALLOCATE (plan%row_offset(plan%nentry), plan%col_offset(plan%nentry))
      END IF

      i = 0
      CALL neighbor_list_iterator_create(iterator, sab_nl)
      DO WHILE (neighbor_list_iterate(iterator) == 0)
         CALL get_iterator_info(iterator, iatom=iatom, jatom=jatom, cell=cell)
         icell = cell_to_index(cell(1), cell(2), cell(3))
         IF (icell < 1 .OR. icell > nimg) CYCLE
         i = i + 1
         irow = iatom
         icol = jatom
         plan%symmetry_sign(i) = 1.0_dp
         IF (do_symmetric .AND. iatom > jatom) THEN
            irow = jatom
            icol = iatom
            plan%symmetry_sign(i) = -1.0_dp
         END IF
         plan%row(i) = irow
         plan%col(i) = icol
         IF (store_offsets) THEN
            plan%row_offset(i) = row_offsets(irow)
            plan%col_offset(i) = col_offsets(icol)
         END IF
         plan%image(i) = icell
         plan%cell(:, i) = cell
      END DO
      CALL neighbor_list_iterator_release(iterator)
      CPASSERT(i == plan%nentry)

      IF (do_grouping .AND. plan%nentry > 0) THEN
         nblock = MAX(MAXVAL(plan%row), MAXVAL(plan%col))
         ALLOCATE (key(plan%nentry), order(plan%nentry))
         DO i = 1, plan%nentry
            key(i) = INT(plan%image(i), KIND=int_8) + INT(nimg, KIND=int_8)* &
                     (INT(plan%row(i) - 1, KIND=int_8) + INT(nblock, KIND=int_8)* &
                      INT(plan%col(i) - 1, KIND=int_8))
         END DO
         CALL sort(key, plan%nentry, order)
         plan%row(:) = plan%row(order)
         plan%col(:) = plan%col(order)
         IF (store_offsets) THEN
            plan%row_offset(:) = plan%row_offset(order)
            plan%col_offset(:) = plan%col_offset(order)
         END IF
         plan%image(:) = plan%image(order)
         plan%cell(:, :) = plan%cell(:, order)
         plan%symmetry_sign(:) = plan%symmetry_sign(order)

         plan%ngroup = 1
         DO i = 2, plan%nentry
            IF (key(i) /= key(i - 1)) plan%ngroup = plan%ngroup + 1
         END DO
         ALLOCATE (plan%group_start(plan%ngroup + 1))
         igroup = 1
         plan%group_start(igroup) = 1
         DO i = 2, plan%nentry
            IF (key(i) /= key(i - 1)) THEN
               igroup = igroup + 1
               plan%group_start(igroup) = i
            END IF
         END DO
         plan%group_start(plan%ngroup + 1) = plan%nentry + 1
      END IF
      IF (PRESENT(add_weights)) THEN
         CPASSERT(do_grouping .AND. SIZE(add_weights) == plan%nentry)
         ALLOCATE (plan%add_weight(plan%ngroup))
         DO igroup = 1, plan%ngroup
            ! Repeated entries used to scale the same stored block successively.
            plan%add_weight(igroup) = PRODUCT(add_weights(order(plan%group_start(igroup):plan%group_start(igroup + 1) - 1)))
         END DO
      END IF

   END SUBROUTINE kp_transform_plan_create

! **************************************************************************************************
!> \brief Contract one real image panel with real phase factors.
!> \param nrow number of AO elements in the panel
!> \param nimages number of real-space images in the panel
!> \param nk number of k-point columns
!> \param values_re image values contributing to the real output
!> \param phase_re real phase factors
!> \param result_re real output panel
!> \param beta output accumulation factor
! **************************************************************************************************
   SUBROUTINE rskp_gemm_contract(nrow, nimages, nk, values_re, phase_re, result_re, beta)
      INTEGER, INTENT(IN)                                :: nrow, nimages, nk
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: values_re(:, :), phase_re(:, :)
      REAL(KIND=dp), CONTIGUOUS, INTENT(INOUT)           :: result_re(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: beta

      CPASSERT(nrow > 0 .AND. nimages > 0 .AND. nk > 0)
      CPASSERT(SIZE(values_re, 1) >= nrow .AND. SIZE(values_re, 2) >= nimages)
      CPASSERT(SIZE(phase_re, 1) >= nimages .AND. SIZE(phase_re, 2) >= nk)
      CPASSERT(SIZE(result_re, 1) >= nrow .AND. SIZE(result_re, 2) >= nk)

      CALL dgemm('N', 'N', nrow, nk, nimages, 1.0_dp, values_re, SIZE(values_re, 1), &
                 phase_re, SIZE(phase_re, 1), beta, result_re, SIZE(result_re, 1))
   END SUBROUTINE rskp_gemm_contract

! **************************************************************************************************
!> \brief Cache routing to the FM tiles of one representative group.
!>        Equivalent ranks in the other groups get the same list of blocks.
!>        GEMM receives the union of locally owned direct/mirrored AO elements; FFT receives the
!>        slice of them that this group transforms.
!>        Missing source blocks are packed as zero on a fixed geometry.
!> \param source operator layout template
!> \param source_sab neighbor lists belonging to source
!> \param cell_to_index map from lattice translations to source image indices
!> \param matrix_struct target group or world FM layout
!> \param world communicator distributing the source DBCSR matrices
!> \param group communicator of group-local FM targets
!> \param inter communicator joining equivalent FM ranks across groups
!> \param backend GEMM or FFT
!> \param route context-owned structural route
!> \param ready false collectively if source or target layout is incompatible
! **************************************************************************************************
   SUBROUTINE rskp_route_create(source, source_sab, cell_to_index, matrix_struct, world, group, inter, &
                                backend, route, ready)

      TYPE(dbcsr_p_type), POINTER                        :: source(:, :)
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: source_sab
      INTEGER, POINTER                                   :: cell_to_index(:, :, :)
      TYPE(cp_fm_struct_type), POINTER                   :: matrix_struct
      TYPE(mp_para_env_type), POINTER                    :: world, group, inter
      INTEGER, INTENT(IN)                                :: backend
      TYPE(rskp_route_type), INTENT(OUT)                 :: route
      LOGICAL, INTENT(OUT)                               :: ready

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'rskp_route_create'

      INTEGER                                            :: compatible, dest, handle, i, iblock, &
                                                            layout(11), layout_max(11), &
                                                            layout_min(11), nblock, ncol, nowner, &
                                                            nrow, p, pos, rank
      INTEGER(KIND=int_8)                                :: nr(2), ns(2), storage
      INTEGER(KIND=int_8), ALLOCATABLE                   :: recv_size(:, :), send_size(:, :)
      INTEGER, ALLOCATABLE :: identities(:, :), owner(:), position(:, :), proc_col(:), &
         proc_row(:), rank_first(:), send_metadata(:, :), value_count(:), value_start(:)
      INTEGER, POINTER                                   :: col_size(:), row_size(:)
      LOGICAL, ALLOCATABLE                               :: needed(:)

      CALL timeset(routineN, handle)
      ready = .FALSE.
      route%world => world
      route%group => group
      route%inter => inter
      CALL dbcsr_get_info(source(1, 1)%matrix, row_blk_size=row_size, col_blk_size=col_size)
      CALL kp_transform_plan_create(route%traversal, source_sab, cell_to_index, &
                                    SIZE(source, 2), block_template=source(1, 1)%matrix)
      route%source_sab => source_sab
      route%transform%backend = backend
      route%world_target = ASSOCIATED(matrix_struct%para_env, world)
      nowner = group%num_pe
      IF (route%world_target) nowner = world%num_pe
      compatible = MERGE(1, 0, route%world_target .OR. &
                         ASSOCIATED(matrix_struct%para_env, group))
      IF (.NOT. route%world_target) THEN
         layout = [matrix_struct%nrow_global, matrix_struct%ncol_global, &
                   matrix_struct%nrow_block, matrix_struct%ncol_block, matrix_struct%first_p_pos, &
                   matrix_struct%context%num_pe, matrix_struct%context%mepos, matrix_struct%local_leading_dimension]
         layout_min = layout
         layout_max = layout
         CALL inter%min(layout_min)
         CALL inter%max(layout_max)
         IF (ANY(layout_min /= layout_max)) compatible = 0
      END IF
      IF (SUM(row_size) /= matrix_struct%nrow_global .OR. &
          SUM(col_size) /= matrix_struct%ncol_global) compatible = 0
      IF (route%traversal%symmetric) THEN
         IF (matrix_struct%nrow_global /= matrix_struct%ncol_global .OR. SIZE(row_size) /= SIZE(col_size)) THEN
            compatible = 0
         ELSE IF (ANY(row_size /= col_size)) THEN
            compatible = 0
         END IF
      END IF
      CALL world%min(compatible)
      IF (compatible == 0) THEN
         CALL cp_warn(__LOCATION__, &
                      "Prepared R-to-K transform has an incompatible source or target layout")
         CALL timestop(handle)
         RETURN
      END IF
      route%nimage = SIZE(source, 2)
      ALLOCATE (route%row_size(SIZE(row_size)), route%col_size(SIZE(col_size)))
      route%row_size(:) = row_size
      route%col_size(:) = col_size
      ALLOCATE (identities(2, 0:world%num_pe - 1), owner(0:nowner - 1), &
                needed(0:nowner - 1), value_count(0:nowner - 1), value_start(0:nowner - 1))
      CALL world%allgather([group%mepos, inter%mepos], identities)
      owner(:) = -1
      IF (route%world_target) THEN
         DO rank = 0, world%num_pe - 1
            owner(rank) = rank
         END DO
      ELSE
         DO rank = 0, world%num_pe - 1
            IF (identities(2, rank) == 0) owner(identities(1, rank)) = rank
         END DO
      END IF
      CPASSERT(ALL(owner >= 0))
      IF (nowner > 1) THEN
         ALLOCATE (proc_row(matrix_struct%nrow_global), proc_col(matrix_struct%ncol_global))
         DO i = 1, SIZE(proc_row)
            proc_row(i) = matrix_struct%g2p_row(i)
         END DO
         DO i = 1, SIZE(proc_col)
            proc_col(i) = matrix_struct%g2p_col(i)
         END DO
      END IF
      ALLOCATE (send_size(2, 0:world%num_pe - 1), recv_size(2, 0:world%num_pe - 1))
      send_size(:, :) = 0_int_8
      DO i = 1, route%traversal%nentry
         nrow = row_size(route%traversal%row(i))
         ncol = col_size(route%traversal%col(i))
         CALL rskp_owners(route, matrix_struct, i, proc_row, proc_col, needed, value_count)
         DO p = 0, SIZE(owner) - 1
            IF (.NOT. needed(p)) CYCLE
            dest = owner(p)
            send_size(1, dest) = send_size(1, dest) + 1_int_8
            send_size(2, dest) = send_size(2, dest) + INT(value_count(p), int_8)
         END DO
      END DO
      CALL world%alltoall(send_size, recv_size, 2)
      ! Only inter-rank zero receives the list of blocks from the world. The other groups hold
      ! equivalent FM tiles, as required by kpoint_env_initialize.
      ns = SUM(send_size, DIM=2)
      nr = SUM(recv_size, DIM=2)
      IF (.NOT. route%world_target) CALL inter%bcast(nr, 0)
      ! Conservative routing/capture allocation estimate for diagnostics.
      storage = 40_int_8*route%traversal%nentry + &
                4_int_8*(SIZE(row_size) + SIZE(col_size) + matrix_struct%nrow_global + matrix_struct%ncol_global) + &
                48_int_8*ns(1) + MERGE(0_int_8, 8_int_8*ns(2), world%num_pe == 1) + 68_int_8*nr(1) + &
                128_int_8*world%num_pe + 16_int_8*SIZE(owner) + 8_int_8
      ! Singleton groups also retain the AO-block group boundaries.
      IF (SIZE(owner) == 1) storage = storage + 4_int_8*(nr(1) + 1_int_8)
      ! Group permutations, packed offsets, direct/mirror element maps and
      ! sorting scratch. Include communication buffers for one capture.
      storage = storage + 52_int_8*(nr(1) + 1_int_8) + 16_int_8*nr(2)
      IF (world%num_pe > 1) storage = storage + 8_int_8*nr(2)
      IF (SIZE(owner) > 1) storage = storage + 4_int_8*ns(2)
      route%storage = storage
      ! Values, offsets and eight-integer metadata records use default INTEGER MPI counts.
      IF (MAXVAL(ns) >= INT(HUGE(0), int_8) .OR. MAXVAL(nr) >= INT(HUGE(0), int_8) .OR. &
          MAX(ns(1), nr(1)) > INT(HUGE(0), int_8)/8_int_8) THEN
         CALL cp_abort(__LOCATION__, "R-to-K route counts exceed the integer range")
      END IF
      ! Route counts are checked explicitly before conversion to default INTEGER.
      nblock = INT(nr(1))
      route%nvalue = INT(nr(2))
      ALLOCATE (route%scount(2, 0:world%num_pe - 1), route%rcount(2, 0:world%num_pe - 1), &
                route%sdisp(2, 0:world%num_pe - 1), route%rdisp(2, 0:world%num_pe - 1))
      route%scount(:, :) = INT(send_size)
      route%rcount(:, :) = INT(recv_size)
      IF (SIZE(owner) == 1 .AND. .NOT. route%world_target) CALL inter%bcast(route%rcount, 0)
      route%sdisp(:, 0) = 0
      route%rdisp(:, 0) = 0
      DO rank = 1, world%num_pe - 1
         route%sdisp(:, rank) = route%sdisp(:, rank - 1) + route%scount(:, rank - 1)
         route%rdisp(:, rank) = route%rdisp(:, rank - 1) + route%rcount(:, rank - 1)
      END DO
      ALLOCATE (route%send_entry(INT(ns(1))), route%send_first(INT(ns(1)) + 1), &
                send_metadata(8, INT(ns(1))), &
                position(2, 0:world%num_pe - 1), route%entry(8, nblock), &
                route%first(nblock + 1))
      IF (SIZE(owner) > 1) ALLOCATE (route%send_element(INT(ns(2))))
      position(:, :) = route%sdisp
      DO i = 1, route%traversal%nentry
         nrow = row_size(route%traversal%row(i))
         ncol = col_size(route%traversal%col(i))
         IF (ALLOCATED(route%send_element)) THEN
            value_start(:) = position(2, owner)
            CALL rskp_owners(route, matrix_struct, i, proc_row, proc_col, needed, value_count, &
                             value_start, route%send_element)
         ELSE
            CALL rskp_owners(route, matrix_struct, i, proc_row, proc_col, needed, value_count)
         END IF
         DO p = 0, SIZE(owner) - 1
            IF (.NOT. needed(p)) CYCLE
            dest = owner(p)
            iblock = position(1, dest) + 1
            pos = position(2, dest) + 1
            route%send_entry(iblock) = i
            route%send_first(iblock) = pos
            send_metadata(1:4, iblock) = [route%traversal%row_offset(i), route%traversal%col_offset(i), nrow, ncol]
            send_metadata(5:7, iblock) = NINT(route%traversal%symmetry_sign(i))*route%traversal%cell(:, i)
            send_metadata(8, iblock) = MERGE(1, 0, route%traversal%symmetric .AND. &
                                             route%traversal%row(i) /= route%traversal%col(i))
            position(:, dest) = position(:, dest) + [1, value_count(p)]
         END DO
      END DO
      route%send_first(INT(ns(1)) + 1) = INT(ns(2)) + 1
      IF (SIZE(owner) == 1 .AND. world%num_pe == 1) THEN
         CALL world%allgatherv(send_metadata, route%entry, 8*route%rcount(1, :), 8*route%rdisp(1, :))
      ELSE IF (.NOT. route%world_target .AND. SIZE(owner) == 1) THEN
         CALL world%allgatherv(send_metadata, route%entry, 8*route%rcount(1, :), 8*route%rdisp(1, :))
      ELSE
         CALL world%alltoall(send_metadata, 8*route%scount(1, :), 8*route%sdisp(1, :), &
                             route%entry, 8*route%rcount(1, :), 8*route%rdisp(1, :))
         IF (.NOT. route%world_target) CALL inter%bcast(route%entry, 0)
      END IF
      IF (world%num_pe > 1 .AND. .NOT. route%world_target .AND. SIZE(owner) == 1 .AND. &
          backend == rskp_backend_gemm) THEN
         ! Every rank needs the values of all ranks. A rank owns whole blocks of atom pairs, so
         ! in a cell with few atoms a few ranks own all values. rskp_capture therefore first gives
         ! every rank a nearly equally long piece of all values and then lets all ranks exchange
         ! their pieces. The value counts and offsets of the route become the ones of the first step.
         route%exchange = rskp_exchange_pieces
         ALLOCATE (route%piece_size(0:world%num_pe - 1), route%piece_first(0:world%num_pe), &
                   rank_first(0:world%num_pe))
         ! These three arrays and the buffer for one piece in rskp_capture
         route%storage = route%storage + 12_int_8*world%num_pe + 8_int_8 + &
                         8_int_8*(nr(2)/world%num_pe + 1_int_8)
         rank_first(:world%num_pe - 1) = route%rdisp(2, :)
         rank_first(world%num_pe) = route%nvalue
         DO rank = 0, world%num_pe
            route%piece_first(rank) = INT(nr(2)*rank/world%num_pe)
         END DO
         route%piece_size(:) = route%piece_first(1:) - route%piece_first(:world%num_pe - 1)
         DO rank = 0, world%num_pe - 1
            ! scount: values of this rank that lie in the piece of rank
            ! rcount: values of rank that lie in the piece of this rank
            route%scount(2, rank) = MAX(0, MIN(rank_first(world%mepos + 1), &
                                               route%piece_first(rank + 1)) - &
                                        MAX(rank_first(world%mepos), route%piece_first(rank)))
            route%rcount(2, rank) = MAX(0, MIN(rank_first(rank + 1), &
                                               route%piece_first(world%mepos + 1)) - &
                                        MAX(rank_first(rank), route%piece_first(world%mepos)))
         END DO
         DO rank = 1, world%num_pe - 1
            route%sdisp(2, rank) = route%sdisp(2, rank - 1) + route%scount(2, rank - 1)
            route%rdisp(2, rank) = route%rdisp(2, rank - 1) + route%rcount(2, rank - 1)
         END DO
      END IF
      route%matrix_struct => matrix_struct
      CALL cp_fm_struct_retain(route%matrix_struct)
      CALL rskp_tile_map(route)
      IF (backend == rskp_backend_fft) THEN
         route%slice = [1, SIZE(route%element_offset, 2)]
         IF (.NOT. route%world_target .AND. inter%num_pe > 1) THEN
            route%exchange = rskp_exchange_slices
            CALL rskp_slice_create(route, owner, identities)
         END IF
         CALL rskp_fft_positions(route)
      END IF
      ready = .TRUE.
      CALL timestop(handle)

   END SUBROUTINE rskp_route_create

! **************************************************************************************************
!> \brief Map routed blocks to local FM ownership and stable atom-pair groups.
!>        FM indices are ordered globally; dummy indices on empty tiles lie outside the matrix.
!> \param route fixed routing and target distribution
! **************************************************************************************************
   SUBROUTINE rskp_tile_map(route)
      TYPE(rskp_route_type), INTENT(INOUT)               :: route

      INTEGER                                            :: c0, col, element, first, g, i, image, m, &
                                                            nc, ngroup, nr, overlap, pos, r0, row
      INTEGER(KIND=int_8), ALLOCATABLE                   :: key(:)
      INTEGER, ALLOCATABLE                               :: element_count(:)
      LOGICAL                                            :: direct, mirror
      INTEGER :: rows(0:route%matrix_struct%nrow_global), cols(0:route%matrix_struct%ncol_global)

      rows(:) = 0
      cols(:) = 0
      DO i = 1, SIZE(route%matrix_struct%row_indices)
         r0 = route%matrix_struct%row_indices(i)
         IF (r0 >= 1 .AND. r0 <= UBOUND(rows, 1)) rows(r0) = 1
      END DO
      DO i = 1, SIZE(route%matrix_struct%col_indices)
         c0 = route%matrix_struct%col_indices(i)
         IF (c0 >= 1 .AND. c0 <= UBOUND(cols, 1)) cols(c0) = 1
      END DO
      DO i = 1, UBOUND(rows, 1)
         rows(i) = rows(i) + rows(i - 1)
      END DO
      DO i = 1, UBOUND(cols, 1)
         cols(i) = cols(i) + cols(i - 1)
      END DO
      route%nrow = rows(UBOUND(rows, 1))
      route%ncol = cols(UBOUND(cols, 1))
      ALLOCATE (route%block_order(SIZE(route%entry, 2)), element_count(SIZE(route%entry, 2)))
      BLOCK
         ! Source-rank reception need not keep a pair contiguous on distributed FM layouts.
         ALLOCATE (key(SIZE(route%entry, 2)))
         DO i = 1, SIZE(key)
            key(i) = INT(route%entry(1, i), int_8) + &
                     INT(route%matrix_struct%nrow_global, int_8)*(route%entry(2, i) - 1)
         END DO
         IF (SIZE(key) > 0) CALL sort(key, SIZE(key), route%block_order)
         ngroup = 0
         IF (SIZE(key) > 0) ngroup = 1 + COUNT(key(2:) /= key(:SIZE(key) - 1))
         ALLOCATE (route%block_first(ngroup + 1))
         route%block_first(1) = 1
         g = 1
         DO i = 2, SIZE(key)
            IF (key(i) == key(i - 1)) CYCLE
            g = g + 1
            route%block_first(g) = i
         END DO
         route%block_first(ngroup + 1) = SIZE(key) + 1
      END BLOCK
      ALLOCATE (route%element_first(ngroup + 1))
      route%element_first(1) = 1
      pos = 1
      DO g = 1, ngroup
         first = route%block_order(route%block_first(g))
         r0 = route%entry(1, first)
         c0 = route%entry(2, first)
         nr = route%entry(3, first)
         nc = route%entry(4, first)
         m = (rows(r0 + nr - 1) - rows(r0 - 1))*(cols(c0 + nc - 1) - cols(c0 - 1))
         IF (route%entry(8, first) /= 0) THEN
            ! Subtract the intersection: a rank owning both orientations
            ! needs one input value and one GEMM row for that element.
            overlap = COUNT(rows(r0:r0 + nr - 1) > rows(r0 - 1:r0 + nr - 2) .AND. &
                            cols(r0:r0 + nr - 1) > cols(r0 - 1:r0 + nr - 2))* &
                      COUNT(rows(c0:c0 + nc - 1) > rows(c0 - 1:c0 + nc - 2) .AND. &
                            cols(c0:c0 + nc - 1) > cols(c0 - 1:c0 + nc - 2))
            m = m + (rows(c0 + nc - 1) - rows(c0 - 1))*(cols(r0 + nr - 1) - cols(r0 - 1)) - overlap
         END IF
         route%element_first(g + 1) = route%element_first(g) + m
         DO i = route%block_first(g), route%block_first(g + 1) - 1
            image = route%block_order(i)
            element_count(image) = m
            pos = pos + m
         END DO
      END DO
      route%first(1) = 1
      DO i = 1, SIZE(element_count)
         route%first(i + 1) = route%first(i) + element_count(i)
      END DO
      CPASSERT(pos == route%nvalue + 1)
      CPASSERT(route%first(SIZE(element_count) + 1) == pos)
      ALLOCATE (route%element_offset(2, route%element_first(ngroup + 1) - 1))
      route%element_offset(:, :) = 0_int_8
      DO g = 1, ngroup
         first = route%block_order(route%block_first(g))
         r0 = route%entry(1, first)
         c0 = route%entry(2, first)
         nr = route%entry(3, first)
         nc = route%entry(4, first)
         element = route%element_first(g)
         DO col = c0, c0 + nc - 1
            DO row = r0, r0 + nr - 1
               direct = rows(row) > rows(row - 1) .AND. cols(col) > cols(col - 1)
               mirror = .FALSE.
               IF (route%entry(8, first) /= 0) THEN
                  mirror = rows(col) > rows(col - 1) .AND. cols(row) > cols(row - 1)
               END IF
               IF (.NOT. (direct .OR. mirror)) CYCLE
               IF (direct) route%element_offset(1, element) = &
                  INT(rows(row), int_8) + &
                  INT(cols(col) - 1, int_8)*route%matrix_struct%local_leading_dimension
               IF (mirror) route%element_offset(2, element) = &
                  INT(rows(col), int_8) + &
                  INT(cols(row) - 1, int_8)*route%matrix_struct%local_leading_dimension
               element = element + 1
            END DO
         END DO
         CPASSERT(element == route%element_first(g + 1))
      END DO
   END SUBROUTINE rskp_tile_map

! **************************************************************************************************
!> \brief Cut the canonical elements of every tile into one slice per group and set up the exchange
!>        in which every rank gets the real-space values of its slice only.
!> \param route fixed routing; its value counts, offsets and block starts become those of the slices
!> \param owner world rank that holds the tile of each group rank in the first group
!> \param identities rank within the group and index of the group, for each world rank
! **************************************************************************************************
   SUBROUTINE rskp_slice_create(route, owner, identities)
      TYPE(rskp_route_type), INTENT(INOUT)               :: route
      INTEGER, INTENT(IN)                                :: owner(0:), identities(:, 0:)

      INTEGER                                            :: dest, element, first_value, g, iblock, &
                                                            igroup, islice, nblock, nvalue, p, &
                                                            pass, rank, slice(2)
      INTEGER, ALLOCATABLE                               :: element_of_block(:), element_sent(:), &
                                                            nelement(:), nvalue_of_block(:), &
                                                            position(:), world_rank(:, :)

      ASSOCIATE (world => route%world, inter => route%inter)
         ALLOCATE (world_rank(0:SIZE(owner) - 1, 0:inter%num_pe - 1))
         DO rank = 0, world%num_pe - 1
            world_rank(identities(1, rank), identities(2, rank)) = rank
         END DO
         ALLOCATE (nelement(0:world%num_pe - 1), position(0:world%num_pe - 1))
         CALL world%allgather(SIZE(route%element_offset, 2), nelement)
         route%slice = slice_of_elements(nelement(world%mepos), inter%num_pe, inter%mepos)
         ! The first group got the blocks and tells the senders the first canonical element of each
         nblock = SIZE(route%entry, 2)
         ALLOCATE (element_of_block(nblock), element_sent(SIZE(route%send_entry)))
         DO g = 1, SIZE(route%block_first) - 1
            DO iblock = route%block_first(g), route%block_first(g + 1) - 1
               element_of_block(route%block_order(iblock)) = route%element_first(g)
            END DO
         END DO
         IF (inter%mepos /= 0) THEN
            route%rcount = 0
            route%rdisp = 0
         END IF
         CALL world%alltoall(element_of_block, route%rcount(1, :), route%rdisp(1, :), &
                             element_sent, route%scount(1, :), route%sdisp(1, :))
         CALL inter%bcast(route%rcount, 0)
         CALL inter%bcast(route%rdisp, 0)
         ! Sent values: first count, then store the slices of each block
         DO pass = 1, 2
            IF (pass == 2) THEN
               ALLOCATE (route%send_slice(3, islice))
               route%sdisp(2, 0) = 0
               DO rank = 1, world%num_pe - 1
                  route%sdisp(2, rank) = route%sdisp(2, rank - 1) + route%scount(2, rank - 1)
               END DO
               position(:) = route%sdisp(2, :)
            ELSE
               route%scount(2, :) = 0
            END IF
            islice = 0
            DO p = 0, SIZE(owner) - 1
               rank = owner(p)
               DO iblock = route%sdisp(1, rank) + 1, route%sdisp(1, rank) + route%scount(1, rank)
                  first_value = route%send_first(iblock)
                  element = element_sent(iblock)
                  DO WHILE (first_value < route%send_first(iblock + 1))
                     ! The group whose slice contains the element, see slice_of_elements
                     igroup = INT((INT(element, int_8)*inter%num_pe - 1)/nelement(rank))
                     slice = slice_of_elements(nelement(rank), inter%num_pe, igroup)
                     nvalue = MIN(route%send_first(iblock + 1) - first_value, &
                                  slice(2) - element + 1)
                     dest = world_rank(p, igroup)
                     islice = islice + 1
                     IF (pass == 1) THEN
                        route%scount(2, dest) = route%scount(2, dest) + nvalue
                     ELSE
                        route%send_slice(:, islice) = [first_value, nvalue, position(dest) + 1]
                        position(dest) = position(dest) + nvalue
                     END IF
                     element = element + nvalue
                     first_value = first_value + nvalue
                  END DO
               END DO
            END DO
         END DO
         ! Received values: for each block its part in the slice of this rank
         ALLOCATE (nvalue_of_block(nblock))
         DO rank = 0, world%num_pe - 1
            route%rcount(2, rank) = 0
            DO iblock = route%rdisp(1, rank) + 1, route%rdisp(1, rank) + route%rcount(1, rank)
               element = element_of_block(iblock)
               nvalue = route%first(iblock + 1) - route%first(iblock)
               nvalue_of_block(iblock) = MAX(0, MIN(element + nvalue - 1, route%slice(2)) - &
                                             MAX(element, route%slice(1)) + 1)
               route%rcount(2, rank) = route%rcount(2, rank) + nvalue_of_block(iblock)
            END DO
         END DO
         route%rdisp(2, 0) = 0
         DO rank = 1, world%num_pe - 1
            route%rdisp(2, rank) = route%rdisp(2, rank - 1) + route%rcount(2, rank - 1)
         END DO
         DO iblock = 1, nblock
            route%first(iblock + 1) = route%first(iblock) + nvalue_of_block(iblock)
         END DO
         route%nvalue = route%first(nblock + 1) - 1
      END ASSOCIATE
   END SUBROUTINE rskp_slice_create

! **************************************************************************************************
!> \brief Canonical elements of a tile that one of the groups transforms.
!>        rskp_slice_create inverts this integer formula to find the group of an element.
!> \param nelement number of canonical elements of the tile
!> \param ngroup number of groups
!> \param igroup index of the group, starting at 0
!> \return first and last element; the last one is smaller than the first one if there are none
! **************************************************************************************************
   PURE FUNCTION slice_of_elements(nelement, ngroup, igroup) RESULT(slice)
      INTEGER, INTENT(IN)                                :: nelement, ngroup, igroup
      INTEGER                                            :: slice(2)

      slice(1) = INT(INT(nelement, int_8)*igroup/ngroup) + 1
      slice(2) = INT(INT(nelement, int_8)*(igroup + 1)/ngroup)
   END FUNCTION slice_of_elements

! **************************************************************************************************
!> \brief Positions of the real-space values for the FFT: for each atom pair the elements in the
!>        slice of this rank times the images.
!> \param route routing with its slice; sets the positions of its backend plan
! **************************************************************************************************
   SUBROUTINE rskp_fft_positions(route)
      TYPE(rskp_route_type), INTENT(INOUT)               :: route

      INTEGER                                            :: g, i, iblock, ngroup, pos

      ngroup = SIZE(route%block_first) - 1
      ALLOCATE (route%transform%packed_first(ngroup + 1))
      ALLOCATE (route%transform%fold_map(2, SIZE(route%entry, 2)), source=0)
      pos = 1
      DO g = 1, ngroup
         route%transform%packed_first(g) = pos
         DO i = route%block_first(g), route%block_first(g + 1) - 1
            iblock = route%block_order(i)
            route%transform%fold_map(1, iblock) = pos
            pos = pos + (route%first(iblock + 1) - route%first(iblock))
         END DO
      END DO
      route%transform%packed_first(ngroup + 1) = pos
   END SUBROUTINE rskp_fft_positions

! **************************************************************************************************
!> \brief Find group-local FM owners and optionally pack their cropped source indices.
!> \param route source AO block layout and neighbor traversal
!> \param fms target FM layout within each group
!> \param i traversal entry
!> \param proc_row BLACS process rows by global row, unallocated for a single owner
!> \param proc_col BLACS process columns by global column, unallocated for a single owner
!> \param needed recipient group-local ranks, without duplicate mirror sends
!> \param value_count cropped value counts by target rank
!> \param value_start optional offsets into the value-index buffer
!> \param value_index optional column-major source indices, packed by recipient
! **************************************************************************************************
   SUBROUTINE rskp_owners(route, fms, i, proc_row, proc_col, needed, value_count, value_start, value_index)

      TYPE(rskp_route_type), INTENT(IN)                  :: route
      TYPE(cp_fm_struct_type), INTENT(IN)                :: fms
      INTEGER, INTENT(IN)                                :: i
      INTEGER, ALLOCATABLE, INTENT(IN)                   :: proc_row(:), proc_col(:)
      LOGICAL, INTENT(OUT)                               :: needed(0:)
      INTEGER, INTENT(OUT)                               :: value_count(0:)
      INTEGER, INTENT(IN), OPTIONAL                      :: value_start(0:)
      INTEGER, INTENT(INOUT), OPTIONAL                   :: value_index(:)

      INTEGER                                            :: c0, col, direct, mirror, nc, nr, r0, row
      LOGICAL                                            :: mirror_block

      r0 = route%traversal%row_offset(i)
      c0 = route%traversal%col_offset(i)
      nr = route%row_size(route%traversal%row(i))
      nc = route%col_size(route%traversal%col(i))
      mirror_block = route%traversal%symmetric .AND. &
                     route%traversal%row(i) /= route%traversal%col(i)
      CPASSERT(PRESENT(value_start) .EQV. PRESENT(value_index))
      value_count(:) = 0
      IF (SIZE(needed) == 1) THEN
         needed(:) = .TRUE.
         value_count(0) = nr*nc
         RETURN
      END IF
      ! Send each canonical source element at most once to a recipient,
      ! even when that rank owns both its direct and mirrored destinations.
      DO col = 0, nc - 1
         DO row = 0, nr - 1
            direct = fms%context%blacs2mpi(proc_row(r0 + row), proc_col(c0 + col))
            mirror = direct
            IF (mirror_block) THEN
               mirror = fms%context%blacs2mpi(proc_row(c0 + col), proc_col(r0 + row))
            END IF
            value_count(direct) = value_count(direct) + 1
            IF (PRESENT(value_index)) THEN
               value_index(value_start(direct) + value_count(direct)) = row + col*nr + 1
            END IF
            IF (mirror == direct) CYCLE
            value_count(mirror) = value_count(mirror) + 1
            IF (PRESENT(value_index)) THEN
               value_index(value_start(mirror) + value_count(mirror)) = row + col*nr + 1
            END IF
         END DO
      END DO
      needed(:) = value_count > 0
   END SUBROUTINE rskp_owners

! **************************************************************************************************
!> \brief Check the source AO layout, not its values or sparse block presence.
!> \param route fixed context route
!> \param source current operator images
!> \param matrix_row row to capture
!> \param source_sab source neighbor list, required to match the route's geometry
!> \return whether the row has the route's image count and AO layout
! **************************************************************************************************
   FUNCTION rskp_compatible(route, source, matrix_row, source_sab) RESULT(compatible)

      TYPE(rskp_route_type), INTENT(IN)                  :: route
      TYPE(dbcsr_p_type), POINTER                        :: source(:, :)
      INTEGER, INTENT(IN)                                :: matrix_row
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: source_sab
      LOGICAL                                            :: compatible

      INTEGER                                            :: image
      INTEGER, POINTER                                   :: col_size(:), row_size(:)

      compatible = .FALSE.
      IF (.NOT. ASSOCIATED(route%source_sab, source_sab)) RETURN
      IF (SIZE(source, 2) /= route%nimage) RETURN
      IF (matrix_row < 1 .OR. matrix_row > SIZE(source, 1)) RETURN
      DO image = 1, SIZE(source, 2)
         CALL dbcsr_get_info(source(matrix_row, image)%matrix, row_blk_size=row_size, col_blk_size=col_size)
         IF (SIZE(row_size) /= SIZE(route%row_size) .OR. SIZE(col_size) /= SIZE(route%col_size)) RETURN
         IF (ANY(row_size /= route%row_size) .OR. ANY(col_size /= route%col_size)) RETURN
      END DO
      compatible = .TRUE.

   END FUNCTION rskp_compatible

! **************************************************************************************************
!> \brief Capture current values using cached routing, with no per-k communication.
!>        GEMM/FFT snapshots own packed local AO-element/image matrices.
!> \param source current real-space operator images
!> \param matrix_row row to snapshot
!> \param route context-owned metadata, counts and reusable packing buffer
!> \param snapshot tile-local values
!> \param mirror_sign transpose parity of the operator (+1 or -1)
! **************************************************************************************************
   SUBROUTINE rskp_capture(source, matrix_row, route, snapshot, mirror_sign)

      TYPE(dbcsr_p_type), POINTER                        :: source(:, :)
      INTEGER, INTENT(IN)                                :: matrix_row
      TYPE(rskp_route_type), INTENT(INOUT), TARGET       :: route
      TYPE(rskp_values_type), INTENT(OUT), TARGET        :: snapshot
      INTEGER, INTENT(IN), OPTIONAL                      :: mirror_sign

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'rskp_capture'

      INTEGER                                            :: col, element, first_sent, g, handle, i, &
                                                            iblock, m, ncol, nrow, odd, panels(4), &
                                                            pos, row
      LOGICAL                                            :: found
      REAL(KIND=dp)                                      :: sense
      REAL(KIND=dp), ALLOCATABLE                         :: piece(:), received(:), send_values(:), &
                                                            values_by_rank(:)
      REAL(KIND=dp), POINTER                             :: block(:, :)
      TYPE(mp_para_env_type), POINTER                    :: inter, world

      CALL timeset(routineN, handle)
      world => route%world
      inter => route%inter
      m = route%transform%packed_first(SIZE(route%transform%packed_first)) - 1
      CPASSERT(m <= route%nvalue)
      ALLOCATE (snapshot%packed(m), source=0.0_dp)
      snapshot%source => source
      snapshot%matrix_row = matrix_row
      IF (PRESENT(mirror_sign)) snapshot%mirror_sign = mirror_sign
      CPASSERT(ABS(snapshot%mirror_sign) == 1)
      IF (world%num_pe == 1) THEN
         ! Add each image to its fixed raw-FFT or parity-GEMM panels.
         DO iblock = 1, SIZE(route%entry, 2)
            i = route%send_entry(iblock)
            CALL dbcsr_get_readonly_block_p(source(matrix_row, route%traversal%image(i))%matrix, &
                                            route%traversal%row(i), route%traversal%col(i), block, found)
            IF (.NOT. found) CYCLE
            pos = route%transform%fold_map(1, iblock)
            odd = ABS(route%transform%fold_map(2, iblock))
            sense = REAL(SIGN(1, route%transform%fold_map(2, iblock)), dp)
            DO col = 1, SIZE(block, 2)
               DO row = 1, SIZE(block, 1)
                  snapshot%packed(pos) = snapshot%packed(pos) + block(row, col)
                  IF (odd > 0) THEN
                     snapshot%packed(odd) = snapshot%packed(odd) + sense*block(row, col)
                     odd = odd + 1
                  END IF
                  pos = pos + 1
               END DO
            END DO
         END DO
      ELSE
         ALLOCATE (send_values(route%send_first(SIZE(route%send_first)) - 1))
         ALLOCATE (received(route%nvalue))
         send_values(:) = 0.0_dp
!$OMP PARALLEL DO DEFAULT(NONE) SHARED(source, matrix_row, route, send_values) &
!$OMP PRIVATE(iblock, i, block, found, nrow, ncol, pos, row, col, element) SCHEDULE(STATIC)
         DO iblock = 1, SIZE(route%send_entry)
            i = route%send_entry(iblock)
            CALL dbcsr_get_readonly_block_p(source(matrix_row, route%traversal%image(i))%matrix, &
                                            route%traversal%row(i), route%traversal%col(i), block, found)
            IF (.NOT. found) CYCLE
            nrow = route%row_size(route%traversal%row(i))
            ncol = route%col_size(route%traversal%col(i))
            CPASSERT(SIZE(block, 1) == nrow .AND. SIZE(block, 2) == ncol)
            pos = route%send_first(iblock)
            IF (ALLOCATED(route%send_element)) THEN
               DO element = pos, route%send_first(iblock + 1) - 1
                  row = MODULO(route%send_element(element) - 1, nrow) + 1
                  col = (route%send_element(element) - 1)/nrow + 1
                  send_values(element) = block(row, col)
               END DO
               CYCLE
            END IF
            DO col = 1, ncol
               DO row = 1, nrow
                  send_values(pos) = block(row, col)
                  pos = pos + 1
               END DO
            END DO
         END DO
!$OMP END PARALLEL DO
         SELECT CASE (route%exchange)
         CASE (rskp_exchange_tiles)
            CALL world%alltoall(send_values, route%scount(2, :), route%sdisp(2, :), &
                                received, route%rcount(2, :), route%rdisp(2, :))
            IF (.NOT. route%world_target) CALL inter%bcast(received, 0)
         CASE (rskp_exchange_pieces)
            ! Every rank gets its piece of all values, then all ranks exchange their pieces
            ! (see rskp_route_create).
            ALLOCATE (piece(route%piece_size(world%mepos)))
            CALL world%alltoall(send_values, route%scount(2, :), route%sdisp(2, :), &
                                piece, route%rcount(2, :), route%rdisp(2, :))
            CALL world%allgatherv(piece, received, route%piece_size, &
                                  route%piece_first(:world%num_pe - 1))
         CASE (rskp_exchange_slices)
            ! Every rank gets the values of the elements that it transforms.
            ALLOCATE (values_by_rank(SIZE(send_values)))
!$OMP PARALLEL DO DEFAULT(NONE) SHARED(route, send_values, values_by_rank) &
!$OMP PRIVATE(i, pos, first_sent, m) SCHEDULE(STATIC)
            DO i = 1, SIZE(route%send_slice, 2)
               pos = route%send_slice(1, i)
               m = route%send_slice(2, i)
               first_sent = route%send_slice(3, i)
               values_by_rank(first_sent:first_sent + m - 1) = send_values(pos:pos + m - 1)
            END DO
!$OMP END PARALLEL DO
            CALL world%alltoall(values_by_rank, route%scount(2, :), route%sdisp(2, :), &
                                received, route%rcount(2, :), route%rdisp(2, :))
         END SELECT
         BLOCK
            DO iblock = 1, SIZE(route%entry, 2)
               pos = route%transform%fold_map(1, iblock)
               odd = ABS(route%transform%fold_map(2, iblock))
               m = route%first(iblock + 1) - route%first(iblock)
               snapshot%packed(pos:pos + m - 1) = snapshot%packed(pos:pos + m - 1) + &
                                                  received(route%first(iblock):route%first(iblock + 1) - 1)
               IF (odd == 0) CYCLE
               sense = REAL(SIGN(1, route%transform%fold_map(2, iblock)), dp)
               snapshot%packed(odd:odd + m - 1) = snapshot%packed(odd:odd + m - 1) + &
                                                  sense*received(route%first(iblock):route%first(iblock + 1) - 1)
            END DO
         END BLOCK
      END IF
      IF (route%transform%backend == rskp_backend_gemm) THEN
         ALLOCATE (snapshot%active(4, SIZE(route%transform%phase_count, 2)))
         DO g = 1, SIZE(snapshot%active, 2)
            m = route%element_first(g + 1) - route%element_first(g)
            panels = route%transform%phase_count([1, 1, 2, 3], g)
            pos = route%transform%packed_first(g)
            DO i = 1, 4
               snapshot%active(i, g) = ANY(snapshot%packed(pos:pos + m*panels(i) - 1) /= 0.0_dp)
               pos = pos + m*panels(i)
            END DO
         END DO
      END IF
      CALL timestop(handle)

   END SUBROUTINE rskp_capture

! **************************************************************************************************
!> \brief Release one captured row without invalidating other slots or routing.
!> \param snapshot row to clear
! **************************************************************************************************
   SUBROUTINE rskp_values_release(snapshot)

      TYPE(rskp_values_type), INTENT(INOUT)              :: snapshot

      IF (ALLOCATED(snapshot%packed)) DEALLOCATE (snapshot%packed)
      IF (ALLOCATED(snapshot%active)) DEALLOCATE (snapshot%active)
      IF (ALLOCATED(snapshot%fft_values)) DEALLOCATE (snapshot%fft_values)
      NULLIFY (snapshot%source)
      snapshot%matrix_row = 0
      snapshot%mirror_sign = 1

   END SUBROUTINE rskp_values_release

! **************************************************************************************************
!> \brief Release backend-owned geometry and FFT work buffers from a route.
!> \param route route whose backend plan is no longer needed
! **************************************************************************************************
   SUBROUTINE rskp_route_release(route)
      TYPE(rskp_route_type), INTENT(INOUT)               :: route

      CALL cell_to_k_grid_release(route%transform%fft_work)
      IF (ASSOCIATED(route%matrix_struct)) CALL cp_fm_struct_release(route%matrix_struct)
      route = rskp_route_type()
   END SUBROUTINE rskp_route_release

! **************************************************************************************************
!> \brief FFT captured raw-element panels and retain the destination group's k points.
!>        Reuse the sparse route and the dense layout consumed by the batched solvers.
!> \param snapshot packed raw-image panels; without output, its fft_values are allocated and set
!> \param route fixed element/image layout and equivalent target tiles across groups
!> \param xkp full reciprocal grid
!> \param nkp_grid reciprocal-grid dimensions
!> \param kp_dist range of the k points of each group that are computed in this call
!> \param inter communicator joining equivalent FM ranks across groups
!> \param max_bytes soft workspace target, excluding retained inputs and destinations
!> \param output optional final matrix destinations, instead of fft_values of the snapshot
! **************************************************************************************************
   SUBROUTINE cell_to_k_sparse_fft(snapshot, route, xkp, nkp_grid, kp_dist, inter, max_bytes, output)
      TYPE(rskp_values_type), INTENT(INOUT), TARGET      :: snapshot
      TYPE(rskp_route_type), INTENT(INOUT)               :: route
      REAL(KIND=dp), INTENT(IN)                          :: xkp(:, :)
      INTEGER, INTENT(IN)                                :: nkp_grid(3), kp_dist(:, :)
      TYPE(mp_para_env_type), INTENT(IN)                 :: inter
      INTEGER(KIND=int_8), INTENT(IN)                    :: max_bytes
      TYPE(kp_matrix_view_type), INTENT(IN), OPTIONAL    :: output(:)

      COMPLEX(KIND=dp), ALLOCATABLE, TARGET              :: received(:), transformed(:, :, :)
      COMPLEX(KIND=dp), CONTIGUOUS, POINTER              :: canonical(:, :), send(:)
      INTEGER :: element, first, first_group, group, igroup, ik, last, max_nk, max_slice, my_peer, &
         nelem, nk, nlocal, npeers, ntile, offset, slice_first, start, tile_first, tile_last, width
      INTEGER(KIND=int_8)                                :: available, fixed_bytes, ngrid, &
                                                            per_element, workspace_bytes
      INTEGER, ALLOCATABLE                               :: ranges(:, :), rcount(:), rdisp(:), &
                                                            scount(:), sdisp(:), slices(:, :)
      REAL(KIND=dp), CONTIGUOUS, POINTER                 :: values(:, :, :)

      CPASSERT(route%transform%backend == rskp_backend_fft)
      CPASSERT(route%transform%fft_work%regular)
      ngrid = PRODUCT(INT(route%transform%fft_work%nfft, int_8))
      nk = SIZE(xkp, 2)
      npeers = 1
      my_peer = 0
      IF (.NOT. route%world_target) THEN
         npeers = inter%num_pe
         my_peer = inter%mepos
      END IF
      ALLOCATE (ranges(2, npeers))
      ranges(:, 1) = [1, nk]
      IF (.NOT. route%world_target .OR. SIZE(kp_dist, 2) == 1) ranges(:, :) = kp_dist
      nlocal = ranges(2, my_peer + 1) - ranges(1, my_peer + 1) + 1
      IF (PRESENT(output)) THEN
         CPASSERT(SIZE(output) == nlocal)
         DO ik = 1, nlocal
            IF (ASSOCIATED(output(ik)%z)) THEN
               output(ik)%z(:, :) = z_zero
            ELSE
               output(ik)%re(:, :) = 0.0_dp
            END IF
         END DO
      ELSE
         ALLOCATE (snapshot%fft_values(SIZE(route%element_offset, 2), nlocal), source=z_zero)
      END IF
      available = max_bytes
      IF (.NOT. route%world_target) CALL inter%min(available)
      ALLOCATE (scount(npeers), sdisp(npeers), rcount(npeers), rdisp(npeers), slices(2, npeers))
      DO group = 1, npeers
         slices(:, group) = slice_of_elements(SIZE(route%element_offset, 2), npeers, group - 1)
      END DO
      max_slice = MAXVAL(slices(2, :) - slices(1, :) + 1)
      max_nk = MAXVAL(ranges(2, :) - ranges(1, :) + 1)
      ! Each group transforms its slice of the AO elements; one exchange for all atom pairs gives
      ! every group its k range. Several exchanges only if the workspace is too small for one.
      fixed_bytes = 16_int_8*nk + 16_int_8*npeers
      per_element = 16_int_8*nk + 48_int_8*ngrid + 16_int_8*npeers*max_nk
      width = INT(MIN(INT(max_slice, int_8), MAX(1_int_8, (available - fixed_bytes)/per_element), &
                      INT(HUGE(0), int_8)/nk, INT(HUGE(0), int_8)/(INT(npeers, int_8)*max_nk)))
      IF (width == 0 .AND. max_slice > 0) THEN
         CPABORT("Lattice FFT slice exceeds the integer MPI count range")
      END IF
      first_group = 1
      DO element = 0, max_slice - 1, MAX(1, width)
         start = route%slice(1) + element
         ntile = MAX(0, MIN(width, route%slice(2) - start + 1))
         offset = 0
         DO group = 1, npeers
            rcount(group) = nlocal*MAX(0, MIN(width, &
                                              slices(2, group) - slices(1, group) + 1 - element))
            rdisp(group) = offset
            offset = offset + rcount(group)
         END DO
         ALLOCATE (transformed(ntile, 1, nk), source=z_zero)
         ALLOCATE (received(offset))
         workspace_bytes = MIN(fft_batch_bytes, &
                               available - fixed_bytes - 16_int_8*(SIZE(transformed, KIND=int_8) + &
                                                                   SIZE(received, KIND=int_8)))
         ! The atom pairs are ordered by their elements: skip the finished ones, stop after the
         ! last one
         DO igroup = first_group, SIZE(route%block_first) - 1
            IF (route%element_first(igroup) >= start + ntile) EXIT
            IF (route%element_first(igroup + 1) <= start) THEN
               first_group = igroup + 1
               CYCLE
            END IF
            slice_first = MAX(route%element_first(igroup), route%slice(1))
            nelem = MIN(route%element_first(igroup + 1) - 1, route%slice(2)) - slice_first + 1
            tile_first = MAX(slice_first, start)
            tile_last = MIN(slice_first + nelem - 1, start + ntile - 1)
            IF (tile_last < tile_first) CYCLE
            first = route%block_first(igroup)
            last = route%block_first(igroup + 1) - 1
            values(1:nelem, 1:1, 1:last - first + 1) => &
               snapshot%packed(route%transform%packed_first(igroup): &
                               route%transform%packed_first(igroup + 1) - 1)
            ASSOCIATE (rs => values(tile_first - slice_first + 1:tile_last - slice_first + 1, :, :), &
                       kp => transformed(tile_first - start + 1:tile_last - start + 1, :, :))
               IF (ANY(rs /= 0.0_dp)) THEN
                  CALL cell_to_k_grid_fft(rs, route%entry(5:7, route%block_order(first:last)), &
                                          xkp, nkp_grid, kp, require_fft=.TRUE., &
                                          work=route%transform%fft_work, cell_first=first, &
                                          max_workspace_bytes=workspace_bytes)
               END IF
            END ASSOCIATE
         END DO
         send(1:SIZE(transformed)) => transformed
         IF (npeers > 1) THEN
            scount(:) = ntile*(ranges(2, :) - ranges(1, :) + 1)
            sdisp(:) = ntile*(ranges(1, :) - 1)
            CALL inter%alltoall(send, scount, sdisp, received, rcount, rdisp)
         ELSE
            ! the k points of this call, out of all k points
            first = ntile*(ranges(1, 1) - 1)
            received(:) = send(first + 1:first + offset)
         END IF
         DO group = 1, npeers
            ntile = rcount(group)/MAX(1, nlocal)
            IF (ntile == 0) CYCLE
            start = slices(1, group) + element
            canonical(1:ntile, 1:nlocal) => received(rdisp(group) + 1:rdisp(group) + rcount(group))
            DO ik = 1, nlocal
               IF (PRESENT(output)) THEN
                  CALL cell_to_k_scatter(canonical(:, ik), start, route, snapshot%mirror_sign, &
                                         output(ik))
               ELSE
                  snapshot%fft_values(start:start + ntile - 1, ik) = canonical(:, ik)
               END IF
            END DO
         END DO
         DEALLOCATE (transformed, received)
      END DO
   END SUBROUTINE cell_to_k_sparse_fft

! **************************************************************************************************
!> \brief Scatter canonical element tiles into caller-owned dense destinations.
!>        The caller clears the destinations once.
!> \param values canonical elements of one k point
!> \param first_element first canonical element in the route
!> \param route immutable destination offsets
!> \param mirror_sign transpose parity
!> \param output destination view of this k point
! **************************************************************************************************
   SUBROUTINE cell_to_k_scatter(values, first_element, route, mirror_sign, output)
      COMPLEX(KIND=dp), INTENT(IN)                       :: values(:)
      INTEGER, INTENT(IN)                                :: first_element
      TYPE(rskp_route_type), INTENT(IN)                  :: route
      INTEGER, INTENT(IN)                                :: mirror_sign
      TYPE(kp_matrix_view_type), INTENT(IN)              :: output

      COMPLEX(KIND=dp), CONTIGUOUS, POINTER              :: dense(:)
      INTEGER                                            :: element, i
      INTEGER(KIND=int_8)                                :: dest
      REAL(KIND=dp), CONTIGUOUS, POINTER                 :: re(:)

      IF (ASSOCIATED(output%z)) THEN
         dense(1:SIZE(output%z, KIND=int_8)) => output%z
!$OMP SIMD PRIVATE(element,dest)
         DO i = 1, SIZE(values)
            element = first_element + i - 1
            dest = route%element_offset(1, element)
            IF (dest > 0) dense(dest) = values(i)
            dest = route%element_offset(2, element)
            IF (dest > 0) dense(dest) = REAL(mirror_sign, dp)*CONJG(values(i))
         END DO
      ELSE
         re(1:SIZE(output%re, KIND=int_8)) => output%re
!$OMP SIMD PRIVATE(element,dest)
         DO i = 1, SIZE(values)
            element = first_element + i - 1
            dest = route%element_offset(1, element)
            IF (dest > 0) re(dest) = REAL(values(i), dp)
            dest = route%element_offset(2, element)
            IF (dest > 0) re(dest) = REAL(mirror_sign, dp)*REAL(values(i), dp)
         END DO
      END IF
   END SUBROUTINE cell_to_k_scatter

! **************************************************************************************************
!> \brief Fix parity panels per canonical atom pair and cache their shared phases.
!>        Reserve one complex worker and caller-specified retained output storage.
!>        Oversized tables use the same contraction kernel with tile-local phases.
!> \param plan geometry-only dictionary and optional immutable phase table
!> \param translations signed image translations
!> \param group_first boundaries of canonical AO groups in order
!> \param order image permutation grouped by canonical AO pair
!> \param element_first cumulative row counts of the packed group panels
!> \param xkp fixed group-local reciprocal coordinates
!> \param max_bytes shared-phase and worker/output-workspace budget
!> \param output_bytes workspace reserved for retained output tiles
! **************************************************************************************************
   SUBROUTINE cell_to_k_phase_prepare(plan, translations, group_first, order, element_first, xkp, max_bytes, output_bytes)
      TYPE(rskp_backend_plan_type), INTENT(INOUT)        :: plan
      INTEGER, INTENT(IN)                                :: translations(:, :), group_first(:), &
                                                            order(:), element_first(:)
      REAL(KIND=dp), INTENT(IN)                          :: xkp(:, :)
      INTEGER(KIND=int_8), INTENT(IN)                    :: max_bytes, output_bytes

      COMPLEX(KIND=dp)                                   :: phase
      INTEGER                                            :: c, first, g, i, iblock, ik, j, m, n, &
                                                            nfold, nk, npair, nr, nsingle, pos
      INTEGER(KIND=int_8)                                :: cache_bytes, minimum_bytes
      INTEGER, ALLOCATABLE                               :: cells(:, :), classes(:), &
                                                            global_class(:), local_class(:), &
                                                            slots(:)
      LOGICAL, ALLOCATABLE                               :: members(:, :)
      REAL(KIND=dp)                                      :: arg

      CALL rskp_image_classes(translations, classes, plan%phase_cells)
      n = SIZE(group_first) - 1
      ALLOCATE (plan%phase_count(3, n), plan%phase_first(n + 1), plan%packed_first(n + 1), &
                plan%phase_index(SIZE(classes)), plan%fold_map(2, SIZE(classes)))
      plan%fold_map = 0
      plan%phase_first(1) = 1
      plan%packed_first(1) = 1
      plan%max_per_k = 0_int_8
      DO g = 1, n
         first = group_first(g)
         CALL rskp_image_classes(translations(:, order(first:group_first(g + 1) - 1)), &
                                 local_class, cells)
         ALLOCATE (members(2, SIZE(cells, 2)), slots(SIZE(cells, 2)), global_class(SIZE(cells, 2)))
         members = .FALSE.
         DO i = 1, SIZE(local_class)
            c = local_class(i)
            IF (c == 0) CYCLE
            members(MERGE(1, 2, c > 0), ABS(c)) = .TRUE.
            iblock = order(first + i - 1)
            global_class(ABS(c)) = ABS(classes(iblock))
         END DO
         npair = COUNT(ALL(members, DIM=1))
         nsingle = SIZE(cells, 2) - npair
         plan%phase_count(:, g) = [npair, nsingle, MERGE(1, 0, ANY(local_class == 0))]
         i = 0
         j = 0
         DO c = 1, SIZE(cells, 2)
            IF (ALL(members(:, c))) THEN
               i = i + 1
               slots(c) = i
               plan%phase_index(plan%phase_first(g) + i - 1) = global_class(c)
            ELSE
               j = j + 1
               slots(c) = 2*npair + j
               plan%phase_index(plan%phase_first(g) + npair + j - 1) = MERGE(1, -1, members(1, c))*global_class(c)
            END IF
         END DO
         m = element_first(g + 1) - element_first(g)
         nfold = 2*npair + nsingle + plan%phase_count(3, g)
         plan%phase_first(g + 1) = plan%phase_first(g) + npair + nsingle
         IF (INT(plan%packed_first(g), int_8) + INT(m, int_8)*nfold > HUGE(m)) THEN
            CPABORT("R-to-K folded panel offsets exceed the integer range")
         END IF
         plan%packed_first(g + 1) = plan%packed_first(g) + m*nfold
         plan%max_per_k = MAX(plan%max_per_k, INT(m, int_8) + MAX(npair, nsingle))
         DO i = 1, SIZE(local_class)
            iblock = order(first + i - 1)
            c = local_class(i)
            pos = nfold
            IF (c /= 0) pos = slots(ABS(c))
            plan%fold_map(1, iblock) = plan%packed_first(g) + (pos - 1)*m
            IF (c == 0) CYCLE
            IF (ALL(members(:, ABS(c)))) THEN
               plan%fold_map(2, iblock) = SIGN(plan%packed_first(g) + (npair + pos - 1)*m, c)
            END IF
         END DO
         DEALLOCATE (members, slots, global_class)
      END DO

      nr = SIZE(plan%phase_cells, 2)
      nk = SIZE(xkp, 2)
      cache_bytes = 16_int_8*nr*nk
      minimum_bytes = 16_int_8*plan%max_per_k + output_bytes
      IF (cache_bytes + minimum_bytes > max_bytes) RETURN
      ALLOCATE (plan%phases(nr, nk, 2))
      DO ik = 1, nk
!$OMP SIMD PRIVATE(arg,phase)
         DO i = 1, nr
            arg = twopi*DOT_PRODUCT(REAL(plan%phase_cells(:, i), dp), xkp(:, ik))
            phase = EXP(CMPLX(0.0_dp, arg, KIND=dp))
            plan%phases(i, ik, 1) = REAL(phase, dp)
            plan%phases(i, ik, 2) = AIMAG(phase)
         END DO
      END DO
   END SUBROUTINE cell_to_k_phase_prepare

! **************************************************************************************************
!> \brief Prepare the selected R-to-K backend plan once for a fixed route.
!>        Both backends retain their geometry with the route; the snapshots then
!>        provide only values and use the common evaluate interface.
!> \param route fixed sparse AO route and backend workspace
!> \param xkp reciprocal coordinates for the route's k-point domain
!> \param nkp_grid regular-grid dimensions required by the FFT backend
!> \param max_bytes phase-cache budget for the GEMM backend
! **************************************************************************************************
   SUBROUTINE cell_to_k_backend_prepare(route, xkp, nkp_grid, max_bytes)
      TYPE(rskp_route_type), INTENT(INOUT)               :: route
      REAL(KIND=dp), INTENT(IN)                          :: xkp(:, :)
      INTEGER, INTENT(IN)                                :: nkp_grid(3)
      INTEGER(KIND=int_8), INTENT(IN)                    :: max_bytes

      SELECT CASE (route%transform%backend)
      CASE (rskp_backend_gemm)
         CALL cell_to_k_phase_prepare(route%transform, route%entry(5:7, :), route%block_first, route%block_order, &
                                      route%element_first, xkp, max_bytes, &
                                      32_int_8*route%matrix_struct%local_leading_dimension*MAX(1, route%ncol))
      CASE (rskp_backend_fft)
         CALL cell_to_k_grid_prepare(route%transform%fft_work, route%entry(5:7, route%block_order), xkp, nkp_grid)
         IF (.NOT. route%transform%fft_work%regular) THEN
            CPABORT("Forced lattice FFT needs a supported regular grid or subset")
         END IF
      CASE DEFAULT
         CPABORT("Unknown R-to-K backend")
      END SELECT
   END SUBROUTINE cell_to_k_backend_prepare

! **************************************************************************************************
!> \brief Contract parity-folded pairs and concatenate phases for unpaired translations.
!> \param packed immutable parity panels of one AO group
!> \param plan phase dictionary shared by the FM and DBCSR adapters
!> \param igroup canonical atom-pair group
!> \param xkp k coordinates for this tile
!> \param first_k first index in the route-local phase table
!> \param factors cosine columns followed by optional sine columns
!> \param RESULT real columns followed by optional imaginary columns
!> \param active nonzero even, odd, single and origin panels, determined at capture
! **************************************************************************************************
   SUBROUTINE cell_to_k_block_gemm(packed, plan, igroup, xkp, first_k, factors, RESULT, active)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN), TARGET      :: packed(:)
      TYPE(rskp_backend_plan_type), INTENT(IN)           :: plan
      INTEGER, INTENT(IN)                                :: igroup
      REAL(KIND=dp), INTENT(IN)                          :: xkp(:, :)
      INTEGER, INTENT(IN)                                :: first_k
      REAL(KIND=dp), CONTIGUOUS, INTENT(OUT)             :: factors(:, :), RESULT(:, :)
      LOGICAL, INTENT(IN)                                :: active(4)

      INTEGER                                            :: first, i, ik, nactive, nelem, nk, npair, &
                                                            nsingle, pass, phase, start
      LOGICAL                                            :: use_cosine, use_sine
      REAL(KIND=dp)                                      :: arg, beta(2)
      REAL(KIND=dp), CONTIGUOUS, POINTER                 :: values(:, :), values_im(:, :)

      nelem = SIZE(RESULT, 1)
      nk = SIZE(xkp, 2)
      CPASSERT(SIZE(RESULT, 2) == nk .OR. SIZE(RESULT, 2) == 2*nk)
      npair = plan%phase_count(1, igroup)
      nsingle = plan%phase_count(2, igroup)
      first = plan%phase_first(igroup)
      start = 1
      IF (ALLOCATED(plan%phases)) THEN
         CPASSERT(first_k >= 1 .AND. first_k + nk - 1 <= SIZE(plan%phases, 2))
      END IF
      beta = 0.0_dp
      DO pass = 1, 2
         nactive = MERGE(npair, nsingle, pass == 1)
         IF (nactive == 0) CYCLE
         use_cosine = MERGE(active(1), active(3), pass == 1)
         use_sine = SIZE(RESULT, 2) == 2*nk .AND. MERGE(active(2), active(3), pass == 1)
         IF (.NOT. (use_cosine .OR. use_sine)) THEN
            start = start + nelem*nactive*MERGE(2, 1, pass == 1)
            first = first + nactive
            CYCLE
         END IF
         DO ik = 1, nk
            DO i = 1, nactive
               phase = plan%phase_index(first + i - 1)
               IF (ALLOCATED(plan%phases)) THEN
                  IF (use_cosine) factors(i, ik) = plan%phases(ABS(phase), first_k + ik - 1, 1)
                  IF (use_sine) THEN
                     factors(i, nk + ik) = REAL(SIGN(1, phase), dp)*plan%phases(ABS(phase), first_k + ik - 1, 2)
                  END IF
               ELSE
                  arg = twopi*DOT_PRODUCT(REAL(plan%phase_cells(:, ABS(phase)), dp), xkp(:, ik))
                  IF (use_cosine) factors(i, ik) = COS(arg)
                  IF (use_sine) factors(i, nk + ik) = REAL(SIGN(1, phase), dp)*SIN(arg)
               END IF
            END DO
         END DO
         values(1:nelem, 1:nactive) => packed(start:start + nelem*nactive - 1)
         IF (pass == 1) THEN
            start = start + nelem*npair
            IF (active(1)) THEN
               CALL rskp_gemm_contract(nelem, npair, nk, values, factors(:, 1:nk), RESULT(:, 1:nk), 0.0_dp)
               beta(1) = 1.0_dp
            END IF
            IF (SIZE(RESULT, 2) == 2*nk .AND. active(2)) THEN
               values_im(1:nelem, 1:npair) => packed(start:start + nelem*npair - 1)
               CALL rskp_gemm_contract(nelem, npair, nk, values_im, factors(:, nk + 1:2*nk), &
                                       RESULT(:, nk + 1:2*nk), 0.0_dp)
               beta(2) = 1.0_dp
            END IF
            start = start + nelem*npair
         ELSE
            IF (SIZE(RESULT, 2) == 2*nk .AND. beta(1) == beta(2)) THEN
               CALL rskp_gemm_contract(nelem, nsingle, 2*nk, values, factors, RESULT, beta(1))
            ELSE
               CALL rskp_gemm_contract(nelem, nsingle, nk, values, factors(:, 1:nk), RESULT(:, 1:nk), beta(1))
               IF (SIZE(RESULT, 2) == 2*nk) THEN
                  CALL rskp_gemm_contract(nelem, nsingle, nk, values, factors(:, nk + 1:2*nk), &
                                          RESULT(:, nk + 1:2*nk), beta(2))
               END IF
            END IF
            beta = 1.0_dp
            start = start + nelem*nsingle
         END IF
         first = first + nactive
      END DO
      IF (beta(1) == 0.0_dp) RESULT(:, 1:nk) = 0.0_dp
      IF (SIZE(RESULT, 2) == 2*nk .AND. beta(2) == 0.0_dp) RESULT(:, nk + 1:2*nk) = 0.0_dp
      IF (active(4)) THEN
         DO ik = 1, nk
            RESULT(:, ik) = RESULT(:, ik) + packed(start:start + nelem - 1)
         END DO
      END IF
   END SUBROUTINE cell_to_k_block_gemm

! **************************************************************************************************
!> \brief Bound worker scratch and output tiles for either prepared backend.
!>        Packed input belongs to the snapshot and is shared by every k tile.
!> \param route borrowed local AO-element layout
!> \param nk local k-point count
!> \param ncomp contraction components for preallocated outputs (two for a complex output)
!> \param nworkers requested workers, reduced to fit the workspace
!> \param nmatrices retained complex operator tiles; zero writes existing matrix views
!> \param max_bytes shared-phase, worker-scratch and output-tile budget
!> \param width k points per worker
!> \param work_size real scratch elements per worker
! **************************************************************************************************
   SUBROUTINE rskp_batch_size(route, nk, ncomp, nworkers, nmatrices, max_bytes, width, work_size)
      TYPE(rskp_route_type), INTENT(IN)                  :: route
      INTEGER, INTENT(IN)                                :: nk, ncomp
      INTEGER, INTENT(INOUT)                             :: nworkers
      INTEGER, INTENT(IN)                                :: nmatrices
      INTEGER(KIND=int_8), INTENT(IN)                    :: max_bytes
      INTEGER, INTENT(OUT)                               :: width
      INTEGER(KIND=int_8), INTENT(OUT)                   :: work_size

      INTEGER                                            :: nc
      INTEGER(KIND=int_8)                                :: available_bytes, output_bytes, &
                                                            per_k_bytes

      CPASSERT(nworkers > 0 .AND. nk > 0 .AND. nmatrices >= 0)
      available_bytes = max_bytes
      IF (ALLOCATED(route%transform%phases)) THEN
         available_bytes = available_bytes - 8_int_8*SIZE(route%transform%phases, KIND=int_8)
      END IF
      output_bytes = 16_int_8*nmatrices*route%matrix_struct%local_leading_dimension*MAX(1, route%ncol)
      nc = 2
      IF (nmatrices == 0) nc = ncomp
      per_k_bytes = MAX(1_int_8, 8_int_8*nc*route%transform%max_per_k + output_bytes)
      nworkers = MIN(nworkers, nk)
      nworkers = MIN(nworkers, INT(MAX(1_int_8, available_bytes/per_k_bytes)))
      width = INT(MIN(INT(nk, int_8), MAX(1_int_8, available_bytes/(nworkers*per_k_bytes))))
      width = MIN(width, (nk + nworkers - 1)/nworkers)
      work_size = INT(nc, int_8)*width*route%transform%max_per_k
   END SUBROUTINE rskp_batch_size

! **************************************************************************************************
!> \brief Assemble a local complex operator tile directly from packed sparse inputs.
!> \param snapshot immutable BLAS-layout input values
!> \param route borrowed local AO-element layout
!> \param xkp coordinates for this k tile
!> \param first_k first index in the route-local phase table
!> \param work caller-owned real phase and result scratch
!> \param output destination views for this k-point tile
! **************************************************************************************************
   SUBROUTINE cell_to_k_gemm_batch(snapshot, route, xkp, first_k, work, output)
      TYPE(rskp_values_type), INTENT(IN), TARGET         :: snapshot
      TYPE(rskp_route_type), INTENT(IN)                  :: route
      REAL(KIND=dp), INTENT(IN)                          :: xkp(:, :)
      INTEGER, INTENT(IN)                                :: first_k
      REAL(KIND=dp), CONTIGUOUS, INTENT(INOUT), TARGET   :: work(:)
      TYPE(kp_matrix_view_type), INTENT(IN)              :: output(:)

      COMPLEX(KIND=dp)                                   :: value
      COMPLEX(KIND=dp), CONTIGUOUS, POINTER              :: complex_values(:)
      INTEGER                                            :: element, first, igroup, j, nc, nelem, &
                                                            nphase, width
      INTEGER(KIND=int_8)                                :: dest, nfactor
      REAL(KIND=dp), CONTIGUOUS, POINTER                 :: factors(:, :), real_values(:), &
                                                            RESULT(:, :)

      CPASSERT(route%transform%backend == rskp_backend_gemm)
      width = SIZE(xkp, 2)
      IF (width == 0) RETURN
      nc = MERGE(2, 1, ASSOCIATED(output(1)%z))
      DO igroup = 1, SIZE(route%transform%phase_count, 2)
         first = route%element_first(igroup)
         nelem = route%element_first(igroup + 1) - first
         IF (nelem == 0) CYCLE
         IF (.NOT. ANY(snapshot%active(:, igroup))) CYCLE
         nphase = MAXVAL(route%transform%phase_count(1:2, igroup))
         nfactor = INT(nc, int_8)*nphase*width
         CPASSERT(SIZE(work, KIND=int_8) >= nfactor + INT(nc, int_8)*nelem*width)
         factors(1:nphase, 1:nc*width) => work(1:nfactor)
         RESULT(1:nelem, 1:nc*width) => work(nfactor + 1:nfactor + INT(nc, int_8)*nelem*width)
         CALL cell_to_k_block_gemm(snapshot%packed(route%transform%packed_first(igroup): &
                                                   route%transform%packed_first(igroup + 1) - 1), &
                                   route%transform, igroup, xkp, first_k, factors, RESULT, snapshot%active(:, igroup))
         DO j = 1, width
            IF (ASSOCIATED(output(j)%z)) THEN
               complex_values(1:SIZE(output(j)%z, KIND=int_8)) => output(j)%z
!$OMP SIMD PRIVATE(dest,value)
               DO element = first, route%element_first(igroup + 1) - 1
                  value = CMPLX(RESULT(element - first + 1, j), RESULT(element - first + 1, width + j), KIND=dp)
                  dest = route%element_offset(1, element)
                  IF (dest > 0) complex_values(dest) = value
                  dest = route%element_offset(2, element)
                  IF (dest > 0) complex_values(dest) = REAL(snapshot%mirror_sign, dp)*CONJG(value)
               END DO
            ELSE
               real_values(1:SIZE(output(j)%re, KIND=int_8)) => output(j)%re
!$OMP SIMD PRIVATE(dest)
               DO element = first, route%element_first(igroup + 1) - 1
                  dest = route%element_offset(1, element)
                  IF (dest > 0) real_values(dest) = RESULT(element - first + 1, j)
                  dest = route%element_offset(2, element)
                  IF (dest > 0) real_values(dest) = REAL(snapshot%mirror_sign, dp)*RESULT(element - first + 1, j)
               END DO
            END IF
         END DO
      END DO
   END SUBROUTINE cell_to_k_gemm_batch

! **************************************************************************************************
!> \brief Evaluate a k-point tile through the selected prepared R-to-K backend.
!>        GEMM contracts the retained real-space panel; FFT returns a slice of
!>        the canonical reciprocal-space snapshot materialized during capture.
!> \param snapshot backend input or prepared reciprocal-space values
!> \param route fixed sparse layout and backend plan
!> \param xkp reciprocal coordinates for this k tile
!> \param first_local first k index in the route-local domain
!> \param work caller-owned GEMM scratch; unused by the FFT backend
!> \param output destination views for this k-point tile
! **************************************************************************************************
   SUBROUTINE cell_to_k_backend_evaluate_batch(snapshot, route, xkp, first_local, work, output)
      TYPE(rskp_values_type), INTENT(IN), TARGET         :: snapshot
      TYPE(rskp_route_type), INTENT(IN)                  :: route
      REAL(KIND=dp), INTENT(IN)                          :: xkp(:, :)
      INTEGER, INTENT(IN)                                :: first_local
      REAL(KIND=dp), CONTIGUOUS, INTENT(INOUT), TARGET   :: work(:)
      TYPE(kp_matrix_view_type), INTENT(IN)              :: output(:)

      INTEGER                                            :: j, width

      width = SIZE(xkp, 2)
      CPASSERT(SIZE(output) == width)
      DO j = 1, width
         CPASSERT(cp_fm_struct_equivalent(output(j)%matrix_struct, route%matrix_struct))
         IF (ASSOCIATED(output(j)%z)) THEN
            output(j)%z(:, :) = z_zero
         ELSE
            output(j)%re(:, :) = 0.0_dp
         END IF
      END DO
      SELECT CASE (route%transform%backend)
      CASE (rskp_backend_gemm)
         CALL cell_to_k_gemm_batch(snapshot, route, xkp, first_local, work, output)
      CASE (rskp_backend_fft)
         CPASSERT(ALLOCATED(snapshot%fft_values))
         CPASSERT(first_local >= 1)
         CPASSERT(first_local + width - 1 <= SIZE(snapshot%fft_values, 2))
         DO j = 1, width
            CALL cell_to_k_scatter(snapshot%fft_values(:, first_local + j - 1), 1, route, &
                                   snapshot%mirror_sign, output(j))
         END DO
      CASE DEFAULT
         CPABORT("Unknown R-to-K backend")
      END SELECT
   END SUBROUTINE cell_to_k_backend_evaluate_batch

! **************************************************************************************************
!> \brief Tabulate distinct absolute translation coordinates for the local k points.
!>        All AO pairs share these unweighted phases. Zero coordinates are exact;
!>        negative coordinates use the same cosine and the opposite sine.
!> \param table owned axis-coordinate dictionary and phases
!> \param cells globally available image translations
!> \param xkp local contribution coordinates
!> \param nworkers maximum number of OpenMP workers
! **************************************************************************************************
   SUBROUTINE k_grid_to_cell_phase_prepare(table, cells, xkp, nworkers)
      TYPE(k_grid_to_cell_phase_type), INTENT(OUT)       :: table
      INTEGER, INTENT(IN)                                :: cells(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: xkp(:, :)
      INTEGER, INTENT(IN)                                :: nworkers

      COMPLEX(KIND=dp)                                   :: phase
      INTEGER                                            :: axis, i, k, n, nk, pos
      INTEGER, ALLOCATABLE                               :: coordinates(:, :), COUNT(:), &
                                                            direction(:), order(:), values(:)
      REAL(KIND=dp)                                      :: arg

      CPASSERT(SIZE(cells, 1) == 3 .AND. SIZE(xkp, 1) == 3)
      CPASSERT(nworkers > 0)
      n = SIZE(cells, 2) + 1
      nk = SIZE(xkp, 2)
      ALLOCATE (coordinates(3, n), COUNT(3), values(n), order(n))
      DO axis = 1, 3
         values(1) = 0
         values(2:n) = ABS(cells(axis, :))
         CALL sort(values, n, order)
         COUNT(axis) = 0
         DO i = 1, n
            IF (i > 1) THEN
               IF (values(i) == values(i - 1)) CYCLE
            END IF
            COUNT(axis) = COUNT(axis) + 1
            coordinates(axis, COUNT(axis)) = values(i)
         END DO
         table%first(axis + 1) = table%first(axis) + COUNT(axis)
      END DO
      n = SUM(count)
      ALLOCATE (table%coordinate(n), direction(n), table%cosine(nk, n), table%sine(nk, n))
      DO axis = 1, 3
         pos = table%first(axis)
         table%coordinate(pos:pos + COUNT(axis) - 1) = coordinates(axis, 1:COUNT(axis))
         direction(pos:pos + COUNT(axis) - 1) = axis
      END DO
!$OMP PARALLEL DEFAULT(NONE) NUM_THREADS(MIN(nworkers,MAX(1,nk))) IF(MIN(nworkers,MAX(1,nk)) > 1) &
!$OMP SHARED(table,xkp,direction,n,nk) PRIVATE(i,k,arg,phase)
!$OMP DO COLLAPSE(2) SCHEDULE(STATIC)
      DO i = 1, n
         DO k = 1, nk
            IF (table%coordinate(i) == 0) THEN
               table%cosine(k, i) = 1.0_dp
               table%sine(k, i) = 0.0_dp
            ELSE
               arg = twopi*REAL(table%coordinate(i), dp)*xkp(direction(i), k)
               phase = EXP(CMPLX(0.0_dp, arg, KIND=dp))
               table%cosine(k, i) = REAL(phase, dp)
               table%sine(k, i) = AIMAG(phase)
            END IF
         END DO
      END DO
!$OMP END DO NOWAIT
!$OMP END PARALLEL
   END SUBROUTINE k_grid_to_cell_phase_prepare

! **************************************************************************************************
!> \brief Gather one local Bloch block in the target orientation for GEMM or FFT.
!> \param source borrowed matrix for one k point and spin
!> \param tile local row and column intervals by atom
!> \param block source pair, gauge and rotations
!> \param block_shape target AO block dimensions
!> \param xkp coordinates of the star member
!> \param packed flattened real and optional imaginary columns
!> \param work reusable rotation buffer private to the calling thread
! **************************************************************************************************
   SUBROUTINE pack_density_block(source, tile, block, block_shape, xkp, packed, work)
      TYPE(kp_matrix_view_type), INTENT(IN)              :: source
      INTEGER, INTENT(IN)                                :: tile(:, :)
      TYPE(k_grid_to_cell_block_type), INTENT(IN)        :: block
      INTEGER, INTENT(IN)                                :: block_shape(2)
      REAL(dp), INTENT(IN)                               :: xkp(3)
      REAL(dp), INTENT(OUT)                              :: packed(:, :)
      REAL(dp), ALLOCATABLE, INTENT(INOUT)               :: work(:)

      INTEGER                                            :: first, i, j, last, nrow, offset(2), &
                                                            pair(2), pos, start
      REAL(dp)                                           :: gauge(2, 2), imag_part, real_part
      TYPE(cp_fm_struct_type), POINTER                   :: fms

      packed(:, :) = 0.0_dp
      pair = block%pair
      IF (pair(1) == 0) RETURN
      offset = block%offset
      nrow = MERGE(block_shape(2), block_shape(1), block%trans)
      first = tile(1, pair(1))
      last = tile(2, pair(1))
      IF (first > last) RETURN
      fms => source%matrix_struct
      DO j = tile(3, pair(2)), tile(4, pair(2))
         start = (fms%col_indices(j) - offset(2))*nrow + 1 - offset(1)
         IF (fms%row_indices(last) - fms%row_indices(first) == last - first) THEN
            pos = start + fms%row_indices(first)
            IF (ASSOCIATED(source%z)) THEN
               DO i = first, last
                  packed(pos + i - first, 1) = REAL(source%z(i, j), dp)
                  packed(pos + i - first, 2) = AIMAG(source%z(i, j))
               END DO
            ELSE
               packed(pos:pos + last - first, 1) = source%re(first:last, j)
            END IF
         ELSE
            DO i = first, last
               pos = start + fms%row_indices(i)
               IF (ASSOCIATED(source%z)) THEN
                  packed(pos, 1) = REAL(source%z(i, j), dp)
                  packed(pos, 2) = AIMAG(source%z(i, j))
               ELSE
                  packed(pos, 1) = source%re(i, j)
               END IF
            END DO
         END IF
      END DO

      IF (.NOT. ASSOCIATED(block%left)) RETURN
      CALL rskp_phase_factors(block%shift, xkp, block%time_reversal, SIZE(packed, 2) == 1, gauge)
      IF (block%trans) gauge(2, :) = -gauge(2, :)
      IF (SIZE(packed, 2) == 1) THEN
         packed(:, 1) = gauge(1, 1)*packed(:, 1)
      ELSE
         DO i = 1, SIZE(packed, 1)
            real_part = packed(i, 1)
            imag_part = packed(i, 2)
            packed(i, 1) = gauge(1, 1)*real_part + gauge(1, 2)*imag_part
            packed(i, 2) = gauge(2, 1)*real_part + gauge(2, 2)*imag_part
         END DO
      END IF
      IF (.NOT. ALLOCATED(work)) ALLOCATE (work(SIZE(packed, 1)))
      DO j = 1, SIZE(packed, 2)
         CALL rotate_density_columns(packed(:, j), block%left, block%trans, work)
         CALL rotate_density_columns(work, block%right, .FALSE., packed(:, j))
      END DO
   END SUBROUTINE pack_density_block

! **************************************************************************************************
!> \brief Transform a regular subset of star members in the common target AO basis.
!> \param source borrowed local matrices by k point and spin
!> \param tiles local FM intervals by atom, k point and spin
!> \param ikp_index local source indices
!> \param xkp reciprocal coordinates for these contributions
!> \param weight k-point weights including symmetry multiplicities
!> \param images translations, real multiplicities and imaginary sign sums
!> \param slots operation index of each star member
!> \param blocks source block and rotation for each operation
!> \param block_shape target AO block dimensions
!> \param nkp_grid regular reciprocal-grid dimensions
!> \param sums flattened target blocks by spin
!> \param nworkers maximum number of OpenMP workers
! **************************************************************************************************
   SUBROUTINE k_grid_to_cell_contract_fft(source, tiles, ikp_index, xkp, weight, images, slots, blocks, &
                                          block_shape, nkp_grid, sums, nworkers)
      TYPE(kp_matrix_view_type), INTENT(IN)              :: source(:, :)
      INTEGER, INTENT(IN)                                :: tiles(:, :, :, :), ikp_index(:)
      REAL(dp), CONTIGUOUS, INTENT(IN)                   :: xkp(:, :)
      REAL(dp), INTENT(IN)                               :: weight(:)
      INTEGER, INTENT(IN)                                :: images(:, :), slots(:)
      TYPE(k_grid_to_cell_block_type), INTENT(IN)        :: blocks(0:)
      INTEGER, INTENT(IN)                                :: block_shape(2), nkp_grid(3)
      REAL(dp), INTENT(INOUT)                            :: sums(:, :)
      INTEGER, INTENT(IN)                                :: nworkers

      COMPLEX(dp), ALLOCATABLE                           :: values_k(:, :, :)
      INTEGER                                            :: batch, first, i, ikp, image, ispin, j, &
                                                            k, last, nc, ncell, nelement, nimage, &
                                                            nk, nthreads
      INTEGER, ALLOCATABLE                               :: cells(:, :)
      REAL(dp)                                           :: coeff, mult
      REAL(dp), ALLOCATABLE                              :: elem(:, :), values_rs(:, :, :), work(:)
      TYPE(k_grid_to_cell_work_type)                     :: fft_work

      nk = SIZE(ikp_index)
      nelement = block_shape(1)*block_shape(2)
      nimage = SIZE(images, 2)
      IF (nelement == 0 .OR. nimage == 0 .OR. nk == 0) RETURN
      nc = MERGE(2, 1, ASSOCIATED(source(1, 1)%z))

      ! Gauge, time reversal and transposition are already applied during packing.
      ! Only images with both orientations need an additional sample at -R.
      ncell = nimage
      IF (nc == 2) ncell = ncell + COUNT(ABS(images(5, :)) /= images(4, :))
      ALLOCATE (cells(3, ncell), values_rs(nelement, 1, ncell))
      cells(:, 1:nimage) = images(1:3, :)
      IF (nc == 2) THEN
         j = nimage
         DO image = 1, nimage
            IF (images(5, image) < 0) cells(:, image) = -cells(:, image)
            IF (ABS(images(5, image)) /= images(4, image)) THEN
               j = j + 1
               cells(:, j) = -cells(:, image)
            END IF
         END DO
      END IF

      ! Bound the packed spectrum independently of the lattice FFT workspace.
      batch = INT(MIN(INT(nk, int_8), MAX(1_int_8, fft_batch_bytes/(16_int_8*nelement))))
      ALLOCATE (values_k(nelement, 1, batch))
      DO first = 1, nk, batch
         last = MIN(first + batch - 1, nk)
         CALL k_grid_to_cell_prepare(fft_work, xkp(:, first:last), nkp_grid, cells, &
                                     weights=weight(first:last), allow_incomplete=.TRUE.)
         nthreads = MIN(nworkers, last - first + 1)
         DO ispin = 1, SIZE(source, 2)
!$OMP PARALLEL DEFAULT(NONE) NUM_THREADS(nthreads) IF(nthreads > 1) &
!$OMP SHARED(source,tiles,ikp_index,xkp,slots,blocks,block_shape,values_k,first,last,ispin,nelement,nc) &
!$OMP PRIVATE(ikp,elem,work)
            ALLOCATE (elem(nelement, nc))
!$OMP DO SCHEDULE(STATIC)
            DO k = first, last
               ikp = ikp_index(k)
               CALL pack_density_block(source(ikp, ispin), tiles(:, :, ikp, ispin), blocks(slots(k)), &
                                       block_shape, xkp(:, k), elem, work)
               IF (nc == 1) THEN
                  values_k(:, 1, k - first + 1) = CMPLX(elem(:, 1), 0.0_dp, dp)
               ELSE
                  values_k(:, 1, k - first + 1) = CMPLX(elem(:, 1), elem(:, 2), dp)
               END IF
            END DO
!$OMP END DO NOWAIT
            DEALLOCATE (elem)
            IF (ALLOCATED(work)) DEALLOCATE (work)
!$OMP END PARALLEL
            CALL k_grid_to_cell_execute(fft_work, values_k(:, :, 1:last - first + 1), &
                                        values_real=values_rs, require_fft=.TRUE.)
            j = nimage
            DO image = 1, nimage
               i = (image - 1)*nelement
               mult = REAL(images(4, image), dp)
               IF (nc == 2 .AND. ABS(images(5, image)) /= images(4, image)) THEN
                  j = j + 1
                  coeff = 0.5_dp*(mult - REAL(ABS(images(5, image)), dp))
                  sums(i + 1:i + nelement, ispin) = sums(i + 1:i + nelement, ispin) + coeff*values_rs(:, 1, j)
                  mult = mult - coeff
               END IF
               sums(i + 1:i + nelement, ispin) = sums(i + 1:i + nelement, ispin) + mult*values_rs(:, 1, image)
            END DO
         END DO
         CALL k_grid_to_cell_release(fft_work)
      END DO
   END SUBROUTINE k_grid_to_cell_contract_fft

! **************************************************************************************************
!> \brief Apply a shell-block diagonal AO rotation and store the result transposed.
!>        Two passes give L P R^T using one temporary block. Skip only exact zeros
!>        so rotations within a shell need no numerical screening threshold.
!> \param input flattened input matrix
!> \param rotation left rotation
!> \param trans transpose input before applying the rotation
!> \param output flattened transpose of the rotated matrix
! **************************************************************************************************
   PURE SUBROUTINE rotate_density_columns(input, rotation, trans, output)
      REAL(dp), INTENT(IN)                               :: input(:), rotation(:, :)
      LOGICAL, INTENT(IN)                                :: trans
      REAL(dp), INTENT(OUT)                              :: output(:)

      INTEGER                                            :: first, i, j, last, m, n

      m = SIZE(rotation, 1)
      n = SIZE(input)/m
      output(:) = 0.0_dp
      DO i = 1, m
         first = (i - 1)*n + 1
         last = i*n
         DO j = 1, m
            IF (rotation(i, j) == 0.0_dp) CYCLE
            IF (trans) THEN
               output(first:last) = output(first:last) + rotation(i, j)*input((j - 1)*n + 1:j*n)
            ELSE
               output(first:last) = output(first:last) + rotation(i, j)*input(j::m)
            END IF
         END DO
      END DO
   END SUBROUTINE rotate_density_columns

! **************************************************************************************************
!> \brief Contract one target AO pair across all contributing operations and k points.
!>        Rotate each packed column once, before applying the image-dependent phases.
!> \param source borrowed local matrices by k point and spin
!> \param tiles local FM intervals (first/last row and column) by atom, k point and spin
!> \param ikp_index local source indices for the star members
!> \param xkp reciprocal coordinates for these contributions
!> \param weight original k-point weights, including symmetry multiplicity
!> \param images translations, real multiplicities and imaginary sign sums
!> \param slots operation index of each star member
!> \param blocks source block and rotation for each operation
!> \param block_shape target AO row and column sizes
!> \param phase_table unweighted one-dimensional phases
!> \param sums flattened target blocks by spin, including any FFT contributions
!> \param gemm_ctx worker-owned host GEMM contexts
! **************************************************************************************************
   SUBROUTINE k_grid_to_cell_contract(source, tiles, ikp_index, xkp, weight, images, slots, blocks, &
                                      block_shape, phase_table, sums, gemm_ctx)
      TYPE(kp_matrix_view_type), INTENT(IN)              :: source(:, :)
      INTEGER, INTENT(IN)                                :: tiles(:, :, :, :), ikp_index(:)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: xkp(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: weight(:)
      INTEGER, INTENT(IN)                                :: images(:, :), slots(:)
      TYPE(k_grid_to_cell_block_type), INTENT(IN)        :: blocks(0:)
      INTEGER, INTENT(IN)                                :: block_shape(2)
      TYPE(k_grid_to_cell_phase_type), INTENT(IN)        :: phase_table
      REAL(KIND=dp), INTENT(INOUT)                       :: sums(:, :)
      TYPE(local_gemm_ctxt_type), INTENT(INOUT)          :: gemm_ctx(:)

      INTEGER(KIND=int_8), PARAMETER :: max_scratch_elements = 134217728_int_8, &
         min_scratch_elements = 1048576_int_8, serial_work = 1048576_int_8

      INTEGER :: a, axis, b, batch, c1, c2, column, first, i, ibatch, igroup, ikp, image, irange, &
         ispin, itask, ix, iy, iz, izero, j, k, k1, k2, last, nbatch, nc, nclass, ncolumns, ncos, &
         nelement, ngroup, nimage, nk, nrange, nsine, nspin, nworkers, pos, slot, thread
      INTEGER(KIND=int_8)                                :: batch_elements, scratch_elements
      INTEGER, ALLOCATABLE                               :: cells(:, :), image_class(:), &
                                                            phase_index(:, :), sine_class(:), &
                                                            sine_index(:)
      LOGICAL                                            :: has_zero, real_only
      LOGICAL, ALLOCATABLE                               :: contributes(:, :)
      REAL(KIND=dp)                                      :: beta, cosine_xy, sine, sine_xy, sx, sy, &
                                                            sz
      REAL(KIND=dp), ALLOCATABLE                         :: packed(:, :, :), range_phases(:, :), &
                                                            reduced(:, :, :, :), work(:)

      CPASSERT(SIZE(gemm_ctx) > 0)
      real_only = .NOT. ASSOCIATED(source(1, 1)%z)
      nc = MERGE(1, 2, real_only)
      nspin = SIZE(source, 2)
      CPASSERT(SIZE(xkp, 2) == SIZE(ikp_index) .AND. SIZE(weight) == SIZE(ikp_index))
      CPASSERT(SIZE(phase_table%cosine, 1) == SIZE(ikp_index))
      nelement = block_shape(1)*block_shape(2)
      nimage = SIZE(images, 2)
      IF (nelement == 0 .OR. nimage == 0 .OR. SIZE(ikp_index) == 0) RETURN
      CALL rskp_image_classes(images(1:3, :), image_class, cells)
      nclass = SIZE(cells, 2)
      has_zero = ANY(image_class == 0)
      ! Only classes whose output multiplicities use the imaginary source need sine.
      ALLOCATE (sine_index(nclass), source=0)
      IF (.NOT. real_only) THEN
         DO image = 1, nimage
            i = ABS(image_class(image))
            IF (i > 0 .AND. images(5, image) /= 0) sine_index(i) = 1
         END DO
      END IF
      nsine = 0
      DO i = 1, nclass
         IF (sine_index(i) == 0) CYCLE
         nsine = nsine + 1
         sine_index(i) = nsine
      END DO
      ALLOCATE (phase_index(3, nclass))
      DO image = 1, nclass
         DO axis = 1, 3
            first = phase_table%first(axis)
            last = phase_table%first(axis + 1) - 1
            pos = locate(phase_table%coordinate(first:last), ABS(cells(axis, image)))
            CPASSERT(pos > 0)
            pos = pos + first - 1
            CPASSERT(phase_table%coordinate(pos) == ABS(cells(axis, image)))
            phase_index(axis, image) = pos
         END DO
      END DO
      nk = SIZE(ikp_index)
      ! Output columns: the image classes, the zero cell (phase weight(k)), then the sine columns of the classes
      ncos = nclass + MERGE(1, 0, has_zero)
      izero = nclass + 1
      ncolumns = ncos + nsine
      ! A thread computes a range of at least 16 output columns, so that GEMM stays efficient; small blocks run on one
      ! thread. All threads share one output and one batch of k-points, whose scratch is about 1/8 of the output,
      ! within 8 MiB and 1 GiB (more only when 32 k-points do not fit). With fewer column ranges than threads, the
      ! k-points of a batch are split into groups of at least 16, each with its own output (at most nworkers copies
      ! of the output); the batch then grows within 1 GiB so that every thread gets a group.
      nworkers = SIZE(gemm_ctx)
      IF (INT(nelement, int_8)*INT(ncolumns, int_8)*INT(nk, int_8) < serial_work) nworkers = 1
      nrange = MIN(nworkers, MAX(1, ncolumns/16))
      batch_elements = INT(nc, int_8)*INT(nelement, int_8)*INT(nspin, int_8) + INT(ncolumns, int_8)
      scratch_elements = MIN(max_scratch_elements, MAX(min_scratch_elements, &
                                                       INT(nelement, int_8)*INT(ncolumns, int_8)*INT(nspin, int_8)/8))
      batch = INT(MIN(INT(nk, int_8), MAX(32_int_8, scratch_elements/batch_elements, &
                                          MIN(16_int_8*INT(nworkers/nrange, int_8), &
                                              max_scratch_elements/batch_elements))))
      ! Batches of equal size, so that the last one is not much smaller than the others
      nbatch = (nk - 1)/batch + 1
      batch = (nk - 1)/nbatch + 1
      nbatch = (nk - 1)/batch + 1
      ! Batches and spins in which this rank owns part of the block; the others add nothing
      ALLOCATE (contributes(nbatch, nspin), source=.FALSE.)
      DO ispin = 1, nspin
         DO k = 1, nk
            slot = slots(k)
            a = blocks(slot)%pair(1)
            b = blocks(slot)%pair(2)
            IF (a == 0) CYCLE
            ikp = ikp_index(k)
            IF (tiles(1, a, ikp, ispin) <= tiles(2, a, ikp, ispin) .AND. &
                tiles(3, b, ikp, ispin) <= tiles(4, b, ikp, ispin)) THEN
               contributes((k - 1)/batch + 1, ispin) = .TRUE.
            END IF
         END DO
      END DO
      IF (.NOT. ANY(contributes)) RETURN
      ! Sine column s of the output belongs to the image class sine_class(s)
      ALLOCATE (sine_class(nsine))
      DO image = 1, nclass
         IF (sine_index(image) > 0) sine_class(sine_index(image)) = image
      END DO
      ! A task is a column range and a k group; no group is empty, so the first contributing batch of a spin sets every
      ! output with beta = 0. Every GEMM argument is contiguous, so GEMM works on the arrays in place.
      ngroup = MIN(nworkers/nrange, MAX(1, batch/16))
      ALLOCATE (reduced(nelement, ncolumns, nspin, ngroup), packed(nelement, nc*batch, nspin))
!$OMP PARALLEL DEFAULT(NONE) NUM_THREADS(nworkers) IF(nworkers > 1) &
!$OMP SHARED(source,tiles,ikp_index,xkp,weight,slots,blocks,block_shape, &
!$OMP        nelement,nspin,ncos,izero,ncolumns,nc,nk,batch,cells,sine_class, &
!$OMP        has_zero,phase_table,phase_index,nrange,ngroup, &
!$OMP        reduced,packed,contributes,nbatch,gemm_ctx) &
!$OMP PRIVATE(thread,first,last,image,k,ispin,ikp,column,work, &
!$OMP         i,j,ix,iy,iz,sx,sy,sz,cosine_xy,sine_xy,itask,irange,igroup,c1,c2,k1,k2, &
!$OMP         ibatch,beta,range_phases)
      thread = 1
!$    thread = omp_get_thread_num() + 1
      ALLOCATE (range_phases((batch - 1)/ngroup + 1, (ncolumns - 1)/nrange + 1))
      DO ibatch = 1, nbatch
         first = (ibatch - 1)*batch + 1
         last = MIN(first + batch - 1, nk)
         IF (.NOT. ANY(contributes(ibatch, :))) CYCLE
         ! Gather the locally owned part of the block at every k-point of the batch for all spins and apply its gauge
         ! phase; a shorter last batch is padded with zero columns, so that every GEMM sums over the full batch
!$OMP DO SCHEDULE(STATIC)
         DO k = first, first + batch - 1
            column = k - first + 1
            IF (k > last) THEN
               packed(:, column::batch, :) = 0.0_dp
               CYCLE
            END IF
            ikp = ikp_index(k)
            DO ispin = 1, nspin
               IF (.NOT. contributes(ibatch, ispin)) CYCLE
               CALL pack_density_block(source(ikp, ispin), tiles(:, :, ikp, ispin), blocks(slots(k)), &
                                       block_shape, xkp(:, k), packed(:, column::batch, ispin), work)
            END DO
         END DO
!$OMP END DO
         ! Every task computes the phases of its column range and k group once and uses them for all spins
!$OMP DO SCHEDULE(STATIC)
         DO itask = 0, nrange*ngroup - 1
            irange = MOD(itask, nrange) + 1
            igroup = itask/nrange + 1
            c1 = (irange - 1)*ncolumns/nrange + 1
            c2 = irange*ncolumns/nrange
            k1 = (igroup - 1)*batch/ngroup + 1
            k2 = igroup*batch/ngroup
            ! Phases of the column range: classes (cosine), zero cell (weight), sine columns; zero for padded k-points
            range_phases(:, :) = 0.0_dp
            DO column = c1, c2
               j = column - c1 + 1
               IF (has_zero .AND. column == izero) THEN
                  DO k = first + k1 - 1, MIN(first + k2 - 1, last)
                     range_phases(k - first - k1 + 2, j) = weight(k)
                  END DO
                  CYCLE
               END IF
               image = column
               IF (column > ncos) image = sine_class(column - ncos)
               ix = phase_index(1, image)
               iy = phase_index(2, image)
               iz = phase_index(3, image)
               sx = REAL(SIGN(1, cells(1, image)), dp)
               sy = REAL(SIGN(1, cells(2, image)), dp)
               sz = REAL(SIGN(1, cells(3, image)), dp)
               DO k = first + k1 - 1, MIN(first + k2 - 1, last)
                  cosine_xy = phase_table%cosine(k, ix)*phase_table%cosine(k, iy) - &
                              sx*sy*phase_table%sine(k, ix)*phase_table%sine(k, iy)
                  sine_xy = sx*phase_table%sine(k, ix)*phase_table%cosine(k, iy) + &
                            sy*phase_table%cosine(k, ix)*phase_table%sine(k, iy)
                  IF (column <= ncos) THEN
                     range_phases(k - first - k1 + 2, j) = weight(k)*(cosine_xy*phase_table%cosine(k, iz) - &
                                                                      sine_xy*sz*phase_table%sine(k, iz))
                  ELSE
                     range_phases(k - first - k1 + 2, j) = weight(k)*(sine_xy*phase_table%cosine(k, iz) + &
                                                                      cosine_xy*sz*phase_table%sine(k, iz))
                  END IF
               END DO
            END DO
            DO ispin = 1, nspin
               IF (.NOT. contributes(ibatch, ispin)) CYCLE
               beta = MERGE(1.0_dp, 0.0_dp, ANY(contributes(1:ibatch - 1, ispin)))
               ! Cosine and zero-cell columns use the real source, sine columns the imaginary source
               IF (c1 <= ncos) THEN
                  CALL gemm_ctx(thread)%gemm('N', 'N', nelement, MIN(c2, ncos) - c1 + 1, k2 - k1 + 1, 1.0_dp, &
                                             packed(:, k1:k2, ispin), nelement, range_phases, SIZE(range_phases, 1), &
                                             beta, reduced(:, c1:MIN(c2, ncos), ispin, igroup), nelement)
               END IF
               IF (c2 > ncos) THEN
                  j = MAX(c1, ncos + 1)
                  CALL gemm_ctx(thread)%gemm('N', 'N', nelement, c2 - j + 1, k2 - k1 + 1, 1.0_dp, &
                                             packed(:, batch + k1:batch + k2, ispin), nelement, &
                                             range_phases(:, j - c1 + 1:), SIZE(range_phases, 1), beta, &
                                             reduced(:, j:c2, ispin, igroup), nelement)
               END IF
            END DO
         END DO
!$OMP END DO
      END DO
      ! Sum the outputs of the k groups; a spin without local elements was never set and is skipped
      IF (ngroup > 1) THEN
!$OMP DO SCHEDULE(STATIC) COLLAPSE(2)
         DO ispin = 1, nspin
            DO column = 1, ncolumns
               IF (.NOT. ANY(contributes(:, ispin))) CYCLE
               DO igroup = 2, ngroup
                  reduced(:, column, ispin, 1) = reduced(:, column, ispin, 1) + reduced(:, column, ispin, igroup)
               END DO
            END DO
         END DO
!$OMP END DO
      END IF
      IF (ALLOCATED(work)) DEALLOCATE (work)
      DEALLOCATE (range_phases)
!$OMP END PARALLEL
      DEALLOCATE (packed)
      ! Accumulate directly into the owner batch, without a second image-sized buffer.
!$OMP PARALLEL DO DEFAULT(NONE) COLLAPSE(2) NUM_THREADS(nworkers) IF(nworkers > 1) &
!$OMP SHARED(nspin,nimage,nelement,image_class,images,sine_index,izero,ncos,reduced,sums,contributes) &
!$OMP PRIVATE(i,sine,first,last)
      DO ispin = 1, nspin
         DO image = 1, nimage
            IF (.NOT. ANY(contributes(:, ispin))) CYCLE
            first = (image - 1)*nelement + 1
            last = image*nelement
            i = ABS(image_class(image))
            IF (i == 0) THEN
               sums(first:last, ispin) = sums(first:last, ispin) + REAL(images(4, image), dp)*reduced(:, izero, ispin, 1)
            ELSE
               sums(first:last, ispin) = sums(first:last, ispin) + REAL(images(4, image), dp)*reduced(:, i, ispin, 1)
               IF (sine_index(i) > 0) THEN
                  sine = REAL(images(5, image)*SIGN(1, image_class(image)), dp)
                  sums(first:last, ispin) = sums(first:last, ispin) + sine*reduced(:, ncos + sine_index(i), ispin, 1)
               END IF
            END IF
         END DO
      END DO
!$OMP END PARALLEL DO
   END SUBROUTINE k_grid_to_cell_contract

! **************************************************************************************************
!> \brief Classify translations by +/-R, without assuming operator or k-point symmetry.
!> \param cells integer translations
!> \param classes signed class for each input; zero denotes the origin
!> \param representatives canonical nonzero translations, one per class
! **************************************************************************************************
   SUBROUTINE rskp_image_classes(cells, classes, representatives)
      INTEGER, INTENT(IN)                                :: cells(:, :)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: classes(:), representatives(:, :)

      INTEGER                                            :: d, i, n, nclass
      INTEGER, ALLOCATABLE                               :: first(:), keys(:, :), order(:), sense(:)

      n = SIZE(cells, 2)
      ALLOCATE (keys(3, n), order(n), sense(n), first(n), classes(n))
      DO i = 1, n
         sense(i) = 1
         DO d = 1, 3
            IF (cells(d, i) == 0) CYCLE
            sense(i) = SIGN(1, cells(d, i))
            EXIT
         END DO
         keys(:, i) = sense(i)*cells(:, i)
      END DO
      IF (n > 0) CALL sort(keys, 1, n, 1, 3, order)
      nclass = 0
      DO i = 1, n
         IF (ALL(keys(:, i) == 0)) THEN
            classes(order(i)) = 0
            CYCLE
         END IF
         IF (nclass == 0) THEN
            nclass = 1
            first(nclass) = i
         ELSE IF (ANY(keys(:, i) /= keys(:, first(nclass)))) THEN
            nclass = nclass + 1
            first(nclass) = i
         END IF
         classes(order(i)) = sense(order(i))*nclass
      END DO
      ALLOCATE (representatives(3, nclass))
      representatives(:, :) = keys(:, first(1:nclass))
   END SUBROUTINE rskp_image_classes

! **************************************************************************************************
!> \brief Real two-component representation of the Bloch phase and time reversal.
!> \param shift column-minus-row cell shift with the selected phase direction
!> \param xkp target k-point coordinates
!> \param time_reversal conjugate the source before applying the phase
!> \param real_only reject phases not representable by real wavefunctions
!> \param phase coefficients mapping source [Re,Im] to transformed [Re,Im]
! **************************************************************************************************
   SUBROUTINE rskp_phase_factors(shift, xkp, time_reversal, real_only, phase)
      INTEGER, INTENT(IN)                                :: shift(3)
      REAL(KIND=dp), INTENT(IN)                          :: xkp(3)
      LOGICAL, INTENT(IN)                                :: time_reversal, real_only
      REAL(KIND=dp), INTENT(OUT)                         :: phase(2, 2)

      REAL(KIND=dp)                                      :: arg, cosine, sine

      arg = twopi*(REAL(shift(1), dp)*xkp(1) + REAL(shift(2), dp)*xkp(2) + REAL(shift(3), dp)*xkp(3))
      cosine = COS(arg)
      sine = SIN(arg)
      IF (real_only .AND. ABS(sine) > 1.e-12_dp) THEN
         CALL cp_abort(__LOCATION__, "Real k-point wavefunctions cannot represent symmetry phases")
      END IF
      phase(:, 1) = [cosine, -sine]
      phase(:, 2) = MERGE(-1.0_dp, 1.0_dp, time_reversal)*[sine, cosine]
   END SUBROUTINE rskp_phase_factors

! **************************************************************************************************
!> \brief Allocate a dense work matrix with the requested shape
!> \param work dense work matrix
!> \param nrow number of rows
!> \param ncol number of columns
! **************************************************************************************************
   SUBROUTINE rskp_work_matrix(work, nrow, ncol)

      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(INOUT)                                   :: work
      INTEGER, INTENT(IN)                                :: nrow, ncol

      IF (ALLOCATED(work)) THEN
         IF (SIZE(work, 1) == nrow .AND. SIZE(work, 2) == ncol) RETURN
         DEALLOCATE (work)
      END IF
      ALLOCATE (work(nrow, ncol))

   END SUBROUTINE rskp_work_matrix

END MODULE kpoint_transform
