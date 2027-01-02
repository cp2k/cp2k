!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief GPU batches for numerical RI-RS quadrature. A disabled handle leaves the work to the host.
! **************************************************************************************************
MODULE ri_rs_dlp_gpu
   USE basis_set_types,                 ONLY: gto_basis_set_type
   USE iso_c_binding,                   ONLY: &
        c_associated, c_bool, c_char, c_double, c_int, c_int8_t, c_loc, c_null_ptr, c_ptr, &
        c_size_t, c_sizeof
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE local_gemm_api,                  ONLY: local_gemm_device_bytes
   USE message_passing,                 ONLY: mp_comm_split_type_shared,&
                                              mp_comm_type
   USE offload_api,                     ONLY: offload_get_chosen_device
   USE orbital_pointers,                ONLY: indco,&
                                              ncoset
   USE ri_rs_kp_types,                  ONLY: ao_image_type,&
                                              grid_blocks_type,&
                                              quadrature_block_values_type,&
                                              radial_interpolation_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_dlp_gpu'

   INTEGER, PARAMETER :: max_panel = 16

   TYPE, BIND(C) :: dlp_term
      INTEGER(c_int) :: power(3) = 0, table = 0
      REAL(c_double) :: alpha = 0, weight = 0
   END TYPE dlp_term

   TYPE, BIND(C) :: dlp_basis
      INTEGER(c_int) :: nodes, stride, nraw
      REAL(c_double) :: omega
      TYPE(c_ptr) :: first, gto, raw, nodes_x, moments
   END TYPE dlp_basis

   TYPE, BIND(C) :: dlp_panel
      INTEGER(c_int) :: ng, nl, npoints, count, k, offset
      INTEGER(c_int) :: index(max_panel) = 0
      REAL(c_double) :: center(3, max_panel) = 0.0_dp
      TYPE(c_ptr) :: points, rows, mask = c_null_ptr
   END TYPE dlp_panel

   TYPE :: image_set
      INTEGER :: offset, k
      REAL(dp), ALLOCATABLE :: center(:, :)
      INTEGER, ALLOCATABLE :: active(:)
      TYPE(c_ptr) :: rows
   END TYPE image_set

   TYPE :: atom_data
      TYPE(image_set) :: ao, ri
      TYPE(dlp_basis) :: basis
      TYPE(c_ptr) :: transform
      REAL(dp) :: radius, bound, decay
      LOGICAL, ALLOCATABLE :: present(:, :)
   END TYPE atom_data

   TYPE :: derivative_data
      INTEGER :: workers, nl, ng, nimages
      INTEGER(c_size_t) :: left
      REAL(dp) :: factor, threshold
      TYPE(c_ptr) :: ao, grad, ri
      TYPE(atom_data), ALLOCATABLE :: atoms(:)
   END TYPE derivative_data

   TYPE :: derivative_buffers
      INTEGER :: width
      TYPE(c_ptr) :: points, a, b, products, f, grad, u, maxima, terms, output, mask
      REAL(dp), ALLOCATABLE :: row_max(:)
      INTEGER(c_int8_t), ALLOCATABLE :: selected(:, :)
   END TYPE derivative_buffers

   TYPE, PUBLIC :: dlp_gpu_type
      PRIVATE
      TYPE(c_ptr) :: handle = c_null_ptr
      TYPE(derivative_data), ALLOCATABLE :: data
      TYPE(derivative_buffers), ALLOCATABLE :: work
   CONTAINS
      PROCEDURE :: active
   END TYPE dlp_gpu_type

   PUBLIC :: prepare_fit, compute_field, queue_potential, integrate_block, finish_fit, &
             prepare_derivatives, register_atom, start_worker, compute_cube, finish_worker, &
             finish_derivatives, report_dlp, dlp_budget

#if defined(__OFFLOAD_GEMM) && (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
   ! Host descriptors mirror ri_rs_dlp_gpu.cu. Only the cache and point map
   ! persist across quadrature blocks, whose field may be noncontiguous.
   TYPE, BIND(C) :: dlp_batch_config
      INTEGER(c_int) :: nl = 0, np = 0, ng = 0, nblocks = 0, slots = 0
      INTEGER(c_size_t) :: images = 0, nout = 0, workspace = 0, budget = 0
      REAL(c_double) :: threshold = 0, weight = 0
      TYPE(c_ptr) :: first = c_null_ptr, indices = c_null_ptr, points = c_null_ptr
      TYPE(c_ptr) :: values = c_null_ptr, envelope = c_null_ptr
   END TYPE dlp_batch_config

   TYPE, BIND(C) :: dlp_ao_config
      INTEGER(c_int) :: nao = 0, count = 0, slots = 0
      LOGICAL(c_bool) :: local = .FALSE.
      TYPE(c_ptr) :: values = c_null_ptr
   END TYPE dlp_ao_config

   TYPE, BIND(C) :: dlp_field_block
      INTEGER(c_int) :: npoint = 0, slice = 0
      TYPE(c_ptr) :: slots = c_null_ptr, changed = c_null_ptr, mask = c_null_ptr
   END TYPE dlp_field_block

   TYPE, BIND(C) :: dlp_job_header
      INTEGER(c_int) :: slot = 0, first = 0, np = 0, nrows = 0, npoints = 0
   END TYPE dlp_job_header

   TYPE, BIND(C) :: dlp_fit_job
      TYPE(dlp_job_header) :: header
      INTEGER(c_int) :: missing = 0
      TYPE(c_ptr) :: rows = c_null_ptr, points = c_null_ptr
   END TYPE dlp_fit_job

   TYPE, BIND(C) :: dlp_fit_block
      INTEGER(c_int) :: npoint = 0
      TYPE(c_ptr) :: bounds = c_null_ptr
   END TYPE dlp_fit_block

   INTERFACE
      INTEGER(c_int) FUNCTION ri_rs_dlp_device_id(device) BIND(C)
         IMPORT :: c_int
         INTEGER(c_int), VALUE :: device
      END FUNCTION ri_rs_dlp_device_id
      FUNCTION ri_rs_dlp_create(config) RESULT(batch) BIND(C)
         IMPORT :: c_ptr, dlp_batch_config
         TYPE(dlp_batch_config), INTENT(IN) :: config
         TYPE(c_ptr) :: batch
      END FUNCTION ri_rs_dlp_create
      FUNCTION ri_rs_dlp_ao_create(batch, config) RESULT(ok) BIND(C)
         IMPORT :: c_ptr, c_bool, dlp_ao_config
         TYPE(c_ptr), VALUE :: batch
         TYPE(dlp_ao_config), INTENT(IN) :: config
         LOGICAL(c_bool) :: ok
      END FUNCTION ri_rs_dlp_ao_create
      SUBROUTINE ri_rs_dlp_primary(batch, image, primary) BIND(C)
         IMPORT :: c_int, c_ptr, c_double
         TYPE(c_ptr), VALUE :: batch
         INTEGER(c_int), VALUE :: image
         REAL(c_double), INTENT(IN) :: primary(*)
      END SUBROUTINE ri_rs_dlp_primary
      FUNCTION ri_rs_dlp_field(batch, block, field) RESULT(ok) BIND(C)
         IMPORT :: c_ptr, c_bool, c_double, dlp_field_block
         TYPE(c_ptr), VALUE :: batch
         TYPE(dlp_field_block), INTENT(IN) :: block
         REAL(c_double), INTENT(OUT) :: field(*)
         LOGICAL(c_bool) :: ok
      END FUNCTION ri_rs_dlp_field
      FUNCTION ri_rs_dlp_append(batch, job) RESULT(queued) BIND(C)
         IMPORT :: c_ptr, c_bool, dlp_fit_job
         TYPE(c_ptr), VALUE :: batch
         TYPE(dlp_fit_job), INTENT(IN) :: job
         LOGICAL(c_bool) :: queued
      END FUNCTION ri_rs_dlp_append
      SUBROUTINE ri_rs_dlp_flush(batch, block, field) BIND(C)
         IMPORT :: c_ptr, c_double, dlp_fit_block
         TYPE(c_ptr), VALUE :: batch
         TYPE(dlp_fit_block), INTENT(IN) :: block
         REAL(c_double), INTENT(IN) :: field(*)
      END SUBROUTINE ri_rs_dlp_flush
      SUBROUTINE ri_rs_dlp_finish(batch, output) BIND(C)
         IMPORT :: c_ptr, c_double
         TYPE(c_ptr), VALUE :: batch
         REAL(c_double), INTENT(INOUT) :: output(*)
      END SUBROUTINE ri_rs_dlp_finish
   END INTERFACE

   ! Device addresses are opaque. Only read synchronizes a sequence of kernels.
   INTERFACE
      FUNCTION ri_rs_workspace(bytes, blas) RESULT(handle) BIND(C)
         IMPORT :: c_size_t, c_bool, c_ptr
         INTEGER(c_size_t), VALUE :: bytes
         LOGICAL(c_bool), VALUE :: blas
         TYPE(c_ptr) :: handle
      END FUNCTION ri_rs_workspace
      SUBROUTINE ri_rs_release(s) BIND(C)
         IMPORT :: c_ptr
         TYPE(c_ptr), VALUE :: s
      END SUBROUTINE ri_rs_release
      FUNCTION ri_rs_buffer(s, bytes, src, left) RESULT(dst) BIND(C)
         IMPORT :: c_ptr, c_size_t
         TYPE(c_ptr), VALUE :: s, src
         INTEGER(c_size_t), VALUE :: bytes
         INTEGER(c_size_t), INTENT(INOUT) :: left
         TYPE(c_ptr) :: dst
      END FUNCTION ri_rs_buffer
      SUBROUTINE ri_rs_upload(s, dst, src, n) BIND(C)
         IMPORT :: c_ptr, c_size_t
         TYPE(c_ptr), VALUE :: s, dst, src
         INTEGER(c_size_t), VALUE :: n
      END SUBROUTINE ri_rs_upload
      SUBROUTINE ri_rs_read(s, dst, src, n) BIND(C)
         IMPORT :: c_ptr, c_double, c_size_t
         TYPE(c_ptr), VALUE :: s, src
         REAL(c_double), INTENT(OUT) :: dst(*)
         INTEGER(c_size_t), VALUE :: n
      END SUBROUTINE ri_rs_read
      SUBROUTINE ri_rs_gemm(s, ta, tb, m, n, k, a, lda, b, ldb, beta, c, count, stride_b) BIND(C)
         IMPORT :: c_ptr, c_char, c_int, c_double
         TYPE(c_ptr), VALUE :: s, a, b, c
         CHARACTER(KIND=c_char), VALUE :: ta, tb
         INTEGER(c_int), VALUE :: m, n, k, lda, ldb, count, stride_b
         REAL(c_double), VALUE :: beta
      END SUBROUTINE ri_rs_gemm
      SUBROUTINE ri_rs_gto(s, panel, basis, cutoff2, a) BIND(C)
         IMPORT :: c_ptr, dlp_panel, dlp_basis, c_double
         TYPE(c_ptr), VALUE :: s, a
         TYPE(dlp_panel), INTENT(IN) :: panel
         TYPE(dlp_basis), INTENT(IN) :: basis
         REAL(c_double), VALUE :: cutoff2
      END SUBROUTINE ri_rs_gto
      SUBROUTINE ri_rs_radial(s, panel, basis, a) BIND(C)
         IMPORT :: c_ptr, dlp_panel, dlp_basis
         TYPE(c_ptr), VALUE :: s, a
         TYPE(dlp_panel), INTENT(IN) :: panel
         TYPE(dlp_basis), INTENT(IN) :: basis
      END SUBROUTINE ri_rs_radial
      SUBROUTINE ri_rs_gather(s, panel, a, x) BIND(C)
         IMPORT :: c_ptr, dlp_panel
         TYPE(c_ptr), VALUE :: s, a, x
         TYPE(dlp_panel), INTENT(IN) :: panel
      END SUBROUTINE ri_rs_gather
      SUBROUTINE ri_rs_weight(s, ng, nl, factor, a, f, grad, maxima) BIND(C)
         IMPORT :: c_ptr, c_int, c_double
         TYPE(c_ptr), VALUE :: s, a, f, grad, maxima
         INTEGER(c_int), VALUE :: ng, nl
         REAL(c_double), VALUE :: factor
      END SUBROUTINE ri_rs_weight
      SUBROUTINE ri_rs_multiply(s, n, x, y) BIND(C)
         IMPORT :: c_ptr, c_int
         TYPE(c_ptr), VALUE :: s, x, y
         INTEGER(c_int), VALUE :: n
      END SUBROUTINE ri_rs_multiply
      SUBROUTINE ri_rs_sum(s, panel, a, total, add, x, y) BIND(C)
         IMPORT :: c_ptr, dlp_panel, c_bool
         TYPE(c_ptr), VALUE :: s, a, total, x, y
         TYPE(dlp_panel), INTENT(IN) :: panel
         LOGICAL(c_bool), VALUE :: add
      END SUBROUTINE ri_rs_sum
      SUBROUTINE ri_rs_dot_rows(s, panel, a, x, tmp, total, offset) BIND(C)
         IMPORT :: c_ptr, dlp_panel, c_int
         TYPE(c_ptr), VALUE :: s, a, x, tmp, total
         TYPE(dlp_panel), INTENT(IN) :: panel
         INTEGER(c_int), VALUE :: offset
      END SUBROUTINE ri_rs_dot_rows
      SUBROUTINE ri_rs_dot_columns(s, panel, a, x, tmp, alpha, total) BIND(C)
         IMPORT :: c_ptr, dlp_panel, c_double
         TYPE(c_ptr), VALUE :: s, a, x, tmp, total
         TYPE(dlp_panel), INTENT(IN) :: panel
         REAL(c_double), VALUE :: alpha
      END SUBROUTINE ri_rs_dot_columns
   END INTERFACE
#endif

CONTAINS

! **************************************************************************************************
!> \brief Whether this handle can accept work.
!> \param self Device handle.
!> \return True after successful allocation.
! **************************************************************************************************
   LOGICAL FUNCTION active(self)
      CLASS(dlp_gpu_type), INTENT(IN)                    :: self

      active = c_associated(self%handle)
   END FUNCTION active

   ! Only called collectively. Device ordinals are process-local under GPU masking.
! **************************************************************************************************
!> \brief Collectively split the device budget among ranks sharing a physical GPU.
!> \param comm Communicator of the RI-RS calculation.
!> \param sharing Rank count on the same physical GPU, zero on a CPU build.
!> \return Bytes available to this rank.
! **************************************************************************************************
   FUNCTION dlp_budget(comm, sharing) RESULT(bytes)
      CLASS(mp_comm_type), INTENT(IN)                    :: comm
      INTEGER, OPTIONAL, INTENT(OUT)                     :: sharing
      INTEGER(int_8)                                     :: bytes
#if defined(__OFFLOAD_GEMM) && (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
      TYPE(mp_comm_type)                                 :: node
      INTEGER                                            :: device, ranks
      INTEGER, ALLOCATABLE                               :: devices(:)

      CALL node%from_split_type(comm, mp_comm_split_type_shared, key=comm%mepos)
      ALLOCATE (devices(node%num_pe))
      device = ri_rs_dlp_device_id(offload_get_chosen_device())
      CALL node%allgather(device, devices)
      CALL node%free()
      ranks = MERGE(COUNT(devices == device), 0, device /= -1)
      IF (PRESENT(sharing)) sharing = ranks
      bytes = 0_int_8
      IF (ranks > 0) bytes = local_gemm_device_bytes(ranks)
#else
      MARK_USED(comm)
      IF (PRESENT(sharing)) sharing = 0
      bytes = 0_int_8
#endif
   END FUNCTION dlp_budget

   ! Count contractions, not allocations. A rank with no work contributes neither flag.
! **************************************************************************************************
!> \brief Report which backends actually completed work across all ranks.
!> \param comm Communicator of the calculation.
!> \param unit_nr Output unit on the reporting rank.
!> \param label Name of the quadrature stage.
!> \param used Host and GPU activity on this rank.
! **************************************************************************************************
   SUBROUTINE report_dlp(comm, unit_nr, label, used)
      CLASS(mp_comm_type), INTENT(IN)                    :: comm
      INTEGER, INTENT(IN)                                :: unit_nr
      CHARACTER(LEN=*), INTENT(IN)                       :: label
      LOGICAL, INTENT(IN)                                :: used(2)

      CHARACTER(LEN=16)                                  :: backend
      INTEGER                                            :: flags(2)

      flags = MERGE(1, 0, used)
      CALL comm%max(flags)
      backend = 'CPU'
      IF (flags(2) > 0) backend = 'GPU'
      IF (ALL(flags > 0)) backend = 'partly on GPU'
      IF (unit_nr > 0) WRITE (unit_nr, '(T2,A,T66,A)') label, TRIM(backend)
   END SUBROUTINE report_dlp

! **************************************************************************************************
!> \brief Prepare the translation caches and optional AO contraction.
!> \param batch Accumulator for the RI integral.
!> \param ao_batch Optional view of the AO cache.
!> \param blocks Spatial groups of interpolation rows.
!> \param images AO images with primary coefficients.
!> \param cache Host cache of RI potentials.
!> \param ao_cache Host cache of AO values.
!> \param point_index Point map retained until finish_fit.
!> \param output Shape of the rank-local integral.
!> \param n_atom Number of atoms.
!> \param nranks Ranks in the integration group.
!> \param threshold Screening threshold.
!> \param weight Integration weight.
!> \param workspace Packing workspace limit in bytes.
!> \param budget Total device budget in bytes.
! **************************************************************************************************
   SUBROUTINE prepare_fit(batch, ao_batch, blocks, images, cache, ao_cache, point_index, &
                          output, n_atom, nranks, threshold, weight, workspace, budget)
      TYPE(dlp_gpu_type), INTENT(OUT)                    :: batch, ao_batch
      TYPE(grid_blocks_type), TARGET, INTENT(IN)         :: blocks
      TYPE(ao_image_type), INTENT(IN)                    :: images(:)
      TYPE(quadrature_block_values_type), INTENT(IN), TARGET :: cache, ao_cache
      INTEGER, INTENT(IN), TARGET                        :: point_index(:)
      REAL(dp), INTENT(IN)                               :: output(:, :, :)
      INTEGER, INTENT(IN)                                :: n_atom, nranks
      REAL(dp), INTENT(IN)                               :: threshold, weight
      INTEGER(int_8), INTENT(IN)                         :: workspace, budget
#if defined(__OFFLOAD_GEMM) && (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
      INTEGER                                            :: nl

      nl = SIZE(output, 1)
      IF (cache%n_slots > 0 .AND. nl > 0) THEN
         batch%handle = ri_rs_dlp_create(dlp_batch_config( &
                                         nl=nl, np=SIZE(cache%values, 1), ng=SIZE(point_index), &
                                         nblocks=blocks%nblocks, slots=cache%n_slots, &
                                         images=SIZE(output, 3, KIND=c_size_t)*n_atom, &
                                         nout=SIZE(output, KIND=c_size_t), &
                                         workspace=INT(workspace, c_size_t), &
                                         budget=INT(budget, c_size_t), &
                                         threshold=threshold, weight=weight, &
                                         first=C_LOC(blocks%first), indices=C_LOC(blocks%indices), &
                                         points=C_LOC(point_index), values=C_LOC(cache%values), envelope=C_LOC(cache%point_bound)))
      END IF
      IF (c_associated(batch%handle) .AND. ao_cache%n_slots > 0) THEN
         BLOCK
            INTEGER :: i, n, nao
            REAL(dp), ALLOCATABLE :: primary(:, :)

            n = COUNT([(ALLOCATED(images(i)%primary), i=1, SIZE(images))])
            IF (ri_rs_dlp_ao_create(batch%handle, dlp_ao_config(nao=SIZE(ao_cache%values, 1), count=n, &
                                                                slots=ao_cache%n_slots, local=LOGICAL(nranks == 1, c_bool), &
                                                                values=C_LOC(ao_cache%values)))) THEN
               ao_batch%handle = batch%handle
               ALLOCATE (primary(nl, SIZE(ao_cache%values, 1)))
               DO i = 1, n
                  primary = 0.0_dp
                  nao = SIZE(images(i)%primary, 2)
                  IF (ALLOCATED(images(i)%primary_l)) THEN
                     primary(images(i)%primary_l, :nao) = images(i)%primary
                  ELSE
                     primary(:, :nao) = images(i)%primary
                  END IF
                  CALL ri_rs_dlp_primary(batch%handle, i, primary)
               END DO
            END IF
         END BLOCK
      END IF
#else
      MARK_USED(blocks)
      MARK_USED(images)
      MARK_USED(cache)
      MARK_USED(ao_cache)
      MARK_USED(point_index)
      MARK_USED(output)
      MARK_USED(n_atom)
      MARK_USED(nranks)
      MARK_USED(threshold)
      MARK_USED(weight)
      MARK_USED(workspace)
      MARK_USED(budget)
#endif
   END SUBROUTINE prepare_fit

! **************************************************************************************************
!> \brief Compute the squared field if all required AO slots are available.
!> \param batch AO cache view.
!> \param slots Translated image slots.
!> \param changed Slots with new values.
!> \param mask Image selection per slice.
!> \param slice Maximum points per slice.
!> \param field Squared field, untouched on fallback.
!> \return True if the device supplied the field.
! **************************************************************************************************
   LOGICAL FUNCTION compute_field(batch, slots, changed, mask, slice, field)
      TYPE(dlp_gpu_type), INTENT(IN)                     :: batch
      INTEGER, INTENT(IN), TARGET                        :: slots(:), changed(:), mask(:, :)
      INTEGER, INTENT(IN)                                :: slice
      REAL(dp), INTENT(INOUT)                            :: field(:, :)

      compute_field = .FALSE.
#if defined(__OFFLOAD_GEMM) && (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
      IF (batch%active()) compute_field = ri_rs_dlp_field(batch%handle, &
                                                          dlp_field_block(npoint=SIZE(field, 1), slice=slice, slots=C_LOC(slots), &
                                                                          changed=C_LOC(changed), mask=C_LOC(mask)), field)
#else
      MARK_USED(batch)
      MARK_USED(slots)
      MARK_USED(changed)
      MARK_USED(mask)
      MARK_USED(slice)
      MARK_USED(field)
#endif
   END FUNCTION compute_field

! **************************************************************************************************
!> \brief Queue one cached RI image from the parallel image loop.
!> \param batch Integral accumulator.
!> \param slot Host cache slot.
!> \param first First output column.
!> \param np RI functions in the image.
!> \param rows Active interpolation rows.
!> \param points Active quadrature points.
!> \param missing Number of newly evaluated points.
!> \return True if the caller can skip the host contraction.
! **************************************************************************************************
   LOGICAL FUNCTION queue_potential(batch, slot, first, np, rows, points, missing)
      TYPE(dlp_gpu_type), INTENT(IN)                     :: batch
      INTEGER, INTENT(IN)                                :: slot, first, np
      INTEGER, INTENT(IN), TARGET                        :: rows(:), points(:)
      INTEGER, INTENT(IN)                                :: missing

      queue_potential = .FALSE.
#if defined(__OFFLOAD_GEMM) && (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
      IF (.NOT. batch%active()) RETURN
      IF (SIZE(rows) == 0 .OR. SIZE(points) == 0) RETURN
      queue_potential = ri_rs_dlp_append(batch%handle, dlp_fit_job( &
                                     header=dlp_job_header(slot=slot, first=first, np=np, nrows=SIZE(rows), npoints=SIZE(points)), &
                                         missing=missing, rows=C_LOC(rows), points=C_LOC(points)))
#else
      MARK_USED(batch)
      MARK_USED(slot)
      MARK_USED(first)
      MARK_USED(np)
      MARK_USED(rows)
      MARK_USED(points)
      MARK_USED(missing)
#endif
   END FUNCTION queue_potential

! **************************************************************************************************
!> \brief Contract all queued images after the image loop has joined.
!> \param batch Integral accumulator.
!> \param bounds Screening bounds per block.
!> \param field Squared field on the selected points.
! **************************************************************************************************
   SUBROUTINE integrate_block(batch, bounds, field)
      TYPE(dlp_gpu_type), INTENT(IN)                     :: batch
      REAL(dp), INTENT(IN), TARGET                       :: bounds(:, :)
      REAL(dp), INTENT(IN)                               :: field(:, :)

#if defined(__OFFLOAD_GEMM) && (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
      IF (batch%active()) CALL ri_rs_dlp_flush(batch%handle, &
                                               dlp_fit_block(npoint=SIZE(bounds, 1), bounds=C_LOC(bounds)), field)
#else
      MARK_USED(batch)
      MARK_USED(bounds)
      MARK_USED(field)
#endif
   END SUBROUTINE integrate_block

! **************************************************************************************************
!> \brief Add device contributions to the host integral and release the cache.
!> \param batch Integral accumulator.
!> \param output Rank-local integral, including CPU work.
! **************************************************************************************************
   SUBROUTINE finish_fit(batch, output)
      TYPE(dlp_gpu_type), INTENT(INOUT)                  :: batch
      REAL(dp), INTENT(INOUT)                            :: output(:, :, :)

#if defined(__OFFLOAD_GEMM) && (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
      IF (batch%active()) CALL ri_rs_dlp_finish(batch%handle, output)
#else
      MARK_USED(output)
#endif
      batch%handle = c_null_ptr
   END SUBROUTINE finish_fit

! **************************************************************************************************
!> \brief Upload read-only derivative coefficients for one rank.
!> \param coeff Shared coefficient handle.
!> \param budget Total device budget in bytes.
!> \param workers Maximum OpenMP team size.
!> \param nl Local interpolation rows.
!> \param ng Maximum cube size.
!> \param nimages Total AO and RI images.
!> \param factor Prefactor including twice the quadrature weight.
!> \param threshold Screening threshold.
!> \param ao_values Packed AO values at interpolation points.
!> \param ao_gradients Cartesian derivatives of the packed values.
!> \param B_lattice Packed lattice coefficients of the RI potential.
! **************************************************************************************************
   SUBROUTINE prepare_derivatives(coeff, budget, workers, nl, ng, nimages, factor, threshold, ao_values, ao_gradients, B_lattice)
      TYPE(dlp_gpu_type), INTENT(OUT)                    :: coeff
      INTEGER(int_8), INTENT(IN)                         :: budget
      INTEGER, INTENT(IN)                                :: workers, nl, ng, nimages
      REAL(dp), INTENT(IN)                               :: factor, threshold
      REAL(dp), INTENT(IN), TARGET                       :: ao_values(:), ao_gradients(:, :), &
                                                            B_lattice(:)
#if defined(__OFFLOAD_GEMM) && (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
      INTEGER(int_8)                                     :: na, nb
      INTEGER                                            :: stat

      na = SIZE(ao_values, KIND=int_8)
      nb = SIZE(B_lattice, KIND=int_8)
      IF (MIN(nl, ng, workers, nimages) <= 0 .OR. MIN(na, nb, budget) <= 0) RETURN
      IF (MAX(na, nb) > HUGE(0) .OR. nl > HUGE(0) - nimages) RETURN
      IF (4*na + nb > budget/8 .OR. INT(ng, int_8)*nl > SHIFTR(HUGE(0), 2)) RETURN
      coeff%handle = ri_rs_workspace(budget, .FALSE._c_bool)
      IF (.NOT. coeff%active()) RETURN
      ALLOCATE (coeff%data, STAT=stat)
      IF (stat /= 0) THEN
         CALL finish_derivatives(coeff)
         RETURN
      END IF
      ASSOCIATE (d => coeff%data)
         d%nl = nl
         d%ng = ng
         d%workers = workers
         d%nimages = nimages
         d%factor = factor
         d%threshold = threshold
         d%left = budget
         d%ao = ri_rs_buffer(coeff%handle, 8*na, C_LOC(ao_values), d%left)
         d%grad = ri_rs_buffer(coeff%handle, 24*na, C_LOC(ao_gradients), d%left)
         d%ri = ri_rs_buffer(coeff%handle, 8*nb, C_LOC(B_lattice), d%left)
         IF (d%left == 0) CALL finish_derivatives(coeff)
      END ASSOCIATE
#else
      MARK_USED(budget)
      MARK_USED(workers)
      MARK_USED(nl)
      MARK_USED(ng)
      MARK_USED(nimages)
      MARK_USED(factor)
      MARK_USED(threshold)
      MARK_USED(ao_values)
      MARK_USED(ao_gradients)
      MARK_USED(B_lattice)
#endif
   END SUBROUTINE prepare_derivatives

! **************************************************************************************************
!> \brief Register one atom and its explicit lattice images before starting workers.
!> \param coeff Shared coefficient handle, disabled on allocation failure.
!> \param ao Primary basis.
!> \param ri Auxiliary basis.
!> \param aux Radial tables and primitive selection matrix.
!> \param radius AO cutoff radius.
!> \param bound Potential envelope amplitude.
!> \param decay Potential envelope exponent.
!> \param atom Atom index.
!> \param natoms Number of atoms.
!> \param ao_centers AO image positions.
!> \param ao_rows Offsets into packed AO coefficients.
!> \param ri_centers RI image positions.
!> \param ri_rows Offsets into packed lattice coefficients.
! **************************************************************************************************
   SUBROUTINE register_atom(coeff, ao, ri, aux, radius, bound, decay, atom, natoms, ao_centers, ao_rows, ri_centers, ri_rows)
      TYPE(dlp_gpu_type), INTENT(INOUT)                  :: coeff
      TYPE(gto_basis_set_type), INTENT(IN)               :: ao, ri
      TYPE(radial_interpolation_type), INTENT(IN), TARGET :: aux
      REAL(dp), INTENT(IN)                               :: radius, bound, decay
      INTEGER, INTENT(IN)                                :: atom, natoms
      REAL(dp), INTENT(IN), TARGET                       :: ao_centers(:, :), ri_centers(:, :)
      INTEGER, INTENT(IN), TARGET                        :: ao_rows(:, :), ri_rows(:, :)
#if defined(__OFFLOAD_GEMM) && (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
      TYPE(dlp_term), ALLOCATABLE, TARGET                :: terms(:), raw(:)
      INTEGER, ALLOCATABLE, TARGET                       :: first(:)
      INTEGER                                            :: i, j, k, l, mu, p, row, n, n_ao, n_ri, &
                                                            offset, stat
      TYPE(c_ptr)                                        :: s

      IF (.NOT. coeff%active()) RETURN
      ! A truncated table must reach the stable upward-recurrence region.
      IF (.NOT. ALLOCATED(aux%short_moments)) THEN
         CALL finish_derivatives(coeff)
         RETURN
      END IF
      IF (MAXVAL(aux%short_abscissae) < 2*MAXVAL(ri%lmax) + 8 .OR. &
          SIZE(aux%short_moments, KIND=int_8) > HUGE(0)) THEN
         CALL finish_derivatives(coeff)
         RETURN
      END IF
      ALLOCATE (first(ao%nsgf + 1), STAT=stat)
      IF (stat == 0) ALLOCATE (terms(SIZE(ao%sphi, KIND=int_8)), STAT=stat)
      IF (stat == 0) ALLOCATE (raw(SIZE(aux%coefficients, 1)), STAT=stat)
      IF (stat == 0 .AND. .NOT. ALLOCATED(coeff%data%atoms)) ALLOCATE (coeff%data%atoms(natoms), STAT=stat)
      IF (stat /= 0) THEN
         CALL finish_derivatives(coeff)
         RETURN
      END IF
      ! Preserve primitive and Cartesian order within each spherical function.
      n = 0
      DO i = 1, ao%nset
         DO j = 1, ao%nshell(i)
            l = ao%l(j, i)
            DO mu = ao%first_sgf(j, i), ao%last_sgf(j, i)
               first(mu) = n
               DO p = 1, ao%npgf(i)
                  DO k = ncoset(l - 1) + 1, ncoset(l)
                     row = (p - 1)*ncoset(ao%lmax(i)) + k
                     IF (ao%sphi(row, mu) == 0.0_dp) CYCLE
                     n = n + 1
                     terms(n) = dlp_term(power=indco(:, k), alpha=ao%zet(p, i), weight=ao%sphi(row, mu))
                  END DO
               END DO
            END DO
         END DO
      END DO
      first(ao%nsgf + 1) = n
      ! The primitive rows follow prepare_contracted_potential. Its transformation
      ! already includes both the real spherical harmonics and the RI selection.
      row = 0
      DO i = 1, ri%nset
         DO p = 1, ri%npgf(i)
            offset = (i - 1)*SIZE(aux%short_moments, 3) + p - 1
            offset = offset*SIZE(aux%short_moments, 1)*SIZE(aux%short_moments, 2)
            DO l = 0, ri%lmax(i)
               IF (.NOT. ANY(ri%l(:ri%nshell(i), i) == l)) CYCLE
               DO k = ncoset(l - 1) + 1, ncoset(l)
                  row = row + 1
                  raw(row) = dlp_term(power=indco(:, k), table=offset, alpha=ri%zet(p, i))
               END DO
            END DO
         END DO
      END DO
      s = coeff%handle
      n_ao = SIZE(ao_centers, 2)
      n_ri = SIZE(ri_centers, 2)
      ASSOCIATE (a => coeff%data%atoms(atom), left => coeff%data%left)
         ALLOCATE (a%ao%center, SOURCE=ao_centers, STAT=stat)
         IF (stat == 0) ALLOCATE (a%ri%center, SOURCE=ri_centers, STAT=stat)
         IF (stat == 0) ALLOCATE (a%present(SIZE(ri_rows, 1), n_ri), STAT=stat)
         IF (stat == 0) CALL active_images(ao_rows, a%ao%active, stat)
         IF (stat == 0) CALL active_images(ri_rows, a%ri%active, stat)
         IF (stat /= 0) THEN
            CALL finish_derivatives(coeff)
            RETURN
         END IF
         a%present(:, :) = ri_rows >= 0
         a%radius = radius
         a%bound = bound
         a%decay = decay
         a%basis%nodes = SIZE(aux%short_abscissae)
         a%basis%stride = SIZE(aux%short_moments, 1)
         a%basis%nraw = row
         a%basis%omega = aux%attenuation
         a%basis%first = ri_rs_buffer(s, C_SIZEOF(first), C_LOC(first), left)
         a%basis%gto = ri_rs_buffer(s, n*C_SIZEOF(terms(1)), C_LOC(terms), left)
         a%basis%raw = ri_rs_buffer(s, C_SIZEOF(raw), C_LOC(raw), left)
         a%basis%nodes_x = ri_rs_buffer(s, C_SIZEOF(aux%short_abscissae), C_LOC(aux%short_abscissae), left)
         a%basis%moments = ri_rs_buffer(s, C_SIZEOF(aux%short_moments), C_LOC(aux%short_moments), left)
         a%transform = ri_rs_buffer(s, C_SIZEOF(aux%coefficients), C_LOC(aux%coefficients), left)
         a%ao%rows = ri_rs_buffer(s, C_SIZEOF(ao_rows), C_LOC(ao_rows), left)
         a%ri%rows = ri_rs_buffer(s, C_SIZEOF(ri_rows), C_LOC(ri_rows), left)
         a%ao%offset = (atom - 1)*n_ao
         a%ri%offset = natoms*n_ao + (atom - 1)*n_ri
         a%ao%k = ao%nsgf
         a%ri%k = SIZE(aux%coefficients, 2)
         IF (left == 0 .OR. MIN(a%ao%k, a%ri%k, row) <= 0 .OR. a%basis%nodes < 2) CALL finish_derivatives(coeff)
      END ASSOCIATE

   CONTAINS

! **************************************************************************************************
!> \brief Collect nonempty images without allocating temporary index and mask arrays.
!> \param rows Coefficient offsets, negative for missing rows.
!> \param active Image indices in lattice order.
!> \param status Allocation status.
! **************************************************************************************************
      SUBROUTINE active_images(rows, active, status)
         INTEGER, INTENT(IN)                                :: rows(:, :)
         INTEGER, ALLOCATABLE, INTENT(OUT)                  :: active(:)
         INTEGER, INTENT(OUT)                               :: status

         INTEGER                                            :: count, image

         count = 0
         DO image = 1, SIZE(rows, 2)
            IF (ANY(rows(:, image) >= 0)) count = count + 1
         END DO
         ALLOCATE (active(count), STAT=status)
         IF (status /= 0) RETURN
         count = 0
         DO image = 1, SIZE(rows, 2)
            IF (ALL(rows(:, image) < 0)) CYCLE
            count = count + 1
            active(count) = image
         END DO
      END SUBROUTINE active_images
#else
      MARK_USED(coeff)
      MARK_USED(ao)
      MARK_USED(ri)
      MARK_USED(aux)
      MARK_USED(radius)
      MARK_USED(bound)
      MARK_USED(decay)
      MARK_USED(atom)
      MARK_USED(natoms)
      MARK_USED(ao_centers)
      MARK_USED(ao_rows)
      MARK_USED(ri_centers)
      MARK_USED(ri_rows)
#endif
   END SUBROUTINE register_atom

! **************************************************************************************************
!> \brief Allocate one stream and its cube workspace for the calling thread.
!> \param batch Thread-local handle, inactive if the workspace does not fit.
!> \param coeff Read-only rank data.
! **************************************************************************************************
   SUBROUTINE start_worker(batch, coeff)
      TYPE(dlp_gpu_type), INTENT(OUT)                    :: batch
      TYPE(dlp_gpu_type), INTENT(IN)                     :: coeff
#if defined(__OFFLOAD_GEMM) && (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
      INTEGER(int_8)                                     :: left, ng, nl, n, na, nb, raw, m, prod, &
                                                            width, bytes, nmask, nout, n_ri_active
      INTEGER                                            :: i, stat
      TYPE(c_ptr)                                        :: s

      IF (.NOT. coeff%active()) RETURN
      ASSOCIATE (d => coeff%data)
         left = d%left/d%workers
         ng = d%ng
         nl = d%nl
         n = ng*nl
         na = ng*MAX(4_int_8*MAXVAL(d%atoms%ao%k), INT(MAXVAL(d%atoms%ri%k), int_8))
         nb = nl*MAX(MAXVAL(d%atoms%ao%k), MAXVAL(d%atoms%ri%k))
         raw = ng*MAXVAL(d%atoms%basis%nraw)
         nout = 3*(d%nimages + nl)
         ! Bound all BLAS dimensions, strides and kernel launch sizes before narrowing.
         m = MAX(na, nb, raw, n)
         DO width = MIN(INT(max_panel, int_8), HUGE(0)/m), 1, -1
            prod = MAX(4*n, width*n, width*raw, width*na/4)
            nmask = (ng + nl)*width
            bytes = 8*(3*ng + width*(na + nb + 3*nl) + prod + 5*n + nl + nout) + nmask
            IF (bytes <= left) EXIT
         END DO
         IF (width < 1) RETURN
         s = ri_rs_workspace(left, .TRUE._c_bool)
         IF (.NOT. C_ASSOCIATED(s)) RETURN
         ALLOCATE (batch%work, STAT=stat)
         IF (stat /= 0) THEN
            CALL ri_rs_release(s)
            RETURN
         END IF
         ASSOCIATE (w => batch%work)
            w%width = INT(width)
            w%points = ri_rs_buffer(s, 24*ng, c_null_ptr, left)
            w%a = ri_rs_buffer(s, 8*width*na, c_null_ptr, left)
            w%b = ri_rs_buffer(s, 8*width*nb, c_null_ptr, left)
            w%products = ri_rs_buffer(s, 8*prod, c_null_ptr, left)
            w%f = ri_rs_buffer(s, 8*n, c_null_ptr, left)
            w%grad = ri_rs_buffer(s, 24*n, c_null_ptr, left)
            w%u = ri_rs_buffer(s, 8*n, c_null_ptr, left)
            w%maxima = ri_rs_buffer(s, 8*nl, c_null_ptr, left)
            w%terms = ri_rs_buffer(s, 24*width*nl, c_null_ptr, left)
            w%mask = ri_rs_buffer(s, nmask, c_null_ptr, left)
            w%output = ri_rs_buffer(s, 8*nout, c_null_ptr, left)
            ! Each nonempty RI image can contribute at most one mask per cube.
            n_ri_active = 0
            DO i = 1, SIZE(d%atoms)
               n_ri_active = n_ri_active + SIZE(d%atoms(i)%ri%active, KIND=int_8)
            END DO
            ALLOCATE (w%row_max(nl), STAT=stat)
            IF (stat == 0) ALLOCATE (w%selected(ng + nl, MAX(1_int_8, n_ri_active)), STAT=stat)
            IF (.NOT. C_ASSOCIATED(w%output) .OR. stat /= 0) THEN
               CALL ri_rs_release(s)
               DEALLOCATE (batch%work)
               RETURN
            END IF
            batch%handle = s
         END ASSOCIATE
      END ASSOCIATE
#else
      MARK_USED(coeff)
#endif
   END SUBROUTINE start_worker

! **************************************************************************************************
!> \brief Accumulate derivatives for a cube on the worker stream.
!> \param batch Thread-local handle.
!> \param coeff Shared tables and image maps.
!> \param points Quadrature point coordinates.
!> \param center Centre of the enclosing sphere.
!> \param radius Radius of the enclosing sphere.
!> \return True when the cube had active AO images.
! **************************************************************************************************
   LOGICAL FUNCTION compute_cube(batch, coeff, points, center, radius)
      TYPE(dlp_gpu_type), INTENT(INOUT), TARGET          :: batch
      TYPE(dlp_gpu_type), INTENT(IN)                     :: coeff
      REAL(dp), TARGET, INTENT(IN)                       :: points(:, :)
      REAL(dp), INTENT(IN)                               :: center(3), radius
#if defined(__OFFLOAD_GEMM) && (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
      TYPE(dlp_panel)                                    :: p
      TYPE(c_ptr)                                        :: s
      INTEGER                                            :: i, k, n, ng, nl, nraw, first, pos
      REAL(dp)                                           :: global_max

      s = batch%handle
      ng = coeff%data%ng
      nl = coeff%data%nl
      n = ng*nl
      p%ng = ng
      p%nl = nl
      p%npoints = SIZE(points, 2)
      p%points = batch%work%points
      global_max = 0.0_dp
      first = 1
      compute_cube = .FALSE.
      CALL project_ao(.FALSE.)
      IF (.NOT. compute_cube) RETURN
      ASSOCIATE (w => batch%work, d => coeff%data)
         CALL ri_rs_weight(s, ng, nl, d%factor, w%products, w%f, w%grad, w%maxima)
         CALL ri_rs_read(s, w%row_max, w%maxima, INT(nl, c_size_t))
         ! Keep the masks live until the next read on this stream.
         global_max = MAXVAL(w%row_max)
         p%mask = w%mask
         DO i = 1, SIZE(d%atoms)
            ASSOCIATE (a => d%atoms(i))
               k = a%ri%k
               nraw = a%basis%nraw
               pos = 1
               DO WHILE (next_panel(a, a%ri, pos))
                  CALL ri_rs_upload(s, w%mask, C_LOC(w%selected(1, first)), INT(ng + nl, c_size_t)*p%count)
                  CALL ri_rs_radial(s, p, a%basis, w%products)
                  CALL ri_rs_gemm(s, 'N', 'N', ng, k, nraw, w%products, ng, a%transform, nraw, 0.0_dp, w%a, p%count, 0)
                  CALL ri_rs_gather(s, p, d%ri, w%b)
                  CALL ri_rs_gemm(s, 'N', 'T', ng, nl, k, w%a, ng, w%b, nl, 0.0_dp, w%products, p%count, nl*k)
                  CALL ri_rs_gemm(s, 'N', 'N', 3, p%count, n, w%grad, 3, w%products, n, 0.0_dp, w%terms, 1, 0)
                  CALL ri_rs_sum(s, p, w%products, w%u, LOGICAL(first > 1, c_bool), w%terms, w%output)
                  first = first + p%count
               END DO
            END ASSOCIATE
         END DO
         IF (first == 1) RETURN
         CALL ri_rs_multiply(s, n, w%f, w%u)
      END ASSOCIATE
      CALL project_ao(.TRUE.)

   CONTAINS

! **************************************************************************************************
!> \brief Select the next nonempty batch of images in lattice order.
!> \param a Basis and envelope for this atom.
!> \param images Nonempty AO or RI images.
!> \param cursor Next image in the list.
!> \return Whether any images survived.
! **************************************************************************************************
      LOGICAL FUNCTION next_panel(a, images, cursor)
         TYPE(atom_data), INTENT(IN)                        :: a
         TYPE(image_set), INTENT(IN)                        :: images
         INTEGER, INTENT(INOUT)                             :: cursor

         INTEGER                                            :: g, j
         REAL(dp)                                           :: delta(3), distance, peak, scale

         p%offset = images%offset
         p%k = images%k
         p%rows = images%rows
         p%count = 0
         ASSOCIATE (w => batch%work, threshold => coeff%data%threshold)
            DO WHILE (cursor <= SIZE(images%active) .AND. p%count < w%width)
               j = images%active(cursor)
               cursor = cursor + 1
               delta = images%center(:, j) - center
               distance = SQRT(SUM(delta**2))
               IF (C_ASSOCIATED(p%mask)) THEN
                  scale = a%bound*EXP(-a%decay*MAX(0.0_dp, distance - radius)**2)
                  IF (global_max*scale <= threshold) CYCLE
                  peak = MAXVAL(w%row_max, MASK=a%present(:, j))
                  IF (peak*scale <= threshold) CYCLE
                  ASSOCIATE (mask => w%selected(:, first + p%count))
                     DO g = 1, p%npoints
                        delta = points(:, g) - images%center(:, j)
                        mask(g) = MERGE(1_c_int8_t, 0_c_int8_t, peak*a%bound*EXP(-a%decay*SUM(delta**2)) > threshold)
                     END DO
                     IF (ALL(mask(:p%npoints) == 0)) CYCLE
                     mask(ng + 1:) = MERGE(1_c_int8_t, 0_c_int8_t, w%row_max*scale > threshold)
                  END ASSOCIATE
               ELSE IF (distance > a%radius + radius) THEN
                  CYCLE
               END IF
               p%count = p%count + 1
               p%index(p%count) = j - 1
               p%center(:, p%count) = images%center(:, j)
            END DO
         END ASSOCIATE
         next_panel = p%count > 0
      END FUNCTION next_panel

! **************************************************************************************************
!> \brief Project the same AO panels in both directions.
!> \param adjoint Contract the weighted potential instead of forming the field.
! **************************************************************************************************
      SUBROUTINE project_ao(adjoint)
         LOGICAL, INTENT(IN)                                :: adjoint

         INTEGER                                            :: atom, cols, cursor
         REAL(dp)                                           :: beta

         beta = 0.0_dp
         p%mask = c_null_ptr
         ASSOCIATE (w => batch%work, d => coeff%data)
            DO atom = 1, SIZE(d%atoms)
               ASSOCIATE (a => d%atoms(atom))
                  cursor = 1
                  DO WHILE (next_panel(a, a%ao, cursor))
                     IF (.NOT. compute_cube) CALL ri_rs_upload(s, w%points, C_LOC(points), 24*INT(p%npoints, c_size_t))
                     compute_cube = .TRUE.
                     cols = p%count*p%k
                     CALL ri_rs_gto(s, p, a%basis, a%radius**2, w%a)
                     CALL ri_rs_gather(s, p, d%ao, w%b)
                     IF (adjoint) THEN
                        ! Y = K phi(l), X = K^T phi(g). X replaces the gathered coefficients.
                        CALL ri_rs_gemm(s, 'N', 'N', ng, cols, nl, w%u, ng, w%b, nl, 0.0_dp, w%products, 1, 0)
                        CALL ri_rs_gemm(s, 'T', 'N', nl, cols, ng, w%u, ng, w%a, 4*ng, 0.0_dp, w%b, 1, 0)
                        CALL ri_rs_dot_rows(s, p, d%grad, w%b, w%terms, w%output, d%nimages)
                        CALL ri_rs_dot_columns(s, p, w%a, w%products, w%terms, -1.0_dp, w%output)
                     ELSE
                        CALL ri_rs_gemm(s, 'N', 'T', 4*ng, nl, cols, w%a, 4*ng, w%b, nl, beta, w%products, 1, 0)
                        beta = 1.0_dp
                     END IF
                  END DO
               END ASSOCIATE
            END DO
         END ASSOCIATE
      END SUBROUTINE project_ao
#else
      compute_cube = .FALSE.
      MARK_USED(batch)
      MARK_USED(coeff)
      MARK_USED(points)
      MARK_USED(center)
      MARK_USED(radius)
#endif
   END FUNCTION compute_cube

! **************************************************************************************************
!> \brief Retrieve one worker's accumulated force terms and release its stream.
!> \param batch Thread-local handle.
!> \param output Cartesian terms ordered by AO image, RI image and grid row.
! **************************************************************************************************
   SUBROUTINE finish_worker(batch, output)
      TYPE(dlp_gpu_type), INTENT(INOUT)                  :: batch
      REAL(dp), INTENT(INOUT)                            :: output(:, :)
#if defined(__OFFLOAD_GEMM) && (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
      IF (batch%active()) THEN
         CALL ri_rs_read(batch%handle, output, batch%work%output, SIZE(output, KIND=c_size_t))
         CALL ri_rs_release(batch%handle)
         DEALLOCATE (batch%work)
      END IF
#else
      MARK_USED(output)
#endif
      batch%handle = c_null_ptr
   END SUBROUTINE finish_worker

! **************************************************************************************************
!> \brief Release the shared tables after the last worker has finished.
!> \param coeff Shared coefficient handle.
! **************************************************************************************************
   SUBROUTINE finish_derivatives(coeff)
      TYPE(dlp_gpu_type), INTENT(INOUT)                  :: coeff

#if defined(__OFFLOAD_GEMM) && (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
      CALL ri_rs_release(coeff%handle)
      IF (ALLOCATED(coeff%data)) DEALLOCATE (coeff%data)
#endif
      coeff%handle = c_null_ptr
   END SUBROUTINE finish_derivatives

END MODULE ri_rs_dlp_gpu
