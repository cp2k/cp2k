!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief GPU batches for numerical RI-RS quadrature. A disabled handle leaves the work to the host.
! **************************************************************************************************
MODULE ri_rs_dlp_gpu
   USE basis_set_types,                 ONLY: gto_basis_set_type
   USE iso_c_binding,                   ONLY: c_associated,&
                                              c_bool,&
                                              c_double,&
                                              c_int,&
                                              c_loc,&
                                              c_null_ptr,&
                                              c_ptr,&
                                              c_size_t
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

   TYPE, PUBLIC :: dlp_gpu_type
      PRIVATE
      TYPE(c_ptr) :: handle = c_null_ptr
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

   ! Shared coefficients and primitive tables are uploaded before OpenMP starts.
   TYPE, BIND(C) :: dlp_derivative_config
      INTEGER(c_int) :: workers = 0, nl = 0, ng = 0, nimages = 0
      INTEGER(c_size_t) :: budget = 0, na = 0, nb = 0
      REAL(c_double) :: factor = 0, threshold = 0
      TYPE(c_ptr) :: ao = c_null_ptr, grad = c_null_ptr, ri = c_null_ptr
   END TYPE dlp_derivative_config

   TYPE, BIND(C) :: dlp_term
      INTEGER(c_int) :: power(3) = 0, table = 0
      REAL(c_double) :: alpha = 0, weight = 0
   END TYPE dlp_term

   TYPE, BIND(C) :: dlp_basis
      INTEGER(c_int) :: nao = 0, np = 0, nraw = 0, nterms = 0, nodes = 0, stride = 0
      INTEGER(c_size_t) :: nmoments = 0
      REAL(c_double) :: cutoff = 0, bound = 0, decay = 0, omega = 0
      TYPE(c_ptr) :: first = c_null_ptr, ao = c_null_ptr, ri = c_null_ptr
      TYPE(c_ptr) :: nodes_x = c_null_ptr, moments = c_null_ptr, transform = c_null_ptr
   END TYPE dlp_basis

   TYPE, BIND(C) :: dlp_images
      INTEGER(c_int) :: count = 0, first = 0
      TYPE(c_ptr) :: centers = c_null_ptr, offsets = c_null_ptr
   END TYPE dlp_images

   TYPE, BIND(C) :: dlp_cube
      INTEGER(c_int) :: npoints = 0
      REAL(c_double) :: center(3) = 0, radius = 0
      TYPE(c_ptr) :: points = c_null_ptr
   END TYPE dlp_cube

   INTERFACE
      FUNCTION ri_rs_dlp_coefficients(config) RESULT(coeff) BIND(C)
         IMPORT :: c_ptr, dlp_derivative_config
         TYPE(dlp_derivative_config), INTENT(IN) :: config
         TYPE(c_ptr) :: coeff
      END FUNCTION ri_rs_dlp_coefficients
      FUNCTION ri_rs_dlp_basis(coeff, basis, ao, ri) RESULT(ok) BIND(C)
         IMPORT :: c_ptr, c_bool, dlp_basis, dlp_images
         TYPE(c_ptr), VALUE :: coeff
         TYPE(dlp_basis), INTENT(IN) :: basis
         TYPE(dlp_images), INTENT(IN) :: ao, ri
         LOGICAL(c_bool) :: ok
      END FUNCTION ri_rs_dlp_basis
      FUNCTION ri_rs_dlp_ready(coeff) RESULT(ok) BIND(C)
         IMPORT :: c_ptr, c_bool
         TYPE(c_ptr), VALUE :: coeff
         LOGICAL(c_bool) :: ok
      END FUNCTION ri_rs_dlp_ready
      SUBROUTINE ri_rs_dlp_free_coefficients(coeff) BIND(C)
         IMPORT :: c_ptr
         TYPE(c_ptr), VALUE :: coeff
      END SUBROUTINE ri_rs_dlp_free_coefficients
      FUNCTION ri_rs_dlp_derivative(coeff) RESULT(batch) BIND(C)
         IMPORT :: c_ptr
         TYPE(c_ptr), VALUE :: coeff
         TYPE(c_ptr) :: batch
      END FUNCTION ri_rs_dlp_derivative
      FUNCTION ri_rs_dlp_cube(batch, cube) RESULT(used) BIND(C)
         IMPORT :: c_ptr, dlp_cube, c_bool
         TYPE(c_ptr), VALUE :: batch
         TYPE(dlp_cube), INTENT(IN) :: cube
         LOGICAL(c_bool) :: used
      END FUNCTION ri_rs_dlp_cube
      SUBROUTINE ri_rs_dlp_derivative_finish(batch, terms) BIND(C)
         IMPORT :: c_ptr, c_double
         TYPE(c_ptr), VALUE :: batch
         REAL(c_double), INTENT(OUT) :: terms(*)
      END SUBROUTINE ri_rs_dlp_derivative_finish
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
      IF (budget <= 0 .OR. SIZE(ao_values, KIND=int_8) == 0 .OR. SIZE(B_lattice, KIND=int_8) == 0) RETURN
      coeff%handle = ri_rs_dlp_coefficients(dlp_derivative_config( &
                                            workers=workers, nl=nl, ng=ng, nimages=nimages, budget=INT(budget, c_size_t), &
                                            na=SIZE(ao_values, KIND=c_size_t), nb=SIZE(B_lattice, KIND=c_size_t), &
                            factor=factor, threshold=threshold, ao=C_LOC(ao_values), grad=C_LOC(ao_gradients), ri=C_LOC(B_lattice)))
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
                                                            offset
      TYPE(dlp_basis)                                    :: basis
      TYPE(dlp_images)                                   :: primary, auxiliary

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
      ! Preserve primitive and Cartesian order within each spherical function.
      ALLOCATE (first(ao%nsgf + 1), terms(SIZE(ao%sphi)))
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
      ALLOCATE (raw(SIZE(aux%coefficients, 1)))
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
      basis = dlp_basis(nao=ao%nsgf, np=SIZE(aux%coefficients, 2), nraw=row, nterms=n, &
                        nodes=SIZE(aux%short_abscissae), stride=SIZE(aux%short_moments, 1), &
                        nmoments=SIZE(aux%short_moments, KIND=c_size_t), &
                        cutoff=radius**2, bound=bound, decay=decay, omega=aux%attenuation, &
                        first=C_LOC(first), ao=C_LOC(terms), ri=C_LOC(raw), nodes_x=C_LOC(aux%short_abscissae), &
                        moments=C_LOC(aux%short_moments), transform=C_LOC(aux%coefficients))
      n_ao = SIZE(ao_centers, 2)
      n_ri = SIZE(ri_centers, 2)
      primary = dlp_images(count=n_ao, first=(atom - 1)*n_ao, centers=C_LOC(ao_centers), offsets=C_LOC(ao_rows))
      auxiliary = dlp_images(count=n_ri, first=natoms*n_ao + (atom - 1)*n_ri, &
                             centers=C_LOC(ri_centers), offsets=C_LOC(ri_rows))
      IF (.NOT. ri_rs_dlp_basis(coeff%handle, basis, primary, auxiliary)) CALL finish_derivatives(coeff)
      IF (atom == natoms .AND. coeff%active()) THEN
         IF (.NOT. ri_rs_dlp_ready(coeff%handle)) CALL finish_derivatives(coeff)
      END IF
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
      IF (coeff%active()) batch%handle = ri_rs_dlp_derivative(coeff%handle)
#else
      MARK_USED(coeff)
#endif
   END SUBROUTINE start_worker

! **************************************************************************************************
!> \brief Accumulate derivatives for a cube on the worker stream.
!> \param batch Thread-local handle.
!> \param points Quadrature point coordinates.
!> \param center Centre of the enclosing sphere.
!> \param radius Radius of the enclosing sphere.
!> \return True when the cube had active AO images.
! **************************************************************************************************
   LOGICAL FUNCTION compute_cube(batch, points, center, radius)
      TYPE(dlp_gpu_type), INTENT(IN)                     :: batch
      REAL(dp), TARGET, INTENT(IN)                       :: points(:, :)
      REAL(dp), INTENT(IN)                               :: center(3), radius
#if defined(__OFFLOAD_GEMM) && (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
      compute_cube = ri_rs_dlp_cube(batch%handle, dlp_cube(npoints=SIZE(points, 2), center=center, &
                                                           radius=radius, points=C_LOC(points)))
#else
      compute_cube = .FALSE.
      MARK_USED(batch)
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
      IF (batch%active()) CALL ri_rs_dlp_derivative_finish(batch%handle, output)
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
      CALL ri_rs_dlp_free_coefficients(coeff%handle)
#endif
      coeff%handle = c_null_ptr
   END SUBROUTINE finish_derivatives

END MODULE ri_rs_dlp_gpu
