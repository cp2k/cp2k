!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Assembly of real and complex k-point operators from real-space DBCSR matrices.
!>        SCF slots and spin rows adapt the generic kpoint_transform machinery.
!>        Prepare captures values collectively; evaluation reads immutable snapshots
!>        into group-local or explicitly prepared world-distributed destinations.
!>        Start/finish retain the round bookkeeping used by SCF drivers.
!>        Serialize context mutation and collective preparation. Parallel evaluation
!>        requires private destinations and scratch. Release before the host environment.
! **************************************************************************************************
MODULE qs_kpoint_operators
   USE cp_cfm_types,                    ONLY: cp_cfm_copy_general,&
                                              cp_cfm_create,&
                                              cp_cfm_release,&
                                              cp_cfm_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_init_p,&
                                              dbcsr_p_type,&
                                              dbcsr_set,&
                                              dbcsr_type
   USE cp_dbcsr_operations,             ONLY: copy_cfm_im_to_dbcsr_bc,&
                                              copy_cfm_re_to_dbcsr_bc,&
                                              copy_fm_to_dbcsr_bc
   USE cp_fm_pool_types,                ONLY: fm_pool_get_el_struct
   USE cp_fm_struct,                    ONLY: cp_fm_struct_equivalent,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_release,&
                                              cp_fm_type
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE kpoint_methods,                  ONLY: calibrate_symmetry_phases,&
                                              kpoint_density_adjoint
   USE kpoint_transform,                ONLY: &
        cell_to_k_backend_evaluate_batch, cell_to_k_backend_prepare, cell_to_k_sparse_fft, &
        kp_matrix_view_type, rskp_backend_fft, rskp_batch_size, rskp_capture, rskp_compatible, &
        rskp_route_create, rskp_route_release, rskp_route_type, rskp_values_release, &
        rskp_values_type
   USE kpoint_types,                    ONLY: kpoint_clear_scf_smat,&
                                              kpoint_env_type,&
                                              kpoint_native_operator_clear,&
                                              kpoint_native_operator_type,&
                                              kpoint_ot_operator_type,&
                                              kpoint_type
   USE mathconstants,                   ONLY: z_zero
   USE message_passing,                 ONLY: mp_para_env_type
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type

!$ USE omp_lib, ONLY: omp_get_max_threads
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'qs_kpoint_operators'

   PUBLIC :: kpoint_operator_context_create, kpoint_operator_context_release
   PUBLIC :: kpoint_operator_start, kpoint_operator_finish
   PUBLIC :: kpoint_operator_get, kpoint_operator_prepare
   PUBLIC :: kpoint_operator_evaluate, kpoint_operator_copy_native
   PUBLIC :: kpoint_operator_set_native, kpoint_operator_clear_native, kpoint_operator_has_native
   PUBLIC :: kpoint_operator_batch_size, kpoint_operator_evaluate_batch
   PUBLIC :: kpoint_operator_store, kpoint_operator_get_local, kpoint_operator_get_all

   INTEGER, PARAMETER, PUBLIC :: kpoint_slot_ks = 1, &
                                 kpoint_slot_s = 2, &
                                 kpoint_slot_t = 3

   !> Row of rsmat that carries the spin-free operator image. S and T carry
   !> no spin copies: drivers launch one instance per spin of their loop and
   !> read this same row in every instance.
   INTEGER, PARAMETER, PUBLIC :: kpoint_spin_free = 1

   !> Number of defined slots; grows only inside this module.
   INTEGER, PARAMETER, PRIVATE :: kpoint_num_slots = kpoint_slot_t - kpoint_slot_ks + 1

   !> Instance states of one (k point, spin, slot) round.
   !> State transitions happen only inside the service routines.
   INTEGER, PARAMETER, PRIVATE :: kpoint_slot_idle = 0, &
                                  kpoint_slot_local = 1

   ! Structural element/image route shared by captured GEMM/FFT rows. The
   ! borrowed source neighbor lists must remain alive and unchanged with it.
   ! Immutable captured values; FFT slots also own the local reciprocal matrices.
   ! Shared metadata belong to the route; source identifies explicitly prepared starts.
   ! Shared phases, worker scratch and output tiles; at least one k point is evaluated.
   INTEGER(KIND=int_8), PARAMETER :: rs_batch_bytes = 64_int_8*1024_int_8**2

! **************************************************************************************************
!> \brief Caller-owned assembly context for a fixed geometry and parallel layout.
!>        OT retains it for one inner SCF loop; other drivers use one call.
!>        Release before changing the neighbor lists, matrix pools or k-point groups.
!>        Components are private and touched only by this module.
! **************************************************************************************************
   TYPE, PUBLIC :: kpoint_operator_context_type
      PRIVATE
      INTEGER :: nspin = 0
      LOGICAL :: overlap_stored = .FALSE.
      LOGICAL :: density_adjoint = .FALSE.
      TYPE(kpoint_type), POINTER :: kpoints => NULL()
      TYPE(rskp_values_type), ALLOCATABLE :: rs(:, :)
      TYPE(kpoint_native_operator_type) :: native(kpoint_num_slots)
      TYPE(rskp_route_type), ALLOCATABLE :: rs_route
      INTEGER, ALLOCATABLE :: status(:, :, :)
   END TYPE kpoint_operator_context_type

CONTAINS

! **************************************************************************************************
!> \brief Register complete unweighted complex operators on their owning k-point group.
!>        Values are copied; rsmat is only the live operator identity used by existing consumers.
!>        Refresh after each operator update. The host and source must outlive every context.
!>        Input tiles must use the native AO/AO layout, including its BLACS source coordinates.
!> \param kpoints ...
!> \param rsmat borrowed source array identifying KS, metric or kinetic energy
!> \param slot KS, S or T
!> \param matrices complete matrices indexed (local k point, source row)
! **************************************************************************************************
   SUBROUTINE kpoint_operator_set_native(kpoints, rsmat, slot, matrices)
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(dbcsr_p_type), POINTER                        :: rsmat(:, :)
      INTEGER, INTENT(IN)                                :: slot
      TYPE(cp_cfm_type), INTENT(IN)                      :: matrices(:, :)

      INTEGER                                            :: ik, row
      LOGICAL                                            :: compatible
      REAL(dp)                                           :: imaginary, tolerance

      CPASSERT(ASSOCIATED(kpoints) .AND. ASSOCIATED(rsmat))
      CPASSERT(slot >= kpoint_slot_ks .AND. slot <= kpoint_slot_t)
      CPASSERT(SIZE(matrices, 1) == SIZE(kpoints%kp_env))
      CPASSERT(SIZE(matrices, 2) == SIZE(rsmat, 1))
      DO row = 1, SIZE(matrices, 2)
         DO ik = 1, SIZE(matrices, 1)
            CPASSERT(ASSOCIATED(matrices(ik, row)%matrix_struct))
            compatible = ASSOCIATED(matrices(ik, row)%matrix_struct%para_env, kpoints%para_env_kp)
            compatible = compatible .AND. matrices(ik, row)%matrix_struct%nrow_global == &
               kpoints%kp_env(ik)%density_struct%nrow_global
            compatible = compatible .AND. matrices(ik, row)%matrix_struct%ncol_global == &
               kpoints%kp_env(ik)%density_struct%ncol_global
            compatible = compatible .AND. native_layout(matrices(ik, row)%matrix_struct, &
                                                        kpoints%kp_env(ik)%density_struct)
            CPASSERT(compatible)
            IF (kpoints%use_real_wfn) THEN
               imaginary = MAXVAL(ABS(AIMAG(matrices(ik, row)%local_data)))
               tolerance = 128.0_dp*EPSILON(1.0_dp)*MAX(1.0_dp, MAXVAL(ABS(matrices(ik, row)%local_data)))
               CALL kpoints%para_env_kp%max(imaginary)
               CALL kpoints%para_env_kp%max(tolerance)
               CPASSERT(imaginary <= tolerance)
            END IF
         END DO
      END DO
      CALL kpoint_native_operator_clear(kpoints%native_operators(slot))
      kpoints%native_operators(slot)%source => rsmat
      ALLOCATE (kpoints%native_operators(slot)%matrices(SIZE(matrices, 1), SIZE(matrices, 2)))
      DO row = 1, SIZE(matrices, 2)
         DO ik = 1, SIZE(matrices, 1)
            CALL native_clone(matrices(ik, row), kpoints%native_operators(slot)%matrices(ik, row))
         END DO
      END DO
      IF (slot == kpoint_slot_s) CALL kpoint_clear_scf_smat(kpoints)
   END SUBROUTINE kpoint_operator_set_native

! **************************************************************************************************
!> \brief Remove explicitly registered operators when the representation is detached.
!> \param kpoints ...
! **************************************************************************************************
   SUBROUTINE kpoint_operator_clear_native(kpoints)
      TYPE(kpoint_type), INTENT(INOUT)                   :: kpoints

      INTEGER                                            :: slot

      DO slot = 1, kpoint_num_slots
         CALL kpoint_native_operator_clear(kpoints%native_operators(slot))
      END DO
      CALL kpoint_clear_scf_smat(kpoints)
   END SUBROUTINE kpoint_operator_clear_native

! **************************************************************************************************
!> \brief Find an explicitly registered source identity; never infer a representation from values.
!> \param kpoints ...
!> \param source ...
!> \return matching registered slot, or zero
! **************************************************************************************************
   INTEGER FUNCTION kpoint_operator_native_match(kpoints, source) RESULT(slot)
      TYPE(kpoint_type), INTENT(IN)                      :: kpoints
      TYPE(dbcsr_p_type), POINTER                        :: source(:, :)

      INTEGER                                            :: i

      slot = 0
      DO i = 1, kpoint_num_slots
         IF (ASSOCIATED(kpoints%native_operators(i)%source, source)) THEN
            CPASSERT(slot == 0)
            slot = i
         END IF
      END DO
   END FUNCTION kpoint_operator_native_match

! **************************************************************************************************
!> \brief A registered complete operator bypasses finite-image Fourier and lattice-FFT assembly.
!> \param kpoints ...
!> \param source ...
!> \return ...
! **************************************************************************************************
   LOGICAL FUNCTION kpoint_operator_has_native(kpoints, source) RESULT(native)
      TYPE(kpoint_type), INTENT(IN)                      :: kpoints
      TYPE(dbcsr_p_type), POINTER                        :: source(:, :)

      native = kpoint_operator_native_match(kpoints, source) > 0
   END FUNCTION kpoint_operator_has_native

! **************************************************************************************************
!> \brief Deep-copy a direct operator on the same BLACS layout.
!> \param source ...
!> \param TARGET ...
! **************************************************************************************************
   SUBROUTINE native_clone(source, TARGET)
      TYPE(cp_cfm_type), INTENT(IN)                      :: source
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: target

      CPASSERT(.NOT. ASSOCIATED(target%local_data))
      CALL cp_cfm_create(TARGET, source%matrix_struct)
      target%local_data(:, :) = source%local_data
   END SUBROUTINE native_clone

! **************************************************************************************************
!> \brief Capture immutable direct values for a driver-local prepared slot.
!> \param source ...
!> \param TARGET ...
! **************************************************************************************************
   SUBROUTINE native_snapshot(source, TARGET)
      TYPE(kpoint_native_operator_type), INTENT(IN)      :: source
      TYPE(kpoint_native_operator_type), INTENT(INOUT)   :: target

      INTEGER                                            :: ik, row

      CPASSERT(ALLOCATED(source%matrices))
      target%source => source%source
      ALLOCATE (target%matrices(SIZE(source%matrices, 1), SIZE(source%matrices, 2)))
      DO row = 1, SIZE(source%matrices, 2)
         DO ik = 1, SIZE(source%matrices, 1)
            CALL native_clone(source%matrices(ik, row), target%matrices(ik, row))
         END DO
      END DO
   END SUBROUTINE native_snapshot

! **************************************************************************************************
!> \brief Include BLACS source coordinates in the direct tile compatibility check.
!> \param left ...
!> \param right ...
!> \return ...
! **************************************************************************************************
   LOGICAL FUNCTION native_layout(left, right) RESULT(equivalent)
      TYPE(cp_fm_struct_type), POINTER                   :: left, right

      equivalent = cp_fm_struct_equivalent(left, right)
      equivalent = equivalent .AND. ALL(left%descriptor == right%descriptor)
   END FUNCTION native_layout

! **************************************************************************************************
!> \brief Copy an already distributed Bloch operator into a caller-owned complex or real matrix.
!> \param source ...
!> \param output destination on the same group layout
! **************************************************************************************************
   SUBROUTINE native_copy(source, output)
      TYPE(cp_cfm_type), INTENT(IN)                      :: source
      TYPE(kp_matrix_view_type), INTENT(IN)              :: output

      CPASSERT(native_layout(source%matrix_struct, output%matrix_struct))
      IF (ASSOCIATED(output%z)) THEN
         output%z(:, :) = source%local_data
      ELSE
         output%re(:, :) = REAL(source%local_data, dp)
      END IF
   END SUBROUTINE native_copy

! **************************************************************************************************
!> \brief Create an empty operator context.
!>        The context owns no buffers after this call; they are created on first
!>        use and released with the context.
!> \param ctx context to initialize
!> \param kpoints host k-point environment, referenced, not copied
!> \param ao_ao_fm optional legacy context template, checked for communicator compatibility only
!> \param nspin instance spin space of the owning driver call: the bound of
!>        the spin loop its start and finish calls iterate. Fixed for the
!>        lifetime of the context
!> \param density_adjoint return KS potentials in the dual of the symmetry-expanded density map
! **************************************************************************************************
   SUBROUTINE kpoint_operator_context_create(ctx, kpoints, ao_ao_fm, nspin, density_adjoint)

      TYPE(kpoint_operator_context_type), INTENT(OUT)    :: ctx
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(cp_fm_type), INTENT(IN), OPTIONAL             :: ao_ao_fm
      INTEGER, INTENT(IN)                                :: nspin
      LOGICAL, INTENT(IN), OPTIONAL                      :: density_adjoint

      CHARACTER(LEN=*), PARAMETER :: routineN = 'kpoint_operator_context_create'

      INTEGER                                            :: handle, ik

      CALL timeset(routineN, handle)

      CPASSERT(nspin >= 1)
      ctx%nspin = nspin
      CPASSERT(ASSOCIATED(kpoints))
      ctx%kpoints => kpoints
      IF (PRESENT(density_adjoint)) THEN
         IF (density_adjoint .AND. .NOT. kpoints%use_real_wfn) THEN
            DO ik = 1, kpoints%nkp
               IF (kpoints%kp_sym(ik)%kpoint_sym%apply_symmetry) ctx%density_adjoint = .TRUE.
            END DO
         END IF
      END IF
      IF (PRESENT(ao_ao_fm)) THEN
         IF (.NOT. ASSOCIATED(ao_ao_fm%matrix_struct%para_env, kpoints%blacs_env_all%para_env)) THEN
            CPABORT("R-to-K template must use the k-point host communicator")
         END IF
      END IF

      CALL timestop(handle)

   END SUBROUTINE kpoint_operator_context_create

! **************************************************************************************************
!> \brief Release the context together with every buffer it created.
!>        Call once, at the end of the fixed-layout scope that created the context.
!>        Every started instance must have been finished.
!> \param ctx context to release
! **************************************************************************************************
   SUBROUTINE kpoint_operator_context_release(ctx)

      TYPE(kpoint_operator_context_type), INTENT(INOUT)  :: ctx

      CHARACTER(LEN=*), PARAMETER :: routineN = 'kpoint_operator_context_release'

      INTEGER                                            :: handle, ispin, slot

      CALL timeset(routineN, handle)

      IF (ALLOCATED(ctx%status)) THEN
         CPASSERT(ALL(ctx%status == kpoint_slot_idle))
      END IF

      IF (ALLOCATED(ctx%rs)) THEN
         DO slot = 1, kpoint_num_slots
            CALL kpoint_native_operator_clear(ctx%native(slot))
            DO ispin = 1, ctx%nspin
               CALL rskp_values_release(ctx%rs(ispin, slot))
            END DO
         END DO
         DEALLOCATE (ctx%rs)
      END IF
      IF (ALLOCATED(ctx%rs_route)) THEN
         CALL rskp_route_release(ctx%rs_route)
         DEALLOCATE (ctx%rs_route)
      END IF
      IF (ALLOCATED(ctx%status)) DEALLOCATE (ctx%status)
      NULLIFY (ctx%kpoints)
      ctx%overlap_stored = .FALSE.

      CALL timestop(handle)

   END SUBROUTINE kpoint_operator_context_release

! **************************************************************************************************
!> \brief Prepare an immutable operator slot for group-local assembly.
!>        Refresh after the source values change, with every instance idle.
!>        Other prepared slots and structural routing remain valid. Without
!>        matrix_row, capture one row per instance spin; with matrix_row, store
!>        one row shared by all instance spins. mirror_sign controls the
!>        transpose relation of the transformed operator.
!> \param ctx context spanning the current initialized k-point environment
!> \param rsmat current real-space operator images
!> \param slot slot to replace (KS, S or T)
!> \param matrix_row optional explicit spin-free operator row
!> \param TARGET optional FM object defining the prepared-output layout
!> \param target_struct optional FM structure defining the prepared-output
!>        layout, as an alternative to TARGET
!> \param sab_nl optional source neighbor lists; defaults to the host AO lists
!> \param mirror_sign optional transpose sign (+1 Hermitian, -1 anti-Hermitian)
!> \param output optional final matrix destinations, without an intermediate cache
! **************************************************************************************************
   SUBROUTINE kpoint_operator_prepare(ctx, rsmat, slot, matrix_row, TARGET, target_struct, sab_nl, &
                                      mirror_sign, output)

      TYPE(kpoint_operator_context_type), INTENT(INOUT)  :: ctx
      TYPE(dbcsr_p_type), POINTER                        :: rsmat(:, :)
      INTEGER, INTENT(IN)                                :: slot
      INTEGER, INTENT(IN), OPTIONAL                      :: matrix_row
      TYPE(cp_fm_type), INTENT(IN), OPTIONAL             :: target
      TYPE(cp_fm_struct_type), OPTIONAL, POINTER         :: target_struct
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         OPTIONAL, POINTER                               :: sab_nl
      INTEGER, INTENT(IN), OPTIONAL                      :: mirror_sign
      TYPE(kp_matrix_view_type), INTENT(IN), OPTIONAL    :: output(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'kpoint_operator_prepare'

      INTEGER                                            :: compatible, handle, ikp, ispin, nk, &
                                                            nrow, output_mirror_sign, row
      INTEGER(KIND=int_8)                                :: workspace_bytes
      LOGICAL                                            :: ready, world_target
      TYPE(cp_fm_struct_type), POINTER                   :: fms
      TYPE(kp_matrix_view_type), ALLOCATABLE             :: views(:, :)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: source_sab

      CALL timeset(routineN, handle)
      CPASSERT(ASSOCIATED(ctx%kpoints))
      CPASSERT(.NOT. (PRESENT(TARGET) .AND. PRESENT(target_struct)))
      output_mirror_sign = 1
      IF (PRESENT(mirror_sign)) output_mirror_sign = mirror_sign
      CPASSERT(ABS(output_mirror_sign) == 1)
      IF (PRESENT(sab_nl)) THEN
         CPASSERT(ASSOCIATED(sab_nl))
         source_sab => sab_nl
      ELSE
         source_sab => ctx%kpoints%sab_nl
      END IF
      CPASSERT(ASSOCIATED(source_sab))
      CPASSERT(slot >= kpoint_slot_ks .AND. slot <= kpoint_slot_t)
      IF (ALLOCATED(ctx%status)) THEN
         CPASSERT(ALL(ctx%status == kpoint_slot_idle))
      END IF
      IF (.NOT. ALLOCATED(ctx%rs)) THEN
         ALLOCATE (ctx%rs(ctx%nspin, kpoint_num_slots))
      END IF
      DO ispin = 1, ctx%nspin
         CALL rskp_values_release(ctx%rs(ispin, slot))
      END DO
      nrow = ctx%nspin
      IF (PRESENT(matrix_row)) THEN
         CPASSERT(matrix_row >= 1 .AND. matrix_row <= SIZE(rsmat, 1))
         nrow = 1
      ELSE
         CPASSERT(SIZE(rsmat, 1) == ctx%nspin)
      END IF
      para_env => ctx%kpoints%blacs_env_all%para_env
      IF (PRESENT(target_struct)) THEN
         CPASSERT(ASSOCIATED(target_struct))
         fms => target_struct
      ELSE IF (PRESENT(TARGET)) THEN
         fms => target%matrix_struct
      ELSE
         fms => fm_pool_get_el_struct(ctx%kpoints%mpools%ao_ao_fm_pool)
      END IF
      CPASSERT(ASSOCIATED(fms))
      CALL kpoint_native_operator_clear(ctx%native(slot))
      row = kpoint_operator_native_match(ctx%kpoints, rsmat)
      IF (row /= 0) THEN
         ASSOCIATE (registered => ctx%kpoints%native_operators(row))
            DO ikp = 1, SIZE(registered%matrices, 1)
               CPASSERT(native_layout(fms, registered%matrices(ikp, 1)%matrix_struct))
            END DO
            IF (PRESENT(output)) THEN
               CPASSERT(SIZE(output, 1) == SIZE(registered%matrices, 1))
               CPASSERT(SIZE(output, 2) == nrow)
               DO ispin = 1, nrow
                  row = ispin
                  IF (PRESENT(matrix_row)) row = matrix_row
                  DO ikp = 1, SIZE(output, 1)
                     CALL native_copy(registered%matrices(ikp, row), output(ikp, ispin))
                  END DO
               END DO
            ELSE
               CALL native_snapshot(registered, ctx%native(slot))
               IF (PRESENT(matrix_row)) ctx%native(slot)%matrix_row = matrix_row
            END IF
         END ASSOCIATE
         CALL timestop(handle)
         RETURN
      END IF
      IF (ctx%density_adjoint .AND. slot == kpoint_slot_ks) THEN
         CPASSERT(SIZE(rsmat, 1) == nrow)
         IF (PRESENT(output)) THEN
            CALL kpoint_density_adjoint(ctx%kpoints, rsmat, output)
         ELSE
            ! The response kernel needs a snapshot until all local k groups have consumed it.
            nk = SIZE(ctx%kpoints%kp_env)
            ALLOCATE (views(nk, nrow), ctx%native(slot)%matrices(nk, nrow))
            ctx%native(slot)%source => rsmat
            DO ispin = 1, nrow
               DO ikp = 1, nk
                  CALL cp_cfm_create(ctx%native(slot)%matrices(ikp, ispin), fms)
                  views(ikp, ispin)%matrix_struct => fms
                  views(ikp, ispin)%z => ctx%native(slot)%matrices(ikp, ispin)%local_data
               END DO
            END DO
            CALL kpoint_density_adjoint(ctx%kpoints, rsmat, views)
         END IF
         CALL timestop(handle)
         RETURN
      END IF
      ! Group-local targets are routed through group leaders and broadcast
      ! within each group; world targets are routed directly to world ranks.
      world_target = ASSOCIATED(fms%para_env, para_env)
      compatible = MERGE(1, 0, world_target .OR. &
                         ASSOCIATED(fms%para_env, ctx%kpoints%para_env_kp))
      CALL para_env%min(compatible)
      IF (compatible == 0) THEN
         CPABORT("R-to-K output must use the host group or world communicator")
      END IF
      IF (.NOT. ALLOCATED(ctx%rs_route)) THEN
         ALLOCATE (ctx%rs_route)
         CALL rskp_route_create(rsmat, source_sab, ctx%kpoints%cell_to_index, fms, &
                                ctx%kpoints%blacs_env_all%para_env, ctx%kpoints%para_env_kp, &
                                ctx%kpoints%para_env_inter_kp, ctx%kpoints%rskp_transform, &
                                ctx%rs_route, ready)
         IF (.NOT. ready) THEN
            CPABORT("R-to-K route has an incompatible source or target layout")
         END IF
         IF (ctx%rs_route%transform%backend == rskp_backend_fft .OR. ctx%rs_route%world_target) THEN
            CALL cell_to_k_backend_prepare(ctx%rs_route, ctx%kpoints%xkp, ctx%kpoints%nkp_grid, rs_batch_bytes)
         ELSE
            CALL cell_to_k_backend_prepare(ctx%rs_route, &
                                           ctx%kpoints%xkp(:, ctx%kpoints%kp_range(1):ctx%kpoints%kp_range(2)), &
                                           ctx%kpoints%nkp_grid, rs_batch_bytes)
         END IF
      END IF
      compatible = MERGE(1, 0, cp_fm_struct_equivalent(fms, ctx%rs_route%matrix_struct))
      IF (world_target .NEQV. ctx%rs_route%world_target) compatible = 0
      DO ispin = 1, nrow
         row = ispin
         IF (PRESENT(matrix_row)) row = matrix_row
         IF (.NOT. rskp_compatible(ctx%rs_route, rsmat, row, source_sab)) compatible = 0
      END DO
      CALL para_env%min(compatible)
      IF (compatible == 0) THEN
         CPABORT("R-to-K snapshot has an incompatible layout")
      END IF
      IF (PRESENT(output) .AND. ctx%rs_route%transform%backend == rskp_backend_fft) THEN
         compatible = MERGE(1, 0, SIZE(output, 2) == nrow)
         DO ispin = 1, SIZE(output, 2)
            DO ikp = 1, SIZE(output, 1)
               IF (.NOT. cp_fm_struct_equivalent(fms, output(ikp, ispin)%matrix_struct)) compatible = 0
            END DO
         END DO
         CALL para_env%min(compatible)
         CPASSERT(compatible == 1)
      END IF
      IF (ctx%rs_route%transform%backend == rskp_backend_fft) THEN
         nk = SIZE(ctx%kpoints%xkp, 2)
         IF (.NOT. world_target) nk = SIZE(ctx%kpoints%kp_env)
         ! Retained inputs and outputs do not limit the temporary element tile.
         workspace_bytes = rs_batch_bytes
      END IF
      DO ispin = 1, nrow
         row = ispin
         IF (PRESENT(matrix_row)) row = matrix_row
         CALL rskp_capture(rsmat, row, ctx%rs_route, ctx%rs(ispin, slot), mirror_sign=output_mirror_sign)
         IF (ctx%rs_route%transform%backend == rskp_backend_fft) THEN
            IF (PRESENT(output)) THEN
               CPASSERT(SIZE(output, 1) == nk .AND. SIZE(output, 2) == nrow)
               CALL cell_to_k_sparse_fft(ctx%rs(ispin, slot), ctx%rs_route, ctx%kpoints%xkp, &
                                         ctx%kpoints%nkp_grid, ctx%kpoints%kp_dist, ctx%kpoints%para_env_inter_kp, &
                                         workspace_bytes, output=output(:, ispin))
            ELSE
               ALLOCATE (ctx%rs(ispin, slot)%fft_values( &
                         ctx%rs_route%element_first(SIZE(ctx%rs_route%element_first)) - 1, nk))
               CALL cell_to_k_sparse_fft(ctx%rs(ispin, slot), ctx%rs_route, ctx%kpoints%xkp, &
                                         ctx%kpoints%nkp_grid, ctx%kpoints%kp_dist, ctx%kpoints%para_env_inter_kp, &
                                         workspace_bytes, cache=ctx%rs(ispin, slot)%fft_values)
            END IF
            DEALLOCATE (ctx%rs(ispin, slot)%packed)
         END IF
      END DO
      IF (PRESENT(output) .AND. ctx%rs_route%transform%backend /= rskp_backend_fft) THEN
         CALL kpoint_operator_store_prepared(ctx, slot, output)
      END IF
      CALL timestop(handle)

   END SUBROUTINE kpoint_operator_prepare

! **************************************************************************************************
!> \brief Match an explicitly prepared row, sharing spin-free rows across spins.
!> \param ctx operator context
!> \param source live array identity identifying the prepared operation
!> \param ispin instance spin
!> \param slot prepared slot
!> \param matrix_row operator row
!> \return snapshot spin index, or zero when the prepared source does not match
! **************************************************************************************************
   FUNCTION kpoint_operator_rs_match(ctx, source, ispin, slot, matrix_row) RESULT(irs)

      TYPE(kpoint_operator_context_type), INTENT(IN)     :: ctx
      TYPE(dbcsr_p_type), POINTER                        :: source(:, :)
      INTEGER, INTENT(IN)                                :: ispin, slot, matrix_row
      INTEGER                                            :: irs

      INTEGER                                            :: i

      irs = 0
      IF (ASSOCIATED(ctx%native(slot)%source, source)) THEN
         i = ctx%native(slot)%matrix_row
         IF (i == 0) i = ispin
         IF (i == matrix_row) irs = ispin
         RETURN
      END IF
      IF (.NOT. ALLOCATED(ctx%rs)) RETURN
      i = ispin
      IF (.NOT. ASSOCIATED(ctx%rs(i, slot)%source)) i = 1
      IF (ASSOCIATED(ctx%rs(i, slot)%source, source) .AND. ctx%rs(i, slot)%matrix_row == matrix_row) irs = i

   END FUNCTION kpoint_operator_rs_match

! **************************************************************************************************
!> \brief Evaluate an immutable prepared operator with exclusively caller-owned output and scratch.
!>        Slots support independent worker evaluation through width-one batches.
!>        Source blocks must stay unchanged until the next collective refresh.
!> \param ctx prepared read-only context
!> \param ispin instance spin
!> \param slot operator slot
!> \param ik global k index owned by this group
!> \param TARGET optional private complex singleton output
!> \param fm_re optional private real output instead of TARGET
! **************************************************************************************************
   SUBROUTINE kpoint_operator_evaluate(ctx, ispin, slot, ik, TARGET, fm_re)
      TYPE(kpoint_operator_context_type), INTENT(IN)     :: ctx
      INTEGER, INTENT(IN)                                :: ispin, slot, ik
      TYPE(cp_cfm_type), INTENT(INOUT), OPTIONAL         :: target
      TYPE(cp_fm_type), INTENT(INOUT), OPTIONAL, TARGET  :: fm_re

      INTEGER                                            :: first, nc, row
      REAL(KIND=dp), ALLOCATABLE                         :: work(:)
      TYPE(kp_matrix_view_type)                          :: output(1)

      CPASSERT(PRESENT(TARGET) .NEQV. PRESENT(fm_re))
      IF (PRESENT(TARGET)) THEN
         output(1)%matrix_struct => target%matrix_struct
         output(1)%z => target%local_data
      ELSE
         output(1)%matrix_struct => fm_re%matrix_struct
         output(1)%re => fm_re%local_data
      END IF
      IF (ASSOCIATED(ctx%native(slot)%source)) THEN
         first = ik - ctx%kpoints%kp_range(1) + 1
         CPASSERT(first >= 1 .AND. first <= SIZE(ctx%native(slot)%matrices, 1))
         row = ctx%native(slot)%matrix_row
         IF (row == 0) row = ispin
         CALL native_copy(ctx%native(slot)%matrices(first, row), output(1))
         RETURN
      END IF
      IF (ctx%rs_route%world_target) THEN
         CPASSERT(ik >= 1 .AND. ik <= ctx%kpoints%nkp)
      ELSE
         CPASSERT(ik >= ctx%kpoints%kp_range(1))
         CPASSERT(ik <= ctx%kpoints%kp_range(2))
      END IF
      row = ispin
      IF (.NOT. ASSOCIATED(ctx%rs(row, slot)%source)) row = 1
      CPASSERT(ASSOCIATED(ctx%rs(row, slot)%source))
      first = ik
      IF (.NOT. ctx%rs_route%world_target) first = ik - ctx%kpoints%kp_range(1) + 1
      nc = MERGE(2, 1, PRESENT(TARGET))
      ALLOCATE (work(INT(nc, int_8)*ctx%rs_route%transform%max_per_k))
      CALL cell_to_k_backend_evaluate_batch(ctx%rs(row, slot), ctx%rs_route, &
                                            ctx%kpoints%xkp(:, ik:ik), first, work, output)
      IF (ctx%kpoints%use_real_wfn .AND. PRESENT(TARGET)) target%local_data(:, :)%im = 0.0_dp
   END SUBROUTINE kpoint_operator_evaluate

! **************************************************************************************************
!> \brief Mark a prepared operator for a round, including inactive groups.
!>        Finish every started instance before preparing another snapshot.
!> \param ctx context created by kpoint_operator_context_create
!> \param ikp global round, up to the maximum k-point count across groups
!> \param ispin instance spin: keys the bookkeeping
!> \param rsmat source identity of the immutable snapshot captured by prepare
!> \param slot prepared instance slot
!> \param matrix_row row of rsmat to transform. Spin-free operators such
!>        as S and T must pass kpoint_spin_free: their first matrix
!>        dimension counts derivatives, not spins. A spin index is out of
!>        bounds in plain SCF, but with derivatives stored it reads another
!>        valid row silently
! **************************************************************************************************
   SUBROUTINE kpoint_operator_start(ctx, ikp, ispin, rsmat, slot, matrix_row)

      TYPE(kpoint_operator_context_type), INTENT(INOUT)  :: ctx
      INTEGER, INTENT(IN)                                :: ikp, ispin
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rsmat
      INTEGER, INTENT(IN)                                :: slot, matrix_row

      CHARACTER(LEN=*), PARAMETER :: routineN = 'kpoint_operator_start'

      INTEGER                                            :: handle, irs, kpmax

      CALL timeset(routineN, handle)

      CPASSERT(ASSOCIATED(ctx%kpoints))
      CPASSERT(ASSOCIATED(ctx%kpoints%sab_nl))
      ! The instance spin is bounded by the spin space declared at creation;
      ! the matrix row by this operator's own rows. The two bounds differ for
      ! spin-free operators such as S, whose first dimension counts
      ! real-space blocks.
      CPASSERT(ispin >= 1 .AND. ispin <= ctx%nspin)
      CPASSERT(matrix_row >= 1 .AND. matrix_row <= SIZE(rsmat, 1))
      kpmax = MAXVAL(ctx%kpoints%kp_dist(2, :) - ctx%kpoints%kp_dist(1, :) + 1)
      CPASSERT(ikp >= 1 .AND. ikp <= kpmax)
      CPASSERT(slot >= kpoint_slot_ks .AND. slot <= kpoint_slot_t)
      ! State is per round; no communication is deferred to finish.
      IF (.NOT. ALLOCATED(ctx%status)) THEN
         ALLOCATE (ctx%status(kpmax, ctx%nspin, kpoint_num_slots))
         ctx%status(:, :, :) = kpoint_slot_idle
      END IF
      CPASSERT(ctx%status(ikp, ispin, slot) == kpoint_slot_idle)
      irs = kpoint_operator_rs_match(ctx, rsmat, ispin, slot, matrix_row)
      IF (irs == 0) THEN
         CPABORT("Operator start requires a matching prepared source row")
      END IF
      ctx%status(ikp, ispin, slot) = kpoint_slot_local

      CALL timestop(handle)

   END SUBROUTINE kpoint_operator_start

! **************************************************************************************************
!> \brief Evaluate a started instance on its owning group and return the slot to idle.
!> \param ctx context that started the instance
!> \param ikp global round of the start call
!> \param ispin spin component of the start call
!> \param slot slot of the start call
!> \param cmat caller-allocated complex matrix that receives the operator.
!>        It must share the distribution of the k-point group. Unchanged on
!>        groups without a k point in this round
!> \param fm_re optional real FM output instead of cmat for real wavefunctions, on the group layout
! **************************************************************************************************
   SUBROUTINE kpoint_operator_finish(ctx, ikp, ispin, slot, cmat, fm_re)

      TYPE(kpoint_operator_context_type), INTENT(INOUT)  :: ctx
      INTEGER, INTENT(IN)                                :: ikp, ispin, slot
      TYPE(cp_cfm_type), OPTIONAL                        :: cmat
      TYPE(cp_fm_type), OPTIONAL                         :: fm_re

      CHARACTER(LEN=*), PARAMETER :: routineN = 'kpoint_operator_finish'

      INTEGER                                            :: handle, ik, irs, kpmax
      INTEGER, DIMENSION(2)                              :: kp_range

      CALL timeset(routineN, handle)

      CPASSERT(ASSOCIATED(ctx%kpoints))
      CPASSERT(ALLOCATED(ctx%status))
      kpmax = SIZE(ctx%status, 1)
      CPASSERT(ikp >= 1 .AND. ikp <= kpmax)
      CPASSERT(ispin >= 1 .AND. ispin <= ctx%nspin)
      CPASSERT(slot >= kpoint_slot_ks .AND. slot <= kpoint_slot_t)
      CPASSERT(ctx%status(ikp, ispin, slot) /= kpoint_slot_idle)
      CPASSERT(PRESENT(cmat) .NEQV. PRESENT(fm_re))
      CPASSERT(.NOT. PRESENT(fm_re) .OR. ctx%kpoints%use_real_wfn)
      kp_range = ctx%kpoints%kp_range
      CPASSERT(ctx%status(ikp, ispin, slot) == kpoint_slot_local)
      irs = ispin
      IF (.NOT. ASSOCIATED(ctx%native(slot)%source)) THEN
         IF (.NOT. ASSOCIATED(ctx%rs(irs, slot)%source)) irs = 1
      END IF
      ik = kp_range(1) + ikp - 1
      IF (ik <= kp_range(2)) THEN
         CALL kpoint_operator_evaluate(ctx, irs, slot, ik, cmat, fm_re=fm_re)
      END IF
      ctx%status(ikp, ispin, slot) = kpoint_slot_idle

      CALL timestop(handle)

   END SUBROUTINE kpoint_operator_finish

! **************************************************************************************************
!> \brief Evaluate one operator round into a complex or real full matrix.
!>        The destination must match the prepared layout. Inactive groups leave it unchanged.
!>        Without a slot, get collectively refreshes the source before evaluation.
!> \param ctx context created by kpoint_operator_context_create
!> \param ikp global round, up to the maximum k-point count across groups
!> \param ispin instance spin: bounds-checked against the context spin space
!> \param rsmat real-space image matrices of the operator
!> \param cmat complex matrix output
!> \param fm_re real matrix output for real wavefunctions
!> \param matrix_row row of rsmat to transform. Spin-free operators such
!>        as S and T must pass kpoint_spin_free: their first matrix
!>        dimension counts derivatives, not spins. A spin index is out of
!>        bounds in plain SCF, but with derivatives stored it reads another
!>        valid row silently
!> \param slot optional prepared slot; a missing or mismatched snapshot aborts
! **************************************************************************************************
   SUBROUTINE kpoint_operator_get(ctx, ikp, ispin, rsmat, cmat, fm_re, matrix_row, slot)

      TYPE(kpoint_operator_context_type), INTENT(INOUT)  :: ctx
      INTEGER, INTENT(IN)                                :: ikp, ispin
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rsmat
      TYPE(cp_cfm_type), OPTIONAL                        :: cmat
      TYPE(cp_fm_type), OPTIONAL                         :: fm_re
      INTEGER, INTENT(IN)                                :: matrix_row
      INTEGER, INTENT(IN), OPTIONAL                      :: slot

      CHARACTER(LEN=*), PARAMETER :: routineN = 'kpoint_operator_get'

      INTEGER                                            :: handle, ik, irs, kpmax, selected_slot

      CALL timeset(routineN, handle)

      CPASSERT(ASSOCIATED(ctx%kpoints))
      CPASSERT(PRESENT(cmat) .NEQV. PRESENT(fm_re))
      CPASSERT(.NOT. PRESENT(fm_re) .OR. ctx%kpoints%use_real_wfn)
      CPASSERT(ASSOCIATED(ctx%kpoints%sab_nl))
      CPASSERT(ispin >= 1 .AND. ispin <= ctx%nspin)
      CPASSERT(matrix_row >= 1 .AND. matrix_row <= SIZE(rsmat, 1))
      kpmax = MAXVAL(ctx%kpoints%kp_dist(2, :) - ctx%kpoints%kp_dist(1, :) + 1)
      CPASSERT(ikp >= 1 .AND. ikp <= kpmax)
      selected_slot = kpoint_slot_ks
      IF (PRESENT(slot)) THEN
         selected_slot = slot
      ELSE
         CALL kpoint_operator_prepare(ctx, rsmat, selected_slot, matrix_row=matrix_row)
      END IF
      CPASSERT(selected_slot >= kpoint_slot_ks .AND. selected_slot <= kpoint_slot_t)
      irs = kpoint_operator_rs_match(ctx, rsmat, ispin, selected_slot, matrix_row)
      IF (irs == 0) THEN
         CPABORT("Operator get requires a matching prepared source row")
      END IF
      ik = ctx%kpoints%kp_range(1) + ikp - 1
      IF (ik <= ctx%kpoints%kp_range(2)) THEN
         CALL kpoint_operator_evaluate(ctx, irs, selected_slot, ik, cmat, fm_re=fm_re)
      END IF

      CALL timestop(handle)

   END SUBROUTINE kpoint_operator_get

! **************************************************************************************************
!> \brief Read a cached operator inside a group-local OT loop.
!>        Every group layout requires collective cache preparation before entering the loop.
!>        This routine copies the prepared cache, without recomputing the real-space transform.
!> \param cache operator on the k-point group
!> \param matrix_re newly initialized sparse real output
!> \param matrix_im newly initialized sparse imaginary output
! **************************************************************************************************
   SUBROUTINE kpoint_operator_get_local(cache, matrix_re, matrix_im)
      TYPE(kpoint_ot_operator_type), INTENT(IN)          :: cache
      TYPE(dbcsr_type), POINTER                          :: matrix_re, matrix_im

      CALL dbcsr_init_p(matrix_re)
      CALL dbcsr_init_p(matrix_im)
      IF (ASSOCIATED(cache%cfm%matrix_struct)) THEN
         CALL copy_cfm_re_to_dbcsr_bc(cache%cfm, matrix_re)
         CALL copy_cfm_im_to_dbcsr_bc(cache%cfm, matrix_im)
      ELSE
         CPASSERT(ASSOCIATED(cache%fm%matrix_struct))
         CALL copy_fm_to_dbcsr_bc(cache%fm, matrix_re)
         CALL copy_fm_to_dbcsr_bc(cache%fm, matrix_im)
         CALL dbcsr_set(matrix_im, 0.0_dp)
      END IF
   END SUBROUTINE kpoint_operator_get_local

! **************************************************************************************************
!> \brief Fill caller-owned matrices for one operator row, including independent history snapshots.
!>        Preparation is collective. One-rank groups evaluate k points
!>        concurrently, with no MPI or matrix allocation/refcounts inside the worker loop.
!> \param kpoints host environment
!> \param ao_ao_fm global-layout template
!> \param rsmat current real-space images
!> \param slot operator slot
!> \param cmat allocated group-local outputs, one per locally owned k point
!> \param matrix_row source row; S/T use kpoint_spin_free
! **************************************************************************************************
   SUBROUTINE kpoint_operator_get_all(kpoints, ao_ao_fm, rsmat, slot, cmat, matrix_row)
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(cp_fm_type), INTENT(IN)                       :: ao_ao_fm
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rsmat
      INTEGER, INTENT(IN)                                :: slot
      TYPE(cp_cfm_type), DIMENSION(:), INTENT(INOUT)     :: cmat
      INTEGER, INTENT(IN)                                :: matrix_row

      CHARACTER(LEN=*), PARAMETER :: routineN = 'kpoint_operator_get_all'

      INTEGER                                            :: handle, ik, ikp, kplocal, kpmax, &
                                                            nworkers, width
      INTEGER(KIND=int_8)                                :: work_size
      TYPE(kpoint_operator_context_type)                 :: ctx

      CALL timeset(routineN, handle)
      kplocal = SIZE(kpoints%kp_env)
      CPASSERT(SIZE(cmat) == kplocal .AND. kplocal > 0)
      CALL kpoint_operator_context_create(ctx, kpoints, ao_ao_fm, 1)
      CALL kpoint_operator_prepare(ctx, rsmat, slot, matrix_row=matrix_row)
      IF (kpoints%para_env_kp%num_pe == 1) THEN
         nworkers = 1
!$       nworkers = MIN(omp_get_max_threads(), kplocal)
         CALL kpoint_operator_batch_size(ctx, nworkers, 1, width, work_size)
!$OMP PARALLEL DEFAULT(NONE) NUM_THREADS(nworkers) SHARED(ctx,kpoints,cmat,slot,kplocal) &
!$OMP PRIVATE(ikp,ik)
!$OMP DO SCHEDULE(DYNAMIC, 1)
         DO ikp = 1, kplocal
            ik = kpoints%kp_range(1) + ikp - 1
            CALL kpoint_operator_evaluate(ctx, 1, slot, ik, cmat(ikp))
         END DO
!$OMP END DO
!$OMP END PARALLEL
      ELSE
         kpmax = MAXVAL(kpoints%kp_dist(2, :) - kpoints%kp_dist(1, :) + 1)
         DO ikp = 1, kpmax
            CALL kpoint_operator_get(ctx, ikp, 1, rsmat, cmat=cmat(MIN(ikp, kplocal)), &
                                     matrix_row=matrix_row, slot=slot)
         END DO
      END IF
      CALL kpoint_operator_context_release(ctx)
      CALL timestop(handle)
   END SUBROUTINE kpoint_operator_get_all

! **************************************************************************************************
!> \brief Fill OT caches through the common prepared batch evaluator.
!>        Each worker owns a k tile and spin. Direct/mirrored destinations
!>        share contractions; packed input is immutable and reused across k tiles.
!> \param ctx prepared group-local context
!> \param slot operator slot
!> \param output destinations by local k point and spin
! **************************************************************************************************
   SUBROUTINE kpoint_operator_store_prepared(ctx, slot, output)
      TYPE(kpoint_operator_context_type), INTENT(INOUT)  :: ctx
      INTEGER, INTENT(IN)                                :: slot
      TYPE(kp_matrix_view_type), INTENT(IN)              :: output(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'kpoint_operator_store_prepared'

      INTEGER                                            :: first, handle, ispin, last, nc, nk, &
                                                            nrows, nworkers, width
      INTEGER(KIND=int_8)                                :: work_size
      REAL(KIND=dp), ALLOCATABLE                         :: work(:)

      CALL timeset(routineN, handle)
      nk = SIZE(output, 1)
      nrows = SIZE(output, 2)
      IF (nk == 0) THEN
         CALL timestop(handle)
         RETURN
      END IF
      nc = MERGE(1, 2, ctx%kpoints%use_real_wfn)
      nworkers = 1
!$    nworkers = omp_get_max_threads()
      CALL rskp_batch_size(ctx%rs_route, nk, nc, nworkers, 0, rs_batch_bytes, width, work_size)
!$OMP PARALLEL DEFAULT(NONE) NUM_THREADS(nworkers) &
!$OMP SHARED(ctx,slot,output,nk,nrows,width,work_size) PRIVATE(work,first,last,ispin)
      ALLOCATE (work(work_size))
!$OMP DO COLLAPSE(2) SCHEDULE(DYNAMIC, 1)
      DO first = 1, nk, width
         DO ispin = 1, nrows
            last = MIN(nk, first + width - 1)
            CALL cell_to_k_backend_evaluate_batch(ctx%rs(ispin, slot), ctx%rs_route, &
                                                  ctx%kpoints%xkp(:, ctx%kpoints%kp_range(1) + first - 1: &
                                                                  ctx%kpoints%kp_range(1) + last - 1), &
                                                  first, work, output=output(first:last, ispin))
         END DO
      END DO
!$OMP END DO
      DEALLOCATE (work)
!$OMP END PARALLEL
      CALL timestop(handle)
   END SUBROUTINE kpoint_operator_store_prepared

! **************************************************************************************************
!> \brief Size local k tiles, budgeting operator outputs and block scratch over all workers.
!>        A block exceeding the budget is processed by one worker with one k point.
!>        OT writes existing caches and distributes block/spin jobs; dense callers distribute k tiles.
!> \param ctx prepared group-local context
!> \param nworkers requested workers, reduced to fit the minimum working set
!> \param nmatrices simultaneously retained complex operator tiles; zero writes existing operator caches
!> \param width number of k points per worker
!> \param work_size real block scratch elements per worker
! **************************************************************************************************
   SUBROUTINE kpoint_operator_batch_size(ctx, nworkers, nmatrices, width, work_size)
      TYPE(kpoint_operator_context_type), INTENT(IN)     :: ctx
      INTEGER, INTENT(INOUT)                             :: nworkers
      INTEGER, INTENT(IN)                                :: nmatrices
      INTEGER, INTENT(OUT)                               :: width
      INTEGER(KIND=int_8), INTENT(OUT)                   :: work_size

      INTEGER                                            :: nc, nk

      CPASSERT(nmatrices >= 0 .AND. nworkers > 0)
      nk = SIZE(ctx%kpoints%kp_env)
      IF (.NOT. ALLOCATED(ctx%rs_route)) THEN
         width = 1
         work_size = 1
         nworkers = MAX(1, MIN(nworkers, nk))
         RETURN
      END IF
      IF (ctx%rs_route%world_target) nk = ctx%kpoints%nkp
      nc = MERGE(1, 2, ctx%kpoints%use_real_wfn)
      CALL rskp_batch_size(ctx%rs_route, nk, nc, nworkers, nmatrices, rs_batch_bytes, width, work_size)
   END SUBROUTINE kpoint_operator_batch_size

! **************************************************************************************************
!> \brief Deliver a complex k tile using real block/image contractions or the prepared FFT cache.
!>        The prepared route and snapshots are immutable; workers share no output or scratch.
!> \param ctx prepared group-local context
!> \param ispin operator spin
!> \param slot prepared operator slot
!> \param first_k first global k index
!> \param batch complex output (local row, local column, k point), including padding
!> \param work private real scratch sized by kpoint_operator_batch_size
! **************************************************************************************************
   SUBROUTINE kpoint_operator_evaluate_batch(ctx, ispin, slot, first_k, batch, work)
      TYPE(kpoint_operator_context_type), INTENT(IN)     :: ctx
      INTEGER, INTENT(IN)                                :: ispin, slot, first_k
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(OUT), TARGET  :: batch(:, :, :)
      REAL(KIND=dp), CONTIGUOUS, INTENT(INOUT), TARGET   :: work(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'kpoint_operator_evaluate_batch'

      INTEGER                                            :: first, handle, j, nc, nr, spin, width
      TYPE(kp_matrix_view_type)                          :: output(SIZE(batch, 3))

      CALL timeset(routineN, handle)
      IF (ASSOCIATED(ctx%native(slot)%source)) THEN
         first = first_k - ctx%kpoints%kp_range(1) + 1
         CPASSERT(first >= 1)
         CPASSERT(first + SIZE(batch, 3) - 1 <= SIZE(ctx%native(slot)%matrices, 1))
         spin = ctx%native(slot)%matrix_row
         IF (spin == 0) spin = ispin
         batch(:, :, :) = (0.0_dp, 0.0_dp)
         DO j = 1, SIZE(batch, 3)
            ASSOCIATE (values => ctx%native(slot)%matrices(first + j - 1, spin)%local_data)
               nr = SIZE(values, 1)
               nc = SIZE(values, 2)
               CPASSERT(SIZE(batch, 1) >= nr .AND. SIZE(batch, 2) >= nc)
               batch(:nr, :nc, j) = values
            END ASSOCIATE
         END DO
         CALL timestop(handle)
         RETURN
      END IF
      CPASSERT(SIZE(batch, 1) >= ctx%rs_route%nrow)
      CPASSERT(SIZE(batch, 2) >= ctx%rs_route%ncol)
      width = SIZE(batch, 3)
      IF (ctx%rs_route%world_target) THEN
         CPASSERT(first_k >= 1 .AND. first_k + width - 1 <= ctx%kpoints%nkp)
      ELSE
         CPASSERT(first_k >= ctx%kpoints%kp_range(1))
         CPASSERT(first_k + width - 1 <= ctx%kpoints%kp_range(2))
      END IF
      spin = ispin
      IF (.NOT. ASSOCIATED(ctx%rs(spin, slot)%source)) spin = 1
      CPASSERT(ASSOCIATED(ctx%rs(spin, slot)%source))
      first = first_k
      IF (.NOT. ctx%rs_route%world_target) first = first_k - ctx%kpoints%kp_range(1) + 1
      CPASSERT(SIZE(batch, 1) == ctx%rs_route%matrix_struct%local_leading_dimension)
      DO j = 1, width
         output(j)%matrix_struct => ctx%rs_route%matrix_struct
         output(j)%z => batch(:, :, j)
      END DO
      CALL cell_to_k_backend_evaluate_batch(ctx%rs(spin, slot), ctx%rs_route, &
                                            ctx%kpoints%xkp(:, first_k:first_k + width - 1), &
                                            first, work, output)
      CALL timestop(handle)
   END SUBROUTINE kpoint_operator_evaluate_batch

! **************************************************************************************************
!> \brief Prepare real or complex operator caches for OT without entering an SCF eigensolver.
!>        H (or the initialization density) retains all source spins and is refreshed on each call.
!>        S is stored once per context; the caller controls when to prepare T.
!>        Outputs survive the context. Only routing and scratch persist between calls.
!> \param ctx context with fixed geometry, AO layout and spin capacity
!> \param matrix_ks Hamiltonian or initialization density
!> \param matrix_s spin-free overlap
!> \param matrix_t optional spin-free kinetic operator; absent leaves the existing kinetic cache alone
! **************************************************************************************************
   SUBROUTINE kpoint_operator_store(ctx, matrix_ks, matrix_s, matrix_t)
      TYPE(kpoint_operator_context_type), INTENT(INOUT)  :: ctx
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_ks, matrix_s
      TYPE(dbcsr_p_type), DIMENSION(:, :), OPTIONAL, &
         POINTER                                         :: matrix_t

      CHARACTER(LEN=*), PARAMETER :: routineN = 'kpoint_operator_store'
      INTEGER                                            :: handle, ikp, ispin, nspin
      LOGICAL                                            :: kinetic
      TYPE(cp_fm_struct_type), POINTER                   :: matrix_struct
      TYPE(kpoint_env_type), POINTER                     :: kp
      TYPE(kpoint_type), POINTER                         :: kpoints

      CALL timeset(routineN, handle)
      kpoints => ctx%kpoints
      nspin = SIZE(matrix_ks, 1)
      CPASSERT(nspin == 1 .OR. nspin == ctx%nspin)
      kinetic = PRESENT(matrix_t)
      IF (kinetic) kinetic = ASSOCIATED(matrix_t)
      matrix_struct => fm_pool_get_el_struct(kpoints%mpools%ao_ao_fm_pool)
      DO ikp = 1, SIZE(kpoints%kp_env)
         kp => kpoints%kp_env(ikp)
         IF (ALLOCATED(kp%ot_hmat)) THEN
            IF (SIZE(kp%ot_hmat) /= nspin) THEN
               DO ispin = 1, SIZE(kp%ot_hmat)
                  CALL cp_fm_release(kp%ot_hmat(ispin)%fm)
                  CALL cp_cfm_release(kp%ot_hmat(ispin)%cfm)
               END DO
               DEALLOCATE (kp%ot_hmat)
            END IF
         END IF
         IF (.NOT. ALLOCATED(kp%ot_hmat)) ALLOCATE (kp%ot_hmat(nspin))
      END DO
      IF (ctx%density_adjoint .AND. .NOT. ctx%overlap_stored) THEN
         CALL calibrate_symmetry_phases(kpoints, matrix_s, matrix_s(1, 1)%matrix, kpoints%sab_nl, kpoints%cell_to_index)
      END IF
      CALL store_slot(matrix_ks, kpoint_slot_ks, nspin)
      IF (.NOT. ctx%overlap_stored) THEN
         CALL store_slot(matrix_s, kpoint_slot_s, 1)
         ctx%overlap_stored = .TRUE.
      END IF
      IF (kinetic) CALL store_slot(matrix_t, kpoint_slot_t, 1)
      CALL timestop(handle)

   CONTAINS

! **************************************************************************************************
!> \brief ...
!> \param rsmat ...
!> \param slot ...
!> \param nrows ...
! **************************************************************************************************
      SUBROUTINE store_slot(rsmat, slot, nrows)
         TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rsmat
         INTEGER, INTENT(IN)                                :: slot, nrows

         INTEGER                                            :: ik, ispin
         TYPE(cp_fm_struct_type), POINTER                   :: previous
         TYPE(kp_matrix_view_type), ALLOCATABLE             :: destinations(:, :)
         TYPE(kpoint_ot_operator_type), POINTER             :: cache

         ALLOCATE (destinations(SIZE(kpoints%kp_env), nrows))
         DO ik = 1, SIZE(kpoints%kp_env)
            kp => kpoints%kp_env(ik)
            DO ispin = 1, nrows
               SELECT CASE (slot)
               CASE (kpoint_slot_ks)
                  cache => kp%ot_hmat(ispin)
               CASE (kpoint_slot_s)
                  cache => kp%ot_smat
               CASE (kpoint_slot_t)
                  cache => kp%ot_tmat
               END SELECT
               previous => cache%fm%matrix_struct
               IF (.NOT. kpoints%use_real_wfn) previous => cache%cfm%matrix_struct
               IF (ASSOCIATED(previous)) THEN
                  IF (.NOT. cp_fm_struct_equivalent(previous, matrix_struct)) NULLIFY (previous)
               END IF
               IF (.NOT. ASSOCIATED(previous)) THEN
                  CALL cp_fm_release(cache%fm)
                  CALL cp_cfm_release(cache%cfm)
                  IF (kpoints%use_real_wfn) THEN
                     CALL cp_fm_create(cache%fm, matrix_struct)
                  ELSE
                     CALL cp_cfm_create(cache%cfm, matrix_struct)
                  END IF
               END IF
               destinations(ik, ispin)%matrix_struct => matrix_struct
               IF (kpoints%use_real_wfn) THEN
                  destinations(ik, ispin)%re => cache%fm%local_data
               ELSE
                  destinations(ik, ispin)%z => cache%cfm%local_data
               END IF
            END DO
         END DO
         IF (slot == kpoint_slot_ks .AND. nrows == ctx%nspin) THEN
            CALL kpoint_operator_prepare(ctx, rsmat, slot, output=destinations)
         ELSE
            CALL kpoint_operator_prepare(ctx, rsmat, slot, matrix_row=kpoint_spin_free, output=destinations)
         END IF
         ! The OT caches now own the results. Do not retain source block
         ! pointers or duplicate snapshots across Hamiltonian rebuilds.
         IF (ALLOCATED(ctx%rs)) THEN
            DO ispin = 1, ctx%nspin
               CALL rskp_values_release(ctx%rs(ispin, slot))
            END DO
         END IF
      END SUBROUTINE store_slot

   END SUBROUTINE kpoint_operator_store

! **************************************************************************************************
!> \brief Transfer complete operators between k-point groups on a common communicator.
!> \param source_mesh ...
!> \param target_mesh ...
!> \param source_indices SCF index for each target k point, negative for time reversal
!> \param rsmat operator identity shared by both meshes
!> \param slot ...
!> \param physical_indices Optional nonzero indices of explicit symmetry partners
!> \param physical Optional complete operators indexed by physical point and source row
! **************************************************************************************************
   SUBROUTINE kpoint_operator_copy_native(source_mesh, target_mesh, source_indices, rsmat, slot, &
                                          physical_indices, physical)
      TYPE(kpoint_type), POINTER                         :: source_mesh, target_mesh
      INTEGER, INTENT(IN)                                :: source_indices(:)
      TYPE(dbcsr_p_type), POINTER                        :: rsmat(:, :)
      INTEGER, INTENT(IN)                                :: slot
      INTEGER, INTENT(IN), OPTIONAL                      :: physical_indices(:)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: physical(:, :, :, :)

      INTEGER                                            :: col, dst, ik, local_row, point, row, src
      TYPE(cp_cfm_type)                                  :: destination, source
      TYPE(cp_cfm_type), ALLOCATABLE                     :: matrices(:, :)
      TYPE(cp_fm_struct_type), POINTER                   :: layout

      CPASSERT(ASSOCIATED(source_mesh%para_env, target_mesh%para_env))
      CPASSERT(SIZE(source_indices) == target_mesh%nkp)
      CPASSERT(kpoint_operator_native_match(source_mesh, rsmat) == slot)
      CPASSERT(PRESENT(physical_indices) .EQV. PRESENT(physical))
      IF (PRESENT(physical_indices)) THEN
         CPASSERT(SIZE(physical_indices) == SIZE(source_indices))
         CPASSERT(SIZE(physical, 4) == SIZE(rsmat, 1))
      END IF
      ALLOCATE (matrices(SIZE(target_mesh%kp_env), SIZE(rsmat, 1)))
      DO row = 1, SIZE(matrices, 2)
         DO dst = 1, SIZE(matrices, 1)
            layout => target_mesh%kp_env(dst)%density_struct
            CALL cp_cfm_create(matrices(dst, row), layout)
         END DO
         DO ik = 1, SIZE(source_indices)
            src = ABS(source_indices(ik)) - source_mesh%kp_range(1) + 1
            dst = ik - target_mesh%kp_range(1) + 1
            IF (PRESENT(physical_indices)) THEN
               point = physical_indices(ik)
               IF (point > 0) THEN
                  IF (dst > 0 .AND. dst <= SIZE(matrices, 1)) THEN
                     layout => matrices(dst, row)%matrix_struct
                     matrices(dst, row)%local_data = z_zero
                     DO col = 1, SIZE(layout%col_indices)
                        DO local_row = 1, SIZE(layout%row_indices)
                           matrices(dst, row)%local_data(local_row, col) = &
                              physical(layout%row_indices(local_row), layout%col_indices(col), point, row)
                        END DO
                     END DO
                  END IF
                  CYCLE
               END IF
            END IF
            source = cp_cfm_type()
            destination = cp_cfm_type()
            IF (src > 0 .AND. src <= SIZE(source_mesh%kp_env)) THEN
               source = source_mesh%native_operators(slot)%matrices(src, row)
            END IF
            IF (dst > 0 .AND. dst <= SIZE(matrices, 1)) destination = matrices(dst, row)
            CALL cp_cfm_copy_general(source, destination, source_mesh%para_env)
            IF (source_indices(ik) < 0 .AND. ASSOCIATED(destination%local_data)) THEN
               destination%local_data(:, :) = CONJG(destination%local_data)
            END IF
         END DO
      END DO
      CALL kpoint_operator_set_native(target_mesh, rsmat, slot, matrices)
      DO row = 1, SIZE(matrices, 2)
         DO dst = 1, SIZE(matrices, 1)
            CALL cp_cfm_release(matrices(dst, row))
         END DO
      END DO
   END SUBROUTINE kpoint_operator_copy_native

END MODULE qs_kpoint_operators
