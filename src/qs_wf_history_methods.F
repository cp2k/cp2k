!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Storage of past states of the qs_env.
!>      Methods to interpolate (or actually normally extrapolate) the
!>      new guess for density and wavefunctions.
!> \note
!>      Most of the last snapshot should actually be in qs_env, but taking
!>      advantage of it would make the programming much convoluted
!> \par History
!>      02.2003 created [fawzi]
!>      11.2003 Joost VandeVondele : Implemented Nth order PS extrapolation
!>      02.2005 modified for KG_GPW [MI]
!> \author fawzi
! **************************************************************************************************
MODULE qs_wf_history_methods
   USE bibliography,                    ONLY: Kolafa2004,&
                                              Kuhne2007,&
                                              VandeVondele2005a,&
                                              cite_reference
   USE cell_types,                      ONLY: cell_type,&
                                              pbc,&
                                              real_to_scaled
   USE cp_cfm_basic_linalg,             ONLY: cp_cfm_column_scale,&
                                              cp_cfm_scale,&
                                              cp_cfm_scale_and_add,&
                                              cp_cfm_trace,&
                                              cp_cfm_triangular_multiply
   USE cp_cfm_cholesky,                 ONLY: cp_cfm_cholesky_decompose
   USE cp_cfm_diag,                     ONLY: cp_cfm_heevd
   USE cp_cfm_types,                    ONLY: &
        cp_cfm_create, cp_cfm_get_info, cp_cfm_get_submatrix, cp_cfm_release, cp_cfm_set_all, &
        cp_cfm_set_submatrix, cp_cfm_to_cfm, cp_cfm_to_fm, cp_cfm_type, cp_fm_to_cfm
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_add,&
                                              dbcsr_copy,&
                                              dbcsr_deallocate_matrix,&
                                              dbcsr_get_info,&
                                              dbcsr_multiply,&
                                              dbcsr_p_type,&
                                              dbcsr_release,&
                                              dbcsr_type
   USE cp_dbcsr_contrib,                ONLY: dbcsr_frobenius_norm,&
                                              dbcsr_trace
   USE cp_dbcsr_operations,             ONLY: cp_dbcsr_sm_fm_multiply,&
                                              dbcsr_allocate_matrix_set,&
                                              dbcsr_deallocate_matrix_set
   USE cp_fm_basic_linalg,              ONLY: cp_fm_scale,&
                                              cp_fm_scale_and_add
   USE cp_fm_pool_types,                ONLY: cp_fm_pool_p_type,&
                                              cp_fm_pool_type,&
                                              fm_pool_get_el_struct,&
                                              fm_pools_create_fm_vect,&
                                              fm_pools_give_back_fm_vect
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_equivalent,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_info,&
                                              cp_fm_release,&
                                              cp_fm_set_all,&
                                              cp_fm_to_fm,&
                                              cp_fm_type
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_type,&
                                              cp_to_string
   USE cp_output_handling,              ONLY: cp_print_key_finished_output,&
                                              cp_print_key_unit_nr,&
                                              low_print_level
   USE input_constants,                 ONLY: &
        wfi_aspc_nr, wfi_frozen_method_nr, wfi_gext_proj_nr, wfi_gext_proj_qtr_nr, &
        wfi_linear_p_method_nr, wfi_linear_ps_method_nr, wfi_linear_wf_method_nr, &
        wfi_ps_method_nr, wfi_use_guess_method_nr, wfi_use_prev_p_method_nr, &
        wfi_use_prev_wf_method_nr
   USE kinds,                           ONLY: dp
   USE kpoint_types,                    ONLY: get_kpoint_info,&
                                              kpoint_env_type,&
                                              kpoint_type
   USE mathconstants,                   ONLY: twopi,&
                                              z_one,&
                                              z_zero
   USE mathlib,                         ONLY: binomial
   USE message_passing,                 ONLY: mp_para_env_type
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE particle_types,                  ONLY: particle_type
   USE pw_env_types,                    ONLY: pw_env_get,&
                                              pw_env_type
   USE pw_methods,                      ONLY: pw_copy
   USE pw_pool_types,                   ONLY: pw_pool_type
   USE pw_types,                        ONLY: pw_c1d_gs_type,&
                                              pw_r3d_rs_type
   USE qs_density_matrices,             ONLY: calculate_density_matrix
   USE qs_energy_types,                 ONLY: qs_energy_type,&
                                              sum_kTS_and_efermi_over_spins
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type,&
                                              set_qs_env
   USE qs_kpoint_operators,             ONLY: kpoint_operator_get_all,&
                                              kpoint_slot_s,&
                                              kpoint_spin_free
   USE qs_kpoint_state,                 ONLY: qs_kpoint_state_commit
   USE qs_ks_types,                     ONLY: qs_ks_did_change
   USE qs_matrix_pools,                 ONLY: mpools_get,&
                                              qs_matrix_pools_type
   USE qs_mo_methods,                   ONLY: make_basis_cholesky,&
                                              make_basis_lowdin,&
                                              make_basis_simple,&
                                              make_basis_sm
   USE qs_mo_types,                     ONLY: get_mo_set,&
                                              mo_set_type,&
                                              set_mo_set
   USE qs_rho_methods,                  ONLY: qs_rho_update_rho
   USE qs_rho_types,                    ONLY: qs_rho_get,&
                                              qs_rho_type
   USE qs_scf_types,                    ONLY: ot_method_nr,&
                                              qs_scf_env_type
   USE qs_wf_history_types,             ONLY: qs_wf_history_type,&
                                              qs_wf_mo_state_type,&
                                              qs_wf_snapshot_type,&
                                              wfi_get_snapshot,&
                                              wfi_release
   USE scf_control_types,               ONLY: scf_control_type
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   LOGICAL, PRIVATE, PARAMETER :: debug_this_module = .TRUE.
   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'qs_wf_history_methods'

   PUBLIC :: wfi_create, wfi_update, wfi_create_for_kp, &
             wfi_enable_prev_wf_storage, wfi_extrapolate, &
             wfi_get_method_label, reorthogonalize_vectors, &
             wfi_purge_history

CONTAINS

! **************************************************************************************************
!> \brief allocates and initialize a wavefunction snapshot
!> \param snapshot the snapshot to create
!> \par History
!>      02.2003 created [fawzi]
!>      02.2005 added wf_mol [MI]
!> \author fawzi
! **************************************************************************************************
   SUBROUTINE wfs_create(snapshot)
      TYPE(qs_wf_snapshot_type), INTENT(OUT)             :: snapshot

      NULLIFY (snapshot%wf, snapshot%rho_r, &
               snapshot%rho_g, snapshot%rho_ao, &
               snapshot%overlap, snapshot%wf_kp, snapshot%wf_kp_cfm, snapshot%overlap_cfm_kp, &
               snapshot%kp_pbc_shift, snapshot%rho_frozen)
      snapshot%dt = 1.0_dp
   END SUBROUTINE wfs_create

! **************************************************************************************************
!> \brief updates the given snapshot
!> \param snapshot the snapshot to be updated
!> \param wf_history the history
!> \param qs_env the qs_env that should be snapshotted
!> \param dt the time of the snapshot (wrt. to the previous snapshot)
!> \par History
!>      02.2003 created [fawzi]
!>      02.2005 added kg_fm_mol_set for KG_GPW [MI]
!> \author fawzi
! **************************************************************************************************
   SUBROUTINE wfs_update(snapshot, wf_history, qs_env, dt)
      TYPE(qs_wf_snapshot_type), POINTER                 :: snapshot
      TYPE(qs_wf_history_type), POINTER                  :: wf_history
      TYPE(qs_environment_type), POINTER                 :: qs_env
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: dt

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'wfs_update'

      INTEGER                                            :: handle, ikp, img, ispin, kplocal, nimg, &
                                                            nspin_kp, nspins
      INTEGER, DIMENSION(2)                              :: kp_range
      LOGICAL                                            :: use_real_wfn
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_fm_pool_p_type), DIMENSION(:), POINTER     :: ao_mo_pools
      TYPE(cp_fm_type), POINTER                          :: mo_coeff
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rho_ao
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_env_type), POINTER                     :: kp
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(pw_c1d_gs_type), DIMENSION(:), POINTER        :: rho_g
      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(pw_pool_type), POINTER                        :: auxbas_pw_pool
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: rho_r
      TYPE(qs_rho_type), POINTER                         :: rho

      CALL timeset(routineN, handle)

      NULLIFY (pw_env, auxbas_pw_pool, ao_mo_pools, dft_control, mos, mo_coeff, &
               rho, rho_r, rho_g, rho_ao, matrix_s, kpoints, kp, cell, particle_set)
      CALL get_qs_env(qs_env, pw_env=pw_env, &
                      dft_control=dft_control, rho=rho, cell=cell, particle_set=particle_set)
      CALL mpools_get(qs_env%mpools, ao_mo_fm_pools=ao_mo_pools)
      CALL pw_env_get(pw_env, auxbas_pw_pool=auxbas_pw_pool)

      CPASSERT(ASSOCIATED(wf_history))
      CPASSERT(ASSOCIATED(dft_control))
      IF (.NOT. ASSOCIATED(snapshot)) THEN
         ALLOCATE (snapshot)
         CALL wfs_create(snapshot)
      END IF
      CPASSERT(wf_history%ref_count > 0)

      nspins = dft_control%nspins
      snapshot%dt = 1.0_dp
      IF (PRESENT(dt)) snapshot%dt = dt
      IF (wf_history%store_wf) THEN
         CALL get_qs_env(qs_env, mos=mos)
         IF (.NOT. ASSOCIATED(snapshot%wf)) THEN
            CALL fm_pools_create_fm_vect(ao_mo_pools, snapshot%wf, &
                                         name="ws_snap-ws")
            CPASSERT(nspins == SIZE(snapshot%wf))
         END IF
         IF (.NOT. ALLOCATED(snapshot%mo_state)) ALLOCATE (snapshot%mo_state(nspins))
         DO ispin = 1, nspins
            CALL get_mo_set(mos(ispin), mo_coeff=mo_coeff)
            CALL cp_fm_to_fm(mo_coeff, snapshot%wf(ispin))
            CALL wfs_save_mo_state(mos(ispin), snapshot%mo_state(ispin))
         END DO
      ELSE
         CALL fm_pools_give_back_fm_vect(ao_mo_pools, snapshot%wf)
         IF (ALLOCATED(snapshot%mo_state)) DEALLOCATE (snapshot%mo_state)
      END IF

      IF (wf_history%store_rho_r) THEN
         CALL qs_rho_get(rho, rho_r=rho_r)
         CPASSERT(ASSOCIATED(rho_r))
         IF (.NOT. ASSOCIATED(snapshot%rho_r)) THEN
            ALLOCATE (snapshot%rho_r(nspins))
            DO ispin = 1, nspins
               CALL auxbas_pw_pool%create_pw(snapshot%rho_r(ispin))
            END DO
         END IF
         DO ispin = 1, nspins
            CALL pw_copy(rho_r(ispin), snapshot%rho_r(ispin))
         END DO
      ELSE IF (ASSOCIATED(snapshot%rho_r)) THEN
         DO ispin = 1, SIZE(snapshot%rho_r)
            CALL auxbas_pw_pool%give_back_pw(snapshot%rho_r(ispin))
         END DO
         DEALLOCATE (snapshot%rho_r)
      END IF

      IF (wf_history%store_rho_g) THEN
         CALL qs_rho_get(rho, rho_g=rho_g)
         CPASSERT(ASSOCIATED(rho_g))
         IF (.NOT. ASSOCIATED(snapshot%rho_g)) THEN
            ALLOCATE (snapshot%rho_g(nspins))
            DO ispin = 1, nspins
               CALL auxbas_pw_pool%create_pw(snapshot%rho_g(ispin))
            END DO
         END IF
         DO ispin = 1, nspins
            CALL pw_copy(rho_g(ispin), snapshot%rho_g(ispin))
         END DO
      ELSE IF (ASSOCIATED(snapshot%rho_g)) THEN
         DO ispin = 1, SIZE(snapshot%rho_g)
            CALL auxbas_pw_pool%give_back_pw(snapshot%rho_g(ispin))
         END DO
         DEALLOCATE (snapshot%rho_g)
      END IF

      IF (ASSOCIATED(snapshot%rho_ao)) THEN ! the sparsity might be different
         ! (future struct:check)
         CALL dbcsr_deallocate_matrix_set(snapshot%rho_ao)
      END IF
      IF (wf_history%store_rho_ao) THEN
         CALL qs_rho_get(rho, rho_ao_kp=rho_ao)
         CPASSERT(ASSOCIATED(rho_ao))

         nimg = SIZE(rho_ao, 2)
         CALL dbcsr_allocate_matrix_set(snapshot%rho_ao, nspins, nimg)
         DO ispin = 1, nspins
            DO img = 1, nimg
               ALLOCATE (snapshot%rho_ao(ispin, img)%matrix)
               CALL dbcsr_copy(snapshot%rho_ao(ispin, img)%matrix, rho_ao(ispin, img)%matrix)
            END DO
         END DO
      END IF

      IF (ASSOCIATED(snapshot%overlap)) THEN ! the sparsity might be different
         ! (future struct:check)
         CALL dbcsr_deallocate_matrix(snapshot%overlap)
      END IF
      IF (wf_history%store_overlap) THEN
         CALL get_qs_env(qs_env, matrix_s=matrix_s)
         CPASSERT(ASSOCIATED(matrix_s))
         CPASSERT(ASSOCIATED(matrix_s(1)%matrix))
         ALLOCATE (snapshot%overlap)
         CALL dbcsr_copy(snapshot%overlap, matrix_s(1)%matrix)
      END IF

      CALL get_qs_env(qs_env, kpoints=kpoints)
      IF (ASSOCIATED(kpoints)) THEN
         IF (ASSOCIATED(kpoints%kp_env)) THEN
            ! Store k-point MO snapshots in their native scalar type.
            IF (wf_history%store_wf_kp) THEN
               CALL get_kpoint_info(kpoints, kp_range=kp_range, use_real_wfn=use_real_wfn)
               kplocal = kp_range(2) - kp_range(1) + 1
               nspin_kp = SIZE(kpoints%kp_env(1)%mos)

               CALL wfi_store_kp_pbc_shift(snapshot, cell, particle_set)

               IF (ASSOCIATED(snapshot%wf_kp)) THEN
                  CALL cp_fm_release(snapshot%wf_kp)
               END IF
               IF (ASSOCIATED(snapshot%wf_kp_cfm)) THEN
                  DO ikp = 1, SIZE(snapshot%wf_kp_cfm, 1)
                     DO ispin = 1, SIZE(snapshot%wf_kp_cfm, 2)
                        CALL cp_cfm_release(snapshot%wf_kp_cfm(ikp, ispin))
                     END DO
                  END DO
                  DEALLOCATE (snapshot%wf_kp_cfm)
               END IF

               IF (use_real_wfn) THEN
                  ALLOCATE (snapshot%wf_kp(kplocal, nspin_kp))
               ELSE
                  ALLOCATE (snapshot%wf_kp_cfm(kplocal, nspin_kp))
               END IF
               IF (.NOT. ALLOCATED(snapshot%mo_state_kp)) THEN
                  ALLOCATE (snapshot%mo_state_kp(kplocal, nspin_kp))
               END IF
               DO ikp = 1, kplocal
                  kp => kpoints%kp_env(ikp)
                  DO ispin = 1, nspin_kp
                     IF (use_real_wfn) THEN
                        CALL get_mo_set(kp%mos(ispin), mo_coeff=mo_coeff)
                        CALL cp_fm_create(snapshot%wf_kp(ikp, ispin), mo_coeff%matrix_struct, &
                                          name="wfkp_snap")
                        CALL cp_fm_to_fm(mo_coeff, snapshot%wf_kp(ikp, ispin))
                     ELSE
                        CALL cp_cfm_create(snapshot%wf_kp_cfm(ikp, ispin), &
                                           kp%mos(ispin)%cmo_coeff%matrix_struct, name="wfkp_snap")
                        CALL cp_cfm_to_cfm(kp%mos(ispin)%cmo_coeff, snapshot%wf_kp_cfm(ikp, ispin))
                     END IF
                     CALL wfs_save_mo_state(kp%mos(ispin), snapshot%mo_state_kp(ikp, ispin))
                  END DO
               END DO
            ELSE IF (ALLOCATED(snapshot%mo_state_kp)) THEN
               DEALLOCATE (snapshot%mo_state_kp)
            END IF

            IF (wf_history%store_overlap_kp) CALL wfs_overlap_kp(snapshot, qs_env)
         END IF
      END IF

      IF (wf_history%store_frozen_density) THEN
         ! do nothing
         ! CALL deallocate_matrix_set(snapshot%rho_frozen%rho_ao)
      END IF

      CALL timestop(handle)

   END SUBROUTINE wfs_update

! **************************************************************************************************
!> \brief Store S(k) in the current neighbor-list and PBC convention.
!>        Reuse the unmodified overlap cache from this SCF run when available.
!>        Otherwise build the snapshot now, never from S(R) at a later geometry.
!> \param snapshot owns its matrices independently of the SCF cache and operator context
!> \param qs_env current environment; its SCF overlap cache is invalidated by init_scf_run
! **************************************************************************************************
   SUBROUTINE wfs_overlap_kp(snapshot, qs_env)
      TYPE(qs_wf_snapshot_type), INTENT(INOUT)           :: snapshot
      TYPE(qs_environment_type), POINTER                 :: qs_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'wfs_overlap_kp'

      INTEGER                                            :: handle, ikp, kplocal, use_cache
      TYPE(cp_fm_pool_type), POINTER                     :: ao_ao_fm_pool
      TYPE(cp_fm_struct_type), POINTER                   :: matrix_struct
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(qs_scf_env_type), POINTER                     :: scf_env

      CALL timeset(routineN, handle)
      CALL get_qs_env(qs_env, kpoints=kpoints, matrix_s_kp=matrix_s, scf_env=scf_env)
      para_env => kpoints%blacs_env_all%para_env
      kplocal = SIZE(kpoints%kp_env)
      CPASSERT(kplocal > 0)
      CALL mpools_get(kpoints%mpools, ao_ao_fm_pool=ao_ao_fm_pool)
      matrix_struct => fm_pool_get_el_struct(ao_ao_fm_pool)

      ! All ranks must choose the same path if any cache is missing or incompatible.
      use_cache = 0
      IF (ALLOCATED(kpoints%scf_smat)) THEN
         IF (SIZE(kpoints%scf_smat) == kplocal) THEN
            use_cache = 1
            DO ikp = 1, kplocal
               IF (.NOT. cp_fm_struct_equivalent(kpoints%scf_smat(ikp)%matrix_struct, matrix_struct)) use_cache = 0
            END DO
         END IF
      END IF
      CALL para_env%min(use_cache)

      IF (ASSOCIATED(snapshot%overlap_cfm_kp)) THEN
         DO ikp = 1, SIZE(snapshot%overlap_cfm_kp)
            CALL cp_cfm_release(snapshot%overlap_cfm_kp(ikp))
         END DO
         DEALLOCATE (snapshot%overlap_cfm_kp)
      END IF
      ALLOCATE (snapshot%overlap_cfm_kp(kplocal))
      ! Matrix allocation and structure refcounts stay outside OpenMP workers.
      DO ikp = 1, kplocal
         CALL cp_cfm_create(snapshot%overlap_cfm_kp(ikp), matrix_struct)
      END DO

      IF (use_cache == 1) THEN
         DO ikp = 1, kplocal
            CALL cp_cfm_to_cfm(kpoints%scf_smat(ikp), snapshot%overlap_cfm_kp(ikp))
         END DO
      ELSE
         CALL kpoint_operator_get_all(kpoints, scf_env%scf_work1(1), matrix_s, kpoint_slot_s, &
                                      snapshot%overlap_cfm_kp, matrix_row=kpoint_spin_free)
      END IF
      CALL timestop(handle)

   END SUBROUTINE wfs_overlap_kp

! **************************************************************************************************
!> \brief ...
!> \param wf_history ...
!> \param interpolation_method_nr the tag of the method used for
!>        the extrapolation of the initial density for the next md step
!>        (see qs_wf_history_types:wfi_*_method_nr)
!> \param extrapolation_order ...
!> \param has_unit_metric ...
!> \par History
!>      02.2003 created [fawzi]
!> \author fawzi
! **************************************************************************************************
   SUBROUTINE wfi_create(wf_history, interpolation_method_nr, extrapolation_order, &
                         has_unit_metric)
      TYPE(qs_wf_history_type), POINTER                  :: wf_history
      INTEGER, INTENT(IN)                                :: interpolation_method_nr, &
                                                            extrapolation_order
      LOGICAL, INTENT(IN)                                :: has_unit_metric

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'wfi_create'

      INTEGER                                            :: handle, i

      CALL timeset(routineN, handle)

      ALLOCATE (wf_history)
      wf_history%ref_count = 1
      wf_history%memory_depth = 0
      wf_history%snapshot_count = 0
      wf_history%last_state_index = 1
      wf_history%store_wf = .FALSE.
      wf_history%store_rho_r = .FALSE.
      wf_history%store_rho_g = .FALSE.
      wf_history%store_rho_ao = .FALSE.
      wf_history%store_overlap = .FALSE.
      wf_history%store_wf_kp = .FALSE.
      wf_history%store_overlap_kp = .FALSE.
      wf_history%store_frozen_density = .FALSE.
      NULLIFY (wf_history%past_states)

      wf_history%interpolation_method_nr = interpolation_method_nr

      SELECT CASE (wf_history%interpolation_method_nr)
      CASE (wfi_use_guess_method_nr)
         wf_history%memory_depth = 0
      CASE (wfi_use_prev_wf_method_nr)
         wf_history%memory_depth = 0
      CASE (wfi_use_prev_p_method_nr)
         wf_history%memory_depth = 1
         wf_history%store_rho_ao = .TRUE.
      CASE (wfi_linear_wf_method_nr)
         wf_history%memory_depth = 2
         wf_history%store_wf = .TRUE.
      CASE (wfi_linear_p_method_nr)
         wf_history%memory_depth = 2
         wf_history%store_rho_ao = .TRUE.
      CASE (wfi_linear_ps_method_nr)
         wf_history%memory_depth = 2
         wf_history%store_wf = .TRUE.
         IF (.NOT. has_unit_metric) wf_history%store_overlap = .TRUE.
      CASE (wfi_ps_method_nr)
         CALL cite_reference(VandeVondele2005a)
         wf_history%memory_depth = extrapolation_order + 1
         wf_history%store_wf = .TRUE.
         wf_history%store_wf_kp = .TRUE.
         IF (.NOT. has_unit_metric) THEN
            wf_history%store_overlap = .TRUE.
            wf_history%store_overlap_kp = .TRUE.
         END IF
      CASE (wfi_frozen_method_nr)
         wf_history%memory_depth = 1
         wf_history%store_frozen_density = .TRUE.
      CASE (wfi_aspc_nr)
         wf_history%memory_depth = extrapolation_order + 2
         wf_history%store_wf = .TRUE.
         wf_history%store_wf_kp = .TRUE.
         IF (.NOT. has_unit_metric) THEN
            wf_history%store_overlap = .TRUE.
            wf_history%store_overlap_kp = .TRUE.
         END IF
      CASE (wfi_gext_proj_nr)
         wf_history%memory_depth = extrapolation_order
         wf_history%store_wf = .TRUE.
         wf_history%store_wf_kp = .TRUE.
         wf_history%store_overlap = .TRUE.
         wf_history%store_overlap_kp = .TRUE.
      CASE (wfi_gext_proj_qtr_nr)
         wf_history%memory_depth = extrapolation_order
         wf_history%store_wf = .TRUE.
         wf_history%store_wf_kp = .TRUE.
         wf_history%store_overlap = .TRUE.
         wf_history%store_overlap_kp = .TRUE.
      CASE default
         CALL cp_abort(__LOCATION__, &
                       "Unknown interpolation method: "// &
                       TRIM(ADJUSTL(cp_to_string(interpolation_method_nr))))
      END SELECT
      ALLOCATE (wf_history%past_states(wf_history%memory_depth))

      DO i = 1, SIZE(wf_history%past_states)
         NULLIFY (wf_history%past_states(i)%snapshot)
      END DO

      CALL timestop(handle)
   END SUBROUTINE wfi_create

! **************************************************************************************************
!> \brief Adapts wf_history storage flags for k-point calculations.
!>        For ASPC, switches from Gamma WFN storage to k-point WFN storage.
!>        Other WFN-based methods remain blocked.
!> \param wf_history ...
!> \par History
!>      06.2015 created [jhu]
!> \author jhu
! **************************************************************************************************
   SUBROUTINE wfi_create_for_kp(wf_history)
      TYPE(qs_wf_history_type), POINTER                  :: wf_history

      INTEGER                                            :: i

      CPASSERT(ASSOCIATED(wf_history))
      ! KP-compatible WFN history: store complex k-point MOs in snapshots.
      ! USE_PREV_WF needs one snapshot as well, since the PBC image convention
      ! of the saved WFN has to be known before reorthogonalization.
      IF (wf_history%interpolation_method_nr == wfi_use_prev_wf_method_nr) THEN
         wf_history%memory_depth = 1
         wf_history%store_wf_kp = .TRUE.
         wf_history%store_wf = .FALSE.
         wf_history%store_overlap = .FALSE.
         IF (ASSOCIATED(wf_history%past_states)) DEALLOCATE (wf_history%past_states)
         ALLOCATE (wf_history%past_states(wf_history%memory_depth))
         DO i = 1, SIZE(wf_history%past_states)
            NULLIFY (wf_history%past_states(i)%snapshot)
         END DO
      ELSE IF (wf_history%store_wf_kp) THEN
         wf_history%store_wf = .FALSE.
         wf_history%store_overlap = .FALSE.
         ! store_wf_kp and store_overlap_kp remain TRUE
      ELSE
         ! Linear methods (except LINEAR_P) are still blocked
         IF (wf_history%store_wf .OR. wf_history%store_overlap) THEN
            CALL cp_abort(__LOCATION__, &
                          "Linear WFN-based extrapolation methods not implemented for k-points.")
         END IF
      END IF
      IF (wf_history%store_frozen_density) THEN
         CPABORT("Frozen density initialization method not possible for kpoints.")
      END IF

   END SUBROUTINE wfi_create_for_kp

! **************************************************************************************************
!> \brief Stores one Gamma-point MO snapshot for USE_PREV_WF when multiple images share one qs_env.
!> \param wf_history ...
! **************************************************************************************************
   SUBROUTINE wfi_enable_prev_wf_storage(wf_history)
      TYPE(qs_wf_history_type), POINTER                  :: wf_history

      INTEGER                                            :: i

      CPASSERT(ASSOCIATED(wf_history))
      IF (wf_history%interpolation_method_nr == wfi_use_prev_wf_method_nr) THEN
         wf_history%memory_depth = 1
         wf_history%store_wf = .TRUE.
         IF (ASSOCIATED(wf_history%past_states)) DEALLOCATE (wf_history%past_states)
         ALLOCATE (wf_history%past_states(wf_history%memory_depth))
         DO i = 1, SIZE(wf_history%past_states)
            NULLIFY (wf_history%past_states(i)%snapshot)
         END DO
      END IF
   END SUBROUTINE wfi_enable_prev_wf_storage

! **************************************************************************************************
!> \brief returns a string describing the interpolation method
!> \param method_nr ...
!> \return ...
!> \par History
!>      02.2003 created [fawzi]
!> \author fawzi
! **************************************************************************************************
   FUNCTION wfi_get_method_label(method_nr) RESULT(res)
      INTEGER, INTENT(IN)                                :: method_nr
      CHARACTER(LEN=30)                                  :: res

      res = "unknown"
      SELECT CASE (method_nr)
      CASE (wfi_use_prev_p_method_nr)
         res = "previous_p"
      CASE (wfi_use_prev_wf_method_nr)
         res = "previous_wf"
      CASE (wfi_use_guess_method_nr)
         res = "initial_guess"
      CASE (wfi_linear_wf_method_nr)
         res = "mo linear"
      CASE (wfi_linear_p_method_nr)
         res = "P linear"
      CASE (wfi_linear_ps_method_nr)
         res = "PS linear"
      CASE (wfi_ps_method_nr)
         res = "PS Nth order"
      CASE (wfi_frozen_method_nr)
         res = "frozen density approximation"
      CASE (wfi_aspc_nr)
         res = "ASPC"
      CASE (wfi_gext_proj_nr)
         res = "GEXT_PROJ"
      CASE (wfi_gext_proj_qtr_nr)
         res = "GEXT_PROJ_QTR"
      CASE default
         CALL cp_abort(__LOCATION__, &
                       "Unknown interpolation method: "// &
                       TRIM(ADJUSTL(cp_to_string(method_nr))))
      END SELECT
   END FUNCTION wfi_get_method_label

! **************************************************************************************************
!> \brief calculates the new starting state for the scf for the next
!>      wf optimization
!> \param wf_history the previous history needed to extrapolate
!> \param qs_env the qs env with the latest result, and that will contain
!>        the new starting state
!> \param dt the time at which to extrapolate (wrt. to the last snapshot)
!> \param extrapolation_method_nr returns the extrapolation method used
!> \param orthogonal_wf ...
!> \par History
!>      02.2003 created [fawzi]
!>      11.2003 Joost VandeVondele : Implemented Nth order PS extrapolation
!>      04.2026 Michele Nottoli : Added GEXT_PROJ and GEXT_PROJ_QTR extrapolations
!> \author fawzi
! **************************************************************************************************
   SUBROUTINE wfi_extrapolate(wf_history, qs_env, dt, extrapolation_method_nr, &
                              orthogonal_wf)
      TYPE(qs_wf_history_type), POINTER                  :: wf_history
      TYPE(qs_environment_type), POINTER                 :: qs_env
      REAL(KIND=dp), INTENT(IN)                          :: dt
      INTEGER, INTENT(OUT), OPTIONAL                     :: extrapolation_method_nr
      LOGICAL, INTENT(OUT), OPTIONAL                     :: orthogonal_wf

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'wfi_extrapolate'

      INTEGER                                            :: actual_extrapolation_method_nr, handle, &
                                                            i, img, io_unit, ispin, k, n, nmo, &
                                                            nvec, print_level
      LOGICAL                                            :: do_kpoints, my_orthogonal_wf, use_overlap
      REAL(KIND=dp)                                      :: alpha, t0, t1, t2
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: coeffs
      TYPE(cp_fm_pool_p_type), DIMENSION(:), POINTER     :: ao_mo_fm_pools
      TYPE(cp_fm_struct_type), POINTER                   :: matrix_struct, matrix_struct_new
      TYPE(cp_fm_type)                                   :: csc, fm_tmp
      TYPE(cp_fm_type), POINTER                          :: mo_coeff
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s, rho_ao, rho_frozen_ao
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rho_ao_kp
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(qs_energy_type), POINTER                      :: energy
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(qs_wf_snapshot_type), POINTER                 :: t0_state, t1_state

      NULLIFY (energy, mos, ao_mo_fm_pools, t0_state, t1_state, mo_coeff, &
               rho, rho_ao, rho_frozen_ao)

      use_overlap = wf_history%store_overlap

      CALL timeset(routineN, handle)
      logger => cp_get_default_logger()
      print_level = logger%iter_info%print_level
      io_unit = cp_print_key_unit_nr(logger, qs_env%input, "DFT%SCF%PRINT%PROGRAM_RUN_INFO", &
                                     extension=".scfLog")

      CPASSERT(ASSOCIATED(wf_history))
      CPASSERT(wf_history%ref_count > 0)
      CPASSERT(ASSOCIATED(qs_env))
      CALL get_qs_env(qs_env, energy=energy, mos=mos, rho=rho, do_kpoints=do_kpoints)
      CALL mpools_get(qs_env%mpools, ao_mo_fm_pools=ao_mo_fm_pools)
      ! chooses the method for this extrapolation
      IF (wf_history%snapshot_count < 1) THEN
         actual_extrapolation_method_nr = wfi_use_guess_method_nr
      ELSE
         actual_extrapolation_method_nr = wf_history%interpolation_method_nr
      END IF

      SELECT CASE (actual_extrapolation_method_nr)
      CASE (wfi_linear_wf_method_nr)
         IF (wf_history%snapshot_count < 2) THEN
            actual_extrapolation_method_nr = wfi_use_prev_wf_method_nr
         END IF
      CASE (wfi_linear_p_method_nr)
         IF (wf_history%snapshot_count < 2) THEN
            actual_extrapolation_method_nr = wfi_use_prev_wf_method_nr
         END IF
      CASE (wfi_linear_ps_method_nr)
         IF (wf_history%snapshot_count < 2) THEN
            actual_extrapolation_method_nr = wfi_use_prev_wf_method_nr
         END IF
      END SELECT

      IF (PRESENT(extrapolation_method_nr)) THEN
         extrapolation_method_nr = actual_extrapolation_method_nr
      END IF
      my_orthogonal_wf = .FALSE.

      IF (.NOT. do_kpoints .AND. wf_history%store_wf .AND. wf_history%snapshot_count > 0) THEN
         t1_state => wfi_get_snapshot(wf_history, wf_index=1)
         IF (ALLOCATED(t1_state%mo_state)) THEN
            DO ispin = 1, SIZE(mos)
               CALL wfs_restore_mo_state(t1_state%mo_state(ispin), mos(ispin))
            END DO
            IF (ASSOCIATED(energy)) CALL sum_kTS_and_efermi_over_spins(energy, mos)
         END IF
      END IF

      SELECT CASE (actual_extrapolation_method_nr)
      CASE (wfi_frozen_method_nr)
         CPASSERT(.NOT. do_kpoints)
         t0_state => wfi_get_snapshot(wf_history, wf_index=1)
         CPASSERT(ASSOCIATED(t0_state%rho_frozen))

         nvec = MIN(wf_history%memory_depth, wf_history%snapshot_count)
         CALL wfi_set_history_variables(qs_env=qs_env, nvec=nvec)

         CALL qs_rho_get(t0_state%rho_frozen, rho_ao=rho_frozen_ao)
         CALL qs_rho_get(rho, rho_ao=rho_ao)
         DO ispin = 1, SIZE(rho_frozen_ao)
            CALL dbcsr_copy(rho_ao(ispin)%matrix, &
                            rho_frozen_ao(ispin)%matrix, &
                            keep_sparsity=.TRUE.)
         END DO
         !FM updating rho_ao directly with t0_state%rho_ao would have the
         !FM wrong matrix structure
         CALL qs_rho_update_rho(rho, qs_env=qs_env)
         CALL qs_ks_did_change(qs_env%ks_env, rho_changed=.TRUE.)

         my_orthogonal_wf = .FALSE.
      CASE (wfi_use_prev_p_method_nr)
         t0_state => wfi_get_snapshot(wf_history, wf_index=1)
         nvec = MIN(wf_history%memory_depth, wf_history%snapshot_count)
         CALL wfi_set_history_variables(qs_env=qs_env, nvec=nvec)
         CPASSERT(ASSOCIATED(t0_state%rho_ao))
         CALL qs_rho_get(rho, rho_ao_kp=rho_ao_kp)
         DO ispin = 1, SIZE(t0_state%rho_ao, 1)
            DO img = 1, SIZE(t0_state%rho_ao, 2)
               IF (img > SIZE(rho_ao_kp, 2)) THEN
                  CALL cp_warn(__LOCATION__, &
                               "Change in cell neighborlist: might affect quality of initial guess")
               ELSE
                  CALL dbcsr_copy(rho_ao_kp(ispin, img)%matrix, &
                                  t0_state%rho_ao(ispin, img)%matrix, &
                                  keep_sparsity=.TRUE.)
               END IF
            END DO
         END DO
         !FM updating rho_ao directly with t0_state%rho_ao would have the
         !FM wrong matrix structure
         CALL qs_rho_update_rho(rho, qs_env=qs_env)
         CALL qs_ks_did_change(qs_env%ks_env, rho_changed=.TRUE.)
      CASE (wfi_use_prev_wf_method_nr)
         my_orthogonal_wf = .TRUE.
         nvec = MIN(wf_history%memory_depth, wf_history%snapshot_count)
         CALL wfi_set_history_variables(qs_env=qs_env, nvec=nvec)

         IF (do_kpoints) THEN
            CALL wfi_use_prev_wf_kp(qs_env, io_unit, print_level)
         ELSE
            NULLIFY (t1_state)
            IF (wf_history%store_wf .AND. wf_history%snapshot_count > 0) THEN
               t1_state => wfi_get_snapshot(wf_history, wf_index=1)
               CPASSERT(ASSOCIATED(t1_state%wf))
            END IF
            CALL qs_rho_get(rho, rho_ao=rho_ao)
            DO ispin = 1, SIZE(mos)
               CALL get_mo_set(mos(ispin), mo_coeff=mo_coeff, nmo=nmo)
               IF (ASSOCIATED(t1_state)) CALL cp_fm_to_fm(t1_state%wf(ispin), mo_coeff)
               CALL reorthogonalize_vectors(qs_env, v_matrix=mo_coeff, n_col=nmo)
               CALL calculate_density_matrix(mo_set=mos(ispin), density_matrix=rho_ao(ispin)%matrix)
            END DO
            CALL qs_rho_update_rho(rho, qs_env=qs_env)
            CALL qs_ks_did_change(qs_env%ks_env, rho_changed=.TRUE.)
         END IF

      CASE (wfi_use_guess_method_nr)
         !FM more clean to do it here, but it
         !FM might need to read a file (restart) and thus globenv
         !FM I do not want globenv here, thus done by the caller
         !FM (btw. it also needs the eigensolver, and unless you relocate it
         !FM gives circular dependencies)
         nvec = MIN(wf_history%memory_depth, wf_history%snapshot_count)
         CALL wfi_set_history_variables(qs_env=qs_env, nvec=nvec)
      CASE (wfi_linear_wf_method_nr)
         CPASSERT(.NOT. do_kpoints)
         t0_state => wfi_get_snapshot(wf_history, wf_index=2)
         t1_state => wfi_get_snapshot(wf_history, wf_index=1)
         CPASSERT(ASSOCIATED(t0_state))
         CPASSERT(ASSOCIATED(t1_state))
         CPASSERT(ASSOCIATED(t0_state%wf))
         CPASSERT(ASSOCIATED(t1_state%wf))
         nvec = MIN(wf_history%memory_depth, wf_history%snapshot_count)
         CALL wfi_set_history_variables(qs_env=qs_env, nvec=nvec)

         my_orthogonal_wf = .TRUE.
         t0 = 0.0_dp
         t1 = t1_state%dt
         t2 = t1 + dt
         CALL qs_rho_get(rho, rho_ao=rho_ao)
         DO ispin = 1, SIZE(mos)
            CALL get_mo_set(mos(ispin), mo_coeff=mo_coeff, &
                            nmo=nmo)
            CALL cp_fm_scale_and_add(alpha=0.0_dp, &
                                     matrix_a=mo_coeff, &
                                     matrix_b=t1_state%wf(ispin), &
                                     beta=(t2 - t0)/(t1 - t0))
            ! this copy should be unnecessary
            CALL cp_fm_scale_and_add(alpha=1.0_dp, &
                                     matrix_a=mo_coeff, &
                                     beta=(t1 - t2)/(t1 - t0), matrix_b=t0_state%wf(ispin))
            CALL reorthogonalize_vectors(qs_env, &
                                         v_matrix=mo_coeff, &
                                         n_col=nmo)
            CALL calculate_density_matrix(mo_set=mos(ispin), &
                                          density_matrix=rho_ao(ispin)%matrix)
         END DO
         CALL qs_rho_update_rho(rho, qs_env=qs_env)

         CALL qs_ks_did_change(qs_env%ks_env, &
                               rho_changed=.TRUE.)
      CASE (wfi_linear_p_method_nr)
         t0_state => wfi_get_snapshot(wf_history, wf_index=2)
         t1_state => wfi_get_snapshot(wf_history, wf_index=1)
         CPASSERT(ASSOCIATED(t0_state))
         CPASSERT(ASSOCIATED(t1_state))
         CPASSERT(ASSOCIATED(t0_state%rho_ao))
         CPASSERT(ASSOCIATED(t1_state%rho_ao))
         nvec = MIN(wf_history%memory_depth, wf_history%snapshot_count)
         CALL wfi_set_history_variables(qs_env=qs_env, nvec=nvec)

         t0 = 0.0_dp
         t1 = t1_state%dt
         t2 = t1 + dt
         CALL qs_rho_get(rho, rho_ao_kp=rho_ao_kp)
         DO ispin = 1, SIZE(rho_ao_kp, 1)
            DO img = 1, SIZE(rho_ao_kp, 2)
               IF (img > SIZE(t0_state%rho_ao, 2) .OR. &
                   img > SIZE(t1_state%rho_ao, 2)) THEN
                  CALL cp_warn(__LOCATION__, &
                               "Change in cell neighborlist: might affect quality of initial guess")
               ELSE
                  CALL dbcsr_add(rho_ao_kp(ispin, img)%matrix, t1_state%rho_ao(ispin, img)%matrix, &
                                 alpha_scalar=0.0_dp, beta_scalar=(t2 - t0)/(t1 - t0)) ! this copy should be unnecessary
                  CALL dbcsr_add(rho_ao_kp(ispin, img)%matrix, t0_state%rho_ao(ispin, img)%matrix, &
                                 alpha_scalar=1.0_dp, beta_scalar=(t1 - t2)/(t1 - t0))
               END IF
            END DO
         END DO
         CALL qs_rho_update_rho(rho, qs_env=qs_env)
         CALL qs_ks_did_change(qs_env%ks_env, rho_changed=.TRUE.)
      CASE (wfi_linear_ps_method_nr)
         ! wf not calculated, extract with PSC renormalized?
         ! use wf_linear?
         CPASSERT(.NOT. do_kpoints)
         t0_state => wfi_get_snapshot(wf_history, wf_index=2)
         t1_state => wfi_get_snapshot(wf_history, wf_index=1)
         CPASSERT(ASSOCIATED(t0_state))
         CPASSERT(ASSOCIATED(t1_state))
         CPASSERT(ASSOCIATED(t0_state%wf))
         CPASSERT(ASSOCIATED(t1_state%wf))
         IF (wf_history%store_overlap) THEN
            CPASSERT(ASSOCIATED(t0_state%overlap))
            CPASSERT(ASSOCIATED(t1_state%overlap))
         END IF
         nvec = MIN(wf_history%memory_depth, wf_history%snapshot_count)
         IF (nvec >= wf_history%memory_depth) THEN
            IF ((qs_env%scf_control%max_scf_hist /= 0) .AND. (qs_env%scf_control%eps_scf_hist /= 0)) THEN
               qs_env%scf_control%max_scf = qs_env%scf_control%max_scf_hist
               qs_env%scf_control%eps_scf = qs_env%scf_control%eps_scf_hist
               qs_env%scf_control%outer_scf%have_scf = .FALSE.
            ELSE IF (qs_env%scf_control%max_scf_hist /= 0) THEN
               qs_env%scf_control%max_scf = qs_env%scf_control%max_scf_hist
               qs_env%scf_control%outer_scf%have_scf = .FALSE.
            ELSE IF (qs_env%scf_control%eps_scf_hist /= 0) THEN
               qs_env%scf_control%eps_scf = qs_env%scf_control%eps_scf_hist
            END IF
         END IF

         my_orthogonal_wf = .TRUE.
         ! use PS_2=2 PS_1-PS_0
         ! C_2 comes from using PS_2 as a projector acting on C_1
         CALL qs_rho_get(rho, rho_ao=rho_ao)
         DO ispin = 1, SIZE(mos)
            NULLIFY (mo_coeff, matrix_struct, matrix_struct_new)
            CALL get_mo_set(mo_set=mos(ispin), mo_coeff=mo_coeff)
            CALL cp_fm_get_info(mo_coeff, nrow_global=n, ncol_global=k, &
                                matrix_struct=matrix_struct)
            CALL cp_fm_struct_create(matrix_struct_new, template_fmstruct=matrix_struct, &
                                     nrow_global=k, ncol_global=k)
            CALL cp_fm_create(csc, matrix_struct_new)
            CALL cp_fm_struct_release(matrix_struct_new)

            IF (use_overlap) THEN
               CALL cp_dbcsr_sm_fm_multiply(t0_state%overlap, t1_state%wf(ispin), mo_coeff, k)
               CALL parallel_gemm('T', 'N', k, k, n, 1.0_dp, t0_state%wf(ispin), mo_coeff, 0.0_dp, csc)
            ELSE
               CALL parallel_gemm('T', 'N', k, k, n, 1.0_dp, t0_state%wf(ispin), &
                                  t1_state%wf(ispin), 0.0_dp, csc)
            END IF
            CALL parallel_gemm('N', 'N', n, k, k, 1.0_dp, t0_state%wf(ispin), csc, 0.0_dp, mo_coeff)
            CALL cp_fm_release(csc)
            CALL cp_fm_scale_and_add(-1.0_dp, mo_coeff, 2.0_dp, t1_state%wf(ispin))
            CALL reorthogonalize_vectors(qs_env, &
                                         v_matrix=mo_coeff, &
                                         n_col=k)
            CALL calculate_density_matrix(mo_set=mos(ispin), &
                                          density_matrix=rho_ao(ispin)%matrix)
         END DO
         CALL qs_rho_update_rho(rho, qs_env=qs_env)
         CALL qs_ks_did_change(qs_env%ks_env, rho_changed=.TRUE.)

      CASE (wfi_ps_method_nr)
         ! figure out the actual number of vectors to use in the extrapolation:
         nvec = MIN(wf_history%memory_depth, wf_history%snapshot_count)
         CPASSERT(nvec > 0)
         IF (nvec >= wf_history%memory_depth) THEN
            IF ((qs_env%scf_control%max_scf_hist /= 0) .AND. (qs_env%scf_control%eps_scf_hist /= 0)) THEN
               qs_env%scf_control%max_scf = qs_env%scf_control%max_scf_hist
               qs_env%scf_control%eps_scf = qs_env%scf_control%eps_scf_hist
               qs_env%scf_control%outer_scf%have_scf = .FALSE.
            ELSE IF (qs_env%scf_control%max_scf_hist /= 0) THEN
               qs_env%scf_control%max_scf = qs_env%scf_control%max_scf_hist
               qs_env%scf_control%outer_scf%have_scf = .FALSE.
            ELSE IF (qs_env%scf_control%eps_scf_hist /= 0) THEN
               qs_env%scf_control%eps_scf = qs_env%scf_control%eps_scf_hist
            END IF
         END IF

         IF (do_kpoints) THEN
            CALL wfi_extrapolate_ps_aspc_kp(wf_history, qs_env, nvec, io_unit, print_level)
            my_orthogonal_wf = .TRUE.
         ELSE
            my_orthogonal_wf = .TRUE.
            DO ispin = 1, SIZE(mos)
               NULLIFY (mo_coeff, matrix_struct, matrix_struct_new)
               CALL get_mo_set(mo_set=mos(ispin), mo_coeff=mo_coeff)
               CALL cp_fm_get_info(mo_coeff, nrow_global=n, ncol_global=k, &
                                   matrix_struct=matrix_struct)
               CALL cp_fm_create(fm_tmp, matrix_struct)
               CALL cp_fm_struct_create(matrix_struct_new, template_fmstruct=matrix_struct, &
                                        nrow_global=k, ncol_global=k)
               CALL cp_fm_create(csc, matrix_struct_new)
               CALL cp_fm_struct_release(matrix_struct_new)
               ! first the most recent
               t1_state => wfi_get_snapshot(wf_history, wf_index=1)
               CALL cp_fm_to_fm(t1_state%wf(ispin), mo_coeff)
               alpha = nvec
               CALL cp_fm_scale(alpha, mo_coeff)
               CALL qs_rho_get(rho, rho_ao=rho_ao)
               DO i = 2, nvec
                  t0_state => wfi_get_snapshot(wf_history, wf_index=i)
                  IF (use_overlap) THEN
                     CALL cp_dbcsr_sm_fm_multiply(t0_state%overlap, t1_state%wf(ispin), fm_tmp, k)
                     CALL parallel_gemm('T', 'N', k, k, n, 1.0_dp, t0_state%wf(ispin), fm_tmp, 0.0_dp, csc)
                  ELSE
                     CALL parallel_gemm('T', 'N', k, k, n, 1.0_dp, t0_state%wf(ispin), &
                                        t1_state%wf(ispin), 0.0_dp, csc)
                  END IF
                  CALL parallel_gemm('N', 'N', n, k, k, 1.0_dp, t0_state%wf(ispin), csc, 0.0_dp, fm_tmp)
                  alpha = -1.0_dp*alpha*REAL(nvec - i + 1, dp)/REAL(i, dp)
                  CALL cp_fm_scale_and_add(1.0_dp, mo_coeff, alpha, fm_tmp)
               END DO

               CALL cp_fm_release(csc)
               CALL cp_fm_release(fm_tmp)
               CALL reorthogonalize_vectors(qs_env, &
                                            v_matrix=mo_coeff, &
                                            n_col=k)
               CALL calculate_density_matrix(mo_set=mos(ispin), &
                                             density_matrix=rho_ao(ispin)%matrix)
            END DO
            CALL qs_rho_update_rho(rho, qs_env=qs_env)
            CALL qs_ks_did_change(qs_env%ks_env, rho_changed=.TRUE.)
         END IF

      CASE (wfi_aspc_nr)
         CALL cite_reference(Kolafa2004)
         CALL cite_reference(Kuhne2007)
         ! figure out the actual number of vectors to use in the extrapolation:
         nvec = MIN(wf_history%memory_depth, wf_history%snapshot_count)
         CPASSERT(nvec > 0)
         IF (nvec >= wf_history%memory_depth) THEN
            IF ((qs_env%scf_control%max_scf_hist /= 0) .AND. &
                (qs_env%scf_control%eps_scf_hist /= 0)) THEN
               qs_env%scf_control%max_scf = qs_env%scf_control%max_scf_hist
               qs_env%scf_control%eps_scf = qs_env%scf_control%eps_scf_hist
               qs_env%scf_control%outer_scf%have_scf = .FALSE.
            ELSE IF (qs_env%scf_control%max_scf_hist /= 0) THEN
               qs_env%scf_control%max_scf = qs_env%scf_control%max_scf_hist
               qs_env%scf_control%outer_scf%have_scf = .FALSE.
            ELSE IF (qs_env%scf_control%eps_scf_hist /= 0) THEN
               qs_env%scf_control%eps_scf = qs_env%scf_control%eps_scf_hist
            END IF
         END IF

         IF (do_kpoints) THEN
            CALL wfi_extrapolate_ps_aspc_kp(wf_history, qs_env, nvec, io_unit, print_level)
            my_orthogonal_wf = .TRUE.
         ELSE
            my_orthogonal_wf = .TRUE.
            CALL qs_rho_get(rho, rho_ao=rho_ao)
            DO ispin = 1, SIZE(mos)
               NULLIFY (mo_coeff, matrix_struct, matrix_struct_new)
               CALL get_mo_set(mo_set=mos(ispin), mo_coeff=mo_coeff)
               CALL cp_fm_get_info(mo_coeff, &
                                   nrow_global=n, &
                                   ncol_global=k, &
                                   matrix_struct=matrix_struct)
               CALL cp_fm_create(fm_tmp, matrix_struct, set_zero=.TRUE.)
               CALL cp_fm_struct_create(matrix_struct_new, &
                                        template_fmstruct=matrix_struct, &
                                        nrow_global=k, &
                                        ncol_global=k)
               CALL cp_fm_create(csc, matrix_struct_new, set_zero=.TRUE.)
               CALL cp_fm_struct_release(matrix_struct_new)
               ! first the most recent
               t1_state => wfi_get_snapshot(wf_history, &
                                            wf_index=1)
               CALL cp_fm_to_fm(t1_state%wf(ispin), mo_coeff)
               alpha = REAL(4*nvec - 2, KIND=dp)/REAL(nvec + 1, KIND=dp)
               IF ((io_unit > 0) .AND. (print_level > low_print_level)) THEN
                  WRITE (UNIT=io_unit, FMT="(/,T2,A,/,/,T3,A,I0,/,/,T3,A2,I0,A4,F10.6)") &
                     "Parameters for the always stable predictor-corrector (ASPC) method:", &
                     "ASPC order: ", MAX(nvec - 2, 0), &
                     "B(", 1, ") = ", alpha
               END IF
               CALL cp_fm_scale(alpha, mo_coeff)

               DO i = 2, nvec
                  t0_state => wfi_get_snapshot(wf_history, wf_index=i)
                  IF (use_overlap) THEN
                     CALL cp_dbcsr_sm_fm_multiply(t0_state%overlap, t1_state%wf(ispin), fm_tmp, k)
                     CALL parallel_gemm('T', 'N', k, k, n, 1.0_dp, t0_state%wf(ispin), fm_tmp, 0.0_dp, csc)
                  ELSE
                     CALL parallel_gemm('T', 'N', k, k, n, 1.0_dp, t0_state%wf(ispin), &
                                        t1_state%wf(ispin), 0.0_dp, csc)
                  END IF
                  CALL parallel_gemm('N', 'N', n, k, k, 1.0_dp, t0_state%wf(ispin), csc, 0.0_dp, fm_tmp)
                  alpha = (-1.0_dp)**(i + 1)*REAL(i, KIND=dp)* &
                          binomial(2*nvec, nvec - i)/binomial(2*nvec - 2, nvec - 1)
                  IF ((io_unit > 0) .AND. (print_level > low_print_level)) THEN
                     WRITE (UNIT=io_unit, FMT="(T3,A2,I0,A4,F10.6)") &
                        "B(", i, ") = ", alpha
                  END IF
                  CALL cp_fm_scale_and_add(1.0_dp, mo_coeff, alpha, fm_tmp)
               END DO
               CALL cp_fm_release(csc)
               CALL cp_fm_release(fm_tmp)
               CALL reorthogonalize_vectors(qs_env, &
                                            v_matrix=mo_coeff, &
                                            n_col=k)
               CALL calculate_density_matrix(mo_set=mos(ispin), &
                                             density_matrix=rho_ao(ispin)%matrix)
            END DO
            CALL qs_rho_update_rho(rho, qs_env=qs_env)
            CALL qs_ks_did_change(qs_env%ks_env, rho_changed=.TRUE.)
         END IF ! do_kpoints

      CASE (wfi_gext_proj_nr)
         IF (do_kpoints) THEN
            nvec = MIN(wf_history%memory_depth, wf_history%snapshot_count)
            CPASSERT(nvec > 0)
            CALL wfi_extrapolate_gext_proj_kp(wf_history, qs_env, nvec, io_unit, print_level)
            my_orthogonal_wf = .TRUE.
         ELSE

            ! figure out the actual number of vectors to use in the extrapolation:
            nvec = MIN(wf_history%memory_depth, wf_history%snapshot_count)
            IF (nvec >= wf_history%memory_depth) THEN
               IF ((qs_env%scf_control%max_scf_hist /= 0) .AND. &
                   (qs_env%scf_control%eps_scf_hist /= 0)) THEN
                  qs_env%scf_control%max_scf = qs_env%scf_control%max_scf_hist
                  qs_env%scf_control%eps_scf = qs_env%scf_control%eps_scf_hist
                  qs_env%scf_control%outer_scf%have_scf = .FALSE.
               ELSE IF (qs_env%scf_control%max_scf_hist /= 0) THEN
                  qs_env%scf_control%max_scf = qs_env%scf_control%max_scf_hist
                  qs_env%scf_control%outer_scf%have_scf = .FALSE.
               ELSE IF (qs_env%scf_control%eps_scf_hist /= 0) THEN
                  qs_env%scf_control%eps_scf = qs_env%scf_control%eps_scf_hist
               END IF
            END IF
            CPASSERT(nvec > 0)

            ! get the coefficients for the fitting
            ALLOCATE (coeffs(nvec))
            NULLIFY (matrix_s)
            CALL get_qs_env(qs_env, matrix_s=matrix_s)
            CALL diff_fitting(wf_history, matrix_s(1)%matrix, coeffs, nvec, &
                              1e-4_dp, io_unit, print_level)

            my_orthogonal_wf = .TRUE.
            CALL qs_rho_get(rho, rho_ao=rho_ao)
            DO ispin = 1, SIZE(mos)
               NULLIFY (mo_coeff, matrix_struct, matrix_struct_new)
               CALL get_mo_set(mo_set=mos(ispin), mo_coeff=mo_coeff)
               CALL cp_fm_get_info(mo_coeff, &
                                   nrow_global=n, &
                                   ncol_global=k, &
                                   matrix_struct=matrix_struct)
               CALL cp_fm_create(fm_tmp, matrix_struct)
               CALL cp_fm_struct_create(matrix_struct_new, &
                                        template_fmstruct=matrix_struct, &
                                        nrow_global=k, &
                                        ncol_global=k)
               CALL cp_fm_create(csc, matrix_struct_new)
               CALL cp_fm_struct_release(matrix_struct_new)

               t1_state => wfi_get_snapshot(wf_history, wf_index=1)

               ! do the linear combination of previous PSs
               CALL cp_fm_set_all(mo_coeff, 0.0_dp)
               DO i = 1, nvec
                  t0_state => wfi_get_snapshot(wf_history, wf_index=i)
                  CALL cp_dbcsr_sm_fm_multiply(t0_state%overlap, t1_state%wf(ispin), fm_tmp, k)
                  CALL parallel_gemm('T', 'N', k, k, n, 1.0_dp, t0_state%wf(ispin), fm_tmp, 0.0_dp, csc)
                  CALL parallel_gemm('N', 'N', n, k, k, 1.0_dp, t0_state%wf(ispin), csc, 0.0_dp, fm_tmp)
                  CALL cp_fm_scale_and_add(1.0_dp, mo_coeff, coeffs(i), fm_tmp)
               END DO
               CALL cp_fm_release(csc)
               CALL cp_fm_release(fm_tmp)
               CALL reorthogonalize_vectors(qs_env, &
                                            v_matrix=mo_coeff, &
                                            n_col=k)
               CALL calculate_density_matrix(mo_set=mos(ispin), &
                                             density_matrix=rho_ao(ispin)%matrix)
            END DO
            CALL qs_rho_update_rho(rho, qs_env=qs_env)
            CALL qs_ks_did_change(qs_env%ks_env, rho_changed=.TRUE.)

            DEALLOCATE (coeffs)

         END IF

      CASE (wfi_gext_proj_qtr_nr)
         IF (do_kpoints) THEN
            nvec = MIN(wf_history%memory_depth, wf_history%snapshot_count)
            CPASSERT(nvec > 0)
            CALL wfi_extrapolate_gext_proj_kp(wf_history, qs_env, nvec, io_unit, print_level)
            my_orthogonal_wf = .TRUE.
         ELSE

            ! figure out the actual number of vectors to use in the extrapolation:
            nvec = MIN(wf_history%memory_depth, wf_history%snapshot_count)
            IF (nvec >= wf_history%memory_depth) THEN
               IF ((qs_env%scf_control%max_scf_hist /= 0) .AND. &
                   (qs_env%scf_control%eps_scf_hist /= 0)) THEN
                  qs_env%scf_control%max_scf = qs_env%scf_control%max_scf_hist
                  qs_env%scf_control%eps_scf = qs_env%scf_control%eps_scf_hist
                  qs_env%scf_control%outer_scf%have_scf = .FALSE.
               ELSE IF (qs_env%scf_control%max_scf_hist /= 0) THEN
                  qs_env%scf_control%max_scf = qs_env%scf_control%max_scf_hist
                  qs_env%scf_control%outer_scf%have_scf = .FALSE.
               ELSE IF (qs_env%scf_control%eps_scf_hist /= 0) THEN
                  qs_env%scf_control%eps_scf = qs_env%scf_control%eps_scf_hist
               END IF
            END IF
            CPASSERT(nvec > 0)

            ! get the coefficients for the fitting
            ALLOCATE (coeffs(nvec))
            NULLIFY (matrix_s)
            CALL get_qs_env(qs_env, matrix_s=matrix_s)
            CALL tr_fitting(wf_history, matrix_s(1)%matrix, coeffs, nvec, &
                            1e-4_dp, io_unit, print_level)

            my_orthogonal_wf = .TRUE.
            CALL qs_rho_get(rho, rho_ao=rho_ao)
            DO ispin = 1, SIZE(mos)
               NULLIFY (mo_coeff, matrix_struct, matrix_struct_new)
               CALL get_mo_set(mo_set=mos(ispin), mo_coeff=mo_coeff)
               CALL cp_fm_get_info(mo_coeff, &
                                   nrow_global=n, &
                                   ncol_global=k, &
                                   matrix_struct=matrix_struct)
               CALL cp_fm_create(fm_tmp, matrix_struct)
               CALL cp_fm_struct_create(matrix_struct_new, &
                                        template_fmstruct=matrix_struct, &
                                        nrow_global=k, &
                                        ncol_global=k)
               CALL cp_fm_create(csc, matrix_struct_new)
               CALL cp_fm_struct_release(matrix_struct_new)

               t1_state => wfi_get_snapshot(wf_history, wf_index=1)

               ! do the linear combination of previous PSs
               CALL cp_fm_set_all(mo_coeff, 0.0_dp)
               DO i = 1, nvec
                  t0_state => wfi_get_snapshot(wf_history, wf_index=i)
                  CALL cp_dbcsr_sm_fm_multiply(t0_state%overlap, t1_state%wf(ispin), fm_tmp, k)
                  CALL parallel_gemm('T', 'N', k, k, n, 1.0_dp, t0_state%wf(ispin), fm_tmp, 0.0_dp, csc)
                  CALL parallel_gemm('N', 'N', n, k, k, 1.0_dp, t0_state%wf(ispin), csc, 0.0_dp, fm_tmp)
                  CALL cp_fm_scale_and_add(1.0_dp, mo_coeff, coeffs(i), fm_tmp)
               END DO
               CALL cp_fm_release(csc)
               CALL cp_fm_release(fm_tmp)
               CALL reorthogonalize_vectors(qs_env, &
                                            v_matrix=mo_coeff, &
                                            n_col=k)
               CALL calculate_density_matrix(mo_set=mos(ispin), &
                                             density_matrix=rho_ao(ispin)%matrix)
            END DO
            CALL qs_rho_update_rho(rho, qs_env=qs_env)
            CALL qs_ks_did_change(qs_env%ks_env, rho_changed=.TRUE.)

            DEALLOCATE (coeffs)

         END IF

      CASE default
         CALL cp_abort(__LOCATION__, &
                       "Unknown interpolation method: "// &
                       TRIM(ADJUSTL(cp_to_string(wf_history%interpolation_method_nr))))
      END SELECT
      IF (PRESENT(orthogonal_wf)) orthogonal_wf = my_orthogonal_wf
      CALL cp_print_key_finished_output(io_unit, logger, qs_env%input, &
                                        "DFT%SCF%PRINT%PROGRAM_RUN_INFO")
      CALL timestop(handle)
   END SUBROUTINE wfi_extrapolate

! **************************************************************************************************
!> \brief Reorthogonalizes the wavefunctions from the previous step for k-points
!>        using the current S(k) metric and rebuilds the density matrix.
!> \param qs_env The QS environment
!> \param io_unit output unit
!> \param print_level print level
!> \param pbc_shift_ref ...
!> \param load_snapshot_wf ...
! **************************************************************************************************
   SUBROUTINE wfi_use_prev_wf_kp(qs_env, io_unit, print_level, pbc_shift_ref, load_snapshot_wf)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      INTEGER, INTENT(IN)                                :: io_unit, print_level
      INTEGER, DIMENSION(:, :), INTENT(IN), OPTIONAL     :: pbc_shift_ref
      LOGICAL, INTENT(IN), OPTIONAL                      :: load_snapshot_wf

      CHARACTER(LEN=*), PARAMETER :: routineN = 'wfi_use_prev_wf_kp'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: col_scaling
      INTEGER                                            :: chol_info, handle, ik, ikp, ispin, j, &
                                                            kplocal, nao, nmo, nspin
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: pbc_shift_cur, pbc_shift_src
      INTEGER, DIMENSION(2)                              :: kp_range
      LOGICAL                                            :: reload_snapshot_wf, use_pbc_phase_ref, &
                                                            use_real_wfn
      REAL(KIND=dp)                                      :: eval_thresh
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eigenvalues
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: xkp
      TYPE(cp_cfm_type)                                  :: cfm_evecs, cfm_mhalf, cfm_nao_nmo_work, &
                                                            cmos_new, csc_cfm
      TYPE(cp_cfm_type), ALLOCATABLE, DIMENSION(:)       :: csmat_cur
      TYPE(cp_fm_pool_type), POINTER                     :: ao_ao_fm_pool_kp
      TYPE(cp_fm_struct_type), POINTER                   :: ao_ao_struct, mo_struct, nmo_nmo_struct
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s_kp
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_env_type), POINTER                     :: kp
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(qs_matrix_pools_type), POINTER                :: mpools_kp
      TYPE(qs_scf_env_type), POINTER                     :: scf_env
      TYPE(qs_wf_history_type), POINTER                  :: wf_history
      TYPE(qs_wf_snapshot_type), POINTER                 :: t1_state
      TYPE(scf_control_type), POINTER                    :: scf_control

      CALL timeset(routineN, handle)

      NULLIFY (dft_control, scf_control, kpoints, matrix_s_kp, scf_env, kp, &
               mo_struct, wf_history, t1_state)

      CALL get_qs_env(qs_env, kpoints=kpoints, matrix_s_kp=matrix_s_kp, scf_env=scf_env, &
                      dft_control=dft_control, scf_control=scf_control)
      CALL get_kpoint_info(kpoints, xkp=xkp, use_real_wfn=use_real_wfn, kp_range=kp_range)
      kplocal = kp_range(2) - kp_range(1) + 1

      wf_history => qs_env%wf_history
      reload_snapshot_wf = .FALSE.
      IF (PRESENT(load_snapshot_wf)) reload_snapshot_wf = load_snapshot_wf
      NULLIFY (t1_state)
      IF (ASSOCIATED(wf_history)) THEN
         IF (wf_history%store_wf_kp .AND. wf_history%snapshot_count > 0) THEN
            t1_state => wfi_get_snapshot(wf_history, wf_index=1)
         END IF
      END IF
      IF (PRESENT(pbc_shift_ref)) THEN
         ALLOCATE (pbc_shift_src(3, SIZE(pbc_shift_ref, 2)))
         pbc_shift_src(:, :) = pbc_shift_ref(:, :)
         use_pbc_phase_ref = .TRUE.
      ELSE
         use_pbc_phase_ref = .FALSE.
         IF (ASSOCIATED(t1_state)) THEN
            IF (use_real_wfn) THEN
               CPASSERT(ASSOCIATED(t1_state%wf_kp))
            ELSE
               CPASSERT(ASSOCIATED(t1_state%wf_kp_cfm))
            END IF
            CPASSERT(ASSOCIATED(t1_state%kp_pbc_shift))
            reload_snapshot_wf = .TRUE.
            ALLOCATE (pbc_shift_src(3, SIZE(t1_state%kp_pbc_shift, 2)))
            pbc_shift_src(:, :) = t1_state%kp_pbc_shift(:, :)
            use_pbc_phase_ref = .TRUE.
         END IF
      END IF
      IF (use_pbc_phase_ref) CALL wfi_compute_kp_pbc_shift(qs_env, pbc_shift_cur)

      kp => kpoints%kp_env(1)
      nspin = SIZE(kp%mos)
      CALL get_mo_set(kp%mos(1), nao=nao, nmo=nmo)
      ! Real orbitals (only Γ and zone-boundary k-points) run through the same complex algebra:
      ! S(k) and the phases exp(i2πk·n) of atoms moved across the cell boundary are real there.
      IF (use_real_wfn) THEN
         mo_struct => kp%mos(1)%mo_coeff%matrix_struct
      ELSE
         mo_struct => kp%mos(1)%cmo_coeff%matrix_struct
      END IF

      IF ((io_unit > 0) .AND. (print_level > low_print_level)) THEN
         WRITE (UNIT=io_unit, FMT="(/,T2,A)") &
            "Using previous wavefunctions as initial guess for k-points (with reorthogonalization)"
      END IF

      CALL get_kpoint_info(kpoints, mpools=mpools_kp)
      CALL mpools_get(mpools_kp, ao_ao_fm_pool=ao_ao_fm_pool_kp)
      ao_ao_struct => fm_pool_get_el_struct(ao_ao_fm_pool_kp)

      CALL cp_cfm_create(cmos_new, mo_struct)
      CALL cp_cfm_create(cfm_nao_nmo_work, mo_struct)

      NULLIFY (nmo_nmo_struct)
      CALL cp_fm_struct_create(nmo_nmo_struct, template_fmstruct=mo_struct, &
                               nrow_global=nmo, ncol_global=nmo)
      CALL cp_cfm_create(csc_cfm, nmo_nmo_struct)
      CALL cp_fm_struct_release(nmo_nmo_struct)

      ALLOCATE (csmat_cur(kplocal))
      DO ikp = 1, kplocal
         CALL cp_cfm_create(csmat_cur(ikp), ao_ao_struct)
      END DO

      CALL kpoint_operator_get_all(kpoints, scf_env%scf_work1(1), matrix_s_kp, kpoint_slot_s, &
                                   csmat_cur, matrix_row=kpoint_spin_free)

      ! Phase B: bring the WFN from its saved/internal PBC image convention to
      ! the current convention, then orthogonalize it with respect to S(k).
      ALLOCATE (eigenvalues(nmo))
      eval_thresh = 1.0E-12_dp

      DO ikp = 1, kplocal
         kp => kpoints%kp_env(ikp)
         DO ispin = 1, nspin
            IF (use_real_wfn .AND. reload_snapshot_wf) THEN
               CALL cp_fm_to_cfm(msourcer=t1_state%wf_kp(ikp, ispin), mtarget=cmos_new)
            ELSE IF (use_real_wfn) THEN
               CALL cp_fm_to_cfm(msourcer=kp%mos(ispin)%mo_coeff, mtarget=cmos_new)
            ELSE IF (reload_snapshot_wf) THEN
               CALL cp_cfm_to_cfm(t1_state%wf_kp_cfm(ikp, ispin), cmos_new)
            ELSE
               CALL cp_cfm_to_cfm(kp%mos(ispin)%cmo_coeff, cmos_new)
            END IF
            IF (use_pbc_phase_ref) THEN
               ik = kp_range(1) + ikp - 1
               CALL wfi_apply_kp_pbc_phase_cfm(cmos_new, pbc_shift_cur - pbc_shift_src, &
                                               xkp(1:3, ik), matrix_s_kp(1, 1)%matrix)
            END IF

            CALL parallel_gemm('N', 'N', nao, nmo, nao, z_one, &
                               csmat_cur(ikp), cmos_new, z_zero, cfm_nao_nmo_work)
            CALL parallel_gemm('C', 'N', nmo, nmo, nao, z_one, &
                               cmos_new, cfm_nao_nmo_work, z_zero, csc_cfm)

            CALL cp_cfm_cholesky_decompose(csc_cfm, info_out=chol_info)
            IF (chol_info == 0) THEN
               CALL cp_cfm_triangular_multiply(csc_cfm, cmos_new, side='R', invert_tr=.TRUE., uplo_tr='U')
            ELSE
               CALL parallel_gemm('C', 'N', nmo, nmo, nao, z_one, cmos_new, cfm_nao_nmo_work, z_zero, csc_cfm)
               CALL cp_cfm_create(cfm_evecs, csc_cfm%matrix_struct)
               CALL cp_cfm_create(cfm_mhalf, csc_cfm%matrix_struct)
               CALL cp_cfm_heevd(csc_cfm, cfm_evecs, eigenvalues)
               CALL cp_cfm_to_cfm(cfm_evecs, cfm_mhalf)
               ALLOCATE (col_scaling(nmo))
               DO j = 1, nmo
                  IF (eigenvalues(j) > eval_thresh) THEN
                     col_scaling(j) = CMPLX(1.0_dp/SQRT(eigenvalues(j)), 0.0_dp, KIND=dp)
                  ELSE
                     col_scaling(j) = z_zero
                  END IF
               END DO
               CALL cp_cfm_column_scale(cfm_mhalf, col_scaling)
               DEALLOCATE (col_scaling)
               CALL parallel_gemm('N', 'C', nmo, nmo, nmo, z_one, cfm_mhalf, cfm_evecs, z_zero, csc_cfm)
               CALL parallel_gemm('N', 'N', nao, nmo, nmo, z_one, cmos_new, csc_cfm, z_zero, cfm_nao_nmo_work)
               CALL cp_cfm_to_cfm(cfm_nao_nmo_work, cmos_new)
               CALL cp_cfm_release(cfm_evecs)
               CALL cp_cfm_release(cfm_mhalf)
            END IF
            IF (use_real_wfn) THEN
               CALL cp_cfm_to_fm(cmos_new, mtargetr=kp%mos(ispin)%mo_coeff)
            ELSE
               CALL cp_cfm_to_cfm(cmos_new, kp%mos(ispin)%cmo_coeff)
            END IF
         END DO
         ! the MOS now hold extrapolated coefficients that are orthonormal under
         ! the S(k) of the current geometry: a valid trial subspace for solvers.
         ! All WFN-based k-point extrapolation methods converge here (PS/ASPC
         ! and GEXT_PROJ finish through this routine). The flag is set once
         ! at their common write-back.
         kp%mos_prefilled = .TRUE.
      END DO
      DEALLOCATE (eigenvalues)

      ! Phase C: Images sharing one kp%mos need the current image's own spectrum for smearing.
      ! Fixed-occupation OT must preserve its occupied rank after extrapolation; its energy
      ! labels and any padded UKS columns are not a spectrum for refilling the bands.
      IF (ASSOCIATED(t1_state)) THEN
         IF (ALLOCATED(t1_state%mo_state_kp)) THEN
            CPASSERT(SIZE(t1_state%mo_state_kp, 1) == kplocal)
            CPASSERT(SIZE(t1_state%mo_state_kp, 2) == nspin)
            DO ikp = 1, kplocal
               kp => kpoints%kp_env(ikp)
               DO ispin = 1, nspin
                  CALL wfs_restore_mo_state(t1_state%mo_state_kp(ikp, ispin), kp%mos(ispin))
               END DO
            END DO
         END IF
      END IF
      CALL qs_kpoint_state_commit(qs_env, update_occupations=.TRUE., &
                                  fixed_occupations=scf_env%method == ot_method_nr .AND. &
                                  .NOT. (dft_control%smear .OR. scf_control%smear%do_smear))

      ! Cleanup
      DO ikp = 1, kplocal
         CALL cp_cfm_release(csmat_cur(ikp))
      END DO
      DEALLOCATE (csmat_cur)
      CALL cp_cfm_release(cmos_new)
      CALL cp_cfm_release(cfm_nao_nmo_work)
      CALL cp_cfm_release(csc_cfm)
      IF (ALLOCATED(pbc_shift_cur)) DEALLOCATE (pbc_shift_cur)
      IF (ALLOCATED(pbc_shift_src)) DEALLOCATE (pbc_shift_src)

      CALL timestop(handle)
   END SUBROUTINE wfi_use_prev_wf_kp

! **************************************************************************************************
!> \brief Stores the internal PBC image shift used for k-point neighbor-list construction.
!>        shift = scaled(pbc(r))-scaled(r), i.e. the integer image displacement caused by pbc().
!> \param snapshot ...
!> \param cell ...
!> \param particle_set ...
! **************************************************************************************************
   SUBROUTINE wfi_store_kp_pbc_shift(snapshot, cell, particle_set)
      TYPE(qs_wf_snapshot_type), POINTER                 :: snapshot
      TYPE(cell_type), POINTER                           :: cell
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      INTEGER                                            :: iatom, natom
      REAL(KIND=dp), DIMENSION(3)                        :: frac_pbc, frac_raw, r_pbc

      CPASSERT(ASSOCIATED(snapshot))
      CPASSERT(ASSOCIATED(cell))
      CPASSERT(ASSOCIATED(particle_set))

      natom = SIZE(particle_set)
      IF (ASSOCIATED(snapshot%kp_pbc_shift)) THEN
         DEALLOCATE (snapshot%kp_pbc_shift)
      END IF
      ALLOCATE (snapshot%kp_pbc_shift(3, natom))
      DO iatom = 1, natom
         r_pbc(1:3) = pbc(particle_set(iatom)%r(1:3), cell)
         CALL real_to_scaled(frac_raw, particle_set(iatom)%r(1:3), cell)
         CALL real_to_scaled(frac_pbc, r_pbc(1:3), cell)
         snapshot%kp_pbc_shift(1:3, iatom) = NINT(frac_pbc(1:3) - frac_raw(1:3))
      END DO
   END SUBROUTINE wfi_store_kp_pbc_shift

! **************************************************************************************************
!> \brief Computes the current internal PBC image shift used by pbc().
!> \param qs_env ...
!> \param pbc_shift ...
! **************************************************************************************************
   SUBROUTINE wfi_compute_kp_pbc_shift(qs_env, pbc_shift)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      INTEGER, ALLOCATABLE, DIMENSION(:, :), INTENT(OUT) :: pbc_shift

      INTEGER                                            :: iatom, natom
      REAL(KIND=dp), DIMENSION(3)                        :: frac_pbc, frac_raw, r_pbc
      TYPE(cell_type), POINTER                           :: cell
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      NULLIFY (cell, particle_set)
      CALL get_qs_env(qs_env, cell=cell, particle_set=particle_set)
      CPASSERT(ASSOCIATED(cell))
      CPASSERT(ASSOCIATED(particle_set))

      natom = SIZE(particle_set)
      ALLOCATE (pbc_shift(3, natom))
      DO iatom = 1, natom
         r_pbc(1:3) = pbc(particle_set(iatom)%r(1:3), cell)
         CALL real_to_scaled(frac_raw, particle_set(iatom)%r(1:3), cell)
         CALL real_to_scaled(frac_pbc, r_pbc(1:3), cell)
         pbc_shift(1:3, iatom) = NINT(frac_pbc(1:3) - frac_raw(1:3))
      END DO
   END SUBROUTINE wfi_compute_kp_pbc_shift

! **************************************************************************************************
!> \brief Applies the atom-wise Bloch phase associated with a change of the internal
!>        k-point PBC image convention to a complex MO coefficient matrix.
!> \param cmos complex MO coefficients
!> \param pbc_shift_delta target shift minus source shift for each atom
!> \param xk fractional k-point coordinates
!> \param matrix_template AO block structure used to map rows to atoms
! **************************************************************************************************
   SUBROUTINE wfi_apply_kp_pbc_phase_cfm(cmos, pbc_shift_delta, xk, matrix_template)
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: cmos
      INTEGER, DIMENSION(:, :), INTENT(IN)               :: pbc_shift_delta
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: xk
      TYPE(dbcsr_type), POINTER                          :: matrix_template

      COMPLEX(KIND=dp)                                   :: phase
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: zblock
      INTEGER                                            :: iatom, natom, nmo, nrow, row_start
      INTEGER, DIMENSION(:), POINTER                     :: row_blk_size
      REAL(KIND=dp)                                      :: theta

      CPASSERT(ASSOCIATED(matrix_template))

      natom = SIZE(pbc_shift_delta, 2)
      CALL cp_cfm_get_info(cmos, ncol_global=nmo)
      NULLIFY (row_blk_size)
      CALL dbcsr_get_info(matrix_template, row_blk_size=row_blk_size)
      CPASSERT(SIZE(row_blk_size) >= natom)

      row_start = 1
      DO iatom = 1, natom
         nrow = row_blk_size(iatom)
         IF (ANY(pbc_shift_delta(1:3, iatom) /= 0)) THEN
            theta = twopi*SUM(xk(1:3)*REAL(pbc_shift_delta(1:3, iatom), KIND=dp))
            phase = CMPLX(COS(theta), SIN(theta), KIND=dp)
            ALLOCATE (zblock(nrow, nmo))
            CALL cp_cfm_get_submatrix(cmos, zblock, row_start, 1, nrow, nmo)
            zblock = phase*zblock
            CALL cp_cfm_set_submatrix(cmos, zblock, row_start, 1, nrow, nmo)
            DEALLOCATE (zblock)
         END IF
         row_start = row_start + nrow
      END DO
   END SUBROUTINE wfi_apply_kp_pbc_phase_cfm

! **************************************************************************************************
!> \brief Performs PS/ASPC wavefunction extrapolation for k-point calculations.
!>        Applies PS/ASPC coefficients to complex MO coefficients at each k-point,
!>        with subspace alignment via historical overlap matrices.
!>        Delegates final orthogonalization and density building to wfi_use_prev_wf_kp.
!> \param wf_history  wavefunction history buffer
!> \param qs_env      QS environment
!> \param nvec        number of history snapshots to use
!> \param io_unit     output unit for logging
!> \param print_level current print level
! **************************************************************************************************
   SUBROUTINE wfi_extrapolate_ps_aspc_kp(wf_history, qs_env, nvec, io_unit, print_level)
      TYPE(qs_wf_history_type), POINTER                  :: wf_history
      TYPE(qs_environment_type), POINTER                 :: qs_env
      INTEGER, INTENT(IN)                                :: nvec, io_unit, print_level

      CHARACTER(LEN=*), PARAMETER :: routineN = 'wfi_extrapolate_ps_aspc_kp'

      INTEGER                                            :: handle, i, ik, ikp, ispin, kplocal, &
                                                            method_nr, nao, nmo, nspin
      INTEGER, DIMENSION(2)                              :: kp_range
      LOGICAL                                            :: use_real_wfn
      REAL(KIND=dp)                                      :: alpha_coeff
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: xkp
      TYPE(cp_cfm_type)                                  :: cfm_nao_nmo_work, cmos_1, cmos_i, &
                                                            cmos_new, csc_cfm
      TYPE(cp_cfm_type), POINTER                         :: mo_coeff
      TYPE(cp_fm_struct_type), POINTER                   :: nmo_nmo_struct
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s_kp
      TYPE(kpoint_env_type), POINTER                     :: kp
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(qs_wf_snapshot_type), POINTER                 :: t0_state, t1_state

      method_nr = wf_history%interpolation_method_nr

      CALL timeset(routineN, handle)
      NULLIFY (kpoints, kp, mo_coeff, t0_state, t1_state, nmo_nmo_struct, &
               matrix_s_kp, xkp)

      CALL get_qs_env(qs_env, kpoints=kpoints, matrix_s_kp=matrix_s_kp)
      CALL get_kpoint_info(kpoints, use_real_wfn=use_real_wfn, kp_range=kp_range, xkp=xkp)
      kplocal = kp_range(2) - kp_range(1) + 1

      IF (use_real_wfn) THEN
         IF (method_nr == wfi_aspc_nr) THEN
            CALL cp_warn(__LOCATION__, "ASPC with k-points requires complex wavefunctions; "// &
                         "falling back to USE_PREV_WF.")
         ELSE
            CALL cp_warn(__LOCATION__, "PS with k-points requires complex wavefunctions; "// &
                         "falling back to USE_PREV_WF.")
         END IF
         CALL wfi_use_prev_wf_kp(qs_env, io_unit, print_level)
         CALL timestop(handle)
         RETURN
      END IF

      kp => kpoints%kp_env(1)
      nspin = SIZE(kp%mos)
      CALL get_mo_set(kp%mos(1), nao=nao, nmo=nmo, cmo_coeff=mo_coeff)

      IF (method_nr == wfi_aspc_nr) THEN
         IF ((io_unit > 0) .AND. (print_level > low_print_level)) THEN
            WRITE (UNIT=io_unit, FMT="(/,T2,A,/,T3,A,I0)") &
               "Parameters for the always stable predictor-corrector (ASPC) method:", &
               "ASPC order: ", MAX(nvec - 2, 0)
         END IF
      END IF

      IF (method_nr == wfi_aspc_nr) THEN
         CALL cp_cfm_create(cmos_new, mo_coeff%matrix_struct, set_zero=.TRUE.)
         CALL cp_cfm_create(cmos_1, mo_coeff%matrix_struct, set_zero=.TRUE.)
         CALL cp_cfm_create(cmos_i, mo_coeff%matrix_struct, set_zero=.TRUE.)
         CALL cp_cfm_create(cfm_nao_nmo_work, mo_coeff%matrix_struct, set_zero=.TRUE.)
      ELSE
         CALL cp_cfm_create(cmos_new, mo_coeff%matrix_struct)
         CALL cp_cfm_create(cmos_1, mo_coeff%matrix_struct)
         CALL cp_cfm_create(cmos_i, mo_coeff%matrix_struct)
         CALL cp_cfm_create(cfm_nao_nmo_work, mo_coeff%matrix_struct)
      END IF

      CALL cp_fm_struct_create(nmo_nmo_struct, template_fmstruct=mo_coeff%matrix_struct, &
                               nrow_global=nmo, ncol_global=nmo)
      IF (method_nr == wfi_aspc_nr) THEN
         CALL cp_cfm_create(csc_cfm, nmo_nmo_struct, set_zero=.TRUE.)
      ELSE
         CALL cp_cfm_create(csc_cfm, nmo_nmo_struct)
      END IF
      CALL cp_fm_struct_release(nmo_nmo_struct)

      ! Phase 1: Initialize C_new(k) = B(1) * C_1(k)
      t1_state => wfi_get_snapshot(wf_history, wf_index=1)
      IF (method_nr == wfi_aspc_nr) THEN
         alpha_coeff = REAL(4*nvec - 2, KIND=dp)/REAL(nvec + 1, KIND=dp)
         IF ((io_unit > 0) .AND. (print_level > low_print_level)) THEN
            WRITE (UNIT=io_unit, FMT="(T3,A2,I0,A4,F10.6)") "B(", 1, ") = ", alpha_coeff
         END IF
      ELSE
         alpha_coeff = nvec
      END IF

      DO ikp = 1, kplocal
         kp => kpoints%kp_env(ikp)
         DO ispin = 1, nspin
            CALL cp_cfm_to_cfm(t1_state%wf_kp_cfm(ikp, ispin), cmos_new)
            CALL cp_cfm_scale(alpha_coeff, cmos_new)
            CALL cp_cfm_to_cfm(cmos_new, kp%mos(ispin)%cmo_coeff)
         END DO
      END DO

      ! Phase 2: Accumulate historical snapshots C_new += B(i) * C_proj(k)
      DO i = 2, nvec
         t0_state => wfi_get_snapshot(wf_history, wf_index=i)
         IF (method_nr == wfi_aspc_nr) THEN
            alpha_coeff = (-1.0_dp)**(i + 1)*REAL(i, KIND=dp)* &
                          binomial(2*nvec, nvec - i)/binomial(2*nvec - 2, nvec - 1)
            IF ((io_unit > 0) .AND. (print_level > low_print_level)) THEN
               WRITE (UNIT=io_unit, FMT="(T3,A2,I0,A4,F10.6)") "B(", i, ") = ", alpha_coeff
            END IF
         ELSE
            alpha_coeff = -1.0_dp*alpha_coeff*REAL(nvec - i + 1, dp)/REAL(i, dp)
         END IF

         DO ikp = 1, kplocal
            kp => kpoints%kp_env(ikp)
            DO ispin = 1, nspin
               ik = kp_range(1) + ikp - 1
               CALL cp_cfm_to_cfm(t1_state%wf_kp_cfm(ikp, ispin), cmos_1)
               CALL cp_cfm_to_cfm(t0_state%wf_kp_cfm(ikp, ispin), cmos_i)

               ! Express the reference snapshot in the image convention of snapshot i,
               ! because the historical overlap below belongs to snapshot i.
               CALL wfi_apply_kp_pbc_phase_cfm(cmos_1, t0_state%kp_pbc_shift - t1_state%kp_pbc_shift, &
                                               xkp(1:3, ik), matrix_s_kp(1, 1)%matrix)

               ! Subspace projection: C_proj = C_i * (C_i^dag S_i C_1)
               CALL parallel_gemm('N', 'N', nao, nmo, nao, z_one, &
                                  t0_state%overlap_cfm_kp(ikp), cmos_1, z_zero, cfm_nao_nmo_work)
               CALL parallel_gemm('C', 'N', nmo, nmo, nao, z_one, &
                                  cmos_i, cfm_nao_nmo_work, z_zero, csc_cfm)
               CALL parallel_gemm('N', 'N', nao, nmo, nmo, z_one, &
                                  cmos_i, csc_cfm, z_zero, cfm_nao_nmo_work)

               ! Convert the projected contribution from snapshot i to the reference
               ! image convention of snapshot 1. The final conversion to the current
               ! convention is centralized in wfi_use_prev_wf_kp.
               CALL wfi_apply_kp_pbc_phase_cfm(cfm_nao_nmo_work, t1_state%kp_pbc_shift - t0_state%kp_pbc_shift, &
                                               xkp(1:3, ik), matrix_s_kp(1, 1)%matrix)

               CALL cp_cfm_to_cfm(kp%mos(ispin)%cmo_coeff, cmos_new)
               CALL cp_cfm_scale_and_add(z_one, cmos_new, CMPLX(alpha_coeff, 0.0_dp, KIND=dp), cfm_nao_nmo_work)
               CALL cp_cfm_to_cfm(cmos_new, kp%mos(ispin)%cmo_coeff)
            END DO
         END DO
      END DO

      CALL cp_cfm_release(cmos_new)
      CALL cp_cfm_release(cmos_1)
      CALL cp_cfm_release(cmos_i)
      CALL cp_cfm_release(cfm_nao_nmo_work)
      CALL cp_cfm_release(csc_cfm)

      ! Phase 3: Convert the extrapolated WFN from the reference snapshot image
      ! convention to the current k-point PBC convention, then reorthogonalize and
      ! rebuild the density. Keep the actual phase handling centralized in
      ! wfi_use_prev_wf_kp so that USE_PREV_WF and ASPC/PS share the same path.
      CALL wfi_use_prev_wf_kp(qs_env, 0, print_level, pbc_shift_ref=t1_state%kp_pbc_shift, &
                              load_snapshot_wf=.FALSE.)

      CALL timestop(handle)

   END SUBROUTINE wfi_extrapolate_ps_aspc_kp

! **************************************************************************************************
!> \brief GEXT_PROJ/GEXT_PROJ_QTR wavefunction extrapolation for complex k-points.
!>        This follows the existing ASPC/PS k-point projection path, but uses
!>        the GEXT-fitted coefficients.
!> \param wf_history wavefunction history buffer
!> \param qs_env The QS environment
!> \param nvec number of previous wavefunctions
!> \param io_unit output unit
!> \param print_level current print level
! **************************************************************************************************
   SUBROUTINE wfi_extrapolate_gext_proj_kp(wf_history, qs_env, nvec, io_unit, print_level)
      TYPE(qs_wf_history_type), POINTER                  :: wf_history
      TYPE(qs_environment_type), POINTER                 :: qs_env
      INTEGER, INTENT(IN)                                :: nvec, io_unit, print_level

      CHARACTER(LEN=*), PARAMETER :: routineN = 'wfi_extrapolate_gext_proj_kp'

      INTEGER                                            :: handle, i, ik, ikp, ispin, kplocal, &
                                                            method_nr, nao, nmo, nspin
      INTEGER, DIMENSION(2)                              :: kp_range
      LOGICAL                                            :: use_real_wfn
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: coeffs, weight_kp
      REAL(KIND=dp), DIMENSION(:), POINTER               :: wkp
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: xkp
      TYPE(cp_cfm_type)                                  :: cfm_nao_nmo_work, cmos_1, cmos_i, &
                                                            cmos_new, csc_cfm
      TYPE(cp_cfm_type), ALLOCATABLE, DIMENSION(:)       :: csmat_cur
      TYPE(cp_cfm_type), POINTER                         :: mo_coeff
      TYPE(cp_fm_pool_type), POINTER                     :: ao_ao_fm_pool_kp
      TYPE(cp_fm_struct_type), POINTER                   :: ao_ao_struct, nmo_nmo_struct
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s_kp
      TYPE(kpoint_env_type), POINTER                     :: kp
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(mp_para_env_type), POINTER                    :: para_env_inter_kp
      TYPE(qs_matrix_pools_type), POINTER                :: mpools_kp
      TYPE(qs_scf_env_type), POINTER                     :: scf_env
      TYPE(qs_wf_snapshot_type), POINTER                 :: t0_state, t1_state

      method_nr = wf_history%interpolation_method_nr

      CALL timeset(routineN, handle)
      NULLIFY (ao_ao_struct, kp, kpoints, matrix_s_kp, mo_coeff, mpools_kp, &
               para_env_inter_kp, scf_env, t0_state, t1_state, wkp, xkp, nmo_nmo_struct, &
               ao_ao_fm_pool_kp)

      CALL get_qs_env(qs_env, kpoints=kpoints, matrix_s_kp=matrix_s_kp, scf_env=scf_env)
      CALL get_kpoint_info(kpoints, use_real_wfn=use_real_wfn, kp_range=kp_range, &
                           wkp=wkp, xkp=xkp, &
                           mpools=mpools_kp, para_env_inter_kp=para_env_inter_kp)
      kplocal = kp_range(2) - kp_range(1) + 1

      IF (use_real_wfn) THEN
         CALL cp_warn(__LOCATION__, "GExt with k-points requires complex wavefunctions; "// &
                      "falling back to USE_PREV_WF.")
         CALL wfi_use_prev_wf_kp(qs_env, io_unit, print_level)
         CALL timestop(handle)
         RETURN
      END IF

      IF (nvec >= wf_history%memory_depth) THEN
         IF ((qs_env%scf_control%max_scf_hist /= 0) .AND. &
             (qs_env%scf_control%eps_scf_hist /= 0)) THEN
            qs_env%scf_control%max_scf = qs_env%scf_control%max_scf_hist
            qs_env%scf_control%eps_scf = qs_env%scf_control%eps_scf_hist
            qs_env%scf_control%outer_scf%have_scf = .FALSE.
         ELSE IF (qs_env%scf_control%max_scf_hist /= 0) THEN
            qs_env%scf_control%max_scf = qs_env%scf_control%max_scf_hist
            qs_env%scf_control%outer_scf%have_scf = .FALSE.
         ELSE IF (qs_env%scf_control%eps_scf_hist /= 0) THEN
            qs_env%scf_control%eps_scf = qs_env%scf_control%eps_scf_hist
         END IF
      END IF

      kp => kpoints%kp_env(1)
      nspin = SIZE(kp%mos)
      CALL get_mo_set(kp%mos(1), nao=nao, nmo=nmo, cmo_coeff=mo_coeff)

      CALL mpools_get(mpools_kp, ao_ao_fm_pool=ao_ao_fm_pool_kp)
      ao_ao_struct => fm_pool_get_el_struct(ao_ao_fm_pool_kp)

      ALLOCATE (csmat_cur(kplocal), weight_kp(kplocal))
      DO ikp = 1, kplocal
         CALL cp_cfm_create(csmat_cur(ikp), ao_ao_struct)
         weight_kp(ikp) = wkp(kp_range(1) + ikp - 1)
      END DO

      CALL kpoint_operator_get_all(kpoints, scf_env%scf_work1(1), matrix_s_kp, kpoint_slot_s, &
                                   csmat_cur, matrix_row=kpoint_spin_free)

      ALLOCATE (coeffs(nvec))
      IF (method_nr == wfi_gext_proj_nr) THEN
         CALL diff_fitting(wf_history, matrix_s_kp(1, 1)%matrix, coeffs, nvec, &
                           1e-4_dp, io_unit, print_level, current_overlap_kp=csmat_cur, &
                           kpoint_weights=weight_kp, para_env_inter_kp=para_env_inter_kp)
      ELSE
         CALL tr_fitting(wf_history, matrix_s_kp(1, 1)%matrix, coeffs, nvec, &
                         1e-4_dp, io_unit, print_level, current_overlap_kp=csmat_cur, &
                         kpoint_weights=weight_kp, para_env_inter_kp=para_env_inter_kp)
      END IF

      ! Accumulate the extrapolated WFN using the same projected-WFN path as ASPC/PS.
      CALL cp_cfm_create(cmos_new, mo_coeff%matrix_struct)
      CALL cp_cfm_create(cmos_1, mo_coeff%matrix_struct)
      CALL cp_cfm_create(cmos_i, mo_coeff%matrix_struct)
      CALL cp_cfm_create(cfm_nao_nmo_work, mo_coeff%matrix_struct)
      CALL cp_fm_struct_create(nmo_nmo_struct, template_fmstruct=mo_coeff%matrix_struct, &
                               nrow_global=nmo, ncol_global=nmo)
      CALL cp_cfm_create(csc_cfm, nmo_nmo_struct)
      CALL cp_fm_struct_release(nmo_nmo_struct)

      t1_state => wfi_get_snapshot(wf_history, wf_index=1)
      DO ikp = 1, kplocal
         kp => kpoints%kp_env(ikp)
         DO ispin = 1, nspin
            CALL cp_cfm_set_all(kp%mos(ispin)%cmo_coeff, z_zero)
         END DO
      END DO

      DO i = 1, nvec
         t0_state => wfi_get_snapshot(wf_history, wf_index=i)
         DO ikp = 1, kplocal
            kp => kpoints%kp_env(ikp)
            ik = kp_range(1) + ikp - 1
            DO ispin = 1, nspin
               CALL cp_cfm_to_cfm(t1_state%wf_kp_cfm(ikp, ispin), cmos_1)
               CALL cp_cfm_to_cfm(t0_state%wf_kp_cfm(ikp, ispin), cmos_i)

               CALL wfi_apply_kp_pbc_phase_cfm(cmos_1, t0_state%kp_pbc_shift - t1_state%kp_pbc_shift, &
                                               xkp(1:3, ik), matrix_s_kp(1, 1)%matrix)

               CALL parallel_gemm('N', 'N', nao, nmo, nao, z_one, &
                                  t0_state%overlap_cfm_kp(ikp), cmos_1, z_zero, cfm_nao_nmo_work)
               CALL parallel_gemm('C', 'N', nmo, nmo, nao, z_one, &
                                  cmos_i, cfm_nao_nmo_work, z_zero, csc_cfm)
               CALL parallel_gemm('N', 'N', nao, nmo, nmo, z_one, &
                                  cmos_i, csc_cfm, z_zero, cfm_nao_nmo_work)

               CALL wfi_apply_kp_pbc_phase_cfm(cfm_nao_nmo_work, t1_state%kp_pbc_shift - t0_state%kp_pbc_shift, &
                                               xkp(1:3, ik), matrix_s_kp(1, 1)%matrix)

               CALL cp_cfm_to_cfm(kp%mos(ispin)%cmo_coeff, cmos_new)
               CALL cp_cfm_scale_and_add(z_one, cmos_new, CMPLX(coeffs(i), 0.0_dp, KIND=dp), cfm_nao_nmo_work)
               CALL cp_cfm_to_cfm(cmos_new, kp%mos(ispin)%cmo_coeff)
            END DO
         END DO
      END DO

      CALL cp_cfm_release(cmos_new)
      CALL cp_cfm_release(cmos_1)
      CALL cp_cfm_release(cmos_i)
      CALL cp_cfm_release(cfm_nao_nmo_work)
      CALL cp_cfm_release(csc_cfm)

      CALL wfi_use_prev_wf_kp(qs_env, 0, print_level, pbc_shift_ref=t1_state%kp_pbc_shift, &
                              load_snapshot_wf=.FALSE.)

      DO ikp = 1, kplocal
         CALL cp_cfm_release(csmat_cur(ikp))
      END DO
      DEALLOCATE (csmat_cur, coeffs, weight_kp)

      CALL timestop(handle)

   END SUBROUTINE wfi_extrapolate_gext_proj_kp

! **************************************************************************************************
!> \brief Decides if scf control variables has to changed due
!>      to using a WF extrapolation.
!> \param qs_env The QS environment
!> \param nvec ...
!> \par History
!>      11.2006 created [TdK]
!> \author Thomas D. Kuehne (tkuehne@phys.chem.ethz.ch)
! **************************************************************************************************
   ELEMENTAL SUBROUTINE wfi_set_history_variables(qs_env, nvec)
      TYPE(qs_environment_type), INTENT(INOUT)           :: qs_env
      INTEGER, INTENT(IN)                                :: nvec

      IF (nvec >= qs_env%wf_history%memory_depth) THEN
         IF ((qs_env%scf_control%max_scf_hist /= 0) .AND. (qs_env%scf_control%eps_scf_hist /= 0)) THEN
            qs_env%scf_control%max_scf = qs_env%scf_control%max_scf_hist
            qs_env%scf_control%eps_scf = qs_env%scf_control%eps_scf_hist
            qs_env%scf_control%outer_scf%have_scf = .FALSE.
         ELSE IF (qs_env%scf_control%max_scf_hist /= 0) THEN
            qs_env%scf_control%max_scf = qs_env%scf_control%max_scf_hist
            qs_env%scf_control%outer_scf%have_scf = .FALSE.
         ELSE IF (qs_env%scf_control%eps_scf_hist /= 0) THEN
            qs_env%scf_control%eps_scf = qs_env%scf_control%eps_scf_hist
            qs_env%scf_control%outer_scf%eps_scf = qs_env%scf_control%eps_scf_hist
         END IF
      END IF

   END SUBROUTINE wfi_set_history_variables

! **************************************************************************************************
!> \brief updates the snapshot buffer, taking a new snapshot
!> \param wf_history the history buffer to update
!> \param qs_env the qs_env we get the info from
!> \param dt ...
!> \par History
!>      02.2003 created [fawzi]
!> \author fawzi
! **************************************************************************************************
   SUBROUTINE wfi_update(wf_history, qs_env, dt)
      TYPE(qs_wf_history_type), POINTER                  :: wf_history
      TYPE(qs_environment_type), POINTER                 :: qs_env
      REAL(KIND=dp), INTENT(IN)                          :: dt

      CPASSERT(ASSOCIATED(wf_history))
      CPASSERT(wf_history%ref_count > 0)
      CPASSERT(ASSOCIATED(qs_env))

      wf_history%snapshot_count = wf_history%snapshot_count + 1
      IF (wf_history%memory_depth > 0) THEN
         wf_history%last_state_index = MODULO(wf_history%snapshot_count, &
                                              wf_history%memory_depth) + 1
         CALL wfs_update(snapshot=wf_history%past_states &
                         (wf_history%last_state_index)%snapshot, wf_history=wf_history, &
                         qs_env=qs_env, dt=dt)
      END IF
   END SUBROUTINE wfi_update

! **************************************************************************************************
!> \brief reorthogonalizes the mos
!> \param qs_env the qs_env in which to orthogonalize
!> \param v_matrix the vectors to orthogonalize
!> \param n_col number of column of v to orthogonalize
!> \par History
!>      04.2003 created [fawzi]
!> \author Fawzi Mohamed
! **************************************************************************************************
   SUBROUTINE reorthogonalize_vectors(qs_env, v_matrix, n_col)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_fm_type), INTENT(IN)                       :: v_matrix
      INTEGER, INTENT(IN), OPTIONAL                      :: n_col

      CHARACTER(LEN=*), PARAMETER :: routineN = 'reorthogonalize_vectors'

      INTEGER                                            :: handle, my_n_col
      LOGICAL                                            :: has_unit_metric, &
                                                            ortho_contains_cholesky, &
                                                            smearing_is_used
      TYPE(cp_fm_pool_type), POINTER                     :: maxao_maxmo_fm_pool
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(qs_matrix_pools_type), POINTER                :: mpools
      TYPE(qs_scf_env_type), POINTER                     :: scf_env
      TYPE(scf_control_type), POINTER                    :: scf_control

      NULLIFY (scf_env, scf_control, maxao_maxmo_fm_pool, matrix_s, mpools, dft_control)
      CALL timeset(routineN, handle)

      CPASSERT(ASSOCIATED(qs_env))

      CALL cp_fm_get_info(v_matrix, ncol_global=my_n_col)
      IF (PRESENT(n_col)) my_n_col = n_col
      CALL get_qs_env(qs_env, mpools=mpools, &
                      scf_env=scf_env, &
                      scf_control=scf_control, &
                      matrix_metric=matrix_s, &
                      dft_control=dft_control)
      CALL mpools_get(mpools, maxao_maxmo_fm_pool=maxao_maxmo_fm_pool)
      IF (ASSOCIATED(scf_env)) THEN
         ortho_contains_cholesky = (scf_env%method /= ot_method_nr) .AND. &
                                   (scf_env%cholesky_method > 0) .AND. &
                                   ASSOCIATED(scf_env%ortho)
      ELSE
         ortho_contains_cholesky = .FALSE.
      END IF

      CALL get_qs_env(qs_env, has_unit_metric=has_unit_metric)
      smearing_is_used = .FALSE.
      IF (dft_control%smear) THEN
         smearing_is_used = .TRUE.
      END IF

      IF (has_unit_metric) THEN
         CALL make_basis_simple(v_matrix, my_n_col)
      ELSE IF (smearing_is_used) THEN
         CALL make_basis_lowdin(vmatrix=v_matrix, ncol=my_n_col, &
                                matrix_s=matrix_s(1)%matrix)
      ELSE IF (ortho_contains_cholesky) THEN
         CALL make_basis_cholesky(vmatrix=v_matrix, ncol=my_n_col, &
                                  ortho=scf_env%ortho)
      ELSE
         CALL make_basis_sm(v_matrix, my_n_col, matrix_s(1)%matrix)
      END IF
      CALL timestop(handle)
   END SUBROUTINE reorthogonalize_vectors

! **************************************************************************************************
!> \brief purges wf_history retaining only the latest snapshot
!> \param qs_env the qs env with the latest result, and that will contain
!>        the purged wf_history
!> \par History
!>      05.2016 created [Nico Holmberg]
!> \author Nico Holmberg
! **************************************************************************************************
   SUBROUTINE wfi_purge_history(qs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'wfi_purge_history'

      INTEGER                                            :: handle, io_unit, print_level
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(qs_wf_history_type), POINTER                  :: wf_history

      NULLIFY (dft_control, wf_history)

      CALL timeset(routineN, handle)
      logger => cp_get_default_logger()
      print_level = logger%iter_info%print_level
      io_unit = cp_print_key_unit_nr(logger, qs_env%input, "DFT%SCF%PRINT%PROGRAM_RUN_INFO", &
                                     extension=".scfLog")

      CPASSERT(ASSOCIATED(qs_env))
      CPASSERT(ASSOCIATED(qs_env%wf_history))
      CPASSERT(qs_env%wf_history%ref_count > 0)
      CALL get_qs_env(qs_env, dft_control=dft_control)

      SELECT CASE (qs_env%wf_history%interpolation_method_nr)
      CASE (wfi_use_guess_method_nr, wfi_use_prev_wf_method_nr, &
            wfi_use_prev_p_method_nr, wfi_frozen_method_nr)
         ! do nothing
      CASE (wfi_linear_wf_method_nr, wfi_linear_p_method_nr, &
            wfi_linear_ps_method_nr, wfi_ps_method_nr, &
            wfi_aspc_nr, wfi_gext_proj_nr, wfi_gext_proj_qtr_nr)
         IF (qs_env%wf_history%snapshot_count >= 2) THEN
            IF (debug_this_module .AND. io_unit > 0) THEN
               WRITE (io_unit, FMT="(T2,A)") "QS| Purging WFN history"
            END IF
            CALL wfi_create(wf_history, interpolation_method_nr= &
                            dft_control%qs_control%wf_interpolation_method_nr, &
                            extrapolation_order=dft_control%qs_control%wf_extrapolation_order, &
                            has_unit_metric=qs_env%has_unit_metric)
            CALL set_qs_env(qs_env=qs_env, &
                            wf_history=wf_history)
            CALL wfi_release(wf_history)
            CALL wfi_update(qs_env%wf_history, qs_env=qs_env, dt=1.0_dp)
         END IF
      CASE DEFAULT
         CPABORT("Unknown extrapolation method.")
      END SELECT
      CALL timestop(handle)

   END SUBROUTINE wfi_purge_history

! **************************************************************************************************
!> \brief Gives the coefficients that best approximate the new overlap
!>        as a linear combination of the previous overlaps in the
!>        wf_history buffer. This is done by solving
!>        argmin_a || S_{n+1} - S_{n} - \sum_i^{nvec-1} a_i (S_{n-q+i} - S_{n}) ||^2
!> \param wf_history wavefunction history buffer, containing the previous overlaps
!> \param current_overlap current overlap in dbcsr format
!> \param coeffs resulting nvec coefficients
!> \param nvec number of previous overlaps
!> \param eps Tikhonov regularization
!> \param io_unit output unit
!> \param print_level print level
!> \param current_overlap_kp ...
!> \param kpoint_weights ...
!> \param para_env_inter_kp ...
!> \par History
!>      04.2026 created [Michele Nottoli]
!> \author Michele Nottoli
! **************************************************************************************************
   SUBROUTINE diff_fitting(wf_history, current_overlap, coeffs, nvec, eps, io_unit, print_level, &
                           current_overlap_kp, kpoint_weights, para_env_inter_kp)
      TYPE(qs_wf_history_type), POINTER                  :: wf_history
      TYPE(dbcsr_type), INTENT(IN)                       :: current_overlap
      INTEGER, INTENT(IN)                                :: nvec
      REAL(KIND=dp), INTENT(OUT)                         :: coeffs(nvec)
      REAL(KIND=dp), INTENT(IN)                          :: eps
      INTEGER, INTENT(IN)                                :: io_unit, print_level
      TYPE(cp_cfm_type), DIMENSION(:), INTENT(IN), &
         OPTIONAL                                        :: current_overlap_kp
      REAL(KIND=dp), DIMENSION(:), INTENT(IN), OPTIONAL  :: kpoint_weights
      TYPE(mp_para_env_type), OPTIONAL, POINTER          :: para_env_inter_kp

      COMPLEX(KIND=dp)                                   :: ztrace
      INTEGER                                            :: i, icol_local, ikp, info, irow_local, j
      REAL(KIND=dp)                                      :: error, norm_ref, weight
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: b
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: A
      TYPE(cp_cfm_type)                                  :: target_diff_cfm, tmp_conj_cfm, &
                                                            tmp_i_cfm, tmp_j_cfm
      TYPE(dbcsr_type)                                   :: target_diff, tmp_i, tmp_j, tmp_k
      TYPE(qs_wf_snapshot_type), POINTER                 :: ref_state, state

      IF (nvec <= 0) THEN
         CPABORT("Not enough vectors to do the fitting")
      ELSE IF (nvec == 1) THEN
         coeffs(1) = 1.0_dp
         RETURN
      END IF

      IF (PRESENT(current_overlap_kp)) THEN
         ALLOCATE (A(nvec - 1, nvec - 1), b(nvec - 1))
         A = 0.0_dp
         b = 0.0_dp

         ref_state => wfi_get_snapshot(wf_history, wf_index=1)
         CALL cp_cfm_create(target_diff_cfm, current_overlap_kp(1)%matrix_struct)
         CALL cp_cfm_create(tmp_i_cfm, current_overlap_kp(1)%matrix_struct)
         CALL cp_cfm_create(tmp_j_cfm, current_overlap_kp(1)%matrix_struct)
         CALL cp_cfm_create(tmp_conj_cfm, current_overlap_kp(1)%matrix_struct)

         DO ikp = 1, SIZE(current_overlap_kp)
            weight = 1.0_dp
            IF (PRESENT(kpoint_weights)) weight = kpoint_weights(ikp)

            CALL cp_cfm_to_cfm(current_overlap_kp(ikp), target_diff_cfm)
            CALL cp_cfm_scale_and_add(z_one, target_diff_cfm, CMPLX(-1.0_dp, 0.0_dp, KIND=dp), &
                                      ref_state%overlap_cfm_kp(ikp))
            DO i = 2, nvec
               state => wfi_get_snapshot(wf_history, wf_index=i)
               CALL cp_cfm_to_cfm(state%overlap_cfm_kp(ikp), tmp_i_cfm)
               CALL cp_cfm_scale_and_add(z_one, tmp_i_cfm, CMPLX(-1.0_dp, 0.0_dp, KIND=dp), &
                                         ref_state%overlap_cfm_kp(ikp))
               CALL cp_cfm_to_cfm(tmp_i_cfm, tmp_conj_cfm)
               DO icol_local = 1, SIZE(tmp_conj_cfm%local_data, 2)
                  DO irow_local = 1, SIZE(tmp_conj_cfm%local_data, 1)
                     tmp_conj_cfm%local_data(irow_local, icol_local) = &
                        CONJG(tmp_conj_cfm%local_data(irow_local, icol_local))
                  END DO
               END DO
               CALL cp_cfm_trace(tmp_conj_cfm, target_diff_cfm, ztrace)
               b(i - 1) = b(i - 1) + weight*REAL(ztrace, KIND=dp)

               DO j = 2, i
                  state => wfi_get_snapshot(wf_history, wf_index=j)
                  CALL cp_cfm_to_cfm(state%overlap_cfm_kp(ikp), tmp_j_cfm)
                  CALL cp_cfm_scale_and_add(z_one, tmp_j_cfm, CMPLX(-1.0_dp, 0.0_dp, KIND=dp), &
                                            ref_state%overlap_cfm_kp(ikp))
                  CALL cp_cfm_trace(tmp_conj_cfm, tmp_j_cfm, ztrace)
                  A(j - 1, i - 1) = A(j - 1, i - 1) + weight*REAL(ztrace, KIND=dp)
               END DO
            END DO
         END DO

         DO i = 2, nvec
            DO j = 2, i
               A(i - 1, j - 1) = A(j - 1, i - 1)
            END DO
         END DO

         IF (PRESENT(para_env_inter_kp)) THEN
            IF (ASSOCIATED(para_env_inter_kp)) THEN
               CALL para_env_inter_kp%sum(A)
               CALL para_env_inter_kp%sum(b)
            END IF
         END IF

         DO i = 1, nvec - 1
            A(i, i) = A(i, i) + eps**2
         END DO

         CALL dposv('u', nvec - 1, 1, A, nvec - 1, b, nvec - 1, info)
         IF (info /= 0) THEN
            CPABORT("DPOSV failed.")
         END IF

         coeffs(1) = 1.0_dp - SUM(b)
         coeffs(2:nvec) = b(:)

         IF (print_level > low_print_level) THEN
            error = 0.0_dp
            norm_ref = 0.0_dp
            DO ikp = 1, SIZE(current_overlap_kp)
               weight = 1.0_dp
               IF (PRESENT(kpoint_weights)) weight = kpoint_weights(ikp)
               CALL cp_cfm_to_cfm(current_overlap_kp(ikp), tmp_i_cfm)
               DO i = 1, nvec
                  state => wfi_get_snapshot(wf_history, wf_index=i)
                  CALL cp_cfm_scale_and_add(z_one, tmp_i_cfm, CMPLX(-coeffs(i), 0.0_dp, KIND=dp), &
                                            state%overlap_cfm_kp(ikp))
               END DO
               CALL cp_cfm_to_cfm(tmp_i_cfm, tmp_conj_cfm)
               DO icol_local = 1, SIZE(tmp_conj_cfm%local_data, 2)
                  DO irow_local = 1, SIZE(tmp_conj_cfm%local_data, 1)
                     tmp_conj_cfm%local_data(irow_local, icol_local) = &
                        CONJG(tmp_conj_cfm%local_data(irow_local, icol_local))
                  END DO
               END DO
               CALL cp_cfm_trace(tmp_conj_cfm, tmp_i_cfm, ztrace)
               error = error + weight*REAL(ztrace, KIND=dp)
               CALL cp_cfm_to_cfm(ref_state%overlap_cfm_kp(ikp), tmp_conj_cfm)
               DO icol_local = 1, SIZE(tmp_conj_cfm%local_data, 2)
                  DO irow_local = 1, SIZE(tmp_conj_cfm%local_data, 1)
                     tmp_conj_cfm%local_data(irow_local, icol_local) = &
                        CONJG(tmp_conj_cfm%local_data(irow_local, icol_local))
                  END DO
               END DO
               CALL cp_cfm_trace(tmp_conj_cfm, ref_state%overlap_cfm_kp(ikp), ztrace)
               norm_ref = norm_ref + weight*REAL(ztrace, KIND=dp)
            END DO
            IF (PRESENT(para_env_inter_kp)) THEN
               IF (ASSOCIATED(para_env_inter_kp)) THEN
                  CALL para_env_inter_kp%sum(error)
                  CALL para_env_inter_kp%sum(norm_ref)
               END IF
            END IF
            IF (io_unit > 0) THEN
               WRITE (UNIT=io_unit, FMT="(/,T2,A,F20.10)") "GEXT overlap fitting error:", &
                  SQRT(error/MAX(norm_ref, TINY(1.0_dp)))
            END IF
         END IF

         CALL cp_cfm_release(target_diff_cfm)
         CALL cp_cfm_release(tmp_i_cfm)
         CALL cp_cfm_release(tmp_j_cfm)
         CALL cp_cfm_release(tmp_conj_cfm)
         DEALLOCATE (A, b)
         RETURN
      END IF

      ALLOCATE (A(nvec - 1, nvec - 1), b(nvec - 1))

      ! get the reference for the difference fitting
      ref_state => wfi_get_snapshot(wf_history, wf_index=1)

      ! assemble the target difference
      CALL dbcsr_copy(target_diff, current_overlap)
      CALL dbcsr_add(target_diff, ref_state%overlap, 1.0_dp, -1.0_dp)

      ! allocate tmp_k
      CALL dbcsr_copy(tmp_k, current_overlap)

      ! assemble the matrix A and the RHS b
      DO i = 2, nvec
         state => wfi_get_snapshot(wf_history, wf_index=i)
         CALL dbcsr_copy(tmp_i, state%overlap)
         CALL dbcsr_add(tmp_i, ref_state%overlap, 1.0_dp, -1.0_dp)
         CALL dbcsr_multiply("N", "N", 1.0_dp, tmp_i, target_diff, 0.0_dp, tmp_k)
         CALL dbcsr_trace(tmp_k, b(i - 1))

         DO j = 2, i
            state => wfi_get_snapshot(wf_history, wf_index=j)
            CALL dbcsr_copy(tmp_j, state%overlap)
            CALL dbcsr_add(tmp_j, ref_state%overlap, 1.0_dp, -1.0_dp)
            CALL dbcsr_multiply("N", "N", 1.0_dp, tmp_i, tmp_j, 0.0_dp, tmp_k)
            CALL dbcsr_trace(tmp_k, A(j - 1, i - 1))
            A(i - 1, j - 1) = A(j - 1, i - 1)
         END DO
      END DO

      ! add the Tikhonov regularization
      DO i = 1, nvec - 1
         A(i, i) = A(i, i) + eps**2
      END DO

      ! solve the linear system
      CALL dposv('u', nvec - 1, 1, A, nvec - 1, b, nvec - 1, info)
      IF (info /= 0) THEN
         CPABORT("DPOSV failed.")
      END IF

      ! set the coefficient for the reference snapshot
      coeffs(1) = 1.0_dp - SUM(b)
      coeffs(2:nvec) = b(:)

      ! as a consistency check, print how well the current overlap
      ! is approximated by the linear combination of previous overlaps
      IF (print_level > low_print_level) THEN
         CALL dbcsr_copy(tmp_i, current_overlap)
         DO i = 1, nvec
            state => wfi_get_snapshot(wf_history, wf_index=i)
            CALL dbcsr_add(tmp_i, state%overlap, 1.0_dp, -coeffs(i))
         END DO
         error = dbcsr_frobenius_norm(tmp_i)/dbcsr_frobenius_norm(state%overlap)
         IF (io_unit > 0) THEN
            WRITE (UNIT=io_unit, FMT="(/,T2,A,F20.10)") "GEXT overlap fitting error:", error
         END IF
      END IF

      ! free the memory
      CALL dbcsr_release(tmp_i)
      CALL dbcsr_release(tmp_j)
      CALL dbcsr_release(tmp_k)
      CALL dbcsr_release(target_diff)
      DEALLOCATE (A, b)

   END SUBROUTINE diff_fitting

! **************************************************************************************************
!> \brief Gives the coefficients that best approximate the new overlap
!>        as a time reversible linear combination of the previous overlaps in the
!>        wf_history buffer. This is done by solving
!>        argmin_a || S_{n+1} + S_{n+1-nvec}
!>                    - \sum_{i=1}^q a_i (S_{n+1-nvec+i} + S_{n+1-i}) ||^2
!>        with q = nvec/2 if nvec is even, or q = (nvec-1)/2 if odd.
!> \param wf_history wavefunction history buffer, containing the previous overlaps
!> \param current_overlap current overlap in dbcsr format
!> \param coeffs resulting nvec coefficients
!> \param nvec number of previous overlaps
!> \param eps Tikhonov regularization
!> \param io_unit output unit
!> \param print_level print level
!> \param current_overlap_kp ...
!> \param kpoint_weights ...
!> \param para_env_inter_kp ...
!> \par History
!>      04.2026 created [Michele Nottoli]
! **************************************************************************************************
   SUBROUTINE tr_fitting(wf_history, current_overlap, coeffs, nvec, eps, io_unit, print_level, &
                         current_overlap_kp, kpoint_weights, para_env_inter_kp)
      TYPE(qs_wf_history_type), POINTER                  :: wf_history
      TYPE(dbcsr_type), INTENT(IN)                       :: current_overlap
      INTEGER, INTENT(IN)                                :: nvec
      REAL(KIND=dp), INTENT(OUT)                         :: coeffs(nvec)
      REAL(KIND=dp), INTENT(IN)                          :: eps
      INTEGER, INTENT(IN)                                :: io_unit, print_level
      TYPE(cp_cfm_type), DIMENSION(:), INTENT(IN), &
         OPTIONAL                                        :: current_overlap_kp
      REAL(KIND=dp), DIMENSION(:), INTENT(IN), OPTIONAL  :: kpoint_weights
      TYPE(mp_para_env_type), OPTIONAL, POINTER          :: para_env_inter_kp

      COMPLEX(KIND=dp)                                   :: ztrace
      INTEGER                                            :: i, icol_local, ikp, info, irow_local, j, &
                                                            ntr
      REAL(KIND=dp)                                      :: error, norm_ref, weight
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: b
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: A
      TYPE(cp_cfm_type)                                  :: target_overlap_cfm, tmp_conj_cfm, &
                                                            tmp_i_cfm, tmp_j_cfm
      TYPE(dbcsr_type)                                   :: target_overlap, tmp_i, tmp_j, tmp_k
      TYPE(qs_wf_snapshot_type), POINTER                 :: ref_state, state

      IF (nvec <= 0) THEN
         CPABORT("Not enough vectors to do the fitting")
      ELSE IF (nvec == 1) THEN
         coeffs(1) = 1.0_dp
         RETURN
      END IF

      IF (MOD(nvec, 2) == 0) THEN
         ntr = nvec/2
      ELSE
         ntr = (nvec - 1)/2
      END IF

      IF (PRESENT(current_overlap_kp)) THEN
         ALLOCATE (A(ntr, ntr), b(ntr))
         A = 0.0_dp
         b = 0.0_dp

         ref_state => wfi_get_snapshot(wf_history, wf_index=nvec)
         CALL cp_cfm_create(target_overlap_cfm, current_overlap_kp(1)%matrix_struct)
         CALL cp_cfm_create(tmp_i_cfm, current_overlap_kp(1)%matrix_struct)
         CALL cp_cfm_create(tmp_j_cfm, current_overlap_kp(1)%matrix_struct)
         CALL cp_cfm_create(tmp_conj_cfm, current_overlap_kp(1)%matrix_struct)

         DO ikp = 1, SIZE(current_overlap_kp)
            weight = 1.0_dp
            IF (PRESENT(kpoint_weights)) weight = kpoint_weights(ikp)

            CALL cp_cfm_to_cfm(current_overlap_kp(ikp), target_overlap_cfm)
            CALL cp_cfm_scale_and_add(z_one, target_overlap_cfm, z_one, ref_state%overlap_cfm_kp(ikp))
            DO i = 1, ntr
               state => wfi_get_snapshot(wf_history, wf_index=i)
               CALL cp_cfm_to_cfm(state%overlap_cfm_kp(ikp), tmp_i_cfm)
               state => wfi_get_snapshot(wf_history, wf_index=nvec - i)
               CALL cp_cfm_scale_and_add(z_one, tmp_i_cfm, z_one, state%overlap_cfm_kp(ikp))

               CALL cp_cfm_to_cfm(tmp_i_cfm, tmp_conj_cfm)
               DO icol_local = 1, SIZE(tmp_conj_cfm%local_data, 2)
                  DO irow_local = 1, SIZE(tmp_conj_cfm%local_data, 1)
                     tmp_conj_cfm%local_data(irow_local, icol_local) = &
                        CONJG(tmp_conj_cfm%local_data(irow_local, icol_local))
                  END DO
               END DO
               CALL cp_cfm_trace(tmp_conj_cfm, target_overlap_cfm, ztrace)
               b(i) = b(i) + weight*REAL(ztrace, KIND=dp)
               DO j = 1, i
                  state => wfi_get_snapshot(wf_history, wf_index=j)
                  CALL cp_cfm_to_cfm(state%overlap_cfm_kp(ikp), tmp_j_cfm)
                  state => wfi_get_snapshot(wf_history, wf_index=nvec - j)
                  CALL cp_cfm_scale_and_add(z_one, tmp_j_cfm, z_one, state%overlap_cfm_kp(ikp))
                  CALL cp_cfm_trace(tmp_conj_cfm, tmp_j_cfm, ztrace)
                  A(j, i) = A(j, i) + weight*REAL(ztrace, KIND=dp)
               END DO
            END DO
         END DO

         DO i = 1, ntr
            DO j = 1, i
               A(i, j) = A(j, i)
            END DO
         END DO

         IF (PRESENT(para_env_inter_kp)) THEN
            IF (ASSOCIATED(para_env_inter_kp)) THEN
               CALL para_env_inter_kp%sum(A)
               CALL para_env_inter_kp%sum(b)
            END IF
         END IF

         DO i = 1, ntr
            A(i, i) = A(i, i) + eps**2
         END DO

         CALL dposv('u', ntr, 1, A, ntr, b, ntr, info)
         IF (info /= 0) THEN
            CPABORT("DPOSV failed.")
         END IF

         coeffs = 0.0_dp
         coeffs(nvec) = -1.0_dp
         DO i = 1, ntr
            coeffs(i) = coeffs(i) + b(i)
            coeffs(nvec - i) = coeffs(nvec - i) + b(i)
         END DO

         IF (print_level > low_print_level) THEN
            error = 0.0_dp
            norm_ref = 0.0_dp
            DO ikp = 1, SIZE(current_overlap_kp)
               weight = 1.0_dp
               IF (PRESENT(kpoint_weights)) weight = kpoint_weights(ikp)
               CALL cp_cfm_to_cfm(current_overlap_kp(ikp), tmp_i_cfm)
               DO i = 1, nvec
                  state => wfi_get_snapshot(wf_history, wf_index=i)
                  CALL cp_cfm_scale_and_add(z_one, tmp_i_cfm, CMPLX(-coeffs(i), 0.0_dp, KIND=dp), &
                                            state%overlap_cfm_kp(ikp))
               END DO
               CALL cp_cfm_to_cfm(tmp_i_cfm, tmp_conj_cfm)
               DO icol_local = 1, SIZE(tmp_conj_cfm%local_data, 2)
                  DO irow_local = 1, SIZE(tmp_conj_cfm%local_data, 1)
                     tmp_conj_cfm%local_data(irow_local, icol_local) = &
                        CONJG(tmp_conj_cfm%local_data(irow_local, icol_local))
                  END DO
               END DO
               CALL cp_cfm_trace(tmp_conj_cfm, tmp_i_cfm, ztrace)
               error = error + weight*REAL(ztrace, KIND=dp)
               CALL cp_cfm_to_cfm(ref_state%overlap_cfm_kp(ikp), tmp_conj_cfm)
               DO icol_local = 1, SIZE(tmp_conj_cfm%local_data, 2)
                  DO irow_local = 1, SIZE(tmp_conj_cfm%local_data, 1)
                     tmp_conj_cfm%local_data(irow_local, icol_local) = &
                        CONJG(tmp_conj_cfm%local_data(irow_local, icol_local))
                  END DO
               END DO
               CALL cp_cfm_trace(tmp_conj_cfm, ref_state%overlap_cfm_kp(ikp), ztrace)
               norm_ref = norm_ref + weight*REAL(ztrace, KIND=dp)
            END DO
            IF (PRESENT(para_env_inter_kp)) THEN
               IF (ASSOCIATED(para_env_inter_kp)) THEN
                  CALL para_env_inter_kp%sum(error)
                  CALL para_env_inter_kp%sum(norm_ref)
               END IF
            END IF
            IF (io_unit > 0) THEN
               WRITE (UNIT=io_unit, FMT="(/,T2,A,F20.10)") "GEXT overlap fitting error:", &
                  SQRT(error/MAX(norm_ref, TINY(1.0_dp)))
            END IF
         END IF

         CALL cp_cfm_release(target_overlap_cfm)
         CALL cp_cfm_release(tmp_i_cfm)
         CALL cp_cfm_release(tmp_j_cfm)
         CALL cp_cfm_release(tmp_conj_cfm)
         DEALLOCATE (A, b)
         RETURN
      END IF

      ALLOCATE (A(ntr, ntr), b(ntr))

      ! get the reference for the difference fitting
      ref_state => wfi_get_snapshot(wf_history, wf_index=nvec)

      ! assemble the target sum
      CALL dbcsr_copy(target_overlap, current_overlap)
      CALL dbcsr_add(target_overlap, ref_state%overlap, 1.0_dp, 1.0_dp)

      ! allocate tmp_k
      CALL dbcsr_copy(tmp_k, current_overlap)

      ! assemble the matrix A and the RHS b
      DO i = 1, ntr
         state => wfi_get_snapshot(wf_history, wf_index=i)
         CALL dbcsr_copy(tmp_i, state%overlap)
         state => wfi_get_snapshot(wf_history, wf_index=nvec - i)
         CALL dbcsr_add(tmp_i, state%overlap, 1.0_dp, 1.0_dp)

         CALL dbcsr_multiply("N", "N", 1.0_dp, tmp_i, target_overlap, &
                             0.0_dp, tmp_k)
         CALL dbcsr_trace(tmp_k, b(i))
         DO j = 1, i
            state => wfi_get_snapshot(wf_history, wf_index=j)
            CALL dbcsr_copy(tmp_j, state%overlap)
            state => wfi_get_snapshot(wf_history, wf_index=nvec - j)
            CALL dbcsr_add(tmp_j, state%overlap, 1.0_dp, 1.0_dp)
            CALL dbcsr_multiply("N", "N", 1.0_dp, tmp_i, tmp_j, 0.0_dp, tmp_k)
            CALL dbcsr_trace(tmp_k, A(j, i))
            A(i, j) = A(j, i)
         END DO
      END DO

      ! add the Tikhonov regularization
      DO i = 1, ntr
         A(i, i) = A(i, i) + eps**2
      END DO

      ! solve the linear system
      CALL dposv('u', ntr, 1, A, ntr, b, ntr, info)
      IF (info /= 0) THEN
         CPABORT("DPOSV failed.")
      END IF

      ! reorder the coefficients
      coeffs = 0.0_dp
      coeffs(nvec) = -1.0_dp
      DO i = 1, ntr
         coeffs(i) = coeffs(i) + b(i)
         coeffs(nvec - i) = coeffs(nvec - i) + b(i)
      END DO

      ! as a consistency check, print how well the current overlap
      ! is approximated by the linear combination of previous overlaps
      IF (print_level > low_print_level) THEN
         CALL dbcsr_copy(tmp_i, current_overlap)
         DO i = 1, nvec
            state => wfi_get_snapshot(wf_history, wf_index=i)
            CALL dbcsr_add(tmp_i, state%overlap, 1.0_dp, -coeffs(i))
         END DO
         error = dbcsr_frobenius_norm(tmp_i)/dbcsr_frobenius_norm(state%overlap)
         IF (io_unit > 0) THEN
            WRITE (UNIT=io_unit, FMT="(/,T2,A,F20.10)") "GEXT overlap fitting error:", error
         END IF
      END IF

      ! free the memory
      CALL dbcsr_release(tmp_i)
      CALL dbcsr_release(tmp_j)
      CALL dbcsr_release(tmp_k)
      CALL dbcsr_release(target_overlap)
      DEALLOCATE (A, b)

   END SUBROUTINE tr_fitting

! **************************************************************************************************
!> \brief Saves scalar and occupation metadata from mo_set into a wavefunction snapshot.
!> \param mo_set ...
!> \param state ...
! **************************************************************************************************
   SUBROUTINE wfs_save_mo_state(mo_set, state)
      TYPE(mo_set_type), INTENT(IN)                      :: mo_set
      TYPE(qs_wf_mo_state_type), INTENT(INOUT)           :: state

      INTEGER                                            :: nmo
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eigenvalues, occupation_numbers

      NULLIFY (eigenvalues, occupation_numbers)
      CALL get_mo_set(mo_set, nmo=nmo, eigenvalues=eigenvalues, &
                      occupation_numbers=occupation_numbers, homo=state%homo, &
                      lfomo=state%lfomo, uniform_occupation=state%uniform_occupation, &
                      kTS=state%kTS, mu=state%mu)
      CPASSERT(ASSOCIATED(eigenvalues))
      CPASSERT(ASSOCIATED(occupation_numbers))
      IF (ALLOCATED(state%eigenvalues)) DEALLOCATE (state%eigenvalues)
      ALLOCATE (state%eigenvalues(nmo))
      IF (ALLOCATED(state%occupation_numbers)) DEALLOCATE (state%occupation_numbers)
      ALLOCATE (state%occupation_numbers(nmo))
      state%eigenvalues(1:nmo) = eigenvalues(1:nmo)
      state%occupation_numbers(1:nmo) = occupation_numbers(1:nmo)

   END SUBROUTINE wfs_save_mo_state

! **************************************************************************************************
!> \brief Restores scalar and occupation metadata from a wavefunction snapshot into mo_set.
!> \param state ...
!> \param mo_set ...
! **************************************************************************************************
   SUBROUTINE wfs_restore_mo_state(state, mo_set)
      TYPE(qs_wf_mo_state_type), INTENT(IN)              :: state
      TYPE(mo_set_type), INTENT(INOUT)                   :: mo_set

      INTEGER                                            :: nmo
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eigenvalues, occupation_numbers

      NULLIFY (eigenvalues, occupation_numbers)
      CALL get_mo_set(mo_set, nmo=nmo, eigenvalues=eigenvalues, &
                      occupation_numbers=occupation_numbers)
      CPASSERT(ASSOCIATED(eigenvalues))
      CPASSERT(ASSOCIATED(occupation_numbers))
      CPASSERT(ALLOCATED(state%eigenvalues))
      CPASSERT(ALLOCATED(state%occupation_numbers))
      CPASSERT(SIZE(state%eigenvalues) == nmo)
      CPASSERT(SIZE(state%occupation_numbers) == nmo)
      eigenvalues(1:nmo) = state%eigenvalues(1:nmo)
      occupation_numbers(1:nmo) = state%occupation_numbers(1:nmo)
      CALL set_mo_set(mo_set, homo=state%homo, lfomo=state%lfomo, &
                      uniform_occupation=state%uniform_occupation, kTS=state%kTS, mu=state%mu)

   END SUBROUTINE wfs_restore_mo_state

END MODULE qs_wf_history_methods
