!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Analytical band velocities and effective mass tensors for periodic LCAO
!>        calculations from k-derivatives of the converged real-space Hamiltonian and
!>        overlap matrices, evaluated with zero all-rank real-space matrix replication via
!>        distributed rskp_transform, band-structure eigenpairs, and streaming parallel_gemm.
! **************************************************************************************************
MODULE qs_effective_mass
   USE admm_types,                      ONLY: admm_type
   USE bibliography,                    ONLY: LuttingerKohn1955
   USE cell_types,                      ONLY: cell_type
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_cfm_basic_linalg,             ONLY: cp_cfm_column_scale,&
                                              cp_cfm_scale_and_add_fm,&
                                              cp_cfm_transpose
   USE cp_cfm_types,                    ONLY: cp_cfm_copy_general,&
                                              cp_cfm_create,&
                                              cp_cfm_get_info,&
                                              cp_cfm_release,&
                                              cp_cfm_to_cfm,&
                                              cp_cfm_type,&
                                              cp_fm_to_cfm
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_create,&
                                              dbcsr_p_type,&
                                              dbcsr_release,&
                                              dbcsr_set,&
                                              dbcsr_type,&
                                              dbcsr_type_antisymmetric,&
                                              dbcsr_type_no_symmetry,&
                                              dbcsr_type_symmetric
   USE cp_dbcsr_cp2k_link,              ONLY: cp_dbcsr_alloc_block_from_nbl
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm,&
                                              dbcsr_fm_copy_plan_type
   USE cp_fm_diag,                      ONLY: set_removed_eigval_to
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_release,&
                                              cp_fm_type
   USE cp_log_handling,                 ONLY: cp_logger_get_default_io_unit
   USE effective_mass_methods,          ONLY: carrier_tol,&
                                              degenerate_range,&
                                              kato_rellich_reduce,&
                                              principal_masses
   USE input_constants,                 ONLY: cholesky_off,&
                                              do_admm_purify_none,&
                                              do_method_dftb,&
                                              do_method_gapw,&
                                              do_method_gapw_xc,&
                                              do_method_gpw,&
                                              do_method_xtb,&
                                              plus_u_tensorial
   USE input_section_types,             ONLY: section_vals_get,&
                                              section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: default_string_length,&
                                              dp
   USE kpoint_transform,                ONLY: rskp_transform
   USE kpoint_types,                    ONLY: get_kpoint_info,&
                                              kpoint_env_type,&
                                              kpoint_type
   USE mathconstants,                   ONLY: gaussi,&
                                              sqrt3,&
                                              sqrthalf,&
                                              twopi,&
                                              z_one,&
                                              z_zero
   USE message_passing,                 ONLY: mp_para_env_type
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE physcon,                         ONLY: a_fine,&
                                              c_light,&
                                              evolt
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_mo_types,                     ONLY: get_mo_set,&
                                              mo_set_type
   USE qs_neighbor_list_types,          ONLY: get_neighbor_list_set_p
   USE qs_scf_types,                    ONLY: qs_scf_env_type
   USE reference_manager,               ONLY: cite_reference
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'qs_effective_mass'

   !> Seven canonical Cartesian unit directions for Luttinger-Kohn subspace analysis.
   REAL(dp), PARAMETER, PRIVATE :: invr3 = 1.0_dp/sqrt3
   REAL(dp), PARAMETER, PRIVATE :: lk_dirs(3, 7) = RESHAPE([ &
                                                           1.0_dp, 0.0_dp, 0.0_dp, &
                                                           0.0_dp, 1.0_dp, 0.0_dp, &
                                                           0.0_dp, 0.0_dp, 1.0_dp, &
                                                           sqrthalf, sqrthalf, 0.0_dp, &
                                                           sqrthalf, 0.0_dp, sqrthalf, &
                                                           0.0_dp, sqrthalf, sqrthalf, &
                                                           invr3, invr3, invr3], [3, 7])

   !> Velocity magnitude (a.u.) below which degenerate states count as stationary for directional masses.
   REAL(dp), PARAMETER, PRIVATE :: stationary_vel_tol = 1.0E-7_dp

   !> Threshold separating genuine eigenvalues from canonical-orthogonalization placeholders.
   REAL(dp), PARAMETER, PRIVATE :: removed_eigval_cutoff = set_removed_eigval_to*(1.0_dp - 1.0E-6_dp)

   !> Fixed carrier-type labels of the principal_masses classification constants.
   CHARACTER(LEN=13), PARAMETER, PRIVATE :: carrier_labels(0:3) = &
                                            [CHARACTER(LEN=13) :: 'flat', 'electron-like', 'hole-like', 'saddle point']

   !> Persistent world-distributed workspace and shared handles for one effective-mass call.
   TYPE, PRIVATE :: emass_work_type
      INTEGER                                            :: iw = 0
      INTEGER                                            :: nao = 0
      INTEGER                                            :: nlowdin = 0
      LOGICAL                                            :: has_lowdin = .FALSE.
      REAL(dp)                                           :: eps_degeneracy = 0.0_dp
      REAL(dp), ALLOCATABLE                              :: evals(:)
      REAL(dp), ALLOCATABLE                              :: lowdin_sigma(:)
      TYPE(cell_type), POINTER                           :: cell => NULL()
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env => NULL()
      TYPE(cp_cfm_type)                                  :: cfm_frame
      TYPE(cp_cfm_type)                                  :: cfm_h
      TYPE(cp_cfm_type)                                  :: cfm_s
      TYPE(cp_cfm_type)                                  :: cfm_u
      TYPE(cp_cfm_type)                                  :: cfm_work
      TYPE(cp_cfm_type)                                  :: lowdin_b0
      TYPE(cp_cfm_type)                                  :: lowdin_up
      TYPE(cp_cfm_type)                                  :: lowdin_w0
      TYPE(cp_fm_struct_type), POINTER                   :: struct_nm => NULL()
      TYPE(cp_fm_struct_type), POINTER                   :: struct_nn => NULL()
      TYPE(cp_fm_type)                                   :: fm_work
      TYPE(dbcsr_fm_copy_plan_type)                      :: plan_im
      TYPE(dbcsr_fm_copy_plan_type)                      :: plan_re
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_ks => NULL()
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s => NULL()
      TYPE(dbcsr_type)                                   :: cmatrix
      TYPE(dbcsr_type)                                   :: rmatrix
      TYPE(kpoint_type), POINTER                         :: kpoints => NULL()
      TYPE(mp_para_env_type), POINTER                    :: para_env => NULL()
      TYPE(qs_scf_env_type), POINTER                     :: scf_env => NULL()
   END TYPE emass_work_type

   PUBLIC :: calculate_effective_mass, check_effective_mass_preconditions

CONTAINS

! **************************************************************************************************
!> \brief Fail fast on operators whose post-SCF k-space Hamiltonian is incomplete or unsupported
!>        when EFFECTIVE_MASS is active.
!> \param qs_env Quickstep environment
! **************************************************************************************************
   SUBROUTINE check_effective_mass_preconditions(qs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env

      INTEGER                                            :: b_hi, b_lo, ispin, n_occ, nao, &
                                                            nelectron, nhomo, nlumo, nspin, nval
      INTEGER, DIMENSION(:), POINTER                     :: band_indices
      LOGICAL                                            :: do_hfx, do_kpoints, explicit
      REAL(dp)                                           :: eps_degeneracy, maxocc
      TYPE(admm_type), POINTER                           :: admm_env
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_ks_im
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(section_vals_type), POINTER                   :: em_input, hfx_section, input_section

      NULLIFY (admm_env, band_indices, dft_control, matrix_ks_im, mos, em_input, hfx_section, &
               input_section)
      CALL get_qs_env(qs_env, input=input_section, do_kpoints=do_kpoints, dft_control=dft_control, &
                      admm_env=admm_env, matrix_ks_im_kp=matrix_ks_im, mos=mos)
      em_input => section_vals_get_subs_vals(input_section, "DFT%PRINT%BAND_STRUCTURE%EFFECTIVE_MASS")
      CALL section_vals_get(em_input, explicit=explicit)
      IF (.NOT. explicit) RETURN

      IF (dft_control%roks .OR. dft_control%low_spin_roks) THEN
         CPABORT('EFFECTIVE_MASS does not support ROKS.')
      END IF
      IF (ASSOCIATED(matrix_ks_im)) THEN
         CPABORT('EFFECTIVE_MASS does not support complex KS matrices.')
      END IF
      IF (dft_control%dft_plus_u .AND. dft_control%plus_u_method_id == plus_u_tensorial) THEN
         CPABORT('EFFECTIVE_MASS does not support PLUS_U_METHOD TENSORIAL.')
      END IF
      IF (dft_control%do_admm) THEN
         IF (.NOT. dft_control%do_admm_dm .AND. &
             admm_env%purification_method /= do_admm_purify_none) THEN
            CPABORT('EFFECTIVE_MASS requires ADMM purification NONE/NONE_DM.')
         END IF
      END IF

      IF (.NOT. do_kpoints) THEN
         SELECT CASE (dft_control%qs_control%method_id)
         CASE (do_method_gpw, do_method_gapw, do_method_gapw_xc)
         CASE DEFAULT
            CPABORT('Gamma-point EFFECTIVE_MASS supports GPW/GAPW/GAPW_XC only.')
         END SELECT
         do_hfx = .FALSE.
         hfx_section => section_vals_get_subs_vals(input_section, "DFT%XC%HF")
         CALL section_vals_get(hfx_section, explicit=do_hfx)
         IF (do_hfx) THEN
            CPABORT('Gamma-point EFFECTIVE_MASS rejects HFX; use KPOINTS.')
         END IF
         IF (dft_control%do_admm) THEN
            CPABORT('Gamma-point EFFECTIVE_MASS rejects ADMM; use KPOINTS.')
         END IF
         IF (dft_control%dft_plus_u) THEN
            CPABORT('Gamma-point EFFECTIVE_MASS rejects DFT+U; use KPOINTS.')
         END IF
      ELSE
         SELECT CASE (dft_control%qs_control%method_id)
         CASE (do_method_gpw, do_method_gapw, do_method_gapw_xc, do_method_dftb, do_method_xtb)
         CASE DEFAULT
            CPABORT('EFFECTIVE_MASS supports GPW/GAPW/GAPW_XC/DFTB/xTB only.')
         END SELECT
      END IF

      CALL section_vals_val_get(em_input, "EPS_DEGENERACY", r_val=eps_degeneracy)
      IF (eps_degeneracy <= 0.0_dp) THEN
         CPABORT('EPS_DEGENERACY must be positive')
      END IF
      CALL get_mo_set(mo_set=mos(1), nao=nao)
      CALL section_vals_val_get(em_input, "BAND_INDICES", n_rep_val=nval)
      IF (nval > 0) THEN
         CALL section_vals_val_get(em_input, "BAND_INDICES", i_vals=band_indices)
         IF (SIZE(band_indices) < 1) THEN
            CPABORT('BAND_INDICES must not be empty')
         END IF
         IF (ANY(band_indices < 1) .OR. ANY(band_indices > nao)) THEN
            CPABORT('BAND_INDICES entry outside the AO spectrum')
         END IF
      ELSE
         CALL section_vals_val_get(em_input, "NHOMO", i_val=nhomo)
         CALL section_vals_val_get(em_input, "NLUMO", i_val=nlumo)
         IF (nhomo < 0 .OR. nlumo < 0 .OR. nhomo + nlumo < 1) THEN
            CPABORT('NHOMO and NLUMO must be non-negative with NHOMO + NLUMO >= 1')
         END IF
         nspin = dft_control%nspins
         DO ispin = 1, nspin
            CALL get_mo_set(mo_set=mos(ispin), nelectron=nelectron, maxocc=maxocc)
            n_occ = NINT(REAL(nelectron, dp)/maxocc)
            b_lo = MAX(1, n_occ - nhomo + 1)
            b_hi = MIN(nao, n_occ + nlumo)
            IF (b_lo > b_hi) THEN
               CPABORT('Requested NHOMO/NLUMO window contains no bands; use BAND_INDICES')
            END IF
         END DO
      END IF
   END SUBROUTINE check_effective_mass_preconditions

! **************************************************************************************************
!> \brief Driver of the &BAND_STRUCTURE&EFFECTIVE_MASS print section: consume pre-diagonalized
!>        band-structure eigenpairs (and cached Lowdin data) on each special k-point batch and
!>        evaluate band velocities and effective masses via world-distributed Bloch derivatives.
!> \param qs_env Converged k-point shaped Quickstep environment
!> \param kpoint Batch k-point environment from calculate_kp_orbitals with full AO spectrum
!> \param spname Labels of the special points in kpoint
!> \param first_batch True for the first batch of special points
! **************************************************************************************************
   SUBROUTINE calculate_effective_mass(qs_env, kpoint, spname, first_batch)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoint
      CHARACTER(LEN=*), INTENT(IN)                       :: spname(:)
      LOGICAL, INTENT(IN)                                :: first_batch

      CHARACTER(LEN=*), PARAMETER :: routineN = 'calculate_effective_mass'

      CHARACTER(LEN=default_string_length)               :: label
      INTEGER                                            :: b_hi, b_lo, handle, ib, ik, ir, ispin, &
                                                            iw, n_occ(2), nao, nc, nelectron, &
                                                            nhomo, nkp, nlumo, nspin, nval
      INTEGER, DIMENSION(2)                              :: kp_range
      INTEGER, DIMENSION(:), POINTER                     :: band_indices
      LOGICAL                                            :: is_kp_leader, my_kpgrp
      REAL(dp)                                           :: eps_degeneracy, maxocc
      REAL(dp), DIMENSION(:), POINTER                    :: eigenvalues
      REAL(dp), DIMENSION(:, :), POINTER                 :: xkp
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_cfm_type)                                  :: cfm_dummy
      TYPE(cp_cfm_type), POINTER                         :: cmo_coeff
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_ks
      TYPE(emass_work_type)                              :: work
      TYPE(kpoint_env_type), POINTER                     :: kp
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(section_vals_type), POINTER                   :: em_input, input_section

      CALL timeset(routineN, handle)

      NULLIFY (band_indices, cell, cmo_coeff, eigenvalues, kp, matrix_ks, mos, xkp, em_input, &
               input_section)
      CALL get_qs_env(qs_env, cell=cell, input=input_section, &
                      matrix_ks_kp=matrix_ks, mos=mos)
      em_input => section_vals_get_subs_vals(input_section, "DFT%PRINT%BAND_STRUCTURE%EFFECTIVE_MASS")
      CALL section_vals_val_get(em_input, "EPS_DEGENERACY", r_val=eps_degeneracy)
      CALL section_vals_val_get(em_input, "NHOMO", i_val=nhomo)
      CALL section_vals_val_get(em_input, "NLUMO", i_val=nlumo)
      CALL section_vals_val_get(em_input, "BAND_INDICES", n_rep_val=nval)
      IF (nval > 0) CALL section_vals_val_get(em_input, "BAND_INDICES", i_vals=band_indices)

      nspin = SIZE(matrix_ks, 1)
      CALL get_mo_set(mo_set=mos(1), nao=nao, nelectron=nelectron, maxocc=maxocc)
      n_occ(1) = NINT(REAL(nelectron, dp)/maxocc)
      IF (nspin == 2) THEN
         CALL get_mo_set(mo_set=mos(2), nelectron=nelectron, maxocc=maxocc)
         n_occ(2) = NINT(REAL(nelectron, dp)/maxocc)
      END IF

      CALL get_kpoint_info(kpoint, nkp=nkp, kp_range=kp_range, xkp=xkp)
      CPASSERT(nkp >= 1 .AND. SIZE(spname) == nkp)

      iw = cp_logger_get_default_io_unit()
      IF (first_batch) THEN
         CALL cite_reference(LuttingerKohn1955)
         IF (iw > 0) THEN
            WRITE (iw, '(T2,A)') ' '
            WRITE (iw, '(T2,A)') REPEAT('-', 79)
            WRITE (iw, '(T2,A)') ' EFFECTIVE MASS CALCULATION'
            WRITE (iw, '(T2,A)') ' Analytical k-derivatives in the full overlap metric,'// &
               ' hbar = m_e = 1 (Luttinger-Kohn k.p)'
            WRITE (iw, '(T2,A,ES12.6,A)') ' Convention: m* > 0 electron, m* < 0 hole | 1 a.u. vel = ', &
               a_fine*c_light, ' m/s'
            WRITE (iw, '(T2,A)') REPEAT('-', 79)
            IF (cell%input_cell_canonicalized) THEN
               WRITE (iw, '(T2,A)') 'EFFECTIVE_MASS| Note: Cartesian k, velocities, and tensors'// &
                  ' are in CP2K canonical cell frame.'
            END IF
         END IF
      END IF

      CALL emass_work_create(work, qs_env, nao, eps_degeneracy, iw)

      DO ik = 1, nkp
         my_kpgrp = (ik >= kp_range(1) .AND. ik <= kp_range(2))
         is_kp_leader = my_kpgrp .AND. kpoint%para_env_kp%is_source()
         IF (my_kpgrp) kp => kpoint%kp_env(ik - kp_range(1) + 1)%kpoint_env

         label = spname(ik)
         IF (TRIM(label) == "not specified") label = "Special"

         IF (work%has_lowdin) THEN
            IF (my_kpgrp) THEN
               CALL cp_cfm_copy_general(kp%lowdin_evec, work%cfm_u, work%para_env)
               CALL cp_cfm_copy_general(kp%hubbard_cb, work%lowdin_b0, work%para_env)
            ELSE
               CALL cp_cfm_copy_general(cfm_dummy, work%cfm_u, work%para_env)
               CALL cp_cfm_copy_general(cfm_dummy, work%lowdin_b0, work%para_env)
            END IF
            IF (is_kp_leader) THEN
               work%lowdin_sigma(1:nao) = kp%lowdin_sqrt(1:nao)
            ELSE
               work%lowdin_sigma(1:nao) = 0.0_dp
            END IF
            CALL work%para_env%sum(work%lowdin_sigma)
            CALL cp_cfm_transpose(work%cfm_u, 'C', work%cfm_work)
            DO ir = 1, work%nlowdin
               CALL cp_cfm_to_cfm(work%cfm_work, work%lowdin_up, ncol=1, &
                                  source_start=work%kpoints%lowdin_orbitals(ir), target_start=ir)
            END DO
         END IF

         DO ispin = 1, nspin
            IF (my_kpgrp) THEN
               CALL get_mo_set(kp%mos(ispin), cmo_coeff=cmo_coeff, eigenvalues=eigenvalues)
               CPASSERT(SIZE(eigenvalues) == nao)
               CALL cp_cfm_copy_general(cmo_coeff, work%cfm_frame, work%para_env)
            ELSE
               CALL cp_cfm_copy_general(cfm_dummy, work%cfm_frame, work%para_env)
            END IF
            IF (is_kp_leader) THEN
               work%evals(1:nao) = eigenvalues(1:nao)
            ELSE
               work%evals(1:nao) = 0.0_dp
            END IF
            CALL work%para_env%sum(work%evals)

            IF (work%scf_env%cholesky_method == cholesky_off) THEN
               nc = COUNT(work%evals(1:nao) < removed_eigval_cutoff)
            ELSE
               nc = nao
            END IF
            IF (work%has_lowdin) THEN
               CALL cp_cfm_column_scale(work%lowdin_w0, &
                                        CMPLX(work%kpoints%hubbard_v(1:work%nlowdin, ispin), 0.0_dp, KIND=dp), &
                                        source=work%lowdin_b0)
            END IF

            IF (ASSOCIATED(band_indices)) THEN
               IF (ANY(band_indices > nc)) THEN
                  CPABORT('BAND_INDICES entry exceeds retained basis states')
               END IF
               CALL report_bands(work, xkp(1:3, ik), ispin, nc, band_indices, label)
            ELSE
               b_lo = MAX(1, n_occ(ispin) - nhomo + 1)
               b_hi = MIN(nc, n_occ(ispin) + nlumo)
               IF (b_lo > b_hi) THEN
                  CPABORT('Requested NHOMO/NLUMO window exceeds retained basis states')
               END IF
               CALL report_bands(work, xkp(1:3, ik), ispin, nc, [(ib, ib=b_lo, b_hi)], label)
            END IF
         END DO
      END DO

      IF (iw > 0) THEN
         WRITE (iw, '(T2,A)') ' '
      END IF

      CALL emass_work_release(work)

      CALL timestop(handle)
   END SUBROUTINE calculate_effective_mass

! **************************************************************************************************
!> \brief Allocate persistent world-distributed matrices and DBCSR workspace once per call.
!> \param work Effective-mass workspace to allocate and initialize
!> \param qs_env Converged k-point shaped Quickstep environment
!> \param nao Number of spherical Gaussian basis functions
!> \param eps_degeneracy Degeneracy energy threshold (Ha)
!> \param iw Output unit (> 0 on the ionode)
! **************************************************************************************************
   SUBROUTINE emass_work_create(work, qs_env, nao, eps_degeneracy, iw)
      TYPE(emass_work_type), INTENT(OUT)                 :: work
      TYPE(qs_environment_type), POINTER                 :: qs_env
      INTEGER, INTENT(IN)                                :: nao
      REAL(dp), INTENT(IN)                               :: eps_degeneracy
      INTEGER, INTENT(IN)                                :: iw

      LOGICAL                                            :: do_symmetric

      work%iw = iw
      work%nao = nao
      work%eps_degeneracy = eps_degeneracy

      CALL get_qs_env(qs_env, cell=work%cell, para_env=work%para_env, &
                      blacs_env=work%blacs_env, matrix_ks_kp=work%matrix_ks, &
                      matrix_s_kp=work%matrix_s, kpoints=work%kpoints, &
                      scf_env=work%scf_env)

      CALL cp_fm_struct_create(work%struct_nn, para_env=work%para_env, context=work%blacs_env, &
                               nrow_global=nao, ncol_global=nao)
      CALL cp_fm_create(work%fm_work, work%struct_nn)
      CALL cp_cfm_create(work%cfm_h, work%struct_nn)
      CALL cp_cfm_create(work%cfm_s, work%struct_nn)
      CALL cp_cfm_create(work%cfm_frame, work%struct_nn)

      work%has_lowdin = .FALSE.
      work%nlowdin = 0
      IF (ASSOCIATED(work%kpoints)) THEN
         IF (ALLOCATED(work%kpoints%hubbard_v) .AND. ALLOCATED(work%kpoints%lowdin_orbitals)) THEN
            IF (SIZE(work%kpoints%lowdin_orbitals) > 0) THEN
               work%has_lowdin = ANY(work%kpoints%hubbard_v /= 0.0_dp)
            END IF
         END IF
      END IF
      IF (work%has_lowdin) THEN
         work%nlowdin = SIZE(work%kpoints%lowdin_orbitals)
         ALLOCATE (work%lowdin_sigma(nao))
         ! Match struct_nn block sizes (force_block) for ScaLAPACK pzgemm compatibility.
         CALL cp_fm_struct_create(work%struct_nm, para_env=work%para_env, context=work%blacs_env, &
                                  nrow_global=nao, ncol_global=work%nlowdin, &
                                  nrow_block=work%struct_nn%nrow_block, &
                                  ncol_block=work%struct_nn%ncol_block, &
                                  square_blocks=.TRUE., force_block=.TRUE.)
         CALL cp_cfm_create(work%cfm_u, work%struct_nn)
         CALL cp_cfm_create(work%cfm_work, work%struct_nn)
         CALL cp_cfm_create(work%lowdin_b0, work%struct_nm)
         CALL cp_cfm_create(work%lowdin_up, work%struct_nm)
         CALL cp_cfm_create(work%lowdin_w0, work%struct_nm)
      END IF

      CALL get_neighbor_list_set_p(neighbor_list_sets=work%kpoints%sab_nl, symmetric=do_symmetric)
      CALL dbcsr_create(work%rmatrix, template=work%matrix_s(1, 1)%matrix, &
                        matrix_type=MERGE(dbcsr_type_symmetric, dbcsr_type_no_symmetry, do_symmetric))
      CALL dbcsr_create(work%cmatrix, template=work%matrix_s(1, 1)%matrix, &
                        matrix_type=MERGE(dbcsr_type_antisymmetric, dbcsr_type_no_symmetry, do_symmetric))
      CALL cp_dbcsr_alloc_block_from_nbl(work%rmatrix, work%kpoints%sab_nl)
      CALL cp_dbcsr_alloc_block_from_nbl(work%cmatrix, work%kpoints%sab_nl)

      ALLOCATE (work%evals(nao))
   END SUBROUTINE emass_work_create

! **************************************************************************************************
!> \brief Release persistent world-distributed matrices, copy plans, and spectrum scratch.
!> \param work Effective-mass workspace to release
! **************************************************************************************************
   SUBROUTINE emass_work_release(work)
      TYPE(emass_work_type), INTENT(INOUT)               :: work

      ! Reset copy plans before releasing the target FM and its structure.
      work%plan_re = dbcsr_fm_copy_plan_type()
      work%plan_im = dbcsr_fm_copy_plan_type()
      CALL cp_fm_release(work%fm_work)
      CALL cp_cfm_release(work%cfm_h)
      CALL cp_cfm_release(work%cfm_s)
      CALL cp_cfm_release(work%cfm_frame)
      IF (work%has_lowdin) THEN
         CALL cp_cfm_release(work%cfm_u)
         CALL cp_cfm_release(work%cfm_work)
         CALL cp_cfm_release(work%lowdin_b0)
         CALL cp_cfm_release(work%lowdin_up)
         CALL cp_cfm_release(work%lowdin_w0)
         CALL cp_fm_struct_release(work%struct_nm)
         IF (ALLOCATED(work%lowdin_sigma)) DEALLOCATE (work%lowdin_sigma)
         work%has_lowdin = .FALSE.
         work%nlowdin = 0
      END IF
      CALL cp_fm_struct_release(work%struct_nn)
      CALL dbcsr_release(work%rmatrix)
      CALL dbcsr_release(work%cmatrix)
      IF (ALLOCATED(work%evals)) DEALLOCATE (work%evals)
      NULLIFY (work%cell, work%blacs_env, work%struct_nm, work%struct_nn, &
               work%matrix_ks, work%matrix_s, work%kpoints, work%para_env, &
               work%scf_env)
   END SUBROUTINE emass_work_release

! **************************************************************************************************
!> \brief Bloch Fourier transform (or its k-derivative) of a real-space DBCSR matrix into cfm.
!> \param work Shared effective-mass workspace
!> \param rsmat Real-space DBCSR matrix array
!> \param row_idx Spin/row index into rsmat (1 for overlap)
!> \param kfrac Fractional k-point coordinates
!> \param cfm World-distributed complex output matrix
!> \param deriv1 Optional first Cartesian k-derivative direction (1..3)
!> \param deriv2 Optional second Cartesian k-derivative direction (1..3)
! **************************************************************************************************
   SUBROUTINE transform_to_cfm(work, rsmat, row_idx, kfrac, cfm, deriv1, deriv2)
      TYPE(emass_work_type), INTENT(INOUT)               :: work
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rsmat
      INTEGER, INTENT(IN)                                :: row_idx
      REAL(dp), INTENT(IN)                               :: kfrac(3)
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: cfm
      INTEGER, INTENT(IN), OPTIONAL                      :: deriv1, deriv2

      CALL dbcsr_set(work%rmatrix, 0.0_dp)
      CALL dbcsr_set(work%cmatrix, 0.0_dp)
      CALL rskp_transform(rmatrix=work%rmatrix, cmatrix=work%cmatrix, rsmat=rsmat, &
                          ispin=row_idx, xkp=kfrac, cell_to_index=work%kpoints%cell_to_index, &
                          sab_nl=work%kpoints%sab_nl, hmat=work%cell%hmat, &
                          deriv_direction=deriv1, deriv_direction2=deriv2)
      CALL copy_dbcsr_to_fm(work%rmatrix, work%fm_work, plan=work%plan_re)
      CALL cp_fm_to_cfm(msourcer=work%fm_work, mtarget=cfm)
      CALL copy_dbcsr_to_fm(work%cmatrix, work%fm_work, plan=work%plan_im)
      CALL cp_cfm_scale_and_add_fm(z_one, cfm, gaussi, work%fm_work)
   END SUBROUTINE transform_to_cfm

! **************************************************************************************************
!> \brief Solve Sylvester S^(1/2) Frechet derivative on cfm_tilde, project cfm_b_out = U * F~ * U_p,
!>        and accumulate cfm_b_out * W0^H + W0 * cfm_b_out^H into work%cfm_h.
!> \param work Shared effective-mass workspace
!> \param cfm_tilde Overlap derivative transformed into the overlap eigenbasis (modified in place)
!> \param lowdin_tmp Scratch matrix of shape work%struct_nm
!> \param cfm_b_out Projected Lowdin orbital derivative of shape work%struct_nm
! **************************************************************************************************
   SUBROUTINE lowdin_sylvester_term(work, cfm_tilde, lowdin_tmp, cfm_b_out)
      TYPE(emass_work_type), INTENT(INOUT)               :: work
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: cfm_tilde, lowdin_tmp, cfm_b_out

      INTEGER                                            :: i, j, ncol_s, nrow_s
      INTEGER, DIMENSION(:), POINTER                     :: cidx_s, ridx_s

      CALL cp_cfm_get_info(cfm_tilde, nrow_local=nrow_s, ncol_local=ncol_s, &
                           row_indices=ridx_s, col_indices=cidx_s)
      DO j = 1, ncol_s
         DO i = 1, nrow_s
            cfm_tilde%local_data(i, j) = cfm_tilde%local_data(i, j)/ &
                                         (work%lowdin_sigma(ridx_s(i)) + work%lowdin_sigma(cidx_s(j)))
         END DO
      END DO
      CALL parallel_gemm("N", "N", work%nao, work%nlowdin, work%nao, z_one, &
                         cfm_tilde, work%lowdin_up, z_zero, lowdin_tmp)
      CALL parallel_gemm("N", "N", work%nao, work%nlowdin, work%nao, z_one, &
                         work%cfm_u, lowdin_tmp, z_zero, cfm_b_out)
      CALL parallel_gemm("N", "C", work%nao, work%nao, work%nlowdin, z_one, &
                         cfm_b_out, work%lowdin_w0, z_one, work%cfm_h)
      CALL parallel_gemm("N", "C", work%nao, work%nao, work%nlowdin, z_one, &
                         work%lowdin_w0, cfm_b_out, z_one, work%cfm_h)
   END SUBROUTINE lowdin_sylvester_term

! **************************************************************************************************
!> \brief Unified distributed projection of first-order and effective second-order k.p blocks
!>        for one or more disjoint subspaces [sub_lo(k) .. sub_hi(k)] at the solved frame.
!> \param work Shared effective-mass workspace containing cfm_frame and evals
!> \param kfrac Fractional k-point coordinates matching work%cfm_frame
!> \param ispin Spin channel
!> \param nc Number of retained states in work%cfm_frame
!> \param sub_lo Lower band indices of disjoint subspaces
!> \param sub_hi Upper band indices of disjoint subspaces
!> \param a_sub Projected velocity operators [H^(a) - e0 S^(a)]_DD (d_max, d_max, 3, nsub)
!> \param b_sub Symmetric second-order k.p blocks (d_max, d_max, 3, 3, nsub)
!> \param s_sub Projected overlap first derivatives S^(a)_DD (d_max, d_max, 3, nsub)
! **************************************************************************************************
   SUBROUTINE analyze_subspaces(work, kfrac, ispin, nc, sub_lo, sub_hi, a_sub, b_sub, s_sub)
      TYPE(emass_work_type), INTENT(INOUT)               :: work
      REAL(dp), INTENT(IN)                               :: kfrac(3)
      INTEGER, INTENT(IN)                                :: ispin, nc, sub_lo(:), sub_hi(:)
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT)              :: a_sub(:, :, :, :), &
                                                            b_sub(:, :, :, :, :), s_sub(:, :, :, :)

      COMPLEX(dp), ALLOCATABLE                           :: g_loc(:, :), sos_blk(:, :)
      INTEGER                                            :: a, b, col_hi, col_lo, d, d_max, ihi, &
                                                            ilo, iloc, irow_sub, isub, m, ncol_l, &
                                                            ncol_sub, nrow_l, nsub
      INTEGER, ALLOCATABLE                               :: offsets(:)
      INTEGER, DIMENSION(:), POINTER                     :: cidx, ridx
      REAL(dp)                                           :: e0
      REAL(dp), ALLOCATABLE                              :: e0_sub(:)
      TYPE(cp_cfm_type)                                  :: c_blk, cfm_ftilde(3), h1_proj(3), &
                                                            lowdin_ba(3), lowdin_tmp1, &
                                                            lowdin_tmp2, s1_proj(3), w_blk
      TYPE(cp_fm_struct_type), POINTER                   :: struct_sub

      nsub = SIZE(sub_lo)
      CPASSERT(nsub >= 1 .AND. SIZE(sub_hi) == nsub)
      ALLOCATE (offsets(nsub), e0_sub(nsub))
      ncol_sub = 0
      d_max = 0
      DO isub = 1, nsub
         d = sub_hi(isub) - sub_lo(isub) + 1
         CPASSERT(d >= 1)
         offsets(isub) = ncol_sub
         e0_sub(isub) = SUM(work%evals(sub_lo(isub):sub_hi(isub)))/REAL(d, dp)
         ncol_sub = ncol_sub + d
         d_max = MAX(d_max, d)
      END DO

      NULLIFY (struct_sub)
      ! Keep row_block identical to struct_nn for pzgemm compatibility; place all columns on pcol 0.
      CALL cp_fm_struct_create(struct_sub, para_env=work%para_env, context=work%blacs_env, &
                               nrow_global=work%nao, ncol_global=ncol_sub, &
                               nrow_block=work%struct_nn%nrow_block, ncol_block=ncol_sub, &
                               square_blocks=.FALSE., force_block=.TRUE.)
      CALL cp_cfm_create(c_blk, struct_sub)
      CALL cp_cfm_create(w_blk, struct_sub)
      DO a = 1, 3
         CALL cp_cfm_create(h1_proj(a), struct_sub, set_zero=.TRUE.)
         CALL cp_cfm_create(s1_proj(a), struct_sub, set_zero=.TRUE.)
      END DO
      IF (work%has_lowdin) THEN
         DO a = 1, 3
            CALL cp_cfm_create(cfm_ftilde(a), work%struct_nn)
            CALL cp_cfm_create(lowdin_ba(a), work%struct_nm)
         END DO
         CALL cp_cfm_create(lowdin_tmp1, work%struct_nm)
         CALL cp_cfm_create(lowdin_tmp2, work%struct_nm)
      END IF

      DO isub = 1, nsub
         d = sub_hi(isub) - sub_lo(isub) + 1
         CALL cp_cfm_to_cfm(work%cfm_frame, c_blk, ncol=d, &
                            source_start=sub_lo(isub), target_start=offsets(isub) + 1)
      END DO

      DO a = 1, 3
         CALL transform_to_cfm(work, work%matrix_s, 1, kfrac, work%cfm_s, deriv1=a)
         CALL parallel_gemm("N", "N", work%nao, ncol_sub, work%nao, z_one, work%cfm_s, c_blk, &
                            z_zero, w_blk)
         CALL parallel_gemm("C", "N", nc, ncol_sub, work%nao, z_one, work%cfm_frame, w_blk, &
                            z_zero, s1_proj(a))

         CALL transform_to_cfm(work, work%matrix_ks, ispin, kfrac, work%cfm_h, deriv1=a)
         IF (work%has_lowdin) THEN
            CALL parallel_gemm("N", "N", work%nao, work%nao, work%nao, z_one, &
                               work%cfm_s, work%cfm_u, z_zero, work%cfm_work)
            CALL parallel_gemm("C", "N", work%nao, work%nao, work%nao, z_one, &
                               work%cfm_u, work%cfm_work, z_zero, cfm_ftilde(a))
            CALL lowdin_sylvester_term(work, cfm_ftilde(a), lowdin_tmp1, lowdin_ba(a))
         END IF
         CALL parallel_gemm("N", "N", work%nao, ncol_sub, work%nao, z_one, work%cfm_h, c_blk, &
                            z_zero, w_blk)
         CALL parallel_gemm("C", "N", nc, ncol_sub, work%nao, z_one, work%cfm_frame, w_blk, &
                            z_zero, h1_proj(a))
      END DO

      ALLOCATE (a_sub(d_max, d_max, 3, nsub), b_sub(d_max, d_max, 3, 3, nsub), &
                s_sub(d_max, d_max, 3, nsub))
      a_sub(:, :, :, :) = z_zero
      b_sub(:, :, :, :, :) = z_zero
      s_sub(:, :, :, :) = z_zero

      CALL cp_cfm_get_info(c_blk, nrow_local=nrow_l, ncol_local=ncol_l, &
                           row_indices=ridx, col_indices=cidx)
      IF (ncol_l > 0) THEN
         CPASSERT(ncol_l == ncol_sub .AND. cidx(1) == 1 .AND. cidx(ncol_sub) == ncol_sub)
      END IF
      IF (nrow_l > 0 .AND. ncol_l == ncol_sub) THEN
         DO isub = 1, nsub
            ilo = sub_lo(isub)
            ihi = sub_hi(isub)
            d = ihi - ilo + 1
            col_lo = offsets(isub) + 1
            col_hi = offsets(isub) + d
            e0 = e0_sub(isub)
            DO a = 1, 3
               DO iloc = 1, nrow_l
                  m = ridx(iloc)
                  IF (m < 1 .OR. m > nc) CYCLE
                  h1_proj(a)%local_data(iloc, col_lo:col_hi) = &
                     h1_proj(a)%local_data(iloc, col_lo:col_hi) - &
                     e0*s1_proj(a)%local_data(iloc, col_lo:col_hi)
                  IF (m >= ilo .AND. m <= ihi) THEN
                     irow_sub = m - ilo + 1
                     a_sub(irow_sub, 1:d, a, isub) = a_sub(irow_sub, 1:d, a, isub) + &
                                                     h1_proj(a)%local_data(iloc, col_lo:col_hi)
                     s_sub(irow_sub, 1:d, a, isub) = s_sub(irow_sub, 1:d, a, isub) + &
                                                     s1_proj(a)%local_data(iloc, col_lo:col_hi)
                  END IF
               END DO
            END DO

            ALLOCATE (g_loc(nrow_l, d), sos_blk(d, d))
            DO b = 1, 3
               g_loc(1:nrow_l, 1:d) = z_zero
               DO iloc = 1, nrow_l
                  m = ridx(iloc)
                  IF (m < 1 .OR. m > nc .OR. (m >= ilo .AND. m <= ihi)) CYCLE
                  g_loc(iloc, 1:d) = h1_proj(b)%local_data(iloc, col_lo:col_hi)/(e0 - work%evals(m))
               END DO
               DO a = 1, b
                  sos_blk(1:d, 1:d) = MATMUL(CONJG(TRANSPOSE( &
                                                   h1_proj(a)%local_data(1:nrow_l, col_lo:col_hi))), &
                                             g_loc(1:nrow_l, 1:d))
                  b_sub(1:d, 1:d, a, b, isub) = b_sub(1:d, 1:d, a, b, isub) + &
                                                sos_blk(1:d, 1:d) + CONJG(TRANSPOSE(sos_blk(1:d, 1:d)))
               END DO
            END DO
            DEALLOCATE (g_loc, sos_blk)
         END DO
      END IF

      DO a = 1, 3
         DO b = a, 3
            CALL transform_to_cfm(work, work%matrix_s, 1, kfrac, work%cfm_s, deriv1=a, deriv2=b)
            CALL parallel_gemm("N", "N", work%nao, ncol_sub, work%nao, z_one, work%cfm_s, c_blk, &
                               z_zero, w_blk)
            CALL accumulate_second_deriv(a, b, is_overlap=.TRUE.)

            CALL transform_to_cfm(work, work%matrix_ks, ispin, kfrac, work%cfm_h, deriv1=a, deriv2=b)
            IF (work%has_lowdin) THEN
               CALL parallel_gemm("N", "N", work%nao, work%nao, work%nao, z_one, &
                                  work%cfm_s, work%cfm_u, z_zero, work%cfm_work)
               CALL parallel_gemm("C", "N", work%nao, work%nao, work%nao, z_one, &
                                  work%cfm_u, work%cfm_work, z_zero, work%cfm_s)
               IF (a == b) THEN
                  CALL parallel_gemm("N", "N", work%nao, work%nao, work%nao, -2.0_dp*z_one, &
                                     cfm_ftilde(a), cfm_ftilde(a), z_one, work%cfm_s)
               ELSE
                  CALL parallel_gemm("N", "N", work%nao, work%nao, work%nao, -z_one, &
                                     cfm_ftilde(a), cfm_ftilde(b), z_one, work%cfm_s)
                  CALL parallel_gemm("N", "N", work%nao, work%nao, work%nao, -z_one, &
                                     cfm_ftilde(b), cfm_ftilde(a), z_one, work%cfm_s)
               END IF
               CALL lowdin_sylvester_term(work, work%cfm_s, lowdin_tmp1, lowdin_tmp2)
               CALL cp_cfm_column_scale(lowdin_tmp1, &
                                        CMPLX(work%kpoints%hubbard_v(1:work%nlowdin, ispin), 0.0_dp, KIND=dp), &
                                        source=lowdin_ba(a))
               CALL parallel_gemm("N", "C", work%nao, work%nao, work%nlowdin, z_one, &
                                  lowdin_tmp1, lowdin_ba(b), z_one, work%cfm_h)
               CALL parallel_gemm("N", "C", work%nao, work%nao, work%nlowdin, z_one, &
                                  lowdin_ba(b), lowdin_tmp1, z_one, work%cfm_h)
            END IF
            CALL parallel_gemm("N", "N", work%nao, ncol_sub, work%nao, z_one, work%cfm_h, c_blk, &
                               z_zero, w_blk)
            CALL accumulate_second_deriv(a, b, is_overlap=.FALSE.)
         END DO
      END DO

      DO a = 1, 3
         DO b = a + 1, 3
            b_sub(1:d_max, 1:d_max, b, a, 1:nsub) = b_sub(1:d_max, 1:d_max, a, b, 1:nsub)
         END DO
      END DO

      CALL work%para_env%sum(a_sub)
      CALL work%para_env%sum(s_sub)
      DO isub = 1, nsub
         CALL work%para_env%sum(b_sub(:, :, :, :, isub))
      END DO

      DEALLOCATE (offsets, e0_sub)
      IF (work%has_lowdin) THEN
         DO a = 1, 3
            CALL cp_cfm_release(cfm_ftilde(a))
            CALL cp_cfm_release(lowdin_ba(a))
         END DO
         CALL cp_cfm_release(lowdin_tmp1)
         CALL cp_cfm_release(lowdin_tmp2)
      END IF
      CALL cp_cfm_release(c_blk)
      CALL cp_cfm_release(w_blk)
      DO a = 1, 3
         CALL cp_cfm_release(h1_proj(a))
         CALL cp_cfm_release(s1_proj(a))
      END DO
      CALL cp_fm_struct_release(struct_sub)

   CONTAINS

! **************************************************************************************************
!> \brief Accumulate local C_blk^H W_blk for S^(a_dir, b_dir) or H^(a_dir, b_dir) into b_sub.
!> \param a_dir First Cartesian derivative direction (1..3)
!> \param b_dir Second Cartesian derivative direction (1..3)
!> \param is_overlap True when accumulating -E_0 S^(a,b), false for +H^(a,b)
! **************************************************************************************************
      SUBROUTINE accumulate_second_deriv(a_dir, b_dir, is_overlap)
         INTEGER, INTENT(IN)                                :: a_dir, b_dir
         LOGICAL, INTENT(IN)                                :: is_overlap

         INTEGER                                            :: c_hi, c_lo, d_s, ksub
         REAL(dp)                                           :: wt

         IF (nrow_l <= 0 .OR. ncol_l /= ncol_sub) RETURN
         DO ksub = 1, nsub
            d_s = sub_hi(ksub) - sub_lo(ksub) + 1
            c_lo = offsets(ksub) + 1
            c_hi = offsets(ksub) + d_s
            wt = MERGE(-e0_sub(ksub), 1.0_dp, is_overlap)
            b_sub(1:d_s, 1:d_s, a_dir, b_dir, ksub) = &
               b_sub(1:d_s, 1:d_s, a_dir, b_dir, ksub) + &
               wt*MATMUL(CONJG(TRANSPOSE(c_blk%local_data(1:nrow_l, c_lo:c_hi))), &
                         w_blk%local_data(1:nrow_l, c_lo:c_hi))
         END DO
      END SUBROUTINE accumulate_second_deriv
   END SUBROUTINE analyze_subspaces

! **************************************************************************************************
!> \brief Format one effective mass 1/inv_m, returning right-aligned INF below the flatness tol.
!> \param inv_m Inverse effective mass eigenvalue (m_e/m*)
!> \param tol Flat-band threshold
!> \return Fixed-width 14-character formatted token
! **************************************************************************************************
   ELEMENTAL FUNCTION format_mass(inv_m, tol) RESULT(str)
      REAL(dp), INTENT(IN)                               :: inv_m, tol
      CHARACTER(LEN=14)                                  :: str

      IF (ABS(inv_m) > tol) THEN
         WRITE (str, '(ES14.6)') 1.0_dp/inv_m
      ELSE
         str = '           INF'
      END IF
   END FUNCTION format_mass

! **************************************************************************************************
!> \brief Evaluate and print velocities, mass tensors, and Luttinger-Kohn directional masses
!>        for the requested bands at (kfrac, ispin); requires work%cfm_frame at (kfrac, ispin).
!> \param work Shared effective-mass workspace
!> \param kfrac Fractional k-point coordinates of the analysis
!> \param ispin Spin channel of the analysis
!> \param nc Number of retained states in work%cfm_frame
!> \param bands Band indices to report
!> \param label Target label used in the header
! **************************************************************************************************
   SUBROUTINE report_bands(work, kfrac, ispin, nc, bands, label)
      TYPE(emass_work_type), INTENT(INOUT)               :: work
      REAL(dp), INTENT(IN)                               :: kfrac(3)
      INTEGER, INTENT(IN)                                :: ispin, nc, bands(:)
      CHARACTER(LEN=*), INTENT(IN)                       :: label

      CHARACTER(LEN=14)                                  :: mass_str(3)
      CHARACTER(LEN=14), ALLOCATABLE                     :: mass_tok(:)
      COMPLEX(dp), ALLOCATABLE                           :: a_sub(:, :, :, :), aop(:, :), &
                                                            b_sub(:, :, :, :, :), bop(:, :), &
                                                            s_sub(:, :, :, :), sop(:, :)
      INTEGER                                            :: a, b, carrier, d, ib, iband, idir, ihi, &
                                                            ilo, isub, nsub
      INTEGER, ALLOCATABLE                               :: sub_hi(:), sub_lo(:)
      LOGICAL                                            :: is_stationary, linear_split
      REAL(dp)                                           :: dirs(3, 3), e0, inv(3, 3), inv_eigs(3), &
                                                            inv_tol, kcart(3), qhat(3), s1(3), &
                                                            vel(3)
      REAL(dp), ALLOCATABLE                              :: inv_mass_eigs(:), velocity_eigs(:)

      IF (work%iw > 0) THEN
         kcart(1:3) = twopi*MATMUL(kfrac(1:3), work%cell%h_inv)
         WRITE (work%iw, '(T2,A,A,A,3(1X,F12.6),A,I0)') 'EFFECTIVE_MASS| ', TRIM(label), &
            ' k-point (fractional):', kfrac(1:3), '  spin ', ispin
         WRITE (work%iw, '(T2,A,3(1X,F12.6))') 'EFFECTIVE_MASS| Cartesian k [1/bohr]:        ', kcart
      END IF
      IF (SIZE(bands) == 0) RETURN

      ALLOCATE (sub_lo(SIZE(bands)), sub_hi(SIZE(bands)))
      nsub = 0
      DO ib = 1, SIZE(bands)
         iband = bands(ib)
         CPASSERT(iband >= 1 .AND. iband <= nc)
         CALL degenerate_range(work%evals(1:nc), iband, work%eps_degeneracy, ilo, ihi)
         IF (.NOT. ANY(sub_lo(1:nsub) == ilo)) THEN
            nsub = nsub + 1
            sub_lo(nsub) = ilo
            sub_hi(nsub) = ihi
         END IF
      END DO

      CALL analyze_subspaces(work, kfrac, ispin, nc, sub_lo(1:nsub), sub_hi(1:nsub), &
                             a_sub, b_sub, s_sub)

      DO isub = 1, nsub
         ilo = sub_lo(isub)
         ihi = sub_hi(isub)
         d = ihi - ilo + 1
         IF (d == 1) THEN
            IF (work%iw > 0) THEN
               DO a = 1, 3
                  vel(a) = REAL(a_sub(1, 1, a, isub), dp)
                  s1(a) = REAL(s_sub(1, 1, a, isub), dp)
               END DO
               DO a = 1, 3
                  DO b = a, 3
                     inv(a, b) = REAL(b_sub(1, 1, a, b, isub), dp) - vel(a)*s1(b) - vel(b)*s1(a)
                     inv(b, a) = inv(a, b)
                  END DO
               END DO
               CALL principal_masses(inv, inv_eigs, dirs, carrier)
               inv_tol = carrier_tol*MAX(1.0_dp, MAXVAL(ABS(inv_eigs)))
               mass_str(1:3) = format_mass(inv_eigs(1:3), inv_tol)
               WRITE (work%iw, '(T2,A,1X,I6,2(1X,F14.8))') 'EFFECTIVE_MASS| Band, energy [Ha,eV]:', ilo, &
                  work%evals(ilo), work%evals(ilo)*evolt
               WRITE (work%iw, '(T2,A,*(1X,F13.7))') 'EFFECTIVE_MASS| Velocity [a.u.]:        ', vel
               WRITE (work%iw, '(T2,A)') 'EFFECTIVE_MASS| Inverse mass tensor (m_e/m*), rows x,y,z:'
               WRITE (work%iw, '(T2,A,*(1X,F13.7))') 'EFFECTIVE_MASS|   ', inv(1:3, 1)
               WRITE (work%iw, '(T2,A,*(1X,F13.7))') 'EFFECTIVE_MASS|   ', inv(1:3, 2)
               WRITE (work%iw, '(T2,A,*(1X,F13.7))') 'EFFECTIVE_MASS|   ', inv(1:3, 3)
               WRITE (work%iw, '(T2,A,*(1X,F13.7))') 'EFFECTIVE_MASS| Principal inv masses (m_e/m*):', inv_eigs
               WRITE (work%iw, '(T2,A,3(1X,A14),2X,A)') 'EFFECTIVE_MASS| Principal masses (m*/m_e):', &
                  mass_str, TRIM(carrier_labels(carrier))
               DO idir = 1, 3
                  WRITE (work%iw, '(T2,A,I2,A,3(1X,F10.6))') 'EFFECTIVE_MASS| Principal direction ', idir, &
                     ' (x,y,z):', dirs(1:3, idir)
               END DO
            END IF
         ELSE
            e0 = SUM(work%evals(ilo:ihi))/REAL(d, dp)
            IF (work%iw > 0) THEN
               WRITE (work%iw, '(T2,A,I0,A,I0,A,2(1X,F14.8))') 'EFFECTIVE_MASS| Bands ', ilo, '-', ihi, &
                  ', centroid energy [Ha,eV]:', e0, e0*evolt
               WRITE (work%iw, '(T2,A,I0,A)') 'EFFECTIVE_MASS| Degenerate subspace of size ', d, &
                  ' within EPS_DEGENERACY: a unique 3x3 Hessian does not exist.'
               WRITE (work%iw, '(T2,A)') 'EFFECTIVE_MASS| Luttinger-Kohn directional inverse masses (m_e/m*):'
            END IF
            ALLOCATE (aop(d, d), bop(d, d), sop(d, d), mass_tok(d))
            DO idir = 1, SIZE(lk_dirs, 2)
               qhat(1:3) = lk_dirs(1:3, idir)
               aop(:, :) = z_zero
               bop(:, :) = z_zero
               sop(:, :) = z_zero
               DO a = 1, 3
                  aop(:, :) = aop + qhat(a)*a_sub(1:d, 1:d, a, isub)
                  sop(:, :) = sop + qhat(a)*s_sub(1:d, 1:d, a, isub)
                  DO b = 1, 3
                     bop(:, :) = bop + qhat(a)*qhat(b)*b_sub(1:d, 1:d, a, b, isub)
                  END DO
               END DO
               CALL kato_rellich_reduce(aop, bop, sop, velocity_eigs, inv_mass_eigs, linear_split)
               IF (work%iw > 0) THEN
                  is_stationary = (.NOT. linear_split) .AND. (MAXVAL(ABS(velocity_eigs)) <= stationary_vel_tol)
                  WRITE (work%iw, '(T2,A,3(1X,F7.3),A,L1,A)') 'EFFECTIVE_MASS| Cartesian dir (x,y,z):', &
                     qhat, '  [linear_split=', linear_split, ']'
                  WRITE (work%iw, '(T2,A,*(1X,F13.7))') 'EFFECTIVE_MASS|   Velocities [a.u.]:      ', &
                     velocity_eigs
                  IF (is_stationary) THEN
                     WRITE (work%iw, '(T2,A,*(1X,F13.7))') 'EFFECTIVE_MASS|   Dir. inv masses (m_e/m*):', &
                        inv_mass_eigs
                     inv_tol = carrier_tol*MAX(1.0_dp, MAXVAL(ABS(inv_mass_eigs)))
                     mass_tok(1:d) = format_mass(inv_mass_eigs(1:d), inv_tol)
                     WRITE (work%iw, '(T2,A,*(1X,A14))') 'EFFECTIVE_MASS|   Dir. masses (m*/m_e):   ', &
                        mass_tok
                  ELSE
                     WRITE (work%iw, '(T2,A,*(1X,F13.7))') &
                        'EFFECTIVE_MASS|   Dir. curvature d2E/dk2 [a.u.]:', inv_mass_eigs
                  END IF
               END IF
               DEALLOCATE (velocity_eigs, inv_mass_eigs)
            END DO
            DEALLOCATE (aop, bop, sop, mass_tok)
         END IF
      END DO

      DEALLOCATE (sub_lo, sub_hi, a_sub, b_sub, s_sub)
   END SUBROUTINE report_bands

END MODULE qs_effective_mass
