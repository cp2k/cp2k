!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Atomic projections for active-space selection at the Gamma point.
!>        AVAS: Sayfutyarova et al., JCTC 13, 4063 (2017).
! **************************************************************************************************
MODULE qs_active_space_projection
   USE atomic_kind_types,               ONLY: get_atomic_kind
   USE basis_set_types,                 ONLY: &
        allocate_sto_basis_set, create_gto_from_sto_basis, deallocate_gto_basis_set, &
        deallocate_sto_basis_set, gto_basis_set_p_type, gto_basis_set_type, init_orb_basis_set, &
        set_sto_basis_set, srules, sto_basis_set_type
   USE bibliography,                    ONLY: Sayfutyarova2017,&
                                              cite_reference
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_p_type,&
                                              dbcsr_type
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm,&
                                              cp_dbcsr_sm_fm_multiply,&
                                              dbcsr_deallocate_matrix_set
   USE cp_fm_basic_linalg,              ONLY: cp_fm_column_scale
   USE cp_fm_diag,                      ONLY: choose_eigv_solver,&
                                              cp_fm_power
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_info,&
                                              cp_fm_get_submatrix,&
                                              cp_fm_release,&
                                              cp_fm_set_element,&
                                              cp_fm_set_submatrix,&
                                              cp_fm_to_fm,&
                                              cp_fm_type
   USE iao_analysis,                    ONLY: iao_wfn_analysis
   USE iao_types,                       ONLY: iao_env_type,&
                                              iao_set_default
   USE input_constants,                 ONLY: avas_selection,&
                                              high_spin_roks,&
                                              iao_projection,&
                                              mao_projection,&
                                              wannier_projection
   USE input_section_types,             ONLY: section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: default_string_length,&
                                              dp
   USE mao_basis,                       ONLY: mao_generate_basis
   USE mathlib,                         ONLY: diamat_all
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE particle_methods,                ONLY: get_particle_set
   USE particle_types,                  ONLY: particle_type
   USE periodic_table,                  ONLY: get_ptable_info,&
                                              ptable
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_interactions,                 ONLY: init_interaction_radii_orb_basis
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              qs_kind_type
   USE qs_ks_types,                     ONLY: get_ks_env,&
                                              qs_ks_env_type
   USE qs_mo_types,                     ONLY: mo_set_type
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type,&
                                              release_neighbor_list_sets
   USE qs_neighbor_lists,               ONLY: setup_neighbor_list
   USE qs_overlap,                      ONLY: build_overlap_matrix_simple
   USE scf_control_types,               ONLY: scf_control_type
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'qs_active_space_projection'
   PUBLIC :: project_active_space

CONTAINS

! **************************************************************************************************
!> \brief Return inactive, occupied active and virtual active MOs in this order.
!> \param qs_env ...
!> \param input ACTIVE_SPACE section
!> \param method ...
!> \param iw ...
!> \param orbitals ...
!> \param nelec_active ...
!> \param nmo_active ...
! **************************************************************************************************
   SUBROUTINE project_active_space(qs_env, input, method, iw, orbitals, nelec_active, nmo_active)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(section_vals_type), POINTER                   :: input
      INTEGER, INTENT(IN)                                :: method, iw
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: orbitals
      INTEGER, INTENT(OUT)                               :: nelec_active, nmo_active

      CHARACTER(LEN=default_string_length), &
         DIMENSION(:), POINTER                           :: shells
      INTEGER                                            :: i, maxocc, nactive, natom, nclosed, &
                                                            nelec, ninactive, nocc, nspin, spin
      INTEGER, DIMENSION(:), POINTER                     :: atoms
      LOGICAL                                            :: explicit, localize
      REAL(dp)                                           :: threshold
      TYPE(cp_fm_type)                                   :: metric
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: targets
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: smat
      TYPE(dft_control_type), POINTER                    :: dft
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(scf_control_type), POINTER                    :: scf

      CALL get_qs_env(qs_env, dft_control=dft, scf_control=scf, mos=mos, matrix_s=smat, natom=natom, nelectron_total=nelec)
      IF (dft%roks .AND. scf%roks_scheme /= high_spin_roks) THEN
         CPABORT("Only high-spin ROKS is supported for projection.")
      END IF
      CALL section_vals_val_get(input, "ACTIVE_ELECTRONS", explicit=explicit)
      IF (explicit) THEN
         CPABORT("Omit ACTIVE_ELECTRONS for projection-based orbital selection.")
      END IF
      CALL section_vals_val_get(input, "ACTIVE_ORBITALS", explicit=explicit)
      IF (explicit) THEN
         CPABORT("Omit ACTIVE_ORBITALS for projection-based orbital selection.")
      END IF
      CALL section_vals_val_get(input, "ACTIVE_ORBITAL_INDICES", explicit=explicit)
      IF (explicit) THEN
         CPABORT("ACTIVE_ORBITAL_INDICES requires ORBITAL_SELECTION MANUAL.")
      END IF
      CALL section_vals_val_get(input, "LOCALIZE%_SECTION_PARAMETERS_", l_val=localize)
      IF (localize) CPABORT("Projection methods do not use ACTIVE_SPACE%LOCALIZE.")
      CALL section_vals_val_get(input, "PROJECTION_THRESHOLD", r_val=threshold)
      IF (.NOT. (threshold > 0.0_dp .AND. threshold < 1.0_dp)) THEN
         CPABORT("PROJECTION_THRESHOLD must be in (0,1).")
      END IF
      CALL section_vals_val_get(input, "SUBSPACE_ATOM", i_vals=atoms)
      IF (SIZE(atoms) == 0 .OR. ANY(atoms < 1) .OR. ANY(atoms > natom)) THEN
         CPABORT("Specify valid SUBSPACE_ATOM indices.")
      END IF
      DO i = 1, SIZE(atoms)
         IF (ANY(atoms(:i - 1) == atoms(i))) CPABORT("Duplicate SUBSPACE_ATOM index.")
      END DO
      CALL section_vals_val_get(input, "SUBSPACE_SHELL", c_vals=shells, explicit=explicit)

      nspin = dft%nspins
      maxocc = 2/nspin
      DO spin = 1, nspin
         nocc = mos(spin)%nelectron/maxocc
         IF (nocc < 1 .OR. nocc*maxocc /= mos(spin)%nelectron) THEN
            CPABORT("Projection requires occupied spin channels.")
         END IF
         IF (ANY(ABS(mos(spin)%occupation_numbers(:nocc) - maxocc) > 1.e-8_dp) .OR. &
             ANY(ABS(mos(spin)%occupation_numbers(nocc + 1:)) > 1.e-8_dp)) THEN
            CPABORT("Projection requires integer occupations with occupied MOs first.")
         END IF
         IF (mos(spin)%use_mo_coeff_b) CALL copy_dbcsr_to_fm(mos(spin)%mo_coeff_b, mos(spin)%mo_coeff)
      END DO
      IF (iw > 0) WRITE (iw, '(/,T3,A,ES14.6)') "Atomic projection threshold ", threshold
      SELECT CASE (method)
      CASE (avas_selection, wannier_projection)
         IF (.NOT. explicit .OR. (SIZE(shells) /= 1 .AND. SIZE(shells) /= SIZE(atoms))) THEN
            CPABORT("Supply one SUBSPACE_SHELL list or one per SUBSPACE_ATOM.")
         END IF
         ALLOCATE (targets(1))
         CALL shell_targets(qs_env, atoms, shells, mos(1)%mo_coeff, targets(1), metric)
      CASE (mao_projection, iao_projection)
         IF (explicit) THEN
            CPABORT("MAO and IAO use all atomic targets. Omit SUBSPACE_SHELL.")
         END IF
         IF (dft%roks) CPABORT("Use spin-independent AVAS targets for high-spin ROKS.")
         CALL atomic_targets(qs_env, method, atoms, mos(1)%mo_coeff, targets)
      END SELECT

      CALL cite_reference(Sayfutyarova2017)
      ALLOCATE (orbitals(nspin))
      DO spin = 1, nspin
         IF (spin == 2 .AND. dft%roks) THEN
            CALL cp_fm_create(orbitals(2), orbitals(1)%matrix_struct)
            CALL cp_fm_to_fm(orbitals(1), orbitals(2))
            EXIT
         END IF
         nocc = mos(spin)%nelectron/maxocc
         nclosed = nocc
         IF (dft%roks) nclosed = mos(2)%nelectron
         IF (iw > 0) WRITE (iw, '(T3,A,I2)') "Atomic projection for spin", spin
         IF (method == avas_selection .OR. method == wannier_projection) THEN
            CALL select_orbitals(smat(1)%matrix, mos(spin)%mo_coeff, nclosed, nocc, targets(1), threshold, &
                                 iw, orbitals(spin), ninactive, nactive, method == wannier_projection, metric)
         ELSE
            CALL select_orbitals(smat(1)%matrix, mos(spin)%mo_coeff, nclosed, nocc, targets(spin), threshold, &
                                 iw, orbitals(spin), ninactive, nactive, .FALSE.)
         END IF
         IF (spin == 1) THEN
            nelec_active = nelec - 2*ninactive
            nmo_active = nactive
         ELSE IF (nelec_active /= nelec - 2*ninactive .OR. nmo_active /= nactive) THEN
            CPABORT("UKS requires equal inactive and active dimensions for both spins.")
         END IF
      END DO
      IF (nelec_active <= 0) THEN
         CPABORT("No active electrons. Check targets and PROJECTION_THRESHOLD.")
      END IF
      CALL cp_fm_release(targets)
      IF (method == avas_selection .OR. method == wannier_projection) CALL cp_fm_release(metric)
   END SUBROUTINE project_active_space

! **************************************************************************************************
!> \brief Diagonalize the projector separately in the occupied and virtual manifolds.
!> \param smat ...
!> \param occ ...
!> \param nclosed ...
!> \param nocc ...
!> \param trial AO coefficients of the projected atomic functions
!> \param threshold ...
!> \param iw ...
!> \param orbitals ...
!> \param ninactive ...
!> \param nactive ...
!> \param wannier Rotate the selected subspaces onto independent trial functions
!> \param metric Overlap of the original targets before projection
! **************************************************************************************************
   SUBROUTINE select_orbitals(smat, occ, nclosed, nocc, trial, threshold, iw, orbitals, ninactive, nactive, wannier, metric)
      TYPE(dbcsr_type), INTENT(IN)                       :: smat
      TYPE(cp_fm_type), INTENT(IN)                       :: occ
      INTEGER, INTENT(IN)                                :: nclosed, nocc
      TYPE(cp_fm_type), INTENT(IN)                       :: trial
      REAL(dp), INTENT(IN)                               :: threshold
      INTEGER, INTENT(IN)                                :: iw
      TYPE(cp_fm_type), INTENT(OUT)                      :: orbitals
      INTEGER, INTENT(OUT)                               :: ninactive, nactive
      LOGICAL, INTENT(IN)                                :: wannier
      TYPE(cp_fm_type), INTENT(IN), OPTIONAL             :: metric

      INTEGER                                            :: i, nao, ndep, nt, nvir
      REAL(dp), ALLOCATABLE, DIMENSION(:)                :: weights
      TYPE(cp_fm_type)                                   :: b, co, cv, o, p, q, r, rot, sb, sx, u, x

      CALL cp_fm_get_info(trial, nrow_global=nao, ncol_global=nt)
      CALL cp_fm_create(r, trial%matrix_struct, nrow=nt)
      CALL cp_fm_create(u, r%matrix_struct)
      CALL cp_fm_create(b, trial%matrix_struct)
      CALL cp_fm_create(sb, trial%matrix_struct)
      IF (PRESENT(metric)) THEN
         CALL cp_fm_to_fm(metric, r)
      ELSE
         CALL cp_dbcsr_sm_fm_multiply(smat, trial, sb, nt)
         CALL parallel_gemm('T', 'N', nt, nt, nao, 1.0_dp, trial, sb, 0.0_dp, r)
      END IF
      CALL cp_fm_power(r, u, -0.5_dp, 1.e-10_dp, ndep)
      IF (ndep > 0) CPABORT("Linearly dependent atomic projection targets.")
      CALL parallel_gemm('N', 'N', nao, nt, nt, 1.0_dp, trial, r, 0.0_dp, b)
      CALL cp_fm_release(r)
      CALL cp_dbcsr_sm_fm_multiply(smat, b, sb, nt)
      CALL cp_fm_create(o, b%matrix_struct, nrow=nocc)
      CALL parallel_gemm('T', 'N', nocc, nt, nao, 1.0_dp, occ, sb, 0.0_dp, o)

      ! O O^T is the occupied projector. Keep singly occupied ROKS orbitals unchanged.
      CALL cp_fm_create(p, o%matrix_struct, nrow=nclosed, ncol=nclosed)
      CALL cp_fm_create(q, p%matrix_struct)
      CALL cp_fm_create(co, occ%matrix_struct, ncol=nocc)
      CALL parallel_gemm('N', 'T', nclosed, nclosed, nt, 1.0_dp, o, o, 0.0_dp, p)
      ALLOCATE (weights(nclosed))
      CALL choose_eigv_solver(p, q, weights)
      ninactive = COUNT(weights <= threshold)
      IF (iw > 0) WRITE (iw, '(T3,A,/, (T5,6F12.7))') "Occupied projection weights (largest first)", &
         (weights(i), i=nclosed, MAX(1, nclosed - nt + 1), -1)
      CALL parallel_gemm('N', 'N', nao, nclosed, nclosed, 1.0_dp, occ, q, 0.0_dp, co)
      IF (nocc > nclosed) CALL cp_fm_to_fm(occ, co, nocc - nclosed, nclosed + 1, nclosed + 1)
      CALL cp_fm_release(p)
      CALL cp_fm_release(q)
      DEALLOCATE (weights)

      ! X = (1 - Cocc Cocc^T S) B spans the projected virtuals, even for an occupied-only OT run.
      ! X^T S X gives their nonzero projector eigenvalues without forming the full virtual space.
      CALL cp_fm_create(x, b%matrix_struct)
      CALL cp_fm_to_fm(b, x)
      CALL parallel_gemm('N', 'N', nao, nt, nocc, -1.0_dp, occ, o, 1.0_dp, x)
      CALL cp_fm_release(o)
      CALL cp_fm_release(b)
      CALL cp_fm_create(sx, x%matrix_struct)
      CALL cp_dbcsr_sm_fm_multiply(smat, x, sx, nt)
      CALL cp_fm_create(p, u%matrix_struct)
      CALL parallel_gemm('T', 'N', nt, nt, nao, 1.0_dp, x, sx, 0.0_dp, p)
      CALL cp_fm_release(sx)
      ALLOCATE (weights(nt))
      CALL choose_eigv_solver(p, u, weights)
      CALL cp_fm_release(p)
      nvir = COUNT(weights > threshold)
      IF (nvir > nao - nocc .OR. nclosed - ninactive > nt) THEN
         CPABORT("Numerically singular projection. Increase PROJECTION_THRESHOLD.")
      END IF
      IF (iw > 0) WRITE (iw, '(T3,A,/, (T5,6F12.7))') "Virtual projection weights (largest first)", (weights(i), i=nt, 1, -1)
      nactive = nocc - ninactive + nvir
      IF (nactive == 0) THEN
         CPABORT("Empty projected active space. Check targets and PROJECTION_THRESHOLD.")
      END IF
      CALL cp_fm_create(orbitals, occ%matrix_struct, ncol=nocc + nvir)
      IF (wannier) CALL projected_wannier(co, ninactive + 1, nclosed - ninactive, sb)
      CALL cp_fm_to_fm(co, orbitals, nocc)
      CALL cp_fm_release(co)
      IF (nvir > 0) THEN
         CALL cp_fm_create(rot, u%matrix_struct, ncol=nvir)
         CALL cp_fm_to_fm(u, rot, nvir, nt - nvir + 1, 1)
         CALL cp_fm_column_scale(rot, 1.0_dp/SQRT(weights(nt - nvir + 1:)))
         CALL cp_fm_create(cv, x%matrix_struct, ncol=nvir)
         CALL parallel_gemm('N', 'N', nao, nvir, nt, 1.0_dp, x, rot, 0.0_dp, cv)
         IF (wannier) CALL projected_wannier(cv, 1, nvir, sb)
         CALL cp_fm_to_fm(cv, orbitals, nvir, 1, nocc + 1)
         CALL cp_fm_release(cv)
         CALL cp_fm_release(rot)
      END IF
      CALL cp_fm_release(sb)
      CALL cp_fm_release(x)
      CALL cp_fm_release(u)
   END SUBROUTINE select_orbitals

! **************************************************************************************************
!> \brief Project independent atomic trials into one selected band manifold and Lowdin orthogonalize.
!> \param coeff ...
!> \param first ...
!> \param n ...
!> \param sb ...
! **************************************************************************************************
   SUBROUTINE projected_wannier(coeff, first, n, sb)
      TYPE(cp_fm_type), INTENT(IN)                       :: coeff
      INTEGER, INTENT(IN)                                :: first, n
      TYPE(cp_fm_type), INTENT(IN)                       :: sb

      INTEGER                                            :: i, j, nao, nt
      REAL(dp), ALLOCATABLE                              :: a(:, :), eig(:), gram(:, :), &
                                                            residual(:, :), trials(:, :), v(:)
      TYPE(cp_fm_type)                                   :: c, overlap, rotated, rotation

      IF (n <= 1) RETURN
      CALL cp_fm_get_info(sb, nrow_global=nao, ncol_global=nt)
      CALL cp_fm_create(c, coeff%matrix_struct, ncol=n)
      CALL cp_fm_to_fm(coeff, c, n, first, 1)
      CALL cp_fm_create(overlap, sb%matrix_struct, nrow=n)
      CALL parallel_gemm('T', 'N', n, nt, nao, 1.0_dp, c, sb, 0.0_dp, overlap)
      ALLOCATE (a(n, nt), residual(n, nt), trials(n, n), gram(n, n), eig(n), v(n))
      CALL cp_fm_get_submatrix(overlap, a)
      CALL cp_fm_release(overlap)

      ! When there are more trials than bands, pivot on the largest remaining projection.
      residual(:, :) = a
      DO i = 1, n
         j = MAXLOC(SUM(residual**2, DIM=1), DIM=1)
         trials(:, i) = a(:, j)
         v(:) = residual(:, j)
         IF (NORM2(v) < 1.e-10_dp) CPABORT("Rank-deficient Wannier projections.")
         v = v/NORM2(v)
         DO j = 1, nt
            residual(:, j) = residual(:, j) - v*DOT_PRODUCT(v, residual(:, j))
         END DO
      END DO
      gram(:, :) = MATMUL(TRANSPOSE(trials), trials)
      CALL diamat_all(gram, eig)
      IF (MINVAL(eig) < 1.e-12_dp) CPABORT("Ill-conditioned Wannier projections.")
      trials(:, :) = MATMUL(trials, gram)
      DO i = 1, n
         trials(:, i) = trials(:, i)/SQRT(eig(i))
      END DO
      CALL cp_fm_create(rotation, c%matrix_struct, nrow=n)
      CALL cp_fm_set_submatrix(rotation, MATMUL(trials, TRANSPOSE(gram)))
      CALL cp_fm_create(rotated, c%matrix_struct)
      CALL parallel_gemm('N', 'N', nao, n, n, 1.0_dp, c, rotation, 0.0_dp, rotated)
      CALL cp_fm_to_fm(rotated, coeff, n, 1, first)
      CALL cp_fm_release(rotated)
      CALL cp_fm_release(rotation)
      CALL cp_fm_release(c)
   END SUBROUTINE projected_wannier

! **************************************************************************************************
!> \brief Construct trial functions for the specified shells, including unoccupied valence shells.
!> \param qs_env ...
!> \param atoms ...
!> \param shells ...
!> \param template ...
!> \param trial AO coefficients of the projected atomic functions
!> \param metric ...
! **************************************************************************************************
   SUBROUTINE shell_targets(qs_env, atoms, shells, template, trial, metric)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      INTEGER, DIMENSION(:), INTENT(IN)                  :: atoms
      CHARACTER(LEN=*), DIMENSION(:), INTENT(IN)         :: shells
      TYPE(cp_fm_type), INTENT(IN)                       :: template
      TYPE(cp_fm_type), INTENT(OUT)                      :: trial, metric

      CHARACTER(LEN=2)                                   :: symbol
      CHARACTER(LEN=default_string_length)               :: label
      INTEGER                                            :: i, j, k, l, n, nao, natom, ndep, nkind, &
                                                            nr, nt, z
      INTEGER, ALLOCATABLE                               :: atom_kind(:), indices(:)
      LOGICAL, ALLOCATABLE                               :: basis(:, :, :), wanted(:, :, :)
      TYPE(cp_fm_type)                                   :: cols, cross, selector, sinv, work
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: smat, sor, srr
      TYPE(dft_control_type), POINTER                    :: dft
      TYPE(gto_basis_set_p_type), DIMENSION(:), POINTER  :: orb, ref
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: pairs
      TYPE(particle_type), DIMENSION(:), POINTER         :: particles
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: kinds
      TYPE(qs_ks_env_type), POINTER                      :: ks
      TYPE(scf_control_type), POINTER                    :: scf

      CALL get_qs_env(qs_env, qs_kind_set=kinds, ks_env=ks, dft_control=dft, scf_control=scf, matrix_s=smat)
      CALL get_ks_env(ks, particle_set=particles)
      natom = SIZE(particles)
      nkind = SIZE(kinds)
      ALLOCATE (atom_kind(natom), wanted(0:3, 7, natom), basis(0:3, 7, nkind))
      DO i = 1, natom
         CALL get_atomic_kind(particles(i)%atomic_kind, kind_number=atom_kind(i))
      END DO
      wanted = .FALSE.
      basis = .FALSE.
      nt = 0
      DO i = 1, SIZE(atoms)
         k = atoms(i)
         label = ADJUSTL(shells(MIN(i, SIZE(shells))))
         IF (LEN_TRIM(label) == 0 .OR. MOD(LEN_TRIM(label), 2) /= 0) THEN
            CPABORT("Expected SUBSPACE_SHELL such as 3d4s.")
         END IF
         DO j = 1, LEN_TRIM(label), 2
            n = INDEX("1234567", label(j:j))
            l = INDEX("spdf", label(j + 1:j + 1)) - 1
            IF (l < 0) l = INDEX("SPDF", label(j + 1:j + 1)) - 1
            IF (l < 0 .OR. n <= l) THEN
               CPABORT("Invalid principal or angular quantum number in SUBSPACE_SHELL.")
            END IF
            IF (wanted(l, n, k)) CPABORT("Duplicate shell in SUBSPACE_SHELL.")
            wanted(l, n, k) = .TRUE.
            basis(l, n, atom_kind(k)) = .TRUE.
            nt = nt + 2*l + 1
         END DO
      END DO

      ! Build the union of shells per kind. Only the requested functions per atom enter the metric.
      ALLOCATE (ref(nkind), orb(nkind), indices(nt))
      DO k = 1, nkind
         NULLIFY (orb(k)%gto_basis_set, ref(k)%gto_basis_set)
         CALL get_qs_kind(kinds(k), basis_type="ORB", basis_set=orb(k)%gto_basis_set, element_symbol=symbol)
         IF (ANY(basis(:, :, k))) THEN
            CALL get_ptable_info(symbol, ielement=z)
            CALL create_pro_basis(ref(k)%gto_basis_set, z, basis(:, :, k))
            CALL init_interaction_radii_orb_basis(ref(k)%gto_basis_set, dft%qs_control%eps_pgf_orb)
         ELSE
            ref(k)%gto_basis_set => orb(k)%gto_basis_set
         END IF
      END DO
      nr = 0
      j = 0
      DO i = 1, natom
         k = atom_kind(i)
         IF (.NOT. ANY(wanted(:, :, i))) THEN
            nr = nr + ref(k)%gto_basis_set%nsgf
            CYCLE
         END IF
         DO n = 1, 7
            DO l = 0, 3
               IF (.NOT. basis(l, n, k)) CYCLE
               IF (wanted(l, n, i)) THEN
                  indices(j + 1:j + 2*l + 1) = [(nr + z, z=1, 2*l + 1)]
                  j = j + 2*l + 1
               END IF
               nr = nr + 2*l + 1
            END DO
         END DO
      END DO
      CPASSERT(j == nt)
      CALL cp_fm_create(selector, template%matrix_struct, nrow=nr, ncol=nt, set_zero=.TRUE.)
      DO i = 1, nt
         CALL cp_fm_set_element(selector, indices(i), i, 1.0_dp)
      END DO
      NULLIFY (pairs, srr, sor)
      CALL setup_neighbor_list(pairs, ref, qs_env=qs_env)
      CALL build_overlap_matrix_simple(ks, srr, ref, ref, pairs)
      CALL release_neighbor_list_sets(pairs)
      CALL cp_fm_create(cols, selector%matrix_struct)
      CALL cp_dbcsr_sm_fm_multiply(srr(1)%matrix, selector, cols, nt)
      CALL cp_fm_create(metric, cols%matrix_struct, nrow=nt)
      CALL parallel_gemm('T', 'N', nt, nt, nr, 1.0_dp, selector, cols, 0.0_dp, metric)
      CALL cp_fm_release(cols)
      CALL dbcsr_deallocate_matrix_set(srr)

      CALL setup_neighbor_list(pairs, orb, ref, qs_env=qs_env)
      CALL build_overlap_matrix_simple(ks, sor, orb, ref, pairs)
      CALL release_neighbor_list_sets(pairs)
      CALL cp_fm_create(cross, template%matrix_struct, ncol=nt)
      CALL cp_dbcsr_sm_fm_multiply(sor(1)%matrix, selector, cross, nt)
      CALL dbcsr_deallocate_matrix_set(sor)
      CALL cp_fm_release(selector)
      DO k = 1, nkind
         IF (ANY(basis(:, :, k))) CALL deallocate_gto_basis_set(ref(k)%gto_basis_set)
      END DO
      DEALLOCATE (ref, orb)

      ! Project onto the working AO basis using the SCF linear-dependence cutoff.
      CALL cp_fm_get_info(template, nrow_global=nao)
      CALL cp_fm_create(sinv, template%matrix_struct, ncol=nao)
      CALL cp_fm_create(work, sinv%matrix_struct)
      CALL copy_dbcsr_to_fm(smat(1)%matrix, sinv)
      CALL cp_fm_power(sinv, work, -1.0_dp, scf%eps_eigval, ndep)
      CALL cp_fm_release(work)
      CALL cp_fm_create(trial, cross%matrix_struct)
      CALL parallel_gemm('N', 'N', nao, nt, nao, 1.0_dp, sinv, cross, 0.0_dp, trial)
      CALL cp_fm_release(cross)
      CALL cp_fm_release(sinv)
   END SUBROUTINE shell_targets

! **************************************************************************************************
!> \brief Slater trial orbitals with a separate screening exponent for each shell.
!> \param ref ...
!> \param z ...
!> \param basis ...
! **************************************************************************************************
   SUBROUTINE create_pro_basis(ref, z, basis)
      TYPE(gto_basis_set_type), POINTER                  :: ref
      INTEGER, INTENT(IN)                                :: z
      LOGICAL, INTENT(IN)                                :: basis(0:3, 7)

      CHARACTER(LEN=4), PARAMETER                        :: labels = "SPDF"

      CHARACTER(LEN=6), DIMENSION(:), POINTER            :: sym
      CHARACTER(LEN=default_string_length)               :: name
      INTEGER                                            :: cap, i, l, n, ne(4, 7), nshell
      INTEGER, DIMENSION(:), POINTER                     :: lq, nq
      REAL(dp), DIMENSION(:), POINTER                    :: zet
      TYPE(sto_basis_set_type), POINTER                  :: sto

      ne = 0
      DO l = 0, 3
         cap = 2*(2*l + 1)
         DO n = l + 1, 7
            ne(l + 1, n) = MAX(0, MIN(cap, ptable(z)%e_conv(l) - cap*(n - l - 1)))
         END DO
      END DO
      nshell = COUNT(basis)
      ALLOCATE (nq(nshell), lq(nshell), zet(nshell), sym(nshell))
      i = 0
      DO n = 1, 7
         DO l = 0, 3
            IF (.NOT. basis(l, n)) CYCLE
            i = i + 1
            nq(i) = n
            lq(i) = l
            sym(i) = labels(l + 1:l + 1)
            zet(i) = srules(z, ne, n, l)
            IF (zet(i) <= 0.0_dp) THEN
               CPABORT("Non-positive Slater exponent. Check SUBSPACE_SHELL.")
            END IF
         END DO
      END DO
      NULLIFY (sto)
      CALL allocate_sto_basis_set(sto)
      name = "AVAS"
      CALL set_sto_basis_set(sto, name=name, nshell=nshell, nq=nq, lq=lq, zet=zet, symbol=sym)
      CALL create_gto_from_sto_basis(sto, ref, 6)
      ref%norm_type = 2
      CALL init_orb_basis_set(ref)
      CALL deallocate_sto_basis_set(sto)
      DEALLOCATE (nq, lq, zet, sym)
   END SUBROUTINE create_pro_basis

! **************************************************************************************************
!> \brief Extract the columns on the selected atoms from CP2K's MAO or IAO basis.
!> \param qs_env ...
!> \param method ...
!> \param atoms ...
!> \param template ...
!> \param targets ...
! **************************************************************************************************
   SUBROUTINE atomic_targets(qs_env, method, atoms, template, targets)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      INTEGER, INTENT(IN)                                :: method
      INTEGER, DIMENSION(:), INTENT(IN)                  :: atoms
      TYPE(cp_fm_type), INTENT(IN)                       :: template
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: targets

      INTEGER                                            :: i, j, k, nt, spin
      INTEGER, ALLOCATABLE                               :: nao(:), sizes(:)
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: coeff
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: mao
      TYPE(gto_basis_set_type), POINTER                  :: ref
      TYPE(iao_env_type)                                 :: iao
      TYPE(particle_type), DIMENSION(:), POINTER         :: particles
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: kinds
      TYPE(qs_ks_env_type), POINTER                      :: ks

      CALL get_qs_env(qs_env, qs_kind_set=kinds, ks_env=ks)
      CALL get_ks_env(ks, particle_set=particles)
      ALLOCATE (sizes(SIZE(particles)), nao(SIZE(particles)))
      IF (method == mao_projection) THEN
         CALL get_particle_set(particles, kinds, nmao=sizes, nsgf=nao)
         IF (ANY(sizes < 1 .OR. sizes > nao)) THEN
            CPABORT("Specify a valid MAO count for every KIND.")
         END IF
         NULLIFY (mao)
         CALL mao_generate_basis(qs_env, mao)
         ALLOCATE (coeff(SIZE(mao)))
         DO spin = 1, SIZE(mao)
            CALL cp_fm_create(coeff(spin), template%matrix_struct, ncol=SUM(sizes))
            CALL copy_dbcsr_to_fm(mao(spin)%matrix, coeff(spin))
         END DO
         CALL dbcsr_deallocate_matrix_set(mao)
      ELSE
         CALL iao_set_default(iao)
         iao%do_iao = .TRUE.
         iao%eps_occ = 1.e-8_dp
         iao%eps_svd = 1.e-10_dp
         CALL iao_wfn_analysis(qs_env, iao, -1, c_iao_coef=coeff)
         DO i = 1, SIZE(particles)
            CALL get_atomic_kind(particles(i)%atomic_kind, kind_number=k)
            NULLIFY (ref)
            CALL get_qs_kind(kinds(k), basis_type="MIN", basis_set=ref)
            sizes(i) = ref%nsgf
         END DO
      END IF

      nt = SUM(sizes(atoms))
      ALLOCATE (targets(SIZE(coeff)))
      DO spin = 1, SIZE(coeff)
         CALL cp_fm_create(targets(spin), template%matrix_struct, ncol=nt)
         j = 1
         DO i = 1, SIZE(atoms)
            k = atoms(i)
            CALL cp_fm_to_fm(coeff(spin), targets(spin), sizes(k), SUM(sizes(:k - 1)) + 1, j)
            j = j + sizes(k)
         END DO
      END DO
      CALL cp_fm_release(coeff)
   END SUBROUTINE atomic_targets

END MODULE qs_active_space_projection
