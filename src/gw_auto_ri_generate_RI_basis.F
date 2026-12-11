!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Automatic RI basis set optimization for molecular and periodic GW.
!> \par History
!>      09.2026 created [Jan Wilhelm]
! **************************************************************************************************
MODULE gw_auto_ri_generate_RI_basis
   USE ai_contraction_sphi,             ONLY: ab_contract,&
                                              abc_contract
   USE atomic_kind_types,               ONLY: atomic_kind_type,&
                                              get_atomic_kind_set
   USE auto_basis,                      ONLY: create_ri_aux_basis_set
   USE aux_basis_set,                   ONLY: create_aux_basis
   USE basis_set_container_types,       ONLY: add_basis_set_to_container
   USE basis_set_types,                 ONLY: deallocate_gto_basis_set,&
                                              get_gto_basis_set,&
                                              gto_basis_set_p_type,&
                                              gto_basis_set_type,&
                                              init_orb_basis_set,&
                                              sort_gto_basis_set
   USE constants_operator,              ONLY: operator_coulomb,&
                                              operator_truncated,&
                                              operator_verfc
   USE coulomb_integral_interface,      ONLY: compute_coulomb_2c,&
                                              compute_coulomb_3c,&
                                              coulomb_integral_cleanup,&
                                              coulomb_integral_context_type,&
                                              coulomb_integral_init,&
                                              coulomb_operator_type
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_create, dbcsr_distribution_get, dbcsr_distribution_new, dbcsr_distribution_release, &
        dbcsr_distribution_type, dbcsr_finalize, dbcsr_put_block, dbcsr_release, dbcsr_type, &
        dbcsr_type_symmetric
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm
   USE cp_fm_basic_linalg,              ONLY: cp_fm_column_scale,&
                                              cp_fm_syrk,&
                                              cp_fm_uplo_to_full
   USE cp_fm_diag,                      ONLY: cp_fm_geeig
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_info,&
                                              cp_fm_release,&
                                              cp_fm_type
   USE generic_os_integrals,            ONLY: int_operators_r12_ab_os
   USE gw_ri_rs_kp_lattice,             ONLY: owned_mo_coefficients
   USE gw_utils_fm,                     ONLY: regularized_inverse_eigenvalues
   USE ieee_arithmetic,                 ONLY: ieee_is_finite
   USE input_constants,                 ONLY: do_potential_coulomb,&
                                              do_potential_short,&
                                              do_potential_truncated,&
                                              ri_rs_kp,&
                                              tensor_kp
   USE input_section_types,             ONLY: section_vals_val_get
   USE integral_library_types,          ONLY: active_integral_library,&
                                              coulomb_operator_type,&
                                              library_libint
   USE kinds,                           ONLY: default_string_length,&
                                              dp
   USE libint_wrapper,                  ONLY: libint_max_am
   USE local_gemm_api,                  ONLY: LOCAL_GEMM_PU_HOST,&
                                              local_gemm_ctxt_type
   USE machine,                         ONLY: m_walltime
   USE mathconstants,                   ONLY: pi,&
                                              z_zero
   USE mathlib,                         ONLY: diamat_all
   USE message_passing,                 ONLY: mp_para_env_type
   USE orbital_pointers,                ONLY: init_orbital_pointers,&
                                              ncoset
   USE orbital_transformation_matrices, ONLY: init_spherical_harmonics
   USE post_scf_bandstructure_types,    ONLY: finite_temperature,&
                                              post_scf_bandstructure_type,&
                                              zero_temperature
   USE post_scf_bandstructure_utils,    ONLY: orbital_occupation
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              qs_kind_type
   USE r12_fundamentals,                ONLY: r12_fundamentals_init
   USE util,                            ONLY: sort
#include "base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'gw_auto_ri_generate_RI_basis'

   ! Numerical cutoff for the reference M_PQ eigenspace and ε of the smooth inverse of the final M_pq.
   REAL(KIND=dp), PARAMETER :: reference_M_eigenval_threshold = 1.0E-10_dp
   REAL(KIND=dp), PARAMETER :: optimized_M_regularization = 1.0E-6_dp
   ! Discard null target directions and reject non-positive-semidefinite M_PQ or B_PQ spectra.
   REAL(KIND=dp), PARAMETER :: relative_target_eigenval_threshold = 1.0E-12_dp
   REAL(KIND=dp), PARAMETER :: negative_eigenval_tolerance = 1.0E-10_dp
   REAL(KIND=dp), PARAMETER :: conditioned_negative_eigenval_tolerance = SQRT(EPSILON(1.0_dp))
   ! Largest accepted deviation of the periodic AA metric from the identity after refinement.
   REAL(KIND=dp), PARAMETER :: eps_metric_defect = 1.0E-7_dp
   ! Target eigenvalues that agree to this relative tolerance belong to one degenerate multiplet
   ! (site symmetry of an atom, symmetry-equivalent atoms); a multiplet is kept as a whole.
   REAL(KIND=dp), PARAMETER :: degenerate_eigenval_tolerance = 1.0E-6_dp
   ! Third index of the k-summed AA density matrices of the periodic AUTO_RI target
   INTEGER, PARAMETER :: d_empty_energy_weighted = 2, d_frontier = 4, d_occ = 3, d_occ_energy_weighted = 1

   PUBLIC :: create_auto_ri_reference_pool, generate_auto_ri_basis

CONTAINS

!**************************************************************************************************!
! The full derivation of the AUTO_RI algorithm will be published separately.                       !
!                                                                                                  !
! The equations below define the notation used throughout this automatic RI basis optimizer.       !
!                                                                                                  !
! The RI scalar product uses the truncated Coulomb operator:                                       !
!                                                                                                  !
! (f|g) = ∫dr∫dr' f(r) V_rc(r-r') g(r').                                                     (1)   !
!                                                                                                  !
! For the RI basis-set optimization, we consider orbital-product densities formed by               !
! AOs on the same atom A:                                                                           !
!                                                                                                  !
! ρ_mn^AA(r) = Σ_{μ∈A} Σ_{ν∈A} C_μm C_νn ϕ_μ(r) ϕ_ν(r).                                      (2)   !
!                                                                                                  !
! The atom-local correlation target B_PQ^{A,C} mimics contributions to the density response χ,     !
! and the exchange target B_PQ^{A,X} mimics contributions to the exchange self-energy:             !
!                                                                                                  !
! B_PQ^{A,C} = (1/N_C^A) Σ_ia^oe w_ia (φ_P^A|ρ_ia^AA)(ρ_ia^AA|φ_Q^A).                        (3)   !
!                                                                                                  !
! B_PQ^{A,X} = (1/N_X^A) Σ_{n∈W_occ} Σ_i^occ (φ_P^A|ρ_ni^AA)(ρ_ni^AA|φ_Q^A).                 (4)   !
!                                                                                                  !
! W_occ = [ε_HOMO-E_occ, ε_LUMO+E_emp]. For GW, E_occ = E_emp = OCC_EMPTY_FRONTIER_ORBITAL_WINDOW. !
!                                                                                                  !
! RI-RS RPA with k-points: the total energy E^DFT - E^xc + E^EXX + E_c^RPA contains the            !
! exact-exchange energy E^EXX, a sum over all pairs of occupied orbitals. In Eq. (4), n then runs  !
! over all occupied orbitals instead of the orbitals of W_occ.                                     !
!                                                                                                  !
! When an RT-BSE follows the GW, a third matrix mimics the products of two empty orbitals in       !
! the screened exchange -(ij|W|ab) of the BSE kernel; B^A in Eq. (6) then also contains it:        !
!                                                                                                  !
! B_PQ^{A,E} = (1/N_E^A) Σ_{a,b∈W_emp} (φ_P^A|ρ_ab^AA)(ρ_ab^AA|φ_Q^A).                      (4a)   !
!                                                                                                  !
! W_emp = [ε_LUMO, ε_LUMO+E_emp] contains both empty orbitals a and b. With an RT-BSE,             !
! E_occ = MAX(OCC_EMPTY_FRONTIER_ORBITAL_WINDOW, RTBSE%ENERGY_CUTOFF_OCC) and                      !
! E_emp = MAX(OCC_EMPTY_FRONTIER_ORBITAL_WINDOW, RTBSE%ENERGY_CUTOFF_EMPTY) in Eqs. (4), (4a);     !
! a non-positive RT-BSE cutoff (no truncation in the RT-BSE) includes all orbitals.                !
!                                                                                                  !
! Here w_ia gives larger weight to frontier-orbital products close to the HOMO and LUMO:           !
!                                                                                                  !
! w_ia = 1/(|ε_i-E_F| |ε_a-E_F|),   E_F = (ε_HOMO+ε_LUMO)/2.                                 (5)   !
!                                                                                                  !
! Diagonalizing B^A = B^{A,C}+B^{A,X} identifies the most important atom-local RI functions        !
! that we use in the optimized RI basis set. The contraction coefficients U_Pp^A [see Eq. (7)]     !
! used for optimized RI basis functions are obtained from the eigenvalue problem                   !
!                                                                                                  !
! B^A U^A = M^A U^A λ^A,   Σ_Q B_PQ^A U_Qp^A = λ_p^A Σ_Q M_PQ^A U_Qp^A.                      (6)   !
!                                                                                                  !
! The eigenvectors with the largest eigenvalues are the contracted RI functions φ_p^A(r)           !
! used for the optimized RI basis set:                                                             !
!                                                                                                  !
! φ_p^A(r) = Σ_P U_Pp^A φ_P^A(r).                                                            (7)   !
!                                                                                                  !
! Molecular and periodic GW retain only the atom-local AA contractions in Eq. (7).                 !
! The requested optimized size is distributed among atoms using their target eigenvalues.         !
!                                                                                                  !
! The retained size can be smaller only when B^A or M^A has fewer numerically non-null modes.      !
!                                                                                                  !
!**************************************************************************************************!

! **************************************************************************************************
!> \brief Selects molecular or periodic atom-local AA RI-basis optimization.
!> \param qs_env Quickstep environment needed by the molecular RI metric.
!> \param bs_env Band-structure environment containing GW parameters.
! **************************************************************************************************
   SUBROUTINE generate_auto_ri_basis(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      IF (bs_env%do_periodic) THEN
         CALL generate_auto_ri_basis_periodic(bs_env)
      ELSE
         CALL generate_auto_ri_basis_molecular(qs_env, bs_env)
      END IF

   END SUBROUTINE generate_auto_ri_basis

! **************************************************************************************************
!> \brief Reference RI pool of AUTO_RI. Kinds without a user-given RI_AUX basis get an automatic pool
!>        that starts at the level of the default automatic RI_AUX basis and is enlarged level by level
!>        until it holds at least 1.5 times the requested number NINT(RI_AO_RATIO*N_AO) of RI functions,
!>        or until a denser pool would make the atom-local RI metric numerically indefinite.
!> \param qs_env ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE create_auto_ri_reference_pool(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'create_auto_ri_reference_pool'

      INTEGER                                            :: handle, ikind, n_AO, n_pool, &
                                                            n_RI_requested, nkind, nsgf, &
                                                            pool_level, sort_basis
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: natom_of_kind
      LOGICAL                                            :: kind_pool_unusable, largest_pool, &
                                                            pool_unusable
      LOGICAL, ALLOCATABLE, DIMENSION(:)                 :: ri_aux_given
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(gto_basis_set_p_type), ALLOCATABLE, &
         DIMENSION(:)                                    :: pool_basis
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, atomic_kind_set=atomic_kind_set, qs_kind_set=qs_kind_set, &
                      nkind=nkind, dft_control=dft_control)
      CALL section_vals_val_get(qs_env%input, "DFT%SORT_BASIS", i_val=sort_basis)
      CALL get_atomic_kind_set(atomic_kind_set, natom_of_kind=natom_of_kind)
      ALLOCATE (pool_basis(nkind), ri_aux_given(nkind))
      n_AO = 0
      DO ikind = 1, nkind
         CALL get_qs_kind(qs_kind_set(ikind), nsgf=nsgf, basis_type="ORB")
         n_AO = n_AO + natom_of_kind(ikind)*nsgf
         NULLIFY (pool_basis(ikind)%gto_basis_set)
         CALL get_qs_kind(qs_kind_set(ikind), basis_set=pool_basis(ikind)%gto_basis_set, &
                          basis_type="RI_AUX")
         ri_aux_given(ikind) = ASSOCIATED(pool_basis(ikind)%gto_basis_set)
      END DO
      n_RI_requested = NINT(bs_env%auto_ri%ri_ao_ratio*REAL(n_AO, dp))

      pool_level = dft_control%auto_basis_ri_aux
      largest_pool = .FALSE.
      DO
         n_pool = 0
         pool_unusable = .FALSE.
         DO ikind = 1, nkind
            IF (.NOT. ri_aux_given(ikind)) THEN
               NULLIFY (pool_basis(ikind)%gto_basis_set)
               CALL create_uncontracted_RI_pool(pool_basis(ikind)%gto_basis_set, qs_kind_set(ikind), &
                                                pool_level, sort_basis)
               pool_basis(ikind)%gto_basis_set%norm_type = 2
               CALL init_orb_basis_set(pool_basis(ikind)%gto_basis_set)
               CALL get_qs_kind(qs_kind_set(ikind), basis_set=orb_basis, basis_type="ORB")
               kind_pool_unusable = reference_RI_metric_is_indefinite( &
                                    bs_env, orb_basis, pool_basis(ikind)%gto_basis_set)
               pool_unusable = pool_unusable .OR. kind_pool_unusable
               IF (kind_pool_unusable) CYCLE
            END IF
            CALL get_gto_basis_set(pool_basis(ikind)%gto_basis_set, nsgf=nsgf)
            n_pool = n_pool + natom_of_kind(ikind)*nsgf
         END DO
         ! A denser pool would make the atom-local RI metric numerically indefinite: rebuild the previous
         ! pool, the largest usable one, and keep it.
         IF (pool_unusable) THEN
            CPASSERT(pool_level > 0)
            largest_pool = .TRUE.
         ELSE IF (2*n_pool >= 3*n_RI_requested .OR. ALL(ri_aux_given) .OR. largest_pool) THEN
            EXIT
         END IF
         DO ikind = 1, nkind
            IF (.NOT. ri_aux_given(ikind) .AND. ASSOCIATED(pool_basis(ikind)%gto_basis_set)) THEN
               CALL deallocate_gto_basis_set(pool_basis(ikind)%gto_basis_set)
            END IF
         END DO
         IF (pool_unusable) THEN
            pool_level = pool_level - 1
         ELSE
            pool_level = pool_level + 1
         END IF
      END DO

      DO ikind = 1, nkind
         IF (.NOT. ri_aux_given(ikind)) THEN
            CALL add_basis_set_to_container(qs_kind_set(ikind)%basis_sets, &
                                            pool_basis(ikind)%gto_basis_set, "RI_AUX")
         END IF
      END DO

      IF (bs_env%unit_nr > 0) THEN
         WRITE (bs_env%unit_nr, '(T2,A,T71,I10)') &
            'AUTO_RI| Requested number of RI functions:', n_RI_requested
         WRITE (bs_env%unit_nr, '(T2,A,T71,I10)') &
            'AUTO_RI| Functions in the reference RI pool:', n_pool
      END IF
      IF (n_pool < n_RI_requested) THEN
         CALL cp_warn(__LOCATION__, &
                      "AUTO_RI: the largest usable reference RI pool has fewer functions "// &
                      "than RI_AO_RATIO requests; all functions of the pool are used.")
      END IF
      DEALLOCATE (natom_of_kind, pool_basis, ri_aux_given)

      CALL timestop(handle)

   END SUBROUTINE create_auto_ri_reference_pool

! **************************************************************************************************
!> \brief Reference RI pool of one atomic kind: the automatic RI_AUX basis of level MIN(pool_level, 3)
!>        with every exponent as its own function (no contraction, no summed diffuse function) and
!>        angular momenta up to the libint limit. A level above 3 shrinks the ratio of neighbouring
!>        exponents of every set from b to b^(3/pool_level) over the same exponent range.
!> \param pool_basis ...
!> \param qs_kind ...
!> \param pool_level ...
!> \param sort_basis ...
! **************************************************************************************************
   SUBROUTINE create_uncontracted_RI_pool(pool_basis, qs_kind, pool_level, sort_basis)
      TYPE(gto_basis_set_type), POINTER                  :: pool_basis
      TYPE(qs_kind_type), INTENT(IN)                     :: qs_kind
      INTEGER, INTENT(IN)                                :: pool_level, sort_basis

      CHARACTER(LEN=default_string_length)               :: bsname
      INTEGER                                            :: ipgf, iset, k, maxl, nset, nset_pool
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: lmax_pool, lmin_pool, npgf_dense, &
                                                            npgf_pool
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: nl_pool
      INTEGER, DIMENSION(:), POINTER                     :: lmax, lmin, npgf
      REAL(KIND=dp)                                      :: zmax, zmin
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: zet_pool
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: zet
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis, ri_aux_basis

      ! the largest l of the automatic RI_AUX basis at level 3 is MAX(2*maxl, maxl + 4) (auto_basis.F)
      CALL get_qs_kind(qs_kind, basis_set=orb_basis, basis_type="ORB")
      CALL get_gto_basis_set(orb_basis, maxl=maxl)
      CALL init_orbital_pointers(MAX(libint_max_am, 2*maxl, maxl + 4))

      NULLIFY (ri_aux_basis)
      CALL create_ri_aux_basis_set(ri_aux_basis, qs_kind, MIN(pool_level, 3))
      CALL get_gto_basis_set(ri_aux_basis, name=bsname, nset=nset, lmin=lmin, lmax=lmax, npgf=npgf, &
                             zet=zet)

      ALLOCATE (npgf_dense(nset))
      npgf_dense(:) = 0
      DO iset = 1, nset
         IF (lmin(iset) > libint_max_am) CYCLE
         npgf_dense(iset) = npgf(iset)
         IF (pool_level > 3 .AND. npgf(iset) > 1) THEN
            npgf_dense(iset) = CEILING(REAL((npgf(iset) - 1)*pool_level, dp)/3.0_dp) + 1
         END IF
      END DO

      ! one set per exponent with one function per l
      nset_pool = SUM(npgf_dense)
      ALLOCATE (zet_pool(1, nset_pool), lmin_pool(nset_pool), lmax_pool(nset_pool), &
                npgf_pool(nset_pool), nl_pool(0:libint_max_am, nset_pool))
      npgf_pool(:) = 1
      nl_pool(:, :) = 0
      k = 0
      DO iset = 1, nset
         zmin = MINVAL(zet(1:npgf(iset), iset))
         zmax = MAXVAL(zet(1:npgf(iset), iset))
         DO ipgf = 1, npgf_dense(iset)
            k = k + 1
            IF (npgf_dense(iset) > npgf(iset)) THEN
               zet_pool(1, k) = zmin*(zmax/zmin)**(3.0_dp*REAL(ipgf - 1, dp)/ &
                                                   REAL(pool_level*(npgf(iset) - 1), dp))
            ELSE
               zet_pool(1, k) = zet(ipgf, iset)
            END IF
            lmin_pool(k) = lmin(iset)
            lmax_pool(k) = MIN(lmax(iset), libint_max_am)
            nl_pool(lmin_pool(k):lmax_pool(k), k) = 1
         END DO
      END DO
      CALL deallocate_gto_basis_set(ri_aux_basis)

      CALL create_aux_basis(pool_basis, bsname, nset_pool, lmin_pool, lmax_pool, nl_pool, npgf_pool, &
                            zet_pool)
      CALL sort_gto_basis_set(pool_basis, sort_basis)

      DEALLOCATE (lmax_pool, lmin_pool, nl_pool, npgf_dense, npgf_pool, zet_pool)

   END SUBROUTINE create_uncontracted_RI_pool

! **************************************************************************************************
!> \brief Optimizes the molecular AA basis and computes its M⁻¹ and V using Eqs. (1)-(7).
!> \param qs_env ...
!> \param bs_env Band-structure environment containing GW parameters.
! **************************************************************************************************
   SUBROUTINE generate_auto_ri_basis_molecular(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'generate_auto_ri_basis_molecular'

      INTEGER                                            :: handle
      REAL(KIND=dp)                                      :: time_start
      REAL(KIND=dp), ALLOCATABLE                         :: U_Pp_A(:, :, :)

      CALL timeset(routineN, handle)

      CPASSERT(.NOT. bs_env%do_periodic)
      time_start = m_walltime()

      ! Compute AA matrices B^{AA,C}, B^{AA,X}, B^{AA,E} (RT-BSE only) and contraction
      ! U_Pp^A in Eqs. (3)-(7).
      CALL compute_AA_optimized_RI_basis(bs_env, U_Pp_A)

      CALL store_AA_basis(bs_env, U_Pp_A)
      DEALLOCATE (U_Pp_A)

      ! Form M⁻¹ and V in the optimized molecular RI basis.
      CALL compute_M_pq_inv_and_V_pq_molecular(qs_env, bs_env)

      ! Print the optimized RI basis dimension and total optimization time.
      CALL print_auto_ri_summary(bs_env, time_start)

      CALL timestop(handle)

   END SUBROUTINE generate_auto_ri_basis_molecular

! **************************************************************************************************
!> \brief Optimizes atom-local AA contractions for periodic GW using Eqs. (1)-(7).
!> \param bs_env Band-structure environment containing GW parameters.
! **************************************************************************************************
   SUBROUTINE generate_auto_ri_basis_periodic(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'generate_auto_ri_basis_periodic'

      INTEGER                                            :: handle, iatom
      INTEGER, ALLOCATABLE                               :: kind_of_atom(:)
      REAL(KIND=dp)                                      :: time_start
      REAL(KIND=dp), ALLOCATABLE                         :: U_Pp_A(:, :, :)

      CALL timeset(routineN, handle)

      CPASSERT(bs_env%do_periodic)
      time_start = m_walltime()

      IF (bs_env%ri_rs%use_grid_and_ri_of_first_geometry) THEN
         ! RI_RS_RPA, later geometries of an MD or optimisation: contraction U_Pp^A of the first
         ! geometry (of this run or of RESTART_FILE_NAME); the integrals of the RI metric still
         ! need their tables
         CALL get_atomic_kind_set(atomic_kind_set=bs_env%ri_rs%atomic_kind_set, &
                                  kind_of=kind_of_atom)
         IF (.NOT. ALLOCATED(bs_env%auto_ri%U_Pp_atom)) THEN
            CPABORT("RESTART_FILE_NAME: the file was written without AUTO_RI")
         END IF
         DO iatom = 1, bs_env%n_atom
            IF (bs_env%auto_ri%sizes_ref_RI(iatom) /= &
                bs_env%basis_set_RI(kind_of_atom(iatom))%gto_basis_set%nsgf) THEN
               CPABORT("AUTO_RI contraction: other RI reference basis")
            END IF
         END DO
         CALL initialize_auto_ri_integrals(bs_env)
         IF (bs_env%unit_nr > 0) WRITE (bs_env%unit_nr, '(T2,A)') &
            'AUTO_RI| Contraction of the RI basis of the first geometry'
      ELSE
         ! Compute AA target matrices B^{AA,C}, B^{AA,X} and contraction U_Pp^A in Eqs. (3)-(7).
         CALL compute_AA_optimized_RI_basis(bs_env, U_Pp_A)
         CALL store_AA_basis(bs_env, U_Pp_A)
         DEALLOCATE (U_Pp_A)
      END IF

      ! Activate AA basis sizes; q-dependent M⁻¹ and V are built in the periodic GW driver.
      CALL set_optimized_RI_basis_sizes(bs_env)

      ! Print the optimized RI basis dimension and total optimization time.
      CALL print_auto_ri_summary(bs_env, time_start)

      CALL timestop(handle)

   END SUBROUTINE generate_auto_ri_basis_periodic

! **************************************************************************************************
!> \brief Computes the atom-local contraction coefficients U^A from Eqs. (3)-(7):
!>
!>          B_PQ^{A,C} = (1/N_C^A) Σ_ia^oe w_ia (φ_P^A|ρ_ia^AA)(ρ_ia^AA|φ_Q^A),         (3)
!>
!>          B_PQ^{A,X} = (1/N_X^A) Σ_{n∈W_occ} Σ_i^occ (φ_P^A|ρ_ni^AA)(ρ_ni^AA|φ_Q^A),  (4)
!>
!>          B_PQ^{A,E} = (1/N_E^A) Σ_{a,b∈W_emp} (φ_P^A|ρ_ab^AA)(ρ_ab^AA|φ_Q^A),      (4a)
!>          only when an RT-BSE follows,
!>
!>          W_occ = [ε_HOMO-E_occ, ε_LUMO+E_emp],  W_emp = [ε_LUMO, ε_LUMO+E_emp],
!>          E_occ = auto_ri%energy_window_below_homo,  E_emp = auto_ri%energy_window_above_lumo,
!>
!>          w_ia = 1/(|ε_i-E_F| |ε_a-E_F|),  E_F = (ε_HOMO+ε_LUMO)/2,                   (5)
!>
!>          B^A U^A = M^A U^A λ^A,                                                      (6)
!>
!>          Contracted RI basis functions for optimized RI basis:
!>
!>          φ_p^A(r) = Σ_P U_Pp^A φ_P^A(r).                                             (7)
!>
!> \param bs_env ...
!> \param U_Pp_A temporary atom-local contraction coefficients
! **************************************************************************************************
   SUBROUTINE compute_AA_optimized_RI_basis(bs_env, U_Pp_A)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: U_Pp_A(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_AA_optimized_RI_basis'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: coefficients(:, :, :, :), &
                                                            density(:, :, :, :), &
                                                            density_owned(:, :, :, :, :)
      INTEGER :: handle, iatom, ikind, iowned, max_nAO_kind, max_nRI_kind, n_owned, nAO_kind, &
         natom, nkind, nkp, nRI_kind, RI_size_opt_AA_requested, root_rank
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: kind_of_atom, sizes_opt_RI_AA
      REAL(KIND=dp)                                      :: target_norm
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eigenval
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: B_PQ, eigenval_AA, M_PQ, U_Pp_A_atom, &
                                                            X_Pi
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: M_PQ_by_kind
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :, :)  :: Int_3c

      CALL timeset(routineN, handle)

      ! Determine reference dimensions and the number of AA RI functions (i.e. number of
      ! eigenvectors U_Pp^A used for RI-basis contractions).
      CALL initialize_AA_optimization(bs_env, kind_of_atom, natom, nkind, &
                                      max_nRI_kind, RI_size_opt_AA_requested)
      ALLOCATE (eigenval_AA(max_nRI_kind, natom), source=0.0_dp)
      ALLOCATE (sizes_opt_RI_AA(natom))

      CALL initialize_auto_ri_integrals(bs_env)
      max_nAO_kind = MAXVAL(bs_env%sizes_AO)
      ALLOCATE (U_Pp_A(max_nRI_kind, max_nRI_kind, natom), &
                M_PQ_by_kind(max_nRI_kind, max_nRI_kind, nkind), source=0.0_dp)
      ALLOCATE (Int_3c(max_nAO_kind, max_nAO_kind, max_nRI_kind, nkind), source=0.0_dp)

      ! The few atom-kind integral blocks are inexpensive; compute them on every rank.
      DO ikind = 1, nkind
         nAO_kind = bs_env%basis_set_AO(ikind)%gto_basis_set%nsgf
         nRI_kind = bs_env%basis_set_RI(ikind)%gto_basis_set%nsgf
         CALL compute_int_3c( &
            ao_basis=bs_env%basis_set_AO(ikind)%gto_basis_set, &
            ri_basis=bs_env%basis_set_RI(ikind)%gto_basis_set, &
            potential=bs_env%ri_metric, M_PQ=M_PQ, &
            Int_3c=Int_3c(1:nAO_kind, 1:nAO_kind, 1:nRI_kind, ikind))
         ! Full-k RI-RS applies REGULARIZATION_RI as an eigenvalue cutoff during inversion.
         IF (bs_env%gw_implementation /= ri_rs_kp) THEN
            CALL add_RI_metric_regularization(bs_env%basis_set_RI(ikind)%gto_basis_set, &
                                              bs_env%regularization_RI, M_PQ)
         END IF
         M_PQ_by_kind(1:nRI_kind, 1:nRI_kind, ikind) = M_PQ
         DEALLOCATE (M_PQ)
      END DO

      IF (bs_env%do_periodic) THEN
         nkp = bs_env%nkp_scf_desymm
         CPASSERT(nkp > 0)
         CPASSERT(ALLOCATED(bs_env%cfm_mo_coeff_kp))
         CPASSERT(SIZE(bs_env%cfm_mo_coeff_kp, 1) >= nkp)
         CALL owned_mo_coefficients(bs_env, bs_env%cfm_mo_coeff_kp(:nkp, :), coefficients)
      END IF

      IF (bs_env%do_periodic) THEN
         ! Sum the AA density matrices of every atom over k onto the rank that owns the atom first, so
         ! that the owners then form their targets and solve Eq. (6) at the same time
         n_owned = COUNT([(MODULO(iatom - 1, bs_env%para_env%num_pe) == bs_env%para_env%mepos, iatom=1, natom)])
         ALLOCATE (density_owned(max_nAO_kind, max_nAO_kind, 4, bs_env%n_spin, MAX(n_owned, 1)))
         iowned = 0
         DO iatom = 1, natom
            root_rank = MODULO(iatom - 1, bs_env%para_env%num_pe)
            CALL sum_AA_density_matrices_over_k(bs_env, iatom, root_rank, coefficients, density)
            IF (root_rank == bs_env%para_env%mepos) THEN
               iowned = iowned + 1
               density_owned(1:bs_env%sizes_AO(iatom), 1:bs_env%sizes_AO(iatom), :, :, iowned) = density
            END IF
            DEALLOCATE (density)
         END DO
         DEALLOCATE (coefficients)
      END IF

      bs_env%auto_ri%sizes_opt_RI = 0
      iowned = 0
      DO iatom = 1, natom
         root_rank = MODULO(iatom - 1, bs_env%para_env%num_pe)
         ikind = kind_of_atom(iatom)
         nRI_kind = bs_env%basis_set_RI(ikind)%gto_basis_set%nsgf
         nAO_kind = bs_env%sizes_AO(iatom)
         IF (bs_env%do_periodic) THEN
            IF (root_rank /= bs_env%para_env%mepos) CYCLE
            iowned = iowned + 1
            ! Eqs. (3)-(5): form B^{A,C}, B^{A,X}, and their weighted sum B^A.
            CALL compute_B_ij_AA_kaveraged(bs_env, density_owned(1:nAO_kind, 1:nAO_kind, :, :, iowned), &
                                           Int_3c(1:nAO_kind, 1:nAO_kind, 1:nRI_kind, ikind), &
                                           M_PQ_by_kind(1:nRI_kind, 1:nRI_kind, ikind), B_PQ, target_norm, X_Pi)
            ! Eq. (6): solve B^A U^A = M^A U^A λ^A.
            CALL solve_AA_eigenproblem_periodic(M_PQ_by_kind(1:nRI_kind, 1:nRI_kind, ikind), &
                                                X_Pi, B_PQ, target_norm, U_Pp_A_atom, eigenval)
            DEALLOCATE (X_Pi)
         ELSE
            ALLOCATE (M_PQ(nRI_kind, nRI_kind))
            M_PQ(:, :) = M_PQ_by_kind(1:nRI_kind, 1:nRI_kind, ikind)
            ! Eqs. (3)-(5): form B^{A,C}, B^{A,X}, and their weighted sum B^A.
            CALL compute_B_PQ_AA(bs_env, iatom, root_rank, &
                                 Int_3c(1:nAO_kind, 1:nAO_kind, 1:nRI_kind, ikind), &
                                 M_PQ, B_PQ, target_norm)
            DEALLOCATE (M_PQ)
            IF (root_rank /= bs_env%para_env%mepos) THEN
               IF (ALLOCATED(B_PQ)) DEALLOCATE (B_PQ)
               CYCLE
            END IF
            ! Eq. (6): solve B^A U^A = M^A U^A λ^A.
            CALL solve_AA_eigenproblem(M_PQ_by_kind(1:nRI_kind, 1:nRI_kind, ikind), &
                                       B_PQ, target_norm, U_Pp_A_atom, eigenval)
         END IF
         eigenval_AA(1:SIZE(U_Pp_A_atom, 2), iatom) = eigenval(1:SIZE(U_Pp_A_atom, 2))
         bs_env%auto_ri%sizes_opt_RI(iatom) = SIZE(U_Pp_A_atom, 2)
         U_Pp_A(1:SIZE(U_Pp_A_atom, 1), 1:SIZE(U_Pp_A_atom, 2), iatom) = U_Pp_A_atom
         DEALLOCATE (U_Pp_A_atom, eigenval, B_PQ)
      END DO
      IF (ALLOCATED(density_owned)) DEALLOCATE (density_owned)
      CALL bs_env%para_env%sum(bs_env%auto_ri%sizes_opt_RI)
      CALL bs_env%para_env%sum(U_Pp_A)
      CALL bs_env%para_env%sum(eigenval_AA)
      IF (bs_env%do_periodic) THEN
         CALL select_RI_sizes_periodic(eigenval_AA, RI_size_opt_AA_requested, 1, sizes_opt_RI_AA)
      ELSE
         CALL select_RI_sizes(eigenval_AA, RI_size_opt_AA_requested, 1, sizes_opt_RI_AA)
      END IF
      bs_env%auto_ri%sizes_opt_RI(:) = sizes_opt_RI_AA
      DO iatom = 1, natom
         U_Pp_A(:, sizes_opt_RI_AA(iatom) + 1:, iatom) = 0.0_dp
      END DO
      DEALLOCATE (Int_3c, M_PQ_by_kind)

      CALL timestop(handle)

   END SUBROUTINE compute_AA_optimized_RI_basis

! **************************************************************************************************
!> \brief Initializes dimensions for the atom-local AA optimization.
!>
!>        Distributes the full requested RI dimension among atom-local contractions.
!> \param bs_env ...
!> \param kind_of_atom ...
!> \param natom ...
!> \param nkind ...
!> \param max_nRI_kind ...
!> \param RI_size_opt_AA_requested ...
! **************************************************************************************************
   SUBROUTINE initialize_AA_optimization(bs_env, kind_of_atom, &
                                         natom, nkind, max_nRI_kind, &
                                         RI_size_opt_AA_requested)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: kind_of_atom(:)
      INTEGER, INTENT(OUT)                               :: natom, nkind, max_nRI_kind, &
                                                            RI_size_opt_AA_requested

      CHARACTER(LEN=*), PARAMETER :: routineN = 'initialize_AA_optimization'

      INTEGER                                            :: handle, ikind, nAO_total, nRI_reference, &
                                                            RI_size_requested
      INTEGER, ALLOCATABLE                               :: sizes_ref_RI_by_kind(:)

      CALL timeset(routineN, handle)

      natom = bs_env%n_atom
      CPASSERT(ASSOCIATED(bs_env%ri_rs%atomic_kind_set))
      CPASSERT(ASSOCIATED(bs_env%ri_rs%particle_set))
      CPASSERT(ASSOCIATED(bs_env%para_env) .AND. natom > 0)
      CPASSERT(ALLOCATED(bs_env%basis_set_AO))
      CPASSERT(ALLOCATED(bs_env%basis_set_RI))
      nkind = SIZE(bs_env%basis_set_RI)
      CPASSERT(nkind > 0)
      CPASSERT(SIZE(bs_env%basis_set_AO) == nkind)
      CPASSERT(bs_env%do_gw_ri_rs)
      IF (bs_env%do_periodic .AND. &
          bs_env%gw_implementation /= ri_rs_kp) THEN
         CPABORT("Periodic AUTO_RI requires RI_RS_KP")
      END IF

      CPASSERT(bs_env%gw_implementation /= tensor_kp)

      CALL get_atomic_kind_set(atomic_kind_set=bs_env%ri_rs%atomic_kind_set, &
                               kind_of=kind_of_atom)
      ALLOCATE (bs_env%auto_ri%sizes_opt_RI(natom))
      ALLOCATE (sizes_ref_RI_by_kind(nkind))
      DO ikind = 1, nkind
         CPASSERT(ASSOCIATED(bs_env%basis_set_AO(ikind)%gto_basis_set))
         CPASSERT(ASSOCIATED(bs_env%basis_set_RI(ikind)%gto_basis_set))
         sizes_ref_RI_by_kind(ikind) = bs_env%basis_set_RI(ikind)%gto_basis_set%nsgf
      END DO
      max_nRI_kind = MAXVAL(sizes_ref_RI_by_kind)
      ALLOCATE (bs_env%auto_ri%sizes_ref_RI(natom))
      bs_env%auto_ri%sizes_ref_RI(:) = sizes_ref_RI_by_kind(kind_of_atom)
      nAO_total = SUM(bs_env%sizes_AO)
      nRI_reference = SUM(bs_env%auto_ri%sizes_ref_RI)
      CPASSERT(nAO_total > 0 .AND. nRI_reference > 0)
      RI_size_requested = NINT(bs_env%auto_ri%ri_ao_ratio*REAL(nAO_total, dp))
      IF (bs_env%do_periodic) THEN
         IF (RI_size_requested < natom) THEN
            CPABORT("AUTO_RI RI_AO_RATIO requests fewer RI functions than atoms")
         END IF
         RI_size_opt_AA_requested = MIN(RI_size_requested, nRI_reference)
      ELSE
         RI_size_opt_AA_requested = MAX(natom, MIN(RI_size_requested, nRI_reference))
      END IF
      DEALLOCATE (sizes_ref_RI_by_kind)

      CALL timestop(handle)

   END SUBROUTINE initialize_AA_optimization

!> \brief Sets the RI-RS block sizes to the optimized RI basis dimensions.
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE set_optimized_RI_basis_sizes(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'set_optimized_RI_basis_sizes'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      bs_env%sizes_RI(:) = bs_env%auto_ri%sizes_opt_RI
      bs_env%auto_ri%ready = .TRUE.

      CALL timestop(handle)

   END SUBROUTINE set_optimized_RI_basis_sizes

! **************************************************************************************************
!> \brief Prints the optimized RI basis size and total optimization time.
!> \param bs_env ...
!> \param time_start ...
! **************************************************************************************************
   SUBROUTINE print_auto_ri_summary(bs_env, time_start)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: time_start

      CHARACTER(LEN=*), PARAMETER :: routineN = 'print_auto_ri_summary'

      INTEGER                                            :: handle, RI_size_optimized, &
                                                            RI_size_requested, unit_nr
      REAL(KIND=dp)                                      :: elapsed

      CALL timeset(routineN, handle)

      RI_size_optimized = SUM(bs_env%auto_ri%sizes_opt_RI)
      RI_size_requested = NINT(bs_env%auto_ri%ri_ao_ratio*REAL(SUM(bs_env%sizes_AO), dp))
      IF (RI_size_optimized < RI_size_requested) THEN
         CALL cp_warn(__LOCATION__, &
                      "AUTO_RI: the products of the AO basis functions have fewer numerically "// &
                      "independent directions in the reference RI pool than RI_AO_RATIO requests; "// &
                      "all of them are used.")
      END IF
      elapsed = m_walltime() - time_start
      CALL bs_env%para_env%max(elapsed)
      unit_nr = bs_env%unit_nr
      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(A)') ' '
         WRITE (unit_nr, '(T2,A,T74,I9)') &
            'AUTO_RI| Number of automatic RI functions for χ, ε, W:', RI_size_optimized
         WRITE (unit_nr, '(T2,A,T71,F8.1,A)') &
            'AUTO_RI| Total RI basis optimization time:', elapsed, ' s'
         IF (bs_env%auto_ri%include_empty_empty_products) THEN
            WRITE (unit_nr, '(A)') ' '
            WRITE (unit_nr, '(T2,A)') &
               'AUTO_RI| RT-BSE follows: the RI basis is also optimized for the products', &
               'AUTO_RI| ψ_a(r) ψ_b(r) of two empty orbitals a, b (BSE screened exchange) up to', &
               'AUTO_RI| ε_LUMO + window above LUMO, see "Input: AUTO_RI window above LUMO".', &
               'AUTO_RI| RI basis and GW energies can differ slightly from a GW-only run.'
         END IF
      END IF

      CALL timestop(handle)

   END SUBROUTINE print_auto_ri_summary

! **************************************************************************************************
!> \brief Adds REGULARIZATION_RI to a two-center RI metric matrix (P|Q).
!> \param basis ...
!> \param regularization ...
!> \param M_PQ reference RI metric M_PQ
!> \param offset ...
! **************************************************************************************************
   SUBROUTINE add_RI_metric_regularization(basis, regularization, M_PQ, offset)
      USE basis_set_types, ONLY: gto_basis_set_type
      TYPE(gto_basis_set_type), INTENT(IN)               :: basis
      REAL(KIND=dp), INTENT(IN)                          :: regularization
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: M_PQ
      INTEGER, INTENT(IN), OPTIONAL                      :: offset

      CHARACTER(LEN=*), PARAMETER :: routineN = 'add_RI_metric_regularization'

      INTEGER                                            :: first, handle, i, iset, nset, start
      INTEGER, DIMENSION(:), POINTER                     :: npgf, nsgf_set
      INTEGER, DIMENSION(:, :), POINTER                  :: first_sgf
      REAL(KIND=dp)                                      :: shift
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: zet

      CALL timeset(routineN, handle)

      start = 0
      IF (PRESENT(offset)) start = offset
      CALL get_gto_basis_set(basis, first_sgf=first_sgf, npgf=npgf, nset=nset, &
                             nsgf_set=nsgf_set, zet=zet)
      CPASSERT(start >= 0 .AND. start + basis%nsgf <= SIZE(M_PQ, 1))
      CPASSERT(start + basis%nsgf <= SIZE(M_PQ, 2))
      DO iset = 1, nset
         shift = regularization*MAX(1.0_dp, 1.0_dp/MINVAL(zet(1:npgf(iset), iset)))
         first = start + first_sgf(1, iset)
         DO i = first, first + nsgf_set(iset) - 1
            M_PQ(i, i) = M_PQ(i, i) + shift
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE add_RI_metric_regularization

! **************************************************************************************************
!> \brief Copies atom-local diagonal blocks M^AA from a distributed metric M.
!> \param M_pq_local locally stored entries of the optimized RI metric M_pq
!> \param M_pq_AA_local locally stored entries of the atom-block-diagonal metric
!> \param row_indices global indices of the locally owned rows
!> \param col_indices global indices of the locally owned columns
!> \param sizes_RI optimized RI functions in each atomic matrix block
! **************************************************************************************************
   SUBROUTINE copy_M_pq_AA_blocks(M_pq_local, M_pq_AA_local, row_indices, &
                                  col_indices, sizes_RI)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: M_pq_local
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: M_pq_AA_local
      INTEGER, DIMENSION(:), INTENT(IN)                  :: row_indices, col_indices, sizes_RI

      CHARACTER(LEN=*), PARAMETER :: routineN = 'copy_M_pq_AA_blocks'

      INTEGER                                            :: handle, i, j, last_index
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: block_ends, col_atom, row_atom

      CALL timeset(routineN, handle)

      CPASSERT(SIZE(M_pq_local, 1) == SIZE(row_indices))
      CPASSERT(SIZE(M_pq_local, 2) == SIZE(col_indices))
      CPASSERT(ALL(SHAPE(M_pq_AA_local) == SHAPE(M_pq_local)))
      CPASSERT(SIZE(sizes_RI) > 0 .AND. ALL(sizes_RI > 0))

      ALLOCATE (block_ends(SIZE(sizes_RI)))
      block_ends(1) = sizes_RI(1)
      DO i = 2, SIZE(sizes_RI)
         block_ends(i) = block_ends(i - 1) + sizes_RI(i)
      END DO
      last_index = block_ends(SIZE(block_ends))
      CPASSERT(ALL(row_indices >= 1 .AND. row_indices <= last_index))
      CPASSERT(ALL(col_indices >= 1 .AND. col_indices <= last_index))

      ALLOCATE (row_atom(SIZE(row_indices)), col_atom(SIZE(col_indices)))
      DO i = 1, SIZE(row_indices)
         row_atom(i) = M_pq_index_atom(row_indices(i), block_ends)
      END DO
      DO j = 1, SIZE(col_indices)
         col_atom(j) = M_pq_index_atom(col_indices(j), block_ends)
      END DO

      M_pq_AA_local = 0.0_dp
      DO j = 1, SIZE(col_indices)
         DO i = 1, SIZE(row_indices)
            IF (row_atom(i) == col_atom(j)) THEN
               M_pq_AA_local(i, j) = M_pq_local(i, j)
            END IF
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE copy_M_pq_AA_blocks

! **************************************************************************************************
!> \brief Forms f_i = sqrt(λ_i/(λ_i² + μ²)), μ = ε mean(λ), for the eigenvalues of the RI metric matrix M_PQ:
!>        the square root of the smooth regularized inverse (regularized_inverse_eigenvalues).
!> \param eigenval generalized metric eigenvalues
!> \param factors square roots of the regularized inverse eigenvalues
! **************************************************************************************************
   SUBROUTINE compute_optimized_M_pq_inv_factors(eigenval, factors)
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: eigenval
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: factors

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_optimized_M_pq_inv_factors'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      CPASSERT(MAXVAL(eigenval) > 0.0_dp)
      ! the generalized eigenvalues of two positive definite matrices are positive; MAX removes round-off
      ALLOCATE (factors(SIZE(eigenval)))
      factors(:) = SQRT(MAX(regularized_inverse_eigenvalues(eigenval, optimized_M_regularization), 0.0_dp))

      CALL timestop(handle)

   END SUBROUTINE compute_optimized_M_pq_inv_factors

! **************************************************************************************************
!> \brief Finds the atom owning a global RI metric index.
!> \param global_index global metric index
!> \param block_ends inclusive end index of each consecutive atom block
!> \return atom index
! **************************************************************************************************
   PURE FUNCTION M_pq_index_atom(global_index, block_ends) RESULT(atom_index)
      INTEGER, INTENT(IN)                                :: global_index
      INTEGER, DIMENSION(:), INTENT(IN)                  :: block_ends
      INTEGER                                            :: atom_index

      INTEGER                                            :: high, low, middle

      low = 1
      high = SIZE(block_ends)
      DO WHILE (low < high)
         middle = (low + high)/2
         IF (global_index <= block_ends(middle)) THEN
            high = middle
         ELSE
            low = middle + 1
         END IF
      END DO
      atom_index = low

   END FUNCTION M_pq_index_atom

! **************************************************************************************************
!> \brief Atom-local metric (P|Q) of a reference RI pool, computed as in the AUTO_RI contraction: is it
!>        numerically indefinite (eigenvalue below -negative_eigenval_tolerance times the largest one)?
!>        Dense automatic pools are nearly linearly dependent, and the rounding error of their
!>        orthonormalized primitives then exceeds the eigenvalue cutoff of the reference metric.
!> \param bs_env ...
!> \param ao_basis ...
!> \param ri_basis reference RI pool of one atomic kind
!> \return ...
! **************************************************************************************************
   FUNCTION reference_RI_metric_is_indefinite(bs_env, ao_basis, ri_basis) RESULT(indefinite)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gto_basis_set_type), INTENT(IN)               :: ao_basis, ri_basis
      LOGICAL                                            :: indefinite

      INTEGER                                            :: max_ao_l, max_ri_l, rank
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: M_PQ, X_Pi
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: Int_3c

      ! The pool can reach higher angular momenta than the final RI basis: the truncated-Coulomb
      ! table must cover the RI-RI two-center and AO-AO-RI three-center kernels of the pool.
      IF (bs_env%ri_metric%potential_type == do_potential_truncated) THEN
         max_ao_l = MAXVAL(ao_basis%lmax)
         max_ri_l = MAXVAL(ri_basis%lmax)
         CALL r12_fundamentals_init(MAX(2*max_ri_l + 1, 2*max_ao_l + max_ri_l), bs_env%ri_metric, &
                                    bs_env%para_env)
      END IF
      ALLOCATE (Int_3c(ao_basis%nsgf, ao_basis%nsgf, ri_basis%nsgf))
      CALL compute_int_3c(ao_basis, ri_basis, bs_env%ri_metric, M_PQ, Int_3c)
      IF (bs_env%gw_implementation /= ri_rs_kp) THEN
         CALL add_RI_metric_regularization(ri_basis, bs_env%regularization_RI, M_PQ)
      END IF
      CALL compute_reference_M_PQ_inv_factor(M_PQ, X_Pi, rank, indefinite)

   END FUNCTION reference_RI_metric_is_indefinite

! **************************************************************************************************
!> \brief Computes X=U diag(1/sqrt(λ)) with X^T M X=I.
!>
!>        The columns of X span the non-null eigenspace of the symmetric
!>        two-center RI metric matrix M=U diag(λ) U^T.
!> \param M_PQ ...
!> \param X_Pi ...
!> \param rank ...
!> \param indefinite if present: returns .TRUE. (and no X_Pi) when M has an eigenvalue below
!>        -negative_eigenval_tolerance times the largest one, instead of aborting
! **************************************************************************************************
   SUBROUTINE compute_reference_M_PQ_inv_factor(M_PQ, X_Pi, rank, indefinite)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: M_PQ
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: X_Pi
      INTEGER, INTENT(OUT)                               :: rank
      LOGICAL, INTENT(OUT), OPTIONAL                     :: indefinite

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_reference_M_PQ_inv_factor'

      INTEGER                                            :: column, handle, i, n
      REAL(KIND=dp)                                      :: largest
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eigenval
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: eigenvec

      CALL timeset(routineN, handle)

      n = SIZE(M_PQ, 1)
      CPASSERT(n > 0 .AND. SIZE(M_PQ, 2) == n)
      ALLOCATE (eigenvec, source=0.5_dp*(M_PQ + TRANSPOSE(M_PQ)))
      ALLOCATE (eigenval(n))
      CALL diamat_all(eigenvec, eigenval, dac=.TRUE.)
      largest = MAXVAL(eigenval)
      IF (PRESENT(indefinite)) THEN
         indefinite = largest <= 0.0_dp .OR. MINVAL(eigenval) < -negative_eigenval_tolerance*largest
         IF (indefinite) THEN
            rank = 0
            CALL timestop(handle)
            RETURN
         END IF
      END IF
      IF (largest <= 0.0_dp) CPABORT("AUTO_RI metric has no positive non-null range")
      IF (MINVAL(eigenval) < -negative_eigenval_tolerance*largest) THEN
         CPABORT("AUTO_RI metric has no positive non-null range")
      END IF
      rank = COUNT(eigenval > reference_M_eigenval_threshold*largest)
      IF (rank == 0) CPABORT("AUTO_RI metric has no positive non-null range")
      ALLOCATE (X_Pi(n, rank))
      column = 0
      DO i = 1, n
         IF (eigenval(i) <= reference_M_eigenval_threshold*largest) CYCLE
         column = column + 1
         X_Pi(:, column) = eigenvec(:, i)/SQRT(eigenval(i))
      END DO

      CALL timestop(handle)

   END SUBROUTINE compute_reference_M_PQ_inv_factor

! **************************************************************************************************
!> \brief Solves eigenvalue problem B^A U^A=M^A U^A λ^A in Eq. (6).
!>
!>        Columns are ordered from the largest to the smallest λ^A.
!>        Columns are retained when λ_i/λ_max >= eigenval_threshold.
!> \param M_PQ metric of the large reference RI basis
!> \param B_PQ normalized atom-local target matrix B^A
!> \param target_normalization ...
!> \param U_Pp_A selected AA contractions from the large RI basis P to optimized functions p
!> \param eigenval normalized target eigenvalues in descending order
! **************************************************************************************************
   SUBROUTINE solve_AA_eigenproblem(M_PQ, B_PQ, target_normalization, U_Pp_A, eigenval)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: M_PQ, B_PQ
      REAL(KIND=dp), INTENT(IN)                          :: target_normalization
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: U_Pp_A
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: eigenval

      CHARACTER(LEN=*), PARAMETER :: routineN = 'solve_AA_eigenproblem'

      INTEGER                                            :: handle, i, j, M_PQ_rank, n, nret
      REAL(KIND=dp)                                      :: largest_score, relative_fitting_defect
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eigenval_B, eigenval_M
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: B_ij, M_pp_check, U_ij, U_Pp_A_rotated, &
                                                            X_Pi

      CALL timeset(routineN, handle)

      n = SIZE(M_PQ, 1)
      CPASSERT(n > 0)
      CPASSERT(SIZE(M_PQ, 2) == n)
      CPASSERT(ALL(SHAPE(B_PQ) == [n, n]))
      CPASSERT(target_normalization > 0.0_dp)
      CALL compute_reference_M_PQ_inv_factor(M_PQ, X_Pi, M_PQ_rank)

      ALLOCATE (B_ij(M_PQ_rank, M_PQ_rank))
      B_ij(:, :) = MATMUL(TRANSPOSE(X_Pi), &
                          MATMUL(0.5_dp*(B_PQ + TRANSPOSE(B_PQ)), X_Pi))/target_normalization
      ALLOCATE (U_ij, source=B_ij)
      ALLOCATE (eigenval_B(M_PQ_rank))
      CALL diamat_all(U_ij, eigenval_B, dac=.TRUE.)
      largest_score = MAXVAL(eigenval_B)
      IF (largest_score <= 0.0_dp) THEN
         CPABORT("AUTO_RI conditioned atom-local eigensolver failed")
      END IF
      IF (MINVAL(eigenval_B) < -conditioned_negative_eigenval_tolerance*largest_score) THEN
         CPABORT("AUTO_RI conditioned atom-local eigensolver failed")
      END IF
      eigenval_B(:) = MAX(eigenval_B, 0.0_dp)
      nret = COUNT(eigenval_B/largest_score >= relative_target_eigenval_threshold)
      ALLOCATE (U_Pp_A(n, nret), eigenval(M_PQ_rank))
      DO i = 1, M_PQ_rank
         eigenval(i) = eigenval_B(M_PQ_rank - i + 1)
      END DO
      DO i = 1, nret
         j = M_PQ_rank - i + 1
         U_Pp_A(:, i) = MATMUL(X_Pi, U_ij(:, j))
      END DO

      relative_fitting_defect = 1.0_dp
      DO i = 1, nret
         j = M_PQ_rank - i + 1
         relative_fitting_defect = relative_fitting_defect - &
                                   DOT_PRODUCT(U_ij(:, j), MATMUL(B_ij, U_ij(:, j)))
      END DO
      IF (ABS(relative_fitting_defect) < 100.0_dp*EPSILON(1.0_dp)) THEN
         relative_fitting_defect = 0.0_dp
      END IF
      ! A projection cannot capture more than the exact product norm.
      IF (relative_fitting_defect < -1.0E-8_dp .OR. &
          relative_fitting_defect > 1.0_dp + 1.0E-8_dp) THEN
         CPABORT("AUTO_RI conditioned atom-local eigensolver failed")
      END IF
      IF (nret > 0) THEN
         ALLOCATE (M_pp_check(nret, nret), eigenval_M(nret), U_Pp_A_rotated(n, nret))
         M_pp_check(:, :) = MATMUL(TRANSPOSE(U_Pp_A), &
                                   MATMUL(0.5_dp*(M_PQ + TRANSPOSE(M_PQ)), U_Pp_A))
         CALL diamat_all(M_pp_check, eigenval_M, dac=.TRUE.)
         IF (MINVAL(eigenval_M) <= reference_M_eigenval_threshold) THEN
            CPABORT("AUTO_RI conditioned atom-local eigensolver failed")
         END IF
         U_Pp_A_rotated(:, :) = MATMUL(U_Pp_A, M_pp_check)
         DO i = 1, nret
            U_Pp_A_rotated(:, i) = U_Pp_A_rotated(:, i)/SQRT(eigenval_M(i))
         END DO
         U_Pp_A(:, :) = MATMUL(U_Pp_A_rotated, TRANSPOSE(M_pp_check))
         M_pp_check(:, :) = MATMUL(TRANSPOSE(U_Pp_A), &
                                   MATMUL(0.5_dp*(M_PQ + TRANSPOSE(M_PQ)), U_Pp_A))
         DO i = 1, nret
            M_pp_check(i, i) = M_pp_check(i, i) - 1.0_dp
         END DO
         IF (MAXVAL(ABS(M_pp_check)) >= 1.0E-7_dp) THEN
            CPABORT("AUTO_RI conditioned atom-local eigensolver failed")
         END IF
      END IF

      CALL timestop(handle)

   END SUBROUTINE solve_AA_eigenproblem

!> \brief Selects the requested RI sizes from the largest positive eigenvalues.
!> \param eigenval_by_block descending eigenvalues; zero pads unavailable modes
!> \param RI_size_requested requested total number of functions
!> \param RI_size_minimum minimum retained size in every nonempty block
!> \param sizes_RI_selected number retained from each block
! **************************************************************************************************
   SUBROUTINE select_RI_sizes(eigenval_by_block, RI_size_requested, RI_size_minimum, &
                              sizes_RI_selected)
      REAL(KIND=dp), INTENT(IN)                          :: eigenval_by_block(:, :)
      INTEGER, INTENT(IN)                                :: RI_size_requested, RI_size_minimum
      INTEGER, INTENT(OUT)                               :: sizes_RI_selected(:)

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'select_RI_sizes'

      INTEGER                                            :: block, handle, i, n, nmode, remaining
      INTEGER, ALLOCATABLE                               :: indices(:)
      REAL(KIND=dp), ALLOCATABLE                         :: values(:)

      CALL timeset(routineN, handle)

      nmode = SIZE(eigenval_by_block, 1)
      n = SIZE(eigenval_by_block)
      CPASSERT(SIZE(sizes_RI_selected) == SIZE(eigenval_by_block, 2))
      CPASSERT(RI_size_minimum >= 0)
      sizes_RI_selected(:) = 0
      IF (n > 0) THEN
         ALLOCATE (values(n), indices(n))
         values(:) = -RESHAPE(eigenval_by_block, [n])
         DO block = 1, SIZE(sizes_RI_selected)
            sizes_RI_selected(block) = &
               MIN(RI_size_minimum, COUNT(eigenval_by_block(:, block) > 0.0_dp))
            values((block - 1)*nmode + 1: &
                   (block - 1)*nmode + sizes_RI_selected(block)) = 0.0_dp
         END DO
         CALL sort(values, n, indices)
         remaining = MIN(MAX(0, RI_size_requested - SUM(sizes_RI_selected)), COUNT(values < 0.0_dp))
         DO i = 1, remaining
            block = (indices(i) - 1)/nmode + 1
            sizes_RI_selected(block) = sizes_RI_selected(block) + 1
         END DO
         CALL complete_degenerate_multiplets(eigenval_by_block, sizes_RI_selected)
      END IF

      CALL timestop(handle)

   END SUBROUTINE select_RI_sizes

! **************************************************************************************************
!> \brief Computes orbital factors for the occupied-empty weight in Eq. (5).
!>
!>        weights(n) = 1/|ε_n-E_F|, so weights(i)*weights(a) = w_ia.
!>
!> \param eigenval_MO molecular-orbital eigenvalues, occupied first
!> \param homo Last occupied state in this spin channel.
!> \param weights factors whose occupied-empty products give w_ia
! **************************************************************************************************
   SUBROUTINE compute_orbital_weights(eigenval_MO, homo, weights)
      REAL(KIND=dp), INTENT(IN)                          :: eigenval_MO(:)
      INTEGER, INTENT(IN)                                :: homo
      REAL(KIND=dp), INTENT(OUT)                         :: weights(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_orbital_weights'

      INTEGER                                            :: handle, n
      REAL(KIND=dp)                                      :: gap, middle

      CALL timeset(routineN, handle)

      CPASSERT(SIZE(weights) == SIZE(eigenval_MO))
      IF (homo < 1 .OR. homo >= SIZE(eigenval_MO)) THEN
         CPABORT("AUTO_RI orbital weights require occupied and empty states")
      END IF
      IF (.NOT. ALL(ieee_is_finite(eigenval_MO))) THEN
         CPABORT("AUTO_RI orbital weights require finite eigenvalues")
      END IF
      gap = eigenval_MO(homo + 1) - eigenval_MO(homo)
      IF (.NOT. ieee_is_finite(gap) .OR. gap <= 0.0_dp) THEN
         CPABORT("AUTO_RI orbital weights require a finite positive gap")
      END IF
      middle = 0.5_dp*(eigenval_MO(homo) + eigenval_MO(homo + 1))
      DO n = 1, SIZE(eigenval_MO)
         weights(n) = 1.0_dp/ABS(eigenval_MO(n) - middle)
      END DO

      CALL timestop(handle)

   END SUBROUTINE compute_orbital_weights

! **************************************************************************************************
!> \brief Computes the occupied-empty contribution B_PQ^C in Eqs. (3) or (10).
!>
!>        B_PQ^C = Σ_ia w_ia (P|ρ_ia)(ρ_ia|Q).
!>
!> \param Int_3c atom-local or atom-pair three-center integrals (μν|P)
!> \param C_mu_n molecular-orbital coefficients restricted to the relevant AO rows
!> \param weights Per-orbital weights for this spin channel.
!> \param homo Last occupied state.
!> \param B_PQ unnormalized transition matrix for this spin channel
! **************************************************************************************************
   SUBROUTINE compute_B_PQ_transition(Int_3c, C_mu_n, weights, homo, B_PQ)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: Int_3c(:, :, :), C_mu_n(:, :), weights(:)
      INTEGER, INTENT(IN)                                :: homo
      REAL(KIND=dp), INTENT(OUT)                         :: B_PQ(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_B_PQ_transition'

      INTEGER                                            :: handle, n, nAO, nRI, nstates
      REAL(KIND=dp), ALLOCATABLE                         :: empty(:, :), occupied(:, :), scaled(:, :)
      TYPE(local_gemm_ctxt_type)                         :: gemm_context

      CALL timeset(routineN, handle)

      CALL gemm_context%create(LOCAL_GEMM_PU_HOST)
      nAO = SIZE(C_mu_n, 1)
      nstates = SIZE(C_mu_n, 2)
      nRI = SIZE(Int_3c, 3)
      CPASSERT(SIZE(Int_3c, 1) == nAO .AND. SIZE(Int_3c, 2) == nAO)
      CPASSERT(SIZE(B_PQ, 1) == nRI .AND. SIZE(B_PQ, 2) == nRI)
      CPASSERT(SIZE(weights) == nstates .AND. homo > 0 .AND. homo < nstates)
      ALLOCATE (scaled(nAO, nstates), occupied(nAO, nAO), empty(nAO, nAO))
      DO n = 1, nstates
         scaled(:, n) = C_mu_n(:, n)*SQRT(weights(n))
      END DO
      CALL gemm_context%gemm( &
         'N', 'T', nAO, nAO, homo, 1.0_dp, scaled, nAO, scaled, nAO, &
         0.0_dp, occupied, nAO)
      CALL gemm_context%gemm('N', 'T', nAO, nAO, nstates - homo, 1.0_dp, &
                             scaled(:, homo + 1:), nAO, scaled(:, homo + 1:), nAO, &
                             0.0_dp, empty, nAO)
      CALL contract_B_PQ(Int_3c, occupied, empty, B_PQ)
      CALL gemm_context%destroy()

      CALL timestop(handle)

   END SUBROUTINE compute_B_PQ_transition

! **************************************************************************************************
!> \brief Computes the frontier-exchange contribution B_PQ^X in Eqs. (4) or (11).
!>
!>        B_PQ^X = Σ_{n∈W_occ} Σ_i^occ (P|ρ_ni)(ρ_ni|Q),   W_occ = [ε_HOMO-E_occ, ε_LUMO+E_emp].
!>
!> \param Int_3c atom-local or atom-pair three-center integrals (μν|P)
!> \param C_mu_n molecular-orbital coefficients restricted to the relevant AO rows
!> \param eigenval_MO molecular-orbital eigenvalues, occupied first, in Hartree
!> \param homo Last occupied state in this spin channel.
!> \param energy_window_below_homo window E_occ below the HOMO in Hartree
!> \param energy_window_above_lumo window E_emp above the LUMO in Hartree
!> \param B_PQ unnormalized exchange matrix
! **************************************************************************************************
   SUBROUTINE compute_B_PQ_exchange(Int_3c, C_mu_n, eigenval_MO, homo, energy_window_below_homo, &
                                    energy_window_above_lumo, B_PQ)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: Int_3c(:, :, :), C_mu_n(:, :), &
                                                            eigenval_MO(:)
      INTEGER, INTENT(IN)                                :: homo
      REAL(KIND=dp), INTENT(IN)                          :: energy_window_below_homo, &
                                                            energy_window_above_lumo
      REAL(KIND=dp), INTENT(OUT)                         :: B_PQ(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_B_PQ_exchange'

      INTEGER                                            :: handle, n, nAO, nstates
      REAL(KIND=dp), ALLOCATABLE                         :: frontier(:, :), occupied(:, :), &
                                                            selected(:, :)
      TYPE(local_gemm_ctxt_type)                         :: gemm_context

      CALL timeset(routineN, handle)

      B_PQ(:, :) = 0.0_dp
      nstates = SIZE(eigenval_MO)
      IF (homo < 1 .OR. homo >= nstates) THEN
         CPABORT("AUTO_RI exchange target requires occupied and empty states")
      END IF
      IF (.NOT. ieee_is_finite(energy_window_below_homo) .OR. &
          .NOT. ieee_is_finite(energy_window_above_lumo) .OR. &
          .NOT. ALL(ieee_is_finite(eigenval_MO))) THEN
         CPABORT("AUTO_RI exchange target requires finite input")
      END IF
      IF (energy_window_below_homo < 0.0_dp .OR. energy_window_above_lumo < 0.0_dp .OR. &
          eigenval_MO(homo + 1) <= eigenval_MO(homo)) THEN
         CPABORT("AUTO_RI exchange target requires a valid frontier window")
      END IF
      nAO = SIZE(C_mu_n, 1)
      CPASSERT(SIZE(C_mu_n, 2) == nstates)
      ALLOCATE (occupied(nAO, nAO), frontier(nAO, nAO), selected(nAO, nstates), source=0.0_dp)
      DO n = 1, nstates
         IF (eigenval_MO(n) < eigenval_MO(homo) - energy_window_below_homo .OR. &
             eigenval_MO(n) > eigenval_MO(homo + 1) + energy_window_above_lumo) CYCLE
         selected(:, n) = C_mu_n(:, n)
      END DO
      CALL gemm_context%create(LOCAL_GEMM_PU_HOST)
      ! D_μν = Σ_i^occ C_μi C_νi.
      ! F_μν = Σ_{n: ε_n ∈ [ε_H−E_occ,ε_L+E_emp]} C_μn C_νn.
      CALL gemm_context%gemm('N', 'T', nAO, nAO, homo, 1.0_dp, C_mu_n, nAO, C_mu_n, nAO, &
                             0.0_dp, occupied, nAO)
      CALL gemm_context%gemm('N', 'T', nAO, nAO, nstates, 1.0_dp, selected, nAO, selected, nAO, &
                             0.0_dp, frontier, nAO)
      CALL contract_B_PQ(Int_3c, occupied, frontier, B_PQ)
      CALL gemm_context%destroy()

      CALL timestop(handle)

   END SUBROUTINE compute_B_PQ_exchange

! **************************************************************************************************
!> \brief Computes the empty-empty contribution B_PQ^E in Eq. (4a), used when an RT-BSE follows.
!>
!>        B_PQ^E = Σ_{a,b∈W_emp} (P|ρ_ab)(ρ_ab|Q),   W_emp = [ε_LUMO, ε_LUMO+E_emp].
!>
!> \param Int_3c atom-local three-center integrals (μν|P)
!> \param C_mu_n molecular-orbital coefficients restricted to the relevant AO rows
!> \param eigenval_MO molecular-orbital eigenvalues, occupied first, in Hartree
!> \param homo Last occupied state in this spin channel.
!> \param energy_window_above_lumo window E_emp above the LUMO in Hartree
!> \param B_PQ unnormalized empty-empty matrix
! **************************************************************************************************
   SUBROUTINE compute_B_PQ_empty_empty(Int_3c, C_mu_n, eigenval_MO, homo, energy_window_above_lumo, B_PQ)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: Int_3c(:, :, :), C_mu_n(:, :), &
                                                            eigenval_MO(:)
      INTEGER, INTENT(IN)                                :: homo
      REAL(KIND=dp), INTENT(IN)                          :: energy_window_above_lumo
      REAL(KIND=dp), INTENT(OUT)                         :: B_PQ(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_B_PQ_empty_empty'

      INTEGER                                            :: handle, n_empty, nAO, nstates
      REAL(KIND=dp), ALLOCATABLE                         :: D_mu_nu_empty(:, :)
      TYPE(local_gemm_ctxt_type)                         :: gemm_context

      CALL timeset(routineN, handle)

      nstates = SIZE(eigenval_MO)
      nAO = SIZE(C_mu_n, 1)
      CPASSERT(SIZE(C_mu_n, 2) == nstates .AND. homo > 0 .AND. homo < nstates)
      ! The eigenvalues are ascending, so W_emp holds the states homo+1, ..., homo+n_empty.
      n_empty = COUNT(eigenval_MO(homo + 1:) <= eigenval_MO(homo + 1) + energy_window_above_lumo)
      ALLOCATE (D_mu_nu_empty(nAO, nAO))
      ! D_μν = Σ_{a∈W_emp} C_μa C_νa.
      CALL gemm_context%create(LOCAL_GEMM_PU_HOST)
      CALL gemm_context%gemm('N', 'T', nAO, nAO, n_empty, 1.0_dp, C_mu_n(:, homo + 1:), nAO, &
                             C_mu_n(:, homo + 1:), nAO, 0.0_dp, D_mu_nu_empty, nAO)
      CALL gemm_context%destroy()
      CALL contract_B_PQ(Int_3c, D_mu_nu_empty, D_mu_nu_empty, B_PQ)

      CALL timestop(handle)

   END SUBROUTINE compute_B_PQ_empty_empty

! **************************************************************************************************
!> \brief Contracts AO density matrices and (μν|P) to form B_PQ.
!>
!>        B_PQ = Σ_μν (μν|P) [left (..|Q) right]_μν.
!>
!> \param Int_3c atom-local or atom-pair three-center integrals (μν|P)
!> \param left First density block, for occupied partners.
!> \param right Second density block, for empty or hard-window target states.
!> \param B_PQ symmetric RI-basis product matrix
! **************************************************************************************************
   SUBROUTINE contract_B_PQ(Int_3c, left, right, B_PQ)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: Int_3c(:, :, :), left(:, :), right(:, :)
      REAL(KIND=dp), INTENT(OUT)                         :: B_PQ(:, :)

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'contract_B_PQ'

      INTEGER                                            :: b, handle, mu, naux, nu, p, q
      REAL(KIND=dp), ALLOCATABLE                         :: weighted(:, :), work(:, :)
      TYPE(local_gemm_ctxt_type)                         :: gemm_context

      CALL timeset(routineN, handle)

      b = SIZE(Int_3c, 1)
      naux = SIZE(Int_3c, 3)
      CPASSERT(SIZE(Int_3c, 2) == b)
      CPASSERT(SIZE(left, 1) == b .AND. SIZE(left, 2) == b)
      CPASSERT(SIZE(right, 1) == b .AND. SIZE(right, 2) == b)
      CPASSERT(SIZE(B_PQ, 1) == naux .AND. SIZE(B_PQ, 2) == naux)
      ALLOCATE (work(b, b), weighted(b, b))
      CALL gemm_context%create(LOCAL_GEMM_PU_HOST)
      DO q = 1, naux
         ! B_PQ = Σ_μν (μν|P) [left (..|Q) right]_μν.
         CALL gemm_context%gemm('N', 'N', b, b, b, 1.0_dp, left, b, Int_3c(:, :, q), b, &
                                0.0_dp, work, b)
         CALL gemm_context%gemm('N', 'N', b, b, b, 1.0_dp, work, b, right, b, 0.0_dp, weighted, b)
         DO p = 1, q
            B_PQ(p, q) = 0.0_dp
            DO nu = 1, b
               DO mu = 1, b
                  B_PQ(p, q) = B_PQ(p, q) + Int_3c(mu, nu, p)*weighted(mu, nu)
               END DO
            END DO
            B_PQ(q, p) = B_PQ(p, q)
         END DO
      END DO
      CALL gemm_context%destroy()

      CALL timestop(handle)

   END SUBROUTINE contract_B_PQ

! **************************************************************************************************
!> \brief Adds separately normalized transition and exchange matrices, and the empty-empty
!>        matrix of Eq. (4a) when an RT-BSE follows.
!> \param X_Pi inverse metric factor, X_Pi X_Qi = M_PQ^+
!> \param B_PQ_transition transition matrix, replaced by the combined target
!> \param B_PQ_exchange unnormalized hard-window exchange covariance
!> \param target_norm number of nonzero normalized terms
!> \param B_PQ_empty_empty unnormalized empty-empty matrix of Eq. (4a)
! **************************************************************************************************
   SUBROUTINE combine_transition_and_exchange_targets( &
      X_Pi, B_PQ_transition, B_PQ_exchange, target_norm, B_PQ_empty_empty)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: X_Pi(:, :)
      REAL(KIND=dp), INTENT(INOUT)                       :: B_PQ_transition(:, :)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: B_PQ_exchange(:, :)
      REAL(KIND=dp), INTENT(OUT)                         :: target_norm
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN), OPTIONAL    :: B_PQ_empty_empty(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'combine_transition_and_exchange_targets'

      INTEGER                                            :: handle, k
      REAL(KIND=dp)                                      :: empty_empty_norm, exchange_norm, &
                                                            transition_norm
      REAL(KIND=dp), ALLOCATABLE                         :: work(:, :)

      CALL timeset(routineN, handle)

      ALLOCATE (work(SIZE(X_Pi, 1), SIZE(X_Pi, 2)))
      work(:, :) = MATMUL(B_PQ_transition, X_Pi)
      transition_norm = 0.0_dp
      DO k = 1, SIZE(X_Pi, 2)
         transition_norm = transition_norm + DOT_PRODUCT(X_Pi(:, k), work(:, k))
      END DO
      work(:, :) = MATMUL(B_PQ_exchange, X_Pi)
      exchange_norm = 0.0_dp
      DO k = 1, SIZE(X_Pi, 2)
         exchange_norm = exchange_norm + DOT_PRODUCT(X_Pi(:, k), work(:, k))
      END DO
      CALL normalize_transition_and_exchange_targets(B_PQ_transition, B_PQ_exchange, &
                                                     transition_norm, exchange_norm, target_norm)
      IF (PRESENT(B_PQ_empty_empty)) THEN
         ! B = B + B_ab / Tr(M^+ B_ab), omitted when the trace is zero.
         work(:, :) = MATMUL(B_PQ_empty_empty, X_Pi)
         empty_empty_norm = 0.0_dp
         DO k = 1, SIZE(X_Pi, 2)
            empty_empty_norm = empty_empty_norm + DOT_PRODUCT(X_Pi(:, k), work(:, k))
         END DO
         IF (.NOT. ieee_is_finite(empty_empty_norm) .OR. empty_empty_norm < 0.0_dp) THEN
            CPABORT("AUTO_RI empty-empty normalization is invalid")
         END IF
         IF (empty_empty_norm > 0.0_dp) THEN
            B_PQ_transition(:, :) = B_PQ_transition + B_PQ_empty_empty/empty_empty_norm
            target_norm = target_norm + 1.0_dp
         END IF
      END IF

      CALL timestop(handle)

   END SUBROUTINE combine_transition_and_exchange_targets

! **************************************************************************************************
!> \brief Combine the transition and exchange targets using their squared-norm traces.
!> \param B_PQ_transition ...
!> \param B_PQ_exchange ...
!> \param transition_norm ...
!> \param exchange_norm ...
!> \param target_norm ...
! **************************************************************************************************
   SUBROUTINE normalize_transition_and_exchange_targets(B_PQ_transition, B_PQ_exchange, &
                                                        transition_norm, exchange_norm, target_norm)
      REAL(KIND=dp), INTENT(INOUT)                       :: B_PQ_transition(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: B_PQ_exchange(:, :), transition_norm, &
                                                            exchange_norm
      REAL(KIND=dp), INTENT(OUT)                         :: target_norm

      target_norm = 0.0_dp
      IF (.NOT. ieee_is_finite(transition_norm) .OR. &
          .NOT. ieee_is_finite(exchange_norm) .OR. &
          transition_norm < 0.0_dp .OR. exchange_norm < 0.0_dp) THEN
         CPABORT("AUTO_RI target normalization is invalid")
      END IF
      ! B = B_ia / Tr(M^+ B_ia) + B_ni / Tr(M^+ B_ni), with zero-norm terms omitted.
      IF (transition_norm > 0.0_dp) THEN
         B_PQ_transition(:, :) = B_PQ_transition/transition_norm
         target_norm = target_norm + 1.0_dp
      ELSE
         B_PQ_transition(:, :) = 0.0_dp
      END IF
      IF (exchange_norm > 0.0_dp) THEN
         B_PQ_transition(:, :) = B_PQ_transition + B_PQ_exchange/exchange_norm
         target_norm = target_norm + 1.0_dp
      END IF
      IF (target_norm <= 0.0_dp .OR. .NOT. ALL(ieee_is_finite(B_PQ_transition))) THEN
         CPABORT("AUTO_RI target normalization is invalid")
      END IF

   END SUBROUTINE normalize_transition_and_exchange_targets

! **************************************************************************************************
!> \brief Computes the atom-local matrix B_PQ^A in Eqs. (3)-(6).
!>
!>        B_PQ^A = B_PQ^{A,C}/N_C^A + B_PQ^{A,X}/N_X^A [+ B_PQ^{A,E}/N_E^A if an RT-BSE follows].
!>
!>        The molecular-orbital coefficient rows belonging to one atom are
!>        collected on one MPI rank. No global AO-pair matrix is formed.
!> \param bs_env ...
!> \param iatom Atom whose AO rows are needed.
!> \param root_rank MPI rank performing the atomic contractions.
!> \param Int_3c atom-local three-center integrals (μν|P)
!> \param M_PQ atom-local metric of the large reference RI basis
!> \param B_PQ normalized atom-local matrix B_PQ^A
!> \param target_norm number of nonzero normalized contributions
! **************************************************************************************************
   SUBROUTINE compute_B_PQ_AA(bs_env, iatom, root_rank, Int_3c, M_PQ, &
                              B_PQ, target_norm)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: iatom, root_rank
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: Int_3c(:, :, :), M_PQ(:, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: B_PQ(:, :)
      REAL(KIND=dp), INTENT(OUT)                         :: target_norm

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'compute_B_PQ_AA'

      INTEGER                                            :: column, first, handle, i, j, nAO, nRI, &
                                                            nstates, rank, row, spin
      INTEGER, POINTER                                   :: cols(:), rows(:)
      REAL(KIND=dp), ALLOCATABLE                         :: B_PQ_empty_empty(:, :), &
                                                            B_PQ_exchange(:, :), B_PQ_spin(:, :), &
                                                            C_mu_n(:, :), weights(:), X_Pi(:, :)

      CALL timeset(routineN, handle)
      CPASSERT(.NOT. bs_env%do_periodic)
      NULLIFY (rows, cols)
      nAO = SIZE(Int_3c, 1)
      nRI = SIZE(Int_3c, 3)
      nstates = bs_env%n_mo_retained
      CPASSERT(ALLOCATED(bs_env%eigenval_scf_Gamma))
      first = 1 + SUM(bs_env%sizes_AO(:iatom - 1))
      ALLOCATE (B_PQ(nRI, nRI), source=0.0_dp)
      ALLOCATE (C_mu_n(nAO, nstates), weights(nstates), B_PQ_spin(nRI, nRI))
      target_norm = 0.0_dp
      ALLOCATE (B_PQ_exchange(nRI, nRI), source=0.0_dp)
      IF (bs_env%auto_ri%include_empty_empty_products) THEN
         ALLOCATE (B_PQ_empty_empty(nRI, nRI), source=0.0_dp)
      END IF
      DO spin = 1, bs_env%n_spin
         CALL compute_orbital_weights(bs_env%eigenval_scf_Gamma(1:nstates, spin), &
                                      bs_env%n_occ(spin), weights)
         CALL cp_fm_get_info(bs_env%fm_mo_coeff_Gamma(spin), row_indices=rows, col_indices=cols)
         C_mu_n(:, :) = 0.0_dp
         DO i = 1, SIZE(rows)
            row = rows(i) - first + 1
            IF (row < 1 .OR. row > nAO) CYCLE
            DO j = 1, SIZE(cols)
               column = cols(j)
               IF (column > nstates) CYCLE
               C_mu_n(row, column) = bs_env%fm_mo_coeff_Gamma(spin)%local_data(i, j)
            END DO
         END DO
         CALL bs_env%para_env%sum(C_mu_n, root_rank)
         IF (bs_env%para_env%mepos /= root_rank) CYCLE
         CALL compute_B_PQ_transition(Int_3c, C_mu_n, weights, bs_env%n_occ(spin), B_PQ_spin)
         B_PQ(:, :) = B_PQ + B_PQ_spin
         CALL compute_B_PQ_exchange(Int_3c, C_mu_n, &
                                    bs_env%eigenval_scf_Gamma(1:nstates, spin), &
                                    bs_env%n_occ(spin), bs_env%auto_ri%energy_window_below_homo, &
                                    bs_env%auto_ri%energy_window_above_lumo, B_PQ_spin)
         B_PQ_exchange(:, :) = B_PQ_exchange + B_PQ_spin
         IF (bs_env%auto_ri%include_empty_empty_products) THEN
            CALL compute_B_PQ_empty_empty(Int_3c, C_mu_n, bs_env%eigenval_scf_Gamma(1:nstates, spin), &
                                          bs_env%n_occ(spin), bs_env%auto_ri%energy_window_above_lumo, &
                                          B_PQ_spin)
            B_PQ_empty_empty(:, :) = B_PQ_empty_empty + B_PQ_spin
         END IF
      END DO
      IF (bs_env%para_env%mepos /= root_rank) THEN
         CALL timestop(handle)
         RETURN
      END IF
      CALL compute_reference_M_PQ_inv_factor(M_PQ, X_Pi, rank)
      IF (bs_env%auto_ri%include_empty_empty_products) THEN
         CALL combine_transition_and_exchange_targets(X_Pi, B_PQ, B_PQ_exchange, target_norm, &
                                                      B_PQ_empty_empty)
      ELSE
         CALL combine_transition_and_exchange_targets(X_Pi, B_PQ, B_PQ_exchange, target_norm)
      END IF
      CALL timestop(handle)

   END SUBROUTINE compute_B_PQ_AA

! **************************************************************************************************
!> \brief Normalizes each contraction coefficient vector U_Pp.
!>
!>        U_Pp <- U_Pp/sqrt(Σ_P |U_Pp|²).
!>
!> \param U_Pp contractions from the large RI basis P to optimized functions p
! **************************************************************************************************
   SUBROUTINE normalize_RI_coefficients(U_Pp)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: U_Pp

      CHARACTER(LEN=*), PARAMETER :: routineN = 'normalize_RI_coefficients'

      INTEGER                                            :: handle, j
      REAL(KIND=dp)                                      :: column_norm

      CALL timeset(routineN, handle)

      DO j = 1, SIZE(U_Pp, 2)
         column_norm = NORM2(U_Pp(:, j))
         IF (column_norm <= TINY(1.0_dp)) THEN
            CPABORT("AUTO_RI produced a numerically zero localized column")
         END IF
         U_Pp(:, j) = U_Pp(:, j)/column_norm
      END DO

      CALL timestop(handle)

   END SUBROUTINE normalize_RI_coefficients

! **************************************************************************************************
!> \brief Creates a matrix in the existing molecular BLACS context.
!> \param qs_env ...
!> \param matrix ...
!> \param nr ...
!> \param nc ...
! **************************************************************************************************
   SUBROUTINE create_distributed_matrix(qs_env, matrix, nr, nc)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_fm_type), INTENT(OUT)                      :: matrix
      INTEGER, INTENT(IN)                                :: nr, nc

      CHARACTER(LEN=*), PARAMETER :: routineN = 'create_distributed_matrix'

      INTEGER                                            :: handle
      TYPE(cp_blacs_env_type), POINTER                   :: blacs
      TYPE(cp_fm_struct_type), POINTER                   :: layout
      TYPE(mp_para_env_type), POINTER                    :: para

      CALL timeset(routineN, handle)

      NULLIFY (blacs, para, layout)
      CALL get_qs_env(qs_env, blacs_env=blacs, para_env=para)
      CALL cp_fm_struct_create(layout, context=blacs, nrow_global=nr, ncol_global=nc, para_env=para)
      CALL cp_fm_create(matrix, layout, set_zero=.TRUE.)
      CALL cp_fm_struct_release(layout)

      CALL timestop(handle)

   END SUBROUTINE create_distributed_matrix

! **************************************************************************************************
!> \brief Reads the normalized AA contraction for one atom.
!> \param bs_env Band-structure environment
!> \param atom Atom index
!> \param U_Pp Atom-local AA contraction
! **************************************************************************************************
   SUBROUTINE load_AA_contraction(bs_env, atom, U_Pp)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: atom
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: U_Pp(:, :)

      INTEGER                                            :: first, nopt, nref

      nref = bs_env%auto_ri%sizes_ref_RI(atom)
      nopt = bs_env%auto_ri%sizes_opt_RI(atom)
      first = bs_env%auto_ri%U_Pp_atom_offset(atom)
      ALLOCATE (U_Pp(nref, nopt))
      U_Pp(:, :) = RESHAPE(bs_env%auto_ri%U_Pp_atom(first:first + nref*nopt - 1), [nref, nopt])
   END SUBROUTINE load_AA_contraction

! **************************************************************************************************
!> \brief Adds REGULARIZATION_RI to one atom-local reference metric block.
!> \param bs_env ...
!> \param atom ...
!> \param M_PQ atom-local metric block in the large reference RI basis
! **************************************************************************************************
   SUBROUTINE regularize_M_PQ_block(bs_env, atom, M_PQ)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: atom
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: M_PQ

      CHARACTER(LEN=*), PARAMETER :: routineN = 'regularize_M_PQ_block'

      INTEGER                                            :: handle, i, iset, kind, nset
      INTEGER, DIMENSION(:), POINTER                     :: npgf, nsgf_set
      INTEGER, DIMENSION(:, :), POINTER                  :: first_sgf
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: zet

      CALL timeset(routineN, handle)

      CPASSERT(SIZE(M_PQ, 1) == SIZE(M_PQ, 2))
      kind = bs_env%ri_rs%particle_set(atom)%atomic_kind%kind_number
      CALL get_gto_basis_set(bs_env%basis_set_RI(kind)%gto_basis_set, &
                             first_sgf=first_sgf, npgf=npgf, nset=nset, &
                             nsgf_set=nsgf_set, zet=zet)
      DO iset = 1, nset
         DO i = first_sgf(1, iset), first_sgf(1, iset) + nsgf_set(iset) - 1
            M_PQ(i, i) = M_PQ(i, i) + &
                         bs_env%regularization_RI* &
                         MAX(1.0_dp, 1.0_dp/MINVAL(zet(1:npgf(iset), iset)))
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE regularize_M_PQ_block

! **************************************************************************************************
!> \brief Contracts a physical two-center metric block with AA coefficients.
!>
!>        M_pq^{IJ} = (U^I)^T M_IJ U^J. Each reference block is discarded after contraction.
!> \param bs_env ...
!> \param atom_a First atom
!> \param atom_b Second atom
!> \param coulomb true for Coulomb; false for the GW fitting operator
!> \param matrix_optimized contracted M_pq or V_pq block in the optimized RI basis
! **************************************************************************************************
   SUBROUTINE compute_optimized_RI_matrix_block( &
      bs_env, atom_a, atom_b, coulomb, matrix_optimized)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: atom_a, atom_b
      LOGICAL, INTENT(IN)                                :: coulomb
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: matrix_optimized(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_optimized_RI_matrix_block'

      INTEGER                                            :: handle
      REAL(KIND=dp), ALLOCATABLE                         :: matrix_reference(:, :), U_a(:, :), &
                                                            U_b(:, :)

      CALL timeset(routineN, handle)
      CALL load_AA_contraction(bs_env, atom_a, U_a)
      IF (atom_a == atom_b) THEN
         ALLOCATE (U_b, source=U_a)
      ELSE
         CALL load_AA_contraction(bs_env, atom_b, U_b)
      END IF
      IF (coulomb) THEN
         CALL compute_M_PQ_atom_pair(bs_env, atom_a, atom_b, matrix_reference)
      ELSE
         CALL compute_M_PQ_atom_pair(bs_env, atom_a, atom_b, matrix_reference, bs_env%ri_metric)
         IF (atom_a == atom_b .AND. bs_env%regularization_RI > 0.0_dp .AND. &
             bs_env%gw_implementation /= ri_rs_kp) THEN
            CALL regularize_M_PQ_block(bs_env, atom_a, matrix_reference)
         END IF
      END IF
      ALLOCATE (matrix_optimized(SIZE(U_a, 2), SIZE(U_b, 2)))
      matrix_optimized(:, :) = MATMUL(TRANSPOSE(U_a), MATMUL(matrix_reference, U_b))
      IF (.NOT. ALL(ieee_is_finite(matrix_optimized))) THEN
         CPABORT("AUTO_RI optimized metric block contains invalid values")
      END IF
      DEALLOCATE (matrix_reference, U_a, U_b)
      CALL timestop(handle)

   END SUBROUTINE compute_optimized_RI_matrix_block

! **************************************************************************************************
!> \brief Builds M_opt or V_opt directly from contracted atom-pair blocks.
!> \param qs_env ...
!> \param bs_env ...
!> \param matrix_pq contracted M_pq or V_pq in the optimized RI basis
!> \param coulomb true for Coulomb; false for the GW fitting operator
! **************************************************************************************************
   SUBROUTINE compute_contracted_RI_matrix(qs_env, bs_env, matrix_pq, coulomb)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(cp_fm_type), INTENT(OUT)                      :: matrix_pq
      LOGICAL, INTENT(IN)                                :: coulomb

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_contracted_RI_matrix'

      INTEGER                                            :: handle, iatom, jatom, npcol, nprow, &
                                                            pair_index, RI_size_opt
      INTEGER, CONTIGUOUS, POINTER                       :: col_dist(:), row_dist(:), sizes_opt_RI(:)
      REAL(KIND=dp), ALLOCATABLE                         :: matrix_pq_block(:, :)
      TYPE(dbcsr_distribution_type)                      :: dist
      TYPE(dbcsr_distribution_type), POINTER             :: template
      TYPE(dbcsr_type)                                   :: blocks

      CALL timeset(routineN, handle)

      ALLOCATE (sizes_opt_RI(bs_env%n_atom), row_dist(bs_env%n_atom), col_dist(bs_env%n_atom))
      sizes_opt_RI(:) = bs_env%auto_ri%sizes_opt_RI
      CALL get_qs_env(qs_env, dbcsr_dist=template)
      CALL dbcsr_distribution_get(template, nprows=nprow, npcols=npcol)
      DO iatom = 1, SIZE(sizes_opt_RI)
         row_dist(iatom) = MOD(iatom - 1, nprow)
         col_dist(iatom) = MOD(iatom - 1, npcol)
      END DO
      RI_size_opt = SUM(sizes_opt_RI)
      CALL create_distributed_matrix(qs_env, matrix_pq, RI_size_opt, RI_size_opt)
      CALL dbcsr_distribution_new(dist, template=template, row_dist=row_dist, col_dist=col_dist)
      CALL dbcsr_create(blocks, name='AUTO_RI contracted metric', dist=dist, &
                        matrix_type=dbcsr_type_symmetric, &
                        row_blk_size=sizes_opt_RI, col_blk_size=sizes_opt_RI)

      pair_index = 0
      DO iatom = 1, SIZE(sizes_opt_RI)
         DO jatom = 1, iatom
            pair_index = pair_index + 1
            IF (MOD(pair_index - 1, bs_env%para_env%num_pe) /= bs_env%para_env%mepos) CYCLE
            CALL compute_optimized_RI_matrix_block( &
               bs_env, iatom, jatom, coulomb, matrix_pq_block)
            IF (iatom == jatom) THEN
               matrix_pq_block(:, :) = 0.5_dp*(matrix_pq_block + TRANSPOSE(matrix_pq_block))
            END IF
            CALL dbcsr_put_block(blocks, iatom, jatom, matrix_pq_block)
            DEALLOCATE (matrix_pq_block)
         END DO
      END DO
      CALL dbcsr_finalize(blocks)
      CALL copy_dbcsr_to_fm(blocks, matrix_pq)
      CALL dbcsr_release(blocks)
      CALL dbcsr_distribution_release(dist)
      DEALLOCATE (sizes_opt_RI, row_dist, col_dist)

      CALL timestop(handle)

   END SUBROUTINE compute_contracted_RI_matrix

! **************************************************************************************************
!> \brief Computes the smooth regularized inverse of the optimized fitting metric M_opt.
!>
!>        The generalized problem M_opt X=M_AA X λ separates linearly dependent directions.
!>        The result is M_opt^+ = X diag(λ/(λ² + μ²)) X^T, μ = ε mean(λ), ε = optimized_M_regularization.
!> \param qs_env ...
!> \param bs_env ...
!> \param M_pq optimized RI fitting metric
! **************************************************************************************************
   SUBROUTINE compute_M_pq_inv(qs_env, bs_env, M_pq)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(cp_fm_type), INTENT(INOUT)                    :: M_pq

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'compute_M_pq_inv'

      INTEGER                                            :: handle, ncol_local, nrow_local, &
                                                            RI_size_opt
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp), ALLOCATABLE                         :: eigenval(:), factors(:)
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         POINTER                                         :: M_pq_AA_local, M_pq_local
      TYPE(cp_fm_type)                                   :: M_pq_AA, work, X_pq

      CALL timeset(routineN, handle)

      RI_size_opt = SUM(bs_env%auto_ri%sizes_opt_RI)
      CALL create_distributed_matrix(qs_env, bs_env%auto_ri%M_pq_inv, &
                                     RI_size_opt, RI_size_opt)
      CALL create_distributed_matrix(qs_env, X_pq, RI_size_opt, RI_size_opt)
      CALL create_distributed_matrix(qs_env, M_pq_AA, RI_size_opt, RI_size_opt)
      CALL create_distributed_matrix(qs_env, work, RI_size_opt, RI_size_opt)
      CALL cp_fm_get_info(M_pq, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices, &
                          local_data=M_pq_local)
      CALL cp_fm_get_info(M_pq_AA, local_data=M_pq_AA_local)
      M_pq_AA_local = 0.0_dp
      CALL copy_M_pq_AA_blocks(M_pq_local(:nrow_local, :ncol_local), &
                               M_pq_AA_local(:nrow_local, :ncol_local), &
                               row_indices(:nrow_local), col_indices(:ncol_local), &
                               bs_env%auto_ri%sizes_opt_RI)

      ALLOCATE (eigenval(RI_size_opt))
      CALL cp_fm_geeig(M_pq, M_pq_AA, X_pq, eigenval, work)
      CALL compute_optimized_M_pq_inv_factors(eigenval, factors)
      CALL cp_fm_column_scale(X_pq, factors)
      CALL cp_fm_syrk("U", "N", RI_size_opt, 1.0_dp, X_pq, 1, 1, 0.0_dp, &
                      bs_env%auto_ri%M_pq_inv)
      CALL cp_fm_uplo_to_full(bs_env%auto_ri%M_pq_inv, work)

      DEALLOCATE (eigenval, factors)
      CALL cp_fm_release(X_pq)
      CALL cp_fm_release(M_pq_AA)
      CALL cp_fm_release(work)

      CALL timestop(handle)

   END SUBROUTINE compute_M_pq_inv

! **************************************************************************************************
!> \brief Computes molecular M_opt and V_opt without constructing M_ref or V_ref.
!> \param qs_env ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE compute_M_pq_inv_and_V_pq_molecular(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_M_pq_inv_and_V_pq_molecular'

      INTEGER                                            :: handle
      TYPE(cp_fm_type)                                   :: M_pq

      CALL timeset(routineN, handle)

      CALL initialize_auto_ri_integrals(bs_env)
      CALL compute_contracted_RI_matrix(qs_env, bs_env, M_pq, .FALSE.)
      CALL compute_M_pq_inv(qs_env, bs_env, M_pq)
      CALL cp_fm_release(M_pq)
      CALL compute_contracted_RI_matrix(qs_env, bs_env, bs_env%auto_ri%V_pq, .TRUE.)

      ! Activate the optimized per-atom RI block sizes for RI-RS.
      CALL set_optimized_RI_basis_sizes(bs_env)

      CALL timestop(handle)

   END SUBROUTINE compute_M_pq_inv_and_V_pq_molecular

! **************************************************************************************************
!> \brief Computes the atom-local two-center RI metric (P|Q) and the
!>        three-center integrals (μν|P) used in Eqs. (3) and (4).
!> \param ao_basis ...
!> \param ri_basis ...
!> \param potential fitting operator used for both integral types
!> \param M_PQ two-center metric of the large reference RI basis
!> \param Int_3c three-center integrals (μν|P)
! **************************************************************************************************
   SUBROUTINE compute_int_3c(ao_basis, ri_basis, potential, M_PQ, Int_3c)
      TYPE(gto_basis_set_type), INTENT(IN)               :: ao_basis, ri_basis
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: M_PQ
      REAL(KIND=dp), INTENT(OUT)                         :: Int_3c(:, :, :)

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'compute_int_3c'

      INTEGER                                            :: handle, iset, jset, kset, max_ao_l, &
                                                            max_l, max_ri_l, nAO, ncoa, ncob, &
                                                            ncoc, nRI, nsgfa, nsgfb, nsgfc, sgfa, &
                                                            sgfb, sgfc
      INTEGER, DIMENSION(:), POINTER                     :: lmax_a, lmax_c, lmin_a, lmin_c, npgf_a, &
                                                            npgf_c, nsgf_set_a, nsgf_set_c
      INTEGER, DIMENSION(:, :), POINTER                  :: first_sgf_a, first_sgf_c
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: Int_2c_cart, Int_2c_spherical
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: Int_3c_cart, Int_3c_spherical_all, &
                                                            Int_3c_spherical_block
      REAL(KIND=dp), DIMENSION(3)                        :: center
      REAL(KIND=dp), DIMENSION(:), POINTER               :: radius_a, radius_b, radius_c
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: pgf_radius_a, pgf_radius_c, sphi_a, &
                                                            sphi_c, zeta_a, zeta_c
      TYPE(coulomb_integral_context_type)                :: context

      CALL timeset(routineN, handle)

      CALL get_gto_basis_set(ao_basis, nsgf=nAO, lmax=lmax_a, lmin=lmin_a, &
                             npgf=npgf_a, nsgf_set=nsgf_set_a, first_sgf=first_sgf_a, &
                             pgf_radius=pgf_radius_a, sphi=sphi_a, zet=zeta_a)
      CALL get_gto_basis_set(ri_basis, nsgf=nRI, lmax=lmax_c, lmin=lmin_c, &
                             npgf=npgf_c, nsgf_set=nsgf_set_c, first_sgf=first_sgf_c, &
                             pgf_radius=pgf_radius_c, sphi=sphi_c, zet=zeta_c)
      CPASSERT(nAO > 0 .AND. nRI > 0)
      max_ao_l = MAXVAL(lmax_a)
      max_ri_l = MAXVAL(lmax_c)
      max_l = MAX(max_ao_l, max_ri_l)
      CALL init_orbital_pointers(MAX(max_l, 2*max_ao_l))
      CALL init_spherical_harmonics(max_l, -1)
      IF (potential%potential_type == do_potential_truncated .OR. &
          potential%potential_type == do_potential_short) THEN
         IF (active_integral_library%coulomb2_library /= library_libint .OR. &
             active_integral_library%coulomb3_library /= library_libint) THEN
            CALL cp_abort(__LOCATION__, &
                          "AUTO_RI range-separated fitting requires LIBINT for "// &
                          "COULOMB_2C and COULOMB_3C")
         END IF
      END IF
      ! Libint initialization takes the maximum angular momentum of one shell,
      ! not the sum of angular momenta entering an integral.
      CALL coulomb_integral_init(context, max_am_2c=max_ri_l, max_am_3c=max_l)
      center = 0.0_dp

      ALLOCATE (M_PQ(nRI, nRI), Int_3c_spherical_all(nAO, nAO, nRI))
      M_PQ = 0.0_dp
      Int_3c_spherical_all = 0.0_dp

      DO iset = 1, ri_basis%nset
         ncoa = npgf_c(iset)*ncoset(lmax_c(iset))
         sgfa = first_sgf_c(1, iset)
         nsgfa = nsgf_set_c(iset)
         radius_a => pgf_radius_c(1:npgf_c(iset), iset)
         DO jset = 1, ri_basis%nset
            ncob = npgf_c(jset)*ncoset(lmax_c(jset))
            sgfb = first_sgf_c(1, jset)
            nsgfb = nsgf_set_c(jset)
            radius_b => pgf_radius_c(1:npgf_c(jset), jset)
            ALLOCATE (Int_2c_cart(ncoa, ncob), Int_2c_spherical(nsgfa, nsgfb))
            Int_2c_cart = 0.0_dp
            CALL compute_coulomb_2c(context, lmin_c(iset), lmax_c(iset), &
                                    lmin_c(jset), lmax_c(jset), &
                                    npgf_c(iset), npgf_c(jset), zeta_c(1:npgf_c(iset), iset), &
                                    zeta_c(1:npgf_c(jset), jset), &
                                    radius_a, radius_b, center, center, Int_2c_cart, potential)
            CALL ab_contract(Int_2c_spherical, Int_2c_cart, sphi_c(:, sgfa:), sphi_c(:, sgfb:), &
                             ncoa, ncob, nsgfa, nsgfb)
            M_PQ(sgfa:sgfa + nsgfa - 1, sgfb:sgfb + nsgfb - 1) = Int_2c_spherical
            DEALLOCATE (Int_2c_spherical, Int_2c_cart)
         END DO
      END DO

      DO iset = 1, ao_basis%nset
         ncoa = npgf_a(iset)*ncoset(lmax_a(iset))
         sgfa = first_sgf_a(1, iset)
         nsgfa = nsgf_set_a(iset)
         radius_a => pgf_radius_a(1:npgf_a(iset), iset)
         DO jset = 1, ao_basis%nset
            ncob = npgf_a(jset)*ncoset(lmax_a(jset))
            sgfb = first_sgf_a(1, jset)
            nsgfb = nsgf_set_a(jset)
            radius_b => pgf_radius_a(1:npgf_a(jset), jset)
            DO kset = 1, ri_basis%nset
               ncoc = npgf_c(kset)*ncoset(lmax_c(kset))
               sgfc = first_sgf_c(1, kset)
               nsgfc = nsgf_set_c(kset)
               radius_c => pgf_radius_c(1:npgf_c(kset), kset)
               ALLOCATE (Int_3c_cart(ncoa, ncob, ncoc), &
                         Int_3c_spherical_block(nsgfa, nsgfb, nsgfc))
               Int_3c_cart = 0.0_dp
               CALL compute_coulomb_3c(context, lmin_a(iset), lmax_a(iset), &
                                       lmin_a(jset), lmax_a(jset), &
                                       lmin_c(kset), lmax_c(kset), npgf_a(iset), npgf_a(jset), &
                                       npgf_c(kset), zeta_a(1:npgf_a(iset), iset), &
                                       zeta_a(1:npgf_a(jset), jset), zeta_c(1:npgf_c(kset), kset), &
                                       radius_a, radius_b, radius_c, center, center, center, &
                                       Int_3c_cart, potential)
               CALL abc_contract(Int_3c_spherical_block, Int_3c_cart, &
                                 sphi_a(:, sgfa:), sphi_a(:, sgfb:), &
                                 sphi_c(:, sgfc:), ncoa, ncob, ncoc, nsgfa, nsgfb, nsgfc)
               Int_3c_spherical_all(sgfa:sgfa + nsgfa - 1, sgfb:sgfb + nsgfb - 1, &
                                    sgfc:sgfc + nsgfc - 1) = Int_3c_spherical_block
               DEALLOCATE (Int_3c_spherical_block, Int_3c_cart)
            END DO
         END DO
      END DO

      Int_3c(:, :, :) = Int_3c_spherical_all
      CALL coulomb_integral_cleanup(context)
      IF (.NOT. ALL(ieee_is_finite(M_PQ))) THEN
         CPABORT("AUTO_RI metric contains invalid values")
      END IF
      IF (.NOT. ALL(ieee_is_finite(Int_3c))) THEN
         CPABORT("AUTO_RI three-center integrals contain invalid values")
      END IF

      CALL timestop(handle)

   END SUBROUTINE compute_int_3c

! **************************************************************************************************
!> \brief Initializes the integral kernels used by the AUTO_RI optimization.
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE initialize_auto_ri_integrals(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'initialize_auto_ri_integrals'

      INTEGER                                            :: handle, ikind, max_ao_l, max_l, &
                                                            max_ri_l, table_lmax

      CALL timeset(routineN, handle)

      CPASSERT(ALLOCATED(bs_env%basis_set_AO))
      CPASSERT(ALLOCATED(bs_env%basis_set_RI))
      CPASSERT(SIZE(bs_env%basis_set_AO) == SIZE(bs_env%basis_set_RI))
      CPASSERT(SIZE(bs_env%basis_set_RI) > 0)
      max_ao_l = 0
      max_ri_l = 0
      DO ikind = 1, SIZE(bs_env%basis_set_RI)
         CPASSERT(ASSOCIATED(bs_env%basis_set_AO(ikind)%gto_basis_set))
         CPASSERT(ASSOCIATED(bs_env%basis_set_RI(ikind)%gto_basis_set))
         max_ao_l = MAX(max_ao_l, MAXVAL(bs_env%basis_set_AO(ikind)%gto_basis_set%lmax))
         max_ri_l = MAX(max_ri_l, MAXVAL(bs_env%basis_set_RI(ikind)%gto_basis_set%lmax))
      END DO
      max_l = MAX(max_ao_l, max_ri_l)
      ! The OS two-center kernel accesses l+1 even without force evaluation.
      CALL init_orbital_pointers(max_l + 1)
      CALL init_spherical_harmonics(max_l, -1)

      IF (bs_env%ri_metric%potential_type == do_potential_truncated) THEN
         ! Cover both the RI-RI two-center and AO-AO-RI three-center kernels.
         table_lmax = MAX(2*max_ri_l + 1, 2*max_ao_l + max_ri_l)
         CALL r12_fundamentals_init(table_lmax, bs_env%ri_metric, bs_env%para_env)
      END IF

      CALL timestop(handle)

   END SUBROUTINE initialize_auto_ri_integrals

! **************************************************************************************************
!> \brief Computes the coupling metric between atom-local RI blocks.
!> \param bs_env ...
!> \param atom_A ...
!> \param atom_B ...
!> \param M_PQ metric block in the large reference RI basis
!> \param ri_potential ...
! **************************************************************************************************
   SUBROUTINE compute_M_PQ_atom_pair(bs_env, atom_A, atom_B, M_PQ, ri_potential)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: atom_A, atom_B
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: M_PQ
      TYPE(coulomb_operator_type), INTENT(IN), OPTIONAL  :: ri_potential

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_M_PQ_atom_pair'

      INTEGER                                            :: atom_1, atom_2, handle, kind_1, kind_2
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: M_PQ_canonical
      TYPE(coulomb_operator_type)                        :: potential

      CALL timeset(routineN, handle)

      CPASSERT(ASSOCIATED(bs_env%ri_rs%particle_set))
      CPASSERT(atom_A >= 1 .AND. atom_A <= bs_env%n_atom)
      CPASSERT(atom_B >= 1 .AND. atom_B <= bs_env%n_atom)
      IF (atom_A >= atom_B) THEN
         atom_1 = atom_A
         atom_2 = atom_B
      ELSE
         atom_1 = atom_B
         atom_2 = atom_A
      END IF
      kind_1 = bs_env%ri_rs%particle_set(atom_1)%atomic_kind%kind_number
      kind_2 = bs_env%ri_rs%particle_set(atom_2)%atomic_kind%kind_number

      IF (PRESENT(ri_potential)) THEN
         IF (ri_potential%potential_type /= do_potential_truncated) THEN
            CPASSERT(ri_potential%potential_type == do_potential_short)
         END IF
         potential = ri_potential
      ELSE
         potential%potential_type = do_potential_coulomb
      END IF
      CALL compute_M_PQ( &
         basis_a=bs_env%basis_set_RI(kind_1)%gto_basis_set, &
         basis_b=bs_env%basis_set_RI(kind_2)%gto_basis_set, &
         center_a=bs_env%ri_rs%particle_set(atom_1)%r, &
         center_b=bs_env%ri_rs%particle_set(atom_2)%r, &
         potential=potential, M_PQ=M_PQ_canonical)

      IF (atom_A >= atom_B) THEN
         CALL MOVE_ALLOC(M_PQ_canonical, M_PQ)
      ELSE
         ALLOCATE (M_PQ(SIZE(M_PQ_canonical, 2), SIZE(M_PQ_canonical, 1)))
         M_PQ(:, :) = TRANSPOSE(M_PQ_canonical)
         DEALLOCATE (M_PQ_canonical)
      END IF

      CALL timestop(handle)

   END SUBROUTINE compute_M_PQ_atom_pair

! **************************************************************************************************
!> \brief Computes one contracted two-center RI metric block (P_A|Q_B).
!> \param basis_a ...
!> \param basis_b ...
!> \param center_a ...
!> \param center_b ...
!> \param potential ...
!> \param M_PQ metric block in the large reference RI basis
! **************************************************************************************************
   SUBROUTINE compute_M_PQ(basis_a, basis_b, center_a, center_b, potential, M_PQ)
      TYPE(gto_basis_set_type), POINTER                  :: basis_a, basis_b
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: center_a, center_b
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: M_PQ

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'compute_M_PQ'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      ALLOCATE (M_PQ(basis_a%nsgf, basis_b%nsgf), source=0.0_dp)
      SELECT CASE (potential%potential_type)
      CASE (do_potential_truncated)
         CALL int_operators_r12_ab_os(operator_truncated, M_PQ, rab=center_b - center_a, &
                                      fba=basis_a, fbb=basis_b, &
                                      r_cutoff=potential%cutoff_radius, calculate_forces=.FALSE.)
      CASE (do_potential_coulomb)
         CALL int_operators_r12_ab_os(operator_coulomb, M_PQ, rab=center_b - center_a, &
                                      fba=basis_a, fbb=basis_b, calculate_forces=.FALSE.)
      CASE (do_potential_short)
         CALL int_operators_r12_ab_os(operator_verfc, M_PQ, rab=center_b - center_a, &
                                      fba=basis_a, fbb=basis_b, &
                                      omega=potential%omega, calculate_forces=.FALSE.)
      CASE DEFAULT
         CPABORT("AUTO_RI two-center metric requires COULOMB, TRUNCATED or SHORT")
      END SELECT

      CALL timestop(handle)

   END SUBROUTINE compute_M_PQ

! **************************************************************************************************
!> \brief Packs normalized atom-local AA coefficients for both paths.
!> \param bs_env Band-structure environment
!> \param U_Pp_A Atom-local contraction coefficients
! **************************************************************************************************
   SUBROUTINE store_AA_basis(bs_env, U_Pp_A)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: U_Pp_A(:, :, :)

      INTEGER                                            :: first, iatom, nopt, nref
      REAL(KIND=dp), ALLOCATABLE                         :: U_Pp_normalized(:, :)

      ALLOCATE (bs_env%auto_ri%U_Pp_atom_offset(bs_env%n_atom))
      ALLOCATE (bs_env%auto_ri%U_Pp_atom( &
                SUM(bs_env%auto_ri%sizes_ref_RI*bs_env%auto_ri%sizes_opt_RI)))
      first = 1
      DO iatom = 1, bs_env%n_atom
         nref = bs_env%auto_ri%sizes_ref_RI(iatom)
         nopt = bs_env%auto_ri%sizes_opt_RI(iatom)
         bs_env%auto_ri%U_Pp_atom_offset(iatom) = first
         IF (nopt > 0) THEN
            ALLOCATE (U_Pp_normalized(nref, nopt))
            U_Pp_normalized(:, :) = U_Pp_A(1:nref, 1:nopt, iatom)
            CALL normalize_RI_coefficients(U_Pp_normalized)
            bs_env%auto_ri%U_Pp_atom(first:first + nref*nopt - 1) = &
               RESHAPE(U_Pp_normalized, [nref*nopt])
            DEALLOCATE (U_Pp_normalized)
         END IF
         first = first + nref*nopt
      END DO
   END SUBROUTINE store_AA_basis

! **************************************************************************************************
!> \brief Sums the four AA density matrices of one atom A over the SCF k mesh (definitions at
!>        compute_B_ij_AA_kaveraged); each rank adds its own k points, the sum lands on the rank that owns A.
!> \param bs_env ...
!> \param iatom ...
!> \param root_rank rank that owns the atom
!> \param coefficients MO coefficients for the cyclically owned SCF k points
!> \param density density matrices (μ, ν, d_occ_energy_weighted/d_empty_energy_weighted/d_occ/d_frontier, spin),
!>        valid on root_rank
! **************************************************************************************************
   SUBROUTINE sum_AA_density_matrices_over_k(bs_env, iatom, root_rank, coefficients, density)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: iatom, root_rank
      COMPLEX(KIND=dp), INTENT(IN)                       :: coefficients(:, :, :, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT), TARGET :: density(:, :, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'sum_AA_density_matrices_over_k'

      COMPLEX(KIND=dp), CONTIGUOUS, POINTER              :: density_buffer(:, :)
      INTEGER                                            :: first, handle, ikp, ikp_local, ispin, &
                                                            last, my_rank, n_ao, n_rank, nstates
      REAL(KIND=dp)                                      :: CBM, E_F, VBM, weight
      REAL(KIND=dp), ALLOCATABLE                         :: occupation(:), weights(:)

      CALL timeset(routineN, handle)

      CPASSERT(ALLOCATED(bs_env%eigenval_scf))
      CPASSERT(ASSOCIATED(bs_env%kpoints_scf_desymm))
      CPASSERT(SIZE(bs_env%eigenval_scf, 2) >= bs_env%nkp_scf_desymm)

      n_ao = bs_env%sizes_AO(iatom)
      nstates = bs_env%n_mo_retained
      CPASSERT(nstates > 0 .AND. nstates <= SIZE(bs_env%eigenval_scf, 1))
      CPASSERT(nstates <= SIZE(coefficients, 2))
      CPASSERT(ALL(bs_env%n_occ(1:bs_env%n_spin) > 0))
      CPASSERT(ALL(bs_env%n_occ(1:bs_env%n_spin) < nstates))
      first = 1 + SUM(bs_env%sizes_AO(:iatom - 1))
      last = first + n_ao - 1
      my_rank = bs_env%para_env%mepos
      n_rank = bs_env%para_env%num_pe
      ALLOCATE (density(n_ao, n_ao, 4, bs_env%n_spin), SOURCE=z_zero)
      ALLOCATE (occupation(nstates), weights(nstates))

      DO ispin = 1, bs_env%n_spin
         SELECT CASE (bs_env%temperature)
         CASE (zero_temperature)
            VBM = MAXVAL(bs_env%eigenval_scf(bs_env%n_occ(ispin), 1:bs_env%nkp_scf_desymm, ispin))
            CBM = MINVAL(bs_env%eigenval_scf(bs_env%n_occ(ispin) + 1, 1:bs_env%nkp_scf_desymm, ispin))
            IF (.NOT. ieee_is_finite(VBM) .OR. .NOT. ieee_is_finite(CBM) .OR. CBM <= VBM) THEN
               CALL cp_abort(__LOCATION__, &
                             "Periodic AUTO_RI k-averaged training requires a finite positive gap; "// &
                             "metals need RI_RS_RPA with SCF%SMEAR METHOD FERMI_DIRAC")
            END IF
            E_F = 0.5_dp*(VBM + CBM)
         CASE (finite_temperature)
            ! occupations f_nk at the chemical potential μ and energy denominators bounded by the lowest
            ! fermionic Matsubara frequency πk_BT
            E_F = bs_env%e_fermi(ispin)
            VBM = E_F
            CBM = E_F
         END SELECT

         DO ikp_local = 1, SIZE(coefficients, 3)
            ikp = (ikp_local - 1)*n_rank + my_rank + 1
            occupation(:) = orbital_occupation(bs_env%eigenval_scf(1:nstates, ikp, ispin) - E_F, bs_env%kT, &
                                               bs_env%temperature)
            weights(:) = 1.0_dp/SQRT((bs_env%eigenval_scf(1:nstates, ikp, ispin) - E_F)**2 + (pi*bs_env%kT)**2)
            weight = bs_env%kpoints_scf_desymm%wkp(ikp)
            CALL accumulate_AA_density_matrices( &
               coefficients(first:last, :nstates, ikp_local, ispin), bs_env%eigenval_scf(1:nstates, ikp, ispin), &
               weights, occupation, weight, VBM, CBM, bs_env%auto_ri%energy_window_below_homo, &
               bs_env%auto_ri%energy_window_above_lumo, density(:, :, d_occ_energy_weighted, ispin), &
               density(:, :, d_empty_energy_weighted, ispin), density(:, :, d_occ, ispin), &
               density(:, :, d_frontier, ispin))
         END DO
      END DO
      density_buffer(1:n_ao, 1:4*n_ao*bs_env%n_spin) => density
      IF (n_rank > 1) CALL bs_env%para_env%sum(density_buffer, root_rank)

      CALL timestop(handle)

   END SUBROUTINE sum_AA_density_matrices_over_k

! **************************************************************************************************
!> \brief Computes the matrix B_ij of atom A that is diagonalised in Eq. (6), with k-points.
!>
!> μ, ν: AOs of atom A; P, Q: reference RI functions of atom A; M_PQ = (P|Q): RI metric of Eq. (1).
!> RI functions i, j with unit metric:  J_μν,i = Σ_P (μν|P) X_Pi,  X^T M X = I.
!>
!> Density matrices of atom A for each spin, from the orbitals C_μn(k) with energies ε_n(k) on the
!> SCF k mesh (weights w_k, Σ_k w_k = 1), not on the band-structure path:
!>   D_occ_energy_weighted   = Σ_k w_k Σ_n f_n(k) g_n(k) C_μn(k) C*_νn(k)
!>   D_empty_energy_weighted = Σ_k w_k Σ_n (1 - f_n(k)) g_n(k) C_μn(k) C*_νn(k)
!>   D_occ                   = Σ_k w_k Σ_n f_n(k) C_μn(k) C*_νn(k)
!>   D_frontier              = Σ_k w_k Σ_{n: ε_n(k) ∈ W_occ} C_μn(k) C*_νn(k)
!> Energy weight g_n(k) = 1/[(ε_n(k)-E_F)² + (πk_BT)²]^(1/2), so that g_i(k) g_a(k') is the weight
!> w_ia of Eq. (5); occupation f_n(k) = 1 or 0 for insulators and Fermi-Dirac at finite temperature T.
!> Insulators: T = 0, E_F = (VBM+CBM)/2 with VBM = max_k ε_HOMO(k), CBM = min_k ε_LUMO(k).
!> Metals: E_F = chemical potential of the SCF, VBM = CBM = E_F.
!> D_occ has no energy weight: it is the k-averaged density matrix of the occupied orbitals.
!> W_occ = [VBM-E_occ, CBM+E_emp] with E_occ = E_emp = OCC_EMPTY_FRONTIER_ORBITAL_WINDOW;
!> D_frontier contains the occupied and the empty orbitals of W_occ.
!>
!> Occupied-empty orbital pairs as in χ, Eq. (3) (GW and RI-RS RPA):
!>   B_transition_ij = Σ_spin Re Tr[J_i D_empty_energy_weighted J_j D_occ_energy_weighted]
!> Orbital pairs of the exchange, Eq. (4):
!>   GW:        B_exchange_ij = Σ_spin Re Tr[J_i D_frontier J_j D_occ]
!>              orbitals of W_occ times all occupied orbitals, as in the exchange self-energy of
!>              the levels in W_occ
!>   RI-RS RPA: B_exchange_ij = Σ_spin Re Tr[J_i D_occ J_j D_occ]
!>              all pairs of two occupied orbitals, as in the exact-exchange energy E^EXX of the
!>              total energy E^DFT - E^xc + E^EXX + E_c^RPA
!> Matrix that is diagonalised (GW and RI-RS RPA), each term divided by its trace:
!>   B_ij = B_transition_ij / Σ_l B_transition_ll + B_exchange_ij / Σ_l B_exchange_ll
!> A term with zero trace is left out; target_norm is the number of terms kept.
!>
!> Every trace runs over the AOs of atom A. Each density matrix is summed over k, so a trace
!> with two density matrices contains the sum over all pairs k, k' of the two orbitals.
!> Transforming the integrals to J first avoids cancellation in X^T B_PQ X.
!> B_ij is fitted on atom A only; it is not a q-resolved GW error norm.
!> Called only on the rank that owns atom A, so that all owners work at the same time.
!> \param bs_env ...
!> \param density density matrices of atom A summed over k, from sum_AA_density_matrices_over_k
!> \param Int_3c ...
!> \param M_PQ ...
!> \param B_ij matrix diagonalised in Eq. (6), in the RI functions i, j with unit metric
!> \param target_norm number of terms in B_ij (1 or 2)
!> \param X_Pi transformation to RI functions with unit metric, X^T M X = I
! **************************************************************************************************
   SUBROUTINE compute_B_ij_AA_kaveraged(bs_env, density, Int_3c, M_PQ, B_ij, target_norm, X_Pi)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      COMPLEX(KIND=dp), INTENT(IN)                       :: density(:, :, :, :)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: Int_3c(:, :, :), M_PQ(:, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: B_ij(:, :)
      REAL(KIND=dp), INTENT(OUT)                         :: target_norm
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: X_Pi(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_B_ij_AA_kaveraged'

      INTEGER                                            :: handle, i, ispin, n_ao, n_ri, rank
      REAL(KIND=dp)                                      :: exchange_norm, transition_norm
      REAL(KIND=dp), ALLOCATABLE                         :: B_exchange(:, :), B_spin(:, :), &
                                                            B_transition(:, :), &
                                                            Int_3c_metric(:, :, :)

      CALL timeset(routineN, handle)

      n_ao = SIZE(Int_3c, 1)
      n_ri = SIZE(Int_3c, 3)
      CALL compute_reference_M_PQ_inv_factor(M_PQ, X_Pi, rank)
      ALLOCATE (Int_3c_metric(n_ao, n_ao, rank))
      Int_3c_metric(:, :, :) = RESHAPE(MATMUL(RESHAPE(Int_3c, [n_ao*n_ao, n_ri]), X_Pi), [n_ao, n_ao, rank])
      ALLOCATE (B_ij(rank, rank), B_exchange(rank, rank), B_spin(rank, rank), B_transition(rank, rank), SOURCE=0.0_dp)

      DO ispin = 1, bs_env%n_spin
         ! GW and RI-RS RPA:
         ! B_transition_ij = Σ_spin Re Tr[J_i D_empty_energy_weighted J_j D_occ_energy_weighted]
         CALL contract_B_PQ_density(Int_3c_metric, density(:, :, d_empty_energy_weighted, ispin), &
                                    density(:, :, d_occ_energy_weighted, ispin), B_spin)
         B_transition(:, :) = B_transition + B_spin
         IF (bs_env%auto_ri%fit_all_occ_occ_pairs) THEN
            ! RI-RS RPA: B_exchange_ij = Σ_spin Re Tr[J_i D_occ J_j D_occ]
            CALL contract_B_PQ_density(Int_3c_metric, density(:, :, d_occ, ispin), density(:, :, d_occ, ispin), B_spin)
         ELSE
            ! GW: B_exchange_ij = Σ_spin Re Tr[J_i D_frontier J_j D_occ]
            CALL contract_B_PQ_density(Int_3c_metric, density(:, :, d_frontier, ispin), density(:, :, d_occ, ispin), &
                                       B_spin)
         END IF
         B_exchange(:, :) = B_exchange + B_spin
      END DO

      transition_norm = SUM([(B_transition(i, i), i=1, rank)])
      exchange_norm = SUM([(B_exchange(i, i), i=1, rank)])
      ! B_ij = B_transition_ij/transition_norm + B_exchange_ij/exchange_norm
      CALL normalize_transition_and_exchange_targets(B_transition, B_exchange, &
                                                     transition_norm, exchange_norm, target_norm)
      B_ij(:, :) = B_transition
      CALL timestop(handle)

   END SUBROUTINE compute_B_ij_AA_kaveraged

! **************************************************************************************************
!> \brief Adds one k-point to the four density matrices of one atom A (μ, ν: AOs of atom A).
!> \param C_mu_n orbital coefficients C_μn(k) on the AOs of atom A
!> \param eigenval orbital energies ε_n(k)
!> \param weights energy weights g_n(k) = 1/[(ε_n(k)-E_F)² + (πk_BT)²]^(1/2)
!> \param occupation occupations 0 <= f_n(k) <= 1: orbital n enters the occupied density matrices
!>        with f_n(k) and the empty one with 1 - f_n(k)
!> \param wk k-point weight w_k
!> \param VBM largest energy of the highest occupied orbital over all k
!> \param CBM smallest energy of the lowest empty orbital over all k
!> \param energy_window_below_vbm E_occ
!> \param energy_window_above_cbm E_emp
!> \param D_occ_energy_weighted Σ_k w_k Σ_n f_n(k) g_n(k) C_μn(k) C*_νn(k)
!> \param D_empty_energy_weighted Σ_k w_k Σ_n (1 - f_n(k)) g_n(k) C_μn(k) C*_νn(k)
!> \param D_occ Σ_k w_k Σ_n f_n(k) C_μn(k) C*_νn(k), without energy weight
!> \param D_frontier Σ_k w_k Σ_n C_μn(k) C*_νn(k) over all n with VBM-E_occ <= ε_n(k) <= CBM+E_emp
! **************************************************************************************************
   SUBROUTINE accumulate_AA_density_matrices(C_mu_n, eigenval, weights, occupation, wk, VBM, CBM, &
                                             energy_window_below_vbm, energy_window_above_cbm, &
                                             D_occ_energy_weighted, D_empty_energy_weighted, D_occ, &
                                             D_frontier)
      COMPLEX(KIND=dp), INTENT(IN)                       :: C_mu_n(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: eigenval(:), weights(:), occupation(:), &
                                                            wk, VBM, CBM, energy_window_below_vbm, &
                                                            energy_window_above_cbm
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: D_occ_energy_weighted(:, :), &
                                                            D_empty_energy_weighted(:, :), &
                                                            D_occ(:, :), D_frontier(:, :)

      COMPLEX(KIND=dp)                                   :: product
      INTEGER                                            :: imode, imu, inu

      DO imode = 1, SIZE(eigenval)
         DO inu = 1, SIZE(C_mu_n, 1)
            DO imu = 1, SIZE(C_mu_n, 1)
               product = wk*C_mu_n(imu, imode)*CONJG(C_mu_n(inu, imode))
               IF (occupation(imode) > 0.0_dp) THEN
                  D_occ_energy_weighted(imu, inu) = D_occ_energy_weighted(imu, inu) + &
                                                    occupation(imode)*weights(imode)*product
                  D_occ(imu, inu) = D_occ(imu, inu) + occupation(imode)*product
               END IF
               IF (occupation(imode) < 1.0_dp) THEN
                  D_empty_energy_weighted(imu, inu) = D_empty_energy_weighted(imu, inu) + &
                                                      (1.0_dp - occupation(imode))*weights(imode)*product
               END IF
               IF (eigenval(imode) >= VBM - energy_window_below_vbm .AND. &
                   eigenval(imode) <= CBM + energy_window_above_cbm) THEN
                  D_frontier(imu, inu) = D_frontier(imu, inu) + product
               END IF
            END DO
         END DO
      END DO

   END SUBROUTINE accumulate_AA_density_matrices

! **************************************************************************************************
!> \brief Computes B_PQ = Re Tr[J_P D_right J_Q D_left] with J_μν,P = Int_3c(μ,ν,P), with real matrix
!>        products: Re[D_right J_Q D_left] = Re D_right J_Q Re D_left - Im D_right J_Q Im D_left.
!> \param Int_3c three-center integrals J_μν,P of one atom
!> \param D_right density matrix between J_P and J_Q
!> \param D_left density matrix after J_Q
!> \param B_PQ ...
! **************************************************************************************************
   SUBROUTINE contract_B_PQ_density(Int_3c, D_right, D_left, B_PQ)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: Int_3c(:, :, :)
      COMPLEX(KIND=dp), INTENT(IN)                       :: D_right(:, :), D_left(:, :)
      REAL(KIND=dp), INTENT(OUT)                         :: B_PQ(:, :)

      INTEGER                                            :: iq, n_ao, n_ri
      REAL(KIND=dp), ALLOCATABLE :: D_left_im(:, :), D_left_re(:, :), D_right_im(:, :), &
         D_right_re(:, :), I_D_im(:, :), I_D_re(:, :), weighted(:, :, :)

      n_ao = SIZE(Int_3c, 1)
      n_ri = SIZE(Int_3c, 3)
      ALLOCATE (D_right_re(n_ao, n_ao), D_right_im(n_ao, n_ao), D_left_re(n_ao, n_ao), D_left_im(n_ao, n_ao))
      D_right_re(:, :) = REAL(D_right, KIND=dp)
      D_right_im(:, :) = AIMAG(D_right)
      D_left_re(:, :) = REAL(D_left, KIND=dp)
      D_left_im(:, :) = AIMAG(D_left)
      ALLOCATE (I_D_re(n_ao, n_ao), I_D_im(n_ao, n_ao), weighted(n_ao, n_ao, n_ri))
      DO iq = 1, n_ri
         CALL dgemm('N', 'N', n_ao, n_ao, n_ao, 1.0_dp, Int_3c(:, :, iq), n_ao, D_left_re, n_ao, 0.0_dp, I_D_re, n_ao)
         CALL dgemm('N', 'N', n_ao, n_ao, n_ao, 1.0_dp, Int_3c(:, :, iq), n_ao, D_left_im, n_ao, 0.0_dp, I_D_im, n_ao)
         ! weighted(:, :, Q) = (Re[D_right J_Q D_left])^T
         CALL dgemm('T', 'T', n_ao, n_ao, n_ao, 1.0_dp, I_D_re, n_ao, D_right_re, n_ao, 0.0_dp, weighted(:, :, iq), n_ao)
         CALL dgemm('T', 'T', n_ao, n_ao, n_ao, -1.0_dp, I_D_im, n_ao, D_right_im, n_ao, 1.0_dp, weighted(:, :, iq), n_ao)
      END DO
      CALL dgemm('T', 'N', n_ri, n_ri, n_ao*n_ao, 1.0_dp, Int_3c, n_ao*n_ao, weighted, n_ao*n_ao, 0.0_dp, B_PQ, n_ri)
      B_PQ = 0.5_dp*(B_PQ + TRANSPOSE(B_PQ))

   END SUBROUTINE contract_B_PQ_density

! **************************************************************************************************
!> \brief Solves eigenvalue problem B^A U^A=M^A U^A λ^A in Eq. (6).
!>
!>        Columns are ordered from the largest to the smallest λ^A.
!>        Columns are retained when λ_i/λ_max >= eigenval_threshold.
!> \param M_PQ metric of the large reference RI basis
!> \param X_Pi inverse metric factor with X^T M X = I
!> \param B_PQ normalized target X^T B^A X, formed directly from transformed integrals
!> \param target_normalization ...
!> \param U_Pp_A selected AA contractions from the large RI basis P to optimized functions p
!> \param eigenval normalized target eigenvalues in descending order
! **************************************************************************************************
   SUBROUTINE solve_AA_eigenproblem_periodic(M_PQ, X_Pi, B_PQ, target_normalization, U_Pp_A, eigenval)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: M_PQ, X_Pi, B_PQ
      REAL(KIND=dp), INTENT(IN)                          :: target_normalization
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: U_Pp_A
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: eigenval

      CHARACTER(LEN=*), PARAMETER :: routineN = 'solve_AA_eigenproblem_periodic'

      CHARACTER(LEN=256)                                 :: diagnostic
      INTEGER                                            :: handle, i, iortho, j, M_PQ_rank, n, nret
      REAL(KIND=dp)                                      :: largest_score, metric_defect, &
                                                            relative_fitting_defect
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eigenval_B, eigenval_M
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: B_ij, M_pp_check, U_ij, U_Pp_A_rotated

      CALL timeset(routineN, handle)

      n = SIZE(M_PQ, 1)
      CPASSERT(n > 0)
      CPASSERT(SIZE(M_PQ, 2) == n)
      M_PQ_rank = SIZE(X_Pi, 2)
      CPASSERT(SIZE(X_Pi, 1) == n)
      CPASSERT(ALL(SHAPE(B_PQ) == [M_PQ_rank, M_PQ_rank]))
      CPASSERT(target_normalization > 0.0_dp)

      ALLOCATE (B_ij(M_PQ_rank, M_PQ_rank))
      B_ij(:, :) = 0.5_dp*(B_PQ + TRANSPOSE(B_PQ))/target_normalization
      ALLOCATE (U_ij, source=B_ij)
      ALLOCATE (eigenval_B(M_PQ_rank))
      CALL diamat_all(U_ij, eigenval_B, dac=.TRUE.)
      largest_score = MAXVAL(eigenval_B)
      IF (largest_score <= 0.0_dp) THEN
         CPABORT("AUTO_RI conditioned atom-local eigensolver failed")
      END IF
      ! Only positive target modes can contribute to the optimized RI basis.
      ! Discard negative modes after diagonalization; they are never selected.
      eigenval_B(:) = MAX(eigenval_B, 0.0_dp)
      nret = COUNT(eigenval_B/largest_score >= relative_target_eigenval_threshold)
      ALLOCATE (U_Pp_A(n, nret), eigenval(M_PQ_rank))
      DO i = 1, M_PQ_rank
         eigenval(i) = eigenval_B(M_PQ_rank - i + 1)
      END DO
      eigenval(nret + 1:) = 0.0_dp
      DO i = 1, nret
         j = M_PQ_rank - i + 1
         U_Pp_A(:, i) = MATMUL(X_Pi, U_ij(:, j))
      END DO

      relative_fitting_defect = 1.0_dp
      DO i = 1, nret
         j = M_PQ_rank - i + 1
         relative_fitting_defect = relative_fitting_defect - &
                                   DOT_PRODUCT(U_ij(:, j), MATMUL(B_ij, U_ij(:, j)))
      END DO
      IF (ABS(relative_fitting_defect) < conditioned_negative_eigenval_tolerance) THEN
         relative_fitting_defect = 0.0_dp
      END IF
      ! A projection cannot capture more than the exact product norm.
      IF (relative_fitting_defect < -conditioned_negative_eigenval_tolerance .OR. &
          relative_fitting_defect > 1.0_dp + conditioned_negative_eigenval_tolerance) THEN
         WRITE (diagnostic, '(A,ES13.5,A,ES13.5,A,ES13.5,A,I0)') &
            'AUTO_RI AA defect=', relative_fitting_defect, &
            ' min eig=', MINVAL(eigenval_B), &
            ' max eig=', largest_score, ' kept=', nret
         CPABORT(TRIM(diagnostic))
      END IF
      IF (nret > 0) THEN
         ALLOCATE (M_pp_check(nret, nret), eigenval_M(nret), U_Pp_A_rotated(n, nret))
         M_pp_check(:, :) = MATMUL(TRANSPOSE(U_Pp_A), &
                                   MATMUL(0.5_dp*(M_PQ + TRANSPOSE(M_PQ)), U_Pp_A))
         CALL diamat_all(M_pp_check, eigenval_M, dac=.TRUE.)
         IF (MINVAL(eigenval_M) <= reference_M_eigenval_threshold) THEN
            CPABORT("AUTO_RI conditioned atom-local eigensolver failed")
         END IF
         U_Pp_A_rotated(:, :) = MATMUL(U_Pp_A, M_pp_check)
         DO i = 1, nret
            U_Pp_A_rotated(:, i) = U_Pp_A_rotated(:, i)/SQRT(eigenval_M(i))
         END DO
         U_Pp_A(:, :) = MATMUL(U_Pp_A_rotated, TRANSPOSE(M_pp_check))
         ! Refine M-orthogonality when whitening the reference metric amplifies roundoff.
         DO iortho = 1, 5
            M_pp_check(:, :) = MATMUL(TRANSPOSE(U_Pp_A), &
                                      MATMUL(0.5_dp*(M_PQ + TRANSPOSE(M_PQ)), U_Pp_A))
            DO i = 1, nret
               M_pp_check(i, i) = M_pp_check(i, i) - 1.0_dp
            END DO
            metric_defect = MAXVAL(ABS(M_pp_check))
            IF (metric_defect < eps_metric_defect) EXIT
            IF (iortho == 5) EXIT
            DO i = 1, nret
               M_pp_check(i, i) = M_pp_check(i, i) + 1.0_dp
            END DO
            CALL diamat_all(M_pp_check, eigenval_M, dac=.TRUE.)
            IF (MINVAL(eigenval_M) <= reference_M_eigenval_threshold) THEN
               CPABORT("AUTO_RI selected atom-local metric is singular")
            END IF
            U_Pp_A_rotated(:, :) = MATMUL(U_Pp_A, M_pp_check)
            DO i = 1, nret
               U_Pp_A_rotated(:, i) = U_Pp_A_rotated(:, i)/SQRT(eigenval_M(i))
            END DO
            U_Pp_A(:, :) = MATMUL(U_Pp_A_rotated, TRANSPOSE(M_pp_check))
         END DO
         IF (metric_defect >= eps_metric_defect) THEN
            WRITE (diagnostic, '(A,ES13.5,A,I0)') &
               'AUTO_RI selected atom metric defect=', metric_defect, ' refinements=', iortho
            CPABORT(TRIM(diagnostic))
         END IF
      END IF

      CALL timestop(handle)

   END SUBROUTINE solve_AA_eigenproblem_periodic

! **************************************************************************************************
!> \brief Selects the requested RI sizes from the largest positive eigenvalues.
!> Scores within sqrt(machine epsilon) times the largest target score are numerically tied.
!> Each group is anchored at its largest score; in the partially retained group, prefer the
!> least populated block, then its index. Sorting and integer level filling retain descending
!> prefixes in O(N log N + nblock log nmode), with at most the tolerance lost per selected mode.
!> \param eigenval_by_block descending eigenvalues; zero pads unavailable modes
!> \param RI_size_requested requested total number of functions
!> \param RI_size_minimum minimum retained size in every nonempty block
!> \param sizes_RI_selected number retained from each block
! **************************************************************************************************
   SUBROUTINE select_RI_sizes_periodic(eigenval_by_block, RI_size_requested, RI_size_minimum, &
                                       sizes_RI_selected)
      REAL(KIND=dp), INTENT(IN)                          :: eigenval_by_block(:, :)
      INTEGER, INTENT(IN)                                :: RI_size_requested, RI_size_minimum
      INTEGER, INTENT(OUT)                               :: sizes_RI_selected(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'select_RI_sizes_periodic'

      INTEGER                                            :: handle, i, iblock, ifirst, ilast, lower, &
                                                            middle, n, nmode, npositive, &
                                                            remaining, upper
      INTEGER, ALLOCATABLE                               :: capacity(:), indices(:)
      REAL(KIND=dp)                                      :: tolerance
      REAL(KIND=dp), ALLOCATABLE                         :: values(:)

      CALL timeset(routineN, handle)

      nmode = SIZE(eigenval_by_block, 1)
      n = SIZE(eigenval_by_block)
      CPASSERT(SIZE(sizes_RI_selected) == SIZE(eigenval_by_block, 2))
      CPASSERT(RI_size_minimum >= 0)
      sizes_RI_selected(:) = 0
      IF (n > 0) THEN
         ALLOCATE (values(n), indices(n))
         tolerance = SQRT(EPSILON(1.0_dp))*MAXVAL(ABS(eigenval_by_block))
         values(:) = -RESHAPE(eigenval_by_block, [n])
         DO iblock = 1, SIZE(sizes_RI_selected)
            sizes_RI_selected(iblock) = &
               MIN(RI_size_minimum, COUNT(eigenval_by_block(:, iblock) > 0.0_dp))
            values((iblock - 1)*nmode + 1: &
                   (iblock - 1)*nmode + sizes_RI_selected(iblock)) = 0.0_dp
         END DO
         CALL sort(values, n, indices)
         npositive = COUNT(values < 0.0_dp)
         remaining = MIN(MAX(0, RI_size_requested - SUM(sizes_RI_selected)), npositive)
         ifirst = 1
         DO WHILE (remaining > 0)
            ilast = ifirst
            DO WHILE (ilast < npositive)
               IF (values(ilast + 1) - values(ifirst) > tolerance) EXIT
               ilast = ilast + 1
            END DO
            IF (ilast - ifirst + 1 <= remaining) THEN
               DO i = ifirst, ilast
                  iblock = (indices(i) - 1)/nmode + 1
                  sizes_RI_selected(iblock) = sizes_RI_selected(iblock) + 1
               END DO
               remaining = remaining - (ilast - ifirst + 1)
               ifirst = ilast + 1
            ELSE
               ALLOCATE (capacity(SIZE(sizes_RI_selected)), SOURCE=0)
               DO i = ifirst, ilast
                  iblock = (indices(i) - 1)/nmode + 1
                  capacity(iblock) = capacity(iblock) + 1
               END DO
               ! Fill the boundary group to a common block size; resolve the last layer by index.
               lower = MINVAL(sizes_RI_selected)
               upper = MAXVAL(sizes_RI_selected + capacity)
               DO WHILE (upper - lower > 1)
                  middle = lower + (upper - lower)/2
                  IF (SUM(MIN(capacity, MAX(0, middle - sizes_RI_selected))) <= remaining) THEN
                     lower = middle
                  ELSE
                     upper = middle
                  END IF
               END DO
               DO iblock = 1, SIZE(sizes_RI_selected)
                  i = MIN(capacity(iblock), MAX(0, lower - sizes_RI_selected(iblock)))
                  sizes_RI_selected(iblock) = sizes_RI_selected(iblock) + i
                  capacity(iblock) = capacity(iblock) - i
                  remaining = remaining - i
               END DO
               DO iblock = 1, SIZE(sizes_RI_selected)
                  IF (remaining == 0) EXIT
                  IF (capacity(iblock) == 0 .OR. sizes_RI_selected(iblock) /= lower) CYCLE
                  sizes_RI_selected(iblock) = sizes_RI_selected(iblock) + 1
                  remaining = remaining - 1
               END DO
               CPASSERT(remaining == 0)
            END IF
         END DO
         CALL complete_degenerate_multiplets(eigenval_by_block, sizes_RI_selected)
      END IF

      CALL timestop(handle)

   END SUBROUTINE select_RI_sizes_periodic

! **************************************************************************************************
!> \brief Extends the selected sizes such that no degenerate multiplet is split: a block also takes
!>        its next mode while that eigenvalue equals the smallest selected eigenvalue of any block
!>        within degenerate_eigenval_tolerance. A split multiplet would make the RI basis depend on
!>        the arbitrary eigenvectors inside the multiplet and break the symmetry between equivalent
!>        atoms.
!> \param eigenval_by_block descending eigenvalues; zero pads unavailable modes
!> \param sizes_RI_selected number of modes selected from each block, extended on return
! **************************************************************************************************
   SUBROUTINE complete_degenerate_multiplets(eigenval_by_block, sizes_RI_selected)
      REAL(KIND=dp), INTENT(IN)                          :: eigenval_by_block(:, :)
      INTEGER, INTENT(INOUT)                             :: sizes_RI_selected(:)

      INTEGER                                            :: iblock, jblock
      LOGICAL                                            :: extended
      REAL(KIND=dp)                                      :: next_eigenval, smallest_selected

      extended = .TRUE.
      DO WHILE (extended)
         extended = .FALSE.
         DO iblock = 1, SIZE(sizes_RI_selected)
            IF (sizes_RI_selected(iblock) >= SIZE(eigenval_by_block, 1)) CYCLE
            next_eigenval = eigenval_by_block(sizes_RI_selected(iblock) + 1, iblock)
            IF (next_eigenval <= 0.0_dp) CYCLE
            DO jblock = 1, SIZE(sizes_RI_selected)
               IF (sizes_RI_selected(jblock) == 0) CYCLE
               smallest_selected = eigenval_by_block(sizes_RI_selected(jblock), jblock)
               IF (ABS(next_eigenval - smallest_selected) <= degenerate_eigenval_tolerance*smallest_selected) THEN
                  sizes_RI_selected(iblock) = sizes_RI_selected(iblock) + 1
                  extended = .TRUE.
                  EXIT
               END IF
            END DO
         END DO
      END DO

   END SUBROUTINE complete_degenerate_multiplets

END MODULE gw_auto_ri_generate_RI_basis
