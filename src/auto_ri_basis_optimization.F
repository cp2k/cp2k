!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Automatic RI basis set optimization for molecular and periodic GW, RPA and HFX.
!> \par History
!>      09.2026 created [Jan Wilhelm]
! **************************************************************************************************
MODULE auto_ri_basis_optimization
   USE atomic_kind_types,               ONLY: atomic_kind_type,&
                                              get_atomic_kind,&
                                              get_atomic_kind_set
   USE auto_basis,                      ONLY: create_ri_aux_basis_set
   USE auto_ri_integrals,               ONLY: add_RI_metric_regularization,&
                                              compute_M_pq_inv_and_V_pq_molecular,&
                                              compute_int_3c,&
                                              compute_reference_M_PQ_inv_factor,&
                                              initialize_auto_ri_integrals,&
                                              reference_M_eigenval_threshold,&
                                              reference_RI_metric_is_indefinite
   USE auto_ri_types,                   ONLY: auto_ri_type
   USE aux_basis_set,                   ONLY: create_aux_basis
   USE basis_set_container_types,       ONLY: add_basis_set_to_container
   USE basis_set_types,                 ONLY: deallocate_gto_basis_set,&
                                              get_gto_basis_set,&
                                              gto_basis_set_p_type,&
                                              gto_basis_set_type,&
                                              init_orb_basis_set,&
                                              sort_gto_basis_set
   USE coulomb_integral_interface,      ONLY: coulomb_operator_type
   USE cp_cfm_types,                    ONLY: cp_cfm_type
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_fm_types,                     ONLY: cp_fm_get_info,&
                                              cp_fm_type
   USE ieee_arithmetic,                 ONLY: ieee_is_finite
   USE input_section_types,             ONLY: section_vals_val_get
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: default_string_length,&
                                              dp
   USE kpoint_types,                    ONLY: kpoint_type
   USE libint_wrapper,                  ONLY: libint_max_am
   USE local_gemm_api,                  ONLY: LOCAL_GEMM_PU_HOST,&
                                              local_gemm_ctxt_type
   USE machine,                         ONLY: m_walltime
   USE mathconstants,                   ONLY: pi,&
                                              z_zero
   USE mathlib,                         ONLY: diamat_all
   USE message_passing,                 ONLY: mp_para_env_type
   USE orbital_pointers,                ONLY: init_orbital_pointers
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              qs_kind_type
   USE ri_rs_api,                       ONLY: mo_coefficients_of_rank,&
                                              ri_rs_env
   USE smearing_utils,                  ONLY: fermi_dirac_occupation
   USE util,                            ONLY: sort
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'auto_ri_basis_optimization'

   ! Reject non-positive-semidefinite M_PQ or B_PQ spectra.
   REAL(KIND=dp), PARAMETER :: conditioned_negative_eigenval_tolerance = SQRT(EPSILON(1.0_dp))
   ! Largest accepted deviation of the periodic AA metric from the identity after refinement.
   REAL(KIND=dp), PARAMETER :: eps_metric_defect = 1.0E-7_dp
   ! Target eigenvalues that agree to this relative tolerance belong to one degenerate multiplet
   ! (site symmetry of an atom, symmetry-equivalent atoms); a multiplet is kept as a whole.
   REAL(KIND=dp), PARAMETER :: degenerate_eigenval_tolerance = 1.0E-6_dp
   ! ratio of neighbouring exponents above the only exponent of a set of the reference RI pool
   REAL(KIND=dp), PARAMETER :: default_exponent_ratio = 1.8_dp
   ! Third index of the k-summed AA density matrices of the periodic AUTO_RI target
   INTEGER, PARAMETER :: d_empty_energy_weighted = 2, d_frontier = 4, d_occ = 3, d_occ_energy_weighted = 1

   PUBLIC :: auto_ri_basis_of_first_geometry, create_auto_ri_reference_pool, generate_auto_ri_basis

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
!> \brief Reference RI pool of AUTO_RI. Kinds without a user-given RI_AUX basis get an automatic pool
!>        that starts at the level of the default automatic RI_AUX basis and is enlarged level by level
!>        until it holds at least 1.5 times the requested number NINT(RI_AO_RATIO*N_AO) of RI functions,
!>        or until a denser pool would make the atom-local RI metric numerically indefinite.
!> \param qs_env ...
!> \param ao_basis_type basis whose products the RI basis fits: "ORB", or "AUX_FIT" for ADMM
!> \param auto_ri AUTO_RI settings
!> \param ri_metric RI metric
!> \param para_env ranks
!> \param unit_nr output unit
!> \param ao_basis_set basis sets whose products the RI basis fits, instead of ao_basis_type of the
!>        kinds (the valence basis of all-electron GW)
!> \param up_to_steepest_product exponents of the pool up to the steepest product of two AO
!>        functions, see create_uncontracted_RI_pool (default: .FALSE.)
! **************************************************************************************************
   SUBROUTINE create_auto_ri_reference_pool(qs_env, ao_basis_type, auto_ri, ri_metric, para_env, &
                                            unit_nr, ao_basis_set, up_to_steepest_product)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      CHARACTER(LEN=*), INTENT(IN)                       :: ao_basis_type
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      TYPE(coulomb_operator_type), INTENT(IN)            :: ri_metric
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(IN)                                :: unit_nr
      TYPE(gto_basis_set_p_type), DIMENSION(:), &
         INTENT(IN), OPTIONAL                            :: ao_basis_set
      LOGICAL, INTENT(IN), OPTIONAL                      :: up_to_steepest_product

      CHARACTER(LEN=*), PARAMETER :: routineN = 'create_auto_ri_reference_pool'

      CHARACTER(LEN=2)                                   :: element_symbol
      CHARACTER(LEN=256)                                 :: message
      INTEGER                                            :: handle, ikind, maxl, n_AO, n_pool, &
                                                            n_RI_requested, nkind, nsgf, &
                                                            pool_level, sort_basis
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: lmax_pool_of_kind, natom_of_kind
      LOGICAL                                            :: kind_pool_unusable, largest_pool, &
                                                            my_up_to_steepest_product, &
                                                            pool_unusable
      LOGICAL, ALLOCATABLE, DIMENSION(:)                 :: ri_aux_given
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(gto_basis_set_p_type), ALLOCATABLE, &
         DIMENSION(:)                                    :: pool_basis
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL timeset(routineN, handle)

      my_up_to_steepest_product = .FALSE.
      IF (PRESENT(up_to_steepest_product)) my_up_to_steepest_product = up_to_steepest_product
      CALL get_qs_env(qs_env, atomic_kind_set=atomic_kind_set, qs_kind_set=qs_kind_set, &
                      nkind=nkind, dft_control=dft_control)
      CALL section_vals_val_get(qs_env%input, "DFT%SORT_BASIS", i_val=sort_basis)
      CALL get_atomic_kind_set(atomic_kind_set, natom_of_kind=natom_of_kind)
      ALLOCATE (pool_basis(nkind), ri_aux_given(nkind))
      n_AO = 0
      DO ikind = 1, nkind
         CALL get_qs_kind(qs_kind_set(ikind), basis_set=orb_basis, basis_type=ao_basis_type)
         IF (PRESENT(ao_basis_set)) orb_basis => ao_basis_set(ikind)%gto_basis_set
         n_AO = n_AO + natom_of_kind(ikind)*orb_basis%nsgf
         NULLIFY (pool_basis(ikind)%gto_basis_set)
         CALL get_qs_kind(qs_kind_set(ikind), basis_set=pool_basis(ikind)%gto_basis_set, &
                          basis_type="RI_AUX")
         ri_aux_given(ikind) = ASSOCIATED(pool_basis(ikind)%gto_basis_set)
      END DO
      n_RI_requested = NINT(auto_ri%ri_ao_ratio*REAL(n_AO, dp))
      ! largest l of the reference RI pool of every element: AUTO_RI%LMAX, or by default the largest
      ! l of the AO basis plus 2, at most the largest l of libint in this build
      IF (auto_ri%lmax > libint_max_am) THEN
         CALL cp_abort(__LOCATION__, "AUTO_RI%LMAX is larger than the largest l of libint in this "// &
                       "build; choose a smaller value.")
      END IF
      ALLOCATE (lmax_pool_of_kind(nkind))
      DO ikind = 1, nkind
         IF (auto_ri%lmax >= 0) THEN
            lmax_pool_of_kind(ikind) = auto_ri%lmax
            CYCLE
         END IF
         CALL get_qs_kind(qs_kind_set(ikind), basis_set=orb_basis, basis_type=ao_basis_type)
         IF (PRESENT(ao_basis_set)) orb_basis => ao_basis_set(ikind)%gto_basis_set
         CALL get_gto_basis_set(orb_basis, maxl=maxl)
         lmax_pool_of_kind(ikind) = MIN(maxl + 2, libint_max_am)
         IF (maxl + 2 > libint_max_am .AND. .NOT. ri_aux_given(ikind)) THEN
            CALL get_atomic_kind(atomic_kind_set(ikind), element_symbol=element_symbol)
            WRITE (message, '(A,I0,A,I0,A,I0,A)') "AUTO_RI: the RI functions of "//TRIM(element_symbol)// &
               " would go up to l = ", maxl + 2, ", but libint of this build has only l up to ", &
               libint_max_am, ": l is limited to ", libint_max_am, ". Builds with a larger libint l "// &
               "can differ; set LMAX to avoid this."
            CALL cp_warn(__LOCATION__, TRIM(message))
         END IF
      END DO

      pool_level = dft_control%auto_basis_ri_aux
      largest_pool = .FALSE.
      DO
         n_pool = 0
         pool_unusable = .FALSE.
         DO ikind = 1, nkind
            IF (.NOT. ri_aux_given(ikind)) THEN
               NULLIFY (pool_basis(ikind)%gto_basis_set)
               CALL get_qs_kind(qs_kind_set(ikind), basis_set=orb_basis, basis_type=ao_basis_type)
               IF (PRESENT(ao_basis_set)) orb_basis => ao_basis_set(ikind)%gto_basis_set
               CALL create_uncontracted_RI_pool(pool_basis(ikind)%gto_basis_set, qs_kind_set(ikind), &
                                                orb_basis, pool_level, lmax_pool_of_kind(ikind), &
                                                my_up_to_steepest_product, sort_basis)
               pool_basis(ikind)%gto_basis_set%norm_type = 2
               CALL init_orb_basis_set(pool_basis(ikind)%gto_basis_set)
               kind_pool_unusable = reference_RI_metric_is_indefinite( &
                                    auto_ri, ri_metric, para_env, orb_basis, pool_basis(ikind)%gto_basis_set)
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

      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T2,A,T71,I10)') &
            'AUTO_RI| Requested number of RI functions:', n_RI_requested
         DO ikind = 1, nkind
            IF (ri_aux_given(ikind)) CYCLE
            CALL get_atomic_kind(atomic_kind_set(ikind), element_symbol=element_symbol)
            WRITE (unit_nr, '(T2,A,T71,I10)') 'AUTO_RI| Largest angular momentum of the reference '// &
               'RI pool of '//TRIM(element_symbol)//':', lmax_pool_of_kind(ikind)
         END DO
         WRITE (unit_nr, '(T2,A,T71,I10)') &
            'AUTO_RI| Functions in the reference RI pool:', n_pool
      END IF
      IF (n_pool < n_RI_requested) THEN
         CALL cp_warn(__LOCATION__, &
                      "AUTO_RI: the largest usable reference RI pool has fewer functions "// &
                      "than RI_AO_RATIO requests; all functions of the pool are used.")
      END IF
      DEALLOCATE (lmax_pool_of_kind, natom_of_kind, pool_basis, ri_aux_given)

      CALL timestop(handle)

   END SUBROUTINE create_auto_ri_reference_pool

! **************************************************************************************************
!> \brief Reference RI pool of one atomic kind: the automatic RI_AUX basis of level MIN(pool_level, 3)
!>        with every exponent as its own function (no contraction, no summed diffuse function) and
!>        angular momenta up to lmax_ref_pool. A level above 3 shrinks the ratio of
!>        neighbouring exponents of every set from b to b^(3/pool_level) over the same exponent range.
!>        The automatic RI_AUX basis ends below the steepest products of two AO functions. With
!>        up_to_steepest_product, every set goes on with the same ratio up to twice the largest AO
!>        exponent, which the diffuse parts of all-electron AO functions need.
!> \param pool_basis ...
!> \param qs_kind ...
!> \param orb_basis basis whose products the RI basis fits
!> \param pool_level ...
!> \param lmax_ref_pool largest angular momentum of the pool functions
!> \param up_to_steepest_product exponents up to twice the largest exponent of orb_basis
!> \param sort_basis ...
! **************************************************************************************************
   SUBROUTINE create_uncontracted_RI_pool(pool_basis, qs_kind, orb_basis, pool_level, &
                                          lmax_ref_pool, up_to_steepest_product, sort_basis)
      TYPE(gto_basis_set_type), POINTER                  :: pool_basis
      TYPE(qs_kind_type), INTENT(IN)                     :: qs_kind
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis
      INTEGER, INTENT(IN)                                :: pool_level, lmax_ref_pool
      LOGICAL, INTENT(IN)                                :: up_to_steepest_product
      INTEGER, INTENT(IN)                                :: sort_basis

      CHARACTER(LEN=default_string_length)               :: bsname
      INTEGER                                            :: ipgf, iset, k, nset, nset_pool
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: lmax_pool, lmin_pool, npgf_dense, &
                                                            npgf_pool, npgf_steeper
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: nl_pool
      INTEGER, DIMENSION(:), POINTER                     :: lmax, lmin, npgf
      REAL(KIND=dp)                                      :: zmax, zmin
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: exponent_ratio, largest_exponent
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: zet_pool
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: zet
      TYPE(gto_basis_set_type), POINTER                  :: ri_aux_basis

      ! lmax_ref_pool is at most libint_max_am
      CALL init_orbital_pointers(libint_max_am)

      NULLIFY (ri_aux_basis)
      CALL create_ri_aux_basis_set(ri_aux_basis, qs_kind, MIN(pool_level, 3), orb_basis=orb_basis, &
                                   lmax_ri_aux=lmax_ref_pool)
      CALL get_gto_basis_set(ri_aux_basis, name=bsname, nset=nset, lmin=lmin, lmax=lmax, npgf=npgf, &
                             zet=zet)

      ALLOCATE (npgf_dense(nset), npgf_steeper(nset), exponent_ratio(nset), &
                largest_exponent(nset))
      npgf_steeper(:) = 0
      exponent_ratio(:) = default_exponent_ratio
      DO iset = 1, nset
         npgf_dense(iset) = npgf(iset)
         IF (pool_level > 3 .AND. npgf(iset) > 1) THEN
            npgf_dense(iset) = CEILING(REAL((npgf(iset) - 1)*pool_level, dp)/3.0_dp) + 1
         END IF
         IF (.NOT. up_to_steepest_product) CYCLE
         zmin = MINVAL(zet(1:npgf(iset), iset))
         zmax = MAXVAL(zet(1:npgf(iset), iset))
         IF (npgf_dense(iset) > npgf(iset)) THEN
            exponent_ratio(iset) = (zmax/zmin)**(3.0_dp/REAL(pool_level*(npgf(iset) - 1), dp))
            ! the denser exponents can end above zmax
            zmax = zmin*exponent_ratio(iset)**(npgf_dense(iset) - 1)
         ELSE IF (npgf(iset) > 1) THEN
            exponent_ratio(iset) = (zmax/zmin)**(1.0_dp/REAL(npgf(iset) - 1, dp))
         END IF
         largest_exponent(iset) = zmax
         npgf_steeper(iset) = MAX(0, CEILING(LOG(2.0_dp*MAXVAL(orb_basis%zet)/zmax)/ &
                                             LOG(exponent_ratio(iset))))
      END DO

      ! one set per exponent with one function per l
      nset_pool = SUM(npgf_dense) + SUM(npgf_steeper)
      ALLOCATE (zet_pool(1, nset_pool), lmin_pool(nset_pool), lmax_pool(nset_pool), &
                npgf_pool(nset_pool), nl_pool(0:lmax_ref_pool, nset_pool))
      npgf_pool(:) = 1
      nl_pool(:, :) = 0
      k = 0
      DO iset = 1, nset
         zmin = MINVAL(zet(1:npgf(iset), iset))
         zmax = MAXVAL(zet(1:npgf(iset), iset))
         DO ipgf = 1, npgf_dense(iset) + npgf_steeper(iset)
            k = k + 1
            IF (ipgf > npgf_dense(iset)) THEN
               zet_pool(1, k) = largest_exponent(iset)*exponent_ratio(iset)**(ipgf - npgf_dense(iset))
            ELSE IF (npgf_dense(iset) > npgf(iset)) THEN
               zet_pool(1, k) = zmin*(zmax/zmin)**(3.0_dp*REAL(ipgf - 1, dp)/ &
                                                   REAL(pool_level*(npgf(iset) - 1), dp))
            ELSE
               zet_pool(1, k) = zet(ipgf, iset)
            END IF
            lmin_pool(k) = lmin(iset)
            lmax_pool(k) = lmax(iset)
            nl_pool(lmin_pool(k):lmax_pool(k), k) = 1
         END DO
      END DO
      CALL deallocate_gto_basis_set(ri_aux_basis)

      CALL create_aux_basis(pool_basis, bsname, nset_pool, lmin_pool, lmax_pool, nl_pool, npgf_pool, &
                            zet_pool)
      CALL sort_gto_basis_set(pool_basis, sort_basis)

      DEALLOCATE (exponent_ratio, largest_exponent, lmax_pool, lmin_pool, nl_pool, npgf_dense, &
                  npgf_pool, npgf_steeper, zet_pool)

   END SUBROUTINE create_uncontracted_RI_pool

! **************************************************************************************************
!> \brief Optimizes the AUTO_RI basis from the orbitals of the k mesh, of the Γ-point (k-point Γ,
!>        weight 1) or of a molecule; for a molecule also M⁻¹ and V of the optimized basis.
!> \param qs_env ...
!> \param auto_ri AUTO_RI settings; contraction U_Pp^A and the optimized sizes on exit
!> \param ri_rs ranks, output unit, atoms, basis sets and RI metric
!>        (ri_rs_set_basis_and_parallel_environment)
!> \param do_periodic periodic cell (k mesh or Γ-point orbitals), otherwise a molecule
!> \param n_occ number of occupied states of every spin
!> \param n_mo number of states n of Eqs. (3)-(5)
!> \param mo_coeff_Gamma C_μn of the spins (molecule, periodic cell without k-points)
!> \param eigenval_Gamma ε_n, indexed (n, spin) (molecule, periodic cell without k-points)
!> \param mo_coeff_kp C_μn(k) of the SCF k mesh, indexed (k, spin) (periodic cell with k-points)
!> \param eigenval_kp ε_n(k), indexed (n, k, spin) (periodic cell with k-points)
!> \param kpoints SCF k mesh without symmetry reduction and its weights (periodic cell with k-points)
!> \param kT k_B T of the Fermi-Dirac occupations f_n(k); 0: occupations 1 or 0
!> \param chemical_potential μ of every spin for Fermi-Dirac occupations
!> \param ao_rows rows of mo_coeff_kp that belong to the AO functions of ri_rs, when the orbitals
!>        are
!>        given in a larger basis (default: all rows)
! **************************************************************************************************
   SUBROUTINE generate_auto_ri_basis(qs_env, auto_ri, ri_rs, do_periodic, n_occ, n_mo, mo_coeff_Gamma, &
                                     eigenval_Gamma, mo_coeff_kp, eigenval_kp, kpoints, &
                                     kT, chemical_potential, ao_rows)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(auto_ri_type), INTENT(INOUT)                  :: auto_ri
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      LOGICAL, INTENT(IN)                                :: do_periodic
      INTEGER, DIMENSION(:), INTENT(IN)                  :: n_occ
      INTEGER, INTENT(IN)                                :: n_mo
      TYPE(cp_fm_type), DIMENSION(:), INTENT(IN), &
         OPTIONAL                                        :: mo_coeff_Gamma
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN), &
         OPTIONAL                                        :: eigenval_Gamma
      TYPE(cp_cfm_type), DIMENSION(:, :), INTENT(IN), &
         OPTIONAL                                        :: mo_coeff_kp
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN), &
         OPTIONAL                                        :: eigenval_kp
      TYPE(kpoint_type), POINTER                         :: kpoints
      REAL(KIND=dp), INTENT(IN)                          :: kT
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: chemical_potential
      INTEGER, DIMENSION(:), INTENT(IN), OPTIONAL        :: ao_rows

      INTEGER                                            :: n_spin, nkp

      n_spin = SIZE(n_occ)
      IF (do_periodic .AND. PRESENT(mo_coeff_kp)) THEN
         CPASSERT(PRESENT(eigenval_kp))
         CPASSERT(ASSOCIATED(kpoints))
         nkp = kpoints%nkp
         CALL generate_auto_ri_basis_periodic(auto_ri, ri_rs, eigenval_kp(:n_mo, :nkp, :), &
                                              kpoints%wkp(:nkp), n_occ, kT, chemical_potential, &
                                              mo_coeff_kp=mo_coeff_kp(:nkp, :), ao_rows=ao_rows)
      ELSE IF (do_periodic) THEN
         ! Γ-point only: the k-point case with the k-point Γ of weight 1
         CPASSERT(.NOT. PRESENT(ao_rows))
         CPASSERT(PRESENT(mo_coeff_Gamma))
         CPASSERT(PRESENT(eigenval_Gamma))
         CALL generate_auto_ri_basis_periodic(auto_ri, ri_rs, &
                                              RESHAPE(eigenval_Gamma(:n_mo, :n_spin), [n_mo, 1, n_spin]), &
                                              [1.0_dp], n_occ, kT, chemical_potential, &
                                              mo_coeff_Gamma=mo_coeff_Gamma(:n_spin))
      ELSE
         CPASSERT(.NOT. PRESENT(ao_rows))
         CPASSERT(PRESENT(mo_coeff_Gamma))
         CPASSERT(PRESENT(eigenval_Gamma))
         CALL generate_auto_ri_basis_molecular(qs_env, auto_ri, ri_rs, mo_coeff_Gamma, &
                                               eigenval_Gamma(:n_mo, :n_spin), n_occ)
      END IF

   END SUBROUTINE generate_auto_ri_basis

! **************************************************************************************************
!> \brief Optimizes the molecular AA basis and computes its M⁻¹ and V using Eqs. (1)-(7); later
!>        geometries keep the contraction of the first geometry.
!> \param qs_env ...
!> \param auto_ri AUTO_RI settings; contraction, M⁻¹ and V of the optimized basis on exit
!> \param ri_rs ranks, output unit, atoms, basis sets and RI metric
!>        (ri_rs_set_basis_and_parallel_environment)
!> \param mo_coeff C_μn of the spins
!> \param eigenval ε_n of the states n of Eqs. (3)-(5), indexed (n, spin)
!> \param n_occ number of occupied states of every spin
! **************************************************************************************************
   SUBROUTINE generate_auto_ri_basis_molecular(qs_env, auto_ri, ri_rs, mo_coeff, eigenval, n_occ)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(auto_ri_type), INTENT(INOUT)                  :: auto_ri
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(cp_fm_type), DIMENSION(:), INTENT(IN)         :: mo_coeff
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: eigenval
      INTEGER, DIMENSION(:), INTENT(IN)                  :: n_occ

      CHARACTER(LEN=*), PARAMETER :: routineN = 'generate_auto_ri_basis_molecular'

      INTEGER                                            :: handle
      REAL(KIND=dp)                                      :: time_start
      REAL(KIND=dp), ALLOCATABLE                         :: U_Pp_A(:, :, :)

      CALL timeset(routineN, handle)

      time_start = m_walltime()

      IF (ri_rs%use_auto_ri_of_first_geometry) THEN
         CALL auto_ri_basis_of_first_geometry(auto_ri, ri_rs)
      ELSE
         ! Compute AA matrices B^{AA,C}, B^{AA,X}, B^{AA,E} (RT-BSE only) and contraction
         ! U_Pp^A in Eqs. (3)-(7).
         CALL compute_AA_optimized_RI_basis(auto_ri, ri_rs, U_Pp_A, mo_coeff=mo_coeff, &
                                            eigenval=eigenval, n_occ=n_occ)

         CALL store_AA_basis(auto_ri, ri_rs, U_Pp_A)
         DEALLOCATE (U_Pp_A)
      END IF

      ! Form M⁻¹ and V in the optimized molecular RI basis.
      CALL compute_M_pq_inv_and_V_pq_molecular(qs_env, auto_ri, ri_rs)

      ! Print the optimized RI basis dimension and total optimization time.
      IF (.NOT. ri_rs%use_auto_ri_of_first_geometry) CALL print_auto_ri_summary(auto_ri, ri_rs, time_start)

      CALL timestop(handle)

   END SUBROUTINE generate_auto_ri_basis_molecular

! **************************************************************************************************
!> \brief Optimizes atom-local AA contractions of a periodic cell using Eqs. (1)-(7), from the
!>        orbitals of the k mesh or of the Γ-point.
!> \param auto_ri AUTO_RI settings; contraction U_Pp^A and the optimized sizes on exit
!> \param ri_rs ranks, output unit, atoms, basis sets and RI metric
!>        (ri_rs_set_basis_and_parallel_environment)
!> \param eigenval ε_n(k) of the states n of Eqs. (3)-(5), indexed (n, k, spin)
!> \param wkp weights of the k points
!> \param n_occ number of occupied states of every spin
!> \param kT k_B T of the Fermi-Dirac occupations f_n(k); 0: occupations 1 or 0
!> \param chemical_potential μ of every spin for Fermi-Dirac occupations
!> \param mo_coeff_kp C_μn(k) of the SCF k mesh, indexed (k, spin)
!> \param mo_coeff_Gamma without k-points: the real C_μn of the Γ-point, indexed (spin)
!> \param ao_rows rows of mo_coeff_kp that belong to the AO functions of ri_rs, when the orbitals
!>        are given in a larger basis (default: all rows)
! **************************************************************************************************
   SUBROUTINE generate_auto_ri_basis_periodic(auto_ri, ri_rs, eigenval, wkp, n_occ, kT, &
                                              chemical_potential, mo_coeff_kp, mo_coeff_Gamma, ao_rows)
      TYPE(auto_ri_type), INTENT(INOUT)                  :: auto_ri
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: eigenval
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: wkp
      INTEGER, DIMENSION(:), INTENT(IN)                  :: n_occ
      REAL(KIND=dp), INTENT(IN)                          :: kT
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: chemical_potential
      TYPE(cp_cfm_type), DIMENSION(:, :), INTENT(IN), &
         OPTIONAL                                        :: mo_coeff_kp
      TYPE(cp_fm_type), DIMENSION(:), INTENT(IN), &
         OPTIONAL                                        :: mo_coeff_Gamma
      INTEGER, DIMENSION(:), INTENT(IN), OPTIONAL        :: ao_rows

      CHARACTER(LEN=*), PARAMETER :: routineN = 'generate_auto_ri_basis_periodic'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: coefficients(:, :, :, :), &
                                                            density(:, :, :, :), &
                                                            density_owned(:, :, :, :, :)
      INTEGER                                            :: handle, iatom, iowned, max_nAO_kind, &
                                                            n_owned, root_rank
      REAL(KIND=dp)                                      :: time_start
      REAL(KIND=dp), ALLOCATABLE                         :: U_Pp_A(:, :, :)

      CALL timeset(routineN, handle)

      time_start = m_walltime()

      IF (ri_rs%use_auto_ri_of_first_geometry) THEN
         CALL auto_ri_basis_of_first_geometry(auto_ri, ri_rs)
      ELSE
         IF (PRESENT(mo_coeff_kp)) THEN
            CPASSERT(SIZE(mo_coeff_kp, 1) == SIZE(eigenval, 2))
            CALL mo_coefficients_of_rank(ri_rs%para_env, mo_coeff_kp, coefficients, ao_rows)
         ELSE
            CPASSERT(PRESENT(mo_coeff_Gamma) .AND. SIZE(eigenval, 2) == 1)
            CPASSERT(.NOT. PRESENT(ao_rows))
         END IF
         ! Sum the AA density matrices of every atom over k onto the rank that owns the atom first, so
         ! that the owners then form their targets and solve Eq. (6) at the same time
         max_nAO_kind = MAXVAL(ri_rs%sizes_AO)
         n_owned = COUNT([(MODULO(iatom - 1, ri_rs%para_env%num_pe) == ri_rs%para_env%mepos, iatom=1, ri_rs%n_atom)])
         ALLOCATE (density_owned(max_nAO_kind, max_nAO_kind, 4, SIZE(eigenval, 3), MAX(n_owned, 1)))
         iowned = 0
         DO iatom = 1, ri_rs%n_atom
            root_rank = MODULO(iatom - 1, ri_rs%para_env%num_pe)
            IF (PRESENT(mo_coeff_kp)) THEN
               CALL sum_AA_density_matrices_over_k(auto_ri, ri_rs, iatom, root_rank, coefficients, eigenval, &
                                                   wkp, n_occ, kT, &
                                                   chemical_potential, density)
            ELSE
               CALL AA_density_matrices_gamma(auto_ri, ri_rs, iatom, root_rank, mo_coeff_Gamma, eigenval, &
                                              n_occ, kT, chemical_potential, density)
            END IF
            IF (root_rank == ri_rs%para_env%mepos) THEN
               iowned = iowned + 1
               density_owned(1:ri_rs%sizes_AO(iatom), 1:ri_rs%sizes_AO(iatom), :, :, iowned) = density
            END IF
            DEALLOCATE (density)
         END DO
         IF (ALLOCATED(coefficients)) DEALLOCATE (coefficients)
         ! Compute AA target matrices B^{AA,C}, B^{AA,X} and contraction U_Pp^A in Eqs. (3)-(7).
         CALL compute_AA_optimized_RI_basis(auto_ri, ri_rs, U_Pp_A, density_owned=density_owned)
         DEALLOCATE (density_owned)
         CALL store_AA_basis(auto_ri, ri_rs, U_Pp_A)
         DEALLOCATE (U_Pp_A)
         auto_ri%ready = .TRUE.

         ! Print the optimized RI basis dimension and total optimization time.
         CALL print_auto_ri_summary(auto_ri, ri_rs, time_start)
      END IF

      CALL timestop(handle)

   END SUBROUTINE generate_auto_ri_basis_periodic

! **************************************************************************************************
!> \brief Later geometries of an MD or optimisation: the contraction U_Pp^A of the first geometry
!>        (of this run or of RESTART_FILE_NAME) is kept; the integrals of the RI metric still need
!>        their tables
!> \param auto_ri AUTO_RI settings with the contraction of the first geometry
!> \param ri_rs ranks, output unit, atoms, basis sets and RI metric
!>        (ri_rs_set_basis_and_parallel_environment)
! **************************************************************************************************
   SUBROUTINE auto_ri_basis_of_first_geometry(auto_ri, ri_rs)
      TYPE(auto_ri_type), INTENT(INOUT)                  :: auto_ri
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs

      INTEGER                                            :: iatom
      INTEGER, ALLOCATABLE                               :: kind_of_atom(:)
      REAL(KIND=dp)                                      :: time_start

      time_start = m_walltime()
      CALL get_atomic_kind_set(atomic_kind_set=ri_rs%atomic_kind_set, kind_of=kind_of_atom)
      DO iatom = 1, ri_rs%n_atom
         IF (auto_ri%sizes_ref_RI(iatom) /= &
             ri_rs%basis_set_RI(kind_of_atom(iatom))%gto_basis_set%nsgf) THEN
            CPABORT("AUTO_RI contraction: other RI reference basis")
         END IF
      END DO
      CALL initialize_auto_ri_integrals(ri_rs)
      IF (ri_rs%unit_nr > 0) WRITE (ri_rs%unit_nr, '(T2,A)') &
         'AUTO_RI| Contraction of the RI basis of the first geometry'
      auto_ri%ready = .TRUE.
      CALL print_auto_ri_summary(auto_ri, ri_rs, time_start)

   END SUBROUTINE auto_ri_basis_of_first_geometry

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
!> \param auto_ri AUTO_RI settings; optimized sizes on exit
!> \param ri_rs ranks, atoms, basis sets and RI metric
!>        (ri_rs_set_basis_and_parallel_environment)
!> \param U_Pp_A temporary atom-local contraction coefficients
!> \param density_owned with k-points: AA density matrices of sum_AA_density_matrices_over_k of the
!>        atoms owned by this rank
!> \param mo_coeff molecules: C_μn of the spins
!> \param eigenval molecules: ε_n of the states n, indexed (n, spin)
!> \param n_occ molecules: number of occupied states of every spin
! **************************************************************************************************
   SUBROUTINE compute_AA_optimized_RI_basis(auto_ri, ri_rs, U_Pp_A, density_owned, mo_coeff, eigenval, &
                                            n_occ)
      TYPE(auto_ri_type), INTENT(INOUT)                  :: auto_ri
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: U_Pp_A(:, :, :)
      COMPLEX(KIND=dp), INTENT(IN), OPTIONAL             :: density_owned(:, :, :, :, :)
      TYPE(cp_fm_type), DIMENSION(:), INTENT(IN), &
         OPTIONAL                                        :: mo_coeff
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN), &
         OPTIONAL                                        :: eigenval
      INTEGER, DIMENSION(:), INTENT(IN), OPTIONAL        :: n_occ

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_AA_optimized_RI_basis'

      INTEGER :: handle, iatom, ikind, iowned, max_nAO_kind, max_nRI_kind, nAO_kind, natom, nkind, &
         nRI_kind, RI_size_opt_AA_requested, root_rank
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: kind_of_atom, sizes_opt_RI_AA
      LOGICAL                                            :: periodic
      REAL(KIND=dp)                                      :: noise_floor_atom, target_norm
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eigenval_atom, noise_floor_AA
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: B_PQ, eigenval_AA, M_PQ, U_Pp_A_atom, &
                                                            X_Pi
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: M_PQ_by_kind
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :, :)  :: Int_3c

      CALL timeset(routineN, handle)

      ! Determine reference dimensions and the number of AA RI functions (i.e. number of
      ! eigenvectors U_Pp^A used for RI-basis contractions).
      periodic = PRESENT(density_owned)
      CALL initialize_AA_optimization(auto_ri, ri_rs, periodic, kind_of_atom, natom, nkind, &
                                      max_nRI_kind, RI_size_opt_AA_requested)
      ALLOCATE (eigenval_AA(max_nRI_kind, natom), noise_floor_AA(natom), source=0.0_dp)
      ALLOCATE (sizes_opt_RI_AA(natom))

      CALL initialize_auto_ri_integrals(ri_rs)
      max_nAO_kind = MAXVAL(ri_rs%sizes_AO)
      ALLOCATE (U_Pp_A(max_nRI_kind, max_nRI_kind, natom), &
                M_PQ_by_kind(max_nRI_kind, max_nRI_kind, nkind), source=0.0_dp)
      ALLOCATE (Int_3c(max_nAO_kind, max_nAO_kind, max_nRI_kind, nkind), source=0.0_dp)

      ! The few atom-kind integral blocks are inexpensive; compute them on every rank.
      DO ikind = 1, nkind
         nAO_kind = ri_rs%basis_set_AO(ikind)%gto_basis_set%nsgf
         nRI_kind = ri_rs%basis_set_RI(ikind)%gto_basis_set%nsgf
         CALL compute_int_3c( &
            ao_basis=ri_rs%basis_set_AO(ikind)%gto_basis_set, &
            ri_basis=ri_rs%basis_set_RI(ikind)%gto_basis_set, &
            potential=ri_rs%ri_metric, M_PQ=M_PQ, &
            Int_3c=Int_3c(1:nAO_kind, 1:nAO_kind, 1:nRI_kind, ikind))
         ! Full-k RI-RS applies REGULARIZATION_RI as an eigenvalue cutoff during inversion.
         CALL add_RI_metric_regularization(ri_rs%basis_set_RI(ikind)%gto_basis_set, &
                                           auto_ri%regularization_reference_metric, M_PQ)
         M_PQ_by_kind(1:nRI_kind, 1:nRI_kind, ikind) = M_PQ
         DEALLOCATE (M_PQ)
      END DO

      auto_ri%sizes_opt_RI = 0
      iowned = 0
      DO iatom = 1, natom
         root_rank = MODULO(iatom - 1, ri_rs%para_env%num_pe)
         ikind = kind_of_atom(iatom)
         nRI_kind = ri_rs%basis_set_RI(ikind)%gto_basis_set%nsgf
         nAO_kind = ri_rs%sizes_AO(iatom)
         IF (periodic) THEN
            IF (root_rank /= ri_rs%para_env%mepos) CYCLE
            iowned = iowned + 1
            ! Eqs. (3)-(5): form B^{A,C}, B^{A,X}, and their weighted sum B^A.
            CALL compute_B_ij_AA_kaveraged(auto_ri, density_owned(1:nAO_kind, 1:nAO_kind, :, :, iowned), &
                                           Int_3c(1:nAO_kind, 1:nAO_kind, 1:nRI_kind, ikind), &
                                           M_PQ_by_kind(1:nRI_kind, 1:nRI_kind, ikind), B_PQ, target_norm, X_Pi)
            ! Eq. (6): solve B^A U^A = M^A U^A λ^A.
            CALL solve_AA_eigenproblem_periodic(M_PQ_by_kind(1:nRI_kind, 1:nRI_kind, ikind), &
                                                X_Pi, B_PQ, target_norm, U_Pp_A_atom, eigenval_atom, &
                                                noise_floor_atom)
            DEALLOCATE (X_Pi)
         ELSE
            ALLOCATE (M_PQ(nRI_kind, nRI_kind))
            M_PQ(:, :) = M_PQ_by_kind(1:nRI_kind, 1:nRI_kind, ikind)
            ! Eqs. (3)-(5): form B^{A,C}, B^{A,X}, and their weighted sum B^A.
            CALL compute_B_PQ_AA(auto_ri, ri_rs, iatom, root_rank, &
                                 Int_3c(1:nAO_kind, 1:nAO_kind, 1:nRI_kind, ikind), &
                                 M_PQ, mo_coeff, eigenval, n_occ, B_PQ, target_norm)
            DEALLOCATE (M_PQ)
            IF (root_rank /= ri_rs%para_env%mepos) THEN
               IF (ALLOCATED(B_PQ)) DEALLOCATE (B_PQ)
               CYCLE
            END IF
            ! Eq. (6): solve B^A U^A = M^A U^A λ^A.
            CALL solve_AA_eigenproblem(M_PQ_by_kind(1:nRI_kind, 1:nRI_kind, ikind), &
                                       B_PQ, target_norm, U_Pp_A_atom, eigenval_atom, noise_floor_atom)
         END IF
         eigenval_AA(1:SIZE(U_Pp_A_atom, 2), iatom) = eigenval_atom(1:SIZE(U_Pp_A_atom, 2))
         noise_floor_AA(iatom) = noise_floor_atom
         auto_ri%sizes_opt_RI(iatom) = SIZE(U_Pp_A_atom, 2)
         U_Pp_A(1:SIZE(U_Pp_A_atom, 1), 1:SIZE(U_Pp_A_atom, 2), iatom) = U_Pp_A_atom
         DEALLOCATE (U_Pp_A_atom, eigenval_atom, B_PQ)
      END DO
      CALL ri_rs%para_env%sum(auto_ri%sizes_opt_RI)
      CALL ri_rs%para_env%sum(U_Pp_A)
      CALL ri_rs%para_env%sum(eigenval_AA)
      CALL ri_rs%para_env%sum(noise_floor_AA)
      IF (periodic) THEN
         CALL select_RI_sizes_periodic(eigenval_AA, noise_floor_AA, RI_size_opt_AA_requested, 1, &
                                       sizes_opt_RI_AA)
      ELSE
         CALL select_RI_sizes(eigenval_AA, noise_floor_AA, RI_size_opt_AA_requested, 1, sizes_opt_RI_AA)
      END IF
      auto_ri%sizes_opt_RI(:) = sizes_opt_RI_AA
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
!> \param auto_ri AUTO_RI settings and data
!> \param ri_rs ranks, output unit, atoms, basis sets and RI metric
!>        (ri_rs_set_basis_and_parallel_environment)
!> \param periodic k-points: at least one RI function per atom
!> \param kind_of_atom ...
!> \param natom ...
!> \param nkind ...
!> \param max_nRI_kind ...
!> \param RI_size_opt_AA_requested ...
! **************************************************************************************************
   SUBROUTINE initialize_AA_optimization(auto_ri, ri_rs, periodic, kind_of_atom, &
                                         natom, nkind, max_nRI_kind, &
                                         RI_size_opt_AA_requested)
      TYPE(auto_ri_type), INTENT(INOUT)                  :: auto_ri
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      LOGICAL, INTENT(IN)                                :: periodic
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: kind_of_atom(:)
      INTEGER, INTENT(OUT)                               :: natom, nkind, max_nRI_kind, &
                                                            RI_size_opt_AA_requested

      CHARACTER(LEN=*), PARAMETER :: routineN = 'initialize_AA_optimization'

      INTEGER                                            :: handle, ikind, nAO_total, nRI_reference, &
                                                            RI_size_requested
      INTEGER, ALLOCATABLE                               :: sizes_ref_RI_by_kind(:)

      CALL timeset(routineN, handle)

      natom = ri_rs%n_atom
      CPASSERT(ASSOCIATED(ri_rs%atomic_kind_set))
      CPASSERT(ASSOCIATED(ri_rs%particle_set))
      CPASSERT(ASSOCIATED(ri_rs%para_env) .AND. natom > 0)
      CPASSERT(ASSOCIATED(ri_rs%basis_set_AO))
      CPASSERT(ASSOCIATED(ri_rs%basis_set_RI))
      nkind = SIZE(ri_rs%basis_set_RI)
      CPASSERT(nkind > 0)
      CPASSERT(SIZE(ri_rs%basis_set_AO) == nkind)
      CALL get_atomic_kind_set(atomic_kind_set=ri_rs%atomic_kind_set, &
                               kind_of=kind_of_atom)
      ALLOCATE (auto_ri%sizes_opt_RI(natom))
      ALLOCATE (sizes_ref_RI_by_kind(nkind))
      DO ikind = 1, nkind
         CPASSERT(ASSOCIATED(ri_rs%basis_set_AO(ikind)%gto_basis_set))
         CPASSERT(ASSOCIATED(ri_rs%basis_set_RI(ikind)%gto_basis_set))
         sizes_ref_RI_by_kind(ikind) = ri_rs%basis_set_RI(ikind)%gto_basis_set%nsgf
      END DO
      max_nRI_kind = MAXVAL(sizes_ref_RI_by_kind)
      ALLOCATE (auto_ri%sizes_ref_RI(natom))
      auto_ri%sizes_ref_RI(:) = sizes_ref_RI_by_kind(kind_of_atom)
      nAO_total = SUM(ri_rs%sizes_AO)
      nRI_reference = SUM(auto_ri%sizes_ref_RI)
      CPASSERT(nAO_total > 0 .AND. nRI_reference > 0)
      RI_size_requested = NINT(auto_ri%ri_ao_ratio*REAL(nAO_total, dp))
      IF (periodic) THEN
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

! **************************************************************************************************
!> \brief Prints the optimized RI basis size and total optimization time.
!> \param auto_ri AUTO_RI settings and data
!> \param ri_rs ranks, output unit, atoms, basis sets and RI metric
!>        (ri_rs_set_basis_and_parallel_environment)
!> \param time_start ...
! **************************************************************************************************
   SUBROUTINE print_auto_ri_summary(auto_ri, ri_rs, time_start)
      TYPE(auto_ri_type), INTENT(INOUT)                  :: auto_ri
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      REAL(KIND=dp), INTENT(IN)                          :: time_start

      CHARACTER(LEN=*), PARAMETER :: routineN = 'print_auto_ri_summary'

      INTEGER                                            :: handle, RI_size_optimized, &
                                                            RI_size_requested, unit_nr
      REAL(KIND=dp)                                      :: elapsed

      CALL timeset(routineN, handle)

      RI_size_optimized = SUM(auto_ri%sizes_opt_RI)
      RI_size_requested = NINT(auto_ri%ri_ao_ratio*REAL(SUM(ri_rs%sizes_AO), dp))
      IF (RI_size_optimized < RI_size_requested) THEN
         CALL cp_warn(__LOCATION__, &
                      "AUTO_RI: the products of the AO basis functions have fewer numerically "// &
                      "independent directions in the reference RI pool than RI_AO_RATIO requests; "// &
                      "all of them are used.")
      END IF
      elapsed = m_walltime() - time_start
      CALL ri_rs%para_env%max(elapsed)
      unit_nr = ri_rs%unit_nr
      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(A)') ' '
         WRITE (unit_nr, '(T2,A,T74,I9)') &
            'AUTO_RI| Number of automatic RI functions for χ, ε, W:', RI_size_optimized
         WRITE (unit_nr, '(T2,A,T71,F8.1,A)') &
            'AUTO_RI| Total RI basis optimization time:', elapsed, ' s'
         IF (auto_ri%include_empty_empty_products) THEN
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
!> \brief Solves eigenvalue problem B^A U^A=M^A U^A λ^A in Eq. (6).
!>
!>        Columns are ordered from the largest to the smallest λ^A.
!>        Directions with λ_i below the rounding noise of B_ij are ordered by
!>        order_unseen_directions instead of by noise.
!> \param M_PQ metric of the large reference RI basis
!> \param B_PQ normalized atom-local target matrix B^A
!> \param target_normalization ...
!> \param U_Pp_A selected AA contractions from the large RI basis P to optimized functions p
!> \param eigenval normalized target eigenvalues in descending order
!> \param noise_floor rounding noise of the eigenvalues, see target_rounding_noise_threshold
! **************************************************************************************************
   SUBROUTINE solve_AA_eigenproblem(M_PQ, B_PQ, target_normalization, U_Pp_A, eigenval, noise_floor)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: M_PQ, B_PQ
      REAL(KIND=dp), INTENT(IN)                          :: target_normalization
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: U_Pp_A
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: eigenval
      REAL(KIND=dp), INTENT(OUT)                         :: noise_floor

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
      ! eigenvalues within the rounding noise can be negative
      noise_floor = target_rounding_noise_threshold(X_Pi)*largest_score
      IF (MINVAL(eigenval_B) < &
          -MAX(noise_floor, conditioned_negative_eigenval_tolerance*largest_score)) THEN
         CPABORT("AUTO_RI conditioned atom-local eigensolver failed")
      END IF
      eigenval_B(:) = MAX(eigenval_B, 0.0_dp)
      CALL order_unseen_directions(X_Pi, noise_floor, U_ij, eigenval_B)
      nret = COUNT(eigenval_B > 0.0_dp)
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

! **************************************************************************************************
!> \brief Orders the directions of the reference RI basis that the target does not see.
!>
!>        Eigenvalues of B_ij below noise_floor are rounding noise, and so are their eigenvectors
!>        inside this null space; selecting some of them by these eigenvalues makes the RI basis
!>        change from run to run (MPI/OpenMP split, order of floating-point sums). They are still
!>        useful RI functions (e.g. for exchange), so they stay available, ordered deterministically:
!>        first the functions with the smallest coefficient norm |X v|^2 at unit Coulomb norm, i.e.
!>        those built from the best-conditioned eigenvectors of the reference metric. Their
!>        eigenvalues are replaced by positive scores below noise_floor/10 in this order.
!> \param X_Pi inverse metric factor with X^T M X = I
!> \param noise_floor rounding noise of the target eigenvalues
!> \param U_ij eigenvectors of B_ij in ascending order of eigenval_B; null space reordered on return
!> \param eigenval_B ascending eigenvalues of B_ij; null space replaced by the scores on return
! **************************************************************************************************
   SUBROUTINE order_unseen_directions(X_Pi, noise_floor, U_ij, eigenval_B)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: X_Pi
      REAL(KIND=dp), INTENT(IN)                          :: noise_floor
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: U_ij
      REAL(KIND=dp), DIMENSION(:), INTENT(INOUT)         :: eigenval_B

      INTEGER                                            :: i, n_unseen
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: coefficient_norm
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: G, U_unseen, XU_unseen

      n_unseen = COUNT(eigenval_B < noise_floor)
      IF (n_unseen == 0) RETURN
      ALLOCATE (XU_unseen(SIZE(X_Pi, 1), n_unseen), G(n_unseen, n_unseen), coefficient_norm(n_unseen))
      XU_unseen(:, :) = MATMUL(X_Pi, U_ij(:, 1:n_unseen))
      G(:, :) = MATMUL(TRANSPOSE(XU_unseen), XU_unseen)
      CALL diamat_all(G, coefficient_norm, dac=.TRUE.)
      ALLOCATE (U_unseen(SIZE(U_ij, 1), n_unseen))
      U_unseen(:, :) = MATMUL(U_ij(:, 1:n_unseen), G)
      ! ascending scores: the largest coefficient norm first, the smallest at position n_unseen
      DO i = 1, n_unseen
         U_ij(:, i) = U_unseen(:, n_unseen - i + 1)
         eigenval_B(i) = 0.1_dp*noise_floor*coefficient_norm(1)/coefficient_norm(n_unseen - i + 1)
      END DO

   END SUBROUTINE order_unseen_directions

! **************************************************************************************************
!> \brief Selects the requested RI sizes from the largest positive eigenvalues.
!> \param eigenval_by_block descending eigenvalues; zero pads unavailable modes
!> \param noise_floor_by_block rounding noise of the eigenvalues of each block
!> \param RI_size_requested requested total number of functions
!> \param RI_size_minimum minimum retained size in every nonempty block
!> \param sizes_RI_selected number retained from each block
! **************************************************************************************************
   SUBROUTINE select_RI_sizes(eigenval_by_block, noise_floor_by_block, RI_size_requested, &
                              RI_size_minimum, sizes_RI_selected)
      REAL(KIND=dp), INTENT(IN)                          :: eigenval_by_block(:, :), &
                                                            noise_floor_by_block(:)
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
         CALL complete_degenerate_multiplets(eigenval_by_block, noise_floor_by_block, sizes_RI_selected)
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
!> \param occupied_only n runs over all occupied states instead of W_occ (E^EXX of RPA and HFX)
!> \param B_PQ unnormalized exchange matrix
! **************************************************************************************************
   SUBROUTINE compute_B_PQ_exchange(Int_3c, C_mu_n, eigenval_MO, homo, energy_window_below_homo, &
                                    energy_window_above_lumo, occupied_only, B_PQ)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: Int_3c(:, :, :), C_mu_n(:, :), &
                                                            eigenval_MO(:)
      INTEGER, INTENT(IN)                                :: homo
      REAL(KIND=dp), INTENT(IN)                          :: energy_window_below_homo, &
                                                            energy_window_above_lumo
      LOGICAL, INTENT(IN)                                :: occupied_only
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
         IF (occupied_only .AND. n > homo) CYCLE
         IF (.NOT. occupied_only .AND. &
             (eigenval_MO(n) < eigenval_MO(homo) - energy_window_below_homo .OR. &
              eigenval_MO(n) > eigenval_MO(homo + 1) + energy_window_above_lumo)) CYCLE
         selected(:, n) = C_mu_n(:, n)
      END DO
      CALL gemm_context%create(LOCAL_GEMM_PU_HOST)
      ! D_μν = Σ_i^occ C_μi C_νi.
      ! F_μν = Σ_{n: ε_n ∈ [ε_H−E_occ,ε_L+E_emp]} C_μn C_νn, or F = D if occupied_only.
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
!> \param auto_ri AUTO_RI settings
!> \param ri_rs ranks and atoms (ri_rs_set_basis_and_parallel_environment)
!> \param iatom Atom whose AO rows are needed.
!> \param root_rank MPI rank performing the atomic contractions.
!> \param Int_3c atom-local three-center integrals (μν|P)
!> \param M_PQ atom-local metric of the large reference RI basis
!> \param mo_coeff C_μn of the spins
!> \param eigenval ε_n of the states n, indexed (n, spin)
!> \param n_occ number of occupied states of every spin
!> \param B_PQ normalized atom-local matrix B_PQ^A
!> \param target_norm number of nonzero normalized contributions
! **************************************************************************************************
   SUBROUTINE compute_B_PQ_AA(auto_ri, ri_rs, iatom, root_rank, Int_3c, M_PQ, mo_coeff, eigenval, &
                              n_occ, B_PQ, target_norm)
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      INTEGER, INTENT(IN)                                :: iatom, root_rank
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: Int_3c(:, :, :), M_PQ(:, :)
      TYPE(cp_fm_type), DIMENSION(:), INTENT(IN)         :: mo_coeff
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: eigenval
      INTEGER, DIMENSION(:), INTENT(IN)                  :: n_occ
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
      NULLIFY (rows, cols)
      nAO = SIZE(Int_3c, 1)
      nRI = SIZE(Int_3c, 3)
      nstates = SIZE(eigenval, 1)
      first = 1 + SUM(ri_rs%sizes_AO(:iatom - 1))
      ALLOCATE (B_PQ(nRI, nRI), source=0.0_dp)
      ALLOCATE (C_mu_n(nAO, nstates), weights(nstates), B_PQ_spin(nRI, nRI))
      target_norm = 0.0_dp
      ALLOCATE (B_PQ_exchange(nRI, nRI), source=0.0_dp)
      IF (auto_ri%include_empty_empty_products) THEN
         ALLOCATE (B_PQ_empty_empty(nRI, nRI), source=0.0_dp)
      END IF
      DO spin = 1, SIZE(eigenval, 2)
         ! a spin without electrons adds no orbital pair to Eqs. (3)-(4a)
         IF (n_occ(spin) == 0) CYCLE
         CALL compute_orbital_weights(eigenval(:, spin), n_occ(spin), weights)
         CALL cp_fm_get_info(mo_coeff(spin), row_indices=rows, col_indices=cols)
         C_mu_n(:, :) = 0.0_dp
         DO i = 1, SIZE(rows)
            row = rows(i) - first + 1
            IF (row < 1 .OR. row > nAO) CYCLE
            DO j = 1, SIZE(cols)
               column = cols(j)
               IF (column > nstates) CYCLE
               C_mu_n(row, column) = mo_coeff(spin)%local_data(i, j)
            END DO
         END DO
         CALL ri_rs%para_env%sum(C_mu_n, root_rank)
         IF (ri_rs%para_env%mepos /= root_rank) CYCLE
         CALL compute_B_PQ_transition(Int_3c, C_mu_n, weights, n_occ(spin), B_PQ_spin)
         B_PQ(:, :) = B_PQ + B_PQ_spin
         CALL compute_B_PQ_exchange(Int_3c, C_mu_n, &
                                    eigenval(:, spin), &
                                    n_occ(spin), auto_ri%energy_window_below_homo, &
                                    auto_ri%energy_window_above_lumo, &
                                    auto_ri%fit_all_occ_occ_pairs, B_PQ_spin)
         B_PQ_exchange(:, :) = B_PQ_exchange + B_PQ_spin
         IF (auto_ri%include_empty_empty_products) THEN
            CALL compute_B_PQ_empty_empty(Int_3c, C_mu_n, eigenval(:, spin), &
                                          n_occ(spin), auto_ri%energy_window_above_lumo, &
                                          B_PQ_spin)
            B_PQ_empty_empty(:, :) = B_PQ_empty_empty + B_PQ_spin
         END IF
      END DO
      IF (ri_rs%para_env%mepos /= root_rank) THEN
         CALL timestop(handle)
         RETURN
      END IF
      CALL compute_reference_M_PQ_inv_factor(M_PQ, X_Pi, rank)
      IF (auto_ri%include_empty_empty_products) THEN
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
!> \brief Packs normalized atom-local AA coefficients for both paths.
!> \param auto_ri AUTO_RI settings and data
!> \param ri_rs ranks, output unit, atoms, basis sets and RI metric
!>        (ri_rs_set_basis_and_parallel_environment)
!> \param U_Pp_A Atom-local contraction coefficients
! **************************************************************************************************
   SUBROUTINE store_AA_basis(auto_ri, ri_rs, U_Pp_A)
      TYPE(auto_ri_type), INTENT(INOUT)                  :: auto_ri
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      REAL(KIND=dp), INTENT(IN)                          :: U_Pp_A(:, :, :)

      INTEGER                                            :: first, iatom, nopt, nref
      REAL(KIND=dp), ALLOCATABLE                         :: U_Pp_normalized(:, :)

      ALLOCATE (auto_ri%U_Pp_atom_offset(ri_rs%n_atom))
      ALLOCATE (auto_ri%U_Pp_atom( &
                SUM(auto_ri%sizes_ref_RI*auto_ri%sizes_opt_RI)))
      first = 1
      DO iatom = 1, ri_rs%n_atom
         nref = auto_ri%sizes_ref_RI(iatom)
         nopt = auto_ri%sizes_opt_RI(iatom)
         auto_ri%U_Pp_atom_offset(iatom) = first
         IF (nopt > 0) THEN
            ALLOCATE (U_Pp_normalized(nref, nopt))
            U_Pp_normalized(:, :) = U_Pp_A(1:nref, 1:nopt, iatom)
            CALL normalize_RI_coefficients(U_Pp_normalized)
            auto_ri%U_Pp_atom(first:first + nref*nopt - 1) = &
               RESHAPE(U_Pp_normalized, [nref*nopt])
            DEALLOCATE (U_Pp_normalized)
         END IF
         first = first + nref*nopt
      END DO
   END SUBROUTINE store_AA_basis

! **************************************************************************************************
!> \brief Sums the four AA density matrices of one atom A over the SCF k mesh (definitions at
!>        compute_B_ij_AA_kaveraged); each rank adds its own k points, the sum lands on the rank that owns A.
!> \param auto_ri AUTO_RI settings
!> \param ri_rs ranks and atoms (ri_rs_set_basis_and_parallel_environment)
!> \param iatom ...
!> \param root_rank rank that owns the atom
!> \param coefficients MO coefficients for the cyclically owned SCF k points
!> \param eigenval ε_n(k), indexed (n, k, spin)
!> \param wkp weights of the k points
!> \param n_occ number of occupied states of every spin
!> \param kT k_B T of the Fermi-Dirac occupations f_n(k); 0: occupations 1 or 0
!> \param chemical_potential μ of every spin for Fermi-Dirac occupations
!> \param density density matrices (μ, ν, d_occ_energy_weighted/d_empty_energy_weighted/d_occ/d_frontier, spin),
!>        valid on root_rank
! **************************************************************************************************
   SUBROUTINE sum_AA_density_matrices_over_k(auto_ri, ri_rs, iatom, root_rank, coefficients, eigenval, &
                                             wkp, n_occ, kT, &
                                             chemical_potential, density)
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      INTEGER, INTENT(IN)                                :: iatom, root_rank
      COMPLEX(KIND=dp), INTENT(IN)                       :: coefficients(:, :, :, :)
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: eigenval
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: wkp
      INTEGER, DIMENSION(:), INTENT(IN)                  :: n_occ
      REAL(KIND=dp), INTENT(IN)                          :: kT
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: chemical_potential
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT), TARGET :: density(:, :, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'sum_AA_density_matrices_over_k'

      COMPLEX(KIND=dp), CONTIGUOUS, POINTER              :: density_buffer(:, :)
      INTEGER                                            :: first, handle, ikp_local, last, n_ao, &
                                                            n_rank

      CALL timeset(routineN, handle)

      n_ao = ri_rs%sizes_AO(iatom)
      first = 1 + SUM(ri_rs%sizes_AO(:iatom - 1))
      last = first + n_ao - 1
      n_rank = ri_rs%para_env%num_pe
      ! k point ikp = (ikp_local - 1) n_rank + rank + 1 of the cyclic distribution
      CALL add_AA_density_matrices_of_k_points(auto_ri, coefficients(first:last, :, :, :), &
                                               [((ikp_local - 1)*n_rank + ri_rs%para_env%mepos + 1, &
                                                 ikp_local=1, SIZE(coefficients, 3))], &
                                               eigenval, wkp, n_occ, kT, chemical_potential, density)
      density_buffer(1:n_ao, 1:4*n_ao*SIZE(eigenval, 3)) => density
      IF (n_rank > 1) CALL ri_rs%para_env%sum(density_buffer, root_rank)

      CALL timestop(handle)

   END SUBROUTINE sum_AA_density_matrices_over_k

! **************************************************************************************************
!> \brief The four AA density matrices of one atom A from the real C_μn of the Γ-point (k-point Γ,
!>        weight 1), on the rank that owns A.
!> \param auto_ri AUTO_RI settings
!> \param ri_rs ranks and atoms (ri_rs_set_basis_and_parallel_environment)
!> \param iatom atom A
!> \param root_rank rank that owns the atom
!> \param mo_coeff C_μn of the Γ-point, indexed (spin)
!> \param eigenval ε_n, indexed (n, 1, spin)
!> \param n_occ number of occupied states of every spin
!> \param kT k_B T of the Fermi-Dirac occupations f_n; 0: occupations 1 or 0
!> \param chemical_potential μ of every spin for Fermi-Dirac occupations
!> \param density density matrices as in sum_AA_density_matrices_over_k, valid on root_rank
! **************************************************************************************************
   SUBROUTINE AA_density_matrices_gamma(auto_ri, ri_rs, iatom, root_rank, mo_coeff, eigenval, &
                                        n_occ, kT, chemical_potential, density)
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      INTEGER, INTENT(IN)                                :: iatom, root_rank
      TYPE(cp_fm_type), DIMENSION(:), INTENT(IN)         :: mo_coeff
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: eigenval
      INTEGER, DIMENSION(:), INTENT(IN)                  :: n_occ
      REAL(KIND=dp), INTENT(IN)                          :: kT
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: chemical_potential
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: density(:, :, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'AA_density_matrices_gamma'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: coefficients(:, :, :, :)
      INTEGER                                            :: first, handle, i, ispin, j, n_ao, &
                                                            nkp_local, nstates, row
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp), ALLOCATABLE                         :: C_mu_n(:, :)

      CALL timeset(routineN, handle)

      n_ao = ri_rs%sizes_AO(iatom)
      first = 1 + SUM(ri_rs%sizes_AO(:iatom - 1))
      nstates = SIZE(eigenval, 1)
      ! the k-point Γ belongs to root_rank
      nkp_local = MERGE(1, 0, ri_rs%para_env%mepos == root_rank)
      ALLOCATE (coefficients(n_ao, nstates, nkp_local, SIZE(eigenval, 3)), C_mu_n(n_ao, nstates))
      DO ispin = 1, SIZE(eigenval, 3)
         ! C_μn of the AOs μ of atom A on root_rank
         CALL cp_fm_get_info(mo_coeff(ispin), row_indices=row_indices, col_indices=col_indices)
         C_mu_n(:, :) = 0.0_dp
         DO i = 1, SIZE(row_indices)
            row = row_indices(i) - first + 1
            IF (row < 1 .OR. row > n_ao) CYCLE
            DO j = 1, SIZE(col_indices)
               IF (col_indices(j) > nstates) CYCLE
               C_mu_n(row, col_indices(j)) = mo_coeff(ispin)%local_data(i, j)
            END DO
         END DO
         CALL ri_rs%para_env%sum(C_mu_n, root_rank)
         IF (nkp_local == 1) coefficients(:, :, 1, ispin) = CMPLX(C_mu_n, 0.0_dp, KIND=dp)
      END DO
      CALL add_AA_density_matrices_of_k_points(auto_ri, coefficients, [(1, i=1, nkp_local)], eigenval, &
                                               [1.0_dp], n_occ, kT, chemical_potential, density)
      DEALLOCATE (coefficients, C_mu_n)

      CALL timestop(handle)

   END SUBROUTINE AA_density_matrices_gamma

! **************************************************************************************************
!> \brief Adds the k points of this rank to the four AA density matrices of one atom A
!>        (definitions at compute_B_ij_AA_kaveraged).
!> \param auto_ri AUTO_RI settings
!> \param coefficients C_μn(k) of the AOs μ of atom A, indexed (μ, n, local k, spin)
!> \param k_of_local index k of every local k point in eigenval and wkp
!> \param eigenval ε_n(k), indexed (n, k, spin)
!> \param wkp weights of the k points
!> \param n_occ number of occupied states of every spin
!> \param kT k_B T of the Fermi-Dirac occupations f_n(k); 0: occupations 1 or 0
!> \param chemical_potential μ of every spin for Fermi-Dirac occupations
!> \param density density matrices of the local k points, indexed (μ, ν, kind, spin)
! **************************************************************************************************
   SUBROUTINE add_AA_density_matrices_of_k_points(auto_ri, coefficients, k_of_local, eigenval, wkp, &
                                                  n_occ, kT, chemical_potential, density)
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      COMPLEX(KIND=dp), INTENT(IN)                       :: coefficients(:, :, :, :)
      INTEGER, DIMENSION(:), INTENT(IN)                  :: k_of_local
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: eigenval
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: wkp
      INTEGER, DIMENSION(:), INTENT(IN)                  :: n_occ
      REAL(KIND=dp), INTENT(IN)                          :: kT
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: chemical_potential
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: density(:, :, :, :)

      INTEGER                                            :: ikp, ikp_local, ispin, n_ao, nstates
      REAL(KIND=dp)                                      :: CBM, E_F, VBM, weight
      REAL(KIND=dp), ALLOCATABLE                         :: entropy_term(:), occupation(:), &
                                                            weights(:)

      n_ao = SIZE(coefficients, 1)
      nstates = SIZE(eigenval, 1)
      CPASSERT(nstates > 0)
      CPASSERT(nstates <= SIZE(coefficients, 2))
      CPASSERT(ALL(n_occ >= 0))
      CPASSERT(ALL(n_occ < nstates))
      ALLOCATE (density(n_ao, n_ao, 4, SIZE(eigenval, 3)), SOURCE=z_zero)
      ALLOCATE (occupation(nstates), entropy_term(nstates), weights(nstates))

      DO ispin = 1, SIZE(eigenval, 3)
         ! a spin without electrons adds no orbital pair: its density matrices stay zero
         IF (kT <= 0.0_dp .AND. n_occ(ispin) == 0) CYCLE
         IF (kT > 0.0_dp) THEN
            ! occupations f_nk at the chemical potential μ and energy denominators bounded by the lowest
            ! fermionic Matsubara frequency πk_BT
            E_F = chemical_potential(ispin)
            VBM = E_F
            CBM = E_F
         ELSE
            VBM = MAXVAL(eigenval(n_occ(ispin), :, ispin))
            CBM = MINVAL(eigenval(n_occ(ispin) + 1, :, ispin))
            IF (.NOT. ieee_is_finite(VBM) .OR. .NOT. ieee_is_finite(CBM) .OR. CBM <= VBM) THEN
               CALL cp_abort(__LOCATION__, &
                             "Periodic AUTO_RI k-averaged training requires a finite positive gap; "// &
                             "metals need RI_RS_RPA with SCF%SMEAR METHOD FERMI_DIRAC")
            END IF
            E_F = 0.5_dp*(VBM + CBM)
         END IF

         DO ikp_local = 1, SIZE(coefficients, 3)
            ikp = k_of_local(ikp_local)
            IF (kT > 0.0_dp) THEN
               CALL fermi_dirac_occupation(eigenval(:, ikp, ispin) - E_F, kT, occupation, &
                                           entropy_term)
            ELSE
               occupation(:) = MERGE(1.0_dp, 0.0_dp, eigenval(:, ikp, ispin) - E_F < 0.0_dp)
            END IF
            weights(:) = 1.0_dp/SQRT((eigenval(:, ikp, ispin) - E_F)**2 + (pi*kT)**2)
            weight = wkp(ikp)
            CALL accumulate_AA_density_matrices( &
               coefficients(:, :nstates, ikp_local, ispin), eigenval(:, ikp, ispin), &
               weights, occupation, weight, VBM, CBM, auto_ri%energy_window_below_homo, &
               auto_ri%energy_window_above_lumo, density(:, :, d_occ_energy_weighted, ispin), &
               density(:, :, d_empty_energy_weighted, ispin), density(:, :, d_occ, ispin), &
               density(:, :, d_frontier, ispin))
         END DO
      END DO

   END SUBROUTINE add_AA_density_matrices_of_k_points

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
!> \param auto_ri AUTO_RI settings
!> \param density density matrices of atom A summed over k, from sum_AA_density_matrices_over_k
!> \param Int_3c ...
!> \param M_PQ ...
!> \param B_ij matrix diagonalised in Eq. (6), in the RI functions i, j with unit metric
!> \param target_norm number of terms in B_ij (1 or 2)
!> \param X_Pi transformation to RI functions with unit metric, X^T M X = I
! **************************************************************************************************
   SUBROUTINE compute_B_ij_AA_kaveraged(auto_ri, density, Int_3c, M_PQ, B_ij, target_norm, X_Pi)
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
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

      DO ispin = 1, SIZE(density, 4)
         ! GW and RI-RS RPA:
         ! B_transition_ij = Σ_spin Re Tr[J_i D_empty_energy_weighted J_j D_occ_energy_weighted]
         CALL contract_B_PQ_density(Int_3c_metric, density(:, :, d_empty_energy_weighted, ispin), &
                                    density(:, :, d_occ_energy_weighted, ispin), B_spin)
         B_transition(:, :) = B_transition + B_spin
         IF (auto_ri%fit_all_occ_occ_pairs) THEN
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
!>        Directions with λ_i below the rounding noise of B_ij are ordered by
!>        order_unseen_directions instead of by noise.
!> \param M_PQ metric of the large reference RI basis
!> \param X_Pi inverse metric factor with X^T M X = I
!> \param B_PQ normalized target X^T B^A X, formed directly from transformed integrals
!> \param target_normalization ...
!> \param U_Pp_A selected AA contractions from the large RI basis P to optimized functions p
!> \param eigenval normalized target eigenvalues in descending order
!> \param noise_floor rounding noise of the eigenvalues, see target_rounding_noise_threshold
! **************************************************************************************************
   SUBROUTINE solve_AA_eigenproblem_periodic(M_PQ, X_Pi, B_PQ, target_normalization, U_Pp_A, &
                                             eigenval, noise_floor)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: M_PQ, X_Pi, B_PQ
      REAL(KIND=dp), INTENT(IN)                          :: target_normalization
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: U_Pp_A
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: eigenval
      REAL(KIND=dp), INTENT(OUT)                         :: noise_floor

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
      noise_floor = target_rounding_noise_threshold(X_Pi)*largest_score
      CALL order_unseen_directions(X_Pi, noise_floor, U_ij, eigenval_B)
      nret = COUNT(eigenval_B > 0.0_dp)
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
!> \brief Smallest relative target eigenvalue λ_i/λ_max that is above the rounding noise.
!>
!>        B_ij = X^T B X carries relative rounding errors up to EPSILON(1.0_dp)*κ(M), with κ(M) the
!>        condition number of the kept reference metric. The columns of X are u_i/sqrt(m_i), so
!>        κ(M) = max_i |X_i|^2 / min_i |X_i|^2. Target directions below 10*EPSILON(1.0_dp)*κ(M)
!>        are rounding noise that changes from run to run; keeping them would make the number of
!>        RI functions depend on the order of floating-point sums (MPI/OpenMP split).
!> \param X_Pi inverse metric factor with X^T M X = I
!> \return threshold for λ_i/λ_max
! **************************************************************************************************
   FUNCTION target_rounding_noise_threshold(X_Pi) RESULT(threshold)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: X_Pi
      REAL(KIND=dp)                                      :: threshold

      REAL(KIND=dp), DIMENSION(SIZE(X_Pi, 2))            :: column_norm

      column_norm(:) = NORM2(X_Pi, DIM=1)
      threshold = 10.0_dp*EPSILON(1.0_dp)*(MAXVAL(column_norm)/MINVAL(column_norm))**2

   END FUNCTION target_rounding_noise_threshold

! **************************************************************************************************
!> \brief Selects the requested RI sizes from the largest positive eigenvalues.
!> Scores within sqrt(machine epsilon) times the largest target score are numerically tied.
!> Each group is anchored at its largest score; in the partially retained group, prefer the
!> least populated block, then its index. Sorting and integer level filling retain descending
!> prefixes in O(N log N + nblock log nmode), with at most the tolerance lost per selected mode.
!> \param eigenval_by_block descending eigenvalues; zero pads unavailable modes
!> \param noise_floor_by_block rounding noise of the eigenvalues of each block
!> \param RI_size_requested requested total number of functions
!> \param RI_size_minimum minimum retained size in every nonempty block
!> \param sizes_RI_selected number retained from each block
! **************************************************************************************************
   SUBROUTINE select_RI_sizes_periodic(eigenval_by_block, noise_floor_by_block, RI_size_requested, &
                                       RI_size_minimum, sizes_RI_selected)
      REAL(KIND=dp), INTENT(IN)                          :: eigenval_by_block(:, :), &
                                                            noise_floor_by_block(:)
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
         CALL complete_degenerate_multiplets(eigenval_by_block, noise_floor_by_block, sizes_RI_selected)
      END IF

      CALL timestop(handle)

   END SUBROUTINE select_RI_sizes_periodic

! **************************************************************************************************
!> \brief Extends the selected sizes such that no degenerate multiplet is split: a block also takes
!>        its next mode while that eigenvalue equals the smallest selected eigenvalue of any block
!>        within degenerate_eigenval_tolerance, plus the rounding noise of the two blocks for
!>        eigenvalues above it (below it, the scores of order_unseen_directions are deterministic).
!>        A split multiplet would make the RI basis depend on
!>        the arbitrary eigenvectors inside the multiplet and break the symmetry between equivalent
!>        atoms.
!> \param eigenval_by_block descending eigenvalues; zero pads unavailable modes
!> \param noise_floor_by_block rounding noise of the eigenvalues of each block
!> \param sizes_RI_selected number of modes selected from each block, extended on return
! **************************************************************************************************
   SUBROUTINE complete_degenerate_multiplets(eigenval_by_block, noise_floor_by_block, sizes_RI_selected)
      REAL(KIND=dp), INTENT(IN)                          :: eigenval_by_block(:, :), &
                                                            noise_floor_by_block(:)
      INTEGER, INTENT(INOUT)                             :: sizes_RI_selected(:)

      INTEGER                                            :: iblock, jblock
      LOGICAL                                            :: extended
      REAL(KIND=dp)                                      :: next_eigenval, noise, smallest_selected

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
               noise = MAX(noise_floor_by_block(iblock), noise_floor_by_block(jblock))
               IF (MIN(next_eigenval, smallest_selected) < noise) noise = 0.0_dp
               IF (ABS(next_eigenval - smallest_selected) <= degenerate_eigenval_tolerance*smallest_selected + &
                   noise) THEN
                  sizes_RI_selected(iblock) = sizes_RI_selected(iblock) + 1
                  extended = .TRUE.
                  EXIT
               END IF
            END DO
         END DO
      END DO

   END SUBROUTINE complete_degenerate_multiplets

END MODULE auto_ri_basis_optimization
