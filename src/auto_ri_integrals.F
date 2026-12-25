!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Two- and three-centre integrals of AUTO_RI: reference RI metric M_PQ, and M_pq, V_pq
!>        of the optimised RI basis.
! **************************************************************************************************
MODULE auto_ri_integrals
   USE ai_contraction,                  ONLY: ab_contract,&
                                              abc_contract
   USE auto_ri_types,                   ONLY: auto_ri_contraction_of_atom,&
                                              auto_ri_type
   USE basis_set_types,                 ONLY: get_gto_basis_set,&
                                              gto_basis_set_type
   USE constants_operator,              ONLY: operator_coulomb,&
                                              operator_truncated,&
                                              operator_verfc
   USE coulomb_integral_interface,      ONLY: compute_coulomb_2c,&
                                              compute_coulomb_3c,&
                                              coulomb_integral_cleanup,&
                                              coulomb_integral_context_type,&
                                              coulomb_integral_init
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_create, dbcsr_distribution_get, dbcsr_distribution_new, dbcsr_distribution_release, &
        dbcsr_distribution_type, dbcsr_finalize, dbcsr_get_stored_coordinates, dbcsr_put_block, &
        dbcsr_release, dbcsr_type, dbcsr_type_symmetric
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
   USE ieee_arithmetic,                 ONLY: ieee_is_finite
   USE input_constants,                 ONLY: do_potential_coulomb,&
                                              do_potential_short,&
                                              do_potential_truncated
   USE integral_library_types,          ONLY: active_integral_library,&
                                              coulomb_operator_type,&
                                              library_libint
   USE kinds,                           ONLY: dp
   USE mathlib,                         ONLY: diamat_all
   USE message_passing,                 ONLY: mp_para_env_type
   USE orbital_pointers,                ONLY: init_orbital_pointers,&
                                              ncoset
   USE orbital_transformation_matrices, ONLY: init_spherical_harmonics
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE r12_fundamentals,                ONLY: r12_fundamentals_init
   USE ri_rs_api,                       ONLY: regularized_inverse_eigenvalues,&
                                              ri_rs_env
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'auto_ri_integrals'

   ! Numerical cutoff for the reference M_PQ eigenspace and ε of the smooth inverse of the final M_pq.
   REAL(KIND=dp), PARAMETER :: reference_M_eigenval_threshold = 1.0E-10_dp
   REAL(KIND=dp), PARAMETER :: optimized_M_regularization = 1.0E-6_dp
   ! Reject non-positive-semidefinite M_PQ spectra.
   REAL(KIND=dp), PARAMETER :: negative_eigenval_tolerance = 1.0E-10_dp

   PUBLIC :: compute_int_3c, initialize_auto_ri_integrals, add_RI_metric_regularization, &
             reference_RI_metric_is_indefinite, compute_reference_M_PQ_inv_factor, &
             compute_M_pq_inv_and_V_pq_molecular, compute_contracted_RI_matrix, &
             copy_M_pq_AA_blocks, optimized_M_regularization, reference_M_eigenval_threshold

CONTAINS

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
!> \param ri_rs ranks, output unit, atoms, basis sets and RI metric
!>        (ri_rs_set_basis_and_parallel_environment)
! **************************************************************************************************
   SUBROUTINE initialize_auto_ri_integrals(ri_rs)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs

      CHARACTER(LEN=*), PARAMETER :: routineN = 'initialize_auto_ri_integrals'

      INTEGER                                            :: handle, ikind, max_ao_l, max_l, &
                                                            max_ri_l, table_lmax

      CALL timeset(routineN, handle)

      CPASSERT(ASSOCIATED(ri_rs%basis_set_AO))
      CPASSERT(ASSOCIATED(ri_rs%basis_set_RI))
      CPASSERT(SIZE(ri_rs%basis_set_AO) == SIZE(ri_rs%basis_set_RI))
      CPASSERT(SIZE(ri_rs%basis_set_RI) > 0)
      max_ao_l = 0
      max_ri_l = 0
      DO ikind = 1, SIZE(ri_rs%basis_set_RI)
         CPASSERT(ASSOCIATED(ri_rs%basis_set_AO(ikind)%gto_basis_set))
         CPASSERT(ASSOCIATED(ri_rs%basis_set_RI(ikind)%gto_basis_set))
         max_ao_l = MAX(max_ao_l, MAXVAL(ri_rs%basis_set_AO(ikind)%gto_basis_set%lmax))
         max_ri_l = MAX(max_ri_l, MAXVAL(ri_rs%basis_set_RI(ikind)%gto_basis_set%lmax))
      END DO
      max_l = MAX(max_ao_l, max_ri_l)
      ! The OS two-center kernel accesses l+1 even without force evaluation.
      CALL init_orbital_pointers(max_l + 1)
      CALL init_spherical_harmonics(max_l, -1)

      IF (ri_rs%ri_metric%potential_type == do_potential_truncated) THEN
         ! Cover both the RI-RI two-center and AO-AO-RI three-center kernels.
         table_lmax = MAX(2*max_ri_l + 1, 2*max_ao_l + max_ri_l)
         CALL r12_fundamentals_init(table_lmax, ri_rs%ri_metric, ri_rs%para_env)
      END IF

      CALL timestop(handle)

   END SUBROUTINE initialize_auto_ri_integrals

! **************************************************************************************************
!> \brief Computes the coupling metric between atom-local RI blocks.
!> \param ri_rs ranks, output unit, atoms, basis sets and RI metric
!>        (ri_rs_set_basis_and_parallel_environment)
!> \param atom_A ...
!> \param atom_B ...
!> \param M_PQ metric block in the large reference RI basis
!> \param ri_potential ...
! **************************************************************************************************
   SUBROUTINE compute_M_PQ_atom_pair(ri_rs, atom_A, atom_B, M_PQ, ri_potential)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      INTEGER, INTENT(IN)                                :: atom_A, atom_B
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: M_PQ
      TYPE(coulomb_operator_type), INTENT(IN), OPTIONAL  :: ri_potential

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_M_PQ_atom_pair'

      INTEGER                                            :: atom_1, atom_2, handle, kind_1, kind_2
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: M_PQ_canonical
      TYPE(coulomb_operator_type)                        :: potential

      CALL timeset(routineN, handle)

      CPASSERT(ASSOCIATED(ri_rs%particle_set))
      CPASSERT(atom_A >= 1 .AND. atom_A <= ri_rs%n_atom)
      CPASSERT(atom_B >= 1 .AND. atom_B <= ri_rs%n_atom)
      IF (atom_A >= atom_B) THEN
         atom_1 = atom_A
         atom_2 = atom_B
      ELSE
         atom_1 = atom_B
         atom_2 = atom_A
      END IF
      kind_1 = ri_rs%particle_set(atom_1)%atomic_kind%kind_number
      kind_2 = ri_rs%particle_set(atom_2)%atomic_kind%kind_number

      IF (PRESENT(ri_potential)) THEN
         IF (ri_potential%potential_type /= do_potential_truncated) THEN
            CPASSERT(ri_potential%potential_type == do_potential_short)
         END IF
         potential = ri_potential
      ELSE
         potential%potential_type = do_potential_coulomb
      END IF
      CALL compute_M_PQ( &
         basis_a=ri_rs%basis_set_RI(kind_1)%gto_basis_set, &
         basis_b=ri_rs%basis_set_RI(kind_2)%gto_basis_set, &
         center_a=ri_rs%particle_set(atom_1)%r, &
         center_b=ri_rs%particle_set(atom_2)%r, &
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
!> \brief Atom-local metric (P|Q) of a reference RI pool, computed as in the AUTO_RI contraction: is it
!>        numerically indefinite (eigenvalue below -negative_eigenval_tolerance times the largest one)?
!>        Dense automatic pools are nearly linearly dependent, and the rounding error of their
!>        orthonormalized primitives then exceeds the eigenvalue cutoff of the reference metric.
!> \param auto_ri AUTO_RI settings
!> \param ri_metric RI metric
!> \param para_env ranks
!> \param ao_basis ...
!> \param ri_basis reference RI pool of one atomic kind
!> \return ...
! **************************************************************************************************
   FUNCTION reference_RI_metric_is_indefinite(auto_ri, ri_metric, para_env, ao_basis, ri_basis) &
      RESULT(indefinite)
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      TYPE(coulomb_operator_type), INTENT(IN)            :: ri_metric
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(gto_basis_set_type), INTENT(IN)               :: ao_basis, ri_basis
      LOGICAL                                            :: indefinite

      INTEGER                                            :: max_ao_l, max_ri_l, rank
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: M_PQ, X_Pi
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: Int_3c

      ! The pool can reach higher angular momenta than the final RI basis: the truncated-Coulomb
      ! table must cover the RI-RI two-center and AO-AO-RI three-center kernels of the pool.
      IF (ri_metric%potential_type == do_potential_truncated) THEN
         max_ao_l = MAXVAL(ao_basis%lmax)
         max_ri_l = MAXVAL(ri_basis%lmax)
         CALL r12_fundamentals_init(MAX(2*max_ri_l + 1, 2*max_ao_l + max_ri_l), ri_metric, &
                                    para_env)
      END IF
      ALLOCATE (Int_3c(ao_basis%nsgf, ao_basis%nsgf, ri_basis%nsgf))
      CALL compute_int_3c(ao_basis, ri_basis, ri_metric, M_PQ, Int_3c)
      CALL add_RI_metric_regularization(ri_basis, auto_ri%regularization_reference_metric, M_PQ)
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
!> \brief Contracts a physical two-center metric block with AA coefficients.
!>
!>        M_pq^{IJ} = (U^I)^T M_IJ U^J. Each reference block is discarded after contraction.
!> \param auto_ri AUTO_RI settings and data
!> \param ri_rs ranks, output unit, atoms, basis sets and RI metric
!>        (ri_rs_set_basis_and_parallel_environment)
!> \param atom_a First atom
!> \param atom_b Second atom
!> \param coulomb true for Coulomb; false for the GW fitting operator
!> \param matrix_optimized contracted M_pq or V_pq block in the optimized RI basis
! **************************************************************************************************
   SUBROUTINE compute_optimized_RI_matrix_block( &
      auto_ri, ri_rs, atom_a, atom_b, coulomb, matrix_optimized)
      TYPE(auto_ri_type), INTENT(INOUT)                  :: auto_ri
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      INTEGER, INTENT(IN)                                :: atom_a, atom_b
      LOGICAL, INTENT(IN)                                :: coulomb
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: matrix_optimized(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_optimized_RI_matrix_block'

      INTEGER                                            :: handle
      REAL(KIND=dp), ALLOCATABLE                         :: matrix_reference(:, :), U_a(:, :), &
                                                            U_b(:, :)

      CALL timeset(routineN, handle)
      CALL auto_ri_contraction_of_atom(auto_ri, atom_a, U_a)
      IF (atom_a == atom_b) THEN
         ALLOCATE (U_b, source=U_a)
      ELSE
         CALL auto_ri_contraction_of_atom(auto_ri, atom_b, U_b)
      END IF
      IF (coulomb) THEN
         CALL compute_M_PQ_atom_pair(ri_rs, atom_a, atom_b, matrix_reference)
      ELSE
         CALL compute_M_PQ_atom_pair(ri_rs, atom_a, atom_b, matrix_reference, ri_rs%ri_metric)
         IF (atom_a == atom_b) THEN
            CALL add_RI_metric_regularization( &
               ri_rs%basis_set_RI(ri_rs%particle_set(atom_a)%atomic_kind%kind_number)%gto_basis_set, &
               auto_ri%regularization_reference_metric, matrix_reference)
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
!> \param auto_ri AUTO_RI settings and data
!> \param ri_rs ranks, output unit, atoms, basis sets and RI metric
!>        (ri_rs_set_basis_and_parallel_environment)
!> \param matrix_pq contracted M_pq or V_pq in the optimized RI basis
!> \param coulomb true for Coulomb; false for the GW fitting operator
! **************************************************************************************************
   SUBROUTINE compute_contracted_RI_matrix(qs_env, auto_ri, ri_rs, matrix_pq, coulomb)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(auto_ri_type), INTENT(INOUT)                  :: auto_ri
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(cp_fm_type), INTENT(OUT)                      :: matrix_pq
      LOGICAL, INTENT(IN)                                :: coulomb

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_contracted_RI_matrix'

      INTEGER                                            :: handle, iatom, jatom, mynode, npcol, &
                                                            nprow, owner, RI_size_opt
      INTEGER, CONTIGUOUS, POINTER                       :: col_dist(:), row_dist(:), sizes_opt_RI(:)
      REAL(KIND=dp), ALLOCATABLE                         :: matrix_pq_block(:, :)
      TYPE(dbcsr_distribution_type)                      :: dist
      TYPE(dbcsr_distribution_type), POINTER             :: template
      TYPE(dbcsr_type)                                   :: blocks

      CALL timeset(routineN, handle)

      ALLOCATE (sizes_opt_RI(ri_rs%n_atom), row_dist(ri_rs%n_atom), col_dist(ri_rs%n_atom))
      sizes_opt_RI(:) = auto_ri%sizes_opt_RI
      CALL get_qs_env(qs_env, dbcsr_dist=template)
      CALL dbcsr_distribution_get(template, nprows=nprow, npcols=npcol, mynode=mynode)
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

      DO iatom = 1, SIZE(sizes_opt_RI)
         DO jatom = 1, iatom
            CALL dbcsr_get_stored_coordinates(blocks, iatom, jatom, owner)
            IF (owner /= mynode) CYCLE
            CALL compute_optimized_RI_matrix_block( &
               auto_ri, ri_rs, iatom, jatom, coulomb, matrix_pq_block)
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
!> \param auto_ri AUTO_RI settings and data
!> \param M_pq optimized RI fitting metric
! **************************************************************************************************
   SUBROUTINE compute_M_pq_inv(qs_env, auto_ri, M_pq)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(auto_ri_type), INTENT(INOUT)                  :: auto_ri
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

      RI_size_opt = SUM(auto_ri%sizes_opt_RI)
      CALL create_distributed_matrix(qs_env, auto_ri%M_pq_inv, &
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
                               auto_ri%sizes_opt_RI)

      ALLOCATE (eigenval(RI_size_opt))
      CALL cp_fm_geeig(M_pq, M_pq_AA, X_pq, eigenval, work)
      CALL compute_optimized_M_pq_inv_factors(eigenval, factors)
      CALL cp_fm_column_scale(X_pq, factors)
      CALL cp_fm_syrk("U", "N", RI_size_opt, 1.0_dp, X_pq, 1, 1, 0.0_dp, &
                      auto_ri%M_pq_inv)
      CALL cp_fm_uplo_to_full(auto_ri%M_pq_inv, work)

      DEALLOCATE (eigenval, factors)
      CALL cp_fm_release(X_pq)
      CALL cp_fm_release(M_pq_AA)
      CALL cp_fm_release(work)

      CALL timestop(handle)

   END SUBROUTINE compute_M_pq_inv

! **************************************************************************************************
!> \brief Computes molecular M_opt and V_opt without constructing M_ref or V_ref.
!> \param qs_env ...
!> \param auto_ri AUTO_RI settings and data
!> \param ri_rs ranks, output unit, atoms, basis sets and RI metric
!>        (ri_rs_set_basis_and_parallel_environment)
! **************************************************************************************************
   SUBROUTINE compute_M_pq_inv_and_V_pq_molecular(qs_env, auto_ri, ri_rs)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(auto_ri_type), INTENT(INOUT)                  :: auto_ri
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_M_pq_inv_and_V_pq_molecular'

      INTEGER                                            :: handle
      TYPE(cp_fm_type)                                   :: M_pq

      CALL timeset(routineN, handle)

      CALL initialize_auto_ri_integrals(ri_rs)
      CALL compute_contracted_RI_matrix(qs_env, auto_ri, ri_rs, M_pq, .FALSE.)
      CALL compute_M_pq_inv(qs_env, auto_ri, M_pq)
      CALL cp_fm_release(M_pq)
      CALL compute_contracted_RI_matrix(qs_env, auto_ri, ri_rs, auto_ri%V_pq, .TRUE.)
      auto_ri%ready = .TRUE.

      CALL timestop(handle)

   END SUBROUTINE compute_M_pq_inv_and_V_pq_molecular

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

END MODULE auto_ri_integrals
