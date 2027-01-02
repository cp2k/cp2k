!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Two- and three-centre integrals of AUTO_RI: coefficients C_Pμν of the RI fit of the AO
!>        products, overlap S_μν and kinetic energy T_μν of a cluster, reference RI metric M_PQ, and
!>        M_pq, V_pq of the optimized RI basis
! **************************************************************************************************
MODULE auto_ri_integrals
   USE ai_contraction,                  ONLY: ab_contract
   USE ai_kinetic,                      ONLY: kinetic
   USE ai_overlap,                      ONLY: overlap_ab
   USE auto_ri_types,                   ONLY: auto_ri_contraction_of_needed_functions,&
                                              auto_ri_type,&
                                              create_fm_in_context
   USE basis_set_types,                 ONLY: gto_basis_set_p_type,&
                                              gto_basis_set_type
   USE constants_operator,              ONLY: operator_coulomb,&
                                              operator_verfc
   USE cp_array_utils,                  ONLY: cp_2d_r_p_type,&
                                              cp_3d_r_p_type
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_create, dbcsr_distribution_get, dbcsr_distribution_new, dbcsr_distribution_release, &
        dbcsr_distribution_type, dbcsr_finalize, dbcsr_get_stored_coordinates, dbcsr_put_block, &
        dbcsr_release, dbcsr_type, dbcsr_type_symmetric
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm
   USE cp_fm_types,                     ONLY: cp_fm_type
   USE gamma,                           ONLY: init_md_ftable
   USE generic_shg_integrals,           ONLY: int_operators_r12_ab_shg
   USE generic_shg_integrals_init,      ONLY: contraction_matrix_shg
   USE gw_utils_fm,                     ONLY: fm_regularized_metric_inverse
   USE input_constants,                 ONLY: do_potential_coulomb,&
                                              do_potential_short
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: dp
   USE mathlib,                         ONLY: diamat_all
   USE message_passing,                 ONLY: mp_para_env_type
   USE orbital_pointers,                ONLY: init_orbital_pointers,&
                                              ncoset
   USE orbital_transformation_matrices, ONLY: init_spherical_harmonics
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE ri_rs_api,                       ONLY: ri_rs_env,&
                                              three_centre_context_type,&
                                              three_centre_integrals_of_atom_triple,&
                                              three_centre_workspace_create,&
                                              three_centre_workspace_release,&
                                              three_centre_workspace_type

!$ USE OMP_LIB, ONLY: omp_get_max_threads
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'auto_ri_integrals'

   ! Eigenvalues of the RI metric of one atom and of the overlap matrix of a cluster below this fraction of the
   ! largest one are left out. This cut makes no jumps in the energy of an MD or a geometry optimisation: the RI
   ! metric of one atom does not depend on the geometry, and the clusters are used only for the RI basis of the
   ! first geometry.
   REAL(KIND=dp), PARAMETER :: smallest_eigenval_of_metric = 1.0E-10_dp
   ! These matrices are indefinite with an eigenvalue below minus this fraction of the largest one
   REAL(KIND=dp), PARAMETER :: negative_eigenval_tolerance = 1.0E-10_dp
   ! Relative shift of the diagonal of N_PQ in the fit of the AO products: far above the rounding errors of the
   ! nearly linearly dependent reference RI functions, far below the accuracy of the optimized RI basis
   REAL(KIND=dp), PARAMETER :: metric_shift_of_ao_product_fit = 1.0E-6_dp

   ! RI sets that one thread computes together
   INTEGER, PARAMETER :: sets_per_batch = 4
   ! columns of a matrix product that a thread computes at a time, less for matrices with few columns
   INTEGER, PARAMETER :: largest_column_block = 128

   PUBLIC :: fit_coefficients_of_ao_products, interaction_of_candidates_with_ao_products, &
             overlap_and_kinetic_energy_of_cluster, &
             initialize_auto_ri_integrals, &
             orthonormal_combinations_of_functions, solve_with_cholesky_factor, &
             compute_M_pq_inv_and_V_pq_molecular, compute_M_PQ, dgemm_with_threads, &
             matrix_product

CONTAINS

! **************************************************************************************************
!> \brief Fit of the products of two AOs, μ of the central atom A and ν of an atom B of the cluster, in the
!>        RI metric,
!>
!>          ϕ_μ(r) ϕ_ν(r) ≈ Σ_{P∈A} C_Pμν φ_P(r) + Σ_{Q∈B} C_Qμν φ_Q(r),   μ ∈ A, ν ∈ B,
!>
!>        with the reference RI functions φ_P of the two atoms of the product. Only the coefficients of
!>        P ∈ A are kept; those of Q ∈ B follow when B is the central atom.
!> \param ri_rs atoms, basis sets and RI metric (ri_rs_set_basis_and_parallel_environment)
!> \param atom_env ranks that compute the same atom A, every rank computes a part of the atoms B
!> \param integral_context three-centre integrals of the AOs
!> \param atoms atoms of the cluster, atom A first
!> \param cells cells of the atoms of the cluster
!> \param centers positions of the atoms of the cluster
!> \param C_Pmunu C_Pμν, indexed (P, μ, ν)
! **************************************************************************************************
   SUBROUTINE fit_coefficients_of_ao_products(ri_rs, atom_env, integral_context, atoms, cells, centers, C_Pmunu)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(mp_para_env_type), INTENT(IN)                 :: atom_env
      TYPE(three_centre_context_type), INTENT(IN)        :: integral_context
      INTEGER, INTENT(IN)                                :: atoms(:), cells(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: centers(:, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: C_Pmunu(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'fit_coefficients_of_ao_products'

      INTEGER                                            :: handle, jatom, n_ao_A, n_ao_B, n_ri_A, nu
      REAL(KIND=dp), ALLOCATABLE                         :: C_fit(:, :), M_PQ(:, :)
      TYPE(cp_3d_r_p_type), DIMENSION(SIZE(atoms))       :: Int_3c

      CALL timeset(routineN, handle)

      CALL compute_M_PQ_of_cluster(ri_rs, atoms, centers, ri_rs%ri_metric, M_PQ)
      n_ri_A = n_ri_of_atom(ri_rs, atoms(1))
      n_ao_A = n_ao_of_atom(integral_context, atoms(1))
      CALL compute_int_3c_of_cluster(ri_rs, atom_env, integral_context, atoms, cells, Int_3c)
      ALLOCATE (C_Pmunu(n_ri_A, n_ao_A, SUM(n_ao_of_atom(integral_context, atoms))), SOURCE=0.0_dp)
      nu = 0
      DO jatom = 1, SIZE(atoms)
         n_ao_B = n_ao_of_atom(integral_context, atoms(jatom))
         IF (ASSOCIATED(Int_3c(jatom)%array)) THEN
            CALL fit_products_of_two_atoms(M_PQ, ri_functions_of_two_atoms(ri_rs, atoms, jatom), Int_3c(jatom)%array, C_fit)
            C_Pmunu(:, :, nu + 1:nu + n_ao_B) = RESHAPE(C_fit(:n_ri_A, :), [n_ri_A, n_ao_A, n_ao_B])
         END IF
         nu = nu + n_ao_B
      END DO
      CALL atom_env%sum(C_Pmunu)

      CALL timestop(handle)

   END SUBROUTINE fit_coefficients_of_ao_products

! **************************************************************************************************
!> \brief Interaction of the candidates χ_c of all atoms of a cluster with the products of two AOs, μ of the
!>        central atom A and ν of an atom B of the cluster, in the RI metric m and in v - m,
!>
!>          (χ_c|μν) = Σ_{P∈A,B} M_Pc C_Pμν,   M_Pc = (φ_P|χ_c),
!>
!>        with the fit coefficients C_Pμν of fit_products_of_two_atoms
!> \param ri_rs atoms, basis sets and RI metric (ri_rs_set_basis_and_parallel_environment)
!> \param atom_env ranks that compute the same atom A, every rank computes a part of the atoms B
!> \param integral_context three-centre integrals of the AOs
!> \param atoms atoms of the cluster, atom A first
!> \param cells cells of the atoms of the cluster
!> \param centers positions of the atoms of the cluster
!> \param R_Pc χ_c = Σ_P R_Pc φ_P of every atom of the system
!> \param Int_cmunu (χ_c|μν), indexed (c, μ, ν)
!> \param Int_v_minus_m the same with v - m instead of m
!> \param M_cd (χ_c|χ_d)
! **************************************************************************************************
   SUBROUTINE interaction_of_candidates_with_ao_products(ri_rs, atom_env, integral_context, atoms, cells, centers, &
                                                         R_Pc, Int_cmunu, Int_v_minus_m, M_cd)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(mp_para_env_type), INTENT(IN)                 :: atom_env
      TYPE(three_centre_context_type), INTENT(IN)        :: integral_context
      INTEGER, INTENT(IN)                                :: atoms(:), cells(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: centers(:, :)
      TYPE(cp_2d_r_p_type), INTENT(IN)                   :: R_Pc(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: Int_cmunu(:, :, :), &
                                                            Int_v_minus_m(:, :, :), M_cd(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'interaction_of_candidates_with_ao_products'

      INTEGER                                            :: handle, jatom, n_ao, n_ao_A, n_c, nu
      INTEGER, ALLOCATABLE                               :: P_AB(:)
      REAL(KIND=dp), ALLOCATABLE                         :: C_fit(:, :), M_Pc(:, :), M_PQ(:, :), &
                                                            V_minus_M_Pc(:, :)
      TYPE(cp_3d_r_p_type), DIMENSION(SIZE(atoms))       :: Int_3c

      CALL timeset(routineN, handle)

      CALL compute_M_PQ_of_cluster(ri_rs, atoms, centers, ri_rs%ri_metric, M_PQ)
      CALL compute_metrics_of_candidates(ri_rs, atoms, centers, M_PQ, R_Pc, M_Pc, V_minus_M_Pc, M_cd)
      n_c = SIZE(M_cd, 1)
      n_ao_A = n_ao_of_atom(integral_context, atoms(1))
      n_ao = SUM(n_ao_of_atom(integral_context, atoms))
      CALL compute_int_3c_of_cluster(ri_rs, atom_env, integral_context, atoms, cells, Int_3c)
      ALLOCATE (Int_cmunu(n_c, n_ao_A, n_ao), Int_v_minus_m(n_c, n_ao_A, n_ao), SOURCE=0.0_dp)
      nu = 0
      DO jatom = 1, SIZE(atoms)
         IF (ASSOCIATED(Int_3c(jatom)%array)) THEN
            ALLOCATE (P_AB, SOURCE=ri_functions_of_two_atoms(ri_rs, atoms, jatom))
            CALL fit_products_of_two_atoms(M_PQ, P_AB, Int_3c(jatom)%array, C_fit)
            CALL dgemm_with_threads('T', 'N', n_c, SIZE(C_fit, 2), SIZE(C_fit, 1), M_Pc(P_AB, :), SIZE(C_fit, 1), &
                                    C_fit, SIZE(C_fit, 1), Int_cmunu(1, 1, nu + 1), n_c)
            CALL dgemm_with_threads('T', 'N', n_c, SIZE(C_fit, 2), SIZE(C_fit, 1), V_minus_M_Pc(P_AB, :), SIZE(C_fit, 1), &
                                    C_fit, SIZE(C_fit, 1), Int_v_minus_m(1, 1, nu + 1), n_c)
            DEALLOCATE (P_AB)
         END IF
         nu = nu + n_ao_of_atom(integral_context, atoms(jatom))
      END DO
      CALL atom_env%sum(Int_cmunu)
      CALL atom_env%sum(Int_v_minus_m)

      CALL timestop(handle)

   END SUBROUTINE interaction_of_candidates_with_ao_products

! **************************************************************************************************
!> \brief C = A B, C = A^T B or C = A B^T as dgemm, with one block of columns of C per thread at a time, also if the threads
!>        of the BLAS library are switched off
!> \param trans_A 'N': A, 'T': A^T
!> \param trans_B 'N': B, 'T': B^T
!> \param m number of rows of C
!> \param n number of columns of C
!> \param k number of terms of the sum
!> \param A ...
!> \param lda ...
!> \param B ...
!> \param ldb ...
!> \param C ...
!> \param ldc ...
! **************************************************************************************************
   SUBROUTINE dgemm_with_threads(trans_A, trans_B, m, n, k, A, lda, B, ldb, C, ldc)
      CHARACTER(LEN=1), INTENT(IN)                       :: trans_A, trans_B
      INTEGER, INTENT(IN)                                :: m, n, k, lda
      REAL(KIND=dp), INTENT(IN)                          :: A(lda, *)
      INTEGER, INTENT(IN)                                :: ldb
      REAL(KIND=dp), INTENT(IN)                          :: B(ldb, *)
      INTEGER, INTENT(IN)                                :: ldc
      REAL(KIND=dp), INTENT(INOUT)                       :: C(ldc, *)

      INTEGER                                            :: first, n_block, n_threads

      n_threads = 1
!$    n_threads = omp_get_max_threads()
      n_block = MAX(1, MIN(largest_column_block, (n + n_threads - 1)/n_threads))
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) PRIVATE(first) &
      !$OMP SHARED(A, B, C, k, lda, ldb, ldc, m, n, n_block, trans_A, trans_B)
      DO first = 1, n, n_block
         CALL dgemm(trans_A, trans_B, m, MIN(n_block, n - first + 1), k, 1.0_dp, A, lda, &
                    B(MERGE(first, 1, trans_B == 'T'), MERGE(1, first, trans_B == 'T')), ldb, 0.0_dp, C(1, first), ldc)
      END DO
      !$OMP END PARALLEL DO

   END SUBROUTINE dgemm_with_threads

! **************************************************************************************************
!> \brief A B, A^T B or A B^T of complete matrices with dgemm_with_threads
!> \param trans_A 'N': A, 'T': A^T
!> \param trans_B 'N': B, 'T': B^T
!> \param A ...
!> \param B ...
!> \return ...
! **************************************************************************************************
   FUNCTION matrix_product(trans_A, trans_B, A, B) RESULT(C)
      CHARACTER(LEN=1), INTENT(IN)                       :: trans_A, trans_B
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: A(:, :), B(:, :)
      REAL(KIND=dp), ALLOCATABLE                         :: C(:, :)

      INTEGER                                            :: k, m, n

      m = SIZE(A, MERGE(2, 1, trans_A == 'T'))
      k = SIZE(A, MERGE(1, 2, trans_A == 'T'))
      n = SIZE(B, MERGE(1, 2, trans_B == 'T'))
      ALLOCATE (C(m, n))
      CALL dgemm_with_threads(trans_A, trans_B, m, n, k, A, SIZE(A, 1), B, SIZE(B, 1), C, m)

   END FUNCTION matrix_product

! **************************************************************************************************
!> \brief X = N⁻¹ X with the Cholesky factor of N, with one block of columns of X per thread at a time
!> \param N_factor upper triangle of the factor (dpotrf)
!> \param X ...
! **************************************************************************************************
   SUBROUTINE solve_with_cholesky_factor(N_factor, X)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: N_factor(:, :)
      REAL(KIND=dp), CONTIGUOUS, INTENT(INOUT)           :: X(:, :)

      INTEGER                                            :: first, info, last, n, n_block, &
                                                            n_columns, n_threads

      n = SIZE(X, 1)
      n_columns = SIZE(X, 2)
      n_threads = 1
!$    n_threads = omp_get_max_threads()
      n_block = MAX(1, MIN(largest_column_block, (n_columns + n_threads - 1)/n_threads))
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) PRIVATE(first, info, last) SHARED(n, n_block, n_columns, N_factor, X)
      DO first = 1, n_columns, n_block
         last = MIN(first + n_block - 1, n_columns)
         CALL dpotrs('U', n, last - first + 1, N_factor, n, X(:, first:last), n, info)
         CPASSERT(info == 0)
      END DO
      !$OMP END PARALLEL DO

   END SUBROUTINE solve_with_cholesky_factor

! **************************************************************************************************
!> \brief RI metric of the reference RI functions φ_P of a cluster and the candidates χ_c = Σ_Q R_Qc φ_Q of its
!>        atoms,
!>
!>          M_Pc = Σ_Q M_PQ R_Qc,   M_cd = Σ_P R_Pc M_Pd,   and Σ_Q (V_PQ - M_PQ) R_Qc
!> \param ri_rs atoms, basis sets and RI metric (ri_rs_set_basis_and_parallel_environment)
!> \param atoms atoms of the cluster
!> \param centers their positions
!> \param M_PQ ...
!> \param R_Pc R_Pc of every atom
!> \param M_Pc atom after atom
!> \param V_minus_M_Pc ...
!> \param M_cd ...
! **************************************************************************************************
   SUBROUTINE compute_metrics_of_candidates(ri_rs, atoms, centers, M_PQ, R_Pc, M_Pc, V_minus_M_Pc, M_cd)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      INTEGER, INTENT(IN)                                :: atoms(:)
      REAL(KIND=dp), INTENT(IN)                          :: centers(:, :)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: M_PQ(:, :)
      TYPE(cp_2d_r_p_type), INTENT(IN)                   :: R_Pc(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: M_Pc(:, :), V_minus_M_Pc(:, :), &
                                                            M_cd(:, :)

      INTEGER                                            :: j, n_c, n_P
      INTEGER, DIMENSION(0:SIZE(atoms))                  :: last_c, last_P
      REAL(KIND=dp), ALLOCATABLE                         :: V_PQ(:, :)
      TYPE(coulomb_operator_type)                        :: coulomb

      last_P(0) = 0
      last_c(0) = 0
      DO j = 1, SIZE(atoms)
         last_P(j) = last_P(j - 1) + SIZE(R_Pc(atoms(j))%array, 1)
         last_c(j) = last_c(j - 1) + SIZE(R_Pc(atoms(j))%array, 2)
      END DO
      n_P = last_P(SIZE(atoms))
      n_c = last_c(SIZE(atoms))
      coulomb%potential_type = do_potential_coulomb
      CALL compute_M_PQ_of_cluster(ri_rs, atoms, centers, coulomb, V_PQ)
      V_PQ(:, :) = V_PQ - M_PQ
      ALLOCATE (M_Pc(n_P, n_c), V_minus_M_Pc(n_P, n_c), M_cd(n_c, n_c))
      DO j = 1, SIZE(atoms)
         ASSOCIATE (R => R_Pc(atoms(j))%array)
            CALL dgemm_with_threads('N', 'N', n_P, SIZE(R, 2), SIZE(R, 1), M_PQ(:, last_P(j - 1) + 1:), n_P, &
                                    R, SIZE(R, 1), M_Pc(1, last_c(j - 1) + 1), n_P)
            CALL dgemm_with_threads('N', 'N', n_P, SIZE(R, 2), SIZE(R, 1), V_PQ(:, last_P(j - 1) + 1:), n_P, &
                                    R, SIZE(R, 1), V_minus_M_Pc(1, last_c(j - 1) + 1), n_P)
         END ASSOCIATE
      END DO
      DO j = 1, SIZE(atoms)
         ASSOCIATE (R => R_Pc(atoms(j))%array)
            CALL dgemm_with_threads('T', 'N', SIZE(R, 2), n_c, SIZE(R, 1), R, SIZE(R, 1), M_Pc(last_P(j - 1) + 1, 1), n_P, &
                                    M_cd(last_c(j - 1) + 1, 1), n_c)
         END ASSOCIATE
      END DO

   END SUBROUTINE compute_metrics_of_candidates

! **************************************************************************************************
!> \brief Fit coefficients of the products of the AOs μ of atom A and ν of one atom B of the cluster,
!>
!>          C_Pμν = Σ_Q N⁻¹_PQ (Q|μν),   N_PQ = (P|Q) + δ_PQ metric_shift_of_ao_product_fit (P|P),   P, Q ∈ A, B
!> \param M_PQ RI metric (P|Q) of the cluster
!> \param P_AB numbers of the RI functions of A and B in the cluster
!> \param Int_3c (μν|P), indexed (μ, ν, P); deallocated here
!> \param C_fit indexed (P, μν)
! **************************************************************************************************
   SUBROUTINE fit_products_of_two_atoms(M_PQ, P_AB, Int_3c, C_fit)
      REAL(KIND=dp), INTENT(IN)                          :: M_PQ(:, :)
      INTEGER, INTENT(IN)                                :: P_AB(:)
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: Int_3c
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: C_fit(:, :)

      INTEGER                                            :: info, mu, n_ao_A, n_fit, nu, P
      REAL(KIND=dp), ALLOCATABLE                         :: N_PQ(:, :)

      n_fit = SIZE(P_AB)
      n_ao_A = SIZE(Int_3c, 1)
      ! ALLOCATE with SOURCE=M_PQ(P_AB, P_AB) gives the lower bounds 0 with gfortran 14
      ALLOCATE (N_PQ(n_fit, n_fit))
      N_PQ(:, :) = M_PQ(P_AB, P_AB)
      DO P = 1, n_fit
         N_PQ(P, P) = (1.0_dp + metric_shift_of_ao_product_fit)*N_PQ(P, P)
      END DO
      ALLOCATE (C_fit(n_fit, n_ao_A*SIZE(Int_3c, 2)))
      !$OMP PARALLEL DO DEFAULT(NONE) PRIVATE(mu, nu) SHARED(C_fit, Int_3c, n_ao_A)
      DO nu = 1, SIZE(Int_3c, 2)
         DO mu = 1, n_ao_A
            C_fit(:, mu + (nu - 1)*n_ao_A) = Int_3c(mu, nu, :)
         END DO
      END DO
      !$OMP END PARALLEL DO
      DEALLOCATE (Int_3c)
      CALL dpotrf('U', n_fit, N_PQ, n_fit, info)
      IF (info /= 0) CPABORT("AUTO_RI: the RI metric of two atoms is not positive definite")
      CALL solve_with_cholesky_factor(N_PQ, C_fit)

   END SUBROUTINE fit_products_of_two_atoms

! **************************************************************************************************
!> \brief Number of AOs of an atom
!> \param integral_context three-centre integrals with the AO basis sets
!> \param iatom ...
!> \return ...
! **************************************************************************************************
   ELEMENTAL FUNCTION n_ao_of_atom(integral_context, iatom) RESULT(n_ao)
      TYPE(three_centre_context_type), INTENT(IN)        :: integral_context
      INTEGER, INTENT(IN)                                :: iatom
      INTEGER                                            :: n_ao

      n_ao = integral_context%basis_j(integral_context%kind_of(iatom))%gto_basis_set%nsgf

   END FUNCTION n_ao_of_atom

! **************************************************************************************************
!> \brief Number of reference RI functions φ_P of an atom
!> \param ri_rs atoms and basis sets (ri_rs_set_basis_and_parallel_environment)
!> \param iatom ...
!> \return ...
! **************************************************************************************************
   PURE FUNCTION n_ri_of_atom(ri_rs, iatom) RESULT(n_ri)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      INTEGER, INTENT(IN)                                :: iatom
      INTEGER                                            :: n_ri

      n_ri = ri_rs%basis_set_RI(ri_rs%particle_set(iatom)%atomic_kind%kind_number)%gto_basis_set%nsgf

   END FUNCTION n_ri_of_atom

! **************************************************************************************************
!> \brief Numbers of the reference RI functions of atom A and of one atom B in a cluster, first those of A, which is the
!>        first atom of the cluster; only those of A if B is the same atom in the same cell
!> \param ri_rs atoms and basis sets (ri_rs_set_basis_and_parallel_environment)
!> \param atoms atoms of the cluster
!> \param jatom number of atom B in the cluster
!> \return ...
! **************************************************************************************************
   PURE FUNCTION ri_functions_of_two_atoms(ri_rs, atoms, jatom) RESULT(P_AB)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      INTEGER, INTENT(IN)                                :: atoms(:), jatom
      INTEGER, ALLOCATABLE                               :: P_AB(:)

      INTEGER                                            :: first, iatom, n_A, n_B, P

      n_A = n_ri_of_atom(ri_rs, atoms(1))
      n_B = 0
      IF (jatom > 1) n_B = n_ri_of_atom(ri_rs, atoms(jatom))
      first = SUM([(n_ri_of_atom(ri_rs, atoms(iatom)), iatom=1, jatom - 1)])
      ALLOCATE (P_AB(n_A + n_B))
      P_AB(:n_A) = [(P, P=1, n_A)]
      P_AB(n_A + 1:) = [(first + P, P=1, n_B)]

   END FUNCTION ri_functions_of_two_atoms

! **************************************************************************************************
!> \brief Two-centre integrals (P|v|Q) of the reference RI functions of all atoms of a cluster
!> \param ri_rs atoms and basis sets (ri_rs_set_basis_and_parallel_environment)
!> \param atoms atoms of the cluster
!> \param centers their positions
!> \param potential v, the RI metric or the Coulomb interaction
!> \param M_PQ atom after atom
! **************************************************************************************************
   SUBROUTINE compute_M_PQ_of_cluster(ri_rs, atoms, centers, potential, M_PQ)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      INTEGER, INTENT(IN)                                :: atoms(:)
      REAL(KIND=dp), INTENT(IN)                          :: centers(:, :)
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: M_PQ(:, :)

      INTEGER                                            :: i, ikind, ipair, j, jkind, n_atoms
      INTEGER, &
         DIMENSION(2, SIZE(atoms)*(SIZE(atoms)+1)/2)     :: pairs
      INTEGER, DIMENSION(0:SIZE(atoms))                  :: last_P
      REAL(KIND=dp), ALLOCATABLE                         :: M_ij(:, :)

      n_atoms = SIZE(atoms)
      last_P(0) = 0
      DO j = 1, n_atoms
         last_P(j) = last_P(j - 1) + n_ri_of_atom(ri_rs, atoms(j))
         pairs(:, j*(j - 1)/2 + 1:j*(j + 1)/2) = RESHAPE([(i, j, i=1, j)], [2, j])
      END DO
      ALLOCATE (M_PQ(last_P(n_atoms), last_P(n_atoms)))
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) PRIVATE(i, ikind, ipair, j, jkind, M_ij) &
      !$OMP SHARED(atoms, centers, last_P, M_PQ, pairs, potential, ri_rs)
      DO ipair = 1, SIZE(pairs, 2)
         i = pairs(1, ipair)
         j = pairs(2, ipair)
         ikind = ri_rs%particle_set(atoms(i))%atomic_kind%kind_number
         jkind = ri_rs%particle_set(atoms(j))%atomic_kind%kind_number
         CALL compute_M_PQ(ri_rs%basis_set_RI(ikind)%gto_basis_set, ri_rs%basis_set_RI(jkind)%gto_basis_set, &
                           centers(:, i), centers(:, j), potential, M_ij)
         M_PQ(last_P(i - 1) + 1:last_P(i), last_P(j - 1) + 1:last_P(j)) = M_ij
         M_PQ(last_P(j - 1) + 1:last_P(j), last_P(i - 1) + 1:last_P(i)) = TRANSPOSE(M_ij)
      END DO
      !$OMP END PARALLEL DO

   END SUBROUTINE compute_M_PQ_of_cluster

! **************************************************************************************************
!> \brief Integrals (μν|P) of the AOs μ of atom A and ν of every atom B of a cluster and the reference RI functions P of
!>        both atoms, or of atom A alone if both are the same atom in the same cell
!> \param ri_rs atoms and basis sets (ri_rs_set_basis_and_parallel_environment)
!> \param atom_env ranks that compute the same atom A, every rank computes a part of the atoms B
!> \param integral_context three-centre integrals of ri_rs
!> \param atoms atoms of the cluster, atom A first
!> \param cells their cells
!> \param Int_3c (μν|P) for every atom B of this rank, indexed (μ, ν, P), functions P of A first
! **************************************************************************************************
   SUBROUTINE compute_int_3c_of_cluster(ri_rs, atom_env, integral_context, atoms, cells, Int_3c)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(mp_para_env_type), INTENT(IN)                 :: atom_env
      TYPE(three_centre_context_type), INTENT(IN)        :: integral_context
      INTEGER, INTENT(IN)                                :: atoms(:), cells(:, :)
      TYPE(cp_3d_r_p_type), INTENT(OUT)                  :: Int_3c(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_int_3c_of_cluster'

      INTEGER                                            :: first_set, handle, ibatch, icentre, &
                                                            jatom, n_batches, offset
      INTEGER, ALLOCATABLE                               :: batches(:, :), n_sets(:)
      TYPE(three_centre_workspace_type)                  :: workspace

      CALL timeset(routineN, handle)

      ALLOCATE (n_sets, SOURCE=[(ri_rs%basis_set_RI(ri_rs%particle_set(atoms(jatom))%atomic_kind%kind_number) &
                                 %gto_basis_set%nset, jatom=1, SIZE(atoms))])
      ! atom B, 1 for P ∈ A and otherwise B, first set of functions P
      ALLOCATE (batches(3, SUM(n_sets(1) + n_sets)))
      n_batches = 0
      DO jatom = atom_env%mepos + 1, SIZE(atoms), atom_env%num_pe
         ALLOCATE (Int_3c(jatom)%array(n_ao_of_atom(integral_context, atoms(1)), n_ao_of_atom(integral_context, atoms(jatom)), &
                                       SIZE(ri_functions_of_two_atoms(ri_rs, atoms, jatom))))
         DO icentre = 1, jatom, MAX(1, jatom - 1)
            DO first_set = 1, n_sets(icentre), sets_per_batch
               n_batches = n_batches + 1
               batches(:, n_batches) = [jatom, icentre, first_set]
            END DO
         END DO
      END DO
      !$OMP PARALLEL DEFAULT(NONE) PRIVATE(workspace, first_set, ibatch, icentre, jatom, offset) &
      !$OMP SHARED(atom_env, atoms, batches, cells, Int_3c, integral_context, n_batches, n_sets, ri_rs)
      CALL three_centre_workspace_create(workspace, integral_context)
      !$OMP DO
      DO jatom = atom_env%mepos + 1, SIZE(atoms), atom_env%num_pe
         Int_3c(jatom)%array(:, :, :) = 0.0_dp
      END DO
      !$OMP END DO
      !$OMP DO SCHEDULE(DYNAMIC)
      DO ibatch = 1, n_batches
         jatom = batches(1, ibatch)
         icentre = batches(2, ibatch)
         first_set = batches(3, ibatch)
         offset = MERGE(0, n_ri_of_atom(ri_rs, atoms(1)), icentre == 1)
         CALL three_centre_integrals_of_atom_triple( &
            Int_3c(jatom)%array(:, :, offset + 1:offset + n_ri_of_atom(ri_rs, atoms(icentre))), integral_context, workspace, &
            atom_j=atoms(1), atom_k=atoms(jatom), atom_i=atoms(icentre), &
            cell_j=cells(:, 1), cell_k=cells(:, jatom), cell_i=cells(:, icentre), &
            i_sets=[first_set, MIN(first_set + sets_per_batch - 1, n_sets(icentre))])
      END DO
      !$OMP END DO
      CALL three_centre_workspace_release(workspace)
      !$OMP END PARALLEL

      CALL timestop(handle)

   END SUBROUTINE compute_int_3c_of_cluster

! **************************************************************************************************
!> \brief Overlap S_μν and kinetic energy T_μν of the AOs of a cluster of atoms
!> \param ri_rs atoms and basis sets (ri_rs_set_basis_and_parallel_environment)
!> \param basis_set_AO AO basis set of every element
!> \param atoms atoms of the cluster
!> \param centers positions of the atoms of the cluster
!> \param S_munu ...
!> \param T_munu ...
! **************************************************************************************************
   SUBROUTINE overlap_and_kinetic_energy_of_cluster(ri_rs, basis_set_AO, atoms, centers, S_munu, T_munu)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(gto_basis_set_p_type), INTENT(IN)             :: basis_set_AO(:)
      INTEGER, INTENT(IN)                                :: atoms(:)
      REAL(KIND=dp), INTENT(IN)                          :: centers(:, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: S_munu(:, :), T_munu(:, :)

      INTEGER                                            :: iatom, iset, jatom, jset, mu, n_ao, &
                                                            n_cart_i, n_cart_j, nu
      INTEGER, DIMENSION(SIZE(atoms)+1)                  :: offset
      REAL(KIND=dp)                                      :: rab(3)
      REAL(KIND=dp), ALLOCATABLE                         :: S_cart(:, :), T_cart(:, :)

      offset(1) = 0
      DO iatom = 1, SIZE(atoms)
         offset(iatom + 1) = offset(iatom) + &
                             basis_set_AO(ri_rs%particle_set(atoms(iatom))%atomic_kind%kind_number)%gto_basis_set%nsgf
      END DO
      n_ao = offset(SIZE(atoms) + 1)
      ALLOCATE (S_munu(n_ao, n_ao), T_munu(n_ao, n_ao))
      DO jatom = 1, SIZE(atoms)
         DO iatom = 1, SIZE(atoms)
            rab(:) = centers(:, jatom) - centers(:, iatom)
            ASSOCIATE (basis_i => basis_set_AO(ri_rs%particle_set(atoms(iatom))%atomic_kind%kind_number) &
                       %gto_basis_set, &
                       basis_j => basis_set_AO(ri_rs%particle_set(atoms(jatom))%atomic_kind%kind_number) &
                       %gto_basis_set)
               DO jset = 1, basis_j%nset
                  n_cart_j = basis_j%npgf(jset)*(ncoset(basis_j%lmax(jset)) - ncoset(basis_j%lmin(jset) - 1))
                  nu = basis_j%first_sgf(1, jset)
                  DO iset = 1, basis_i%nset
                     n_cart_i = basis_i%npgf(iset)*(ncoset(basis_i%lmax(iset)) - ncoset(basis_i%lmin(iset) - 1))
                     mu = basis_i%first_sgf(1, iset)
                     ALLOCATE (S_cart(n_cart_i, n_cart_j), T_cart(n_cart_i, n_cart_j), SOURCE=0.0_dp)
                     CALL overlap_ab(basis_i%lmax(iset), basis_i%lmin(iset), basis_i%npgf(iset), &
                                     basis_i%pgf_radius(:, iset), basis_i%zet(:, iset), &
                                     basis_j%lmax(jset), basis_j%lmin(jset), basis_j%npgf(jset), &
                                     basis_j%pgf_radius(:, jset), basis_j%zet(:, jset), rab, S_cart)
                     CALL kinetic(basis_i%lmax(iset), basis_i%lmin(iset), basis_i%npgf(iset), &
                                  basis_i%pgf_radius(:, iset), basis_i%zet(:, iset), &
                                  basis_j%lmax(jset), basis_j%lmin(jset), basis_j%npgf(jset), &
                                  basis_j%pgf_radius(:, jset), basis_j%zet(:, jset), rab, T_cart)
                     ASSOCIATE (S_block => S_munu(offset(iatom) + mu:offset(iatom) + mu + basis_i%nsgf_set(iset) - 1, &
                                                  offset(jatom) + nu:offset(jatom) + nu + basis_j%nsgf_set(jset) - 1), &
                                T_block => T_munu(offset(iatom) + mu:offset(iatom) + mu + basis_i%nsgf_set(iset) - 1, &
                                                  offset(jatom) + nu:offset(jatom) + nu + basis_j%nsgf_set(jset) - 1))
                        CALL ab_contract(S_block, S_cart, basis_i%scon(:, mu:), basis_j%scon(:, nu:), &
                                         n_cart_i, n_cart_j, basis_i%nsgf_set(iset), basis_j%nsgf_set(jset))
                        CALL ab_contract(T_block, T_cart, basis_i%scon(:, mu:), basis_j%scon(:, nu:), &
                                         n_cart_i, n_cart_j, basis_i%nsgf_set(iset), basis_j%nsgf_set(jset))
                     END ASSOCIATE
                     DEALLOCATE (S_cart, T_cart)
                  END DO
               END DO
            END ASSOCIATE
         END DO
      END DO

   END SUBROUTINE overlap_and_kinetic_energy_of_cluster

! **************************************************************************************************
!> \brief Initializes the integral kernels used by the AUTO_RI optimization.
!> \param ri_rs ranks, output unit, atoms, basis sets and RI metric
!>        (ri_rs_set_basis_and_parallel_environment)
!> \param basis_set_AO AO basis sets of the integrals
! **************************************************************************************************
   SUBROUTINE initialize_auto_ri_integrals(ri_rs, basis_set_AO)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(gto_basis_set_p_type), INTENT(IN)             :: basis_set_AO(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'initialize_auto_ri_integrals'

      INTEGER                                            :: handle, ikind, max_l

      CALL timeset(routineN, handle)

      CPASSERT(ASSOCIATED(ri_rs%basis_set_RI))
      CPASSERT(SIZE(basis_set_AO) == SIZE(ri_rs%basis_set_RI))
      CPASSERT(SIZE(ri_rs%basis_set_RI) > 0)
      max_l = 0
      DO ikind = 1, SIZE(ri_rs%basis_set_RI)
         CPASSERT(ASSOCIATED(basis_set_AO(ikind)%gto_basis_set))
         CPASSERT(ASSOCIATED(ri_rs%basis_set_RI(ikind)%gto_basis_set))
         max_l = MAX(max_l, MAXVAL(basis_set_AO(ikind)%gto_basis_set%lmax), &
                     MAXVAL(ri_rs%basis_set_RI(ikind)%gto_basis_set%lmax))
      END DO
      ! the integrals of the kinetic energy need l + 1
      CALL init_orbital_pointers(max_l + 1)
      CALL init_spherical_harmonics(max_l, -1)
      ! table of the integrals (P|v|Q), which cannot be enlarged while several threads read it
      CALL init_md_ftable(2*max_l)

      CALL timestop(handle)

   END SUBROUTINE initialize_auto_ri_integrals

! **************************************************************************************************
!> \brief Two-center integrals (P|v|Q) of the RI functions P of atom A and Q of atom B, for the RI metric or
!>        the Coulomb interaction v
!> \param basis_a ...
!> \param basis_b ...
!> \param center_a ...
!> \param center_b ...
!> \param potential v
!> \param M_PQ (P|v|Q)
! **************************************************************************************************
   SUBROUTINE compute_M_PQ(basis_a, basis_b, center_a, center_b, potential, M_PQ)
      TYPE(gto_basis_set_type), POINTER                  :: basis_a, basis_b
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: center_a, center_b
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: M_PQ

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'compute_M_PQ'

      INTEGER                                            :: handle
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: scon_a, scon_b

      CALL timeset(routineN, handle)

      ALLOCATE (M_PQ(basis_a%nsgf, basis_b%nsgf), source=0.0_dp)
      CALL contraction_matrix_shg(basis_a, scon_a)
      CALL contraction_matrix_shg(basis_b, scon_b)
      SELECT CASE (potential%potential_type)
      CASE (do_potential_coulomb)
         CALL int_operators_r12_ab_shg(operator_coulomb, M_PQ, rab=center_b - center_a, &
                                       fba=basis_a, fbb=basis_b, scona_shg=scon_a, sconb_shg=scon_b, &
                                       calculate_forces=.FALSE.)
      CASE (do_potential_short)
         CALL int_operators_r12_ab_shg(operator_verfc, M_PQ, rab=center_b - center_a, &
                                       fba=basis_a, fbb=basis_b, scona_shg=scon_a, sconb_shg=scon_b, &
                                       omega=potential%omega, calculate_forces=.FALSE.)
      CASE DEFAULT
         CPABORT("AUTO_RI two-center metric requires COULOMB or SHORT")
      END SELECT
      DEALLOCATE (scon_a, scon_b)

      CALL timestop(handle)

   END SUBROUTINE compute_M_PQ

! **************************************************************************************************
!> \brief Matrix X_Pi = v_Pi/SQRT(M_PP λ_i) with Xᵀ M X = 1 from the eigenvectors v and eigenvalues λ of
!>        M_PQ/SQRT(M_PP M_QQ), without the eigenvalues that are numerically zero or negative. M is the RI metric or
!>        the overlap matrix of the functions of an atom or a cluster. The norms SQRT(M_PP) of steep and
!>        diffuse RI functions differ by many orders of magnitude. Blocks of functions between which all M_PQ are
!>        exactly zero, such as the RI functions of one atom with different l or m, are diagonalized one after the
!>        other. Otherwise rounding errors can mix eigenvectors with different l, and the amount of mixing depends on
!>        the LAPACK library.
!> \param M_PQ ...
!> \param X_Pi ...
!> \param indefinite M has an eigenvalue below -negative_eigenval_tolerance times the largest one. For the RI metric
!>        of dense automatic pools, the rounding errors can exceed the smallest eigenvalues. The overlap matrix of a
!>        cluster can have such eigenvalues because of EPS_DEFAULT; they are left out.
! **************************************************************************************************
   SUBROUTINE orthonormal_combinations_of_functions(M_PQ, X_Pi, indefinite)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: M_PQ
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: X_Pi
      LOGICAL, INTENT(OUT), OPTIONAL                     :: indefinite

      CHARACTER(LEN=*), PARAMETER :: routineN = 'orthonormal_combinations_of_functions'

      INTEGER                                            :: handle, i, n, n_block, n_checked
      INTEGER, ALLOCATABLE                               :: kept(:), P(:)
      LOGICAL, ALLOCATABLE, DIMENSION(:)                 :: done, is_new
      REAL(KIND=dp)                                      :: largest
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eigenval, eigenval_of_block, inverse_norm
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: eigenvec, eigenvec_of_block

      CALL timeset(routineN, handle)

      n = SIZE(M_PQ, 1)
      CPASSERT(n > 0 .AND. SIZE(M_PQ, 2) == n)
      ALLOCATE (inverse_norm, SOURCE=[(1.0_dp/SQRT(M_PQ(i, i)), i=1, n)])
      ALLOCATE (eigenvec(n, n), SOURCE=0.0_dp)
      ALLOCATE (eigenval(n), P(n), is_new(n))
      ALLOCATE (done(n), SOURCE=.FALSE.)
      DO WHILE (.NOT. ALL(done))
         ! P(1:n_block): the first function that is left and all functions connected with it by M_PQ /= 0
         P(1) = FINDLOC(done, .FALSE., DIM=1)
         done(P(1)) = .TRUE.
         n_block = 1
         n_checked = 0
         DO WHILE (n_checked < n_block)
            n_checked = n_checked + 1
            is_new(:) = .NOT. done .AND. (M_PQ(:, P(n_checked)) /= 0.0_dp .OR. M_PQ(P(n_checked), :) /= 0.0_dp)
            P(n_block + 1:n_block + COUNT(is_new)) = PACK([(i, i=1, n)], is_new)
            n_block = n_block + COUNT(is_new)
            done(:) = done .OR. is_new
         END DO
         ALLOCATE (eigenvec_of_block(n_block, n_block), eigenval_of_block(n_block))
         DO i = 1, n_block
            eigenvec_of_block(:, i) = 0.5_dp*inverse_norm(P(1:n_block))*inverse_norm(P(i))* &
                                      (M_PQ(P(1:n_block), P(i)) + M_PQ(P(i), P(1:n_block)))
         END DO
         CALL diamat_all(eigenvec_of_block, eigenval_of_block, dac=.TRUE.)
         eigenvec(P(1:n_block), P(1:n_block)) = eigenvec_of_block
         eigenval(P(1:n_block)) = eigenval_of_block
         DEALLOCATE (eigenvec_of_block, eigenval_of_block)
      END DO
      largest = MAXVAL(eigenval)
      IF (PRESENT(indefinite)) indefinite = largest <= 0.0_dp .OR. MINVAL(eigenval) < -negative_eigenval_tolerance*largest
      ALLOCATE (kept, SOURCE=PACK([(i, i=1, n)], eigenval > smallest_eigenval_of_metric*largest))
      ALLOCATE (X_Pi(n, SIZE(kept)))
      DO i = 1, SIZE(kept)
         X_Pi(:, i) = inverse_norm*eigenvec(:, kept(i))/SQRT(eigenval(kept(i)))
      END DO

      CALL timestop(handle)

   END SUBROUTINE orthonormal_combinations_of_functions

! **************************************************************************************************
!> \brief Block M_pq = Σ_PQ U_Pp M_PQ U_Qq of the RI metric or of the Coulomb matrix for p on atom A, q on atom B
!> \param auto_ri AUTO_RI settings and data
!> \param ri_rs ranks, output unit, atoms, basis sets and RI metric
!>        (ri_rs_set_basis_and_parallel_environment)
!> \param atom_a A
!> \param atom_b B
!> \param potential operator: RI metric or Coulomb
!> \param matrix_optimized M_pq or V_pq of the atom pair
! **************************************************************************************************
   SUBROUTINE compute_optimized_RI_matrix_block(auto_ri, ri_rs, atom_a, atom_b, potential, matrix_optimized)
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      INTEGER, INTENT(IN)                                :: atom_a, atom_b
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: matrix_optimized(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_optimized_RI_matrix_block'

      INTEGER                                            :: handle
      REAL(KIND=dp), ALLOCATABLE                         :: matrix_reference(:, :), U_a(:, :), &
                                                            U_b(:, :)
      TYPE(gto_basis_set_type), POINTER                  :: basis_a, basis_b

      CALL timeset(routineN, handle)

      basis_a => ri_rs%basis_set_RI_3c(ri_rs%particle_set(atom_a)%atomic_kind%kind_number)%gto_basis_set
      basis_b => ri_rs%basis_set_RI_3c(ri_rs%particle_set(atom_b)%atomic_kind%kind_number)%gto_basis_set
      CALL compute_M_PQ(basis_a, basis_b, ri_rs%particle_set(atom_a)%r, ri_rs%particle_set(atom_b)%r, &
                        potential, matrix_reference)
      CALL auto_ri_contraction_of_needed_functions(auto_ri, atom_a, U_a)
      CALL auto_ri_contraction_of_needed_functions(auto_ri, atom_b, U_b)
      ALLOCATE (matrix_optimized, SOURCE=MATMUL(TRANSPOSE(U_a), MATMUL(matrix_reference, U_b)))

      CALL timestop(handle)

   END SUBROUTINE compute_optimized_RI_matrix_block

! **************************************************************************************************
!> \brief M_pq or V_pq of the AUTO_RI functions of all atoms, computed atom pair by atom pair
!> \param qs_env ...
!> \param auto_ri AUTO_RI settings and data
!> \param ri_rs ranks, output unit, atoms, basis sets and RI metric
!>        (ri_rs_set_basis_and_parallel_environment)
!> \param potential operator: RI metric or Coulomb
!> \param matrix_pq M_pq or V_pq
! **************************************************************************************************
   SUBROUTINE compute_contracted_RI_matrix(qs_env, auto_ri, ri_rs, potential, matrix_pq)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential
      TYPE(cp_fm_type), INTENT(OUT)                      :: matrix_pq

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_contracted_RI_matrix'

      INTEGER                                            :: handle, iatom, jatom, mynode, npcol, &
                                                            nprow, owner, RI_size_opt
      INTEGER, CONTIGUOUS, POINTER                       :: col_dist(:), row_dist(:), sizes_opt_RI(:)
      REAL(KIND=dp), ALLOCATABLE                         :: matrix_pq_block(:, :)
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(dbcsr_distribution_type)                      :: dist
      TYPE(dbcsr_distribution_type), POINTER             :: template
      TYPE(dbcsr_type)                                   :: blocks

      CALL timeset(routineN, handle)

      ALLOCATE (sizes_opt_RI(ri_rs%n_atom), row_dist(ri_rs%n_atom), col_dist(ri_rs%n_atom))
      sizes_opt_RI(:) = auto_ri%sizes_opt_RI
      CALL get_qs_env(qs_env, dbcsr_dist=template, blacs_env=blacs_env)
      CALL dbcsr_distribution_get(template, nprows=nprow, npcols=npcol, mynode=mynode)
      DO iatom = 1, SIZE(sizes_opt_RI)
         row_dist(iatom) = MOD(iatom - 1, nprow)
         col_dist(iatom) = MOD(iatom - 1, npcol)
      END DO
      RI_size_opt = SUM(sizes_opt_RI)
      CALL create_fm_in_context(matrix_pq, blacs_env, RI_size_opt, RI_size_opt)
      CALL dbcsr_distribution_new(dist, template=template, row_dist=row_dist, col_dist=col_dist)
      CALL dbcsr_create(blocks, name='AUTO_RI contracted metric', dist=dist, &
                        matrix_type=dbcsr_type_symmetric, &
                        row_blk_size=sizes_opt_RI, col_blk_size=sizes_opt_RI)

      DO iatom = 1, SIZE(sizes_opt_RI)
         DO jatom = 1, iatom
            CALL dbcsr_get_stored_coordinates(blocks, iatom, jatom, owner)
            IF (owner /= mynode) CYCLE
            CALL compute_optimized_RI_matrix_block( &
               auto_ri, ri_rs, iatom, jatom, potential, matrix_pq_block)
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
!> \brief RI metric and Coulomb matrix V_pq of the AUTO_RI functions of a molecule: auto_ri%M_pq_inv is the
!>        smooth regularized inverse M⁺ = Σ_i u_i λ_i/(λ_i² + μ²) u_iᵀ of M_pq = Σ_i u_i λ_i u_iᵀ,
!>        μ = auto_ri%regularization_RI Tr(M)/n.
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
      TYPE(coulomb_operator_type)                        :: coulomb

      CALL timeset(routineN, handle)

      ! M_pq, replaced by its inverse
      CALL compute_contracted_RI_matrix(qs_env, auto_ri, ri_rs, ri_rs%ri_metric, auto_ri%M_pq_inv)
      CALL fm_regularized_metric_inverse(auto_ri%M_pq_inv, auto_ri%regularization_RI)
      ! V_pq
      coulomb%potential_type = do_potential_coulomb
      CALL compute_contracted_RI_matrix(qs_env, auto_ri, ri_rs, coulomb, auto_ri%V_pq)

      CALL timestop(handle)

   END SUBROUTINE compute_M_pq_inv_and_V_pq_molecular

END MODULE auto_ri_integrals
