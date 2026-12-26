!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Coulomb interaction of RI-RS with k-points in the RI basis: RI metric M(q), Coulomb matrix
!>        V(q), the fitted interaction M(q)⁻¹ V(q) M(q)⁻¹ and its factor K(q) = M(q)⁻¹ V(q)^½.
!> \author Jan Wilhelm
! **************************************************************************************************
MODULE ri_rs_kp_metric_and_coulomb_matrices
   USE auto_ri_types,                   ONLY: auto_ri_contraction_of_all_atoms,&
                                              auto_ri_type
   USE basis_set_types,                 ONLY: gto_basis_set_p_type,&
                                              gto_basis_set_type
   USE cell_types,                      ONLY: cell_type,&
                                              pbc,&
                                              real_to_scaled
   USE cp_array_utils,                  ONLY: cp_2d_r_p_type
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_cfm_diag,                     ONLY: cp_cfm_heevd_array
   USE cp_dbcsr_api,                    ONLY: dbcsr_create,&
                                              dbcsr_distribution_release,&
                                              dbcsr_distribution_type,&
                                              dbcsr_release,&
                                              dbcsr_type,&
                                              dbcsr_type_no_symmetry
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm,&
                                              copy_dbcsr_to_local,&
                                              cp_dbcsr_dist2d_to_dist
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_info,&
                                              cp_fm_release,&
                                              cp_fm_type
   USE distribution_2d_types,           ONLY: distribution_2d_type
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: dp
   USE kpoint_coulomb_2c,               ONLY: add_ewald_reciprocal,&
                                              basis_fourier_transforms
   USE kpoint_transform,                ONLY: cell_to_k_transform
   USE kpoint_types,                    ONLY: kpoint_type
   USE machine,                         ONLY: m_walltime
   USE mathconstants,                   ONLY: pi,&
                                              twopi,&
                                              z_one,&
                                              z_zero
   USE mathlib,                         ONLY: gemm_square
   USE message_passing,                 ONLY: mp_mem_avail_per_rank_GB,&
                                              mp_para_env_type
   USE orbital_pointers,                ONLY: indco,&
                                              ncoset
   USE particle_methods,                ONLY: get_particle_set
   USE particle_types,                  ONLY: particle_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              qs_kind_type
   USE qs_neighbor_list_types,          ONLY: get_iterator_info,&
                                              neighbor_list_iterate,&
                                              neighbor_list_iterator_create,&
                                              neighbor_list_iterator_p_type,&
                                              neighbor_list_iterator_release,&
                                              neighbor_list_set_p_type,&
                                              release_neighbor_list_sets
   USE qs_tensors,                      ONLY: build_2c_integrals,&
                                              build_2c_neighbor_lists
   USE ri_rs_kp_X_ll_fft,               ONLY: add_hermitian_columns_to_real
   USE ri_rs_kp_types,                  ONLY: ri_matrix_of_q_type,&
                                              ri_rs_kp_type
   USE ri_rs_memory_budget,             ONLY: budget_after_reserve,&
                                              complex_bytes
   USE ri_rs_regularized_metric_inverse,ONLY: local_complex_power,&
                                              regularized_metric_inverse,&
                                              similarity_transform

!$ USE omp_lib, ONLY: omp_get_max_threads
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_kp_metric_and_coulomb_matrices'

   ! Global RI indices of one rank's block of the distributed metric.
   TYPE metric_block_type
      INTEGER, ALLOCATABLE :: rows(:), cols(:)
   END TYPE metric_block_type

   PUBLIC :: compute_ri_interaction_q, compute_metric_inverse_at_q_zero, &
             coulomb_matrix_from_K_q, atom_contractions, &
             ri_2c_integrals_of_all_cells, charges_of_ri_functions, ri_2c_integrals_cells_to_q, &
             neutralise_fitted_ll_charge, conserve_charge_of_fit_kp

CONTAINS

! **************************************************************************************************
!> \brief Lattice sum M_PQ(R) of the RI metric, kept in ri_rs_kp for compute_ri_interaction_q,
!>        the smoothly regularized inverse of M(q = 0) (regularized_metric_inverse) and the unit
!>        charge direction c/|c| of the RI functions. With derivatives the eigenvectors and
!>        eigenvalues of M(0) are kept.
!> \param ri_rs_kp RI basis, AUTO_RI contraction, RI metric and its regularization
!> \param qs_env cell, atoms and basis sets of the two-centre integrals
!> \param metric_zero_inverse M(0)⁻¹
!> \param charge_direction c/|c|
!> \param charge_norm |c|
! **************************************************************************************************
   SUBROUTINE compute_metric_inverse_at_q_zero(ri_rs_kp, qs_env, metric_zero_inverse, charge_direction, &
                                               charge_norm)
      TYPE(ri_rs_kp_type), INTENT(INOUT)                 :: ri_rs_kp
      TYPE(qs_environment_type), POINTER                 :: qs_env
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: metric_zero_inverse(:, :), &
                                                            charge_direction(:)
      REAL(KIND=dp), INTENT(OUT)                         :: charge_norm

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_metric_inverse_at_q_zero'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: charge(:), M_metric(:, :), U_Pp(:, :)
      INTEGER                                            :: handle, n_ref, n_RI

      CALL timeset(routineN, handle)

      n_RI = ri_rs_kp%n_RI
      n_ref = n_RI
      IF (ri_rs_kp%auto_ri%enabled) n_ref = SUM(ri_rs_kp%auto_ri%sizes_ref_RI)
      ALLOCATE (metric_zero_inverse(n_RI, n_RI), M_metric(n_RI, n_RI))
      CALL ri_2c_integrals_of_all_cells(ri_rs_kp%metric_lattice, ri_rs_kp%metric_lattice_cells, &
                                        ri_rs_kp%ri_rs%ri_metric, &
                                        0.0_dp, qs_env, ri_rs_kp%ri_rs%basis_set_RI, &
                                        ri_rs_kp%ri_matrix_struct, ri_rs_kp%auto_ri)
      ALLOCATE (charge(n_ref), charge_direction(n_RI))
      CALL ri_2c_integrals_cells_to_q(ri_rs_kp%metric_lattice, ri_rs_kp%metric_lattice_cells, &
                                      [0.0_dp, 0.0_dp, 0.0_dp], M_metric)
      CALL charges_of_ri_functions(qs_env, charge)
      IF (ri_rs_kp%auto_ri%enabled) THEN
         CALL auto_ri_contraction_of_all_atoms(ri_rs_kp%auto_ri, U_Pp)
         charge_direction(:) = MATMUL(CONJG(TRANSPOSE(U_Pp)), charge)
         DEALLOCATE (U_Pp)
      ELSE
         charge_direction(:) = charge
      END IF
      DEALLOCATE (charge)
      charge_norm = SQRT(REAL(DOT_PRODUCT(charge_direction, charge_direction), dp))
      charge_direction(:) = charge_direction/charge_norm
      IF (ri_rs_kp%keep_derivative_intermediates) THEN
         ALLOCATE (ri_rs_kp%metric_zero_vectors(n_RI, n_RI), ri_rs_kp%metric_zero_eigenvalues(n_RI))
         CALL regularized_metric_inverse(M_metric, ri_rs_kp%regularization_RI, metric_zero_inverse, &
                                         ri_rs_kp%metric_zero_vectors, ri_rs_kp%metric_zero_eigenvalues)
      ELSE
         CALL regularized_metric_inverse(M_metric, ri_rs_kp%regularization_RI, metric_zero_inverse)
      END IF
      DEALLOCATE (M_metric)

      CALL timestop(handle)

   END SUBROUTINE compute_metric_inverse_at_q_zero

! **************************************************************************************************
!> \brief Coefficients Z_lP(q) that conserve the charge ∫ dr exp(iq·r) ψ_nk(r)* ψ_mk'(r), q = k - k', of the products of
!>        two orbitals (GW); at q = 0 it is their overlap. The fitted function
!>        Σ_PQ Z_lP(q) M⁺_PQ(q) φ_Q(r) of a grid point, with the regularized inverse M⁺(q) of the RI metric, has the
!>        charge Σ_PQ Z_lP(q) M⁺_PQ(q) c_Q(q)* with
!>
!>          c_P(q) = ∫ dr exp(-iq·r) φ_P(r) .
!>
!>        It is set to the charge weight n_l(q) of compute_Z_lP_q by
!>
!>          Z_lP(q) -> Z_lP(q) + m_l(q) c_P(q) ,
!>          m_l(q) = [n_l(q) - Σ_PQ Z_lP(q) M⁺_PQ(q) c_Q(q)*] / Σ_PQ c_P(q) M⁺_PQ(q) c_Q(q)* .
!>
!>        Of all changes of Z_lP(q) that give the charge n_l(q), this one changes the fitted function least,
!>        measured with the RI metric M(q) (exact for M⁺ = M⁻¹).
!> \param ri_rs_kp Z_lP(q) and n_l(q) of the owned q points and of q = 0, RI basis and RI metric; n_l(q) of the
!>        owned q points is released
!> \param qs_env cell, atoms and basis sets of the two-centre integrals
! **************************************************************************************************
   SUBROUTINE conserve_charge_of_fit_kp(ri_rs_kp, qs_env)
      TYPE(ri_rs_kp_type), INTENT(INOUT)                 :: ri_rs_kp
      TYPE(qs_environment_type), POINTER                 :: qs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'conserve_charge_of_fit_kp'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: c_conjg(:, :), charge_direction(:), &
                                                            M_inv(:, :), M_q(:, :, :)
      INTEGER                                            :: handle, i
      INTEGER, ALLOCATABLE                               :: q_by_rank(:, :)
      REAL(KIND=dp)                                      :: charge_norm, t_start

      CALL timeset(routineN, handle)
      t_start = m_walltime()
      CPASSERT(ALLOCATED(ri_rs_kp%charge_weights_q))

      ! lattice sum M_PQ(R), M⁺(0) and the real c_P(0), then Z_lP(0) + m_l(0) c_P(0)
      CALL compute_metric_inverse_at_q_zero(ri_rs_kp, qs_env, M_inv, charge_direction, charge_norm)
      CALL add_missing_charge(M_inv, charge_norm*charge_direction, ri_rs_kp%Z_lP_zero(:, 1, 1), &
                              ri_rs_kp%Z_lP_zero(:, 2:, 1))

      ! c_P(q)* = ∫ dr exp(iq·r) φ_P(r) and M_PQ(q) of the q points of this rank
      CALL q_points_of_all_ranks(ri_rs_kp, q_by_rank)
      CALL fourier_transforms_of_ri_functions(ri_rs_kp, qs_env, q_by_rank, c_conjg)
      CALL metric_at_q_points_of_rank(ri_rs_kp, q_by_rank, M_q)

      ! Z_lP(q) + m_l(q) c_P(q) with M⁺(q)
      DO i = 1, SIZE(M_q, 3)
         CALL regularized_metric_inverse(M_q(:, :, i), ri_rs_kp%regularization_RI, M_inv)
         CALL add_missing_charge(M_inv, c_conjg(:, i), ri_rs_kp%charge_weights_q(:, i), ri_rs_kp%Z_lP_q(:, :, i))
      END DO
      DEALLOCATE (ri_rs_kp%charge_weights_q)

      IF (ri_rs_kp%ri_rs%unit_nr > 0) WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T69,F10.1,A)') &
         'Corrected the charge of the RI-RS fit, Exec. time:', m_walltime() - t_start, ' s'

      CALL timestop(handle)

   END SUBROUTINE conserve_charge_of_fit_kp

! **************************************************************************************************
!> \brief c_P(q)* = ∫ dr exp(iq·r) φ_P(r) at the q points of this rank.
!> \param ri_rs_kp RI basis, cell and q mesh
!> \param qs_env atoms and basis sets
!> \param q_by_rank q points of every rank (q_points_of_all_ranks)
!> \param c_conjg c_P(q)*, indexed (P, local q)
! **************************************************************************************************
   SUBROUTINE fourier_transforms_of_ri_functions(ri_rs_kp, qs_env, q_by_rank, c_conjg)
      TYPE(ri_rs_kp_type), INTENT(IN)                    :: ri_rs_kp
      TYPE(qs_environment_type), POINTER                 :: qs_env
      INTEGER, INTENT(IN)                                :: q_by_rank(:, 0:)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: c_conjg(:, :)

      INTEGER                                            :: n_q
      REAL(KIND=dp), ALLOCATABLE                         :: q_vectors(:, :)
      TYPE(cp_2d_r_p_type), ALLOCATABLE                  :: contraction(:)

      n_q = SIZE(ri_rs_kp%Z_lP_q, 3)
      IF (n_q == 0) RETURN
      ALLOCATE (q_vectors, SOURCE=twopi*MATMUL(TRANSPOSE(ri_rs_kp%ri_rs%cell%h_inv), &
                                               ri_rs_kp%qpoints%xkp(:, q_by_rank(:n_q, ri_rs_kp%ri_rs%para_env%mepos))))
      CALL atom_contractions(ri_rs_kp%auto_ri, contraction)
      CALL basis_fourier_transforms(qs_env, 'RI_AUX', q_vectors, c_conjg, contraction)

   END SUBROUTINE fourier_transforms_of_ri_functions

! **************************************************************************************************
!> \brief RI metric M_PQ(q) at the q points of this rank. The lattice sum M_PQ(R) is released: its memory is needed for
!>        χ, and compute_ri_interaction_q computes it again in little time. All M(q) of a rank take n_RI/n_grid
!>        (about 1/5) of the memory of its Z_lP(q).
!> \param ri_rs_kp lattice sum, cells and q mesh
!> \param q_by_rank q points of every rank (q_points_of_all_ranks)
!> \param M_q M_PQ(q), indexed (P, Q, local q)
! **************************************************************************************************
   SUBROUTINE metric_at_q_points_of_rank(ri_rs_kp, q_by_rank, M_q)
      TYPE(ri_rs_kp_type), INTENT(INOUT)                 :: ri_rs_kp
      INTEGER, INTENT(IN)                                :: q_by_rank(:, 0:)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: M_q(:, :, :)

      REAL(KIND=dp), ALLOCATABLE                         :: values_R(:, :, :)
      TYPE(metric_block_type), ALLOCATABLE               :: blocks(:)

      CALL pack_metric_lattice(ri_rs_kp%metric_lattice, values_R, blocks)
      CALL cp_fm_release(ri_rs_kp%metric_lattice)
      ALLOCATE (M_q(ri_rs_kp%n_RI, ri_rs_kp%n_RI, SIZE(ri_rs_kp%Z_lP_q, 3)))
      CALL ri_2c_integrals_cells_to_q_of_rank(ri_rs_kp, values_R, blocks, q_by_rank, M_q)
      DEALLOCATE (ri_rs_kp%metric_lattice_cells)

   END SUBROUTINE metric_at_q_points_of_rank

! **************************************************************************************************
!> \brief Z_lP -> Z_lP + m_l c_P at one q point,
!>          m_l = [n_l - Σ_PQ Z_lP M⁺_PQ c_Q*]/A ,   A = Σ_PQ c_P M⁺_PQ c_Q* .
!> \param M_inv M⁺_PQ
!> \param c_conjg c_P*
!> \param charge_weight n_l
!> \param Z_lP coefficients of the fit, indexed (l, P)
! **************************************************************************************************
   SUBROUTINE add_missing_charge(M_inv, c_conjg, charge_weight, Z_lP)
      COMPLEX(KIND=dp), INTENT(IN)                       :: M_inv(:, :), c_conjg(:), charge_weight(:)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(INOUT)        :: Z_lP(:, :)

      COMPLEX(KIND=dp), ALLOCATABLE                      :: m_l(:), Minv_c(:)
      REAL(KIND=dp)                                      :: A

      ALLOCATE (Minv_c, SOURCE=MATMUL(M_inv, c_conjg))
      ! DOT_PRODUCT conjugates its first argument: Σ_P c_P Σ_Q M⁺_PQ c_Q*
      A = REAL(DOT_PRODUCT(c_conjg, Minv_c), dp)
      IF (A <= 0.0_dp) CPABORT("RI-RS charge correction: SUM_PQ c_P M_PQ^-1 c_Q* must be positive")
      ALLOCATE (m_l, SOURCE=(charge_weight - MATMUL(Z_lP, Minv_c))/A)
      CALL zgerc(SIZE(Z_lP, 1), SIZE(Z_lP, 2), z_one, m_l, 1, c_conjg, 1, Z_lP, SIZE(Z_lP, 1))

   END SUBROUTINE add_missing_charge

! **************************************************************************************************
!> \brief The q points of every rank, in the order of local_index_of_q.
!> \param ri_rs_kp q mesh and ranks
!> \param q_by_rank global index of the q point, indexed (local q, rank); zero if the rank has fewer q points
! **************************************************************************************************
   SUBROUTINE q_points_of_all_ranks(ri_rs_kp, q_by_rank)
      TYPE(ri_rs_kp_type), INTENT(IN)                    :: ri_rs_kp
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: q_by_rank(:, :)

      INTEGER                                            :: ikp, ilocal, n_rank

      n_rank = ri_rs_kp%ri_rs%para_env%num_pe
      ALLOCATE (q_by_rank(MAXVAL(ri_rs_kp%local_index_of_q), 0:n_rank - 1), SOURCE=0)
      DO ikp = 1, ri_rs_kp%nkp
         ilocal = ri_rs_kp%local_index_of_q(ikp)
         IF (ilocal > 0) q_by_rank(ilocal, MODULO(ikp, n_rank)) = ikp
      END DO

   END SUBROUTINE q_points_of_all_ranks

! **************************************************************************************************
!> \brief Build the fitted interaction M(q)⁻¹ V(q) M(q)⁻¹ for HFX or its factor K(q) = M(q)⁻¹ V(q)^½
!>        for GW and RPA from the Gaussian RI metric M and the Ewald Coulomb matrix V.
!>        The lattice sum of compute_metric_inverse_at_q_zero is released here.
!>        M(q)⁻¹ is the smoothly regularized inverse of regularized_metric_inverse; with derivatives
!>        its eigenvectors and eigenvalues and Uᴴ V(q) U are kept. M(q) and V(q) in the working
!>        RI basis are formed for batches of the q points of each rank that fit into the free
!>        memory. Optionally the vectors of the charge neutralisation of a matrix A_PQ(q) built
!>        from fitted functions of (r_l, r_l') (neutralise_fitted_ll_charge),
!>
!>          e_P(q) = Σ_Q M_PQ(q) D_QQ(q) c_Q/|c|,   X_P(q,j) = Σ_Q M_PQ(q) D_QQ(q) a_Q(j),
!>
!>        with the Bloch phases D_PP(q) = exp(i q.τ_A(P)) of the atom A(P) of the RI function P
!>        (ri_function_bloch_phases), the charges c_P of the RI functions and a(j) = M(0)⁻¹ X0(j),
!>        X0_P(j) = Σ_Q A_PQ(q=0,j) [M(0)⁻¹ c/|c|]_Q for every index j (frequency) of A.
!> \param ri_rs_kp q mesh, RI basis, RI metric, regularization of M and para_env; K(q) on exit if coulomb_q is absent
!> \param qs_env cell, atoms and basis sets for the two-centre integrals of V
!> \param charge_direction c_P/|c| of compute_metric_inverse_at_q_zero, indexed (P)
!> \param fitted_charge_coefficients a_P(j), indexed (P, j)
!> \param e_q e_P(q) of the owned q points, indexed (P, local q)
!> \param X_q X_P(q,j) of the owned q points, indexed (P, j, local q)
!> \param bloch_phases D_PP(q) of the owned q points, indexed (P, local q)
!> \param ri_function_atom atom A(P) of every RI function P
!> \param scale_coulomb a of the interaction v(r) = a/r + b erf(ω r)/r (default 1, Coulomb)
!> \param scale_long_range b (default 0); the finite reciprocal term of erf(ω r)/r at q + G = 0 is
!>        left out of V(q) and added to the term of the 1/q² singularity of the exchange energy
!> \param omega_long_range ω
!> \param layout optional single-rank eigensolver layout
!> \param full_coulomb_zero slab or wire on a Γ-centred mesh: keep the term w v vᴴ of
!>        M(0)⁻¹ V(0) M(0)⁻¹ = K(0) K(0)ᴴ + w v vᴴ in ri_rs_kp on the rank that owns q = 0, since
!>        V(0) can be indefinite (split_indefinite_coulomb_zero)
!> \param positive_coulomb_zero with charge_direction and full_coulomb_zero: K(0) K(0)ᴴ =
!>        M(0)⁻¹ (V(0) + μ ĉ ĉᴴ) M(0)⁻¹, ĉ = c/|c|, instead of dropping the negative eigenvalue
!> \param coulomb_of_functions (φ_P|v|f_c)(q) of further functions f_c of the owned q points,
!>        indexed (P, c, local q); overwritten with their fit coefficients M(q)⁻¹ (φ|v|f_c)(q)
!> \param coulomb_q HFX: store M(q)⁻¹ V(q) M(q)⁻¹ directly in real storage for each owned q
! **************************************************************************************************
   SUBROUTINE compute_ri_interaction_q(ri_rs_kp, qs_env, charge_direction, &
                                       fitted_charge_coefficients, e_q, X_q, &
                                       bloch_phases, ri_function_atom, scale_coulomb, &
                                       scale_long_range, omega_long_range, layout, &
                                       full_coulomb_zero, positive_coulomb_zero, &
                                       coulomb_of_functions, coulomb_q)
      TYPE(ri_rs_kp_type), INTENT(INOUT)                 :: ri_rs_kp
      TYPE(qs_environment_type), POINTER                 :: qs_env
      COMPLEX(KIND=dp), INTENT(IN), OPTIONAL :: charge_direction(:), &
                                                fitted_charge_coefficients(:, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT), &
         OPTIONAL                                        :: e_q(:, :), X_q(:, :, :), &
                                                            bloch_phases(:, :)
      INTEGER, ALLOCATABLE, INTENT(OUT), OPTIONAL        :: ri_function_atom(:)
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: scale_coulomb, scale_long_range, &
                                                            omega_long_range
      TYPE(cp_fm_struct_type), INTENT(IN), OPTIONAL, TARGET :: layout
      LOGICAL, INTENT(IN), OPTIONAL                      :: full_coulomb_zero, &
                                                            positive_coulomb_zero
      COMPLEX(KIND=dp), INTENT(INOUT), OPTIONAL          :: coulomb_of_functions(:, :, :)
      TYPE(ri_matrix_of_q_type), ALLOCATABLE, &
         INTENT(OUT), OPTIONAL                           :: coulomb_q(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_ri_interaction_q'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: M_q(:, :, :), V_q(:, :, :), &
                                                            V_long_range(:, :, :)
      TYPE(cp_2d_r_p_type), ALLOCATABLE                  :: contraction(:)
      INTEGER                                            :: first_local, handle, i_batch_q, &
                                                            ilocal, n_batch_local, n_q_batch, n_workers, &
                                                            n_RI, nkp_local, &
                                                            nkp_local_max
      INTEGER, ALLOCATABLE                               :: q_by_rank(:, :)
      LOGICAL                                            :: keep_coulomb_zero, shift_coulomb_zero
      TYPE(metric_block_type), ALLOCATABLE               :: blocks(:)
      REAL(KIND=dp)                                      :: a_coulomb, available_GB, b_long_range, &
                                                            budget, q_bytes, work_bytes
      REAL(KIND=dp), ALLOCATABLE                         :: local_q(:, :), values_R(:, :, :)
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      a_coulomb = 1.0_dp
      b_long_range = 0.0_dp
      IF (PRESENT(scale_coulomb)) a_coulomb = scale_coulomb
      IF (PRESENT(scale_long_range)) b_long_range = scale_long_range

      para_env => ri_rs_kp%ri_rs%para_env
      n_RI = ri_rs_kp%n_RI
      CALL atom_contractions(ri_rs_kp%auto_ri, contraction)
      ! The same cyclic map defines the local q coordinates and each batch's send order.
      nkp_local = SIZE(ri_rs_kp%Z_lP_q, 3)
      CALL q_points_of_all_ranks(ri_rs_kp, q_by_rank)
      nkp_local_max = SIZE(q_by_rank, 1)
      ALLOCATE (local_q(3, nkp_local))
      local_q(:, :) = ri_rs_kp%qpoints%xkp(:, q_by_rank(:nkp_local, para_env%mepos))
      ! GW: conserve_charge_of_fit_kp has released the lattice sum of M
      IF (.NOT. ALLOCATED(ri_rs_kp%metric_lattice)) THEN
         CALL ri_2c_integrals_of_all_cells(ri_rs_kp%metric_lattice, ri_rs_kp%metric_lattice_cells, &
                                           ri_rs_kp%ri_rs%ri_metric, 0.0_dp, qs_env, ri_rs_kp%ri_rs%basis_set_RI, &
                                           ri_rs_kp%ri_matrix_struct, ri_rs_kp%auto_ri)
      END IF
      ! All q batches use the same packed lattice and BLACS distribution.
      CALL pack_metric_lattice(ri_rs_kp%metric_lattice, values_R, blocks)
      CALL cp_fm_release(ri_rs_kp%metric_lattice)
      ! Touch the output before measuring the free memory for q batches.
      IF (PRESENT(coulomb_q)) THEN
         ALLOCATE (coulomb_q(nkp_local))
         DO ilocal = 1, nkp_local
            ALLOCATE (coulomb_q(ilocal)%values(n_RI, n_RI, 1), SOURCE=0.0_dp)
         END DO
      ELSE
         ALLOCATE (ri_rs_kp%K_q(n_RI, n_RI, nkp_local), SOURCE=z_zero)
      END IF
      IF (ri_rs_kp%keep_derivative_intermediates) THEN
         ALLOCATE (ri_rs_kp%metric_vectors(n_RI, n_RI, nkp_local), &
                   ri_rs_kp%coulomb_in_metric_eigenbasis_q(n_RI, n_RI, nkp_local), SOURCE=z_zero)
         ALLOCATE (ri_rs_kp%metric_eigenvalues(n_RI, nkp_local), SOURCE=0.0_dp)
      END IF
      IF (PRESENT(charge_direction)) THEN
         CALL ri_function_bloch_phases(qs_env, ri_rs_kp%ri_rs%basis_set_RI, ri_rs_kp%auto_ri, &
                                       local_q, bloch_phases, ri_function_atom)
         ALLOCATE (e_q(n_RI, nkp_local), &
                   X_q(n_RI, SIZE(fitted_charge_coefficients, 2), nkp_local), SOURCE=z_zero)
      END IF
      ! M(q), V(q) and the send/receive buffers all use the contracted dimension.
      ! Each concurrent inverse needs M_inv, two matrices and the ZHEEVD workspace.
      CALL mp_mem_avail_per_rank_GB(para_env, available_GB)
      budget = budget_after_reserve(available_GB)
      q_bytes = MERGE(5.0_dp, 4.0_dp, b_long_range /= 0.0_dp)*complex_bytes*REAL(n_RI, dp)**2
      work_bytes = 5.0_dp*complex_bytes*REAL(n_RI, dp)**2
      n_workers = 1
!$    n_workers = MIN(omp_get_max_threads(), nkp_local_max, MAX(1, INT(budget/(q_bytes + work_bytes))))
      n_q_batch = MAX(1, MIN(nkp_local_max, INT(MAX(0.0_dp, budget - n_workers*work_bytes)/q_bytes)))
      CALL para_env%min(n_q_batch)
      IF (PRESENT(layout)) n_workers = 1
      keep_coulomb_zero = .FALSE.
      shift_coulomb_zero = .FALSE.
      IF (PRESENT(full_coulomb_zero)) keep_coulomb_zero = full_coulomb_zero .AND. ri_rs_kp%iq_zero > 0
      IF (PRESENT(positive_coulomb_zero)) shift_coulomb_zero = positive_coulomb_zero .AND. ri_rs_kp%iq_zero > 0
      IF (shift_coulomb_zero) THEN
         CPASSERT(keep_coulomb_zero)
         CPASSERT(PRESENT(charge_direction))
      END IF
      IF (keep_coulomb_zero) THEN
         CPASSERT(.NOT. PRESENT(coulomb_q))
         IF (MODULO(ri_rs_kp%iq_zero, para_env%num_pe) == para_env%mepos) THEN
            ALLOCATE (ri_rs_kp%coulomb_zero_vector(n_RI))
         END IF
      END IF
      IF (ri_rs_kp%ri_rs%unit_nr > 0 .AND. n_q_batch < nkp_local_max) THEN
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T71,I10)') &
            'RI-RS interaction: batches of q points', (nkp_local_max + n_q_batch - 1)/n_q_batch
      END IF
      DO first_local = 1, nkp_local_max, n_q_batch
         n_batch_local = MAX(0, MIN(n_q_batch, nkp_local - first_local + 1))
         ALLOCATE (M_q(n_RI, n_RI, n_batch_local), V_q(n_RI, n_RI, n_batch_local))
         CALL ri_2c_integrals_cells_to_q_of_rank(ri_rs_kp, values_R, blocks, &
                                                 q_by_rank(first_local:MIN(first_local + n_q_batch - 1, nkp_local_max), :), M_q)
         ! The erfc(ω r)/r metric is the real-space Ewald part of the Coulomb matrix. At q = 0 of an
         ! odd mesh the reciprocal part drops the singular G = 0 term, which the Γ-point correction integrates.
         V_q(:, :, :) = M_q
         CALL add_ewald_reciprocal(V_q, qs_env, local_q(:, first_local:first_local + n_batch_local - 1), &
                                   'RI_AUX', ri_rs_kp%ri_rs%ri_metric%omega, contraction=contraction)
         ! v(r) = a/r + b erf(ω r)/r. The finite term -π b/(Ω ω²) of erf(ω r)/r at q + G = 0
         ! would make V(q = 0) indefinite for b > 0; it is added exactly to the energy of the
         ! 1/q² singularity (long_range_energy_at_q_zero_per_occupation in hfx_ri_rs_kp).
         IF (a_coulomb /= 1.0_dp) V_q(:, :, :) = a_coulomb*V_q
         IF (b_long_range /= 0.0_dp) THEN
            ALLOCATE (V_long_range(n_RI, n_RI, n_batch_local), SOURCE=z_zero)
            CALL add_ewald_reciprocal(V_long_range, qs_env, &
                                      local_q(:, first_local:first_local + n_batch_local - 1), &
                                      'RI_AUX', omega_long_range, without_q_plus_G_zero=.TRUE., &
                                      contraction=contraction)
            V_q(:, :, :) = V_q + b_long_range*V_long_range
            DEALLOCATE (V_long_range)
         END IF
         !$OMP PARALLEL DO DEFAULT(NONE) IF(n_batch_local > 1 .AND. n_workers > 1) NUM_THREADS(n_workers) SCHEDULE(STATIC) &
         !$OMP SHARED(n_batch_local, first_local, M_q, V_q) PRIVATE(i_batch_q)
         DO i_batch_q = 1, n_batch_local
            CALL compute_interaction(M_q(:, :, i_batch_q), V_q(:, :, i_batch_q), first_local + i_batch_q - 1)
         END DO
         !$OMP END PARALLEL DO
         DEALLOCATE (M_q, V_q)
      END DO
      ! Derivatives use the same lattice cells, but do not need the two-centre integrals.
      IF (.NOT. ri_rs_kp%keep_derivative_intermediates) DEALLOCATE (ri_rs_kp%metric_lattice_cells)

      CALL timestop(handle)

   CONTAINS

! **************************************************************************************************
!> \brief Compute the fitted interaction or its factor for one owned q.
!> \param metric M(q), reused as workspace for HFX
!> \param coulomb V(q), overwritten
!> \param iq Local q slot
! **************************************************************************************************
      RECURSIVE SUBROUTINE compute_interaction(metric, coulomb, iq)
         COMPLEX(KIND=dp), INTENT(INOUT)                    :: metric(:, :), coulomb(:, :)
         INTEGER, INTENT(IN)                                :: iq

         COMPLEX(KIND=dp), ALLOCATABLE                      :: direction(:), M_inv(:, :)
         INTEGER                                            :: j

         IF (PRESENT(charge_direction)) THEN
            e_q(:, iq) = MATMUL(metric, bloch_phases(:, iq)*charge_direction)
            DO j = 1, SIZE(fitted_charge_coefficients, 2)
               X_q(:, j, iq) = MATMUL(metric, bloch_phases(:, iq)*fitted_charge_coefficients(:, j))
            END DO
         END IF
         ALLOCATE (M_inv(n_RI, n_RI))
         IF (ri_rs_kp%keep_derivative_intermediates) THEN
            ASSOCIATE (U => ri_rs_kp%metric_vectors(:, :, iq))
               CALL regularized_metric_inverse(metric, ri_rs_kp%regularization_RI, M_inv, U, &
                                               ri_rs_kp%metric_eigenvalues(:, iq), layout)
               CALL similarity_transform(U, .TRUE., coulomb, ri_rs_kp%coulomb_in_metric_eigenbasis_q(:, :, iq))
            END ASSOCIATE
         ELSE
            CALL regularized_metric_inverse(metric, ri_rs_kp%regularization_RI, M_inv, layout=layout)
         END IF
         IF (q_by_rank(iq, para_env%mepos) == ri_rs_kp%iq_zero .AND. keep_coulomb_zero) THEN
            ! M(0)⁻¹ V(0) M(0)⁻¹ itself loses digits to the small eigenvalues of M(0)
            CALL split_indefinite_coulomb_zero(coulomb, charge_direction, shift_coulomb_zero, &
                                               ri_rs_kp%coulomb_zero_weight, direction, layout)
            ri_rs_kp%coulomb_zero_vector(:) = MATMUL(M_inv, direction)
         END IF
         IF (PRESENT(coulomb_of_functions)) THEN
            coulomb_of_functions(:, :, iq) = MATMUL(M_inv, coulomb_of_functions(:, :, iq))
         END IF
         IF (PRESENT(coulomb_q)) THEN
            ! HFX needs only M⁻¹ V M⁻¹. Reuse M for M⁻¹ V and form the Hermitian part in the upper
            ! triangle of V without taking a square root or discarding negative eigenvalues.
            CALL gemm_square(M_inv, 'N', coulomb, 'N', metric)
            CALL zher2k('U', 'N', n_RI, n_RI, 0.5_dp*z_one, metric, n_RI, M_inv, n_RI, 0.0_dp, coulomb, n_RI)
            CALL add_hermitian_columns_to_real(coulomb, 1, n_RI, coulomb_q(iq)%values(:, :, 1))
            RETURN
         END IF
         CALL local_complex_power(coulomb, 0.5_dp, 0.0_dp, layout=layout)
         CALL gemm_square(M_inv, 'N', coulomb, 'N', ri_rs_kp%K_q(:, :, iq))
      END SUBROUTINE compute_interaction

   END SUBROUTINE compute_ri_interaction_q

! **************************************************************************************************
!> \brief V_PQ(0) of a slab or wire (Ewald sum without the term at q + G = 0) is the Coulomb
!>        interaction of the RI functions; it is positive for densities without charge, ĉᴴ d = 0, so
!>        in exact arithmetic it has at most one negative eigenvalue λ₋, with eigenvector u₋, from the
!>        finite remainder of the q + G = 0 term in its charge channel. Split V(0) = V₊ + w u uᴴ into
!>        the part V₊ that K(0) = M(0)⁻¹ V₊^1/2 takes and one rank-one term: V₊ = V(0) - λ₋ u₋ u₋ᴴ
!>        (w = λ₋, u = u₋; the square root drops λ₋), or with shift_by_charge V₊ = V(0) + μ ĉ ĉᴴ,
!>        μ = -2/(ĉᴴ V⁻¹ ĉ) > 0 (w = -μ, u = ĉ), which is positive definite: det(V + μ ĉ ĉᴴ) = det(V)
!>        (1 + μ ĉᴴ V⁻¹ ĉ) = -det(V). The shift does not change ε(0,iω) = I + K(0)ᴴ χ(0,iω) K(0),
!>        since the charge-neutralised χ(0,iω) annihilates M(0)⁻¹ ĉ.
!> \param coulomb V_PQ(0); on exit V(0) + μ ĉ ĉᴴ with shift_by_charge
!> \param charge_direction ĉ = c/|c| with the charges c_P of the RI functions
!> \param shift_by_charge V₊ = V(0) + μ ĉ ĉᴴ
!> \param weight w, zero if V(0) is positive definite
!> \param direction u
!> \param layout optional single-rank eigensolver layout
! **************************************************************************************************
   SUBROUTINE split_indefinite_coulomb_zero(coulomb, charge_direction, shift_by_charge, weight, &
                                            direction, layout)
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: coulomb(:, :)
      COMPLEX(KIND=dp), INTENT(IN), OPTIONAL             :: charge_direction(:)
      LOGICAL, INTENT(IN)                                :: shift_by_charge
      REAL(KIND=dp), INTENT(OUT)                         :: weight
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: direction(:)
      TYPE(cp_fm_struct_type), INTENT(IN), OPTIONAL, &
         TARGET                                          :: layout

      REAL(KIND=dp), PARAMETER                           :: eps_eigenvalue = 1.0E-8_dp

      COMPLEX(KIND=dp), ALLOCATABLE                      :: U(:, :), work(:, :)
      INTEGER                                            :: j, n
      REAL(KIND=dp)                                      :: charge_inverse_charge, resolved
      REAL(KIND=dp), ALLOCATABLE                         :: lambda(:)

      n = SIZE(coulomb, 1)
      ALLOCATE (work(n, n), U(n, n), lambda(n), direction(n))
      work(:, :) = 0.5_dp*(coulomb + CONJG(TRANSPOSE(coulomb)))
      CALL cp_cfm_heevd_array(work, U, lambda, layout)
      ! cp_cfm_heevd_array sorts the eigenvalues in ascending order. A nearly linearly dependent RI
      ! basis gives eigenvalues of about ±1e-11 of the largest from rounding; they are left out
      ! here and dropped by the square root as at q /= 0. A second negative one above them means
      ! V(0) is wrong.
      resolved = eps_eigenvalue*MAXVAL(ABS(lambda))
      IF (n > 1) THEN
         IF (lambda(2) < -resolved) THEN
            CPABORT("V(0) has two negative eigenvalues")
         END IF
      END IF
      weight = 0.0_dp
      direction(:) = z_zero
      IF (lambda(1) < -resolved) THEN
         IF (shift_by_charge) THEN
            ! ĉᴴ V⁻¹ ĉ
            charge_inverse_charge = SUM(ABS(MATMUL(CONJG(TRANSPOSE(U)), charge_direction))**2/lambda, &
                                        MASK=ABS(lambda) > resolved)
            IF (charge_inverse_charge >= 0.0_dp) THEN
               CPABORT("V(0) negative outside the charge direction")
            END IF
            weight = 2.0_dp/charge_inverse_charge
            direction(:) = charge_direction
            DO j = 1, n
               coulomb(:, j) = coulomb(:, j) - weight*charge_direction*CONJG(charge_direction(j))
            END DO
         ELSE
            weight = lambda(1)
            direction(:) = U(:, 1)
         END IF
      END IF
      DEALLOCATE (work, U, lambda)

   END SUBROUTINE split_indefinite_coulomb_zero

! **************************************************************************************************
!> \brief Removes the spurious charge of the fitted functions of (r_l, r_l') from a Hermitian
!>        matrix A_PQ(q), e.g. χ_PQ(q,iω) of the fitted densities ψ_nk*(r) ψ_mk(r):
!>
!>          A'_PQ = A_PQ + L0 e_P e_Q* - e_P X_Q* - X_P e_Q*
!>
!>        with e_P(q), X_P(q) of compute_ri_interaction_q and
!>        L0 = Σ_PQ v0_P* A_PQ(q=0) v0_Q, v0 = M(0)⁻¹ c/|c|.
!>
!> \param L0 L0
!> \param e e_P(q), indexed (P)
!> \param X X_P(q), indexed (P)
!> \param A A_PQ(q) on input, A'_PQ(q) on output, indexed (P, Q)
! **************************************************************************************************
   SUBROUTINE neutralise_fitted_ll_charge(L0, e, X, A)
      REAL(KIND=dp), INTENT(IN)                          :: L0
      COMPLEX(KIND=dp), INTENT(IN)                       :: e(:), X(:)
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: A(:, :)

      INTEGER                                            :: n_RI

      n_RI = SIZE(e)
      CALL zgerc(n_RI, n_RI, CMPLX(L0, 0.0_dp, dp), e, 1, e, 1, A, n_RI)
      CALL zgerc(n_RI, n_RI, -z_one, e, 1, X, 1, A, n_RI)
      CALL zgerc(n_RI, n_RI, -z_one, X, 1, e, 1, A, n_RI)

   END SUBROUTINE neutralise_fitted_ll_charge

! **************************************************************************************************
!> \brief Pack the local two-centre blocks and collect their row and column maps once.
!> \param fm_R distributed two-centre matrices, all with the same distribution
!> \param values_R contiguous local blocks of all lattice cells
!> \param blocks global rows and columns owned by each MPI rank
! **************************************************************************************************
   SUBROUTINE pack_metric_lattice(fm_R, values_R, blocks)
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_R(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: values_R(:, :, :)
      TYPE(metric_block_type), ALLOCATABLE, INTENT(OUT)  :: blocks(:)

      INTEGER                                            :: i, icell, ncols, nrows, pcol, prow, rank
      TYPE(cp_fm_struct_type), POINTER                   :: layout

      CPASSERT(SIZE(fm_R) > 0)
      CALL cp_fm_get_info(fm_R(1), nrow_local=nrows, ncol_local=ncols, matrix_struct=layout)
      ALLOCATE (values_R(nrows, ncols, SIZE(fm_R)))
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) SHARED(fm_R, values_R, nrows, ncols)
      DO icell = 1, SIZE(fm_R)
         values_R(:, :, icell) = fm_R(icell)%local_data(1:nrows, 1:ncols)
      END DO
      !$OMP END PARALLEL DO

      ! Every rank already has the BLACS distribution, including empty rows and columns.
      ALLOCATE (blocks(0:layout%para_env%num_pe - 1))
      DO rank = 0, SIZE(blocks) - 1
         prow = layout%context%mpi2blacs(1, rank)
         pcol = layout%context%mpi2blacs(2, rank)
         ALLOCATE (blocks(rank)%rows, SOURCE=[(layout%l2g_row(i, prow), i=1, layout%nrow_locals(prow))])
         ALLOCATE (blocks(rank)%cols, SOURCE=[(layout%l2g_col(i, pcol), i=1, layout%ncol_locals(pcol))])
      END DO
   END SUBROUTINE pack_metric_lattice

! **************************************************************************************************
!> \brief Fourier transform distributed RI blocks and send each q matrix to its cyclic owner.
!> \param ri_rs_kp lattice cells, q mesh, communicator and transform backend
!> \param values_R local blocks from pack_metric_lattice
!> \param blocks global indices from pack_metric_lattice
!> \param points global q indices in this batch by destination rank, padded with zeros
!> \param matrices_q complete matrices at this rank's q points
! **************************************************************************************************
   SUBROUTINE ri_2c_integrals_cells_to_q_of_rank(ri_rs_kp, values_R, blocks, points, matrices_q)
      TYPE(ri_rs_kp_type), INTENT(IN)                    :: ri_rs_kp
      REAL(KIND=dp), INTENT(IN)                          :: values_R(:, :, :)
      TYPE(metric_block_type), INTENT(IN)                :: blocks(0:)
      INTEGER, INTENT(IN)                                :: points(:, 0:)
      COMPLEX(KIND=dp), INTENT(OUT)                      :: matrices_q(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'ri_2c_integrals_cells_to_q_of_rank'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: received(:)
      COMPLEX(KIND=dp), ALLOCATABLE, TARGET              :: sent(:)
      COMPLEX(KIND=dp), CONTIGUOUS, POINTER              :: values_q(:, :, :)
      INTEGER                                            :: handle, icol, iq, n_local, n_rank, &
                                                            n_recv, n_send, ncols, nrows, pos, rank
      INTEGER, ALLOCATABLE                               :: q_order(:), recv_counts(:), &
                                                            recv_displs(:), send_counts(:), &
                                                            send_displs(:)
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)
      para_env => ri_rs_kp%ri_rs%para_env
      n_rank = para_env%num_pe
      n_local = SIZE(matrices_q, 3)
      nrows = SIZE(values_R, 1)
      ncols = SIZE(values_R, 2)
      ALLOCATE (send_counts(0:n_rank - 1), recv_counts(0:n_rank - 1), &
                send_displs(0:n_rank - 1), recv_displs(0:n_rank - 1))
      ! PACK preserves local order within each rank.
      ALLOCATE (q_order, SOURCE=PACK(points, points > 0))
      send_counts(:) = COUNT(points > 0, DIM=1)*nrows*ncols
      n_send = 0
      n_recv = 0
      DO rank = 0, n_rank - 1
         send_displs(rank) = n_send
         n_send = n_send + send_counts(rank)
         recv_displs(rank) = n_recv
         recv_counts(rank) = SIZE(blocks(rank)%rows)*SIZE(blocks(rank)%cols)*n_local
         n_recv = n_recv + recv_counts(rank)
      END DO
      CPASSERT(send_counts(para_env%mepos) == n_local*nrows*ncols)
      CPASSERT(n_recv == SIZE(matrices_q))
      ALLOCATE (sent(MAX(1, n_send)), received(MAX(1, n_recv)))
      IF (n_send > 0) THEN
         values_q(1:nrows, 1:ncols, 1:SIZE(q_order)) => sent
         CALL cell_to_k_transform(values_R, ri_rs_kp%metric_lattice_cells, ri_rs_kp%qpoints%xkp(:, q_order), &
                                  ri_rs_kp%kpoints%nkp_grid, values_q, ri_rs_kp%kpoints%rskp_transform)
      END IF
      CALL para_env%alltoall(sent, send_counts, send_displs, received, recv_counts, recv_displs)

      !$OMP PARALLEL DEFAULT(NONE) SHARED(n_rank, n_local, blocks, matrices_q, received, recv_displs) &
      !$OMP PRIVATE(rank, nrows, ncols, iq, icol, pos)
      DO rank = 0, n_rank - 1
         nrows = SIZE(blocks(rank)%rows)
         ncols = SIZE(blocks(rank)%cols)
         !$OMP DO COLLAPSE(2) SCHEDULE(STATIC)
         DO iq = 1, n_local
            DO icol = 1, ncols
               pos = recv_displs(rank) + ((iq - 1)*ncols + icol - 1)*nrows
               matrices_q(blocks(rank)%rows, blocks(rank)%cols(icol), iq) = received(pos + 1:pos + nrows)
            END DO
         END DO
         !$OMP END DO NOWAIT
      END DO
      !$OMP END PARALLEL
      CALL timestop(handle)
   END SUBROUTINE ri_2c_integrals_cells_to_q_of_rank

! **************************************************************************************************
!> \brief RI Coulomb interaction V(q) = K(q) K(q)^H from K(q) = M(q)^-1 V(q)^1/2,
!>        which Σx and E^EXX project on the (r_l, r_l') as Z K K^H Z^H; at q = 0 of a slab or
!>        wire M(0)⁻¹ V(0) M(0)⁻¹ = K(0) K(0)ᴴ + w v vᴴ (split_indefinite_coulomb_zero), since V(0)
!>        can be indefinite.
!> \param ri_rs_kp K(q) of the q points of this rank, released here along with the q = 0 correction
!> \param coulomb_q V(q) in real storage, in the order of local_index_of_q
! **************************************************************************************************
   SUBROUTINE coulomb_matrix_from_K_q(ri_rs_kp, coulomb_q)
      TYPE(ri_rs_kp_type), INTENT(INOUT)                 :: ri_rs_kp
      TYPE(ri_matrix_of_q_type), ALLOCATABLE, &
         INTENT(OUT)                                     :: coulomb_q(:)

      COMPLEX(KIND=dp), ALLOCATABLE                      :: interaction(:, :)
      INTEGER                                            :: iq, iq_zero, n

      CPASSERT(ALLOCATED(ri_rs_kp%K_q))
      n = SIZE(ri_rs_kp%K_q, 1)
      iq_zero = 0
      IF (ALLOCATED(ri_rs_kp%coulomb_zero_vector)) iq_zero = ri_rs_kp%local_index_of_q(ri_rs_kp%iq_zero)
      ALLOCATE (coulomb_q(SIZE(ri_rs_kp%K_q, 3)))
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) SHARED(ri_rs_kp, coulomb_q, n, iq_zero) &
      !$OMP    PRIVATE(interaction, iq)
      DO iq = 1, SIZE(ri_rs_kp%K_q, 3)
         ALLOCATE (interaction(n, n), coulomb_q(iq)%values(n, n, 1))
         CALL zherk('U', 'N', n, n, 1.0_dp, ri_rs_kp%K_q(:, :, iq), n, 0.0_dp, interaction, n)
         IF (iq == iq_zero) CALL zher('U', n, ri_rs_kp%coulomb_zero_weight, ri_rs_kp%coulomb_zero_vector, &
                                      1, interaction, n)
         coulomb_q(iq)%values(:, :, 1) = 0.0_dp
         CALL add_hermitian_columns_to_real(interaction, 1, n, coulomb_q(iq)%values(:, :, 1))
         DEALLOCATE (interaction)
      END DO
      !$OMP END PARALLEL DO
      DEALLOCATE (ri_rs_kp%K_q)
      IF (ALLOCATED(ri_rs_kp%coulomb_zero_vector)) DEALLOCATE (ri_rs_kp%coulomb_zero_vector)
   END SUBROUTINE coulomb_matrix_from_K_q

! **************************************************************************************************
!> \brief View the stored atom blocks without assembling a dense block-diagonal matrix.
!> \param auto_ri Optimized RI basis
!> \param contraction Left unallocated for an explicit RI basis
! **************************************************************************************************
   SUBROUTINE atom_contractions(auto_ri, contraction)
      TYPE(auto_ri_type), INTENT(IN), TARGET             :: auto_ri
      TYPE(cp_2d_r_p_type), ALLOCATABLE, INTENT(OUT)     :: contraction(:)

      INTEGER                                            :: first, i, nopt, nref

      IF (.NOT. auto_ri%enabled) RETURN
      CPASSERT(auto_ri%ready .AND. ALLOCATED(auto_ri%sizes_ref_RI))
      ALLOCATE (contraction(SIZE(auto_ri%sizes_opt_RI)))
      DO i = 1, SIZE(contraction)
         first = auto_ri%U_Pp_atom_offset(i)
         nref = auto_ri%sizes_ref_RI(i)
         nopt = auto_ri%sizes_opt_RI(i)
         contraction(i)%array(1:nref, 1:nopt) => auto_ri%U_Pp_atom(first:first + nref*nopt - 1)
         IF (ANY(SUM(contraction(i)%array**2, DIM=1) <= TINY(1.0_dp))) THEN
            CPABORT('Empty AUTO_RI contraction column')
         END IF
      END DO
   END SUBROUTINE atom_contractions

! **************************************************************************************************
!> \brief Form distributed I_PQ(R) = (φ_P,0 | v | φ_Q,R) over every screened neighbor cell.
!>
!> The finite-range potential v and the Gaussian screening radii determine the cell set.
!> No cell is dropped because it lies outside the SCF Born-von Karman cell. Each real matrix
!> remains distributed over the existing RI matrix communicator; callers release fm_R.
!> The reciprocal interaction is I_PQ(q) = sum_R exp(i q.R) I_PQ(R).
!> \param fm_R ...
!> \param cells ...
!> \param potential ...
!> \param regularization ...
!> \param qs_env ...
!> \param basis_set_RI RI basis per kind (with AUTO_RI the reference pool)
!> \param ri_matrix_struct Layout of the working RI basis, created from the basis sizes if absent
!> \param auto_ri Contract the metric before storing each lattice image. Omit for the GW reference metric.
! **************************************************************************************************
   SUBROUTINE ri_2c_integrals_of_all_cells(fm_R, cells, potential, regularization, qs_env, basis_set_RI, &
                                           ri_matrix_struct, auto_ri)
      TYPE(cp_fm_type), ALLOCATABLE, INTENT(OUT)         :: fm_R(:)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: cells(:, :)
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential
      REAL(KIND=dp), INTENT(IN)                          :: regularization
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(gto_basis_set_p_type), DIMENSION(:), &
         INTENT(IN)                                      :: basis_set_RI
      TYPE(cp_fm_struct_type), OPTIONAL, POINTER         :: ri_matrix_struct
      TYPE(auto_ri_type), INTENT(IN), OPTIONAL, TARGET   :: auto_ri

      CHARACTER(LEN=*), PARAMETER :: routineN = 'ri_2c_integrals_of_all_cells'

      INTEGER                                            :: bounds(3), cell_index(3), handle, icell, &
                                                            ix, iy, iz, ncells
      INTEGER, ALLOCATABLE, TARGET                       :: cell_map(:, :, :)
      INTEGER, CONTIGUOUS, POINTER                       :: col_sizes(:), occupied(:), sizes(:)
      TYPE(cp_2d_r_p_type), ALLOCATABLE                  :: contraction(:)
      TYPE(cp_blacs_env_type), POINTER                   :: blacs
      TYPE(cp_fm_struct_type), POINTER                   :: matrix_struct
      TYPE(dbcsr_distribution_type)                      :: distribution
      TYPE(dbcsr_type), ALLOCATABLE                      :: matrices(:)
      TYPE(distribution_2d_type), POINTER                :: dist_2d
      TYPE(kpoint_type), POINTER                         :: kpoints_ptr
      TYPE(kpoint_type), TARGET                          :: kpoints
      TYPE(mp_para_env_type), POINTER                    :: para
      TYPE(neighbor_list_iterator_p_type), POINTER       :: iterator(:)
      TYPE(neighbor_list_set_p_type), POINTER            :: neighbors(:)
      TYPE(particle_type), POINTER                       :: particles(:)
      TYPE(qs_kind_type), POINTER                        :: qs_kinds(:)

      CALL timeset(routineN, handle)

      NULLIFY (blacs, para, matrix_struct)
      CALL get_qs_env(qs_env, distribution_2d=dist_2d, particle_set=particles, qs_kind_set=qs_kinds, &
                      blacs_env=blacs, para_env=para)
      ALLOCATE (sizes(SIZE(particles)))
      CALL get_particle_set(particles, qs_kinds, nsgf=sizes, basis=basis_set_RI)
      IF (PRESENT(auto_ri)) CALL atom_contractions(auto_ri, contraction)
      IF (ALLOCATED(contraction)) THEN
         CPASSERT(ALL(sizes == auto_ri%sizes_ref_RI))
         sizes(:) = auto_ri%sizes_opt_RI
      END IF
      NULLIFY (neighbors, iterator)
      CALL build_2c_neighbor_lists(neighbors, basis_set_RI, basis_set_RI, &
                                   potential, "full_2c_RI", qs_env, sym_ij=.FALSE., dist_2d=dist_2d)
      bounds = 0
      CALL neighbor_list_iterator_create(iterator, neighbors)
      DO WHILE (neighbor_list_iterate(iterator) == 0)
         CALL get_iterator_info(iterator, cell=cell_index)
         bounds = MAX(bounds, ABS(cell_index))
      END DO
      CALL neighbor_list_iterator_release(iterator)
      CALL para%max(bounds)
      ! Mark occupied cells on all ranks, then replace each mark by its global index.
      ALLOCATE (cell_map(-bounds(1):bounds(1), -bounds(2):bounds(2), -bounds(3):bounds(3)), SOURCE=0)
      CALL neighbor_list_iterator_create(iterator, neighbors)
      DO WHILE (neighbor_list_iterate(iterator) == 0)
         CALL get_iterator_info(iterator, cell=cell_index)
         cell_map(cell_index(1), cell_index(2), cell_index(3)) = 1
      END DO
      CALL neighbor_list_iterator_release(iterator)
      occupied(1:SIZE(cell_map)) => cell_map
      CALL para%max(occupied)
      ncells = SUM(occupied)
      CPASSERT(ncells > 0)
      ALLOCATE (cells(3, ncells), fm_R(ncells))
      icell = 0
      DO ix = -bounds(1), bounds(1)
         DO iy = -bounds(2), bounds(2)
            DO iz = -bounds(3), bounds(3)
               IF (cell_map(ix, iy, iz) == 0) CYCLE
               icell = icell + 1
               cells(:, icell) = [ix, iy, iz]
               cell_map(ix, iy, iz) = icell
            END DO
         END DO
      END DO
      kpoints%cell_to_index => cell_map
      kpoints_ptr => kpoints
      ALLOCATE (matrices(ncells))
      CALL cp_dbcsr_dist2d_to_dist(dist_2d, distribution)
      ALLOCATE (col_sizes, SOURCE=sizes)
      CALL dbcsr_create(matrices(1), "full RI two-center", distribution, dbcsr_type_no_symmetry, sizes, col_sizes)
      DEALLOCATE (col_sizes)
      DO icell = 2, ncells
         CALL dbcsr_create(matrices(icell), template=matrices(1))
      END DO
      CALL build_2c_integrals(matrices, 0.0_dp, qs_env, neighbors, basis_set_RI, &
                              basis_set_RI, potential, do_kpoints=.TRUE., &
                              ext_kpoints=kpoints_ptr, regularization_RI=regularization, &
                              contraction=contraction)
      IF (PRESENT(ri_matrix_struct)) THEN
         matrix_struct => ri_matrix_struct
      ELSE
         ! The separate GW Gamma correction needs the uncontracted metric.
         CALL cp_fm_struct_create(matrix_struct, context=blacs, nrow_global=SUM(sizes), &
                                  ncol_global=SUM(sizes), para_env=para)
      END IF
      DO icell = 1, ncells
         CALL cp_fm_create(fm_R(icell), matrix_struct)
         IF (para%num_pe == 1) THEN
            CALL copy_dbcsr_to_local(matrices(icell), fm_R(icell)%local_data)
         ELSE
            CALL copy_dbcsr_to_fm(matrices(icell), fm_R(icell))
         END IF
         CALL dbcsr_release(matrices(icell))
      END DO
      CALL dbcsr_distribution_release(distribution)
      CALL release_neighbor_list_sets(neighbors)
      IF (.NOT. PRESENT(ri_matrix_struct)) CALL cp_fm_struct_release(matrix_struct)
      DEALLOCATE (matrices, sizes)

      CALL timestop(handle)

   END SUBROUTINE ri_2c_integrals_of_all_cells

! **************************************************************************************************
!> \brief Evaluate I_PQ(q) = sum_R exp(i q.R) I_PQ(R) collectively into an existing dense matrix.
!>
!> q is in reciprocal fractional coordinates, so q.R includes 2π. The real-space matrices
!> stay distributed; no global RI-by-RI-by-cell array is replicated on the ranks.
!> \param fm_R ...
!> \param cells ...
!> \param qpoint ...
!> \param matrix_q ...
! **************************************************************************************************
   SUBROUTINE ri_2c_integrals_cells_to_q(fm_R, cells, qpoint, matrix_q)
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_R(:)
      INTEGER, INTENT(IN)                                :: cells(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: qpoint(3)
      COMPLEX(KIND=dp), INTENT(OUT)                      :: matrix_q(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'ri_2c_integrals_cells_to_q'

      COMPLEX(KIND=dp)                                   :: phase
      INTEGER                                            :: handle, icell, icol, irow, ncols, nrows
      INTEGER, POINTER                                   :: cols(:), rows(:)

      CALL timeset(routineN, handle)

      CPASSERT(SIZE(fm_R) > 0)
      CPASSERT(SIZE(cells, 1) == 3)
      CPASSERT(SIZE(cells, 2) == SIZE(fm_R))
      CALL cp_fm_get_info(fm_R(1), nrow_local=nrows, ncol_local=ncols, row_indices=rows, col_indices=cols)
      matrix_q = z_zero
      DO icell = 1, SIZE(fm_R)
         phase = EXP(CMPLX(0.0_dp, twopi*DOT_PRODUCT(qpoint, REAL(cells(:, icell), dp)), dp))
         DO icol = 1, ncols
            DO irow = 1, nrows
               matrix_q(rows(irow), cols(icol)) = matrix_q(rows(irow), cols(icol)) + &
                                                  phase*fm_R(icell)%local_data(irow, icol)
            END DO
         END DO
      END DO
      CALL fm_R(1)%matrix_struct%para_env%sum(matrix_q)

      CALL timestop(handle)

   END SUBROUTINE ri_2c_integrals_cells_to_q

! **************************************************************************************************
!> \brief Bloch phases exp(i q.τ_A(P)) of the atom A(P) of every RI function P at the given q points.
!> τ_A is the atom position folded into the cell as in the neighbour lists, so that a coefficient vector c_P
!> multiplied by the phase describes the function Σ_P c_P Σ_R exp(i q.(R + τ_A(P))) φ_P(r - R - τ_A(P)), which does
!> not change when an atom is moved by a lattice vector, in the convention I_PQ(q) = Σ_R exp(i q.R) I_PQ(R) of
!> ri_2c_integrals_cells_to_q.
!> \param qs_env QS environment: atoms and cell
!> \param basis_set_RI RI basis per kind, without AUTO_RI
!> \param auto_ri AUTO_RI basis; its RI functions per atom when enabled
!> \param qpoints q in reciprocal fractional coordinates, indexed (direction, q)
!> \param bloch_phases exp(i q.τ_A(P)), indexed (P, q)
!> \param ri_function_atom atom A(P) of every RI function P (optional)
! **************************************************************************************************
   SUBROUTINE ri_function_bloch_phases(qs_env, basis_set_RI, auto_ri, qpoints, bloch_phases, ri_function_atom)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(gto_basis_set_p_type), DIMENSION(:), &
         INTENT(IN)                                      :: basis_set_RI
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      REAL(KIND=dp), INTENT(IN)                          :: qpoints(:, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: bloch_phases(:, :)
      INTEGER, ALLOCATABLE, INTENT(OUT), OPTIONAL        :: ri_function_atom(:)

      INTEGER                                            :: i_RI, iatom, iq, n_RI
      INTEGER, ALLOCATABLE                               :: sizes(:)
      REAL(KIND=dp)                                      :: fractional(3)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(particle_type), POINTER                       :: particles(:)
      TYPE(qs_kind_type), POINTER                        :: qs_kinds(:)

      CALL get_qs_env(qs_env, cell=cell, particle_set=particles, qs_kind_set=qs_kinds)
      ALLOCATE (sizes(SIZE(particles)))
      IF (auto_ri%enabled) THEN
         sizes(:) = auto_ri%sizes_opt_RI
      ELSE
         CALL get_particle_set(particles, qs_kinds, nsgf=sizes, basis=basis_set_RI)
      END IF
      n_RI = SUM(sizes)
      ALLOCATE (bloch_phases(n_RI, SIZE(qpoints, 2)))
      IF (PRESENT(ri_function_atom)) ALLOCATE (ri_function_atom(n_RI))
      i_RI = 0
      DO iatom = 1, SIZE(particles)
         CALL real_to_scaled(fractional, pbc(particles(iatom)%r, cell), cell)
         IF (PRESENT(ri_function_atom)) ri_function_atom(i_RI + 1:i_RI + sizes(iatom)) = iatom
         DO iq = 1, SIZE(qpoints, 2)
            bloch_phases(i_RI + 1:i_RI + sizes(iatom), iq) = &
               EXP(CMPLX(0.0_dp, twopi*DOT_PRODUCT(qpoints(:, iq), fractional), dp))
         END DO
         i_RI = i_RI + sizes(iatom)
      END DO
      DEALLOCATE (sizes)

   END SUBROUTINE ri_function_bloch_phases

! **************************************************************************************************
!> \brief Charge ∫ φ_P(r) dr of each RI function, for the projection P=I-ff†/(f†f) that removes
!>        the net charge in the Γ-point correction.
!> For a primitive x^(2m) exp(-α x²), I_0=sqrt(π/α), I_2m=(2m-1)I_(2m-2)/(2α).
!> Odd Cartesian moments vanish; the existing spherical contraction supplies normalization.
!> \param qs_env Atomic auxiliary bases.
!> \param charge Integrals of the reference auxiliary functions.
! **************************************************************************************************
   SUBROUTINE charges_of_ri_functions(qs_env, charge)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      COMPLEX(KIND=dp), INTENT(OUT)                      :: charge(:)

      INTEGER                                            :: first, iatom, ico, il, ipgf, iset, isgf, &
                                                            lmax, ncart, offset
      REAL(KIND=dp)                                      :: alpha
      REAL(KIND=dp), ALLOCATABLE                         :: moments(:), primitive(:)
      TYPE(gto_basis_set_type), POINTER                  :: basis
      TYPE(particle_type), POINTER                       :: particles(:)
      TYPE(qs_kind_type), POINTER                        :: qs_kinds(:)

      CALL get_qs_env(qs_env, particle_set=particles, qs_kind_set=qs_kinds)
      charge = z_zero
      first = 0
      DO iatom = 1, SIZE(particles)
         CALL get_qs_kind(qs_kinds(particles(iatom)%atomic_kind%kind_number), &
                          basis_set=basis, basis_type='RI_AUX')
         DO iset = 1, basis%nset
            lmax = basis%lmax(iset)
            ncart = ncoset(lmax)
            ALLOCATE (moments(0:lmax), primitive(ncart*basis%npgf(iset)))
            primitive = 0.0_dp
            DO ipgf = 1, basis%npgf(iset)
               alpha = basis%zet(ipgf, iset)
               moments = 0.0_dp
               moments(0) = SQRT(pi/alpha)
               DO il = 2, lmax, 2
                  moments(il) = REAL(il - 1, dp)*moments(il - 2)/(2.0_dp*alpha)
               END DO
               DO ico = ncoset(basis%lmin(iset) - 1) + 1, ncart
                  primitive((ipgf - 1)*ncart + ico) = PRODUCT(moments(indco(:, ico)))
               END DO
            END DO
            offset = basis%first_sgf(1, iset)
            DO isgf = offset, offset + basis%nsgf_set(iset) - 1
               charge(first + isgf) = CMPLX(SUM(basis%sphi(1:SIZE(primitive), isgf)*primitive), 0.0_dp, dp)
            END DO
            DEALLOCATE (moments, primitive)
         END DO
         first = first + basis%nsgf
      END DO
      CPASSERT(first == SIZE(charge))

   END SUBROUTINE charges_of_ri_functions

END MODULE ri_rs_kp_metric_and_coulomb_matrices
