!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Forces and stress of an energy E that depends on the geometry through the RI-RS quantities
!>        of a molecule or of the Γ-point: the atomic orbitals ϕ_μ(r_l) on the RI-RS grid, the fit
!>        coefficients Z_lP and the interaction V_PQ between the RI basis functions φ_P. The routines
!>        need the derivatives
!>
!>          Ξ_lμ = ∂E/∂ϕ_μ(r_l),   ζ_lP = ∂E/∂Z_lP,   Γ_PQ = ∂E/∂V_PQ
!>
!>        and return dE/dR_A for every atom A and the virial -dE/dε_ij. The grid points move with
!>        their atoms, r_l = R_{A_l} + s_l with fixed s_l; the contraction coefficients U_Pp of
!>        AUTO_RI are fixed.
!>
!>        Indices: μ, ν atomic orbitals; P, Q, R, S RI basis functions; l, l' grid points; σ spin;
!>        A, B atoms; T lattice vectors.
!> \par History
!>      12.2026 created
! **************************************************************************************************
MODULE ri_rs_gamma_forces_stress
   USE auto_ri_types,                   ONLY: auto_ri_contraction_of_atom,&
                                              auto_ri_type
   USE basis_set_types,                 ONLY: gto_basis_set_p_type,&
                                              gto_basis_set_type
   USE cell_types,                      ONLY: pbc
   USE coulomb_integral_interface,      ONLY: coulomb_integral_cleanup,&
                                              coulomb_integral_context_type,&
                                              coulomb_integral_init
   USE cp_array_utils,                  ONLY: cp_2d_r_p_type
   USE cp_blacs_env,                    ONLY: cp_blacs_env_create,&
                                              cp_blacs_env_release,&
                                              cp_blacs_env_type
   USE cp_fm_basic_linalg,              ONLY: cp_fm_row_scale,&
                                              cp_fm_schur_product
   USE cp_fm_cholesky,                  ONLY: cp_fm_cholesky_solve
   USE cp_fm_redistribution,            ONLY: cp_fm_to_array
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_copy_general,&
                                              cp_fm_create,&
                                              cp_fm_get_info,&
                                              cp_fm_release,&
                                              cp_fm_set_submatrix,&
                                              cp_fm_to_fm,&
                                              cp_fm_type
   USE input_constants,                 ONLY: do_potential_coulomb
   USE integral_library_types,          ONLY: coulomb_operator_type,&
                                              cutoff_screen_factor,&
                                              library_libint
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE machine,                         ONLY: m_walltime
   USE message_passing,                 ONLY: mp_para_env_type
   USE omp_lib,                         ONLY: omp_destroy_lock,&
                                              omp_get_max_threads,&
                                              omp_get_thread_num,&
                                              omp_init_lock,&
                                              omp_lock_kind,&
                                              omp_set_lock,&
                                              omp_unset_lock
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE r12_fundamentals,                ONLY: r12_fundamentals_init
   USE ri_rs_ao_on_grid,                ONLY: evaluate_ao_basis_on_grid,&
                                              lattice_images_in_range
   USE ri_rs_gamma_dbcsr_matrices,      ONLY: create_fm_from_dbcsr
   USE ri_rs_grid_optimization,         ONLY: create_ri_rs_fit_rhs,&
                                              jacobi_floor,&
                                              solve_Z_lP_of_cluster
   USE ri_rs_kp_compute_d_lP_numeric,   ONLY: write_ri_rs_progress
   USE ri_rs_kp_forces_stress,          ONLY: two_centre_derivative_of_atom_pair
   USE ri_rs_memory_budget,             ONLY: real_bytes
   USE ri_rs_setup,                     ONLY: ao_norms_on_grid_points,&
                                              assign_global_fit_atoms,&
                                              build_phi_on_sphere,&
                                              grid_points_of_atom_pair,&
                                              grid_points_per_chunk,&
                                              ranks_of_largest_fit,&
                                              ri_sizes_of_atoms
   USE ri_rs_three_centre_integrals,    ONLY: add_three_centre_derivatives_times_density,&
                                              three_centre_context_create,&
                                              three_centre_context_release,&
                                              three_centre_integrals_of_atom_triple_images,&
                                              three_centre_workspace_create,&
                                              three_centre_workspace_release
   USE ri_rs_types,                     ONLY: ri_rs_ao_radius,&
                                              ri_rs_env,&
                                              rows_of_rank,&
                                              three_centre_context_type,&
                                              three_centre_workspace_type
   USE virial_methods,                  ONLY: virial_pair_force
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_gamma_forces_stress'

   ! Matrices of the size (points of the sphere) x (AO + RI functions of one atom) in the fit
   REAL(KIND=dp), PARAMETER, PRIVATE :: matrices_per_sphere = 3.0_dp
   ! Largest number of elements (l, l') on one rank of a matrix with two grid indices, 160 MB
   REAL(KIND=dp), PARAMETER, PRIVATE :: grid_matrix_elements = 2.0E7_dp

   PUBLIC :: add_elementwise_product_times_matrix, forces_stress_from_ao_values_gamma, &
             forces_stress_from_fit_coefficients_gamma, forces_stress_from_two_centre_integrals

CONTAINS

! **************************************************************************************************
!> \brief R_lm += α Σ_l' S_ll' T_ll' E_l'm for matrices with rows l of the RI-RS grid,
!>
!>          S_ll' = Σ_i A_li B_l'i,   T_ll' = Σ_n C_ln E_l'n,
!>
!>        for one batch of rows l after the other (S_ll' of all rows may not fit into the memory)
!> \param alpha α
!> \param A A_li
!> \param B B_li
!> \param E E_lm
!> \param R R_lm
!> \param C C_ln; without C, T_ll' = S_ll'
!> \param symmetrize S_ll' = Σ_i (A_li B_l'i + B_li A_l'i)
! **************************************************************************************************
   SUBROUTINE add_elementwise_product_times_matrix(alpha, A, B, E, R, C, symmetrize)
      REAL(KIND=dp), INTENT(IN)                          :: alpha
      TYPE(cp_fm_type), INTENT(IN)                       :: A, B, E, R
      TYPE(cp_fm_type), INTENT(IN), OPTIONAL             :: C
      LOGICAL, INTENT(IN), OPTIONAL                      :: symmetrize

      CHARACTER(LEN=*), PARAMETER :: routineN = 'add_elementwise_product_times_matrix'

      INTEGER                                            :: first, handle, n, n_i, n_l, n_m, n_rows
      TYPE(cp_fm_type)                                   :: S, T

      CALL timeset(routineN, handle)

      CALL cp_fm_get_info(A, nrow_global=n_l, ncol_global=n_i)
      CALL cp_fm_get_info(E, ncol_global=n_m)
      n_rows = MIN(n_l, MAX(1, INT(grid_matrix_elements*A%matrix_struct%para_env%num_pe/n_l)))
      CALL cp_fm_create(S, A%matrix_struct, nrow=n_rows, ncol=n_l, set_zero=.TRUE.)
      IF (PRESENT(C)) CALL cp_fm_create(T, S%matrix_struct, set_zero=.TRUE.)
      DO first = 1, n_l, n_rows
         n = MIN(n_rows, n_l - first + 1)
         CALL parallel_gemm("N", "T", n, n_l, n_i, 1.0_dp, A, B, 0.0_dp, S, a_first_row=first)
         IF (PRESENT(symmetrize)) THEN
            IF (symmetrize) CALL parallel_gemm("N", "T", n, n_l, n_i, 1.0_dp, B, A, 1.0_dp, S, &
                                               a_first_row=first)
         END IF
         IF (PRESENT(C)) THEN
            CALL parallel_gemm("N", "T", n, n_l, n_m, 1.0_dp, C, E, 0.0_dp, T, a_first_row=first)
            CALL cp_fm_schur_product(S, T, S)
         ELSE
            CALL cp_fm_schur_product(S, S, S)
         END IF
         CALL parallel_gemm("N", "N", n, n_m, n_l, alpha, S, E, 1.0_dp, R, c_first_row=first)
      END DO
      CALL cp_fm_release(S)
      IF (PRESENT(C)) CALL cp_fm_release(T)

      CALL timestop(handle)

   END SUBROUTINE add_elementwise_product_times_matrix

! **************************************************************************************************
!> \brief Forces and stress from two-centre integrals of the RI basis functions,
!>
!>          dE/dR_A += c Σ_PQ G_PQ dI_PQ/dR_A,   I_PQ = Σ_T (P|v|Q T)
!>
!>        with AUTO_RI: G_PQ = Σ_pq U_Pp G_pq U_Qq
!> \param ri_rs cell, atoms, RI basis (reference functions of AUTO_RI) and ranks
!> \param basis_set basis functions P and Q of every element: the RI basis, or with an (AUTO_RI)
!>        contraction any other basis set
!> \param auto_ri AUTO_RI contraction
!> \param v_operator interaction v
!> \param prefactor c
!> \param G G_PQ, symmetric
!> \param dE_dR dE/dR_A, the part of this rank is added
!> \param virial -dE/dε_ij, the part of this rank is added
! **************************************************************************************************
   SUBROUTINE forces_stress_from_two_centre_integrals(ri_rs, basis_set, auto_ri, v_operator, prefactor, &
                                                      G, dE_dR, virial)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(gto_basis_set_p_type), DIMENSION(:), &
         INTENT(IN)                                      :: basis_set
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      TYPE(coulomb_operator_type), INTENT(IN)            :: v_operator
      REAL(KIND=dp), INTENT(IN)                          :: prefactor
      TYPE(cp_fm_type), INTENT(IN)                       :: G
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'forces_stress_from_two_centre_integrals'

      INTEGER                                            :: a, b, first_P, first_row, handle, ix, &
                                                            iy, iz, l_max, last_P, last_row, &
                                                            n_atom, n_b, n_RI, row
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: first_RI, sizes_RI
      INTEGER, DIMENSION(3)                              :: n_hi, n_lo
      REAL(KIND=dp)                                      :: dr_ab, ra(3), radius, rb(3), &
                                                            rb_image(3), term(3)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: G_ab, G_block, G_rows, U_a, U_b, U_G
      TYPE(coulomb_integral_context_type)                :: context
      TYPE(cp_fm_type)                                   :: G_copy
      TYPE(gto_basis_set_type), POINTER                  :: basis_a, basis_b

      CALL timeset(routineN, handle)

      n_atom = ri_rs%n_atom
      CALL ri_sizes_of_atoms(ri_rs, auto_ri, sizes_RI)
      ALLOCATE (first_RI(n_atom))
      first_RI(:) = [(SUM(sizes_RI(1:a - 1)) + 1, a=1, n_atom)]
      l_max = 0
      DO a = 1, n_atom
         basis_a => basis_set(ri_rs%particle_set(a)%atomic_kind%kind_number)%gto_basis_set
         l_max = MAX(l_max, MAXVAL(basis_a%lmax))
      END DO
      CALL r12_fundamentals_init(2*l_max + 1, v_operator, ri_rs%para_env)
      ! This rank calculates the pairs of atoms (a, b) with first_P <= row of the pair <= last_P (row:
      ! see below) and needs all rows P of G_PQ of these atoms a
      n_RI = SUM(sizes_RI)
      CALL rows_of_rank(n_RI, ri_rs%para_env%mepos, ri_rs%para_env%num_pe, first_P, last_P)
      first_row = first_P
      last_row = last_P
      IF (first_P <= last_P) THEN
         first_row = MAXVAL(first_RI, MASK=first_RI <= first_P)
         last_row = MINVAL(first_RI + sizes_RI - 1, MASK=first_RI + sizes_RI - 1 >= last_P)
      END IF
      ! cp_fm_to_array releases its matrix
      CALL cp_fm_create(G_copy, G%matrix_struct)
      CALL cp_fm_to_fm(G, G_copy)
      CALL cp_fm_to_array(G_rows, first_row, last_row, 1, n_RI, G_copy)
      ! range of the interaction, as in the screening of the integrals
      dr_ab = HUGE(1.0_dp)
      IF (v_operator%potential_type /= do_potential_coulomb) THEN
         dr_ab = v_operator%cutoff_radius*cutoff_screen_factor
      END IF

!$OMP PARALLEL DEFAULT(NONE) REDUCTION(+:dE_dR, virial) &
!$OMP    SHARED(n_atom, ri_rs, basis_set, auto_ri, first_RI, first_P, last_P, first_row, &
!$OMP           sizes_RI, G_rows, dr_ab, v_operator, prefactor, l_max) &
!$OMP    PRIVATE(A, b, n_b, row, basis_a, basis_b, G_ab, G_block, U_a, U_b, U_G, ra, rb, radius, &
!$OMP            n_lo, n_hi, ix, iy, iz, rb_image, term, context)
      context = coulomb_integral_context_type()
      CALL coulomb_integral_init(context, max_am_2c=l_max, derivative_order=1, library=library_libint)
!$OMP DO SCHEDULE(DYNAMIC) COLLAPSE(2)
      DO a = 1, n_atom
      DO b = 1, n_atom
         IF (sizes_RI(a) == 0 .OR. sizes_RI(b) == 0) CYCLE
         ! one of the equal pairs (a, b) and (b, a), about n_atom/2 atoms b for every atom a
         n_b = MODULO(b - a, n_atom)
         IF (2*n_b > n_atom .OR. (2*n_b == n_atom .AND. a > b)) CYCLE
         ! the pairs of an atom a are divided evenly over its rows P, so over the ranks that own them
         row = first_RI(a) + n_b*sizes_RI(a)/(n_atom/2 + 1)
         IF (row < first_P .OR. row > last_P) CYCLE
         basis_a => basis_set(ri_rs%particle_set(a)%atomic_kind%kind_number)%gto_basis_set
         basis_b => basis_set(ri_rs%particle_set(b)%atomic_kind%kind_number)%gto_basis_set
         ALLOCATE (G_block(sizes_RI(a), sizes_RI(b)))
         G_block(:, :) = G_rows(first_RI(a) - first_row + 1:first_RI(a) - first_row + sizes_RI(a), &
                                first_RI(b):first_RI(b) + sizes_RI(b) - 1)
         IF (auto_ri%enabled) THEN
            CALL auto_ri_contraction_of_atom(auto_ri, a, U_a)
            CALL auto_ri_contraction_of_atom(auto_ri, b, U_b)
            ALLOCATE (G_ab(SIZE(U_a, 1), SIZE(U_b, 1)))
            ALLOCATE (U_G(SIZE(U_a, 1), sizes_RI(b)))
            U_G(:, :) = MATMUL(U_a, G_block)
            G_ab(:, :) = MATMUL(U_G, TRANSPOSE(U_b))
            DEALLOCATE (G_block, U_G)
         ELSE
            CALL MOVE_ALLOC(G_block, G_ab)
         END IF
         ra(:) = pbc(ri_rs%particle_set(a)%r, ri_rs%cell)
         rb(:) = pbc(ri_rs%particle_set(b)%r, ri_rs%cell)
         radius = basis_a%kind_radius + basis_b%kind_radius + dr_ab
         CALL lattice_images_in_range(ri_rs%cell, rb - ra, radius, n_lo, n_hi)
         DO ix = n_lo(1), n_hi(1)
            DO iy = n_lo(2), n_hi(2)
               DO iz = n_lo(3), n_hi(3)
                  IF (a == b .AND. ix == 0 .AND. iy == 0 .AND. iz == 0) CYCLE
                  rb_image(:) = rb + MATMUL(ri_rs%cell%hmat, REAL([ix, iy, iz], dp))
                  IF (NORM2(rb_image - ra) > radius) CYCLE
                  CALL two_centre_derivative_of_atom_pair(basis_a, basis_b, ra, rb_image, dr_ab, &
                                                          v_operator, context, G_ab, term)
                  term(:) = MERGE(1.0_dp, 2.0_dp, a == b)*prefactor*term
                  dE_dR(:, a) = dE_dR(:, a) + term
                  dE_dR(:, b) = dE_dR(:, b) - term
                  CALL virial_pair_force(virial, -1.0_dp, term, ra - rb_image)
               END DO
            END DO
         END DO
         DEALLOCATE (G_ab)
      END DO
      END DO
!$OMP END DO
      CALL coulomb_integral_cleanup(context)
!$OMP END PARALLEL

      CALL timestop(handle)

   END SUBROUTINE forces_stress_from_two_centre_integrals

! **************************************************************************************************
!> \brief Forces and stress from the fit coefficients. For the RI basis functions P of an atom,
!>
!>          Σ_l' [D_ll' + λ δ_ll' max(D_ll, D_min)] Z_l'P = d_lP,   D_ll' = [Σ_μ ϕ_μ(r_l) ϕ_μ(r_l')]²,
!>          d_lP = Σ_μν ϕ_μ(r_l) ϕ_ν(r_l) (μν|m|P)
!>
!>        with D_min = jacobi_floor and the grid points l of the sphere of the atom or all grid
!>        points. B_lP solves
!>
!>          Σ_l' [D_ll' + λ δ_ll' max(D_ll, D_min)] B_l'P = ζ_lP
!>
!>        and gives with Y_ll' = Σ_P (B_lP Z_l'P + Z_lP B_l'P)/2 the change of the energy
!>
!>          Σ_lP ζ_lP dZ_lP = Σ_lP B_lP dd_lP - Σ_ll' Y_ll' (1 + λ δ_ll') dD_ll',
!>
!>        without λ where D_ll < D_min.
!>
!>        The changes of ϕ_μ(r_l) in d_lP and D_ll' are added to Ξ_lμ, the changes of the integrals
!>        (μν|m|P) to the forces and the virial.
!> \param ri_rs grid, ϕ_μ(r_l), Z_lP, atoms, basis sets, RI metric m, λ and ranks
!> \param auto_ri AUTO_RI contraction
!> \param dE_dZ ζ_lP, released here to save memory
!> \param dE_dphi Ξ_lμ, the change with ϕ_μ(r_l) is added
!> \param dE_dR dE/dR_A, the part of this rank is added
!> \param virial -dE/dε_ij, the part of this rank is added
! **************************************************************************************************
   SUBROUTINE forces_stress_from_fit_coefficients_gamma(ri_rs, auto_ri, dE_dZ, dE_dphi, dE_dR, virial)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      TYPE(cp_fm_type), INTENT(INOUT)                    :: dE_dZ
      TYPE(cp_fm_type), INTENT(IN)                       :: dE_dphi
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'forces_stress_from_fit_coefficients_gamma'

      INTEGER :: atom, first, first_P, handle, i_my, i_thread, last, last_P, n_atom, n_rows, &
         next_progress, rank_in_group, ranks_in_group, ranks_per_fit
      INTEGER(KIND=omp_lock_kind), ALLOCATABLE, &
         DIMENSION(:)                                    :: lock_of_atom
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: ao_atoms, ao_col_start, first_AO, &
                                                            grid_idx, my_atoms, sizes_RI
      LOGICAL                                            :: all_points, periodic
      REAL(KIND=dp)                                      :: array_bytes, n_AO, n_grid, t_start
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: B, B_columns, columns, dE_dphi_atom, &
                                                            phi_atom, U_Pp, Z_columns
      TYPE(cp_2d_r_p_type), ALLOCATABLE, DIMENSION(:)    :: dE_dphi_columns
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env_group
      TYPE(cp_fm_type)                                   :: phi, Z_lP
      TYPE(mp_para_env_type), POINTER                    :: group
      TYPE(three_centre_context_type)                    :: context
      TYPE(three_centre_workspace_type), ALLOCATABLE, &
         DIMENSION(:)                                    :: derivative_ws, value_ws

! matrices of the size (points of the sphere) x (AO + RI functions of one atom) in the fit

      CALL timeset(routineN, handle)

      n_atom = ri_rs%n_atom
      all_points = ri_rs%fit_on_all_grid_points
      periodic = ANY(ri_rs%cell%perd /= 0)
      CALL ri_sizes_of_atoms(ri_rs, auto_ri, sizes_RI)
      ALLOCATE (first_AO(n_atom))
      first_AO(:) = [(SUM(ri_rs%sizes_AO(1:atom - 1)) + 1, atom=1, n_atom)]
      ! a sphere whose D_ll' does not fit in the memory of one rank is solved by a group of ranks, as
      ! in the fit of Z_lP
      ranks_per_fit = 1
      IF (.NOT. all_points) THEN
         ! dE_dphi_columns, B_columns, Z_columns, and the matrices of the sphere of one atom
         n_grid = REAL(ri_rs%n_grid_points, dp)
         n_AO = REAL(SUM(ri_rs%sizes_AO), dp)
         array_bytes = real_bytes*(n_grid*(n_AO + 2.0_dp*SUM(sizes_RI)/ri_rs%para_env%num_pe) + &
                                   matrices_per_sphere*REAL(ri_rs%fit_max_grid, dp)* &
                                   (n_AO + MAXVAL(sizes_RI)))
         ranks_per_fit = ranks_of_largest_fit(ri_rs, array_bytes)
      END IF
      CALL assign_global_fit_atoms(ri_rs%para_env, sizes_RI, my_atoms, rank_in_group, &
                                   ranks_in_group, first_P, min_ranks_per_group=ranks_per_fit)
      last_P = first_P - 1 + SUM(sizes_RI(my_atoms))
      ALLOCATE (group)
      CALL group%from_split(ri_rs%para_env, ri_rs%para_env%mepos - rank_in_group)
      NULLIFY (blacs_env_group)
      CALL cp_blacs_env_create(blacs_env=blacs_env_group, para_env=group)

      CALL create_fm_from_dbcsr(ri_rs%mat_Z_lP, dE_dZ%matrix_struct%context, Z_lP)
      IF (all_points) THEN
         ! 1. ζ_lP is overwritten by B_lP; change of D_ll'
         CALL solve_fit_on_all_grid_points(ri_rs, dE_dZ)
         CALL create_fm_from_dbcsr(ri_rs%mat_phi_mu_l, dE_dZ%matrix_struct%context, phi)
         CALL add_change_of_fit_matrix(phi, dE_dZ, Z_lP, ri_rs%tikhonov, dE_dphi)
         CALL cp_fm_release(phi)
         CALL cp_fm_release(Z_lP)
         CALL build_phi_on_sphere(ri_rs, ri_rs%eps_filter, ri_rs%grid_points, 1, 0.0_dp, grid_idx, &
                                  n_rows, phi_atom, ao_atoms, ao_col_start, &
                                  periodic_images=periodic, all_points=.TRUE.)
         ALLOCATE (dE_dphi_atom(n_rows, SIZE(phi_atom, 2)), SOURCE=0.0_dp)
      ELSE
         CALL cp_fm_to_array(Z_columns, 1, ri_rs%n_grid_points, first_P, last_P, Z_lP)
      END IF
      CALL cp_fm_to_array(B_columns, 1, ri_rs%n_grid_points, first_P, last_P, dE_dZ)

      ! integral tables, workspaces of the threads and locks of the AO columns for all atoms P
      CALL three_centre_context_create(context, ri_rs%ri_metric, ri_rs%basis_set_AO, &
                                       ri_rs%basis_set_AO, ri_rs%basis_set_RI, &
                                       ri_rs%atomic_kind_set, ri_rs%cell, n_atom, ri_rs%para_env, &
                                       ri_rs%particle_set, derivative_order=1)
      ALLOCATE (value_ws(0:omp_get_max_threads() - 1), derivative_ws(0:omp_get_max_threads() - 1), &
                lock_of_atom(n_atom))
!$OMP PARALLEL DO DEFAULT(NONE) SHARED(value_ws, derivative_ws, context) PRIVATE(i_thread)
      DO i_thread = 0, UBOUND(value_ws, 1)
         CALL three_centre_workspace_create(value_ws(i_thread), context)
         CALL three_centre_workspace_create(derivative_ws(i_thread), context, derivative_order=1)
      END DO
!$OMP END PARALLEL DO
      DO atom = 1, n_atom
         CALL omp_init_lock(lock_of_atom(atom))
      END DO

      ALLOCATE (dE_dphi_columns(n_atom))
      last = 0
      next_progress = 1
      t_start = m_walltime()
      DO i_my = 1, SIZE(my_atoms)
         atom = my_atoms(i_my)
         IF (.NOT. all_points) THEN
            ! the grid points and the atomic orbitals of the fit of this atom
            CALL build_phi_on_sphere(ri_rs, ri_rs%eps_filter, ri_rs%grid_points, atom, &
                                     ri_rs%ri_metric%cutoff_radius + &
                                     ri_rs%radius_ri_per_atom(atom), &
                                     grid_idx, n_rows, phi_atom, ao_atoms, ao_col_start, &
                                     periodic_images=periodic)
            ALLOCATE (dE_dphi_atom(n_rows, SIZE(phi_atom, 2)), SOURCE=0.0_dp)
         END IF
         ALLOCATE (B(n_rows, sizes_RI(atom)))
         first = last + 1
         last = last + sizes_RI(atom)
         B(:, :) = B_columns(grid_idx(1:n_rows), first:last)

         IF (.NOT. all_points) THEN
            ! 2. B_lP on the sphere of the atom and the change of D_ll'
            IF (ranks_per_fit > 1) THEN
               CALL solve_Z_lP_of_cluster(phi_atom, B, ri_rs%tikhonov, group, blacs_env_group)
            ELSE
               CALL solve_Z_lP_of_cluster(phi_atom, B, ri_rs%tikhonov)
            END IF
            CALL add_change_of_fit_matrix_of_sphere(phi_atom, B, &
                                                    Z_columns(grid_idx(1:n_rows), first:last), &
                                                    ri_rs%tikhonov, blacs_env_group, dE_dphi_atom)
         END IF

         ! 3. Change of d_lP; without AUTO_RI, U_Pp is not allocated and is an absent argument
         IF (auto_ri%enabled) CALL auto_ri_contraction_of_atom(auto_ri, atom, U_Pp)
         CALL forces_stress_from_three_centre_integrals(context, value_ws, derivative_ws, &
                                                        lock_of_atom, atom, phi_atom, ao_atoms, &
                                                        ao_col_start, B, rank_in_group, &
                                                        ranks_in_group, dE_dphi_atom, dE_dR, &
                                                        virial, U_Pp)
         DEALLOCATE (B)
         IF (.NOT. all_points) THEN
            CALL add_ao_columns_of_atoms(dE_dphi_atom, grid_idx, ao_atoms, ao_col_start, &
                                         ri_rs%n_grid_points, dE_dphi_columns)
            DEALLOCATE (dE_dphi_atom)
         END IF
         CALL write_ri_rs_progress(ri_rs%unit_nr, 'RI-RS forces, atoms (rank 0)', &
                                   INT(i_my, int_8), INT(SIZE(my_atoms), int_8), next_progress, &
                                   t_start)
      END DO
      DO atom = 1, n_atom
         CALL omp_destroy_lock(lock_of_atom(atom))
      END DO
      DO i_thread = 0, UBOUND(value_ws, 1)
         CALL three_centre_workspace_release(value_ws(i_thread))
         CALL three_centre_workspace_release(derivative_ws(i_thread))
      END DO
      CALL three_centre_context_release(context)
      CALL cp_blacs_env_release(blacs_env_group)
      CALL group%free()
      DEALLOCATE (group)

      IF (all_points) THEN
         ! all grid points and all atomic orbitals, summed over the atoms P of this rank
         DEALLOCATE (phi_atom)
         CALL ri_rs%para_env%sum(dE_dphi_atom)
         CALL cp_fm_set_submatrix(dE_dphi, dE_dphi_atom, alpha=1.0_dp, beta=1.0_dp)
         DEALLOCATE (dE_dphi_atom)
      ELSE
         ! sum over the ranks, one atom μ after the other
         DO atom = 1, n_atom
            ALLOCATE (columns(ri_rs%n_grid_points, ri_rs%sizes_AO(atom)), SOURCE=0.0_dp)
            IF (ASSOCIATED(dE_dphi_columns(atom)%array)) THEN
               columns(:, :) = dE_dphi_columns(atom)%array
               DEALLOCATE (dE_dphi_columns(atom)%array)
            END IF
            CALL ri_rs%para_env%sum(columns)
            CALL cp_fm_set_submatrix(dE_dphi, columns, start_col=first_AO(atom), &
                                     n_cols=SIZE(columns, 2), alpha=1.0_dp, beta=1.0_dp)
            DEALLOCATE (columns)
         END DO
      END IF

      CALL timestop(handle)

   END SUBROUTINE forces_stress_from_fit_coefficients_gamma

! **************************************************************************************************
!> \brief Adds a matrix with some grid points and atoms to the columns of these atoms with all grid
!>        points
!> \param matrix rows: grid points grid_idx, columns: atomic orbitals of the atoms ao_atoms
!> \param grid_idx grid point of every row
!> \param ao_atoms atoms of the columns
!> \param ao_col_start first column of every atom of ao_atoms
!> \param n_grid_points number of all grid points
!> \param columns columns of every atom of the cell, allocated here for the atoms ao_atoms
! **************************************************************************************************
   SUBROUTINE add_ao_columns_of_atoms(matrix, grid_idx, ao_atoms, ao_col_start, n_grid_points, &
                                      columns)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: matrix
      INTEGER, DIMENSION(:), INTENT(IN)                  :: grid_idx, ao_atoms, ao_col_start
      INTEGER, INTENT(IN)                                :: n_grid_points
      TYPE(cp_2d_r_p_type), DIMENSION(:), INTENT(INOUT)  :: columns

      INTEGER                                            :: atom, k, l, mu, n_ao

      DO k = 1, SIZE(ao_atoms)
         atom = ao_atoms(k)
         n_ao = ao_col_start(k + 1) - ao_col_start(k)
         IF (.NOT. ASSOCIATED(columns(atom)%array)) THEN
            ALLOCATE (columns(atom)%array(n_grid_points, n_ao), SOURCE=0.0_dp)
         END IF
         DO mu = 1, n_ao
            DO l = 1, SIZE(matrix, 1)
               columns(atom)%array(grid_idx(l), mu) = columns(atom)%array(grid_idx(l), mu) + &
                                                      matrix(l, ao_col_start(k) + mu - 1)
            END DO
         END DO
      END DO

   END SUBROUTINE add_ao_columns_of_atoms

! **************************************************************************************************
!> \brief B_lP of forces_stress_from_fit_coefficients_gamma on all grid points, with the Cholesky
!>        factor kept from the fit of Z_lP: Σ_l' D'_ll' B'_l'P = d_l ζ_lP and B_lP = d_l B'_lP with
!>        D'_ll' = d_l D_ll' d_l' + λ δ_ll'
!> \param ri_rs Cholesky factor of D'_ll', d_l and ranks
!> \param matrix ζ_lP, overwritten by B_lP
! **************************************************************************************************
   SUBROUTINE solve_fit_on_all_grid_points(ri_rs, matrix)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(cp_fm_type), INTENT(IN)                       :: matrix

      CHARACTER(LEN=*), PARAMETER :: routineN = 'solve_fit_on_all_grid_points'

      INTEGER                                            :: handle, info
      TYPE(cp_fm_type)                                   :: B

      CALL timeset(routineN, handle)

      CALL create_ri_rs_fit_rhs(ri_rs%fit_matrix_cholesky, matrix%matrix_struct%ncol_global, B)
      CALL cp_fm_copy_general(matrix, B, ri_rs%para_env)
      CALL cp_fm_row_scale(B, ri_rs%fit_matrix_scaling)
      CALL cp_fm_cholesky_solve(ri_rs%fit_matrix_cholesky, B, info_out=info)
      CPASSERT(info == 0)
      CALL cp_fm_row_scale(B, ri_rs%fit_matrix_scaling)
      CALL cp_fm_copy_general(B, matrix, ri_rs%para_env)
      CALL cp_fm_release(B)

      CALL timestop(handle)

   END SUBROUTINE solve_fit_on_all_grid_points

! **************************************************************************************************
!> \brief Change of the fit matrix D_ll' with ϕ_μ(r_l),
!>
!>          Ξ_lμ -= 2 Σ_l' Σ_P (B_lP Z_l'P + Z_lP B_l'P) (1 + λ δ_ll') Σ_ν ϕ_ν(r_l) ϕ_ν(r_l') ϕ_μ(r_l'),
!>
!>        without λ where D_ll < jacobi_floor.
!> \param phi ϕ_μ(r_l)
!> \param B B_lP
!> \param Z_lP Z_lP
!> \param tikhonov λ
!> \param dE_dphi Ξ_lμ
! **************************************************************************************************
   SUBROUTINE add_change_of_fit_matrix(phi, B, Z_lP, tikhonov, dE_dphi)
      TYPE(cp_fm_type), INTENT(IN)                       :: phi, B, Z_lP
      REAL(KIND=dp), INTENT(IN)                          :: tikhonov
      TYPE(cp_fm_type), INTENT(IN)                       :: dE_dphi

      INTEGER                                            :: i_row, l, n_l, ncol_phi, ncol_RI, &
                                                            nrow_local, nrow_local_RI
      INTEGER, DIMENSION(:), POINTER                     :: row_indices, row_indices_RI
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: BZ_ll, phi_phi_ll

      CALL add_elementwise_product_times_matrix(-2.0_dp, B, Z_lP, phi, dE_dphi, C=phi, &
                                                symmetrize=.TRUE.)

      ! the term with λ: Σ_P B_lP Z_lP and Σ_ν ϕ_ν(r_l)²
      CALL cp_fm_get_info(phi, nrow_global=n_l, nrow_local=nrow_local, ncol_local=ncol_phi, &
                          row_indices=row_indices)
      CALL cp_fm_get_info(B, nrow_local=nrow_local_RI, ncol_local=ncol_RI, row_indices=row_indices_RI)
      ALLOCATE (BZ_ll(n_l), phi_phi_ll(n_l), SOURCE=0.0_dp)
      DO i_row = 1, nrow_local_RI
         BZ_ll(row_indices_RI(i_row)) = SUM(B%local_data(i_row, 1:ncol_RI)* &
                                            Z_lP%local_data(i_row, 1:ncol_RI))
      END DO
      DO i_row = 1, nrow_local
         phi_phi_ll(row_indices(i_row)) = SUM(phi%local_data(i_row, 1:ncol_phi)**2)
      END DO
      CALL phi%matrix_struct%para_env%sum(BZ_ll)
      CALL phi%matrix_struct%para_env%sum(phi_phi_ll)
      DO i_row = 1, nrow_local
         l = row_indices(i_row)
         ! λ max(D_ll, jacobi_floor) does not change with ϕ_μ(r_l) below the floor
         IF (phi_phi_ll(l) <= SQRT(jacobi_floor)) CYCLE
         dE_dphi%local_data(i_row, 1:ncol_phi) = dE_dphi%local_data(i_row, 1:ncol_phi) - &
                                                 4.0_dp*tikhonov*BZ_ll(l)*phi_phi_ll(l)* &
                                                 phi%local_data(i_row, 1:ncol_phi)
      END DO

   END SUBROUTINE add_change_of_fit_matrix

! **************************************************************************************************
!> \brief add_change_of_fit_matrix for the sphere of one atom, shared by a group of ranks
!> \param phi ϕ_μ(r_l) on the sphere, as B and Z_lP complete on every rank of the group
!> \param B B_lP
!> \param Z_lP Z_lP
!> \param tikhonov λ
!> \param blacs_env process grid of the group
!> \param dE_dphi Ξ_lμ, the part of this rank is added
! **************************************************************************************************
   SUBROUTINE add_change_of_fit_matrix_of_sphere(phi, B, Z_lP, tikhonov, blacs_env, dE_dphi)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: phi, B, Z_lP
      REAL(KIND=dp), INTENT(IN)                          :: tikhonov
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: dE_dphi

      INTEGER                                            :: i_col, ncol_local, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      TYPE(cp_fm_struct_type), POINTER                   :: ao_struct
      TYPE(cp_fm_type)                                   :: fm_B, fm_dE_dphi, fm_phi, fm_Z

      NULLIFY (ao_struct)
      CALL cp_fm_struct_create(ao_struct, context=blacs_env, nrow_global=SIZE(phi, 1), &
                               ncol_global=SIZE(phi, 2))
      CALL cp_fm_create(fm_phi, ao_struct)
      CALL cp_fm_create(fm_dE_dphi, ao_struct, set_zero=.TRUE.)
      CALL cp_fm_create(fm_B, ao_struct, ncol=SIZE(B, 2))
      CALL cp_fm_create(fm_Z, ao_struct, ncol=SIZE(B, 2))
      CALL cp_fm_struct_release(ao_struct)
      CALL cp_fm_set_submatrix(fm_phi, phi)
      CALL cp_fm_set_submatrix(fm_B, B)
      CALL cp_fm_set_submatrix(fm_Z, Z_lP)
      CALL add_change_of_fit_matrix(fm_phi, fm_B, fm_Z, tikhonov, fm_dE_dphi)
      CALL cp_fm_get_info(fm_dE_dphi, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
      DO i_col = 1, ncol_local
         dE_dphi(row_indices(1:nrow_local), col_indices(i_col)) = &
            dE_dphi(row_indices(1:nrow_local), col_indices(i_col)) + &
            fm_dE_dphi%local_data(1:nrow_local, i_col)
      END DO
      CALL cp_fm_release(fm_phi)
      CALL cp_fm_release(fm_dE_dphi)
      CALL cp_fm_release(fm_B)
      CALL cp_fm_release(fm_Z)

   END SUBROUTINE add_change_of_fit_matrix_of_sphere

! **************************************************************************************************
!> \brief Change of d_lP of one atom,
!>
!>          Σ_lP B_lP dd_lP = Σ_μν Σ_P [Σ_l B_lP ϕ_μ(r_l) ϕ_ν(r_l)] d(μν|m|P)
!>                            + 2 Σ_lμ dϕ_μ(r_l) Σ_ν ϕ_ν(r_l) Σ_P (μν|m|P) B_lP
!>
!>        with (μν|m|P) = Σ_TT' (μ T, ν T'|m|P)
!> \param context set-up of the three-centre integrals
!> \param value_ws workspaces of the threads for the integrals
!> \param derivative_ws workspaces of the threads for their derivatives
!> \param lock_of_atom locks of the columns of dE_dphi of every atom of the cell
!> \param atom_P the atom of the P
!> \param phi ϕ_μ(r_l) of the grid points and of the atomic orbitals of the fit of atom_P
!> \param ao_atoms atoms of the atomic orbitals
!> \param ao_col_start first column of every atom of ao_atoms in phi
!> \param B B_lp of the RI basis functions p of the fit
!> \param rank_in_group this rank computes the pairs of the atoms with MOD(A - 1, ranks_in_group) =
!>        rank_in_group
!> \param ranks_in_group number of ranks that share atom_P
!> \param dE_dphi Ξ_lμ of the grid points and atomic orbitals of the fit, the second term is added
!> \param dE_dR dE/dR_A
!> \param virial -dE/dε_ij
!> \param U_Pp AUTO_RI contraction, the functions p in the RI basis functions P of the integrals;
!>        without AUTO_RI the functions p are the functions P
! **************************************************************************************************
   SUBROUTINE forces_stress_from_three_centre_integrals(context, value_ws, derivative_ws, &
                                                        lock_of_atom, atom_P, phi, ao_atoms, &
                                                        ao_col_start, B, rank_in_group, &
                                                        ranks_in_group, dE_dphi, dE_dR, virial, &
                                                        U_Pp)
      TYPE(three_centre_context_type), INTENT(IN)        :: context
      TYPE(three_centre_workspace_type), DIMENSION(0:), &
         INTENT(INOUT)                                   :: value_ws, derivative_ws
      INTEGER(KIND=omp_lock_kind), DIMENSION(:), &
         INTENT(INOUT)                                   :: lock_of_atom
      INTEGER, INTENT(IN)                                :: atom_P
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: phi
      INTEGER, DIMENSION(:), INTENT(IN)                  :: ao_atoms, ao_col_start
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         INTENT(IN)                                      :: B
      INTEGER, INTENT(IN)                                :: rank_in_group, ranks_in_group
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: dE_dphi
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         INTENT(IN), OPTIONAL                            :: U_Pp

      CHARACTER(LEN=*), PARAMETER :: routineN = 'forces_stress_from_three_centre_integrals'

      INTEGER :: atom_j, atom_k, chunk, first, first_j, first_k, handle, i, i_thread, j, k, l, &
         max_ao, max_pair, mu, n, n_ao_atoms, n_j, n_jk, n_k, n_kept, n_l, n_p, n_RI, nu
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: rows
      LOGICAL                                            :: contracted, in_range
      REAL(KIND=dp)                                      :: largest_integral2, pair_factor
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: scale2
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), TARGET   :: density_buffer, density_p_buffer, &
                                                            integral_buffer, integral_p_buffer
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: B_chunk, BI, dE_dphi_j, dE_dphi_k, &
                                                            norm2_of_atom, phi_j, phi_k, phi_phi
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         POINTER                                         :: density_p, integrals_p
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :, :), &
         POINTER                                         :: density, integrals

      CALL timeset(routineN, handle)

      n_l = SIZE(phi, 1)
      n_p = SIZE(B, 2)
      contracted = PRESENT(U_Pp)
      n_RI = n_p
      IF (contracted) n_RI = SIZE(U_Pp, 1)
      n_ao_atoms = SIZE(ao_atoms)
      max_ao = MAXVAL(ao_col_start(2:n_ao_atoms + 1) - ao_col_start(1:n_ao_atoms))
      max_pair = max_ao**2
      chunk = MIN(grid_points_per_chunk, MAX(1, n_l))
      CALL ao_norms_on_grid_points(phi, ao_col_start, norm2_of_atom, scale2)

!$OMP PARALLEL DEFAULT(NONE) REDUCTION(+:dE_dR, virial) &
!$OMP    SHARED(context, value_ws, derivative_ws, lock_of_atom, atom_P, phi, ao_atoms, ao_col_start, &
!$OMP           B, U_Pp, contracted, n_l, n_RI, n_p, max_ao, max_pair, chunk, dE_dphi, &
!$OMP           norm2_of_atom, scale2, n_ao_atoms, rank_in_group, ranks_in_group) &
!$OMP    PRIVATE(i, i_thread, j, k, l, mu, nu, n, first, atom_j, atom_k, first_j, first_k, &
!$OMP            n_j, n_k, n_jk, n_kept, rows, in_range, largest_integral2, pair_factor, &
!$OMP            B_chunk, BI, dE_dphi_j, dE_dphi_k, density_p, integrals_p, phi_j, phi_k, phi_phi, &
!$OMP            density, integrals, density_buffer, density_p_buffer, integral_buffer, &
!$OMP            integral_p_buffer)
      i_thread = omp_get_thread_num()
      ALLOCATE (rows(n_l), B_chunk(n_p, chunk), phi_j(max_ao, chunk), phi_k(max_ao, chunk), &
                phi_phi(max_pair, chunk), BI(max_pair, chunk), dE_dphi_j(max_ao, n_l), &
                dE_dphi_k(max_ao, n_l), integral_buffer(max_pair*n_RI), &
                density_buffer(max_pair*n_RI))
      IF (contracted) ALLOCATE (integral_p_buffer(max_pair*n_p), density_p_buffer(max_pair*n_p))
      ! (μν|P) = (νμ|P): the pairs of atoms j <= k, twice for j < k
!$OMP DO COLLAPSE(2) SCHEDULE(DYNAMIC)
      DO j = 1, n_ao_atoms
         DO k = 1, n_ao_atoms
            IF (k < j .OR. MOD(ao_atoms(j) - 1, ranks_in_group) /= rank_in_group) CYCLE
            ! no grid point with ϕ_μ(r_l) of both atoms
            IF (ALL(norm2_of_atom(:, j)*norm2_of_atom(:, k) <= 0.0_dp)) CYCLE

            atom_j = ao_atoms(j)
            atom_k = ao_atoms(k)
            first_j = ao_col_start(j) - 1
            first_k = ao_col_start(k) - 1
            n_j = ao_col_start(j + 1) - ao_col_start(j)
            n_k = ao_col_start(k + 1) - ao_col_start(k)
            n_jk = n_j*n_k
            pair_factor = MERGE(1.0_dp, 2.0_dp, j == k)

            ! (μν|m|p) = Σ_P (μν|m|P) U_Pp
            integrals(1:n_j, 1:n_k, 1:n_RI) => integral_buffer
            density(1:n_j, 1:n_k, 1:n_RI) => density_buffer
            integrals(:, :, :) = 0.0_dp
            CALL three_centre_integrals_of_atom_triple_images(integrals, context, value_ws(i_thread), &
                                                              atom_j, atom_k, atom_P, in_range)
            IF (.NOT. in_range) CYCLE
            IF (contracted) THEN
               integrals_p(1:n_jk, 1:n_p) => integral_p_buffer
               density_p(1:n_jk, 1:n_p) => density_p_buffer
               CALL dgemm("N", "N", n_jk, n_p, n_RI, 1.0_dp, integrals, n_jk, U_Pp, n_RI, 0.0_dp, &
                          integrals_p, n_jk)
            ELSE
               integrals_p(1:n_jk, 1:n_p) => integral_buffer
               density_p(1:n_jk, 1:n_p) => density_buffer
            END IF

            ! the grid points l that compute_d_lp keeps for this pair of atoms
            largest_integral2 = 0.0_dp
            DO i = 1, n_p
               largest_integral2 = MAX(largest_integral2, pair_factor**2*SUM(integrals_p(:, i)**2))
            END DO
            CALL grid_points_of_atom_pair(largest_integral2, norm2_of_atom(:, j), norm2_of_atom(:, k), &
                                          scale2, rows, n_kept)
            IF (n_kept == 0) CYCLE

            ! N_μνp = Σ_l B_lp ϕ_μ(r_l) ϕ_ν(r_l) and Σ_ν ϕ_ν(r_l) Σ_p (μν|m|p) B_lp
            density_p(:, :) = 0.0_dp
            DO first = 1, n_kept, chunk
               n = MIN(chunk, n_kept - first + 1)
               DO mu = 1, n_j
                  phi_j(mu, 1:n) = phi(rows(first:first + n - 1), first_j + mu)
               END DO
               DO nu = 1, n_k
                  phi_k(nu, 1:n) = phi(rows(first:first + n - 1), first_k + nu)
               END DO
               DO i = 1, n_p
                  B_chunk(i, 1:n) = B(rows(first:first + n - 1), i)
               END DO
               DO l = 1, n
                  DO nu = 1, n_k
                     phi_phi((nu - 1)*n_j + 1:nu*n_j, l) = phi_j(1:n_j, l)*phi_k(nu, l)
                  END DO
               END DO
               CALL dgemm("N", "T", n_jk, n_p, n, pair_factor, phi_phi, max_pair, B_chunk, n_p, &
                          1.0_dp, density_p, n_jk)
               CALL dgemm("N", "N", n_jk, n, n_p, pair_factor, integrals_p, n_jk, B_chunk, n_p, &
                          0.0_dp, BI, max_pair)
               DO l = 1, n
                  dE_dphi_j(1:n_j, first + l - 1) = 0.0_dp
                  DO nu = 1, n_k
                     i = (nu - 1)*n_j
                     dE_dphi_j(1:n_j, first + l - 1) = dE_dphi_j(1:n_j, first + l - 1) + &
                                                       BI(i + 1:i + n_j, l)*phi_k(nu, l)
                     dE_dphi_k(nu, first + l - 1) = DOT_PRODUCT(BI(i + 1:i + n_j, l), phi_j(1:n_j, l))
                  END DO
               END DO
            END DO
            CALL omp_set_lock(lock_of_atom(atom_j))
            DO mu = 1, n_j
               dE_dphi(rows(1:n_kept), first_j + mu) = dE_dphi(rows(1:n_kept), first_j + mu) + &
                                                       dE_dphi_j(mu, 1:n_kept)
            END DO
            CALL omp_unset_lock(lock_of_atom(atom_j))
            CALL omp_set_lock(lock_of_atom(atom_k))
            DO nu = 1, n_k
               dE_dphi(rows(1:n_kept), first_k + nu) = dE_dphi(rows(1:n_kept), first_k + nu) + &
                                                       dE_dphi_k(nu, 1:n_kept)
            END DO
            CALL omp_unset_lock(lock_of_atom(atom_k))

            ! N_μνP = Σ_p N_μνp U_Pp
            IF (contracted) THEN
               CALL dgemm("N", "T", n_jk, n_RI, n_p, 1.0_dp, density_p, n_jk, U_Pp, n_RI, 0.0_dp, &
                          density, n_jk)
            END IF
            CALL add_three_centre_derivatives_times_density(density, context, derivative_ws(i_thread), &
                                                            value_ws(i_thread), atom_j, atom_k, &
                                                            atom_P, dE_dR, virial)
         END DO
      END DO
!$OMP END DO
      DEALLOCATE (rows, B_chunk, phi_j, phi_k, phi_phi, BI, dE_dphi_j, dE_dphi_k, integral_buffer, &
                  density_buffer)
      IF (contracted) DEALLOCATE (integral_p_buffer, density_p_buffer)
!$OMP END PARALLEL

      CALL timestop(handle)

   END SUBROUTINE forces_stress_from_three_centre_integrals

! **************************************************************************************************
!> \brief Forces and stress from the atomic orbitals on the grid,
!>
!>          dE/dR_A += Σ_lμ Σ_T Ξ_lμ ∇ϕ_μ(r_l - R_μ - T) (δ_{A,A_l} - δ_{A,A_μ})
!>
!>        with the atom A_l of the grid point l and the atom A_μ of the atomic orbital μ
!> \param ri_rs grid, atoms, cell and basis sets
!> \param dE_dphi Ξ_lμ, released here
!> \param dE_dR dE/dR_A, the part of this rank is added
!> \param virial -dE/dε_ij, the part of this rank is added
! **************************************************************************************************
   SUBROUTINE forces_stress_from_ao_values_gamma(ri_rs, dE_dphi, dE_dR, virial)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(cp_fm_type), INTENT(INOUT)                    :: dE_dphi
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'forces_stress_from_ao_values_gamma'

      INTEGER                                            :: atom, atom_l, first, first_l, handle, &
                                                            ix, iy, iz, l, last_l, mu, n_ao, n_near
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: near
      INTEGER, DIMENSION(3)                              :: hi, lo, n_hi, n_lo
      REAL(KIND=dp)                                      :: r_atom(3), radius, term(3)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: dE_dphi_rows, phi, points
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: dphi

      CALL timeset(routineN, handle)

      ! all columns of the grid points l of this rank
      CALL rows_of_rank(ri_rs%n_grid_points, ri_rs%para_env%mepos, ri_rs%para_env%num_pe, first_l, last_l)
      CALL cp_fm_to_array(dE_dphi_rows, first_l, last_l, 1, SUM(ri_rs%sizes_AO), dE_dphi)
      ALLOCATE (near(last_l - first_l + 1))
      first = 0
      DO atom = 1, ri_rs%n_atom
         n_ao = ri_rs%sizes_AO(atom)
         IF (n_ao == 0) CYCLE
         radius = ri_rs_ao_radius(ri_rs, atom)
         ! lattice vectors T of this atom that reach a grid point
         n_lo(:) = 0
         n_hi(:) = 0
         DO l = first_l, last_l
            CALL lattice_images_in_range(ri_rs%cell, ri_rs%particle_set(atom)%r - &
                                         ri_rs%grid_points(:, l), radius, lo, hi)
            n_lo(:) = MIN(n_lo, lo)
            n_hi(:) = MAX(n_hi, hi)
         END DO
         DO ix = n_lo(1), n_hi(1)
         DO iy = n_lo(2), n_hi(2)
         DO iz = n_lo(3), n_hi(3)
            r_atom(:) = ri_rs%particle_set(atom)%r + MATMUL(ri_rs%cell%hmat, REAL([ix, iy, iz], dp))
            n_near = 0
            DO l = first_l, last_l
               IF (NORM2(ri_rs%grid_points(:, l) - r_atom) > radius) CYCLE
               n_near = n_near + 1
               near(n_near) = l
            END DO
            IF (n_near == 0) CYCLE
            ALLOCATE (phi(n_near, n_ao), dphi(3, n_near, n_ao), points(3, n_near))
            phi(:, :) = 0.0_dp
            dphi(:, :, :) = 0.0_dp
            points(:, :) = ri_rs%grid_points(:, near(1:n_near))
            CALL evaluate_ao_basis_on_grid(phi, points, ri_rs%basis_set_AO( &
                                           ri_rs%particle_set(atom)%atomic_kind%kind_number)%gto_basis_set, &
                                           r_atom, ri_rs%cell, dphi=dphi, minimum_image=.FALSE.)
            DO l = 1, n_near
               term(:) = 0.0_dp
               DO mu = 1, n_ao
                  term(:) = term + dE_dphi_rows(near(l) - first_l + 1, first + mu)*dphi(:, l, mu)
               END DO
               atom_l = ri_rs%grid_point_atom(near(l))
               dE_dR(:, atom_l) = dE_dR(:, atom_l) + term
               dE_dR(:, atom) = dE_dR(:, atom) - term
               CALL virial_pair_force(virial, -1.0_dp, term, &
                                      points(:, l) - ri_rs%grid_point_offset(:, near(l)) - r_atom)
            END DO
            DEALLOCATE (phi, dphi, points)
         END DO
         END DO
         END DO
         first = first + n_ao
      END DO

      CALL timestop(handle)

   END SUBROUTINE forces_stress_from_ao_values_gamma

END MODULE ri_rs_gamma_forces_stress
