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
!>        A, B atoms; T lattice vectors. Every rank holds complete rows l of the matrices with a
!>        grid index.
!> \par History
!>      12.2026 created
! **************************************************************************************************
MODULE ri_rs_gamma_forces_stress
   USE auto_ri_types,                   ONLY: auto_ri_contraction_of_atom,&
                                              auto_ri_type
   USE basis_set_types,                 ONLY: gto_basis_set_type
   USE cell_types,                      ONLY: pbc
   USE coulomb_integral_interface,      ONLY: coulomb_integral_cleanup,&
                                              coulomb_integral_context_type,&
                                              coulomb_integral_init
   USE cp_array_utils,                  ONLY: cp_2d_r_p_type
   USE cp_blacs_env,                    ONLY: cp_blacs_env_create,&
                                              cp_blacs_env_release,&
                                              cp_blacs_env_type
   USE cp_fm_cholesky,                  ONLY: cp_fm_cholesky_solve
   USE cp_fm_types,                     ONLY: cp_fm_get_submatrix,&
                                              cp_fm_release,&
                                              cp_fm_set_submatrix,&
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
   USE r12_fundamentals,                ONLY: r12_fundamentals_init
   USE ri_rs_ao_on_grid,                ONLY: evaluate_ao_basis_on_grid,&
                                              lattice_images_in_range
   USE ri_rs_grid_optimization,         ONLY: create_ri_rs_fit_rhs,&
                                              jacobi_floor,&
                                              scale_rows_by_diag,&
                                              solve_Z_lP_of_cluster
   USE ri_rs_kp_compute_d_lP_numeric,   ONLY: write_ri_rs_progress
   USE ri_rs_memory_budget,             ONLY: real_bytes
   USE ri_rs_setup,                     ONLY: assign_global_fit_atoms,&
                                              build_phi_on_sphere,&
                                              d_lp_row_threshold,&
                                              ranks_of_largest_fit,&
                                              ri_sizes_of_atoms
   USE ri_rs_three_centre_integrals,    ONLY: add_three_centre_derivatives_times_density,&
                                              three_centre_context_create,&
                                              three_centre_context_release,&
                                              three_centre_integrals_of_atom_triple_images,&
                                              three_centre_workspace_create,&
                                              three_centre_workspace_release
   USE ri_rs_two_centre_derivatives,    ONLY: two_centre_derivative_of_atom_pair
   USE ri_rs_types,                     ONLY: ri_rs_ao_radius,&
                                              ri_rs_env,&
                                              three_centre_context_type,&
                                              three_centre_workspace_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_gamma_forces_stress'

   ! Grid points l of one matrix product with the three-centre integrals of a pair of atoms
   INTEGER, PARAMETER, PRIVATE :: grid_points_per_chunk = 1024
   ! Largest number of elements (l, l') of a matrix with two grid indices, 160 MB, and the smallest
   ! number of columns l' for efficient matrix products
   REAL(KIND=dp), PARAMETER, PRIVATE :: grid_matrix_elements = 2.0E7_dp
   INTEGER, PARAMETER, PRIVATE :: min_grid_columns = 64

   PUBLIC :: exchange_energy_derivatives_on_grid, forces_stress_from_ao_values_gamma, &
             forces_stress_from_fit_coefficients_gamma, forces_stress_from_two_centre_integrals

CONTAINS

! **************************************************************************************************
!> \brief Number of columns l' of the matrices (l, l') that are computed at once
!> \param n_l number of rows l
!> \return number of columns
! **************************************************************************************************
   PURE FUNCTION grid_columns_per_batch(n_l) RESULT(n_columns)
      INTEGER, INTENT(IN)                                :: n_l
      INTEGER                                            :: n_columns

      n_columns = MAX(min_grid_columns, INT(grid_matrix_elements/REAL(MAX(n_l, 1), dp)))

   END FUNCTION grid_columns_per_batch

! **************************************************************************************************
!> \brief Derivatives of the exchange energy
!>
!>          E = -(α s/2) Σ_σ Σ_ll' [D^σ_ll' D^σ_ll' + 2 D^σ_ll' D'^σ_ll'] W_ll'
!>
!>          D^σ_ll' = Σ_μν ϕ_μ(r_l) P^σ_μν ϕ_ν(r_l'),   W_ll' = Σ_PQ Z̃_lP V_PQ Z̃_l'Q
!>
!>        with the density matrix P^σ_μν and Z̃_lP = Σ_Q Z_lQ M⁺_QP; D'^σ_ll' contains the response
!>        density matrix P'^σ_μν instead. With F_ll' = ∂E/∂W_ll',
!>
!>          ∂E/∂ϕ_μ(r_l) = -2 α s Σ_σ Σ_l'ν W_ll' {[D^σ_ll' + D'^σ_ll'] P^σ_μν + D^σ_ll' P'^σ_μν} ϕ_ν(r_l')
!>          ∂E/∂Z̃_lP = 2 Σ_Q [Σ_l' F_ll' Z̃_l'Q] V_QP
!>
!>        W_ll', D_ll' and F_ll' are computed for batches of grid points l' of one rank.
!> \param para_env ranks that share the grid points
!> \param phi ϕ_μ(r_l) of the grid points of this rank, as (l, μ)
!> \param Z_M_inverse Z̃_lP
!> \param Z_M_inverse_V Σ_Q Z̃_lQ V_QP
!> \param P P^σ_μν, as (μ, ν, σ), symmetric
!> \param alpha_s α s with the fraction α of the exchange and s = 1/2 (one spin) or 1 (two spins)
!> \param response_only without the first term of E
!> \param dE_dphi ∂E/∂ϕ_μ(r_l) is added
!> \param FZ Σ_l' F_ll' Z̃_l'P for ∂E/∂Z̃_lP and ∂E/∂V_PQ = Σ_l Z̃_lP Σ_l' F_ll' Z̃_l'Q
!> \param P_response P'^σ_μν, symmetric
! **************************************************************************************************
   SUBROUTINE exchange_energy_derivatives_on_grid(para_env, phi, Z_M_inverse, Z_M_inverse_V, P, &
                                                  alpha_s, response_only, dE_dphi, FZ, P_response)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         INTENT(IN)                                      :: phi, Z_M_inverse, Z_M_inverse_V
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :, :), &
         INTENT(IN)                                      :: P
      REAL(KIND=dp), INTENT(IN)                          :: alpha_s
      LOGICAL, INTENT(IN)                                :: response_only
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         INTENT(INOUT)                                   :: dE_dphi
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         INTENT(OUT)                                     :: FZ
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :, :), &
         INTENT(IN), OPTIONAL                            :: P_response

      CHARACTER(LEN=*), PARAMETER :: routineN = 'exchange_energy_derivatives_on_grid'

      INTEGER                                            :: batch_size, first, handle, ispin, l_2, &
                                                            last, ld, n, n_ao, n_l, n_RI, nspins, &
                                                            rank
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: n_rows
      REAL(KIND=dp)                                      :: energy_term
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: D, D_response, F, W, Z_batch
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: phi_P, phi_P_batch, phi_P_response, &
                                                            phi_P_response_batch

      CALL timeset(routineN, handle)

      CPASSERT(PRESENT(P_response) .OR. .NOT. response_only)
      n_l = SIZE(phi, 1)
      ld = MAX(1, n_l)
      n_ao = SIZE(phi, 2)
      n_RI = SIZE(Z_M_inverse, 2)
      nspins = SIZE(P, 3)
      energy_term = MERGE(0.0_dp, 1.0_dp, response_only)
      ALLOCATE (n_rows(0:para_env%num_pe - 1))
      CALL para_env%allgather(n_l, n_rows)
      batch_size = grid_columns_per_batch(MAXVAL(n_rows))

      ! Σ_μ ϕ_μ(r_l) P^σ_μν and Σ_μ ϕ_μ(r_l) P'^σ_μν
      ALLOCATE (phi_P(n_l, n_ao, nspins))
      IF (PRESENT(P_response)) ALLOCATE (phi_P_response(n_l, n_ao, nspins))
      DO ispin = 1, nspins
         CALL dgemm("N", "N", n_l, n_ao, n_ao, 1.0_dp, phi, ld, P(:, :, ispin), n_ao, 0.0_dp, &
                    phi_P(:, :, ispin), ld)
         IF (.NOT. PRESENT(P_response)) CYCLE
         CALL dgemm("N", "N", n_l, n_ao, n_ao, 1.0_dp, phi, ld, P_response(:, :, ispin), n_ao, &
                    0.0_dp, phi_P_response(:, :, ispin), ld)
      END DO

      FZ(:, :) = 0.0_dp
      DO rank = 0, para_env%num_pe - 1
         DO first = 1, n_rows(rank), batch_size
            ! the grid points l' = first, ..., last of the rank
            last = MIN(first + batch_size - 1, n_rows(rank))
            n = last - first + 1
            ALLOCATE (Z_batch(n, n_RI), phi_P_batch(n, n_ao, nspins))
            IF (rank == para_env%mepos) THEN
               Z_batch(:, :) = Z_M_inverse(first:last, :)
               phi_P_batch(:, :, :) = phi_P(first:last, :, :)
            END IF
            CALL para_env%bcast(Z_batch, rank)
            CALL para_env%bcast(phi_P_batch, rank)
            IF (PRESENT(P_response)) THEN
               ALLOCATE (phi_P_response_batch(n, n_ao, nspins), D_response(n_l, n))
               IF (rank == para_env%mepos) THEN
                  phi_P_response_batch(:, :, :) = phi_P_response(first:last, :, :)
               END IF
               CALL para_env%bcast(phi_P_response_batch, rank)
            END IF

            ALLOCATE (W(n_l, n), D(n_l, n), F(n_l, n))
            CALL dgemm("N", "T", n_l, n, n_RI, 1.0_dp, Z_M_inverse_V, ld, Z_batch, n, 0.0_dp, W, ld)
            F(:, :) = 0.0_dp
            DO ispin = 1, nspins
               CALL dgemm("N", "T", n_l, n, n_ao, 1.0_dp, phi, ld, phi_P_batch(:, :, ispin), n, &
                          0.0_dp, D, ld)
               IF (PRESENT(P_response)) THEN
                  CALL dgemm("N", "T", n_l, n, n_ao, 1.0_dp, phi, ld, &
                             phi_P_response_batch(:, :, ispin), n, 0.0_dp, D_response, ld)
!$OMP PARALLEL DO DEFAULT(NONE) SHARED(n, F, alpha_s, energy_term, D, D_response, W) PRIVATE(l_2)
                  DO l_2 = 1, n
                     F(:, l_2) = F(:, l_2) - 0.5_dp*alpha_s*D(:, l_2)* &
                                 (energy_term*D(:, l_2) + 2.0_dp*D_response(:, l_2))
                     D_response(:, l_2) = (energy_term*D(:, l_2) + D_response(:, l_2))*W(:, l_2)
                     D(:, l_2) = D(:, l_2)*W(:, l_2)
                  END DO
!$OMP END PARALLEL DO
                  CALL dgemm("N", "N", n_l, n_ao, n, -2.0_dp*alpha_s, D_response, ld, &
                             phi_P_batch(:, :, ispin), n, 1.0_dp, dE_dphi, ld)
                  CALL dgemm("N", "N", n_l, n_ao, n, -2.0_dp*alpha_s, D, ld, &
                             phi_P_response_batch(:, :, ispin), n, 1.0_dp, dE_dphi, ld)
               ELSE
!$OMP PARALLEL DO DEFAULT(NONE) SHARED(n, F, alpha_s, D, W) PRIVATE(l_2)
                  DO l_2 = 1, n
                     F(:, l_2) = F(:, l_2) - 0.5_dp*alpha_s*D(:, l_2)**2
                     D(:, l_2) = D(:, l_2)*W(:, l_2)
                  END DO
!$OMP END PARALLEL DO
                  CALL dgemm("N", "N", n_l, n_ao, n, -2.0_dp*alpha_s, D, ld, &
                             phi_P_batch(:, :, ispin), n, 1.0_dp, dE_dphi, ld)
               END IF
            END DO
            CALL dgemm("N", "N", n_l, n_RI, n, 1.0_dp, F, ld, Z_batch, n, 1.0_dp, FZ, ld)
            DEALLOCATE (W, D, F, Z_batch, phi_P_batch)
            IF (PRESENT(P_response)) DEALLOCATE (phi_P_response_batch, D_response)
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE exchange_energy_derivatives_on_grid

! **************************************************************************************************
!> \brief Forces and stress from two-centre integrals of the RI basis functions,
!>
!>          dE/dR_A += c Σ_PQ G_PQ dI_PQ/dR_A,   I_PQ = Σ_T (P|v|Q T)
!>
!>        with AUTO_RI: G_PQ = Σ_pq U_Pp G_pq U_Qq
!> \param ri_rs cell, atoms, RI basis (reference functions of AUTO_RI) and ranks
!> \param auto_ri AUTO_RI contraction
!> \param v_operator interaction v
!> \param prefactor c
!> \param G G_PQ, symmetric and complete on every rank
!> \param dE_dR dE/dR_A, the part of this rank is added
!> \param virial -dE/dε_ij, the part of this rank is added
! **************************************************************************************************
   SUBROUTINE forces_stress_from_two_centre_integrals(ri_rs, auto_ri, v_operator, prefactor, G, &
                                                      dE_dR, virial)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      TYPE(coulomb_operator_type), INTENT(IN)            :: v_operator
      REAL(KIND=dp), INTENT(IN)                          :: prefactor
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: G
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'forces_stress_from_two_centre_integrals'

      INTEGER                                            :: a, b, handle, i, i_pair, ix, iy, iz, &
                                                            l_max, n_atom, n_RI_atoms
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: first_RI, sizes_RI
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: pairs
      INTEGER, DIMENSION(3)                              :: n_hi, n_lo
      REAL(KIND=dp)                                      :: dr_ab, ra(3), radius, rb(3), &
                                                            rb_image(3), term(3)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: G_ab, G_block, U_a, U_b
      TYPE(coulomb_integral_context_type)                :: context
      TYPE(gto_basis_set_type), POINTER                  :: basis_a, basis_b

      CALL timeset(routineN, handle)

      n_atom = ri_rs%n_atom
      CALL ri_sizes_of_atoms(ri_rs, auto_ri, sizes_RI)
      ALLOCATE (first_RI(n_atom))
      first_RI(:) = [(SUM(sizes_RI(1:a - 1)) + 1, a=1, n_atom)]
      l_max = 0
      DO a = 1, n_atom
         basis_a => ri_rs%basis_set_RI(ri_rs%particle_set(a)%atomic_kind%kind_number)%gto_basis_set
         l_max = MAX(l_max, MAXVAL(basis_a%lmax))
      END DO
      CALL r12_fundamentals_init(2*l_max + 1, v_operator, ri_rs%para_env)
      ! pairs of atoms a <= b with RI basis functions
      n_RI_atoms = COUNT(sizes_RI > 0)
      ALLOCATE (pairs(2, n_RI_atoms*(n_RI_atoms + 1)/2))
      i_pair = 0
      DO a = 1, n_atom
         DO b = a, n_atom
            IF (sizes_RI(a) == 0 .OR. sizes_RI(b) == 0) CYCLE
            i_pair = i_pair + 1
            pairs(:, i_pair) = [a, b]
         END DO
      END DO
      ! range of the interaction, as in the screening of the integrals
      dr_ab = HUGE(1.0_dp)
      IF (v_operator%potential_type /= do_potential_coulomb) THEN
         dr_ab = v_operator%cutoff_radius*cutoff_screen_factor
      END IF

!$OMP PARALLEL DEFAULT(NONE) REDUCTION(+:dE_dR, virial) &
!$OMP    SHARED(pairs, ri_rs, auto_ri, first_RI, sizes_RI, G, dr_ab, v_operator, prefactor, l_max) &
!$OMP    PRIVATE(A, b, i, i_pair, basis_a, basis_b, G_ab, G_block, U_a, U_b, ra, rb, radius, n_lo, n_hi, &
!$OMP            ix, iy, iz, rb_image, term, context)
      context = coulomb_integral_context_type()
      CALL coulomb_integral_init(context, max_am_2c=l_max, derivative_order=1, library=library_libint)
!$OMP DO SCHEDULE(DYNAMIC)
      DO i_pair = ri_rs%para_env%mepos + 1, SIZE(pairs, 2), ri_rs%para_env%num_pe
         a = pairs(1, i_pair)
         b = pairs(2, i_pair)
         basis_a => ri_rs%basis_set_RI(ri_rs%particle_set(a)%atomic_kind%kind_number)%gto_basis_set
         basis_b => ri_rs%basis_set_RI(ri_rs%particle_set(b)%atomic_kind%kind_number)%gto_basis_set
         ALLOCATE (G_block(sizes_RI(a), sizes_RI(b)))
         G_block(:, :) = G(first_RI(a):first_RI(a) + sizes_RI(a) - 1, &
                           first_RI(b):first_RI(b) + sizes_RI(b) - 1)
         IF (auto_ri%enabled) THEN
            CALL auto_ri_contraction_of_atom(auto_ri, a, U_a)
            CALL auto_ri_contraction_of_atom(auto_ri, b, U_b)
            ALLOCATE (G_ab(SIZE(U_a, 1), SIZE(U_b, 1)))
            G_ab(:, :) = MATMUL(U_a, MATMUL(G_block, TRANSPOSE(U_b)))
            DEALLOCATE (G_block)
         ELSE
            CALL MOVE_ALLOC(G_block, G_ab)
         END IF
         ra(:) = pbc(ri_rs%particle_set(a)%r, ri_rs%cell)
         rb(:) = pbc(ri_rs%particle_set(b)%r, ri_rs%cell)
         n_lo(:) = 0
         n_hi(:) = 0
         radius = basis_a%kind_radius + basis_b%kind_radius + dr_ab
         IF (ANY(ri_rs%cell%perd /= 0)) THEN
            CALL lattice_images_in_range(ri_rs%cell, rb - ra, radius, n_lo, n_hi)
         END IF
         DO ix = n_lo(1), n_hi(1)
            DO iy = n_lo(2), n_hi(2)
               DO iz = n_lo(3), n_hi(3)
                  IF (a == b .AND. ix == 0 .AND. iy == 0 .AND. iz == 0) CYCLE
                  rb_image(:) = rb + MATMUL(ri_rs%cell%hmat, REAL([ix, iy, iz], dp))
                  IF (NORM2(rb_image - ra) > radius) CYCLE
                  CALL two_centre_derivative_of_atom_pair(basis_a, basis_b, ra, rb_image, dr_ab, &
                                                          v_operator, context, G_ab, term)
                  ! the pairs (a, b) and (b, a) are equal
                  term(:) = MERGE(1.0_dp, 2.0_dp, a == b)*prefactor*term
                  dE_dR(:, a) = dE_dR(:, a) + term
                  dE_dR(:, b) = dE_dR(:, b) - term
                  DO i = 1, 3
                     virial(:, i) = virial(:, i) - term(:)*(ra(i) - rb_image(i))
                  END DO
               END DO
            END DO
         END DO
         DEALLOCATE (G_ab)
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
!> \param ri_rs grid, atoms, basis sets, RI metric m, λ and ranks
!> \param auto_ri AUTO_RI contraction
!> \param grid_rows grid points l of this rank
!> \param phi ϕ_μ(r_l) of the grid points of this rank
!> \param Z_lP Z_lP
!> \param dE_dZ ζ_lP
!> \param dE_dphi Ξ_lμ, the change with ϕ_μ(r_l) is added
!> \param dE_dR dE/dR_A, the part of this rank is added
!> \param virial -dE/dε_ij, the part of this rank is added
! **************************************************************************************************
   SUBROUTINE forces_stress_from_fit_coefficients_gamma(ri_rs, auto_ri, grid_rows, phi, Z_lP, &
                                                        dE_dZ, dE_dphi, dE_dR, virial)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      INTEGER, DIMENSION(:), INTENT(IN)                  :: grid_rows
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         INTENT(IN)                                      :: phi, Z_lP, dE_dZ
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         INTENT(INOUT)                                   :: dE_dphi
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'forces_stress_from_fit_coefficients_gamma'

      INTEGER                                            :: atom, handle, i_my, i_thread, n_atom, &
                                                            n_rows, next_progress, rank_in_group, &
                                                            ranks_in_group, ranks_per_fit
      INTEGER(KIND=omp_lock_kind), ALLOCATABLE, &
         DIMENSION(:)                                    :: lock_of_atom
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: ao_atoms, ao_col_start, first_AO, &
                                                            first_RI, grid_idx, my_atoms, &
                                                            n_points, sizes_RI
      LOGICAL                                            :: all_points, periodic
      REAL(KIND=dp)                                      :: array_bytes, n_AO, n_grid, t_start
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: B, dE_dphi_all, dE_dphi_atom, &
                                                            dE_dphi_transposed, phi_atom, U_Pp, &
                                                            Z_atom
      TYPE(cp_2d_r_p_type), ALLOCATABLE, DIMENSION(:)    :: B_of_atom, Z_of_atom
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env_group
      TYPE(mp_para_env_type), POINTER                    :: group
      TYPE(three_centre_context_type)                    :: context
      TYPE(three_centre_workspace_type), ALLOCATABLE, &
         DIMENSION(:)                                    :: derivative_ws, value_ws

      CALL timeset(routineN, handle)

      n_atom = ri_rs%n_atom
      all_points = ri_rs%fit_on_all_grid_points
      periodic = ANY(ri_rs%cell%perd /= 0)
      CALL ri_sizes_of_atoms(ri_rs, auto_ri, sizes_RI)
      ALLOCATE (first_RI(n_atom), first_AO(n_atom), n_points(n_atom))
      first_RI(:) = [(SUM(sizes_RI(1:atom - 1)) + 1, atom=1, n_atom)]
      first_AO(:) = [(SUM(ri_rs%sizes_AO(1:atom - 1)) + 1, atom=1, n_atom)]
      n_points(:) = ri_rs%n_grid_points
      ! a sphere whose D_ll' does not fit in the memory of one rank is solved by a group of ranks, as
      ! in the fit of Z_lP
      ranks_per_fit = 1
      IF (.NOT. all_points) THEN
         ! dE_dphi_all, B_of_atom, Z_of_atom, and dE_dphi_atom, dE_dphi_transposed, Z_atom
         n_grid = REAL(ri_rs%n_grid_points, dp)
         n_AO = REAL(SUM(ri_rs%sizes_AO), dp)
         array_bytes = real_bytes*(n_grid*(n_AO + 2.0_dp*SUM(sizes_RI)/ri_rs%para_env%num_pe) + &
                                   REAL(ri_rs%fit_max_grid, dp)*(2.0_dp*n_AO + MAXVAL(sizes_RI)))
         ranks_per_fit = ranks_of_largest_fit(ri_rs, array_bytes)
      END IF
      CALL assign_global_fit_atoms(ri_rs%para_env, sizes_RI, n_points, my_atoms, rank_in_group, &
                                   ranks_in_group, min_ranks_per_group=ranks_per_fit)
      NULLIFY (blacs_env_group)
      IF (ranks_per_fit > 1) THEN
         ALLOCATE (group)
         CALL group%from_split(ri_rs%para_env, ri_rs%para_env%mepos - rank_in_group)
         CALL cp_blacs_env_create(blacs_env=blacs_env_group, para_env=group)
      END IF

      ! 1. B_lP on all grid points and the change of D_ll', if the fit used all grid points
      IF (all_points) THEN
         CALL build_phi_on_sphere(ri_rs, ri_rs%eps_filter, ri_rs%grid_points, 1, 0.0_dp, grid_idx, &
                                  n_rows, phi_atom, ao_atoms, ao_col_start, &
                                  periodic_images=periodic, all_points=.TRUE.)
         ALLOCATE (dE_dphi_atom(n_rows, SIZE(phi_atom, 2)))
         dE_dphi_atom(:, :) = 0.0_dp
         CALL fit_adjoint_on_all_grid_points(ri_rs, grid_rows, grid_idx(1:n_rows), phi, Z_lP, &
                                             dE_dZ, sizes_RI, first_RI, my_atoms, dE_dphi, B_of_atom)
      ELSE
         CALL columns_of_atoms(ri_rs, grid_rows, dE_dZ, sizes_RI, first_RI, my_atoms, B_of_atom)
         CALL columns_of_atoms(ri_rs, grid_rows, Z_lP, sizes_RI, first_RI, my_atoms, Z_of_atom)
      END IF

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

      IF (.NOT. all_points) THEN
         ALLOCATE (dE_dphi_all(ri_rs%n_grid_points, SUM(ri_rs%sizes_AO)), SOURCE=0.0_dp)
      END IF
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
            ALLOCATE (dE_dphi_atom(n_rows, SIZE(phi_atom, 2)))
            dE_dphi_atom(:, :) = 0.0_dp
         END IF
         ALLOCATE (B(n_rows, sizes_RI(atom)))
         B(:, :) = B_of_atom(i_my)%array(grid_idx(1:n_rows), :)
         DEALLOCATE (B_of_atom(i_my)%array)

         IF (.NOT. all_points) THEN
            ! 2. B_lP on the sphere of the atom and the change of D_ll'
            IF (ranks_per_fit > 1) THEN
               CALL solve_Z_lP_of_cluster(phi_atom, B, ri_rs%tikhonov, group, blacs_env_group)
            ELSE
               CALL solve_Z_lP_of_cluster(phi_atom, B, ri_rs%tikhonov)
            END IF
            ALLOCATE (Z_atom(n_rows, sizes_RI(atom)))
            Z_atom(:, :) = Z_of_atom(i_my)%array(grid_idx(1:n_rows), :)
            DEALLOCATE (Z_of_atom(i_my)%array)
            ALLOCATE (dE_dphi_transposed, MOLD=dE_dphi_atom)
            dE_dphi_transposed(:, :) = 0.0_dp
            CALL add_change_of_fit_matrix(phi_atom, B, phi_atom, Z_atom, ri_rs%tikhonov, .TRUE., &
                                          rank_in_group, ranks_in_group, dE_dphi_atom, &
                                          dE_dphi_transposed)
            dE_dphi_atom(:, :) = dE_dphi_atom + dE_dphi_transposed
            DEALLOCATE (dE_dphi_transposed, Z_atom)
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
            CALL add_ao_columns_of_atoms(dE_dphi_atom, grid_idx, ao_atoms, ao_col_start, first_AO, &
                                         dE_dphi_all)
            DEALLOCATE (dE_dphi_atom)
         END IF
         CALL write_ri_rs_progress(ri_rs%unit_nr, 'RI-RS forces, atoms (rank 0)', &
                                   INT(i_my, int_8), INT(SIZE(my_atoms), int_8), next_progress, &
                                   t_start)
      END DO
      ! with all grid points, dE_dphi_atom is the sum over the atoms of this rank
      IF (all_points) THEN
         DEALLOCATE (phi_atom)
         ALLOCATE (dE_dphi_all(ri_rs%n_grid_points, SUM(ri_rs%sizes_AO)), SOURCE=0.0_dp)
         CALL add_ao_columns_of_atoms(dE_dphi_atom, grid_idx, ao_atoms, ao_col_start, first_AO, &
                                      dE_dphi_all)
         DEALLOCATE (dE_dphi_atom)
      END IF

      DO atom = 1, n_atom
         CALL omp_destroy_lock(lock_of_atom(atom))
      END DO
      DO i_thread = 0, UBOUND(value_ws, 1)
         CALL three_centre_workspace_release(value_ws(i_thread))
         CALL three_centre_workspace_release(derivative_ws(i_thread))
      END DO
      CALL three_centre_context_release(context)
      IF (ranks_per_fit > 1) THEN
         CALL cp_blacs_env_release(blacs_env_group)
         CALL group%free()
         DEALLOCATE (group)
      END IF

      CALL ri_rs%para_env%sum(dE_dphi_all)
      dE_dphi(:, :) = dE_dphi + dE_dphi_all(grid_rows, :)

      CALL timestop(handle)

   END SUBROUTINE forces_stress_from_fit_coefficients_gamma

! **************************************************************************************************
!> \brief Columns P of the atoms of this rank of a matrix with rows l distributed over the ranks
!> \param ri_rs grid and ranks
!> \param grid_rows grid points l of this rank
!> \param matrix the rows of this rank
!> \param sizes_RI number of columns P of every atom
!> \param first_RI first column of every atom
!> \param my_atoms atoms of this rank
!> \param columns all rows of the columns of my_atoms
! **************************************************************************************************
   SUBROUTINE columns_of_atoms(ri_rs, grid_rows, matrix, sizes_RI, first_RI, my_atoms, columns)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      INTEGER, DIMENSION(:), INTENT(IN)                  :: grid_rows
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: matrix
      INTEGER, DIMENSION(:), INTENT(IN)                  :: sizes_RI, first_RI, my_atoms
      TYPE(cp_2d_r_p_type), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: columns

      INTEGER                                            :: atom, i_my
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: buffer

      ALLOCATE (columns(SIZE(my_atoms)))
      DO atom = 1, ri_rs%n_atom
         ALLOCATE (buffer(ri_rs%n_grid_points, sizes_RI(atom)))
         buffer(:, :) = 0.0_dp
         buffer(grid_rows, :) = matrix(:, first_RI(atom):first_RI(atom) + sizes_RI(atom) - 1)
         CALL ri_rs%para_env%sum(buffer)
         DO i_my = 1, SIZE(my_atoms)
            IF (my_atoms(i_my) == atom) ALLOCATE (columns(i_my)%array, SOURCE=buffer)
         END DO
         DEALLOCATE (buffer)
      END DO

   END SUBROUTINE columns_of_atoms

! **************************************************************************************************
!> \brief Adds a matrix with some grid points and atoms to the matrix with all of them
!> \param matrix rows: grid points grid_idx, columns: atomic orbitals of the atoms ao_atoms
!> \param grid_idx grid point of every row
!> \param ao_atoms atoms of the columns
!> \param ao_col_start first column of every atom of ao_atoms
!> \param first_AO first atomic orbital of every atom of the cell
!> \param matrix_all rows: all grid points, columns: all atomic orbitals
! **************************************************************************************************
   SUBROUTINE add_ao_columns_of_atoms(matrix, grid_idx, ao_atoms, ao_col_start, first_AO, matrix_all)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: matrix
      INTEGER, DIMENSION(:), INTENT(IN)                  :: grid_idx, ao_atoms, ao_col_start, &
                                                            first_AO
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: matrix_all

      INTEGER                                            :: k, l, mu, mu_all

      DO k = 1, SIZE(ao_atoms)
         DO mu = ao_col_start(k), ao_col_start(k + 1) - 1
            mu_all = first_AO(ao_atoms(k)) + mu - ao_col_start(k)
            DO l = 1, SIZE(matrix, 1)
               matrix_all(grid_idx(l), mu_all) = matrix_all(grid_idx(l), mu_all) + matrix(l, mu)
            END DO
         END DO
      END DO

   END SUBROUTINE add_ao_columns_of_atoms

! **************************************************************************************************
!> \brief B_lP of forces_stress_from_fit_coefficients_gamma on all grid points, with the Cholesky
!>        factor kept from the fit of Z_lP, and the change of D_ll'
!> \param ri_rs grid, atoms, λ, ranks and the Cholesky factor
!> \param grid_rows grid points l of this rank
!> \param grid_idx grid points of the fit
!> \param phi ϕ_μ(r_l) of the grid points of this rank
!> \param Z_lP Z_lP
!> \param dE_dZ ζ_lP
!> \param sizes_RI number of RI basis functions of every atom
!> \param first_RI first RI basis function of every atom
!> \param my_atoms atoms of this rank
!> \param dE_dphi Ξ_lμ, the change of D_ll' with ϕ_μ(r_l) is added
!> \param B_of_atom B_lP of the atoms of this rank on all grid points
! **************************************************************************************************
   SUBROUTINE fit_adjoint_on_all_grid_points(ri_rs, grid_rows, grid_idx, phi, Z_lP, dE_dZ, &
                                             sizes_RI, first_RI, my_atoms, dE_dphi, B_of_atom)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      INTEGER, DIMENSION(:), INTENT(IN)                  :: grid_rows, grid_idx
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         INTENT(IN)                                      :: phi, Z_lP, dE_dZ
      INTEGER, DIMENSION(:), INTENT(IN)                  :: sizes_RI, first_RI, my_atoms
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         INTENT(INOUT)                                   :: dE_dphi
      TYPE(cp_2d_r_p_type), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: B_of_atom

      CHARACTER(LEN=*), PARAMETER :: routineN = 'fit_adjoint_on_all_grid_points'

      INTEGER                                            :: atom, handle, i_my, info, n, n_ao, n_l, &
                                                            n_RI, n_rows, rank
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: n_rows_of_rank
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: B, B_atom, buffer, dE_dphi_rank, &
                                                            phi_rank, Z_rank
      TYPE(cp_fm_type)                                   :: fm_B
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      para_env => ri_rs%para_env
      n_l = SIZE(grid_rows)
      n_ao = SIZE(phi, 2)
      n_RI = SIZE(Z_lP, 2)

      ! 1. Σ_l' D'_ll' B'_l'P = d_l ζ_lP with D'_ll' = d_l D_ll' d_l' + λ δ_ll' of the fit of Z_lP
      n_rows = SIZE(grid_idx)
      CPASSERT(SIZE(ri_rs%fit_matrix_scaling) == n_rows)
      CALL create_ri_rs_fit_rhs(ri_rs%fit_matrix_cholesky, n_RI, fm_B)
      DO atom = 1, ri_rs%n_atom
         IF (sizes_RI(atom) == 0) CYCLE
         ALLOCATE (buffer(ri_rs%n_grid_points, sizes_RI(atom)))
         buffer(:, :) = 0.0_dp
         buffer(grid_rows, :) = dE_dZ(:, first_RI(atom):first_RI(atom) + sizes_RI(atom) - 1)
         CALL para_env%sum(buffer)
         ALLOCATE (B_atom(n_rows, sizes_RI(atom)))
         B_atom(:, :) = buffer(grid_idx, :)
         CALL scale_rows_by_diag(B_atom, ri_rs%fit_matrix_scaling)
         CALL cp_fm_set_submatrix(fm_B, B_atom, start_row=1, start_col=first_RI(atom), &
                                  n_rows=n_rows, n_cols=sizes_RI(atom))
         DEALLOCATE (buffer, B_atom)
      END DO
      CALL cp_fm_cholesky_solve(ri_rs%fit_matrix_cholesky, fm_B, n=n_rows, info_out=info)
      CPASSERT(info == 0)

      ! 2. B_lP = d_l B'_lP, all rows for the atoms of this rank and all P for the rows of this rank
      ALLOCATE (B_of_atom(SIZE(my_atoms)), B(n_l, n_RI))
      DO atom = 1, ri_rs%n_atom
         IF (sizes_RI(atom) == 0) CYCLE
         ALLOCATE (buffer(ri_rs%n_grid_points, sizes_RI(atom)), B_atom(n_rows, sizes_RI(atom)))
         CALL cp_fm_get_submatrix(fm_B, B_atom, start_row=1, start_col=first_RI(atom), &
                                  n_rows=n_rows, n_cols=sizes_RI(atom))
         CALL scale_rows_by_diag(B_atom, ri_rs%fit_matrix_scaling)
         buffer(:, :) = 0.0_dp
         buffer(grid_idx, :) = B_atom
         B(:, first_RI(atom):first_RI(atom) + sizes_RI(atom) - 1) = buffer(grid_rows, :)
         DO i_my = 1, SIZE(my_atoms)
            IF (my_atoms(i_my) == atom) ALLOCATE (B_of_atom(i_my)%array, SOURCE=buffer)
         END DO
         DEALLOCATE (buffer, B_atom)
      END DO
      CALL cp_fm_release(fm_B)

      ! 3. Change of D_ll' for the rows l of this rank and the rows l' of every rank
      ALLOCATE (n_rows_of_rank(0:para_env%num_pe - 1))
      CALL para_env%allgather(n_l, n_rows_of_rank)
      DO rank = 0, para_env%num_pe - 1
         n = n_rows_of_rank(rank)
         IF (n == 0) CYCLE
         ALLOCATE (phi_rank(n, n_ao), Z_rank(n, n_RI), dE_dphi_rank(n, n_ao))
         IF (rank == para_env%mepos) THEN
            phi_rank(:, :) = phi
            Z_rank(:, :) = Z_lP
         END IF
         CALL para_env%bcast(phi_rank, rank)
         CALL para_env%bcast(Z_rank, rank)
         dE_dphi_rank(:, :) = 0.0_dp
         IF (n_l > 0) THEN
            CALL add_change_of_fit_matrix(phi, B, phi_rank, Z_rank, ri_rs%tikhonov, &
                                          rank == para_env%mepos, 0, 1, dE_dphi, dE_dphi_rank)
         END IF
         CALL para_env%sum(dE_dphi_rank, rank)
         IF (rank == para_env%mepos) dE_dphi(:, :) = dE_dphi + dE_dphi_rank
         DEALLOCATE (phi_rank, Z_rank, dE_dphi_rank)
      END DO

      CALL timestop(handle)

   END SUBROUTINE fit_adjoint_on_all_grid_points

! **************************************************************************************************
!> \brief Change of the fit matrix D_ll' with ϕ_μ(r_l),
!>
!>          Ξ_lμ  -= 2 Σ_l' Y_ll' ϕ_μ(r_l'),
!>          Ξ_l'μ -= 2 Σ_l Y_ll' ϕ_μ(r_l),
!>          Y_ll' = Σ_P B_lP Z_l'P (1 + λ δ_ll') Σ_ν ϕ_ν(r_l) ϕ_ν(r_l'),
!>
!>        without λ where D_ll < jacobi_floor.
!> \param phi ϕ_μ(r_l)
!> \param B B_lP
!> \param phi_2 ϕ_μ(r_l')
!> \param Z_2 Z_l'P
!> \param tikhonov λ
!> \param diagonal the grid points l and l' are identical
!> \param rank_in_group this rank computes its share of the batches of grid points l'
!> \param ranks_in_group number of ranks that share the grid points l'
!> \param dE_dphi Ξ_lμ
!> \param dE_dphi_2 Ξ_l'μ
! **************************************************************************************************
   SUBROUTINE add_change_of_fit_matrix(phi, B, phi_2, Z_2, tikhonov, diagonal, rank_in_group, &
                                       ranks_in_group, dE_dphi, dE_dphi_2)
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         INTENT(IN)                                      :: phi, B, phi_2, Z_2
      REAL(KIND=dp), INTENT(IN)                          :: tikhonov
      LOGICAL, INTENT(IN)                                :: diagonal
      INTEGER, INTENT(IN)                                :: rank_in_group, ranks_in_group
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         INTENT(INOUT)                                   :: dE_dphi, dE_dphi_2

      INTEGER                                            :: batch_size, first, l, l_2, last, n, n_2, &
                                                            n_ao, n_batch, n_RI
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: dE_dphi_batch, phi_batch, phi_phi, Y, &
                                                            Z_batch

      n = SIZE(phi, 1)
      n_2 = SIZE(phi_2, 1)
      n_ao = SIZE(phi, 2)
      n_RI = SIZE(B, 2)
      ! at least one batch of grid points l' for every rank
      batch_size = MIN(grid_columns_per_batch(n), (n_2 - 1)/ranks_in_group + 1)
      DO first = 1 + rank_in_group*batch_size, n_2, ranks_in_group*batch_size
         last = MIN(first + batch_size - 1, n_2)
         n_batch = last - first + 1
         ALLOCATE (Y(n, n_batch), phi_phi(n, n_batch), phi_batch(n_batch, n_ao), &
                   Z_batch(n_batch, n_RI), dE_dphi_batch(n_batch, n_ao))
         phi_batch(:, :) = phi_2(first:last, :)
         Z_batch(:, :) = Z_2(first:last, :)
         CALL dgemm("N", "T", n, n_batch, n_RI, 1.0_dp, B, n, Z_batch, n_batch, 0.0_dp, Y, n)
         CALL dgemm("N", "T", n, n_batch, n_ao, 1.0_dp, phi, n, phi_batch, n_batch, 0.0_dp, &
                    phi_phi, n)
         IF (diagonal) THEN
            DO l_2 = 1, n_batch
               l = first + l_2 - 1
               ! λ max(D_ll, jacobi_floor) does not change with ϕ_μ(r_l) below the floor
               IF (phi_phi(l, l_2) > SQRT(jacobi_floor)) Y(l, l_2) = Y(l, l_2)*(1.0_dp + tikhonov)
            END DO
         END IF
!$OMP PARALLEL DO DEFAULT(NONE) SHARED(n_batch, Y, phi_phi) PRIVATE(l_2)
         DO l_2 = 1, n_batch
            Y(:, l_2) = Y(:, l_2)*phi_phi(:, l_2)
         END DO
!$OMP END PARALLEL DO
         CALL dgemm("N", "N", n, n_ao, n_batch, -2.0_dp, Y, n, phi_batch, n_batch, 1.0_dp, &
                    dE_dphi, n)
         CALL dgemm("T", "N", n_batch, n_ao, n, -2.0_dp, Y, n, phi, n, 0.0_dp, dE_dphi_batch, &
                    n_batch)
         dE_dphi_2(first:last, :) = dE_dphi_2(first:last, :) + dE_dphi_batch
         DEALLOCATE (Y, phi_phi, phi_batch, Z_batch, dE_dphi_batch)
      END DO

   END SUBROUTINE add_change_of_fit_matrix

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

      INTEGER :: atom_j, atom_k, chunk, first, first_j, first_k, handle, i, i_pair, i_thread, j, &
         k, l, max_ao, max_pair, mu, n, n_ao_atoms, n_common, n_j, n_jk, n_k, n_kept, n_l, n_p, &
         n_pairs, n_RI, nu
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: n_rows_of_atom, rows
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: pairs, rows_of_atom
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
      ! (μν|P) = (νμ|P): the pairs of atoms j <= k, twice for j < k
      ALLOCATE (pairs(2, n_ao_atoms*(n_ao_atoms + 1)/2))
      n_pairs = 0
      DO j = 1, n_ao_atoms
         IF (MOD(ao_atoms(j) - 1, ranks_in_group) /= rank_in_group) CYCLE
         DO k = j, n_ao_atoms
            n_pairs = n_pairs + 1
            pairs(:, n_pairs) = [j, k]
         END DO
      END DO
      ! Σ_{μ of atom j} ϕ_μ(r_l)², the grid points l where it is not zero, and [Σ_μ ϕ_μ(r_l)²]² of
      ! compute_d_lp
      ALLOCATE (norm2_of_atom(n_l, n_ao_atoms), scale2(n_l), rows_of_atom(n_l, n_ao_atoms), &
                n_rows_of_atom(n_ao_atoms))
!$OMP PARALLEL DO DEFAULT(NONE) PRIVATE(j, l, mu) &
!$OMP    SHARED(n_ao_atoms, n_l, norm2_of_atom, phi, ao_col_start, n_rows_of_atom, rows_of_atom)
      DO j = 1, n_ao_atoms
         norm2_of_atom(:, j) = 0.0_dp
         DO mu = ao_col_start(j), ao_col_start(j + 1) - 1
            norm2_of_atom(:, j) = norm2_of_atom(:, j) + phi(:, mu)**2
         END DO
         n_rows_of_atom(j) = 0
         DO l = 1, n_l
            IF (norm2_of_atom(l, j) <= 0.0_dp) CYCLE
            n_rows_of_atom(j) = n_rows_of_atom(j) + 1
            rows_of_atom(n_rows_of_atom(j), j) = l
         END DO
      END DO
!$OMP END PARALLEL DO
      scale2(:) = SUM(norm2_of_atom, DIM=2)**2

!$OMP PARALLEL DEFAULT(NONE) REDUCTION(+:dE_dR, virial) &
!$OMP    SHARED(context, value_ws, derivative_ws, lock_of_atom, atom_P, phi, ao_atoms, ao_col_start, &
!$OMP           B, U_Pp, contracted, n_l, n_RI, n_p, n_pairs, pairs, max_ao, max_pair, chunk, dE_dphi, &
!$OMP           norm2_of_atom, rows_of_atom, n_rows_of_atom, scale2) &
!$OMP    PRIVATE(i, i_pair, i_thread, j, k, l, mu, nu, n, first, atom_j, atom_k, first_j, first_k, &
!$OMP            n_j, n_k, n_jk, n_common, n_kept, rows, in_range, largest_integral2, pair_factor, &
!$OMP            B_chunk, BI, dE_dphi_j, dE_dphi_k, density_p, integrals_p, phi_j, phi_k, phi_phi, &
!$OMP            density, integrals, density_buffer, density_p_buffer, integral_buffer, &
!$OMP            integral_p_buffer)
      i_thread = omp_get_thread_num()
      ALLOCATE (rows(n_l), B_chunk(n_p, chunk), phi_j(max_ao, chunk), phi_k(max_ao, chunk), &
                phi_phi(max_pair, chunk), BI(max_pair, chunk), dE_dphi_j(max_ao, n_l), &
                dE_dphi_k(max_ao, n_l), integral_buffer(max_pair*n_RI), &
                density_buffer(max_pair*n_RI))
      IF (contracted) ALLOCATE (integral_p_buffer(max_pair*n_p), density_p_buffer(max_pair*n_p))
!$OMP DO SCHEDULE(DYNAMIC)
      DO i_pair = 1, n_pairs
         j = pairs(1, i_pair)
         k = pairs(2, i_pair)
         ! the grid points l with ϕ_μ(r_l) of both atoms
         n_common = 0
         DO i = 1, n_rows_of_atom(j)
            l = rows_of_atom(i, j)
            IF (norm2_of_atom(l, k) <= 0.0_dp) CYCLE
            n_common = n_common + 1
            rows(n_common) = l
         END DO
         IF (n_common == 0) CYCLE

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
         n_kept = 0
         DO i = 1, n_common
            l = rows(i)
            IF (largest_integral2*norm2_of_atom(l, j)*norm2_of_atom(l, k) <= &
                d_lp_row_threshold**2*scale2(l)) CYCLE
            n_kept = n_kept + 1
            rows(n_kept) = l
         END DO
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
!> \param grid_rows grid points l of this rank
!> \param dE_dphi Ξ_lμ
!> \param dE_dR dE/dR_A, the part of this rank is added
!> \param virial -dE/dε_ij, the part of this rank is added
! **************************************************************************************************
   SUBROUTINE forces_stress_from_ao_values_gamma(ri_rs, grid_rows, dE_dphi, dE_dR, virial)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      INTEGER, DIMENSION(:), INTENT(IN)                  :: grid_rows
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: dE_dphi
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'forces_stress_from_ao_values_gamma'

      INTEGER                                            :: atom, atom_l, first, handle, i, ix, iy, &
                                                            iz, k, l, mu, n_ao, n_l, n_near
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: near
      INTEGER, DIMENSION(3)                              :: hi, lo, n_hi, n_lo
      REAL(KIND=dp)                                      :: r_atom(3), radius, separation(3), term(3)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: phi, points
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: dphi

      CALL timeset(routineN, handle)

      n_l = SIZE(grid_rows)
      ALLOCATE (near(n_l))
      first = 0
      DO atom = 1, ri_rs%n_atom
         n_ao = ri_rs%sizes_AO(atom)
         IF (n_ao == 0) CYCLE
         radius = ri_rs_ao_radius(ri_rs, atom)
         ! lattice vectors T of this atom that reach a grid point
         n_lo(:) = 0
         n_hi(:) = 0
         DO k = 1, n_l
            CALL lattice_images_in_range(ri_rs%cell, ri_rs%particle_set(atom)%r - &
                                         ri_rs%grid_points(:, grid_rows(k)), radius, lo, hi)
            n_lo(:) = MIN(n_lo, lo)
            n_hi(:) = MAX(n_hi, hi)
         END DO
         DO ix = n_lo(1), n_hi(1)
         DO iy = n_lo(2), n_hi(2)
         DO iz = n_lo(3), n_hi(3)
            r_atom(:) = ri_rs%particle_set(atom)%r + MATMUL(ri_rs%cell%hmat, REAL([ix, iy, iz], dp))
            n_near = 0
            DO k = 1, n_l
               IF (NORM2(ri_rs%grid_points(:, grid_rows(k)) - r_atom) > radius) CYCLE
               n_near = n_near + 1
               near(n_near) = k
            END DO
            IF (n_near == 0) CYCLE
            ALLOCATE (phi(n_near, n_ao), dphi(3, n_near, n_ao), points(3, n_near))
            phi(:, :) = 0.0_dp
            dphi(:, :, :) = 0.0_dp
            points(:, :) = ri_rs%grid_points(:, grid_rows(near(1:n_near)))
            CALL evaluate_ao_basis_on_grid(phi, points, ri_rs%basis_set_AO( &
                                           ri_rs%particle_set(atom)%atomic_kind%kind_number)%gto_basis_set, &
                                           r_atom, ri_rs%cell, dphi=dphi, minimum_image=.FALSE.)
            DO l = 1, n_near
               term(:) = 0.0_dp
               DO mu = 1, n_ao
                  term(:) = term + dE_dphi(near(l), first + mu)*dphi(:, l, mu)
               END DO
               k = grid_rows(near(l))
               atom_l = ri_rs%grid_point_atom(k)
               dE_dR(:, atom_l) = dE_dR(:, atom_l) + term
               dE_dR(:, atom) = dE_dR(:, atom) - term
               separation(:) = points(:, l) - ri_rs%grid_point_offset(:, k) - r_atom
               DO i = 1, 3
                  virial(:, i) = virial(:, i) - term(:)*separation(i)
               END DO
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
