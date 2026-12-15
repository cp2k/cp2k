!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Forces and stress of RI-RS with k-points from the derivatives of the energy with respect
!>        to the RI-RS quantities: the AO values ϕ_μ(r_l - R) on the RI-RS grid, the RI-RS
!>        coefficients Z_lP(q) (through d_lP and D_ll'), the RI metric M(q) and the Coulomb matrix
!>        V(q). The RI-RS grid points move with their atoms, r_l = R_{A_l} + s_l with fixed offsets
!>        s_l (manuscript Eqs. 56-60).
!> \author Jan Wilhelm
! **************************************************************************************************
MODULE ri_rs_kp_forces_stress
   USE ai_contraction,                       ONLY: ab_contract
   USE auto_ri_types,                        ONLY: auto_ri_contraction_of_all_atoms
   USE basis_set_types,                      ONLY: get_gto_basis_set,&
                                                   gto_basis_set_type
   USE cell_types,                           ONLY: cell_type,&
                                                   pbc
   USE coulomb_integral_interface,           ONLY: compute_coulomb_2c_derivs,&
                                                   coulomb_integral_cleanup,&
                                                   coulomb_integral_context_type,&
                                                   coulomb_integral_init
   USE cp_fm_types,                          ONLY: cp_fm_release,&
                                                   cp_fm_type
   USE integral_library_types,               ONLY: library_libint
   USE kinds,                                ONLY: dp,&
                                                   int_8
   USE kpoint_coulomb_2c,                    ONLY: ewald_reciprocal_forces_stress
   USE kpoint_transform,                     ONLY: cell_to_k_transform
   USE machine,                              ONLY: m_walltime
   USE mathconstants,                        ONLY: z_one,&
                                                   z_zero
   USE message_passing,                      ONLY: mp_mem_avail_per_rank_GB
   USE omp_lib,                              ONLY: omp_get_max_threads,&
                                                   omp_get_thread_num
   USE orbital_pointers,                     ONLY: ncoset,&
                                                   nso
   USE qs_environment_types,                 ONLY: qs_environment_type
   USE ri_rs_ao_on_grid,                     ONLY: evaluate_ao_basis_on_grid
   USE ri_rs_kp_compute_Z_lP,                ONLY: solve_adjoint_Z_lP_q
   USE ri_rs_kp_compute_d_lP,                ONLY: cells_R_of_d_lP
   USE ri_rs_kp_compute_d_lP_analytic,       ONLY: &
        cell_bounds, contracted_ri_coefficients, crystal_space_group, decode_integral_block, &
        distinct_integral_blocks_of_orbit, flops_of_integral_block, function_ranges_of_l_blocks, &
        message_chunk_GB, nsgf_ri, order_ao_products_by_rows_needing_them, &
        rank_group_size_for_ri_columns, reference_ri_sets_of_block, &
        reference_ri_sets_of_rank_in_group, rotate_solid_harmonic_index, screening_fraction, &
        unique_integral_block, unique_integral_blocks_of_rank, unique_integral_blocks_of_rank_group
   USE ri_rs_kp_compute_d_lP_numeric,        ONLY: compute_d_lP_cutoffs,&
                                                   contract_selected_ri_potentials,&
                                                   d_lP_integration_accuracy,&
                                                   prepare_d_lP_integration_grid,&
                                                   ri_potential_bound,&
                                                   tabulate_ri_potentials,&
                                                   write_ri_rs_progress
   USE ri_rs_kp_metric_and_coulomb_matrices, ONLY: ri_2c_integrals_of_all_cells
   USE ri_rs_kp_orbitals_on_grid,            ONLY: ao_image_values_on_grid
   USE ri_rs_kp_types,                       ONLY: analytic_pair_type,&
                                                   d_lP_quadrature_grid_type,&
                                                   radial_interpolation_type,&
                                                   ri_rs_kp_type,&
                                                   space_group_type
   USE ri_rs_regularized_metric_inverse,     ONLY: regularized_inverse_eigenvalues,&
                                                   regularized_metric_inverse_adjoint,&
                                                   similarity_transform
   USE ri_rs_three_centre_integrals,         ONLY: three_centre_context_create,&
                                                   three_centre_context_release,&
                                                   three_centre_integral_derivatives_of_atom_triple,&
                                                   three_centre_integrals_of_atom_triple,&
                                                   three_centre_workspace_create,&
                                                   three_centre_workspace_release
   USE ri_rs_types,                          ONLY: rows_of_rank,&
                                                   three_centre_context_type,&
                                                   three_centre_workspace_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_kp_forces_stress'

   ! Shares of the available memory per rank for B(T) of the derivative of d_lP, and for the
   ! matrices of a batch of lattice cells: g(Δ) and Ỹ(Δ) of the fit matrix D_ll'
   ! (forces_stress_from_D_llp), Γ̃(R) of the metric (forces_stress_from_metric_and_coulomb)
   REAL(KIND=dp), PARAMETER :: B_lattice_share = 0.25_dp, lattice_batch_share = 0.25_dp
   ! The products ϕ_μ ϕ_ν of the 3c derivative are screened with a threshold this much smaller than
   ! the rows: the virial weights them with the distance of r_l from the atoms
   REAL(KIND=dp), PARAMETER :: pair_screening_fraction = 1.0E-2_dp
   ! Grid rows of a segment contracted by one pair of DGEMMs in
   ! add_forces_stress_of_block_ao_values: at most max_rows_per_batch; with at least
   ! min_rows_per_batch rows, a batch ends before a row that needs less than 3/4 of the AO products
   ! of its first row
   INTEGER, PARAMETER :: max_rows_per_batch = 256, min_rows_per_batch = 32
   ! Relative widening of the d_lP cutoff in lattice_rows_within_cutoff, so that rounding never
   ! drops a row at the cutoff
   REAL(KIND=dp), PARAMETER :: cutoff_widening = 1.0E-10_dp
   ! Integration points per edge and per cube of the cubes in which the threads take the points of
   ! the d_lP quadrature
   INTEGER, PARAMETER :: points_per_cube_edge = 8, points_per_cube = points_per_cube_edge**3

   PUBLIC :: forces_stress_from_ao_values, &
             forces_stress_from_fit_coefficients, &
             forces_stress_from_metric_and_coulomb, &
             metric_and_coulomb_adjoints

CONTAINS

! **************************************************************************************************
!> \brief Adds dE_c/dR_A = 2 Re Σ_k Σ_lμ Ξ_lμ(k) ∂ϕ_μ(k,r_l)/∂R_A. With ϕ_μ(k,r_l) = Σ_R p(k,R)
!>        ϕ_μ(r_l - R - R_{A_μ}) and Ξ_lμ(R) = Re Σ_k p(k,R) Ξ_lμ(k), it equals 2 Σ_R Σ_lμ Ξ_lμ(R)
!>        ∇ϕ_μ(r_l - R - R_{A_μ}) (δ_{A A_l} - δ_{A A_μ}). The phases p(k,R) are those of
!>        cell_to_k_transform, which also builds ϕ_μ(k,r_l).
!> \param ri_rs_kp RI-RS k-point data: basis sets, cell, k mesh, RI-RS grid (ri_rs) and para_env
!> \param xi Ξ_lμ(k) of the k points owned in para_env, MOD(k-1,P), indexed (l, μ, local k, spin)
!> \param dE_dR dE/dR_A, indexed (Cartesian direction, atom), summed over all ranks on return
!> \param virial adds -dE/dε (CP2K convention of pv_virial) for the strain, the grid points moving
!>        with their atoms
! **************************************************************************************************
   SUBROUTINE forces_stress_from_ao_values(ri_rs_kp, xi, dE_dR, virial)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(INOUT)       :: xi(:, :, :, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: dE_dR(:, :)
      REAL(KIND=dp), INTENT(OUT)                         :: virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'forces_stress_from_ao_values'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: phases(:, :)
      INTEGER                                            :: atom_l, atom_mu, handle, i_cell, i_mu, &
                                                            ikp_local, ispin, l, n_cell, n_grid, &
                                                            n_owned_k
      INTEGER, ALLOCATABLE                               :: atom_of_ao(:), owned_k(:)
      REAL(KIND=dp)                                      :: position_mu(3), term(3), &
                                                            virial_local(3, 3), xi_R
      REAL(KIND=dp), ALLOCATABLE                         :: ao_gradients(:, :, :), ao_values(:, :), &
                                                            dE_dR_local(:, :)

      CALL timeset(routineN, handle)

      n_grid = ri_rs_kp%ri_rs%n_grid_points
      n_cell = SIZE(ri_rs_kp%ao_image_cells, 2)
      ALLOCATE (owned_k, &
                SOURCE=[(ikp_local, ikp_local=ri_rs_kp%ri_rs%para_env%mepos + 1, ri_rs_kp%nkp, &
                         ri_rs_kp%ri_rs%para_env%num_pe)])
      n_owned_k = SIZE(owned_k)
      CPASSERT(n_owned_k == SIZE(xi, 3))

      CALL cell_phases_at_k_points(ri_rs_kp, ri_rs_kp%ao_image_cells, &
                                   ri_rs_kp%kpoints%xkp(:, owned_k), phases)

      CALL ao_atoms(ri_rs_kp, atom_of_ao)

      ALLOCATE (ao_values(n_grid, ri_rs_kp%n_ao), ao_gradients(3, n_grid, ri_rs_kp%n_ao))
      ALLOCATE (dE_dR_local(3, ri_rs_kp%ri_rs%n_atom), SOURCE=0.0_dp)
      virial_local(:, :) = 0.0_dp
      DO i_cell = 1, n_cell
         IF (n_owned_k == 0) EXIT
         CALL ao_image_values_on_grid(ri_rs_kp, ri_rs_kp%ri_rs%grid_points, i_cell, ao_values, ao_gradients)
         DO i_mu = 1, ri_rs_kp%n_ao
            atom_mu = atom_of_ao(i_mu)
            position_mu(:) = image_position(ri_rs_kp, atom_mu, ri_rs_kp%ao_image_cells(:, i_cell))
            DO l = 1, n_grid
               xi_R = 0.0_dp
               DO ispin = 1, SIZE(xi, 4)
                  xi_R = xi_R + REAL(SUM(phases(i_cell, :)*xi(l, i_mu, :, ispin)), dp)
               END DO
               IF (xi_R == 0.0_dp) CYCLE
               atom_l = ri_rs_kp%ri_rs%grid_point_atom(l)
               term(:) = 2.0_dp*xi_R*ao_gradients(:, l, i_mu)
               dE_dR_local(:, atom_l) = dE_dR_local(:, atom_l) + term
               dE_dR_local(:, atom_mu) = dE_dR_local(:, atom_mu) - term
               CALL add_virial(virial_local, term, grid_atom_position(ri_rs_kp, l) - position_mu)
            END DO
         END DO
      END DO
      CALL ri_rs_kp%ri_rs%para_env%sum(dE_dR_local)
      ALLOCATE (dE_dR, SOURCE=dE_dR_local)
      CALL ri_rs_kp%ri_rs%para_env%sum(virial_local)
      virial(:, :) = virial_local

      DEALLOCATE (phases, atom_of_ao, ao_values, ao_gradients, dE_dR_local, xi)

      CALL timestop(handle)

   END SUBROUTINE forces_stress_from_ao_values

! **************************************************************************************************
!> \brief Adds the derivative of E_c through the RI-RS coefficients Z_lP(q) at fixed metric and
!>        Coulomb matrix: with dE_c = (1/N_k) Σ_q 2 Re Σ_lP R_lP(q)* dZ_lP(q) and the solution B(q)
!>        of D_reg B = R, it is (2/N_k) Re Σ_q Σ_lP B_lP(q)* [d(d_lP)(q) - Σ_l' d(D_reg)_ll'(q)
!>        Z_l'P(q)], where D_reg = D + η diag(Re D_ll) is the regularized matrix of compute_Z_lP_q.
!>        In the lattice representation, d_lP(q) = Σ_T p(q,T) d_lP(T) and D_ll'(q) = Σ_Δ p(q,Δ)
!>        D_ll'(Δ) with the phases of cell_to_k_transform (solve_for_Z_lP_q transforms D with -q and
!>        assembles the transposed rows, D_ll'(Δ) = D_l'l(-Δ)), so the term is (2/N_k) [Σ_T Σ_lP N_k
!>        B_lP(T) d(d_lP(T)) - Σ_Δ Σ_ll' Ỹ_ll'(Δ) d(D_ll'(Δ))] with N_k B(T) = Re Σ_q B(q)* p(q,T)
!>        and Ỹ(Δ) = Re Σ_q Y(q)* p(q,Δ), Y = B Zᴴ + η diag(Re(B Zᴴ)_ll). On even k meshes q = 0 is
!>        not a mesh point, and E_c depends in addition on Z(q=0) through the charge neutralisation
!>        of χ (compute_charge_leak_q0), dE_c = (1/N_k) 2 Re Σ_lP R_lP(0)* dZ_lP(0): q = 0 is then
!>        the q point N_k + 1 of the sums, with w_q = 1, p = 1 and the owner MOD(N_k + 1,P).
!> \param ri_rs_kp RI-RS k-point data: basis sets, cell, k mesh, RI-RS grid (ri_rs) and para_env
!> \param Z_lP_q Z(q) of the solved q points owned in para_env, MOD(q,P), in the order of local_index_of_q
!> \param chi_z_adjoint R(q) of the same q points from compute_chi_z_adjoint
!> \param Z_lP_zero Z(q=0) in the columns 2, 3, ... of Z_lP_zero(:, :, 1)
!> \param chi_z_adjoint_zero R(q=0) of chi_zero_adjoint_without_mesh_point, allocated on even k
!>        meshes
!> \param dE_dR dE/dR_A, indexed (Cartesian direction, atom), summed over all ranks on return
!> \param virial adds -dE/dε (CP2K convention of pv_virial)
! **************************************************************************************************
   SUBROUTINE forces_stress_from_fit_coefficients(ri_rs_kp, Z_lP_q, chi_z_adjoint, Z_lP_zero, &
                                                  chi_z_adjoint_zero, dE_dR, virial)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(IN)           :: Z_lP_q(:, :, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(INOUT)       :: chi_z_adjoint(:, :, :)
      COMPLEX(KIND=dp), INTENT(IN)                       :: Z_lP_zero(:, :, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(INOUT)       :: chi_z_adjoint_zero(:, :)
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'forces_stress_from_fit_coefficients'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: B_and_zero, B_lP_q, B_lP_zero, Z_and_zero
      INTEGER                                            :: handle, iq, n_owned_q, n_q, nkp
      INTEGER, ALLOCATABLE :: active_cells(:), cells_d(:, :), cells_D_llp(:, :), &
         index_of_minus_q(:), owned_q(:), row_start(:, :), rows_of(:), value_start(:, :), &
         weighted_q(:)
      REAL(KIND=dp)                                      :: virial_local(3, 3)
      REAL(KIND=dp), ALLOCATABLE                         :: ao_gradients(:, :), ao_values(:), &
                                                            dE_dR_local(:, :), Y_rows(:)

      CALL timeset(routineN, handle)

      nkp = ri_rs_kp%nkp
      CALL q_points_with_partners(ri_rs_kp, index_of_minus_q, owned_q)
      n_q = SIZE(index_of_minus_q)
      ALLOCATE (weighted_q, SOURCE=PACK([(iq, iq=1, n_q)], [(index_of_minus_q(iq) >= iq, iq=1, n_q)]))
      CPASSERT(SUM(MERGE(2, 1, index_of_minus_q(weighted_q) > weighted_q)) == n_q)

      CALL solve_adjoint_Z_lP_q(ri_rs_kp, ri_rs_kp%ri_rs%grid_points, ri_rs_kp%local_index_of_q, &
                                chi_z_adjoint, B_lP_q, chi_z_adjoint_zero, B_lP_zero)
      n_owned_q = SIZE(owned_q)
      IF (n_owned_q > SIZE(Z_lP_q, 3)) THEN
         ! The owner of the q point N_k + 1 appends Z(0) and B(0) to those of its mesh points
         ALLOCATE (Z_and_zero(SIZE(Z_lP_q, 1), SIZE(Z_lP_q, 2), n_owned_q), &
                   B_and_zero(SIZE(Z_lP_q, 1), SIZE(Z_lP_q, 2), n_owned_q))
         Z_and_zero(:, :, 1:SIZE(Z_lP_q, 3)) = Z_lP_q
         Z_and_zero(:, :, n_owned_q) = Z_lP_zero(:, 2:, 1)
         B_and_zero(:, :, 1:SIZE(Z_lP_q, 3)) = B_lP_q
         B_and_zero(:, :, n_owned_q) = B_lP_zero(:, :, 1)
         CALL MOVE_ALLOC(B_and_zero, B_lP_q)
         CALL Y_q_on_owned_rows(ri_rs_kp, B_lP_q, Z_and_zero, owned_q, weighted_q, Y_rows)
         DEALLOCATE (Z_and_zero)
      ELSE
         CALL Y_q_on_owned_rows(ri_rs_kp, B_lP_q, Z_lP_q, owned_q, weighted_q, Y_rows)
      END IF

      CALL image_cells_with_ao_values(ri_rs_kp, active_cells)
      CALL cell_differences(ri_rs_kp%ao_image_cells(:, active_cells), &
                            ri_rs_kp%ao_image_cells(:, active_cells), cells_D_llp)

      ALLOCATE (dE_dR_local(3, ri_rs_kp%ri_rs%n_atom), SOURCE=0.0_dp)
      virial_local(:, :) = 0.0_dp
      CALL forces_stress_from_D_llp(ri_rs_kp, active_cells, cells_D_llp, Y_rows, weighted_q, &
                                    index_of_minus_q, &
                                    -2.0_dp/REAL(nkp, dp), dE_dR_local, virial_local)
      DEALLOCATE (Y_rows)
      CALL cells_R_of_d_lP(ri_rs_kp, ri_rs_kp%ri_rs%grid_points, cells_d)
      IF (ri_rs_kp%ri_rs%d_lP_by_quadrature) THEN
         CALL forces_stress_from_d_lP_quadrature(ri_rs_kp, active_cells, cells_d, B_lP_q, owned_q, &
                                                 weighted_q, &
                                                 index_of_minus_q, 2.0_dp/REAL(nkp, dp), dE_dR_local, &
                                                 virial_local)
      ELSE
         ! The analytic evaluation pairs the rows of any two atom images: AO values of all rows on
         ! every rank
         CALL ao_values_on_nonzero_rows(ri_rs_kp, active_cells, 1, ri_rs_kp%ri_rs%n_grid_points, &
                                        row_start, rows_of, value_start, ao_values, ao_gradients)
         CALL forces_stress_from_d_lP_analytic(ri_rs_kp, active_cells, row_start, rows_of, &
                                               value_start, &
                                               ao_values, ao_gradients, cells_d, B_lP_q, owned_q, &
                                               weighted_q, index_of_minus_q, 2.0_dp/REAL(nkp, dp), &
                                               dE_dR_local, &
                                               virial_local)
         DEALLOCATE (ao_values, ao_gradients)
      END IF
      CALL ri_rs_kp%ri_rs%para_env%sum(dE_dR_local)
      dE_dR(:, :) = dE_dR + dE_dR_local
      CALL ri_rs_kp%ri_rs%para_env%sum(virial_local)
      virial(:, :) = virial + virial_local

      DEALLOCATE (dE_dR_local, chi_z_adjoint)
      IF (ALLOCATED(chi_z_adjoint_zero)) DEALLOCATE (chi_z_adjoint_zero)

      CALL timestop(handle)

   END SUBROUTINE forces_stress_from_fit_coefficients

! **************************************************************************************************
!> \brief Adds (1/N_k) Σ_q Tr[Γ^M(q) dM(q) + Γ^V(q) dV_rec(q)] with Γ^M(q), Γ^V(q) from
!>        metric_coulomb_adjoint. M(q) = Σ_R p(q,R) M(R) with M_PQ(R) = (P 0|erfc(ωr)/r|Q R) of
!>        ri_2c_integrals_of_all_cells gives Σ_R Σ_PQ Γ̃_PQ(R) dM_PQ(R), Γ̃(R) = Re Σ_q w_q Γ^M(q)* p(q,R);
!>        V_rec is the reciprocal Ewald part of add_ewald_reciprocal. With AUTO_RI, M(q) = Uᵀ
!>        M_ref(q) U of the reference RI basis and the fixed contraction U, so the integrals are
!>        differentiated in the reference basis with Γ_ref(q) = U Γ(q) Uᵀ. On even k meshes Γ^M(0)
!>        of the charge neutralisation is the q point N_k + 1 with w_q = 1 and p = 1.
!> \param ri_rs_kp RI-RS k-point data: basis sets, cell, k mesh, RI-RS grid (ri_rs) and para_env
!> \param qs_env Quickstep environment
!> \param gamma_M Γ^M(q) of the solved q points owned in para_env, MOD(q,P), in the order of local_index_of_q
!> \param gamma_V Γ^V(q), same layout
!> \param dE_dR dE/dR_A, indexed (Cartesian direction, atom), summed over all ranks on return
!> \param virial adds -dE/dε (CP2K convention of pv_virial)
!> \param scale_coulomb a of the interaction v(r) = a/r + b erf(ω r)/r (default 1, Coulomb):
!>        V(q) = a (M(q) + V_rec(q)) + b V_rec^erf(q), so Γ^M gets a Γ^V instead of Γ^V
!> \param scale_long_range b (default 0)
!> \param omega_long_range ω
! **************************************************************************************************
   SUBROUTINE forces_stress_from_metric_and_coulomb(ri_rs_kp, qs_env, gamma_M, gamma_V, dE_dR, &
                                                    virial, scale_coulomb, scale_long_range, &
                                                    omega_long_range)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(qs_environment_type), POINTER                 :: qs_env
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(INOUT)       :: gamma_M(:, :, :), gamma_V(:, :, :)
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: scale_coulomb, scale_long_range, &
                                                            omega_long_range

      CHARACTER(LEN=*), PARAMETER :: routineN = 'forces_stress_from_metric_and_coulomb'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: gamma_M_ref(:, :, :), &
                                                            gamma_times_U(:, :), &
                                                            gamma_V_ref(:, :, :), U_Pp(:, :)
      INTEGER                                            :: batch_end, batch_start, first_cell, &
                                                            handle, i_cell, i_q, n_batch, &
                                                            n_metric_cells, n_owned_q, n_ri_ref, &
                                                            nkp
      INTEGER, ALLOCATABLE                               :: index_of_minus_q(:), metric_cells(:, :), &
                                                            owned_q(:)
      REAL(KIND=dp)                                      :: a_coulomb, available_GB, b_long_range, &
                                                            virial_local(3, 3)
      REAL(KIND=dp), ALLOCATABLE                         :: dE_dR_local(:, :), &
                                                            gamma_lattice(:, :, :), q_weights(:)
      TYPE(cp_fm_type), ALLOCATABLE                      :: fm_metric(:)

      CALL timeset(routineN, handle)

      a_coulomb = 1.0_dp
      b_long_range = 0.0_dp
      IF (PRESENT(scale_coulomb)) a_coulomb = scale_coulomb
      IF (PRESENT(scale_long_range)) b_long_range = scale_long_range

      nkp = ri_rs_kp%nkp
      CALL q_points_with_partners(ri_rs_kp, index_of_minus_q, owned_q)
      n_owned_q = SIZE(owned_q)
      CPASSERT(n_owned_q == SIZE(gamma_M, 3))
      ALLOCATE (q_weights, SOURCE=MERGE(2.0_dp, 1.0_dp, index_of_minus_q(owned_q) > owned_q))

      IF (ri_rs_kp%auto_ri%enabled) THEN
         CALL auto_ri_contraction_of_all_atoms(ri_rs_kp%auto_ri, U_Pp)
         ALLOCATE (gamma_M_ref(SIZE(U_Pp, 1), SIZE(U_Pp, 1), n_owned_q), &
                   gamma_V_ref(SIZE(U_Pp, 1), SIZE(U_Pp, 1), n_owned_q))
         ! U Γ Uᵀ
         n_ri_ref = SIZE(U_Pp, 1)
         ALLOCATE (gamma_times_U(ri_rs_kp%n_RI, n_ri_ref))
         DO i_q = 1, n_owned_q
            CALL ZGEMM("N", "T", ri_rs_kp%n_RI, n_ri_ref, ri_rs_kp%n_RI, z_one, gamma_M(:, :, i_q), &
                       ri_rs_kp%n_RI, U_Pp, n_ri_ref, z_zero, gamma_times_U, ri_rs_kp%n_RI)
            CALL ZGEMM("N", "N", n_ri_ref, n_ri_ref, ri_rs_kp%n_RI, z_one, U_Pp, n_ri_ref, &
                       gamma_times_U, ri_rs_kp%n_RI, z_zero, gamma_M_ref(:, :, i_q), n_ri_ref)
            CALL ZGEMM("N", "T", ri_rs_kp%n_RI, n_ri_ref, ri_rs_kp%n_RI, z_one, gamma_V(:, :, i_q), &
                       ri_rs_kp%n_RI, U_Pp, n_ri_ref, z_zero, gamma_times_U, ri_rs_kp%n_RI)
            CALL ZGEMM("N", "N", n_ri_ref, n_ri_ref, ri_rs_kp%n_RI, z_one, U_Pp, n_ri_ref, &
                       gamma_times_U, ri_rs_kp%n_RI, z_zero, gamma_V_ref(:, :, i_q), n_ri_ref)
         END DO
         DEALLOCATE (gamma_times_U)
      ELSE
         ALLOCATE (gamma_M_ref, SOURCE=gamma_M)
         ALLOCATE (gamma_V_ref, SOURCE=gamma_V)
      END IF
      ! ∂V(q)/∂M(q) = a
      IF (a_coulomb /= 1.0_dp) gamma_M_ref(:, :, :) = gamma_M_ref + (a_coulomb - 1.0_dp)*gamma_V_ref

      CALL ri_2c_integrals_of_all_cells(fm_metric, metric_cells, ri_rs_kp%ri_rs%ri_metric, 0.0_dp, qs_env, &
                                        ri_rs_kp%ri_rs%basis_set_RI, &
                                        ri_rs_kp%ri_matrix_struct, ri_rs_kp%auto_ri%enabled)
      DO i_cell = 1, SIZE(fm_metric)
         CALL cp_fm_release(fm_metric(i_cell))
      END DO
      DEALLOCATE (fm_metric)
      ALLOCATE (dE_dR_local(3, ri_rs_kp%ri_rs%n_atom), SOURCE=0.0_dp)
      virial_local(:, :) = 0.0_dp
      ! Γ^M on the lattice for batches of cells: every rank holds the matrices of all cells of a
      ! batch before the ranks receive their cells, and the batch is the number of cells that fits
      ! into the memory share of a rank; the reduce-scatter of a batch counts its elements in a
      ! default integer (MoO3 on two 1.5 TB nodes: 2.7E9)
      CALL mp_mem_avail_per_rank_GB(ri_rs_kp%ri_rs%para_env, available_GB)
      n_metric_cells = SIZE(metric_cells, 2)
      n_ri_ref = SIZE(gamma_M_ref, 1)
      n_batch = MAX(1, MIN(n_metric_cells, &
                           INT(lattice_batch_share*available_GB*1.0E9_dp/ &
                               (8.0_dp*REAL(n_ri_ref, dp)**2)), &
                           INT(HUGE(0)/INT(n_ri_ref, int_8)**2)))
      DO batch_start = 1, n_metric_cells, n_batch
         batch_end = MIN(batch_start + n_batch - 1, n_metric_cells)
         CALL q_to_lattice_adjoint(ri_rs_kp, gamma_M_ref, owned_q, q_weights, &
                                   metric_cells(:, batch_start:batch_end), gamma_lattice, &
                                   first_cell)
         CALL forces_stress_from_metric_lattice_sum(ri_rs_kp, metric_cells(:, &
                                                                           batch_start:batch_end), &
                                                    gamma_lattice, first_cell, 1.0_dp/REAL(nkp, &
                                                                                           dp), &
                                                    dE_dR_local, virial_local)
         DEALLOCATE (gamma_lattice)
      END DO
      IF (a_coulomb /= 0.0_dp) THEN
         CALL ewald_reciprocal_forces_stress(gamma_V_ref, qs_env, ri_rs_kp%qpoints, 'RI_AUX', &
                                             ri_rs_kp%ri_rs%ri_metric%omega, owned_q, &
                                             a_coulomb*q_weights/REAL(nkp, dp), &
                                             dE_dR_local, virial_local)
      END IF
      ! b erf(ω r)/r
      IF (b_long_range /= 0.0_dp) THEN
         CALL ewald_reciprocal_forces_stress(gamma_V_ref, qs_env, ri_rs_kp%qpoints, 'RI_AUX', &
                                             omega_long_range, owned_q, &
                                             b_long_range*q_weights/REAL(nkp, dp), &
                                             dE_dR_local, virial_local, &
                                             without_q_plus_G_zero=.TRUE.)
      END IF
      CALL ri_rs_kp%ri_rs%para_env%sum(dE_dR_local)
      dE_dR(:, :) = dE_dR + dE_dR_local
      CALL ri_rs_kp%ri_rs%para_env%sum(virial_local)
      virial(:, :) = virial + virial_local
      DEALLOCATE (dE_dR_local, gamma_M, gamma_V)

      CALL timestop(handle)

   END SUBROUTINE forces_stress_from_metric_and_coulomb

! **************************************************************************************************
!> \brief q points of the energy sums and the q points this rank owns. Every q with
!>        index_of_minus_q(q) > q stands for itself and -q, which contributes the complex conjugate
!>        (w_q = 2); q = -q has w_q = 1. On even k meshes q = 0 is not a mesh point and is the extra
!>        q point N_k + 1 (charge neutralisation of χ), with partner N_k + 1.
!> \param ri_rs_kp k mesh, index_of_minus_q of the mesh points and para_env
!> \param index_of_minus_q index of -q of every q point, including the extra q = 0 point
!> \param owned_q q points with index_of_minus_q(q) >= q owned by this rank, MOD(q,P)
! **************************************************************************************************
   SUBROUTINE q_points_with_partners(ri_rs_kp, index_of_minus_q, owned_q)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: index_of_minus_q(:), owned_q(:)

      INTEGER                                            :: iq, n_q, nkp

      nkp = ri_rs_kp%nkp
      n_q = nkp + MERGE(1, 0, ri_rs_kp%iq_zero == 0)
      ALLOCATE (index_of_minus_q(n_q))
      index_of_minus_q(1:nkp) = ri_rs_kp%index_of_minus_q
      IF (n_q > nkp) index_of_minus_q(n_q) = n_q
      ALLOCATE (owned_q, SOURCE=PACK([(iq, iq=1, n_q)], &
                                     [(MODULO(iq, ri_rs_kp%ri_rs%para_env%num_pe) == ri_rs_kp% &
                                       ri_rs%para_env%mepos &
                                       .AND. index_of_minus_q(iq) >= iq, iq=1, n_q)]))

   END SUBROUTINE q_points_with_partners

! **************************************************************************************************
!> \brief Adds prefactor Σ_R Σ_PQ Γ̃_PQ(R) dM_PQ(R), M_PQ(R) = (P 0|erfc(ωr)/r|Q R) in the RI basis
!>        of basis_set_RI (the reference basis with AUTO_RI), with d/dR_(A_P) = -d/dR_(A_Q) from the
!>        derivative integrals of the first centre. Every rank takes the cells of its part of
!>        gamma_lattice.
!> \param ri_rs_kp RI-RS k-point data: basis sets, cell, k mesh, RI-RS grid (ri_rs) and para_env
!> \param cells cells R of M(R)
!> \param gamma_lattice Γ̃(R) of the cells first_cell, first_cell + 1, ... of this rank, indexed (P,
!>        Q, R)
!> \param first_cell index in cells of the first cell of gamma_lattice
!> \param prefactor factor in front of the sum
!> \param dE_dR dE/dR_A of this rank, indexed (Cartesian direction, atom); the term is added
!> \param virial -dE/dε (CP2K convention of pv_virial) is added
! **************************************************************************************************
   SUBROUTINE forces_stress_from_metric_lattice_sum(ri_rs_kp, cells, gamma_lattice, first_cell, &
                                                    prefactor, dE_dR, &
                                                    virial)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      INTEGER, INTENT(IN)                                :: cells(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: gamma_lattice(:, :, :)
      INTEGER, INTENT(IN)                                :: first_cell
      REAL(KIND=dp), INTENT(IN)                          :: prefactor
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'forces_stress_from_metric_lattice_sum'

      INTEGER :: a, b, first_P, first_P_set, first_Q, first_Q_set, handle, i_atom, i_cell, i_xyz, &
         iset, jset, last_P_set, last_Q_set, ncoi, ncoj, nseti, nsetj, sgfi, sgfj
      INTEGER, DIMENSION(:), POINTER                     :: lmax_i, lmax_j, lmin_i, lmin_j, npgfi, &
                                                            npgfj, nsgfi, nsgfj
      INTEGER, DIMENSION(:, :), POINTER                  :: first_sgf_i, first_sgf_j
      REAL(KIND=dp)                                      :: term(3)
      REAL(KIND=dp), ALLOCATABLE                         :: contracted(:, :), derivatives(:, :, :)
      REAL(KIND=dp), DIMENSION(3)                        :: ra, rb
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: rpgf_i, rpgf_j, sphi_i, sphi_j, zeti, &
                                                            zetj
      TYPE(coulomb_integral_context_type)                :: context
      TYPE(gto_basis_set_type), POINTER                  :: basis_a, basis_b

      CALL timeset(routineN, handle)

      CALL coulomb_integral_init(context, &
                                 max_am_2c=MAXVAL([(basis_lmax(ri_rs_kp, a), a=1, &
                                                    ri_rs_kp%ri_rs%n_atom)]), &
                                 derivative_order=1, library=library_libint)
      DO a = 1, ri_rs_kp%ri_rs%n_atom
         basis_a => ri_rs_kp%ri_rs%basis_set_RI(ri_rs_kp%ri_rs%particle_set(a)%atomic_kind% &
                                                kind_number)% &
                    gto_basis_set
         CALL get_gto_basis_set(basis_a, first_sgf=first_sgf_i, lmax=lmax_i, lmin=lmin_i, &
                                npgf=npgfi, nset=nseti, nsgf_set=nsgfi, pgf_radius=rpgf_i, &
                                sphi=sphi_i, zet=zeti)
         first_P = 1 + SUM([(nsgf_ri(ri_rs_kp, i_atom), i_atom=1, a - 1)])
         ra = pbc(ri_rs_kp%ri_rs%particle_set(a)%r, ri_rs_kp%ri_rs%cell)
         DO b = 1, ri_rs_kp%ri_rs%n_atom
            basis_b => ri_rs_kp%ri_rs%basis_set_RI(ri_rs_kp%ri_rs%particle_set(b)%atomic_kind% &
                                                   kind_number)% &
                       gto_basis_set
            CALL get_gto_basis_set(basis_b, first_sgf=first_sgf_j, lmax=lmax_j, lmin=lmin_j, &
                                   npgf=npgfj, nset=nsetj, nsgf_set=nsgfj, pgf_radius=rpgf_j, &
                                   sphi=sphi_j, zet=zetj)
            first_Q = 1 + SUM([(nsgf_ri(ri_rs_kp, i_atom), i_atom=1, b - 1)])
            DO i_cell = first_cell, first_cell + SIZE(gamma_lattice, 3) - 1
               rb = pbc(ri_rs_kp%ri_rs%particle_set(b)%r, ri_rs_kp%ri_rs%cell) + &
                    MATMUL(ri_rs_kp%ri_rs%cell%hmat, REAL(cells(:, i_cell), dp))
               IF (a == b .AND. ALL(cells(:, i_cell) == 0)) CYCLE
               DO iset = 1, nseti
                  ncoi = npgfi(iset)*ncoset(lmax_i(iset))
                  sgfi = first_sgf_i(1, iset)
                  ! RI functions P and Q of the two sets in Γ̃(R)
                  first_P_set = first_P + sgfi - 1
                  last_P_set = first_P_set + nsgfi(iset) - 1
                  DO jset = 1, nsetj
                     ncoj = npgfj(jset)*ncoset(lmax_j(jset))
                     sgfj = first_sgf_j(1, jset)
                     first_Q_set = first_Q + sgfj - 1
                     last_Q_set = first_Q_set + nsgfj(jset) - 1
                     ALLOCATE (derivatives(ncoi, ncoj, 3), contracted(nsgfi(iset), nsgfj(jset)))
                     derivatives = 0.0_dp
                     CALL compute_coulomb_2c_derivs(derivatives, lmin_i(iset), lmax_i(iset), &
                                                    npgfi(iset), zeti(:, iset), rpgf_i(:, iset), &
                                                    ra, lmin_j(jset), lmax_j(jset), npgfj(jset), &
                                                    zetj(:, jset), rpgf_j(:, jset), rb, &
                                                    NORM2(rb - ra), context, &
                                                    ri_rs_kp%ri_rs%ri_metric)
                     DO i_xyz = 1, 3
                        contracted = 0.0_dp
                        CALL ab_contract(contracted, derivatives(:, :, i_xyz), sphi_i(:, sgfi:), &
                                         sphi_j(:, sgfj:), ncoi, ncoj, nsgfi(iset), nsgfj(jset))
                        term(i_xyz) = prefactor* &
                                      SUM(contracted*gamma_lattice(first_P_set:last_P_set, &
                                                                   first_Q_set:last_Q_set, &
                                                                   i_cell - first_cell + 1))
                     END DO
                     dE_dR(:, a) = dE_dR(:, a) + term
                     dE_dR(:, b) = dE_dR(:, b) - term
                     CALL add_virial(virial, term, ra - rb)
                     DEALLOCATE (derivatives, contracted)
                  END DO
               END DO
            END DO
         END DO
      END DO
      CALL coulomb_integral_cleanup(context)

      CALL timestop(handle)

   END SUBROUTINE forces_stress_from_metric_lattice_sum

! **************************************************************************************************
!> \brief Largest angular momentum of the RI basis of an atom.
!> \param ri_rs_kp RI-RS k-point data: basis sets, cell, k mesh, RI-RS grid (ri_rs) and para_env
!> \param atom index of the atom
!> \return largest angular momentum quantum number of the RI basis functions of the atom
! **************************************************************************************************
   INTEGER FUNCTION basis_lmax(ri_rs_kp, atom)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      INTEGER, INTENT(IN)                                :: atom

      INTEGER, DIMENSION(:), POINTER                     :: lmax

      CALL get_gto_basis_set(ri_rs_kp%ri_rs%basis_set_RI( &
                             ri_rs_kp%ri_rs%particle_set(atom)%atomic_kind%kind_number)%gto_basis_set, &
                             lmax=lmax)
      basis_lmax = MAXVAL(lmax)

   END FUNCTION basis_lmax

! **************************************************************************************************
!> \brief virial -= term ⊗ separation: -dE/dε of a force term along the relative position of its
!>        centres.
!> \param virial -dE/dε, indexed (Cartesian direction of the term, Cartesian direction of the
!>        separation)
!> \param term dE/dR of the first centre, its negative acting on the second centre
!> \param separation position of the first centre minus the position of the second centre [bohr]
! **************************************************************************************************
   PURE SUBROUTINE add_virial(virial, term, separation)
      REAL(KIND=dp), INTENT(INOUT)                       :: virial(3, 3)
      REAL(KIND=dp), INTENT(IN)                          :: term(3), separation(3)

      INTEGER                                            :: i

      DO i = 1, 3
         virial(:, i) = virial(:, i) - term(:)*separation(i)
      END DO

   END SUBROUTINE add_virial

! **************************************************************************************************
!> \brief Position of the atom a grid point moves with under strain, r_l minus its fixed offset.
!> \param ri_rs_kp RI-RS k-point data: basis sets, cell, k mesh, RI-RS grid (ri_rs) and para_env
!> \param l index of the RI-RS grid point
!> \return position of that atom, r_l - s_l [bohr]
! **************************************************************************************************
   PURE FUNCTION grid_atom_position(ri_rs_kp, l) RESULT(position)
      TYPE(ri_rs_kp_type), INTENT(IN)                    :: ri_rs_kp
      INTEGER, INTENT(IN)                                :: l
      REAL(KIND=dp)                                      :: position(3)

      position(:) = ri_rs_kp%ri_rs%grid_points(:, l) - ri_rs_kp%ri_rs%grid_point_offset(:, l)

   END FUNCTION grid_atom_position

! **************************************************************************************************
!> \brief Position of atom a in image cell R, as in ao_image_values_on_grid and the integral blocks.
!> \param ri_rs_kp RI-RS k-point data: basis sets, cell, k mesh, RI-RS grid (ri_rs) and para_env
!> \param a index of the atom
!> \param cell integer cell vector R
!> \return position of the atom wrapped into the cell plus the lattice vector of R [bohr]
! **************************************************************************************************
   FUNCTION image_position(ri_rs_kp, a, cell) RESULT(position)
      TYPE(ri_rs_kp_type), INTENT(IN)                    :: ri_rs_kp
      INTEGER, INTENT(IN)                                :: a, cell(3)
      REAL(KIND=dp)                                      :: position(3)

      position(:) = pbc(ri_rs_kp%ri_rs%particle_set(a)%r, ri_rs_kp%ri_rs%cell) + &
                    MATMUL(ri_rs_kp%ri_rs%cell%hmat, REAL(cell, dp))

   END FUNCTION image_position

! **************************************************************************************************
!> \brief lattice(:, :, c) = Re Σ_q w_q values(q)* p(q, T_c), summed over all ranks, with the
!>        phases p of cell_to_k_transform; the transform F(q) = Σ_T p(q, T) F(T) then gives
!>        Re Σ_q w_q values(q)* dF(q) = Σ_T Σ lattice(T) dF(T) for real dF(T). The cells are
!>        distributed over the ranks in consecutive ranges (rows_of_rank); every rank receives
!>        the sum for its cells only.
!> \param ri_rs_kp RI-RS k-point data: basis sets, cell, k mesh, RI-RS grid (ri_rs) and para_env
!> \param values_q values(q) of the owned q points
!> \param owned_q indices of the owned q points; N_k + 1 is q = 0 on shifted q meshes
!> \param q_weights w_q of the owned q points
!> \param cells integer cell vectors T, indexed (3, cell)
!> \param lattice result for the cells of this rank, indexed as values_q with the cell as last index
!> \param first_cell lattice(:, :, k) belongs to cell first_cell + k - 1
! **************************************************************************************************
   SUBROUTINE q_to_lattice_adjoint(ri_rs_kp, values_q, owned_q, q_weights, cells, lattice, &
                                   first_cell)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      COMPLEX(KIND=dp), INTENT(IN)                       :: values_q(:, :, :)
      INTEGER, INTENT(IN)                                :: owned_q(:)
      REAL(KIND=dp), INTENT(IN)                          :: q_weights(:)
      INTEGER, INTENT(IN)                                :: cells(:, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: lattice(:, :, :)
      INTEGER, INTENT(OUT)                               :: first_cell

      COMPLEX(KIND=dp), ALLOCATABLE                      :: phases(:, :)
      INTEGER                                            :: high, i_cell, i_q, i_rank, last_cell, &
                                                            low, n_cell
      INTEGER, ALLOCATABLE                               :: counts(:)
      REAL(KIND=dp), ALLOCATABLE                         :: received(:)
      REAL(KIND=dp), ALLOCATABLE, TARGET                 :: lattice_all(:, :, :)
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: lattice_cells

      n_cell = SIZE(cells, 2)
      ALLOCATE (lattice_all(SIZE(values_q, 1), SIZE(values_q, 2), n_cell), SOURCE=0.0_dp)
      IF (SIZE(owned_q) > 0) THEN
         CALL cell_phases_of_q(ri_rs_kp, owned_q, cells, phases)
         DO i_q = 1, SIZE(owned_q)
            DO i_cell = 1, n_cell
               lattice_all(:, :, i_cell) = lattice_all(:, :, i_cell) + &
                                           q_weights(i_q)* &
                                           REAL(CONJG(values_q(:, :, i_q))*phases(i_cell, i_q), dp)
            END DO
         END DO
      END IF
      ALLOCATE (counts(ri_rs_kp%ri_rs%para_env%num_pe))
      DO i_rank = 0, ri_rs_kp%ri_rs%para_env%num_pe - 1
         CALL rows_of_rank(n_cell, i_rank, ri_rs_kp%ri_rs%para_env%num_pe, low, high)
         counts(i_rank + 1) = SIZE(values_q, 1)*SIZE(values_q, 2)*MAX(0, high - low + 1)
      END DO
      CALL rows_of_rank(n_cell, ri_rs_kp%ri_rs%para_env%mepos, ri_rs_kp%ri_rs%para_env%num_pe, &
                        first_cell, &
                        last_cell)
      ALLOCATE (received(MAX(1, counts(ri_rs_kp%ri_rs%para_env%mepos + 1))))
      ! one column: the serial branch of sum_scatter copies only the first column of the send buffer
      lattice_cells(1:SIZE(lattice_all), 1:1) => lattice_all
      CALL ri_rs_kp%ri_rs%para_env%sum_scatter(lattice_cells, received, counts)
      ALLOCATE (lattice(SIZE(values_q, 1), SIZE(values_q, 2), MAX(0, last_cell - first_cell + 1)))
      lattice(:, :, :) = RESHAPE(received(1:SIZE(lattice)), SHAPE(lattice))

   END SUBROUTINE q_to_lattice_adjoint

! **************************************************************************************************
!> \brief Adds prefactor Σ_Δ Σ_ll' Ỹ_ll'(Δ) d(D_ll'(Δ)) for D_ll'(Δ) = (g_ll'(Δ))², g_ll'(Δ) =
!>        Σ_(R-R'=Δ) Σ_μ ϕ_μ^R(r_l) ϕ_μ^R'(r_l'), and dϕ_μ^R(r_l)/dR_X = (δ_X,A_l - δ_X,A_μ)
!>        ∇ϕ_μ^R(r_l), with Ỹ(Δ) = Re Σ_q w_q Y(q)* p(q,Δ). Like D_ll'(Δ) in the energy, the rows l
!>        are distributed over the ranks (rows_of_rank); every rank holds the AO values of its
!>        rows l, evaluates those of all rows l' for one image R' at a time and forms Ỹ(Δ) and g(Δ)
!>        of its rows for a batch of translations Δ whose size follows from the free memory.
!> \param ri_rs_kp RI-RS k-point data: basis sets, cell, k mesh, RI-RS grid (ri_rs) and para_env
!> \param active_cells image cells R with nonzero AO values on the grid
!> \param cells_D translations Δ = R - R' of D_ll'(Δ)
!> \param Y_rows Y(q) of the weighted q on the rows of this rank, see Y_q_on_owned_rows
!> \param weighted_q ascending indices of all q points with w_q > 0 (index_of_minus_q(q) >= q); N_k + 1 is
!>        q = 0 on shifted q meshes
!> \param index_of_minus_q index of -q of every q point
!> \param prefactor factor in front of the sum
!> \param dE_dR dE/dR_A of this rank, indexed (Cartesian direction, atom); the term is added
!> \param virial -dE/dε (CP2K convention of pv_virial) is added
! **************************************************************************************************
   SUBROUTINE forces_stress_from_D_llp(ri_rs_kp, active_cells, cells_D, Y_rows, weighted_q, &
                                       index_of_minus_q, prefactor, &
                                       dE_dR, virial)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      INTEGER, INTENT(IN)                                :: active_cells(:), cells_D(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: Y_rows(:)
      INTEGER, INTENT(IN)                                :: weighted_q(:), index_of_minus_q(:)
      REAL(KIND=dp), INTENT(IN)                          :: prefactor
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'forces_stress_from_D_llp'

      INTEGER :: a, atom_l, D_lower(3), first_i, first_j, first_l, first_shift, handle, i, &
         i_batch, i_shift, j, k, k_j, l, l_local, last_l, last_shift, n_active_cells, n_ao, &
         n_batch, n_batch_shifts, n_grid, n_local, n_own, n_phase, n_rows_j, n_translations
      INTEGER, ALLOCATABLE :: cell_pair(:, :), D_lookup(:, :, :), row_start(:, :), &
         row_start_j(:, :), rows_of(:), rows_of_j(:), value_start(:, :), value_start_j(:, :)
      REAL(KIND=dp)                                      :: available_GB, position_i(3), &
                                                            position_j(3), term(3), &
                                                            virial_sum(3, 3)
      REAL(KIND=dp), ALLOCATABLE :: ao_gradients(:, :), ao_gradients_j(:, :), ao_values(:), &
         ao_values_j(:), cell_phases(:, :), g_block(:, :), g_lattice(:, :, :), T_first(:, :), &
         T_second(:, :), Y_lattice(:, :, :)
      REAL(KIND=dp) :: dE_dR_sum(3, ri_rs_kp%ri_rs%n_atom)

      CALL timeset(routineN, handle)

      n_grid = ri_rs_kp%ri_rs%n_grid_points
      CALL rows_of_rank(n_grid, ri_rs_kp%ri_rs%para_env%mepos, ri_rs_kp%ri_rs%para_env%num_pe, &
                        first_l, &
                        last_l)
      n_local = last_l - first_l + 1
      n_active_cells = SIZE(active_cells)
      n_translations = SIZE(cells_D, 2)
      ALLOCATE (cell_pair(n_active_cells, n_active_cells))
      CALL cell_lookup_table(cells_D, D_lookup, D_lower)
      DO i = 1, n_active_cells
         DO j = 1, n_active_cells
            cell_pair(i, j) = cell_lookup(D_lookup, D_lower, &
                                          ri_rs_kp%ao_image_cells(:, active_cells(i)) - &
                                          ri_rs_kp%ao_image_cells(:, active_cells(j)))
         END DO
      END DO
      DEALLOCATE (D_lookup)
      CALL ao_values_on_nonzero_rows(ri_rs_kp, active_cells, first_l, last_l, row_start, rows_of, &
                                     value_start, ao_values, ao_gradients)
      CALL weighted_cell_phases(ri_rs_kp, weighted_q, index_of_minus_q, cells_D, cell_phases)
      n_phase = SIZE(cell_phases, 1)
      dE_dR_sum(:, :) = 0.0_dp
      virial_sum(:, :) = 0.0_dp

      ! g(Δ) and Ỹ(Δ) of the rows of this rank for a batch of translations Δ
      CALL mp_mem_avail_per_rank_GB(ri_rs_kp%ri_rs%para_env, available_GB)
      n_batch = MAX(1, MIN(n_translations, &
                           INT(lattice_batch_share*available_GB*1.0E9_dp/ &
                               (16.0_dp*REAL(n_grid, dp)*REAL(MAX(1, n_local), dp)))))
      ! The rows l' of all rows l of this rank are one dimension of the DGEMM with Y_rows
      ! (Y_q_on_owned_rows)
      IF (INT(n_grid, int_8)*INT(n_local, int_8) > INT(HUGE(0), int_8)) THEN
         CALL cp_abort(__LOCATION__, &
                       "RI_RS_RPA forces and stress: the number of RI-RS grid points times the "// &
                       "number of grid points of one MPI rank exceeds 2^31. Use more MPI ranks.")
      END IF
      ALLOCATE (Y_lattice(n_grid, n_local, n_batch), g_lattice(n_grid, n_local, n_batch))
      DO first_shift = 1, n_translations, n_batch
         last_shift = MIN(first_shift + n_batch - 1, n_translations)
         n_batch_shifts = last_shift - first_shift + 1
         IF (n_local == 0) CYCLE
         ! Ỹ_ll'(Δ) = Re Σ_q w_q Y_ll'(q)* p(q,Δ), stored with l' fastest
         CALL dgemm('N', 'N', n_grid*n_local, n_batch_shifts, n_phase, 1.0_dp, Y_rows, &
                    n_grid*n_local, cell_phases(:, first_shift:last_shift), n_phase, 0.0_dp, &
                    Y_lattice, n_grid*n_local)
         ! g_ll'(Δ) of the rows l of this rank; for one image R' the images R have different
         ! shifts Δ = R - R'
         g_lattice(:, :, 1:n_batch_shifts) = 0.0_dp
         DO j = 1, n_active_cells
            IF (.NOT. ANY(cell_pair(:, j) >= first_shift .AND. cell_pair(:, j) <= last_shift)) CYCLE
            CALL ao_values_on_nonzero_rows(ri_rs_kp, active_cells(j:j), 1, n_grid, row_start_j, &
                                           rows_of_j, value_start_j, ao_values_j)
            !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) &
            !$OMP SHARED(ri_rs_kp, n_active_cells, cell_pair, first_shift, last_shift, row_start, &
            !$OMP        rows_of, &
            !$OMP        value_start, ao_values, row_start_j, rows_of_j, value_start_j, &
            !$OMP        ao_values_j, first_l, g_lattice, j) &
            !$OMP PRIVATE(A, i, i_shift, i_batch, k, k_j, l, l_local, n_ao, n_own, n_rows_j, &
            !$OMP        g_block)
            DO i = 1, n_active_cells
               i_shift = cell_pair(i, j)
               IF (i_shift < first_shift .OR. i_shift > last_shift) CYCLE
               i_batch = i_shift - first_shift + 1
               DO a = 1, ri_rs_kp%ri_rs%n_atom
                  n_ao = ri_rs_kp%i_ao_end_from_atom(a) - ri_rs_kp%i_ao_start_from_atom(a) + 1
                  n_own = next_row_start(row_start, a, i) - row_start(a, i)
                  n_rows_j = next_row_start(row_start_j, a, 1) - row_start_j(a, 1)
                  IF (n_own == 0 .OR. n_rows_j == 0) CYCLE
                  ALLOCATE (g_block(n_rows_j, n_own))
                  CALL dgemm('T', 'N', n_rows_j, n_own, n_ao, 1.0_dp, &
                             ao_values_j(value_start_j(a, 1) + 1:), n_ao, &
                             ao_values(value_start(a, i) + 1:), n_ao, 0.0_dp, g_block, n_rows_j)
                  DO k = 1, n_own
                     l_local = rows_of(row_start(a, i) + k - 1) - first_l + 1
                     DO k_j = 1, n_rows_j
                        l = rows_of_j(row_start_j(a, 1) + k_j - 1)
                        g_lattice(l, l_local, i_batch) = g_lattice(l, l_local, i_batch) + &
                                                         g_block(k_j, k)
                     END DO
                  END DO
                  DEALLOCATE (g_block)
               END DO
            END DO
            !$OMP END PARALLEL DO
         END DO
         ! dD(Δ) = 2 g(Δ) dg(Δ)
         g_lattice(:, :, 1:n_batch_shifts) = 2.0_dp*g_lattice(:, :, 1:n_batch_shifts)* &
                                             Y_lattice(:, :, 1:n_batch_shifts)
         DO j = 1, n_active_cells
            IF (.NOT. ANY(cell_pair(:, j) >= first_shift .AND. cell_pair(:, j) <= last_shift)) CYCLE
            CALL ao_values_on_nonzero_rows(ri_rs_kp, active_cells(j:j), 1, n_grid, row_start_j, &
                                           rows_of_j, value_start_j, ao_values_j, ao_gradients_j)
            !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) &
            !$OMP SHARED(ri_rs_kp, active_cells, n_active_cells, cell_pair, first_shift, last_shift, &
            !$OMP        row_start, rows_of, value_start, ao_values, ao_gradients, row_start_j, &
            !$OMP        rows_of_j, value_start_j, ao_values_j, ao_gradients_j, first_l, &
            !$OMP        g_lattice, prefactor, j) &
            !$OMP PRIVATE(A, atom_l, i, i_shift, i_batch, k, k_j, l, l_local, n_ao, n_own, &
            !$OMP        n_rows_j, &
            !$OMP         first_i, first_j, g_block, position_i, position_j, T_first, T_second, &
            !$OMP         term) &
            !$OMP REDUCTION(+:dE_dR_sum, virial_sum)
            DO i = 1, n_active_cells
               i_shift = cell_pair(i, j)
               IF (i_shift < first_shift .OR. i_shift > last_shift) CYCLE
               i_batch = i_shift - first_shift + 1
               DO a = 1, ri_rs_kp%ri_rs%n_atom
                  n_ao = ri_rs_kp%i_ao_end_from_atom(a) - ri_rs_kp%i_ao_start_from_atom(a) + 1
                  n_own = next_row_start(row_start, a, i) - row_start(a, i)
                  n_rows_j = next_row_start(row_start_j, a, 1) - row_start_j(a, 1)
                  IF (n_own == 0 .OR. n_rows_j == 0) CYCLE
                  first_i = value_start(a, i)
                  first_j = value_start_j(a, 1)
                  position_i(:) = image_position(ri_rs_kp, a, &
                                                 ri_rs_kp%ao_image_cells(:, active_cells(i)))
                  position_j(:) = image_position(ri_rs_kp, a, &
                                                 ri_rs_kp%ao_image_cells(:, active_cells(j)))
                  ALLOCATE (g_block(n_rows_j, n_own), T_first(n_ao, n_own), &
                            T_second(n_ao, n_rows_j))
                  DO k = 1, n_own
                     l_local = rows_of(row_start(a, i) + k - 1) - first_l + 1
                     DO k_j = 1, n_rows_j
                        g_block(k_j, k) = g_lattice(rows_of_j(row_start_j(a, 1) + k_j - 1), &
                                                    l_local, i_batch)
                     END DO
                  END DO
                  ! T_first(μ, l) = Σ_l' dD_ll' ϕ_μ^R'(r_l') with the spatial gradient ∇ϕ_μ at r_l
                  ! of image R, T_second(μ, l') = Σ_l dD_ll' ϕ_μ^R(r_l) with the spatial gradient
                  ! ∇ϕ_μ at r_l' of image R'
                  CALL dgemm('N', 'N', n_ao, n_own, n_rows_j, 1.0_dp, ao_values_j(first_j + 1:), &
                             n_ao, g_block, n_rows_j, 0.0_dp, T_first, n_ao)
                  CALL dgemm('N', 'T', n_ao, n_rows_j, n_own, 1.0_dp, ao_values(first_i + 1:), &
                             n_ao, g_block, n_rows_j, 0.0_dp, T_second, n_ao)
                  DO k = 1, n_own
                     l = rows_of(row_start(a, i) + k - 1)
                     atom_l = ri_rs_kp%ri_rs%grid_point_atom(l)
                     term(:) = prefactor*MATMUL(ao_gradients(:, first_i + (k - 1)*n_ao + 1: &
                                                             first_i + k*n_ao), T_first(:, k))
                     dE_dR_sum(:, atom_l) = dE_dR_sum(:, atom_l) + term
                     dE_dR_sum(:, a) = dE_dR_sum(:, a) - term
                     CALL add_virial(virial_sum, term, grid_atom_position(ri_rs_kp, l) - position_i)
                  END DO
                  DO k = 1, n_rows_j
                     l = rows_of_j(row_start_j(a, 1) + k - 1)
                     atom_l = ri_rs_kp%ri_rs%grid_point_atom(l)
                     term(:) = prefactor*MATMUL(ao_gradients_j(:, first_j + (k - 1)*n_ao + 1: &
                                                               first_j + k*n_ao), T_second(:, k))
                     dE_dR_sum(:, atom_l) = dE_dR_sum(:, atom_l) + term
                     dE_dR_sum(:, a) = dE_dR_sum(:, a) - term
                     CALL add_virial(virial_sum, term, grid_atom_position(ri_rs_kp, l) - position_j)
                  END DO
                  DEALLOCATE (g_block, T_first, T_second)
               END DO
            END DO
            !$OMP END PARALLEL DO
         END DO
      END DO
      dE_dR(:, :) = dE_dR + dE_dR_sum
      virial(:, :) = virial + virial_sum
      DEALLOCATE (g_lattice, Y_lattice, cell_phases, cell_pair)

      CALL timestop(handle)

   END SUBROUTINE forces_stress_from_D_llp

! **************************************************************************************************
!> \brief Adds prefactor Σ_T Σ_lP N_k B_lP(T) d(d_lP(T)) for d_lP(T) = Σ_(μR νS) ϕ_μ^R(r_l)
!>        ϕ_ν^S(r_l)
!>        (μR νS|P T), restricted like compute_d_lP_R to the cells T of d(T) and the points |r_l -
!>        R_P - T| <= R_cut(P). The derivative has the AO values at r_l and the three-centre
!>        integrals. By translation, (μR νS|P T) = (μ0 νS'|P T') with S' = S - R, T' = T - R: every
!>        block (a 0, b S'|c T') is contracted at once with all image cells R (segments). As for the
!>        analytic d_lP, the integrals and their derivatives are computed only for the
!>        symmetry-unique blocks of the space group and rotated into the other blocks of their
!>        orbit.
!>
!>        Distribution over the ranks: B(q) is held once per rank group in the reference RI basis.
!>        As in compute_d_lP_R_analytic, the flops of every symmetry-unique block are estimated and
!>        the blocks are dealt to the rank groups with equal flops per rank group. Within a rank
!>        group, every rank holds the sets of the reference RI basis of an equal share of the flops
!>        (the same sets on all atoms of a kind; a set on two ranks is split by the blocks). Every
!>        rank computes the integrals of its sets for the symmetry-unique blocks of its rank group,
!>        rotates them into its own columns and contracts them with B_lp(T) of the rows of the
!>        block, formed from its columns of B(q); nothing is sent.
!> \param ri_rs_kp RI-RS k-point data: basis sets, cell, k mesh, RI-RS grid (ri_rs) and para_env
!> \param active_cells image cells R with nonzero AO values on the grid
!> \param row_start first entry in rows_of of every atom image, indexed (atom a, image cell i)
!>        (ao_values_on_nonzero_rows)
!> \param rows_of grid rows l with nonzero AO values of every atom image, image after image,
!>        ascending within an image, here for all grid rows
!> \param value_start offset in ao_values before the AO values of every atom image, indexed (atom a,
!>        image cell i)
!> \param ao_values ϕ_μ^R(r_l) on the rows of rows_of, n_ao(a) values per row
!> \param ao_gradients ∇ϕ_μ^R(r_l), indexed (Cartesian direction, index of ao_values)
!> \param cells_d cells T of d(T)
!> \param B_lP_q B(q) of the q points owned in para_env, MOD(q,P); deallocated once B(T) of the
!>        columns of this rank is formed (B_lattice_of_own_ri_columns)
!> \param owned_q indices of the q points of B_lP_q, in their order; N_k + 1 is q = 0 on shifted q
!>        meshes
!> \param weighted_q ascending indices of all q points with w_q > 0 (index_of_minus_q(q) >= q); N_k + 1 is
!>        q = 0 on shifted q meshes
!> \param index_of_minus_q index of -q of every q point
!> \param prefactor factor in front of the sum
!> \param dE_dR dE/dR_A of this rank, indexed (Cartesian direction, atom); the term is added
!> \param virial -dE/dε (CP2K convention of pv_virial) is added
! **************************************************************************************************
   SUBROUTINE forces_stress_from_d_lP_analytic(ri_rs_kp, active_cells, row_start, rows_of, &
                                               value_start, &
                                               ao_values, ao_gradients, cells_d, B_lP_q, owned_q, &
                                               weighted_q, index_of_minus_q, prefactor, dE_dR, virial)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      INTEGER, INTENT(IN)                                :: active_cells(:), row_start(:, :), &
                                                            rows_of(:), value_start(:, :)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: ao_values(:), ao_gradients(:, :)
      INTEGER, INTENT(IN)                                :: cells_d(:, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(INOUT)       :: B_lP_q(:, :, :)
      INTEGER, INTENT(IN)                                :: owned_q(:), weighted_q(:), &
                                                            index_of_minus_q(:)
      REAL(KIND=dp), INTENT(IN)                          :: prefactor
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'forces_stress_from_d_lP_analytic'

      INTEGER :: a, b, block(9), c, handle, i, i_pair, i_shift_P, i_unique_block, j, l, &
         max_ao_per_atom, n_active_cells, n_ao, n_block, n_grid, n_owned_unique_blocks, n_pairs, &
         n_ranks_per_rank_group, n_rows, n_segments, n_shifts_nu, n_shifts_P, next_progress, &
         rank_in_rank_group, row, thread, value_offset
      INTEGER(KIND=int_8)                                :: n_done, n_done_now, n_rows_orbit
      INTEGER(KIND=int_8), ALLOCATABLE                   :: owned_unique_block_indices(:), &
                                                            unique_block_indices(:)
      INTEGER, ALLOCATABLE :: active_lookup(:, :, :), block_list(:, :), cells_active(:, :), &
         col_offset(:), d_lookup(:, :, :), largest_first(:), nu_lookup(:, :, :), &
         own_functions(:, :), own_sets(:, :), phase_class(:), position_a(:), position_b(:), &
         segment_image(:, :), segment_n_rows(:), shifts_nu(:, :), shifts_P(:, :)
      INTEGER, DIMENSION(3)                              :: active_lower, d_lower, nu_lower
      LOGICAL, ALLOCATABLE                               :: is_derivative_block(:)
      REAL(KIND=dp)                                      :: center(3), column_GB, pair_center(3), &
                                                            pair_radius, rotation_buffer_GB, &
                                                            start_time, threshold
      REAL(KIND=dp), ALLOCATABLE :: B_lattice(:, :, :), cell_phases(:, :), class_phases(:, :), &
         cutoffs(:), dE_dR_thread(:, :, :), flops(:), kind_flops(:), pair_weight_buffer(:, :), &
         positions_in_rank_group(:), row_max(:), segment_center(:, :), segment_radius(:), &
         set_share(:, :), virial_thread(:, :, :)
      TYPE(analytic_pair_type), ALLOCATABLE              :: pairs(:)
      TYPE(space_group_type)                             :: space_group
      TYPE(three_centre_context_type)                    :: integral_context
      TYPE(three_centre_workspace_type), ALLOCATABLE     :: derivative_workspace(:), &
                                                            integral_workspace(:)

      CALL timeset(routineN, handle)

      CPASSERT(ALLOCATED(ri_rs_kp%d_lP_derivative_blocks))
      CALL compute_d_lP_cutoffs(ri_rs_kp, cutoffs)
      ! ALLOCATE with SOURCE= of a vector-subscripted section gives lower bounds 0 with gfortran 14
      n_active_cells = SIZE(active_cells)
      ALLOCATE (cells_active(3, n_active_cells))
      cells_active(:, :) = ri_rs_kp%ao_image_cells(:, active_cells)
      CALL cell_lookup_table(cells_active, active_lookup, active_lower)
      CALL cell_lookup_table(cells_d, d_lookup, d_lower)
      ! S' = S - R between image cells, T' = T - R from an image cell to a cell of d(T)
      CALL cell_differences(cells_active, cells_active, shifts_nu)
      CALL cell_lookup_table(shifts_nu, nu_lookup, nu_lower)
      CALL cell_differences(cells_d, cells_active, shifts_P)
      n_shifts_nu = SIZE(shifts_nu, 2)
      n_shifts_P = SIZE(shifts_P, 2)
      CALL crystal_space_group(ri_rs_kp, cells_d, space_group)
      CALL weighted_cell_phases(ri_rs_kp, weighted_q, index_of_minus_q, cells_d, cell_phases)
      CALL cells_with_equal_phases(cell_phases, phase_class, class_phases)
      DEALLOCATE (cell_phases)
      n_grid = ri_rs_kp%ri_rs%n_grid_points

      ! Pairs (a 0, b S') on every rank, with their segments: the image cells (i, j) of a and b with
      ! shared grid rows and the sphere around these rows, shifted by -R_i into the frame of the
      ! pair. The pairs of this rank list the blocks (c, T') whose RI centre lies within the d_lP
      ! cutoff of a segment sphere.
      n_pairs = ri_rs_kp%ri_rs%n_atom**2*n_shifts_nu
      ALLOCATE (pairs(n_pairs))
      !$OMP PARALLEL DEFAULT(NONE) SHARED(ri_rs_kp, cells_active, active_lookup, active_lower, &
      !$OMP        shifts_nu, shifts_P, row_start, rows_of, n_active_cells, n_grid, n_pairs, &
      !$OMP        n_shifts_nu, n_shifts_P, pairs, cutoffs) PRIVATE(A, b, c, i, i_pair, i_shift_P, &
      !$OMP        j, n_block, n_rows, n_segments, position_a, position_b, segment_image, &
      !$OMP        segment_n_rows, segment_center, segment_radius, block_list, center, &
      !$OMP        pair_center, pair_radius, l, row)
      ALLOCATE (position_a(n_grid), position_b(n_grid), segment_image(2, n_active_cells), &
                segment_n_rows(n_active_cells), segment_center(3, n_active_cells), &
                segment_radius(n_active_cells), block_list(4, ri_rs_kp%ri_rs%n_atom*n_shifts_P))
      !$OMP DO SCHEDULE(DYNAMIC)
      DO i_pair = 1, n_pairs
         a = (i_pair - 1)/(ri_rs_kp%ri_rs%n_atom*n_shifts_nu) + 1
         b = MODULO((i_pair - 1)/n_shifts_nu, ri_rs_kp%ri_rs%n_atom) + 1
         pairs(i_pair)%atom_a = a
         pairs(i_pair)%atom_b = b
         pairs(i_pair)%cell = shifts_nu(:, MODULO(i_pair - 1, n_shifts_nu) + 1)
         n_segments = 0
         DO i = 1, n_active_cells
            j = cell_lookup(active_lookup, active_lower, cells_active(:, i) + pairs(i_pair)%cell)
            IF (j == 0) CYCLE
            CALL intersect_sorted(rows_of(row_start(a, i):next_row_start(row_start, a, i) - 1), &
                                  rows_of(row_start(b, j):next_row_start(row_start, b, j) - 1), &
                                  position_a, position_b, n_rows)
            IF (n_rows == 0) CYCLE
            n_segments = n_segments + 1
            segment_image(:, n_segments) = [i, j]
            segment_n_rows(n_segments) = n_rows
            center(:) = 0.0_dp
            DO l = 1, n_rows
               row = rows_of(row_start(a, i) + position_a(l) - 1)
               center(:) = center + ri_rs_kp%ri_rs%grid_points(:, row)
            END DO
            center(:) = center/REAL(n_rows, dp)
            segment_radius(n_segments) = 0.0_dp
            DO l = 1, n_rows
               row = rows_of(row_start(a, i) + position_a(l) - 1)
               segment_radius(n_segments) = MAX(segment_radius(n_segments), &
                                                NORM2(center - ri_rs_kp%ri_rs%grid_points(:, row)))
            END DO
            segment_center(:, n_segments) = &
               center - MATMUL(ri_rs_kp%ri_rs%cell%hmat, REAL(cells_active(:, i), dp))
         END DO
         pairs(i_pair)%n_seg = n_segments
         IF (n_segments == 0) CYCLE
         ALLOCATE (pairs(i_pair)%seg_image(2, n_segments), &
                   pairs(i_pair)%seg_center(3, n_segments), pairs(i_pair)%seg_radius(n_segments), &
                   pairs(i_pair)%seg_n_rows(n_segments))
         pairs(i_pair)%seg_image(:, :) = segment_image(:, 1:n_segments)
         pairs(i_pair)%seg_n_rows(:) = segment_n_rows(1:n_segments)
         pairs(i_pair)%seg_center(:, :) = segment_center(:, 1:n_segments)
         pairs(i_pair)%seg_radius(:) = segment_radius(1:n_segments)
         IF (MODULO(i_pair, ri_rs_kp%ri_rs%para_env%num_pe) /= ri_rs_kp%ri_rs%para_env%mepos) CYCLE
         pair_center(:) = SUM(segment_center(:, 1:n_segments), DIM=2)/REAL(n_segments, dp)
         pair_radius = MAXVAL(NORM2(segment_center(:, 1:n_segments) - &
                                    SPREAD(pair_center, 2, n_segments), DIM=1) + &
                              segment_radius(1:n_segments))
         n_block = 0
         DO c = 1, ri_rs_kp%ri_rs%n_atom
            DO i_shift_P = 1, n_shifts_P
               center(:) = image_position(ri_rs_kp, c, shifts_P(:, i_shift_P))
               IF (NORM2(center - pair_center) - pair_radius > cutoffs(c)) CYCLE
               n_block = n_block + 1
               block_list(:, n_block) = [c, shifts_P(:, i_shift_P)]
            END DO
         END DO
         pairs(i_pair)%n_block = n_block
         ALLOCATE (pairs(i_pair)%block_list(4, n_block))
         pairs(i_pair)%block_list(:, :) = block_list(:, 1:n_block)
      END DO
      !$OMP END DO
      DEALLOCATE (position_a, position_b, segment_image, segment_n_rows, segment_center, &
                  segment_radius, block_list)
      !$OMP END PARALLEL
      ! Symmetry-unique blocks with their estimated flops per reference RI function. The flops of
      ! the blocks of every kind set the reference RI sets of each rank of a rank group and the
      ! smallest rank group of consecutive ranks whose largest share of B(q) fits into memory; the
      ! blocks are dealt to the rank groups with the same flops per rank group.
      CALL unique_integral_blocks_of_rank(ri_rs_kp, space_group, pairs, unique_block_indices)
      ALLOCATE (flops(SIZE(unique_block_indices)))
      ! Only the blocks above the bound of the analytic d_lP, owned by the same rank there: both
      ! lists are sorted, so one pass through both marks them
      ALLOCATE (is_derivative_block(SIZE(unique_block_indices)))
      is_derivative_block(:) = .FALSE.
      j = 1
      DO i = 1, SIZE(unique_block_indices)
         DO WHILE (j <= SIZE(ri_rs_kp%d_lP_derivative_blocks))
            IF (ri_rs_kp%d_lP_derivative_blocks(j) >= unique_block_indices(i)) EXIT
            j = j + 1
         END DO
         IF (j > SIZE(ri_rs_kp%d_lP_derivative_blocks)) EXIT
         is_derivative_block(i) = &
            ri_rs_kp%d_lP_derivative_blocks(j) == unique_block_indices(i)
      END DO
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) SHARED(ri_rs_kp, space_group, &
      !$OMP        unique_block_indices, flops, pairs, nu_lookup, nu_lower, n_shifts_nu, &
      !$OMP        cells_active, d_lookup, d_lower, cutoffs, is_derivative_block) &
      !$OMP        PRIVATE(i, block, n_rows_orbit)
      DO i = 1, SIZE(unique_block_indices)
         flops(i) = 0.0_dp
         IF (.NOT. is_derivative_block(i)) CYCLE
         n_rows_orbit = estimated_rows_of_orbit(ri_rs_kp, space_group, unique_block_indices(i), &
                                                pairs, nu_lookup, nu_lower, n_shifts_nu, &
                                                cells_active, d_lookup, d_lower, cutoffs)
         block = decode_integral_block(space_group, unique_block_indices(i))
         IF (n_rows_orbit > 0) flops(i) = flops_of_integral_block(ri_rs_kp, block(1), block(2), n_rows_orbit)
      END DO
      !$OMP END PARALLEL DO
      DEALLOCATE (is_derivative_block)
      ! A column of B(T) of all rows and of the cells with different phases, the rotation buffer of
      ! every thread (three n_ao(a) n_ao(b) per column) and the chunks of B(q) summed over the ranks
      column_GB = 8.0_dp*REAL(SIZE(class_phases, 2), dp)*REAL(n_grid, dp)/1.0E9_dp
      max_ao_per_atom = MAXVAL(ri_rs_kp%i_ao_end_from_atom - ri_rs_kp%i_ao_start_from_atom + 1)
      rotation_buffer_GB = 3.0_dp*8.0_dp*REAL(max_ao_per_atom, dp)**2/1.0E9_dp
      CALL rank_group_size_for_ri_columns(ri_rs_kp, space_group, unique_block_indices, flops, &
                                          column_GB, rotation_buffer_GB, .TRUE., &
                                          n_ranks_per_rank_group, kind_flops)
      rank_in_rank_group = MODULO(ri_rs_kp%ri_rs%para_env%mepos, n_ranks_per_rank_group)
      CALL reference_ri_sets_of_rank_in_group(ri_rs_kp, n_ranks_per_rank_group, rank_in_rank_group, &
                                              kind_flops, own_sets, own_functions, col_offset, &
                                              set_share)
      ! N_k B_lp(T) = Re Σ_m w_m B_lp(q_m)* p_m(T) of every row l and of the cells T with
      ! different phases is formed once for all blocks: the time of the blocks does not grow with
      ! the k mesh
      CALL B_lattice_of_own_ri_columns(ri_rs_kp, B_lP_q, owned_q, weighted_q, class_phases, &
                                       n_ranks_per_rank_group, rank_in_rank_group, kind_flops, &
                                       B_lattice)
      DEALLOCATE (B_lP_q, class_phases)
      IF (ri_rs_kp%ri_rs%unit_nr > 0) WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T72,I9)') &
         'RI-RS forces: ranks per rank group holding B(q) of all q:', n_ranks_per_rank_group
      CALL unique_integral_blocks_of_rank_group(ri_rs_kp, space_group, n_ranks_per_rank_group, &
                                                unique_block_indices, flops, owned_unique_block_indices, &
                                                positions_in_rank_group, largest_first)
      n_owned_unique_blocks = SIZE(owned_unique_block_indices)
      DEALLOCATE (unique_block_indices, flops)

      CALL three_centre_context_create(integral_context, ri_rs_kp%ri_rs%ri_metric, &
                                       ri_rs_kp%ri_rs%basis_set_AO, ri_rs_kp%ri_rs%basis_set_AO, &
                                       ri_rs_kp%ri_rs%basis_set_RI, &
                                       ri_rs_kp%ri_rs%atomic_kind_set, &
                                       ri_rs_kp%ri_rs%cell, ri_rs_kp%ri_rs%n_atom, &
                                       ri_rs_kp%ri_rs%para_env, &
                                       ri_rs_kp%ri_rs%particle_set)
      ALLOCATE (integral_workspace(0:omp_get_max_threads() - 1), &
                derivative_workspace(0:omp_get_max_threads() - 1))
      !$OMP PARALLEL DEFAULT(NONE) SHARED(integral_context, integral_workspace, &
      !$OMP        derivative_workspace)
      CALL three_centre_workspace_create(integral_workspace(omp_get_thread_num()), integral_context)
      CALL three_centre_workspace_create(derivative_workspace(omp_get_thread_num()), &
                                         integral_context, derivative_order=1)
      !$OMP END PARALLEL
      ALLOCATE (dE_dR_thread(3, ri_rs_kp%ri_rs%n_atom, 0:omp_get_max_threads() - 1), &
                virial_thread(3, 3, 0:omp_get_max_threads() - 1))
      ! Σ_l ϕ'_μ(r_l) ϕ'_ν(r_l) B'_lp(T) of a block in the frame of its unique block, per thread
      ALLOCATE (pair_weight_buffer(MAXVAL(ri_rs_kp%i_ao_end_from_atom - &
                                          ri_rs_kp%i_ao_start_from_atom + 1)**2* &
                                   MAXVAL(col_offset(2:) - col_offset(:ri_rs_kp%ri_rs%n_atom)), &
                                   0:omp_get_max_threads() - 1))
      dE_dR_thread(:, :, :) = 0.0_dp
      virial_thread(:, :, :) = 0.0_dp
      threshold = screening_fraction*d_lP_integration_accuracy(ri_rs_kp)
      ! Largest AO value or AO gradient of every row of every image (a, R_i)
      ALLOCATE (row_max(SIZE(rows_of)))
      !$OMP PARALLEL DO DEFAULT(NONE) COLLAPSE(2) SCHEDULE(DYNAMIC) SHARED(ri_rs_kp, n_active_cells, &
      !$OMP        row_start, value_start, ao_values, ao_gradients, row_max) PRIVATE(A, i, j, &
      !$OMP        n_ao, value_offset)
      DO i = 1, n_active_cells
         DO a = 1, ri_rs_kp%ri_rs%n_atom
            n_ao = ri_rs_kp%i_ao_end_from_atom(a) - ri_rs_kp%i_ao_start_from_atom(a) + 1
            DO j = row_start(a, i), next_row_start(row_start, a, i) - 1
               value_offset = value_start(a, i) + (j - row_start(a, i))*n_ao
               row_max(j) = MAX(MAXVAL(ABS(ao_values(value_offset + 1:value_offset + n_ao))), &
                                MAXVAL(ABS(ao_gradients(:, value_offset + 1:value_offset + n_ao))))
            END DO
         END DO
      END DO
      !$OMP END PARALLEL DO
      n_done = 0
      next_progress = 1
      start_time = m_walltime()
      IF (ri_rs_kp%ri_rs%unit_nr > 0) THEN
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T72,I9)') &
            'd_lP derivative space-group operations:', &
            space_group%n_op
         WRITE (ri_rs_kp%ri_rs%unit_nr, &
                '(T2,A,T72,I9)') 'd_lP derivative symmetry-unique blocks of rank 0:', &
            n_owned_unique_blocks
      END IF
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) SHARED(ri_rs_kp, space_group, &
      !$OMP        owned_unique_block_indices, n_owned_unique_blocks, integral_context, &
      !$OMP        integral_workspace, derivative_workspace, pairs, nu_lookup, nu_lower, &
      !$OMP        n_shifts_nu, cells_active, d_lookup, d_lower, row_start, rows_of, value_start, &
      !$OMP        row_max, ao_values, ao_gradients, B_lattice, phase_class, own_sets, set_share, &
      !$OMP        col_offset, cutoffs, threshold, prefactor, dE_dR_thread, virial_thread, n_done, &
      !$OMP        next_progress, start_time, positions_in_rank_group, largest_first, &
      !$OMP        pair_weight_buffer) PRIVATE(i, i_unique_block, n_done_now, thread)
      DO i = 1, n_owned_unique_blocks
         i_unique_block = largest_first(i)
         thread = omp_get_thread_num()
         CALL add_forces_stress_of_orbit(ri_rs_kp, space_group, &
                                         owned_unique_block_indices(i_unique_block), &
                                         positions_in_rank_group(i_unique_block), &
                                         integral_context, &
                                         integral_workspace(thread), &
                                         derivative_workspace(thread), pairs, &
                                         nu_lookup, nu_lower, n_shifts_nu, cells_active, d_lookup, &
                                         d_lower, row_start, rows_of, value_start, row_max, &
                                         ao_values, &
                                         ao_gradients, B_lattice, phase_class, own_sets, &
                                         set_share, &
                                         col_offset, cutoffs, threshold, prefactor, &
                                         pair_weight_buffer, &
                                         dE_dR_thread, virial_thread)
         !$OMP ATOMIC CAPTURE
         n_done = n_done + 1
         n_done_now = n_done
         !$OMP END ATOMIC
         IF (thread == 0 .AND. ri_rs_kp%ri_rs%unit_nr > 0) THEN
            CALL write_ri_rs_progress(ri_rs_kp%ri_rs%unit_nr, 'd_lP derivative orbits (rank 0)', &
                                      n_done_now, &
                                      INT(n_owned_unique_blocks, int_8), next_progress, start_time)
         END IF
      END DO
      !$OMP END PARALLEL DO
      CALL write_ri_rs_progress(ri_rs_kp%ri_rs%unit_nr, 'd_lP derivative orbits (rank 0)', &
                                INT(n_owned_unique_blocks, int_8), &
                                INT(n_owned_unique_blocks, int_8), next_progress, start_time)
      dE_dR(:, :) = dE_dR + SUM(dE_dR_thread, DIM=3)
      virial(:, :) = virial + SUM(virial_thread, DIM=3)
      !$OMP PARALLEL DEFAULT(NONE) SHARED(integral_workspace, derivative_workspace)
      CALL three_centre_workspace_release(integral_workspace(omp_get_thread_num()))
      CALL three_centre_workspace_release(derivative_workspace(omp_get_thread_num()))
      !$OMP END PARALLEL
      CALL three_centre_context_release(integral_context)

      CALL timestop(handle)

   END SUBROUTINE forces_stress_from_d_lP_analytic

! **************************************************************************************************
!> \brief End + 1 of the row list of atom a in image cell i in the layout (atom fastest, then cell)
!>        of row_start.
!> \param row_start first entry in rows_of of every atom image, indexed (atom, image cell); the last
!>        column is the end
!> \param a index of the atom
!> \param i index of the image cell
!> \return row_start of the next atom image
! **************************************************************************************************
   PURE INTEGER FUNCTION next_row_start(row_start, a, i)
      INTEGER, INTENT(IN)                                :: row_start(:, :), a, i

      IF (a < SIZE(row_start, 1)) THEN
         next_row_start = row_start(a + 1, i)
      ELSE
         next_row_start = row_start(1, i + 1)
      END IF

   END FUNCTION next_row_start

! **************************************************************************************************
!> \brief Common entries of two ascending integer lists, given by their positions in both lists.
!> \param list_a first ascending list
!> \param list_b second ascending list
!> \param position_a list_a(position_a(k)) = list_b(position_b(k)) is the k-th common entry
!> \param position_b see position_a
!> \param n_common number of common entries
! **************************************************************************************************
   PURE SUBROUTINE intersect_sorted(list_a, list_b, position_a, position_b, n_common)
      INTEGER, INTENT(IN)                                :: list_a(:), list_b(:)
      INTEGER, INTENT(INOUT)                             :: position_a(:), position_b(:)
      INTEGER, INTENT(OUT)                               :: n_common

      INTEGER                                            :: i_a, i_b

      n_common = 0
      i_a = 1
      i_b = 1
      DO WHILE (i_a <= SIZE(list_a) .AND. i_b <= SIZE(list_b))
         IF (list_a(i_a) == list_b(i_b)) THEN
            n_common = n_common + 1
            position_a(n_common) = i_a
            position_b(n_common) = i_b
            i_a = i_a + 1
            i_b = i_b + 1
         ELSE IF (list_a(i_a) < list_b(i_b)) THEN
            i_a = i_a + 1
         ELSE
            i_b = i_b + 1
         END IF
      END DO

   END SUBROUTINE intersect_sorted

! **************************************************************************************************
!> \brief All distinct differences T - R of a cell T of one list and a cell R of another.
!> \param cells_T integer cell vectors, indexed (3, cell)
!> \param cells_R integer cell vectors, indexed (3, cell)
!> \param differences distinct T - R, indexed (3, difference)
! **************************************************************************************************
   SUBROUTINE cell_differences(cells_T, cells_R, differences)
      INTEGER, INTENT(IN)                                :: cells_T(:, :), cells_R(:, :)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: differences(:, :)

      INTEGER                                            :: i, j, n
      INTEGER, ALLOCATABLE                               :: distinct_differences(:, :), &
                                                            known(:, :, :)
      INTEGER, DIMENSION(3)                              :: cell, lower, lower_R, upper, upper_R

      CALL cell_bounds(cells_T, lower, upper)
      CALL cell_bounds(cells_R, lower_R, upper_R)
      lower = lower - upper_R
      upper = upper - lower_R
      ALLOCATE (known(lower(1):upper(1), lower(2):upper(2), lower(3):upper(3)), SOURCE=0)
      ALLOCATE (distinct_differences(3, SIZE(known)))
      n = 0
      DO i = 1, SIZE(cells_T, 2)
         DO j = 1, SIZE(cells_R, 2)
            cell(:) = cells_T(:, i) - cells_R(:, j)
            IF (known(cell(1), cell(2), cell(3)) /= 0) CYCLE
            n = n + 1
            known(cell(1), cell(2), cell(3)) = n
            distinct_differences(:, n) = cell
         END DO
      END DO
      ALLOCATE (differences, SOURCE=distinct_differences(:, 1:n))

   END SUBROUTINE cell_differences

! **************************************************************************************************
!> \brief Index table of a list of integer cells over their bounding box, zero for cells not in the
!>        list.
!> \param cells integer cell vectors, indexed (3, cell)
!> \param table index of each cell of the box
!> \param lower lowest cell of the box
! **************************************************************************************************
   SUBROUTINE cell_lookup_table(cells, table, lower)
      INTEGER, INTENT(IN)                                :: cells(:, :)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: table(:, :, :)
      INTEGER, INTENT(OUT)                               :: lower(3)

      INTEGER                                            :: i
      INTEGER, DIMENSION(3)                              :: upper

      CALL cell_bounds(cells, lower, upper)
      ALLOCATE (table(lower(1):upper(1), lower(2):upper(2), lower(3):upper(3)), SOURCE=0)
      DO i = 1, SIZE(cells, 2)
         table(cells(1, i), cells(2, i), cells(3, i)) = i
      END DO

   END SUBROUTINE cell_lookup_table

! **************************************************************************************************
!> \brief Index of a cell in a table of cell_lookup_table, zero outside the list.
!> \param table index table of cell_lookup_table
!> \param lower lowest cell of the box of the table
!> \param cell integer cell vector
!> \return index of the cell in the list of the table, zero if absent
! **************************************************************************************************
   PURE INTEGER FUNCTION cell_lookup(table, lower, cell)
      INTEGER, INTENT(IN)                                :: table(:, :, :), lower(3), cell(3)

      INTEGER, DIMENSION(3)                              :: offset

      offset(:) = cell - lower + 1
      cell_lookup = 0
      IF (ANY(offset < 1) .OR. ANY(offset > SHAPE(table))) RETURN
      cell_lookup = table(offset(1), offset(2), offset(3))

   END FUNCTION cell_lookup

! **************************************************************************************************
!> \brief Atom of every AO.
!> \param ri_rs_kp RI-RS k-point data: basis sets, cell, k mesh, RI-RS grid (ri_rs) and para_env
!> \param atom_of_ao atom index of every AO μ
! **************************************************************************************************
   SUBROUTINE ao_atoms(ri_rs_kp, atom_of_ao)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: atom_of_ao(:)

      INTEGER                                            :: atom_mu

      ALLOCATE (atom_of_ao(ri_rs_kp%n_ao))
      DO atom_mu = 1, ri_rs_kp%ri_rs%n_atom
         atom_of_ao(ri_rs_kp%i_ao_start_from_atom(atom_mu):ri_rs_kp%i_ao_end_from_atom(atom_mu)) = &
            atom_mu
      END DO

   END SUBROUTINE ao_atoms

! **************************************************************************************************
!> \brief All blocks (a 0, b S'|c T') in the orbit of one symmetry-unique block (the blocks g(unique
!>        block) and their exchange a <-> b for all operations g): the integrals and their
!>        derivatives are computed once for the unique block in the reference RI sets of this rank;
!>        every block of the orbit is one OpenMP task (add_forces_stress_of_orbit_block), so that
!>        the threads of the rank share the blocks of a large orbit.
!> \param ri_rs_kp RI-RS k-point data: basis sets, cell, k mesh, RI-RS grid (ri_rs) and para_env
!> \param space_group space group of the crystal (crystal_space_group)
!> \param unique_block_index packed index of the symmetry-unique block (unique_integral_block)
!> \param position_in_rank_group position of the block in its rank group, in [0, 1)
!>        (unique_integral_blocks_of_rank_group)
!> \param integral_context context of the three-centre integrals (μ ν|p) in the reference RI basis
!>        (three_centre_context_create)
!> \param integral_workspace workspace of the calling thread for the three-centre integrals
!> \param derivative_workspace workspace of the calling thread for the derivatives of the
!>        three-centre integrals
!> \param pairs pairs (a 0, b S') with their segments, index ((a - 1) n_atom + b - 1) n_shifts_nu +
!>        index of S'
!> \param nu_lookup index of every cell of the bounding box of the differences S' in their list,
!>        zero if absent (cell_lookup_table)
!> \param nu_lower lowest cell of the box of nu_lookup
!> \param n_shifts_nu number of differences S' = S - R of two image cells
!> \param cells_active integer cell vectors of the image cells with nonzero AO values, indexed (3,
!>        image cell)
!> \param d_lookup index of every cell of the bounding box of the cells T of d(T) in their list,
!>        zero if absent (cell_lookup_table)
!> \param d_lower lowest cell of the box of d_lookup
!> \param row_start first entry in rows_of of every atom image, indexed (atom a, image cell i)
!>        (ao_values_on_nonzero_rows)
!> \param rows_of grid rows l with nonzero AO values of every atom image, image after image,
!>        ascending within an image
!> \param value_start offset in ao_values before the AO values of every atom image, indexed (atom a,
!>        image cell i)
!> \param row_max largest absolute AO value or AO gradient of every row of every atom image, in the
!>        layout of rows_of
!> \param ao_values ϕ_μ^R(r_l) on the rows of rows_of, n_ao(a) values per row
!> \param ao_gradients ∇ϕ_μ^R(r_l), indexed (Cartesian direction, index of ao_values)
!> \param B_lattice N_k B(T) of the reference RI columns of this rank, indexed (p, phase class of
!>        the cell T, l)
!> \param phase_class phase class of every cell of d(T) (cells_with_equal_phases)
!> \param own_sets reference RI sets of this rank, (first, last set) of every atom
!> \param set_share fractions of the blocks of the first and last own set of every atom
!>        (reference_ri_sets_of_block)
!> \param col_offset the reference RI columns of this rank of atom c are col_offset(c) + 1, ...,
!>        col_offset(c + 1)
!> \param cutoffs d_lP cutoff radius R_cut of every RI atom [bohr] (compute_d_lP_cutoffs)
!> \param threshold screening threshold: rows and AO products whose bound of the term lies below it
!>        are skipped
!> \param prefactor factor in front of the sum
!> \param pair_weight_buffer work space of every thread for Σ_l ϕ'_μ(r_l) ϕ'_ν(r_l) B'_lp(T) of a
!>        block
!> \param dE_dR_thread dE/dR_A of every thread of the rank, indexed (direction, atom, thread)
!> \param virial_thread virial of every thread of the rank
! **************************************************************************************************
   SUBROUTINE add_forces_stress_of_orbit(ri_rs_kp, space_group, unique_block_index, &
                                         position_in_rank_group, &
                                         integral_context, integral_workspace, &
                                         derivative_workspace, &
                                         pairs, nu_lookup, nu_lower, n_shifts_nu, cells_active, &
                                         d_lookup, &
                                         d_lower, row_start, rows_of, value_start, row_max, &
                                         ao_values, &
                                         ao_gradients, B_lattice, phase_class, own_sets, &
                                         set_share, &
                                         col_offset, cutoffs, threshold, prefactor, &
                                         pair_weight_buffer, &
                                         dE_dR_thread, virial_thread)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(space_group_type), INTENT(IN)                 :: space_group
      INTEGER(KIND=int_8), INTENT(IN)                    :: unique_block_index
      REAL(KIND=dp), INTENT(IN)                          :: position_in_rank_group
      TYPE(three_centre_context_type), INTENT(IN)        :: integral_context
      TYPE(three_centre_workspace_type), INTENT(INOUT)   :: integral_workspace, derivative_workspace
      TYPE(analytic_pair_type), INTENT(IN)               :: pairs(:)
      INTEGER, INTENT(IN) :: nu_lookup(:, :, :), nu_lower(3), n_shifts_nu, cells_active(:, :), &
         d_lookup(:, :, :), d_lower(3), row_start(:, :), rows_of(:), value_start(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: row_max(:)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: ao_values(:), ao_gradients(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: B_lattice(:, :, :)
      INTEGER, INTENT(IN)                                :: phase_class(:), own_sets(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: set_share(:, :)
      INTEGER, INTENT(IN)                                :: col_offset(:)
      REAL(KIND=dp), INTENT(IN)                          :: cutoffs(:), threshold, prefactor
      REAL(KIND=dp), CONTIGUOUS, INTENT(INOUT)           :: pair_weight_buffer(:, 0:)
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR_thread(:, :, 0:), &
                                                            virial_thread(:, :, 0:)

      INTEGER :: block_functions(2), block_sets(2), first_a, first_b, first_column, i_orbit_block, &
         i_set, i_shell, j_set, j_shell, last_a, last_b, n_orbit_blocks, unique(9)
      INTEGER, ALLOCATABLE                               :: orbit_block(:, :)
      LOGICAL                                            :: screened
      REAL(KIND=dp)                                      :: block_max
      REAL(KIND=dp), ALLOCATABLE                         :: pair_bound(:, :), squares(:, :)
      REAL(KIND=dp), ALLOCATABLE, TARGET                 :: unique_der_a(:, :, :, :), &
                                                            unique_der_b(:, :, :, :), &
                                                            unique_integrals(:, :, :)

      unique = decode_integral_block(space_group, unique_block_index)
      ! A space-group operation maps the RI atom onto an atom of the same kind, with the same sets
      ! of this rank
      CALL reference_ri_sets_of_block(ri_rs_kp%ri_rs%basis_set_RI( &
                                      ri_rs_kp%ri_rs%particle_set(unique(6))%atomic_kind%kind_number)% &
                                      gto_basis_set, &
                                      own_sets(:, unique(6)), set_share(:, unique(6)), &
                                      position_in_rank_group, block_sets, block_functions, &
                                      first_column)
      IF (block_sets(1) > block_sets(2)) RETURN
      ALLOCATE (unique_integrals(ri_rs_kp%i_ao_end_from_atom(unique(1)) - &
                                 ri_rs_kp%i_ao_start_from_atom(unique(1)) + 1, &
                                 ri_rs_kp%i_ao_end_from_atom(unique(2)) - &
                                 ri_rs_kp%i_ao_start_from_atom(unique(2)) + 1, &
                                 block_functions(2) - block_functions(1) + 1))
      ALLOCATE (unique_der_a(SIZE(unique_integrals, 1), SIZE(unique_integrals, 2), &
                             SIZE(unique_integrals, 3), 3), &
                unique_der_b(SIZE(unique_integrals, 1), SIZE(unique_integrals, 2), &
                             SIZE(unique_integrals, 3), 3))
      unique_integrals = 0.0_dp
      CALL three_centre_integrals_of_atom_triple(unique_integrals, integral_context, &
                                                 integral_workspace, unique(1), unique(2), &
                                                 unique(6), [0, 0, 0], unique(3:5), unique(7:9), &
                                                 i_offset=1 - block_functions(1), &
                                                 screened=screened, i_sets=block_sets)
      IF (screened) RETURN
      CALL three_centre_integral_derivatives_of_atom_triple(unique_der_a, unique_der_b, &
                                                            integral_context, &
                                                            derivative_workspace, unique(1), &
                                                            unique(2), unique(6), [0, 0, 0], &
                                                            unique(3:5), unique(7:9), block_sets)
      block_max = MAX(MAXVAL(ABS(unique_integrals)), MAXVAL(ABS(unique_der_a)), &
                      MAXVAL(ABS(unique_der_b)))
      ! Bound of the integrals and derivatives of a product ϕ_μ ϕ_ν in every block of the orbit: the
      ! norm over the functions of the two AO l blocks, all p and all components does not change
      ! under the rotation
      ALLOCATE (squares, &
                SOURCE=SUM(unique_integrals**2, DIM=3) + SUM(SUM(unique_der_a**2, DIM=4), DIM=3) + &
                SUM(SUM(unique_der_b**2, DIM=4), DIM=3))
      ALLOCATE (pair_bound(SIZE(squares, 1), SIZE(squares, 2)))
      ASSOCIATE (basis_a => ri_rs_kp%ri_rs%basis_set_AO(ri_rs_kp%ri_rs%particle_set(unique(1))% &
                                                        atomic_kind%kind_number)%gto_basis_set, &
                 basis_b => ri_rs_kp%ri_rs%basis_set_AO(ri_rs_kp%ri_rs%particle_set(unique(2))% &
                                                        atomic_kind%kind_number)%gto_basis_set)
         DO i_set = 1, basis_a%nset
            DO i_shell = 1, basis_a%nshell(i_set)
               first_a = basis_a%first_sgf(i_shell, i_set)
               last_a = first_a + nso(basis_a%l(i_shell, i_set)) - 1
               DO j_set = 1, basis_b%nset
                  DO j_shell = 1, basis_b%nshell(j_set)
                     first_b = basis_b%first_sgf(j_shell, j_set)
                     last_b = first_b + nso(basis_b%l(j_shell, j_set)) - 1
                     pair_bound(first_a:last_a, &
                                first_b:last_b) = SQRT(SUM(squares(first_a:last_a, first_b:last_b)))
                  END DO
               END DO
            END DO
         END DO
      END ASSOCIATE

      CALL distinct_integral_blocks_of_orbit(space_group, unique_block_index, n_orbit_blocks, orbit_block)
      DO i_orbit_block = 1, n_orbit_blocks
         !$OMP TASK DEFAULT(NONE) FIRSTPRIVATE(i_orbit_block) SHARED(ri_rs_kp, space_group, &
         !$OMP        unique_block_index, orbit_block, pairs, nu_lookup, nu_lower, n_shifts_nu, &
         !$OMP        cells_active, d_lookup, d_lower, row_start, rows_of, value_start, row_max, &
         !$OMP        ao_values, ao_gradients, B_lattice, phase_class, col_offset, first_column, &
         !$OMP        block_sets, unique_integrals, unique_der_a, unique_der_b, block_max, &
         !$OMP        pair_bound, cutoffs, threshold, prefactor, pair_weight_buffer, dE_dR_thread, &
         !$OMP        virial_thread)
         CALL add_forces_stress_of_orbit_block(ri_rs_kp, space_group, unique_block_index, &
                                               orbit_block(:, i_orbit_block), pairs, nu_lookup, &
                                               nu_lower, &
                                               n_shifts_nu, cells_active, d_lookup, d_lower, &
                                               row_start, &
                                               rows_of, value_start, row_max, ao_values, &
                                               ao_gradients, &
                                               B_lattice, phase_class, col_offset, first_column, &
                                               block_sets, unique_integrals, unique_der_a, &
                                               unique_der_b, &
                                               block_max, pair_bound, cutoffs, threshold, prefactor, &
                                               pair_weight_buffer(:, omp_get_thread_num()), &
                                               dE_dR_thread(:, :, omp_get_thread_num()), &
                                               virial_thread(:, :, omp_get_thread_num()))
         !$OMP END TASK
      END DO
      !$OMP TASKWAIT

   END SUBROUTINE add_forces_stress_of_orbit

! **************************************************************************************************
!> \brief One block (a 0, b S'|c T') of the orbit of a symmetry-unique block: its grid rows within
!>        the cutoff of the RI centre, of which the rows below the screening threshold are dropped
!>        before the block is rotated; the integrals and derivatives of the unique block rotated
!>        into this block and contracted with the columns of B of the reference RI sets of this rank
!>        (add_forces_stress_of_block_ao_values). For r' = O r + t, the derivative of a block with
!>        respect to its centre A is ∂_i (block) = Σ_j O_ji D⁻¹ ∂_j (unique block) with the rotation
!>        D⁻¹ of the function indices.
!> \param ri_rs_kp RI-RS k-point data: basis sets, cell, k mesh, RI-RS grid (ri_rs) and para_env
!> \param space_group space group of the crystal (crystal_space_group)
!> \param unique_block_index packed index of the symmetry-unique block (unique_integral_block)
!> \param block the block (a, b, S', c, T')
!> \param pairs pairs (a 0, b S') with their segments, index ((a - 1) n_atom + b - 1) n_shifts_nu +
!>        index of S'
!> \param nu_lookup index of every cell of the bounding box of the differences S' in their list,
!>        zero if absent (cell_lookup_table)
!> \param nu_lower lowest cell of the box of nu_lookup
!> \param n_shifts_nu number of differences S' = S - R of two image cells
!> \param cells_active integer cell vectors of the image cells with nonzero AO values, indexed (3,
!>        image cell)
!> \param d_lookup index of every cell of the bounding box of the cells T of d(T) in their list,
!>        zero if absent (cell_lookup_table)
!> \param d_lower lowest cell of the box of d_lookup
!> \param row_start first entry in rows_of of every atom image, indexed (atom a, image cell i)
!>        (ao_values_on_nonzero_rows)
!> \param rows_of grid rows l with nonzero AO values of every atom image, image after image,
!>        ascending within an image
!> \param value_start offset in ao_values before the AO values of every atom image, indexed (atom a,
!>        image cell i)
!> \param row_max largest absolute AO value or AO gradient of every row of every atom image, in the
!>        layout of rows_of
!> \param ao_values ϕ_μ^R(r_l) on the rows of rows_of, n_ao(a) values per row
!> \param ao_gradients ∇ϕ_μ^R(r_l), indexed (Cartesian direction, index of ao_values)
!> \param B_lattice N_k B(T) of the reference RI columns of this rank, indexed (p, phase class of
!>        the cell T, l)
!> \param phase_class phase class of every cell T of d(T) times its sign s(T)
!>        (cells_with_equal_phases)
!> \param col_offset the reference RI columns of this rank of atom c are col_offset(c) + 1, ...,
!>        col_offset(c + 1)
!> \param first_column column of the first function of block_sets among the columns of an atom of
!>        this rank
!> \param block_sets first and last reference RI set of this rank for the block
!> \param unique_integrals integrals of the unique block in block_sets, indexed (μ, ν, p)
!> \param unique_der_a derivatives with respect to the centre of a, indexed (μ, ν, p, direction)
!> \param unique_der_b derivatives with respect to the centre of b
!> \param block_max largest absolute integral or derivative of the unique block
!> \param pair_bound bound of the integrals and derivatives of every product ϕ_μ ϕ_ν of the unique
!>        block, indexed (μ, ν)
!> \param cutoffs d_lP cutoff radius R_cut of every RI atom [bohr] (compute_d_lP_cutoffs)
!> \param threshold screening threshold: rows and AO products whose bound of the term lies below it
!>        are skipped
!> \param prefactor factor in front of the sum
!> \param pair_weight work space of the executing thread: Σ_l ϕ'_μ(r_l) ϕ'_ν(r_l) B'_lp(T) of the
!>        block in the frame of the unique block
!> \param dE_dR dE/dR_A of the executing thread, indexed (Cartesian direction, atom); the terms
!>        are added
!> \param virial virial of the executing thread, -dE/dε (CP2K convention of pv_virial); the terms
!>        are added
! **************************************************************************************************
   SUBROUTINE add_forces_stress_of_orbit_block(ri_rs_kp, space_group, unique_block_index, block, &
                                               pairs, &
                                               nu_lookup, nu_lower, n_shifts_nu, cells_active, &
                                               d_lookup, &
                                               d_lower, row_start, rows_of, value_start, row_max, &
                                               ao_values, ao_gradients, B_lattice, phase_class, &
                                               col_offset, first_column, block_sets, &
                                               unique_integrals, &
                                               unique_der_a, unique_der_b, block_max, pair_bound, &
                                               cutoffs, &
                                               threshold, prefactor, pair_weight, dE_dR, virial)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(space_group_type), INTENT(IN)                 :: space_group
      INTEGER(KIND=int_8), INTENT(IN)                    :: unique_block_index
      INTEGER, INTENT(IN)                                :: block(9)
      TYPE(analytic_pair_type), INTENT(IN)               :: pairs(:)
      INTEGER, INTENT(IN) :: nu_lookup(:, :, :), nu_lower(3), n_shifts_nu, cells_active(:, :), &
         d_lookup(:, :, :), d_lower(3), row_start(:, :), rows_of(:), value_start(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: row_max(:)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: ao_values(:), ao_gradients(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: B_lattice(:, :, :)
      INTEGER, INTENT(IN)                                :: phase_class(:), col_offset(:), &
                                                            first_column, block_sets(2)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN), TARGET      :: unique_integrals(:, :, :), &
                                                            unique_der_a(:, :, :, :), &
                                                            unique_der_b(:, :, :, :)
      REAL(KIND=dp), INTENT(IN)                          :: block_max, pair_bound(:, :), cutoffs(:), &
                                                            threshold, prefactor
      REAL(KIND=dp), CONTIGUOUS, INTENT(INOUT)           :: pair_weight(:)
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      INTEGER                                            :: a, b, c, i_dir, i_operation, i_pair, &
                                                            i_shift_nu, n, n_p, n_selected_rows
      INTEGER(KIND=int_8)                                :: unique_index_of_block
      INTEGER, ALLOCATABLE                               :: selected_rows(:, :)
      REAL(KIND=dp)                                      :: rotation(3, 3), term_a(3), term_b(3), &
                                                            term_first(3), term_second(3)
      REAL(KIND=dp), DIMENSION(:), POINTER               :: der_a_flat, der_b_flat, integrals_flat

      c = block(6)
      i_shift_nu = cell_lookup(nu_lookup, nu_lower, block(3:5))
      IF (i_shift_nu == 0) RETURN
      i_pair = ((block(1) - 1)*ri_rs_kp%ri_rs%n_atom + block(2) - 1)*n_shifts_nu + i_shift_nu
      CALL block_rows_within_cutoff(ri_rs_kp, pairs(i_pair), c, block(7:9), cells_active, d_lookup, &
                                    d_lower, row_start, rows_of, cutoffs, selected_rows, &
                                    n_selected_rows)
      IF (n_selected_rows == 0) RETURN
      ! Rows that pass the screening, before the block is rotated
      CALL rows_above_screening_threshold(pairs(i_pair), block_max, row_start, row_max, threshold, &
                                          selected_rows, n_selected_rows)
      IF (n_selected_rows == 0) RETURN

      ! The block is the unique block rotated by the operation i_operation: the AO values, AO
      ! gradients and B(T) are taken to the frame of the unique block instead
      ! (add_forces_stress_of_block_ao_values), which gives Σ_l ϕ'_μ(r_l) ϕ'_ν(r_l) B'_lp(T) in that
      ! frame
      n = SIZE(unique_integrals)
      n_p = SIZE(unique_integrals, 3)
      integrals_flat(1:n) => unique_integrals
      der_a_flat(1:3*n) => unique_der_a
      der_b_flat(1:3*n) => unique_der_b
      CALL unique_integral_block(space_group, block, unique_index_of_block, i_operation)
      CPASSERT(unique_index_of_block == unique_block_index)

      ! Terms with the derivatives of the AO values, and Σ_l ϕ'_μ(r_l) ϕ'_ν(r_l) B'_lp(T) of the
      ! block
      CALL add_forces_stress_of_block_ao_values(ri_rs_kp, space_group, i_operation, pairs(i_pair), &
                                                c, &
                                                block_sets, integrals_flat, pair_bound, &
                                                selected_rows, &
                                                n_selected_rows, cells_active, value_start, &
                                                ao_values, &
                                                ao_gradients, B_lattice, phase_class, &
                                                col_offset(c) + first_column - 1, n_p, threshold, &
                                                prefactor, &
                                                dE_dR, virial, pair_weight(1:n))

      ! Σ_l ϕ'_μ(r_l) ϕ'_ν(r_l) B'_lp(T) contracted with the derivatives of the integrals with
      ! respect to the two AO centres of the unique block, which are those of a and b for
      ! i_operation > 0 and of b and a for i_operation < 0; the three components rotate with the
      ! operation.
      DO i_dir = 1, 3
         term_first(i_dir) = prefactor* &
                             DOT_PRODUCT(pair_weight(1:n), der_a_flat((i_dir - 1)*n + 1:i_dir*n))
         term_second(i_dir) = prefactor* &
                              DOT_PRODUCT(pair_weight(1:n), der_b_flat((i_dir - 1)*n + 1:i_dir*n))
      END DO
      rotation(:, :) = MATMUL(ri_rs_kp%ri_rs%cell%hmat, &
                              MATMUL(REAL(space_group%frac_rot(:, :, ABS(i_operation)), dp), &
                                     ri_rs_kp%ri_rs%cell%h_inv))
      IF (i_operation > 0) THEN
         term_a(:) = MATMUL(term_first, rotation)
         term_b(:) = MATMUL(term_second, rotation)
      ELSE
         term_a(:) = MATMUL(term_second, rotation)
         term_b(:) = MATMUL(term_first, rotation)
      END IF
      a = pairs(i_pair)%atom_a
      b = pairs(i_pair)%atom_b
      dE_dR(:, a) = dE_dR(:, a) + term_a
      dE_dR(:, b) = dE_dR(:, b) + term_b
      dE_dR(:, c) = dE_dR(:, c) - term_a - term_b
      CALL add_virial(virial, term_a, &
                      image_position(ri_rs_kp, a, [0, 0, 0]) - image_position(ri_rs_kp, c, block(7:9)))
      CALL add_virial(virial, term_b, image_position(ri_rs_kp, b, pairs(i_pair)%cell) - &
                      image_position(ri_rs_kp, c, block(7:9)))

   END SUBROUTINE add_forces_stress_of_orbit_block

! **************************************************************************************************
!> \brief Gradient and virial of one block (a 0, b S'|c T') from the derivatives of the AO values,
!>        for the reference RI columns p of B held by this rank: B_lp(T) of the rows l of the block
!>        is contracted with the integrals and the derivatives of the AO values at r_l. The block is
!>        the unique block rotated by the operation i_operation; the AO values ϕ'_μ' = Σ_μ D(μ', μ)
!>        ϕ_μ, the AO gradients (their AO index) and B'_lp'(T) = Σ_p D(p', p) B_lp(T) are taken to
!>        the frame of the unique block, where the integrals of the unique block are used as they
!>        are. Returns Σ_l ϕ'_μ'(r_l) ϕ'_ν'(r_l) B'_lp'(T) in that frame, which the caller contracts
!>        with the derivatives of the integrals of the unique block.
!> \param ri_rs_kp RI-RS k-point data: basis sets, cell, k mesh, RI-RS grid (ri_rs) and para_env
!> \param space_group space group of the crystal (crystal_space_group)
!> \param i_operation operation that maps the unique block onto this block (unique_integral_block); its index
!>        1 runs over the functions of a for i_operation > 0 and of b for i_operation < 0
!> \param pair the pair (a 0, b S') with its segments
!> \param c RI atom of the block
!> \param block_sets first and last reference RI set of this rank for the block
!> \param integrals integrals of the unique block in the reference RI basis, indexed (μ' ν', p')
!> \param pair_bound bound of the integrals and their derivatives of every product ϕ'_μ' ϕ'_ν' of
!>        the unique block
!> \param selected_rows (row l, segment, index of T, position of l in the rows of a and of b) of the
!>        rows of the block kept by rows_above_screening_threshold, ordered by segment
!> \param n_selected_rows number of rows in selected_rows
!> \param cells_active integer cell vectors of the image cells with nonzero AO values, indexed (3,
!>        image cell)
!> \param value_start offset in ao_values before the AO values of every atom image, indexed (atom a,
!>        image cell i)
!> \param ao_values ϕ_μ^R(r_l) on the rows of rows_of, n_ao(a) values per row
!> \param ao_gradients ∇ϕ_μ^R(r_l), indexed (Cartesian direction, index of ao_values)
!> \param B_lattice N_k B(T) of the reference RI columns of this rank, indexed (p, phase class of
!>        the cell T, l)
!> \param phase_class phase class of every cell T of d(T) times its sign s(T)
!>        (cells_with_equal_phases)
!> \param columns_before reference RI columns of this rank before the first reference RI function of
!>        the block
!> \param n_ref number of reference RI functions p of the block
!> \param threshold pairs (s1, s2) of l blocks with |ϕ'_s1(r_l)| |ϕ'_s2(r_l)| times the largest
!>        pair_bound of the pair below pair_screening_fraction threshold are skipped at row r_l, the
!>        norms including the AO gradients at the row
!> \param prefactor factor in front of the sum
!> \param dE_dR dE/dR_A of the executing thread, indexed (Cartesian direction, atom); the terms
!>        are added
!> \param virial virial of the executing thread, -dE/dε (CP2K convention of pv_virial); the terms
!>        are added
!> \param pair_weight Σ_l ϕ'_μ'(r_l) ϕ'_ν'(r_l) B'_lp'(T), indexed (μ' ν', p')
! **************************************************************************************************
   SUBROUTINE add_forces_stress_of_block_ao_values(ri_rs_kp, space_group, i_operation, pair, c, &
                                                   block_sets, &
                                                   integrals, pair_bound, selected_rows, &
                                                   n_selected_rows, &
                                                   cells_active, value_start, ao_values, &
                                                   ao_gradients, &
                                                   B_lattice, phase_class, columns_before, n_ref, &
                                                   threshold, prefactor, dE_dR, virial, pair_weight)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(space_group_type), INTENT(IN)                 :: space_group
      INTEGER, INTENT(IN)                                :: i_operation
      TYPE(analytic_pair_type), INTENT(IN)               :: pair
      INTEGER, INTENT(IN)                                :: c, block_sets(2)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN), TARGET      :: integrals(:)
      REAL(KIND=dp), INTENT(IN)                          :: pair_bound(:, :)
      INTEGER, INTENT(IN)                                :: selected_rows(:, :), n_selected_rows, &
                                                            cells_active(:, :), value_start(:, :)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: ao_values(:), ao_gradients(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: B_lattice(:, :, :)
      INTEGER, INTENT(IN)                                :: phase_class(:), columns_before, n_ref
      REAL(KIND=dp), INTENT(IN)                          :: threshold, prefactor
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)
      REAL(KIND=dp), CONTIGUOUS, INTENT(OUT), TARGET     :: pair_weight(:)

      INTEGER :: a, atom_1, atom_2, atom_l, b, first_of_segment, first_row, i, i_class, i_keep, &
         is, j, js, k, l, last_of_segment, mu, n_ab, n_keep, n_mu, n_needed, n_nu, n_products, &
         n_rows, n_segment_rows, n_sh1, n_sh2, n_u1, n_u2, row, value_a, value_b
      INTEGER, ALLOCATABLE                               :: keep_mu(:), keep_nu(:), &
                                                            l_blocks_1(:, :), l_blocks_2(:, :), &
                                                            last_needed(:), row_order(:)
      LOGICAL                                            :: rotation
      REAL(KIND=dp)                                      :: term_1(3), term_2(3), term_a(3), &
                                                            term_b(3)
      REAL(KIND=dp), ALLOCATABLE :: ao_pair(:, :), B_ref(:, :), B_rotated(:, :), contracted(:, :), &
         gradients_1(:, :, :), gradients_2(:, :, :), gradients_a(:, :, :), gradients_b(:, :, :), &
         kept_integrals(:, :), kept_weight(:, :), l_block_pair_bound(:), sph_rot(:, :, :), &
         sph_rot_adjoint(:, :, :), values_1(:, :), values_2(:, :), values_a(:, :), values_b(:, :)
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block_columns, weight
      TYPE(gto_basis_set_type), POINTER                  :: basis_1, basis_2, basis_c

      a = pair%atom_a
      b = pair%atom_b
      n_mu = ri_rs_kp%i_ao_end_from_atom(a) - ri_rs_kp%i_ao_start_from_atom(a) + 1
      n_nu = ri_rs_kp%i_ao_end_from_atom(b) - ri_rs_kp%i_ao_start_from_atom(b) + 1
      n_ab = n_mu*n_nu
      IF (i_operation > 0) THEN
         atom_1 = a
         atom_2 = b
      ELSE
         atom_1 = b
         atom_2 = a
      END IF
      n_u1 = ri_rs_kp%i_ao_end_from_atom(atom_1) - ri_rs_kp%i_ao_start_from_atom(atom_1) + 1
      n_u2 = ri_rs_kp%i_ao_end_from_atom(atom_2) - ri_rs_kp%i_ao_start_from_atom(atom_2) + 1
      CPASSERT(SIZE(integrals) == n_ab*n_ref)
      block_columns(1:n_ab, 1:n_ref) => integrals(1:n_ab*n_ref)
      weight(1:n_ab, 1:n_ref) => pair_weight(1:n_ab*n_ref)
      weight(:, :) = 0.0_dp
      basis_1 => ri_rs_kp%ri_rs%basis_set_AO(ri_rs_kp%ri_rs%particle_set(atom_1)%atomic_kind% &
                                             kind_number)% &
                 gto_basis_set
      basis_2 => ri_rs_kp%ri_rs%basis_set_AO(ri_rs_kp%ri_rs%particle_set(atom_2)%atomic_kind% &
                                             kind_number)% &
                 gto_basis_set
      basis_c => ri_rs_kp%ri_rs%basis_set_RI(ri_rs_kp%ri_rs%particle_set(c)%atomic_kind% &
                                             kind_number)% &
                 gto_basis_set
      rotation = .NOT. ALL(space_group%frac_rot(:, :, ABS(i_operation)) == &
                           RESHAPE([1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3]))
      IF (rotation) THEN
         ALLOCATE (sph_rot, SOURCE=space_group%sph_rot(:, :, :, ABS(i_operation)))
         ALLOCATE (sph_rot_adjoint, SOURCE=RESHAPE(sph_rot, SHAPE(sph_rot), ORDER=[2, 1, 3]))
      END IF
      ! Bound of the integrals and their derivatives of every pair (s1, s2) of l blocks, index s1 +
      ! (s2 - 1) n_sh1
      CALL function_ranges_of_l_blocks(basis_1, l_blocks_1)
      CALL function_ranges_of_l_blocks(basis_2, l_blocks_2)
      n_sh1 = SIZE(l_blocks_1, 2)
      n_sh2 = SIZE(l_blocks_2, 2)
      ALLOCATE (l_block_pair_bound(n_sh1*n_sh2), SOURCE=0.0_dp)
      DO js = 1, n_sh2
         DO is = 1, n_sh1
            l_block_pair_bound(is + (js - 1)*n_sh1) = &
               MAXVAL(pair_bound(l_blocks_1(1, is):l_blocks_1(2, is), &
                                 l_blocks_2(1, js):l_blocks_2(2, js)))
         END DO
      END DO
      ALLOCATE (kept_integrals(n_ab, n_ref), kept_weight(n_ab, n_ref), &
                B_ref(max_rows_per_batch, n_ref), B_rotated(max_rows_per_batch, n_ref), &
                ao_pair(n_ab, max_rows_per_batch), contracted(n_ab, max_rows_per_batch))

      ! The selected rows are ordered by the segments (image cells i, j of a and b) of the pair
      first_of_segment = 1
      DO WHILE (first_of_segment <= n_selected_rows)
         last_of_segment = first_of_segment
         DO WHILE (last_of_segment < n_selected_rows)
            IF (selected_rows(2, last_of_segment + 1) /= selected_rows(2, first_of_segment)) EXIT
            last_of_segment = last_of_segment + 1
         END DO
         n_segment_rows = last_of_segment - first_of_segment + 1
         i = pair%seg_image(1, selected_rows(2, first_of_segment))
         j = pair%seg_image(2, selected_rows(2, first_of_segment))
         ! AO values and gradients of the rows of the segment in the frame of the unique block
         ! Rows first, so that the rotation runs over all rows of the segment at once
         ALLOCATE (values_a(n_segment_rows, n_mu), values_b(n_segment_rows, n_nu), &
                   gradients_a(n_segment_rows, 3, n_mu), gradients_b(n_segment_rows, 3, n_nu), &
                   values_1(n_segment_rows, n_u1), values_2(n_segment_rows, n_u2), &
                   gradients_1(n_segment_rows, 3, n_u1), gradients_2(n_segment_rows, 3, n_u2))
         DO k = 1, n_segment_rows
            value_a = value_start(a, i) + (selected_rows(4, first_of_segment + k - 1) - 1)*n_mu
            value_b = value_start(b, j) + (selected_rows(5, first_of_segment + k - 1) - 1)*n_nu
            values_a(k, :) = ao_values(value_a + 1:value_a + n_mu)
            values_b(k, :) = ao_values(value_b + 1:value_b + n_nu)
            gradients_a(k, :, :) = ao_gradients(:, value_a + 1:value_a + n_mu)
            gradients_b(k, :, :) = ao_gradients(:, value_b + 1:value_b + n_nu)
         END DO
         IF (i_operation > 0 .AND. rotation) THEN
            CALL rotate_solid_harmonic_index(basis_1, [1, basis_1%nset], sph_rot_adjoint, &
                                             n_segment_rows, n_u1, values_a, values_1)
            CALL rotate_solid_harmonic_index(basis_2, [1, basis_2%nset], sph_rot_adjoint, &
                                             n_segment_rows, n_u2, values_b, values_2)
            CALL rotate_solid_harmonic_index(basis_1, [1, basis_1%nset], sph_rot_adjoint, &
                                             3*n_segment_rows, n_u1, gradients_a, gradients_1)
            CALL rotate_solid_harmonic_index(basis_2, [1, basis_2%nset], sph_rot_adjoint, &
                                             3*n_segment_rows, n_u2, gradients_b, gradients_2)
         ELSE IF (i_operation > 0) THEN
            values_1(:, :) = values_a
            values_2(:, :) = values_b
            gradients_1(:, :, :) = gradients_a
            gradients_2(:, :, :) = gradients_b
         ELSE IF (rotation) THEN
            CALL rotate_solid_harmonic_index(basis_1, [1, basis_1%nset], sph_rot_adjoint, &
                                             n_segment_rows, n_u1, values_b, values_1)
            CALL rotate_solid_harmonic_index(basis_2, [1, basis_2%nset], sph_rot_adjoint, &
                                             n_segment_rows, n_u2, values_a, values_2)
            CALL rotate_solid_harmonic_index(basis_1, [1, basis_1%nset], sph_rot_adjoint, &
                                             3*n_segment_rows, n_u1, gradients_b, gradients_1)
            CALL rotate_solid_harmonic_index(basis_2, [1, basis_2%nset], sph_rot_adjoint, &
                                             3*n_segment_rows, n_u2, gradients_a, gradients_2)
         ELSE
            values_1(:, :) = values_b
            values_2(:, :) = values_a
            gradients_1(:, :, :) = gradients_b
            gradients_2(:, :, :) = gradients_a
         END IF
         ! Pairs of l blocks needed at each row of the segment: |ϕ'_s1| |ϕ'_s2| times the bound of
         ! the integrals and their derivatives above pair_screening_fraction times the threshold,
         ! with the norms over the AO values and AO gradients of an l block at the row. Products
         ! ordered by pairs of l blocks, the pairs needed at most rows first; each row contracts
         ! the products 1 ... last_needed(row)
         CALL order_ao_products_by_rows_needing_them(values_1, values_2, l_blocks_1, l_blocks_2, &
                                                     l_block_pair_bound, &
                                                     pair_screening_fraction*threshold, n_keep, &
                                                     keep_mu, keep_nu, last_needed, row_order, &
                                                     n_needed, gradients_1, gradients_2)
         DO k = 1, n_ref
            kept_integrals(1:n_keep, &
                           k) = block_columns(keep_mu(1:n_keep) + (keep_nu(1:n_keep) - 1)*n_u1, k)
         END DO
         kept_weight(1:n_keep, :) = 0.0_dp
         first_row = 1
         DO WHILE (first_row <= n_needed)
            ! Rows sorted by last_needed: a batch takes rows down to 3/4 of the products of its
            ! first row
            n_products = last_needed(row_order(first_row))
            n_rows = 1
            DO WHILE (n_rows < max_rows_per_batch .AND. first_row + n_rows <= n_needed)
               IF (4*last_needed(row_order(first_row + n_rows)) < 3*n_products .AND. &
                   n_rows >= min_rows_per_batch) EXIT
               n_rows = n_rows + 1
            END DO
            DO k = 1, n_rows
               row = first_of_segment - 1 + row_order(first_row + k - 1)
               ! B(T) = s(T) B(class) + B(constant), cells_with_equal_phases
               i_class = phase_class(selected_rows(3, row))
               B_ref(k, :) = SIGN(1.0_dp, REAL(i_class, dp))* &
                             B_lattice(columns_before + 1:columns_before + n_ref, ABS(i_class), &
                                       selected_rows(1, row)) + &
                             B_lattice(columns_before + 1:columns_before + n_ref, &
                                       SIZE(B_lattice, 2), selected_rows(1, row))
            END DO
            ! B'_lp'(T) = Σ_p D(p', p) B_lp(T)
            IF (rotation) THEN
               CALL rotate_solid_harmonic_index(basis_c, block_sets, sph_rot_adjoint, n_rows, &
                                                n_ref, B_ref(1:n_rows, :), B_rotated(1:n_rows, :))
            ELSE
               B_rotated(1:n_rows, :) = B_ref(1:n_rows, :)
            END IF
            DO k = 1, n_rows
               row = row_order(first_row + k - 1)
               ao_pair(1:n_products, k) = values_1(row, keep_mu(1:n_products))* &
                                          values_2(row, keep_nu(1:n_products))
            END DO
            ! Σ_p' (μ' ν'|p') B'_lp'(T) for every row, contracted with the derivatives of ϕ'_μ'(r_l)
            ! ϕ'_ν'(r_l)
            CALL dgemm('N', 'T', n_products, n_rows, n_ref, 1.0_dp, kept_integrals, n_ab, &
                       B_rotated, max_rows_per_batch, 0.0_dp, contracted, n_ab)
            DO k = 1, n_rows
               row = row_order(first_row + k - 1)
               l = selected_rows(1, first_of_segment - 1 + row)
               term_1(:) = 0.0_dp
               term_2(:) = 0.0_dp
               DO i_keep = 1, n_products
                  term_1(:) = term_1 + gradients_1(row, :, keep_mu(i_keep))* &
                              (contracted(i_keep, k)*values_2(row, keep_nu(i_keep)))
                  term_2(:) = term_2 + gradients_2(row, :, keep_nu(i_keep))* &
                              (contracted(i_keep, k)*values_1(row, keep_mu(i_keep)))
               END DO
               ! The AO gradients keep their Cartesian components: term_1 belongs to the atom of
               ! index 1
               IF (i_operation > 0) THEN
                  term_a(:) = prefactor*term_1
                  term_b(:) = prefactor*term_2
               ELSE
                  term_a(:) = prefactor*term_2
                  term_b(:) = prefactor*term_1
               END IF
               atom_l = ri_rs_kp%ri_rs%grid_point_atom(l)
               dE_dR(:, atom_l) = dE_dR(:, atom_l) + term_a + term_b
               dE_dR(:, a) = dE_dR(:, a) - term_a
               dE_dR(:, b) = dE_dR(:, b) - term_b
               CALL add_virial(virial, term_a, &
                               grid_atom_position(ri_rs_kp, l) - &
                               image_position(ri_rs_kp, a, cells_active(:, i)))
               CALL add_virial(virial, term_b, &
                               grid_atom_position(ri_rs_kp, l) - &
                               image_position(ri_rs_kp, b, cells_active(:, j)))
            END DO
            ! Σ_l ϕ'_μ'(r_l) ϕ'_ν'(r_l) B'_lp'(T), contracted with the derivatives of the integrals
            CALL dgemm('N', 'N', n_products, n_ref, n_rows, 1.0_dp, ao_pair, n_ab, B_rotated, &
                       max_rows_per_batch, 1.0_dp, kept_weight, n_ab)
            first_row = first_row + n_rows
         END DO
         DO k = 1, n_ref
            DO i_keep = 1, n_keep
               mu = keep_mu(i_keep) + (keep_nu(i_keep) - 1)*n_u1
               weight(mu, k) = weight(mu, k) + kept_weight(i_keep, k)
            END DO
         END DO
         DEALLOCATE (values_a, values_b, gradients_a, gradients_b, values_1, values_2, &
                     gradients_1, gradients_2, last_needed, row_order)
         first_of_segment = last_of_segment + 1
      END DO

   END SUBROUTINE add_forces_stress_of_block_ao_values

! **************************************************************************************************
!> \brief Grid rows of a block (a 0, b S'|c T') that enter d_lP(T): for every segment (image cells
!>        i, j of a and b), the shared rows l of a and b within the d_lP cutoff of P_c in cell T =
!>        R_i + T', with T a cell of d(T).
!> \param ri_rs_kp RI-RS k-point data: basis sets, cell, k mesh, RI-RS grid (ri_rs) and para_env
!> \param pair the pair (a 0, b S') with its segments
!> \param c RI atom of the block
!> \param cell_T cell T' of the RI centre relative to the cell of a
!> \param cells_active integer cell vectors of the image cells with nonzero AO values, indexed (3,
!>        image cell)
!> \param d_lookup index of every cell of the bounding box of the cells T of d(T) in their list,
!>        zero if absent (cell_lookup_table)
!> \param d_lower lowest cell of the box of d_lookup
!> \param row_start first entry in rows_of of every atom image, indexed (atom a, image cell i)
!>        (ao_values_on_nonzero_rows)
!> \param rows_of grid rows l with nonzero AO values of every atom image, image after image,
!>        ascending within an image
!> \param cutoffs d_lP cutoff radius R_cut of every RI atom [bohr] (compute_d_lP_cutoffs)
!> \param selected_rows (row l, segment, index of T, position of l in the rows of a and of b) of
!>        every selected row
!> \param n_selected_rows number of selected rows
! **************************************************************************************************
   SUBROUTINE block_rows_within_cutoff(ri_rs_kp, pair, c, cell_T, cells_active, d_lookup, d_lower, &
                                       row_start, rows_of, cutoffs, selected_rows, n_selected_rows)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(analytic_pair_type), INTENT(IN)               :: pair
      INTEGER, INTENT(IN)                                :: c, cell_T(3), cells_active(:, :), &
                                                            d_lookup(:, :, :), d_lower(3), &
                                                            row_start(:, :), rows_of(:)
      REAL(KIND=dp), INTENT(IN)                          :: cutoffs(:)
      INTEGER, ALLOCATABLE, INTENT(INOUT)                :: selected_rows(:, :)
      INTEGER, INTENT(OUT)                               :: n_selected_rows

      INTEGER                                            :: i, i_row, i_segment, i_T, j, l, n_rows
      INTEGER, ALLOCATABLE                               :: grown(:, :), position_a(:), position_b(:)
      LOGICAL                                            :: inside
      REAL(KIND=dp)                                      :: center(3), center_i(3), distance

      n_selected_rows = 0
      center(:) = image_position(ri_rs_kp, c, cell_T)
      DO i_segment = 1, pair%n_seg
         distance = NORM2(center - pair%seg_center(:, i_segment))
         IF (distance - pair%seg_radius(i_segment) > cutoffs(c)) CYCLE
         ! all rows of the segment lie within the cutoff sphere
         inside = distance + pair%seg_radius(i_segment) <= cutoffs(c)
         i = pair%seg_image(1, i_segment)
         j = pair%seg_image(2, i_segment)
         i_T = cell_lookup(d_lookup, d_lower, cells_active(:, i) + cell_T)
         IF (i_T == 0) CYCLE
         n_rows = next_row_start(row_start, pair%atom_a, i) - row_start(pair%atom_a, i)
         IF (ALLOCATED(position_a)) THEN
            IF (SIZE(position_a) < n_rows) DEALLOCATE (position_a, position_b)
         END IF
         IF (.NOT. ALLOCATED(position_a)) ALLOCATE (position_a(n_rows), position_b(n_rows))
         CALL intersect_sorted(rows_of(row_start(pair%atom_a, i): &
                                       next_row_start(row_start, pair%atom_a, i) - 1), &
                               rows_of(row_start(pair%atom_b, j): &
                                       next_row_start(row_start, pair%atom_b, j) - 1), &
                               position_a, position_b, n_rows)
         IF (.NOT. ALLOCATED(selected_rows)) ALLOCATE (selected_rows(5, MAX(1024, n_rows)))
         IF (n_selected_rows + n_rows > SIZE(selected_rows, 2)) THEN
            ALLOCATE (grown(5, 2*(n_selected_rows + n_rows)))
            grown(:, 1:n_selected_rows) = selected_rows(:, 1:n_selected_rows)
            CALL MOVE_ALLOC(grown, selected_rows)
         END IF
         center_i(:) = center + MATMUL(ri_rs_kp%ri_rs%cell%hmat, REAL(cells_active(:, i), dp))
         DO i_row = 1, n_rows
            l = rows_of(row_start(pair%atom_a, i) + position_a(i_row) - 1)
            IF (.NOT. inside) THEN
               IF (SUM((ri_rs_kp%ri_rs%grid_points(:, l) - center_i)**2) > cutoffs(c)**2) CYCLE
            END IF
            n_selected_rows = n_selected_rows + 1
            selected_rows(:, n_selected_rows) = [l, i_segment, i_T, position_a(i_row), &
                                                 position_b(i_row)]
         END DO
      END DO

   END SUBROUTINE block_rows_within_cutoff

! **************************************************************************************************
!> \brief Y(q) = B(q) Z(q)ᴴ + η diag(Re(B Zᴴ)_ll) of the q with w_q > 0, distributed over the ranks
!>        by the rows l of rows_of_rank as D_ll'(R) in the energy. In rounds of one q per rank,
!>        the owner of q forms the rows of one rank after the other and sends them in messages of
!>        at most message_chunk_GB; only the rows of this rank are kept for all these q.
!> \param ri_rs_kp RI-RS k-point data: basis sets, cell, k mesh, RI-RS grid (ri_rs) and para_env
!> \param B_lP_q B(q) of the q points owned in para_env, MOD(q,P)
!> \param Z_lP_q Z(q) of the same q points
!> \param owned_q indices of the q points of B_lP_q and Z_lP_q, in their order
!> \param weighted_q q points with w_q > 0
!> \param Y_rows Re Y_ll'(q_m) in column 2m - 1 and Im Y_ll'(q_m) in column 2m of a matrix with
!>        leading dimension n_grid times the number of rows of this rank, l' fastest
! **************************************************************************************************
   SUBROUTINE Y_q_on_owned_rows(ri_rs_kp, B_lP_q, Z_lP_q, owned_q, weighted_q, Y_rows)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      COMPLEX(KIND=dp), INTENT(IN)                       :: B_lP_q(:, :, :)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(IN)           :: Z_lP_q(:, :, :)
      INTEGER, INTENT(IN)                                :: owned_q(:), weighted_q(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: Y_rows(:)

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'Y_q_on_owned_rows'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: rows_ZBH(:, :)
      INTEGER :: first_l, first_row, handle, high, i_q, i_rank, i_round, l, last_l, low, m, &
         n_grid, n_local, n_received, n_rounds, n_rows, n_weighted_q, num_pe, offset, &
         rows_per_message
      INTEGER(KIND=int_8)                                :: imaginary_start, real_start
      INTEGER, ALLOCATABLE                               :: n_sent(:), recv_counts(:), &
                                                            recv_displs(:), send_counts(:), &
                                                            send_displs(:), sent_q(:, :)
      REAL(KIND=dp), ALLOCATABLE                         :: recv_buffer(:), send_buffer(:)

      CALL timeset(routineN, handle)

      n_grid = ri_rs_kp%ri_rs%n_grid_points
      num_pe = ri_rs_kp%ri_rs%para_env%num_pe
      CALL rows_of_rank(n_grid, ri_rs_kp%ri_rs%para_env%mepos, num_pe, first_l, last_l)
      n_local = last_l - first_l + 1
      CPASSERT(SIZE(B_lP_q, 2) == SIZE(Z_lP_q, 2))
      n_weighted_q = SIZE(weighted_q)
      ALLOCATE (Y_rows(2_int_8*n_grid*n_local*n_weighted_q))

      ! sent_q(round, rank): index m of the weighted q the rank sends in this round, 0 for none
      ALLOCATE (n_sent(0:num_pe - 1), SOURCE=0)
      DO m = 1, n_weighted_q
         i_rank = MODULO(weighted_q(m), num_pe)
         n_sent(i_rank) = n_sent(i_rank) + 1
      END DO
      n_rounds = MAXVAL(n_sent)
      ALLOCATE (sent_q(n_rounds, 0:num_pe - 1), SOURCE=0)
      n_sent(:) = 0
      DO m = 1, n_weighted_q
         i_rank = MODULO(weighted_q(m), num_pe)
         n_sent(i_rank) = n_sent(i_rank) + 1
         sent_q(n_sent(i_rank), i_rank) = m
      END DO

      ! One message holds at most rows_per_message rows l of every rank (message_chunk_GB), so
      ! that the MPI counts and displacements stay default integers for any number of grid points
      rows_per_message = MAX(1, INT(message_chunk_GB*1.0E9_dp/ &
                                    (16.0_dp*REAL(n_grid, dp)*REAL(num_pe, dp))))
      rows_per_message = MIN(rows_per_message, (n_grid + num_pe - 1)/num_pe)
      ALLOCATE (send_buffer(2*n_grid*rows_per_message*num_pe), &
                recv_buffer(2*n_grid*MIN(rows_per_message, MAX(1, n_local))*num_pe), &
                send_counts(num_pe), send_displs(num_pe), recv_counts(num_pe), recv_displs(num_pe))
      DO i_round = 1, n_rounds
         DO first_row = 1, (n_grid + num_pe - 1)/num_pe, rows_per_message
            send_counts(:) = 0
            send_displs(:) = 0
            m = sent_q(i_round, ri_rs_kp%ri_rs%para_env%mepos)
            IF (m > 0) THEN
               i_q = FINDLOC(owned_q, weighted_q(m), DIM=1)
               offset = 0
               DO i_rank = 0, num_pe - 1
                  CALL rows_of_rank(n_grid, i_rank, num_pe, low, high)
                  low = low + first_row - 1
                  high = MIN(high, low + rows_per_message - 1)
                  n_rows = MAX(0, high - low + 1)
                  send_displs(i_rank + 1) = offset
                  send_counts(i_rank + 1) = 2*n_grid*n_rows
                  IF (n_rows == 0) CYCLE
                  ! Z Bᴴ = (Yᵀ)*: its column l is row l of Y, complex conjugated
                  ALLOCATE (rows_ZBH(n_grid, n_rows))
                  CALL zgemm('N', 'C', n_grid, n_rows, SIZE(Z_lP_q, 2), z_one, &
                             Z_lP_q(:, :, i_q), n_grid, B_lP_q(low:high, :, i_q), n_rows, &
                             z_zero, rows_ZBH, n_grid)
                  DO l = low, high
                     rows_ZBH(l, l - low + 1) = rows_ZBH(l, l - low + 1) + &
                                                ri_rs_kp%ri_rs%tikhonov* &
                                                REAL(rows_ZBH(l, l - low + 1), dp)
                  END DO
                  send_buffer(offset + 1:offset + n_grid*n_rows) = &
                     RESHAPE(REAL(rows_ZBH, dp), [SIZE(rows_ZBH)])
                  send_buffer(offset + n_grid*n_rows + 1:offset + 2*n_grid*n_rows) = &
                     RESHAPE(-AIMAG(rows_ZBH), [SIZE(rows_ZBH)])
                  offset = offset + 2*n_grid*n_rows
                  DEALLOCATE (rows_ZBH)
               END DO
            END IF
            ! Rows first_row, ... of this rank in this message
            n_rows = MAX(0, MIN(rows_per_message, n_local - first_row + 1))
            n_received = 0
            DO i_rank = 0, num_pe - 1
               m = sent_q(i_round, i_rank)
               recv_counts(i_rank + 1) = MERGE(2*n_grid*n_rows, 0, m > 0)
               recv_displs(i_rank + 1) = n_received
               n_received = n_received + recv_counts(i_rank + 1)
            END DO
            CALL ri_rs_kp%ri_rs%para_env%alltoall(send_buffer, send_counts, send_displs, &
                                                  recv_buffer, &
                                                  recv_counts, recv_displs)
            ! Re Y(q_m) of the received rows into column 2m - 1 of Y_rows, Im Y(q_m) into column 2m
            DO i_rank = 0, num_pe - 1
               m = sent_q(i_round, i_rank)
               IF (m == 0 .OR. n_rows == 0) CYCLE
               offset = recv_displs(i_rank + 1)
               real_start = (2_int_8*m - 2)*n_grid*n_local + INT(n_grid, int_8)*(first_row - 1)
               imaginary_start = real_start + INT(n_grid, int_8)*n_local
               Y_rows(real_start + 1:real_start + n_grid*n_rows) = &
                  recv_buffer(offset + 1:offset + n_grid*n_rows)
               Y_rows(imaginary_start + 1:imaginary_start + n_grid*n_rows) = &
                  recv_buffer(offset + n_grid*n_rows + 1:offset + 2*n_grid*n_rows)
            END DO
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE Y_q_on_owned_rows

! **************************************************************************************************
!> \brief N_k B_lp(T) = Re Σ_m w_m B_lp(q_m)* p_m(T) of the cells T with different phases, in the
!>        columns p of the reference RI sets of this rank (reference_ri_sets_of_rank_in_group), from
!>        B(q) of all q with w_q > 0 in the reference RI basis, B_lp(q) = Σ_P B_lP(q) U_pP. Every
!>        rank group holds B(T) once. Every q is owned by one rank, which sends B_lp(q) of the
!>        columns of each position in the rank groups to the ranks at this position, in one alltoall
!>        per chunk of rows l of at most message_chunk_GB; the receiving rank turns each chunk
!>        into B(T) at once: no rank holds B(q) of all rows, and no rank receives columns of
!>        another rank.
!> \param ri_rs_kp RI-RS k-point data: basis sets, cell, k mesh, RI-RS grid (ri_rs) and para_env
!> \param B_lP_q B(q) of the q points owned in para_env, MOD(q,P)
!> \param owned_q indices of the q points of B_lP_q, in their order; N_k + 1 is q = 0 on shifted q
!>        meshes
!> \param weighted_q ascending indices of all q points with w_q > 0 (index_of_minus_q(q) >= q); N_k + 1 is
!>        q = 0 on shifted q meshes
!> \param class_phases weighted phases of the cells with different phases, indexed (2m, class)
!> \param n_ranks_per_rank_group ranks per rank group, consecutive ranks
!> \param rank_in_rank_group position of this rank in its rank group, counted from zero
!> \param kind_flops estimated flops of every RI-atom kind (reference_ri_sets_of_rank_in_group)
!> \param B_lattice N_k B_lp(T) of the columns of this rank, indexed (p, class, l)
! **************************************************************************************************
   SUBROUTINE B_lattice_of_own_ri_columns(ri_rs_kp, B_lP_q, owned_q, weighted_q, class_phases, &
                                          n_ranks_per_rank_group, rank_in_rank_group, kind_flops, &
                                          B_lattice)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      COMPLEX(KIND=dp), INTENT(IN)                       :: B_lP_q(:, :, :)
      INTEGER, INTENT(IN)                                :: owned_q(:), weighted_q(:)
      REAL(KIND=dp), INTENT(IN)                          :: class_phases(:, :)
      INTEGER, INTENT(IN)                                :: n_ranks_per_rank_group, &
                                                            rank_in_rank_group
      REAL(KIND=dp), INTENT(IN)                          :: kind_flops(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: B_lattice(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'B_lattice_of_own_ri_columns'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: B_ref(:, :)
      INTEGER :: c, first_l, first_P, handle, i_col, i_owned_q, i_position, i_q, i_rank, i_recv, &
         i_send, im_row, l, last_l, last_P, m_of_q, n_class, n_cols, n_grid, n_owned, n_phase, &
         n_rows, num_pe, offset, rows_per_chunk
      INTEGER, ALLOCATABLE :: col_offset(:, :), col_offset_of_position(:), functions(:, :, :), &
         functions_of_position(:, :), m_displs(:), m_of_rank(:), n_owned_of_rank(:), owned_i_q(:), &
         owned_m(:), position_offset(:), recv_counts(:), recv_displs(:), send_counts(:), &
         send_displs(:), sets(:, :)
      REAL(KIND=dp), ALLOCATABLE                         :: buffer(:, :, :), recv_buffer(:), &
                                                            send_buffer(:), set_share(:, :), &
                                                            U_atom(:, :, :)

      CALL timeset(routineN, handle)

      CALL contracted_ri_coefficients(ri_rs_kp, U_atom)
      n_grid = SIZE(B_lP_q, 1)
      n_phase = SIZE(class_phases, 1)
      n_class = SIZE(class_phases, 2)
      num_pe = ri_rs_kp%ri_rs%para_env%num_pe

      ! Columns of every position in the rank groups, one after the other in the sent rows
      ALLOCATE (functions(2, ri_rs_kp%ri_rs%n_atom, 0:n_ranks_per_rank_group - 1), &
                col_offset(ri_rs_kp%ri_rs%n_atom + 1, 0:n_ranks_per_rank_group - 1), &
                position_offset(0:n_ranks_per_rank_group))
      position_offset(0) = 0
      DO i_position = 0, n_ranks_per_rank_group - 1
         CALL reference_ri_sets_of_rank_in_group(ri_rs_kp, n_ranks_per_rank_group, i_position, &
                                                 kind_flops, sets, functions_of_position, &
                                                 col_offset_of_position, set_share)
         functions(:, :, i_position) = functions_of_position
         col_offset(:, i_position) = col_offset_of_position
         position_offset(i_position + 1) = position_offset(i_position) + &
                                           col_offset(ri_rs_kp%ri_rs%n_atom + 1, i_position)
      END DO
      n_cols = col_offset(ri_rs_kp%ri_rs%n_atom + 1, rank_in_rank_group)

      ! Positions m in weighted_q of the q points of every rank
      ALLOCATE (owned_m(SIZE(owned_q)), owned_i_q(SIZE(owned_q)))
      n_owned = 0
      DO i_q = 1, SIZE(owned_q)
         m_of_q = FINDLOC(weighted_q, owned_q(i_q), DIM=1)
         IF (m_of_q == 0) CYCLE
         n_owned = n_owned + 1
         owned_m(n_owned) = m_of_q
         owned_i_q(n_owned) = i_q
      END DO
      ALLOCATE (n_owned_of_rank(num_pe), m_displs(num_pe), m_of_rank(SIZE(weighted_q)))
      CALL ri_rs_kp%ri_rs%para_env%allgather(n_owned, n_owned_of_rank)
      CPASSERT(SUM(n_owned_of_rank) == SIZE(weighted_q))
      m_displs(1) = 0
      DO i_rank = 2, num_pe
         m_displs(i_rank) = m_displs(i_rank - 1) + n_owned_of_rank(i_rank - 1)
      END DO
      CALL ri_rs_kp%ri_rs%para_env%allgatherv(owned_m(1:n_owned), m_of_rank, n_owned_of_rank, &
                                              m_displs)

      rows_per_chunk = &
         MAX(1, MIN(n_grid, &
                    INT(message_chunk_GB*1.0E9_dp/ &
                        (16.0_dp*REAL(SIZE(weighted_q), dp)* &
                         REAL(MAX(1, MAXVAL(position_offset(1:) - &
                                            position_offset(:n_ranks_per_rank_group - 1))), &
                              dp)))))
      ALLOCATE (B_lattice(n_cols, n_class, n_grid), buffer(n_phase, n_cols, rows_per_chunk), &
                send_buffer(MAX(1, 2*n_owned*position_offset(n_ranks_per_rank_group)* &
                                rows_per_chunk)), &
                recv_buffer(MAX(1, n_phase*n_cols*rows_per_chunk)), &
                send_counts(num_pe), send_displs(num_pe), recv_counts(num_pe), recv_displs(num_pe))
      DO first_l = 1, n_grid, rows_per_chunk
         last_l = MIN(first_l + rows_per_chunk - 1, n_grid)
         n_rows = last_l - first_l + 1
         ! Re and Im B_lp(q) of the owned q, (2k - 1, p, l) and (2k, p, l), for the columns of each
         ! position; the ranks at one position read the same part of send_buffer
         DO i_position = 0, n_ranks_per_rank_group - 1
            offset = 2*n_owned*position_offset(i_position)*n_rows
            DO i_owned_q = 1, n_owned
               DO c = 1, ri_rs_kp%ri_rs%n_atom
                  IF (functions(1, c, i_position) > functions(2, c, i_position)) CYCLE
                  first_P = ri_rs_kp%i_RI_start_from_atom(c)
                  last_P = ri_rs_kp%i_RI_end_from_atom(c)
                  ALLOCATE (B_ref, SOURCE=MATMUL(B_lP_q(first_l:last_l, first_P:last_P, &
                                                        owned_i_q(i_owned_q)), &
                                                 TRANSPOSE(U_atom(functions(1, c, i_position): &
                                                                  functions(2, c, i_position), &
                                                                  1:last_P - first_P + 1, c))))
                  DO l = 1, n_rows
                     DO i_col = 1, SIZE(B_ref, 2)
                        i_send = offset + 2*i_owned_q - 1 + &
                                 2*n_owned*(col_offset(c, i_position) + i_col - 1) + &
                                 2*n_owned*(position_offset(i_position + 1) - &
                                            position_offset(i_position))*(l - 1)
                        send_buffer(i_send) = REAL(B_ref(l, i_col), dp)
                        send_buffer(i_send + 1) = AIMAG(B_ref(l, i_col))
                     END DO
                  END DO
                  DEALLOCATE (B_ref)
               END DO
            END DO
         END DO
         DO i_rank = 1, num_pe
            i_position = MODULO(i_rank - 1, n_ranks_per_rank_group)
            send_counts(i_rank) = 2*n_owned*(position_offset(i_position + 1) - &
                                             position_offset(i_position))*n_rows
            send_displs(i_rank) = 2*n_owned*position_offset(i_position)*n_rows
            recv_counts(i_rank) = 2*n_owned_of_rank(i_rank)*n_cols*n_rows
         END DO
         recv_displs(1) = 0
         DO i_rank = 2, num_pe
            recv_displs(i_rank) = recv_displs(i_rank - 1) + recv_counts(i_rank - 1)
         END DO
         CALL ri_rs_kp%ri_rs%para_env%alltoall(send_buffer, send_counts, send_displs, &
                                               recv_buffer, recv_counts, recv_displs)
         ! Re B_lp(q_m) into row 2m - 1 of buffer, Im B_lp(q_m) into row 2m
         DO i_rank = 1, num_pe
            DO i_owned_q = 1, n_owned_of_rank(i_rank)
               im_row = 2*m_of_rank(m_displs(i_rank) + i_owned_q)
               DO l = 1, n_rows
                  DO i_col = 1, n_cols
                     i_recv = recv_displs(i_rank) + 2*i_owned_q - 1 + &
                              2*n_owned_of_rank(i_rank)*(i_col - 1) + &
                              2*n_owned_of_rank(i_rank)*n_cols*(l - 1)
                     buffer(im_row - 1, i_col, l) = recv_buffer(i_recv)
                     buffer(im_row, i_col, l) = recv_buffer(i_recv + 1)
                  END DO
               END DO
            END DO
         END DO
         !$OMP PARALLEL DO DEFAULT(NONE) SHARED(buffer, class_phases, B_lattice, first_l, &
         !$OMP        last_l, n_class, n_cols, n_phase) PRIVATE(l)
         DO l = first_l, last_l
            CALL dgemm('T', 'N', n_cols, n_class, n_phase, 1.0_dp, &
                       buffer(:, :, l - first_l + 1), n_phase, class_phases, n_phase, 0.0_dp, &
                       B_lattice(:, :, l), MAX(1, n_cols))
         END DO
         !$OMP END PARALLEL DO
      END DO
      DEALLOCATE (buffer, send_buffer, recv_buffer)

      CALL timestop(handle)

   END SUBROUTINE B_lattice_of_own_ri_columns

! **************************************************************************************************
!> \brief Image cells R (indices of index_to_cell_3c) whose AO values are nonzero on at least one
!>        grid point.
!> \param ri_rs_kp RI-RS k-point data: basis sets, cell, k mesh, RI-RS grid (ri_rs) and para_env
!> \param active_cells indices of these image cells in index_to_cell_3c, ascending
! **************************************************************************************************
   SUBROUTINE image_cells_with_ao_values(ri_rs_kp, active_cells)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: active_cells(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'image_cells_with_ao_values'

      INTEGER                                            :: handle, i_cell, n_active
      INTEGER, ALLOCATABLE                               :: cells_with_values(:)
      REAL(KIND=dp), ALLOCATABLE                         :: values_dense(:, :)

      CALL timeset(routineN, handle)

      ALLOCATE (values_dense(ri_rs_kp%ri_rs%n_grid_points, ri_rs_kp%n_ao), &
                cells_with_values(SIZE(ri_rs_kp%ao_image_cells, 2)))
      n_active = 0
      DO i_cell = 1, SIZE(ri_rs_kp%ao_image_cells, 2)
         CALL ao_image_values_on_grid(ri_rs_kp, ri_rs_kp%ri_rs%grid_points, i_cell, values_dense)
         IF (.NOT. ANY(values_dense /= 0.0_dp)) CYCLE
         n_active = n_active + 1
         cells_with_values(n_active) = i_cell
      END DO
      ALLOCATE (active_cells, SOURCE=cells_with_values(1:n_active))
      DEALLOCATE (values_dense, cells_with_values)

      CALL timestop(handle)

   END SUBROUTINE image_cells_with_ao_values

! **************************************************************************************************
!> \brief AO values and gradients ϕ_μ^R(r_l), ∇ϕ_μ^R(r_l) of the atom images (a, R) of the given
!>        image cells on the rows first_l, ..., last_l, stored only on the rows l where an AO of the
!>        image is nonzero.
!> \param ri_rs_kp RI-RS k-point data: basis sets, cell, k mesh, RI-RS grid (ri_rs) and para_env
!> \param cells image cells R_i (indices of index_to_cell_3c)
!> \param first_l first grid row l
!> \param last_l last grid row l
!> \param row_start the rows of image (a, R_i) are rows_of(row_start(a, i)), ...,
!>        rows_of(next_row_start(a, i) - 1), ascending
!> \param rows_of grid rows l with nonzero AO values of every atom image, image after image (atom
!>        fastest, then image cell)
!> \param value_start ϕ_μ^R(r_l) for the k-th row of image (a, R_i) is ao_values(value_start(a, i) +
!>        (k - 1) n_μ + μ), μ counted within the atom
!> \param ao_values ϕ_μ^R(r_l) on the rows of rows_of, see value_start
!> \param ao_gradients ∇ϕ_μ^R(r_l), indexed (Cartesian direction, index of ao_values)
! **************************************************************************************************
   SUBROUTINE ao_values_on_nonzero_rows(ri_rs_kp, cells, first_l, last_l, row_start, rows_of, &
                                        value_start, ao_values, ao_gradients)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      INTEGER, INTENT(IN)                                :: cells(:), first_l, last_l
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: row_start(:, :), rows_of(:), &
                                                            value_start(:, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: ao_values(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT), OPTIONAL  :: ao_gradients(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'ao_values_on_nonzero_rows'

      INTEGER                                            :: a, first_ao, handle, i, k, l, last_ao, &
                                                            n_ao, n_cells, n_values
      INTEGER, ALLOCATABLE                               :: n_rows(:, :)
      REAL(KIND=dp), ALLOCATABLE                         :: gradients_dense(:, :, :), &
                                                            values_dense(:, :)

      CALL timeset(routineN, handle)

      n_cells = SIZE(cells)
      ! Number of nonzero rows of every atom image
      ASSOCIATE (points => ri_rs_kp%ri_rs%grid_points(:, first_l:last_l))
         ALLOCATE (values_dense(SIZE(points, 2), ri_rs_kp%n_ao), n_rows(ri_rs_kp%ri_rs%n_atom, &
                                                                        n_cells))
         DO i = 1, n_cells
            CALL ao_image_values_on_grid(ri_rs_kp, points, cells(i), values_dense)
            DO a = 1, ri_rs_kp%ri_rs%n_atom
               first_ao = ri_rs_kp%i_ao_start_from_atom(a)
               last_ao = ri_rs_kp%i_ao_end_from_atom(a)
               n_rows(a, i) = COUNT(ANY(values_dense(:, first_ao:last_ao) /= 0.0_dp, DIM=2))
            END DO
         END DO
         ! value_start and the indices of ao_values are default integers
         IF (SUM(MATMUL(INT(ri_rs_kp%i_ao_end_from_atom - ri_rs_kp%i_ao_start_from_atom + 1, int_8), &
                        INT(n_rows, int_8))) > INT(HUGE(0), int_8)) THEN
            CALL cp_abort(__LOCATION__, &
                          "RI_RS_RPA forces and stress: the values of the atomic orbitals at "// &
                          "the RI-RS grid points are more than 2^31 numbers.")
         END IF
         ALLOCATE (row_start(ri_rs_kp%ri_rs%n_atom, n_cells + 1), &
                   value_start(ri_rs_kp%ri_rs%n_atom, n_cells))
         k = 1
         n_values = 0
         DO i = 1, n_cells
            DO a = 1, ri_rs_kp%ri_rs%n_atom
               row_start(a, i) = k
               value_start(a, i) = n_values
               k = k + n_rows(a, i)
               n_values = n_values + &
                          n_rows(a, i)* &
                          (ri_rs_kp%i_ao_end_from_atom(a) - ri_rs_kp%i_ao_start_from_atom(a) + 1)
            END DO
         END DO
         row_start(:, n_cells + 1) = k
         ALLOCATE (rows_of(k - 1), ao_values(n_values))
         IF (PRESENT(ao_gradients)) ALLOCATE (ao_gradients(3, n_values), &
                                              gradients_dense(3, SIZE(points, 2), ri_rs_kp%n_ao))

         DO i = 1, n_cells
            IF (PRESENT(ao_gradients)) THEN
               CALL ao_image_values_on_grid(ri_rs_kp, points, cells(i), values_dense, gradients_dense)
            ELSE
               CALL ao_image_values_on_grid(ri_rs_kp, points, cells(i), values_dense)
            END IF
            DO a = 1, ri_rs_kp%ri_rs%n_atom
               first_ao = ri_rs_kp%i_ao_start_from_atom(a)
               last_ao = ri_rs_kp%i_ao_end_from_atom(a)
               n_ao = last_ao - first_ao + 1
               k = row_start(a, i)
               n_values = value_start(a, i)
               DO l = 1, SIZE(points, 2)
                  IF (ALL(values_dense(l, first_ao:last_ao) == 0.0_dp)) CYCLE
                  rows_of(k) = first_l + l - 1
                  ao_values(n_values + 1:n_values + n_ao) = values_dense(l, first_ao:last_ao)
                  IF (PRESENT(ao_gradients)) ao_gradients(:, n_values + 1:n_values + n_ao) = &
                     gradients_dense(:, l, first_ao:last_ao)
                  k = k + 1
                  n_values = n_values + last_ao - first_ao + 1
               END DO
            END DO
         END DO
      END ASSOCIATE
      DEALLOCATE (values_dense, n_rows)
      IF (PRESENT(ao_gradients)) DEALLOCATE (gradients_dense)

      CALL timestop(handle)

   END SUBROUTINE ao_values_on_nonzero_rows

! **************************************************************************************************
!> \brief Cells T whose weighted phases p_m(T) of all q_m are equal up to one sign s(T) = ±1 (cells
!>        that differ by a lattice vector of the supercell of the k mesh; on an even, shifted
!>        Monkhorst-Pack mesh such cells have opposite phases): B_lp(T) = Re Σ_m w_m B_lp(q_m)*
!>        p_m(T) = s(T) B_lp(class) + B_lp(constant), where the constant part holds the q_m
!>        whose phase is the same for all T (q = 0) and is the last class.
!> \param cell_phases weighted phases, indexed (2m, T) (weighted_cell_phases)
!> \param phase_class class of every cell T times its sign s(T)
!> \param class_phases phases of every class without the constant entries, indexed (2m, class), and
!>        the constant entries as the last class
! **************************************************************************************************
   SUBROUTINE cells_with_equal_phases(cell_phases, phase_class, class_phases)
      REAL(KIND=dp), INTENT(IN)                          :: cell_phases(:, :)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: phase_class(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: class_phases(:, :)

      REAL(KIND=dp), PARAMETER                           :: equal_phases = 1.0E-10_dp

      INTEGER                                            :: i_class, i_T, m, n_cells, n_class, &
                                                            n_phase
      INTEGER, ALLOCATABLE                               :: first_cell(:)
      LOGICAL, ALLOCATABLE                               :: constant(:)
      REAL(KIND=dp), ALLOCATABLE                         :: varying_phases(:, :)

      n_phase = SIZE(cell_phases, 1)
      n_cells = SIZE(cell_phases, 2)
      ALLOCATE (constant(n_phase))
      DO m = 1, n_phase
         constant(m) = ALL(ABS(cell_phases(m, :) - cell_phases(m, 1)) <= equal_phases)
      END DO
      ALLOCATE (varying_phases, SOURCE=cell_phases)
      DO m = 1, n_phase
         IF (constant(m)) varying_phases(m, :) = 0.0_dp
      END DO
      ALLOCATE (phase_class(n_cells), first_cell(n_cells))
      n_class = 0
      DO i_T = 1, n_cells
         phase_class(i_T) = 0
         DO i_class = 1, n_class
            IF (MAXVAL(ABS(varying_phases(:, i_T) - &
                           varying_phases(:, first_cell(i_class)))) <= equal_phases) THEN
               phase_class(i_T) = i_class
               EXIT
            END IF
            IF (MAXVAL(ABS(varying_phases(:, i_T) + &
                           varying_phases(:, first_cell(i_class)))) <= equal_phases) THEN
               phase_class(i_T) = -i_class
               EXIT
            END IF
         END DO
         IF (phase_class(i_T) /= 0) CYCLE
         n_class = n_class + 1
         first_cell(n_class) = i_T
         phase_class(i_T) = n_class
      END DO
      ALLOCATE (class_phases(n_phase, n_class + 1))
      class_phases(:, 1:n_class) = varying_phases(:, first_cell(1:n_class))
      class_phases(:, n_class + 1) = MERGE(cell_phases(:, 1), 0.0_dp, constant)

   END SUBROUTINE cells_with_equal_phases

! **************************************************************************************************
!> \brief Weighted phases of the q with w_q > 0 for a list of cells: cell_phases(2m - 1, T) = w_m Re
!>        p(q_m, T) and cell_phases(2m, T) = w_m Im p(q_m, T) with the phases p of
!>        cell_to_k_transform, so that for X(q) with real and imaginary parts at 2m - 1 and 2m, Σ_m
!>        X_m cell_phases(m, T) = Re Σ_q w_q X(q)* p(q,T).
!> \param ri_rs_kp RI-RS k-point data: basis sets, cell, k mesh, RI-RS grid (ri_rs) and para_env
!> \param weighted_q indices of the q points with w_q > 0; N_k + 1 is q = 0 on shifted q meshes
!> \param index_of_minus_q index of -q
!> \param cells integer cell vectors T, indexed (3, cell)
!> \param cell_phases weighted phases, indexed (2m - 1 and 2m for the m-th q point, cell T)
! **************************************************************************************************
   SUBROUTINE weighted_cell_phases(ri_rs_kp, weighted_q, index_of_minus_q, cells, cell_phases)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      INTEGER, INTENT(IN)                                :: weighted_q(:), index_of_minus_q(:), &
                                                            cells(:, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: cell_phases(:, :)

      COMPLEX(KIND=dp), ALLOCATABLE                      :: phases(:, :)
      INTEGER                                            :: m
      REAL(KIND=dp)                                      :: weight

      CALL cell_phases_of_q(ri_rs_kp, weighted_q, cells, phases)
      ALLOCATE (cell_phases(2*SIZE(weighted_q), SIZE(cells, 2)))
      DO m = 1, SIZE(weighted_q)
         weight = MERGE(2.0_dp, 1.0_dp, index_of_minus_q(weighted_q(m)) > weighted_q(m))
         cell_phases(2*m - 1, :) = weight*REAL(phases(:, m), dp)
         cell_phases(2*m, :) = weight*AIMAG(phases(:, m))
      END DO

   END SUBROUTINE weighted_cell_phases

! **************************************************************************************************
!> \brief Phases p(q, T) of cell_to_k_transform for q points of the mesh of χ and, on even k
!>        meshes where q = 0 is not a mesh point, for q = 0 as the q point N_k + 1 (p = 1).
!> \param ri_rs_kp RI-RS k-point data: basis sets, cell, k mesh, RI-RS grid (ri_rs) and para_env
!> \param q_indices ascending indices of the q points
!> \param cells integer cell vectors T, indexed (3, cell)
!> \param phases indexed (cell, q)
! **************************************************************************************************
   SUBROUTINE cell_phases_of_q(ri_rs_kp, q_indices, cells, phases)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      INTEGER, INTENT(IN)                                :: q_indices(:), cells(:, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: phases(:, :)

      COMPLEX(KIND=dp), ALLOCATABLE                      :: phases_mesh(:, :)
      INTEGER                                            :: n_mesh

      n_mesh = COUNT(q_indices <= ri_rs_kp%nkp)
      ALLOCATE (phases(SIZE(cells, 2), SIZE(q_indices)))
      phases(:, n_mesh + 1:) = z_one
      IF (n_mesh == 0) RETURN
      CALL cell_phases_at_k_points(ri_rs_kp, cells, &
                                   ri_rs_kp%qpoints%xkp(:, q_indices(1:n_mesh)), &
                                   phases_mesh)
      phases(:, 1:n_mesh) = phases_mesh

   END SUBROUTINE cell_phases_of_q

! **************************************************************************************************
!> \brief Phases p(k,R) with which cell_to_k_transform forms F(k) = Σ_R p(k,R) F(R), obtained as
!>        the transform of unit images.
!> \param ri_rs_kp k mesh of the SCF without symmetry (size and transform of cell_to_k_transform)
!> \param cells integer cell vectors R, indexed (3, cell)
!> \param xkp k points in fractional coordinates, indexed (3, k)
!> \param phases p(k,R), indexed (cell, k)
! **************************************************************************************************
   SUBROUTINE cell_phases_at_k_points(ri_rs_kp, cells, xkp, phases)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      INTEGER, INTENT(IN)                                :: cells(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: xkp(:, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: phases(:, :)

      COMPLEX(KIND=dp), ALLOCATABLE                      :: phases_images(:, :, :)
      INTEGER                                            :: i_cell, n_cells
      REAL(KIND=dp), ALLOCATABLE                         :: unit_images(:, :, :)

      n_cells = SIZE(cells, 2)
      IF (SIZE(xkp, 2) == 0) THEN
         ALLOCATE (phases(n_cells, 0))
         RETURN
      END IF
      ALLOCATE (unit_images(n_cells, 1, n_cells), SOURCE=0.0_dp)
      DO i_cell = 1, n_cells
         unit_images(i_cell, 1, i_cell) = 1.0_dp
      END DO
      ALLOCATE (phases_images(n_cells, 1, SIZE(xkp, 2)))
      CALL cell_to_k_transform(unit_images, cells, xkp, ri_rs_kp%kpoints%nkp_grid, &
                               phases_images, ri_rs_kp%kpoints%rskp_transform)
      ALLOCATE (phases, SOURCE=phases_images(:, 1, :))

   END SUBROUTINE cell_phases_at_k_points

! **************************************************************************************************
!> \brief Rows of a block (a 0, b S'|c T') whose AO values and gradients give products below the
!>        screening threshold with the largest integral or integral derivative of the
!>        symmetry-unique block are removed from the selected rows, before the block is rotated.
!> \param pair the pair (a 0, b S') with its segments
!> \param block_max largest absolute integral or integral derivative of the symmetry-unique block
!> \param row_start first entry in rows_of of every atom image, indexed (atom a, image cell i)
!>        (ao_values_on_nonzero_rows)
!> \param row_max largest AO value or AO gradient of the image on every row, in the layout of
!>        rows_of
!> \param threshold rows with block_max times row_max of a times row_max of b at or below it are
!>        removed
!> \param selected_rows rows from block_rows_within_cutoff, reduced to the rows kept
!> \param n_selected_rows number of rows in selected_rows, on return the number of rows kept
! **************************************************************************************************
   SUBROUTINE rows_above_screening_threshold(pair, block_max, row_start, row_max, threshold, &
                                             selected_rows, n_selected_rows)
      TYPE(analytic_pair_type), INTENT(IN)               :: pair
      REAL(KIND=dp), INTENT(IN)                          :: block_max
      INTEGER, INTENT(IN)                                :: row_start(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: row_max(:), threshold
      INTEGER, INTENT(INOUT)                             :: selected_rows(:, :), n_selected_rows

      INTEGER                                            :: i, j, k, n_keep

      n_keep = 0
      DO k = 1, n_selected_rows
         i = pair%seg_image(1, selected_rows(2, k))
         j = pair%seg_image(2, selected_rows(2, k))
         IF (block_max*row_max(row_start(pair%atom_a, i) + selected_rows(4, k) - 1)* &
             row_max(row_start(pair%atom_b, j) + selected_rows(5, k) - 1) <= threshold) CYCLE
         n_keep = n_keep + 1
         selected_rows(:, n_keep) = selected_rows(:, k)
      END DO
      n_selected_rows = n_keep

   END SUBROUTINE rows_above_screening_threshold

! **************************************************************************************************
!> \brief Estimated grid rows of all blocks of the orbit of a symmetry-unique block within the
!>        cutoff of their RI centre, the rows over which add_forces_stress_of_orbit contracts at
!>        most: the shared rows of every segment, all of them for a segment sphere inside the cutoff
!>        sphere, otherwise the volume fraction of the segment sphere inside the cutoff sphere (lens
!>        of two spheres).
!> \param ri_rs_kp RI-RS k-point data: basis sets, cell, k mesh, RI-RS grid (ri_rs) and para_env
!> \param space_group space group of the crystal (crystal_space_group)
!> \param unique_block_index packed index of the symmetry-unique block (unique_integral_block)
!> \param pairs pairs (a 0, b S') with their segments, index ((a - 1) n_atom + b - 1) n_shifts_nu +
!>        index of S'
!> \param nu_lookup index of every cell of the bounding box of the differences S' in their list,
!>        zero if absent (cell_lookup_table)
!> \param nu_lower lowest cell of the box of nu_lookup
!> \param n_shifts_nu number of differences S' = S - R of two image cells
!> \param cells_active integer cell vectors of the image cells with nonzero AO values, indexed (3,
!>        image cell)
!> \param d_lookup index of every cell of the bounding box of the cells T of d(T) in their list,
!>        zero if absent (cell_lookup_table)
!> \param d_lower lowest cell of the box of d_lookup
!> \param cutoffs d_lP cutoff radius R_cut of every RI atom [bohr] (compute_d_lP_cutoffs)
!> \return estimated number of grid rows
! **************************************************************************************************
   FUNCTION estimated_rows_of_orbit(ri_rs_kp, space_group, unique_block_index, pairs, nu_lookup, &
                                    nu_lower, n_shifts_nu, cells_active, d_lookup, d_lower, &
                                    cutoffs) RESULT(n_rows)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(space_group_type), INTENT(IN)                 :: space_group
      INTEGER(KIND=int_8), INTENT(IN)                    :: unique_block_index
      TYPE(analytic_pair_type), INTENT(IN)               :: pairs(:)
      INTEGER, INTENT(IN)                                :: nu_lookup(:, :, :), nu_lower(3), &
                                                            n_shifts_nu, cells_active(:, :), &
                                                            d_lookup(:, :, :), d_lower(3)
      REAL(KIND=dp), INTENT(IN)                          :: cutoffs(:)
      INTEGER(KIND=int_8)                                :: n_rows

      INTEGER                                            :: c, i_orbit_block, i_pair, i_segment, &
                                                            i_shift_nu, n_orbit_blocks
      INTEGER, ALLOCATABLE                               :: orbit_block(:, :)
      REAL(KIND=dp)                                      :: center(3), distance, fraction, r, rc, &
                                                            rows

      rows = 0.0_dp
      CALL distinct_integral_blocks_of_orbit(space_group, unique_block_index, n_orbit_blocks, orbit_block)
      DO i_orbit_block = 1, n_orbit_blocks
         i_shift_nu = cell_lookup(nu_lookup, nu_lower, orbit_block(3:5, i_orbit_block))
         IF (i_shift_nu == 0) CYCLE
         i_pair = ((orbit_block(1, i_orbit_block) - 1)*ri_rs_kp%ri_rs%n_atom + &
                   orbit_block(2, i_orbit_block) - 1)*n_shifts_nu + i_shift_nu
         c = orbit_block(6, i_orbit_block)
         rc = cutoffs(c)
         center(:) = image_position(ri_rs_kp, c, orbit_block(7:9, i_orbit_block))
         ASSOCIATE (pair => pairs(i_pair))
            DO i_segment = 1, pair%n_seg
               distance = NORM2(center - pair%seg_center(:, i_segment))
               r = pair%seg_radius(i_segment)
               IF (distance - r > rc) CYCLE
               IF (cell_lookup(d_lookup, d_lower, cells_active(:, pair%seg_image(1, i_segment)) + &
                               orbit_block(7:9, i_orbit_block)) == 0) CYCLE
               IF (distance + r <= rc) THEN
                  fraction = 1.0_dp
               ELSE IF (distance + rc <= r) THEN
                  fraction = (rc/r)**3
               ELSE
                  fraction = (rc + r - distance)**2* &
                             (distance**2 + 2.0_dp*distance*(rc + r) - &
                              3.0_dp*(rc - r)**2)/(16.0_dp*distance*r**3)
               END IF
               rows = rows + fraction*REAL(pair%seg_n_rows(i_segment), dp)
            END DO
         END ASSOCIATE
      END DO
      n_rows = NINT(rows, KIND=int_8)

   END FUNCTION estimated_rows_of_orbit

! **************************************************************************************************
!> \brief Rows l and cells T of B(T) within the d_lP cutoff of every RI atom c, |r_l - R_c - T| <=
!>        R_cut(c), the entries (l, P, T) of d_lP(T) (forces_stress_from_d_lP_quadrature): the
!>        entries of row l of atom c are entry_start(l, c) to entry_start(l + 1, c) - 1, with the
!>        cells in ascending order.
!> \param ri_rs_kp RI-RS k-point data: basis sets, cell, k mesh, RI-RS grid (ri_rs) and para_env
!> \param cells_d cells T of d(T)
!> \param cutoffs d_lP cutoff of every atom
!> \param entry_start first entry of every row l and atom c, indexed (l, c); entry_start(n_grid + 1,
!>        c) is the first entry of atom c + 1
!> \param entry_cell index of the cell T in cells_d of every entry
! **************************************************************************************************
   SUBROUTINE lattice_rows_within_cutoff(ri_rs_kp, cells_d, cutoffs, entry_start, entry_cell)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      INTEGER, INTENT(IN)                                :: cells_d(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: cutoffs(:)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: entry_start(:, :), entry_cell(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'lattice_rows_within_cutoff'

      INTEGER                                            :: c, handle, i_T, l, n, n_cells_d, n_grid
      INTEGER, ALLOCATABLE                               :: n_entries(:, :)
      REAL(KIND=dp)                                      :: radius2
      REAL(KIND=dp), ALLOCATABLE                         :: centers(:, :)

      CALL timeset(routineN, handle)

      n_grid = ri_rs_kp%ri_rs%n_grid_points
      n_cells_d = SIZE(cells_d, 2)
      ALLOCATE (n_entries(n_grid, ri_rs_kp%ri_rs%n_atom), entry_start(n_grid + 1, &
                                                                      ri_rs_kp%ri_rs%n_atom), &
                centers(3, n_cells_d))
      DO c = 1, ri_rs_kp%ri_rs%n_atom
         DO i_T = 1, n_cells_d
            centers(:, i_T) = image_position(ri_rs_kp, c, cells_d(:, i_T))
         END DO
         radius2 = (cutoffs(c)*(1.0_dp + cutoff_widening))**2
         !$OMP PARALLEL DO DEFAULT(NONE) SHARED(ri_rs_kp, c, centers, radius2, n_entries, n_cells_d, &
         !$OMP        n_grid) PRIVATE(l)
         DO l = 1, n_grid
            n_entries(l, &
                      c) = COUNT(SUM((centers - &
                                      SPREAD(ri_rs_kp%ri_rs%grid_points(:, l), 2, n_cells_d))**2, &
                                     DIM=1) <= radius2)
         END DO
         !$OMP END PARALLEL DO
      END DO
      n = 1
      DO c = 1, ri_rs_kp%ri_rs%n_atom
         DO l = 1, n_grid
            entry_start(l, c) = n
            n = n + n_entries(l, c)
         END DO
         entry_start(n_grid + 1, c) = n
      END DO
      ALLOCATE (entry_cell(n - 1))
      DO c = 1, ri_rs_kp%ri_rs%n_atom
         DO i_T = 1, n_cells_d
            centers(:, i_T) = image_position(ri_rs_kp, c, cells_d(:, i_T))
         END DO
         radius2 = (cutoffs(c)*(1.0_dp + cutoff_widening))**2
         !$OMP PARALLEL DO DEFAULT(NONE) &
         !$OMP SHARED(ri_rs_kp, c, centers, radius2, entry_start, entry_cell, n_cells_d, n_grid) &
         !$OMP PRIVATE(i_T, l, n)
         DO l = 1, n_grid
            n = entry_start(l, c)
            DO i_T = 1, n_cells_d
               IF (SUM((centers(:, i_T) - ri_rs_kp%ri_rs%grid_points(:, l))**2) > radius2) CYCLE
               entry_cell(n) = i_T
               n = n + 1
            END DO
         END DO
         !$OMP END PARALLEL DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE lattice_rows_within_cutoff

! **************************************************************************************************
!> \brief Storage of N_k B_lp(T) for the rows first_l to last_l and their cells T of
!>        lattice_rows_within_cutoff, columns p of atom c after col_offset(c), atom after atom.
!> \param ri_rs_kp RI-RS k-point data: basis sets, cell, k mesh, RI-RS grid (ri_rs) and para_env
!> \param col_offset columns p of atom c are col_offset(c) + 1, ..., col_offset(c + 1)
!> \param entry_start see lattice_rows_within_cutoff
!> \param first_l first row l of B_lattice
!> \param last_l last row l of B_lattice
!> \param B_lattice B(T) of the entries of atom c of the rows first_l to last_l, indexed (p, entry),
!>        atom after atom
!> \param value_start position in B_lattice before the first entry of every atom
! **************************************************************************************************
   SUBROUTINE allocate_B_lattice_rows(ri_rs_kp, col_offset, entry_start, first_l, last_l, B_lattice, &
                                      value_start)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      INTEGER, INTENT(IN)                                :: col_offset(:), entry_start(:, :), &
                                                            first_l, last_l
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: B_lattice(:)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: value_start(:)

      INTEGER                                            :: c
      INTEGER(KIND=int_8)                                :: first

      ALLOCATE (value_start(ri_rs_kp%ri_rs%n_atom))
      first = 0
      DO c = 1, ri_rs_kp%ri_rs%n_atom
         value_start(c) = INT(first)
         first = first + INT(col_offset(c + 1) - col_offset(c), int_8)* &
                 INT(entry_start(last_l + 1, c) - entry_start(first_l, c), int_8)
      END DO
      IF (first >= HUGE(0)) THEN
         CALL cp_abort(__LOCATION__, &
                       "RI_RS_RPA forces and stress: the lattice sum of the fit coefficients "// &
                       "for the RI-RS grid points of one MPI rank has more than 2^31 "// &
                       "numbers. Use more MPI ranks.")
      END IF
      ALLOCATE (B_lattice(first))

   END SUBROUTINE allocate_B_lattice_rows

! **************************************************************************************************
!> \brief N_k B_lp(T) = Re Σ_m w_m B_lp(q_m)* p_m(T) of the rows chunk_first to chunk_last and their
!>        cells T of lattice_rows_within_cutoff, one matrix product per atom and row, so that every
!>        row of B(T) is formed once instead of once per block.
!> \param ri_rs_kp RI-RS k-point data: basis sets, cell, k mesh, RI-RS grid (ri_rs) and para_env
!> \param B_chunk Re B_lp(q_m) and Im B_lp(q_m) of these rows, indexed (2m, p, l - chunk_first + 1)
!> \param cell_phases weighted phases of the cells of d(T), indexed (2m, T) (weighted_cell_phases)
!> \param col_offset columns p of atom c start after col_offset(c)
!> \param entry_start see lattice_rows_within_cutoff
!> \param entry_cell index of the cell T in cells_d of every entry (lattice_rows_within_cutoff)
!> \param first_l first row of B_lattice
!> \param chunk_first first row l of B_chunk
!> \param chunk_last last row l of B_chunk
!> \param value_start see allocate_B_lattice_rows
!> \param B_lattice B(T) of these rows is set
! **************************************************************************************************
   SUBROUTINE B_lattice_rows(ri_rs_kp, B_chunk, cell_phases, col_offset, entry_start, entry_cell, &
                             first_l, chunk_first, chunk_last, value_start, B_lattice)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: B_chunk(:, :, :)
      REAL(KIND=dp), INTENT(IN)                          :: cell_phases(:, :)
      INTEGER, INTENT(IN)                                :: col_offset(:), entry_start(:, :), &
                                                            entry_cell(:), first_l, chunk_first, &
                                                            chunk_last, value_start(:)
      REAL(KIND=dp), CONTIGUOUS, INTENT(INOUT)           :: B_lattice(:)

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'B_lattice_rows'

      INTEGER                                            :: c, first_value, handle, l, n_columns, &
                                                            n_entries, n_phase
      REAL(KIND=dp), ALLOCATABLE                         :: phases(:, :)

      CALL timeset(routineN, handle)

      n_phase = SIZE(cell_phases, 1)
      DO c = 1, ri_rs_kp%ri_rs%n_atom
         n_columns = col_offset(c + 1) - col_offset(c)
         IF (n_columns == 0) CYCLE
         !$OMP PARALLEL DEFAULT(NONE) SHARED(B_chunk, cell_phases, col_offset, entry_start, &
         !$OMP        entry_cell, B_lattice, value_start, c, n_columns, first_l, chunk_first, &
         !$OMP        chunk_last, n_phase) PRIVATE(first_value, l, n_entries, phases)
         ALLOCATE (phases(n_phase, MAXVAL(entry_start(chunk_first + 1:chunk_last + 1, c) - &
                                          entry_start(chunk_first:chunk_last, c))))
         !$OMP DO SCHEDULE(DYNAMIC)
         DO l = chunk_first, chunk_last
            n_entries = entry_start(l + 1, c) - entry_start(l, c)
            IF (n_entries == 0) CYCLE
            phases(:, 1:n_entries) = cell_phases(:, entry_cell(entry_start(l, c): &
                                                               entry_start(l + 1, c) - 1))
            first_value = value_start(c) + (entry_start(l, c) - entry_start(first_l, c))*n_columns
            CALL dgemm('T', 'N', n_columns, n_entries, n_phase, 1.0_dp, &
                       B_chunk(:, col_offset(c) + 1:col_offset(c + 1), l - chunk_first + 1), &
                       n_phase, phases, n_phase, 0.0_dp, &
                       B_lattice(first_value + 1:first_value + n_columns*n_entries), n_columns)
         END DO
         !$OMP END DO
         DEALLOCATE (phases)
         !$OMP END PARALLEL
      END DO

      CALL timestop(handle)

   END SUBROUTINE B_lattice_rows

! **************************************************************************************************
!> \brief Adds prefactor Σ_T Σ_lP N_k B_lP(T) d(d_lP(T)) for d_lP(T) from the quadrature d_lP(T) =
!>        h³
!>        Σ_g f_l(r_g)² v_PT(r_g) with f_l(r) = Σ_μR ϕ_μ^R(r_l) ϕ_μ^R(r). With the potential U_l(r)
!>        = Σ_PT N_k B_lP(T) v_PT(r) of row l and K_l(r_g) = 2 h³ prefactor f_l(r_g) U_l(r_g), the
!>        terms of the AO centres and of the grid points are Σ_lg K_l(r_g) ∂f_l(r_g)/∂R, evaluated
!>        as X_μ(l) = Σ_g ϕ_μ(r_g) K_l(r_g) with ∇ϕ_μ(r_l) and Σ_lg K_l(r_g) ∇_g f_l(r_g), ∇_g
!>        f_l(r_g) = Σ_μ ϕ_μ(r_l) ∇ϕ_μ(r_g) formed once per AO image for K_l and the components
!>        K^c_l, K^Ũ_l below. The term of the RI centre c follows from the translation invariance of
!>        every d_lP(T): minus the sum of the other terms, Σ_lg 2 h³ prefactor f_l(r_g) U^c_l(r_g)
!>        ∇f_l(r_g) with U^c_l the part of U_l from the RI functions of atom c. The virial uses the
!>        position of every centre, that of the RI centres through Ũ_l(r) = Σ_PT N_k B_lP(T) v_PT(r)
!>        (R_P + T), the potential U_l weighted with the RI-centre positions. Forces and virial
!>        equal the derivative of the quadrature sum up to the quadrature error. The rows l are
!>        split over the smallest number of rank groups whose B(T) and AO values ϕ_μ^R(r_l),
!>        ∇ϕ_μ^R(r_l) fit into memory; the ranks of a rank group share the cubes of integration
!>        points, the threads of a rank take one cube at a time. ϕ_μ^R(r_g) and ∇ϕ_μ^R(r_g) of an AO
!>        image are evaluated for f_l and again for X and ∇_g f_l, so that a thread holds them for
!>        one image only.
!> \param ri_rs_kp RI-RS k-point data: basis sets, cell, k mesh, RI-RS grid (ri_rs) and para_env
!> \param active_cells image cells R with nonzero AO values on the grid
!> \param cells_d cells T of d(T)
!> \param B_lP_q B(q) of the q points owned in para_env, MOD(q,P)
!> \param owned_q indices of the q points of B_lP_q, in their order; N_k + 1 is q = 0 on even k
!>        meshes
!> \param weighted_q ascending indices of all q points with w_q > 0 (index_of_minus_q(q) >= q); N_k + 1 is
!>        q = 0 on even k meshes
!> \param index_of_minus_q index of -q of every q point
!> \param prefactor factor in front of the sum
!> \param dE_dR dE/dR_A of this rank, indexed (Cartesian direction, atom); the term is added
!> \param virial -dE/dε (CP2K convention of pv_virial) is added
! **************************************************************************************************
   SUBROUTINE forces_stress_from_d_lP_quadrature(ri_rs_kp, active_cells, cells_d, B_lP_q, owned_q, &
                                                 weighted_q, &
                                                 index_of_minus_q, prefactor, dE_dR, virial)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      INTEGER, INTENT(IN)                                :: active_cells(:), cells_d(:, :)
      COMPLEX(KIND=dp), INTENT(IN)                       :: B_lP_q(:, :, :)
      INTEGER, INTENT(IN)                                :: owned_q(:), weighted_q(:), &
                                                            index_of_minus_q(:)
      REAL(KIND=dp), INTENT(IN)                          :: prefactor
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'forces_stress_from_d_lP_quadrature'

      INTEGER :: a, c, chunk_first, chunk_last, cube, first_k, first_l, first_value, handle, i, &
         i_dir, i_image, i_q, i_rank_group, i_T, j, j_rank_group, k, l, last_l, m, &
         max_ao_per_atom, max_ri_per_atom, n_active_cells, n_ao, n_cells_d, n_components, &
         n_cubes(3), n_images, n_own, n_P, n_points, n_rank_groups, n_ranks_in_rank_group, n_rows, &
         n_selected, next_progress, rank_in_rank_group, rows_per_chunk, &
         selected_points(points_per_cube), thread, value_offset
      INTEGER(KIND=int_8)                                :: n_done, n_done_now, n_own_cubes
      INTEGER, ALLOCATABLE :: cell_entry(:), cell_row(:), cell_start(:, :), col_offset(:), &
         entry_cell(:), entry_start(:, :), image_atom(:), image_cell(:), image_first_k(:), &
         image_n_rows(:), kind_of_atom(:), lattice_value_start(:), n_per_cell(:, :), &
         row_start(:, :), rows_of(:), selected_rows(:), value_start(:, :)
      REAL(KIND=dp) :: ao_GB, available_GB, center(3), cube_center(3), cube_radius, decay, &
         distance, field_max, lattice_GB, mesh_index(3), points(3, points_per_cube), &
         points_selected(3, points_per_cube), start_time, term(3), thread_GB, threshold
      REAL(KIND=dp), ALLOCATABLE :: ao_gradients(:, :), ao_radius(:), ao_values(:), B_lattice(:), &
         B_sub(:, :), buffer(:, :, :), cell_phases(:, :), component_terms(:, :), cutoffs(:), &
         dE_dR_thread(:, :, :), envelopes(:, :), f(:, :), grad_f(:, :), grad_f_rows(:, :), &
         image_center(:, :), K_components(:, :, :), K_rows(:, :), potential(:, :), &
         product_rows(:, :), row_field_max(:), U(:, :, :), U_times_center(:, :, :), &
         virial_thread(:, :, :), X(:, :)
      REAL(KIND=dp), ALLOCATABLE, TARGET                 :: grad_g(:), val_g(:)
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: values_at_points
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: gradients_at_points
      TYPE(cell_type), POINTER                           :: cell
      TYPE(d_lP_quadrature_grid_type)                    :: settings
      TYPE(radial_interpolation_type), ALLOCATABLE       :: aux_potentials(:)

      CALL timeset(routineN, handle)

      cell => ri_rs_kp%ri_rs%cell
      n_active_cells = SIZE(active_cells)
      n_cells_d = SIZE(cells_d, 2)
      CALL compute_d_lP_cutoffs(ri_rs_kp, cutoffs)
      CALL weighted_cell_phases(ri_rs_kp, weighted_q, index_of_minus_q, cells_d, cell_phases)
      CALL prepare_d_lP_integration_grid(ri_rs_kp, ri_rs_kp%ri_rs%grid_points, settings)
      CALL tabulate_ri_potentials(ri_rs_kp, settings, aux_potentials)
      CALL ri_potential_bound(ri_rs_kp, aux_potentials, envelopes)
      ! Same screening of the RI potentials of a cube as integrate_potentials of the energy
      threshold = 0.5_dp* &
                  settings%accuracy/(REAL(PRODUCT(INT(settings%counts, int_8)), dp)*settings%weight)

      ! Rank groups of rows l: the smallest number of rank groups whose B(T), AO values and arrays
      ! of the threads fit into the memory share of a rank, next to one chunk of B(q) and its
      ! reduction. The AO values and gradients of all rows (32 bytes per value) are counted on the
      ! rows of every rank. Every thread holds f_l, ∇_g f_l, U_l of every RI atom, Ũ_l and the
      ! components of K_l at the integration points of one cube for all rows l of its rank group.
      CALL lattice_rows_within_cutoff(ri_rs_kp, cells_d, cutoffs, entry_start, entry_cell)
      lattice_GB = 0.0_dp
      DO c = 1, ri_rs_kp%ri_rs%n_atom
         lattice_GB = lattice_GB + &
                      8.0_dp*REAL(entry_start(SIZE(entry_start, 1), c) - entry_start(1, c), dp)* &
                      REAL(ri_rs_kp%i_RI_end_from_atom(c) - ri_rs_kp%i_RI_start_from_atom(c) + 1, &
                           dp)/1.0E9_dp
      END DO
      CALL rows_of_rank(ri_rs_kp%ri_rs%n_grid_points, ri_rs_kp%ri_rs%para_env%mepos, &
                        ri_rs_kp%ri_rs%para_env%num_pe, first_l, last_l)
      CALL ao_values_on_nonzero_rows(ri_rs_kp, active_cells, first_l, last_l, row_start, rows_of, &
                                     value_start, ao_values)
      ao_GB = 32.0_dp*REAL(SIZE(ao_values), dp)/1.0E9_dp
      CALL ri_rs_kp%ri_rs%para_env%sum(ao_GB)
      DEALLOCATE (row_start, rows_of, value_start, ao_values)
      thread_GB = 8.0_dp*REAL(omp_get_max_threads(), dp)*REAL(points_per_cube, dp)* &
                  REAL(ri_rs_kp%ri_rs%n_grid_points, dp)*REAL(2*ri_rs_kp%ri_rs%n_atom + 11, &
                                                              dp)/1.0E9_dp
      CALL mp_mem_avail_per_rank_GB(ri_rs_kp%ri_rs%para_env, available_GB)
      n_rank_groups = MIN(ri_rs_kp%ri_rs%para_env%num_pe, &
                          MAX(1, CEILING((lattice_GB + ao_GB + thread_GB)/ &
                                         MAX(B_lattice_share*available_GB - &
                                             2.0_dp*message_chunk_GB, message_chunk_GB))))
      i_rank_group = MODULO(ri_rs_kp%ri_rs%para_env%mepos, n_rank_groups)
      rank_in_rank_group = ri_rs_kp%ri_rs%para_env%mepos/n_rank_groups
      n_ranks_in_rank_group = (ri_rs_kp%ri_rs%para_env%num_pe - 1 - i_rank_group)/n_rank_groups + 1
      CALL rows_of_rank(ri_rs_kp%ri_rs%n_grid_points, i_rank_group, n_rank_groups, first_l, &
                        last_l)
      n_own = last_l - first_l + 1
      IF (ri_rs_kp%ri_rs%unit_nr > 0) THEN
         WRITE (ri_rs_kp%ri_rs%unit_nr, &
                '(T2,A,T72,I9)') 'd_lP derivative by quadrature, rank groups of rows l:', &
            n_rank_groups
         WRITE (ri_rs_kp%ri_rs%unit_nr, &
                '(T2,A,T71,F10.2)') 'd_lP derivative by quadrature, B(T) of all rows [GB]:', &
            lattice_GB
         WRITE (ri_rs_kp%ri_rs%unit_nr, &
                '(T2,A,T71,F10.2)') 'd_lP derivative by quadrature, AO values of all rows [GB]:', &
            ao_GB
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T71,F10.2)') &
            'd_lP derivative by quadrature, thread arrays of all rows [GB]:', thread_GB
      END IF
      CALL ao_values_on_nonzero_rows(ri_rs_kp, active_cells, first_l, last_l, row_start, rows_of, &
                                     value_start, ao_values, ao_gradients)

      ! B(q) in the RI basis P of the rows of every rank group, summed over all ranks in chunks of
      ! rows of at most message_chunk_GB, rank group after rank group; the rank group of the rows
      ! turns each chunk into B(T) at once
      ALLOCATE (col_offset(ri_rs_kp%ri_rs%n_atom + 1))
      col_offset(1:ri_rs_kp%ri_rs%n_atom) = ri_rs_kp%i_RI_start_from_atom - 1
      col_offset(ri_rs_kp%ri_rs%n_atom + 1) = ri_rs_kp%n_RI
      CALL allocate_B_lattice_rows(ri_rs_kp, col_offset, entry_start, first_l, last_l, B_lattice, &
                                   lattice_value_start)
      rows_per_chunk = MAX(1, &
                           INT(message_chunk_GB* &
                               1.0E9_dp/(16.0_dp*REAL(SIZE(weighted_q), dp)* &
                                         REAL(ri_rs_kp%n_RI, dp))))
      ALLOCATE (buffer(2*SIZE(weighted_q), ri_rs_kp%n_RI, rows_per_chunk))
      DO j_rank_group = 0, n_rank_groups - 1
         CALL rows_of_rank(ri_rs_kp%ri_rs%n_grid_points, j_rank_group, n_rank_groups, i, j)
         DO chunk_first = i, j, rows_per_chunk
            chunk_last = MIN(chunk_first + rows_per_chunk - 1, j)
            buffer(:, :, :) = 0.0_dp
            DO i_q = 1, SIZE(owned_q)
               m = FINDLOC(weighted_q, owned_q(i_q), DIM=1)
               IF (m == 0) CYCLE
               DO l = chunk_first, chunk_last
                  buffer(2*m - 1, :, l - chunk_first + 1) = REAL(B_lP_q(l, :, i_q), dp)
                  buffer(2*m, :, l - chunk_first + 1) = AIMAG(B_lP_q(l, :, i_q))
               END DO
            END DO
            CALL ri_rs_kp%ri_rs%para_env%sum(buffer)
            IF (j_rank_group == i_rank_group) THEN
               CALL B_lattice_rows(ri_rs_kp, buffer, cell_phases, col_offset, entry_start, &
                                   entry_cell, first_l, chunk_first, chunk_last, &
                                   lattice_value_start, B_lattice)
            END IF
         END DO
      END DO
      DEALLOCATE (buffer, cell_phases)

      ! Entries of every RI atom c and cell T: the rows l of this rank group (cell_row) and their
      ! entries (cell_entry)
      ALLOCATE (n_per_cell(n_cells_d, ri_rs_kp%ri_rs%n_atom), SOURCE=0)
      DO c = 1, ri_rs_kp%ri_rs%n_atom
         DO k = entry_start(first_l, c), entry_start(last_l + 1, c) - 1
            n_per_cell(entry_cell(k), c) = n_per_cell(entry_cell(k), c) + 1
         END DO
      END DO
      ALLOCATE (cell_start(n_cells_d + 1, ri_rs_kp%ri_rs%n_atom))
      k = 1
      DO c = 1, ri_rs_kp%ri_rs%n_atom
         DO i_T = 1, n_cells_d
            cell_start(i_T, c) = k
            k = k + n_per_cell(i_T, c)
         END DO
         cell_start(n_cells_d + 1, c) = k
      END DO
      ALLOCATE (cell_row(k - 1), cell_entry(k - 1))
      n_per_cell(:, :) = 0
      DO c = 1, ri_rs_kp%ri_rs%n_atom
         DO l = first_l, last_l
            DO k = entry_start(l, c), entry_start(l + 1, c) - 1
               i_T = entry_cell(k)
               cell_row(cell_start(i_T, c) + n_per_cell(i_T, c)) = l
               cell_entry(cell_start(i_T, c) + n_per_cell(i_T, c)) = k
               n_per_cell(i_T, c) = n_per_cell(i_T, c) + 1
            END DO
         END DO
      END DO
      DEALLOCATE (n_per_cell)

      ! Radius of the AO values of every atom, as in ao_image_values_on_grid
      ALLOCATE (ao_radius(ri_rs_kp%ri_rs%n_atom))
      ao_radius(:) = ri_rs_kp%ri_rs%radius_ao_per_atom(1:ri_rs_kp%ri_rs%n_atom)
      ALLOCATE (kind_of_atom(ri_rs_kp%ri_rs%n_atom))
      DO a = 1, ri_rs_kp%ri_rs%n_atom
         kind_of_atom(a) = ri_rs_kp%ri_rs%particle_set(a)%atomic_kind%kind_number
      END DO
      max_ao_per_atom = MAXVAL(ri_rs_kp%i_ao_end_from_atom - ri_rs_kp%i_ao_start_from_atom + 1)
      max_ri_per_atom = MAXVAL(ri_rs_kp%i_RI_end_from_atom - ri_rs_kp%i_RI_start_from_atom + 1)
      IF (ri_rs_kp%ri_rs%cutoff_radius_ri_ao > 0.0_dp) ao_radius(:) = ri_rs_kp%ri_rs%cutoff_radius_ri_ao

      ! Components of K: K_l (1), K^c_l of every RI atom c (2 to n_atom + 1), K^Ũ_l (three Cartesian
      ! components)
      n_components = 1 + ri_rs_kp%ri_rs%n_atom + 3
      n_cubes(:) = (settings%counts + points_per_cube_edge - 1)/points_per_cube_edge
      n_own_cubes = (PRODUCT(INT(n_cubes, int_8)) - rank_in_rank_group + n_ranks_in_rank_group - &
                     1)/n_ranks_in_rank_group
      ALLOCATE (dE_dR_thread(3, ri_rs_kp%ri_rs%n_atom, 0:omp_get_max_threads() - 1), SOURCE=0.0_dp)
      ALLOCATE (virial_thread(3, 3, 0:omp_get_max_threads() - 1), SOURCE=0.0_dp)
      n_done = 0
      next_progress = 1
      start_time = m_walltime()

      !$OMP PARALLEL DEFAULT(NONE) SHARED(ri_rs_kp, cell, active_cells, row_start, rows_of, &
      !$OMP        value_start, ao_values, ao_gradients, cells_d, settings, aux_potentials, &
      !$OMP        envelopes, threshold, cutoffs, entry_start, cell_start, cell_row, cell_entry, &
      !$OMP        B_lattice, lattice_value_start, first_l, last_l, n_own, n_cubes, &
      !$OMP        n_ranks_in_rank_group, rank_in_rank_group, n_components, prefactor, &
      !$OMP        dE_dR_thread, virial_thread, n_done, next_progress, start_time, n_own_cubes, &
      !$OMP        ao_radius, n_active_cells, n_cells_d, kind_of_atom, max_ao_per_atom, &
      !$OMP        max_ri_per_atom) PRIVATE(A, c, center, cube, cube_center, &
      !$OMP        cube_radius, decay, distance, f, field_max, first_k, first_value, grad_g, &
      !$OMP        gradients_at_points, i, i_dir, i_T, i_image, image_atom, image_cell, &
      !$OMP        image_first_k, image_n_rows, image_center, j, k, l, mesh_index, n_ao, n_images, &
      !$OMP        n_P, n_points, n_rows, points, potential, product_rows, term, thread, U, val_g, &
      !$OMP        value_offset, values_at_points, n_selected, points_selected, row_field_max, &
      !$OMP        selected_points, selected_rows, K_components, K_rows, B_sub, component_terms, &
      !$OMP        grad_f, grad_f_rows, X, U_times_center, n_done_now)
      thread = omp_get_thread_num()
      ALLOCATE (f(points_per_cube, n_own), U(points_per_cube, n_own, ri_rs_kp%ri_rs%n_atom), &
                U_times_center(points_per_cube, n_own, 3), row_field_max(n_own), &
                component_terms(3, n_components), &
                selected_rows(MAXVAL(cell_start(2:, :) - cell_start(:n_cells_d, :))), &
                image_atom(n_active_cells*ri_rs_kp%ri_rs%n_atom), grad_f_rows(3*points_per_cube, &
                                                                              n_own), &
                image_cell(n_active_cells*ri_rs_kp%ri_rs%n_atom), &
                potential(points_per_cube, max_ri_per_atom), &
                image_first_k(n_active_cells*ri_rs_kp%ri_rs%n_atom), &
                image_n_rows(n_active_cells*ri_rs_kp%ri_rs%n_atom), &
                image_center(3, n_active_cells*ri_rs_kp%ri_rs%n_atom), &
                val_g(points_per_cube*max_ao_per_atom), grad_g(3*points_per_cube*max_ao_per_atom))
      ALLOCATE (K_components(points_per_cube, n_own, n_components), SOURCE=0.0_dp)
      !$OMP DO SCHEDULE(DYNAMIC)
      DO cube = rank_in_rank_group, INT(PRODUCT(INT(n_cubes, int_8)) - 1), n_ranks_in_rank_group
         !$OMP ATOMIC CAPTURE
         n_done = n_done + 1
         n_done_now = n_done
         !$OMP END ATOMIC
         IF (thread == 0 .AND. ri_rs_kp%ri_rs%unit_nr > 0) THEN
            CALL write_ri_rs_progress(ri_rs_kp%ri_rs%unit_nr, 'd_lP quadrature cubes (rank 0)', &
                                      n_done_now, n_own_cubes, next_progress, start_time)
         END IF
         ! Integration points of the cube inside the box of manuscript Eq. (10)
         n_points = 0
         DO k = 0, points_per_cube - 1
            mesh_index(1) = REAL(MODULO(cube, n_cubes(1))*points_per_cube_edge + &
                                 MODULO(k, points_per_cube_edge), dp)
            mesh_index(2) = REAL(MODULO(cube/n_cubes(1), n_cubes(2))*points_per_cube_edge + &
                                 MODULO(k/points_per_cube_edge, points_per_cube_edge), dp)
            mesh_index(3) = REAL((cube/(n_cubes(1)*n_cubes(2)))*points_per_cube_edge + &
                                 k/points_per_cube_edge**2, dp)
            IF (ANY(mesh_index >= REAL(settings%counts, dp))) CYCLE
            n_points = n_points + 1
            points(:, n_points) = settings%origin + &
                                  MATMUL(settings%step, settings%lower + mesh_index)
         END DO
         IF (n_points == 0) CYCLE
         cube_center(:) = SUM(points(:, 1:n_points), DIM=2)/REAL(n_points, dp)
         cube_radius = MAXVAL(NORM2(points(:, 1:n_points) - SPREAD(cube_center, 2, n_points), &
                                    DIM=1))

         ! f_l(r_g) from the AO images (a, R) near the cube with rows l of this rank group
         f(1:n_points, :) = 0.0_dp
         n_images = 0
         DO j = 1, n_active_cells
            DO a = 1, ri_rs_kp%ri_rs%n_atom
               center(:) = image_position(ri_rs_kp, a, ri_rs_kp%ao_image_cells(:, active_cells(j)))
               IF (NORM2(center - cube_center) > ao_radius(a) + cube_radius) CYCLE
               first_k = row_start(a, j)
               DO WHILE (first_k < next_row_start(row_start, a, j))
                  IF (rows_of(first_k) >= first_l) EXIT
                  first_k = first_k + 1
               END DO
               n_rows = 0
               DO WHILE (first_k + n_rows < next_row_start(row_start, a, j))
                  IF (rows_of(first_k + n_rows) > last_l) EXIT
                  n_rows = n_rows + 1
               END DO
               IF (n_rows == 0) CYCLE
               n_ao = ri_rs_kp%i_ao_end_from_atom(a) - ri_rs_kp%i_ao_start_from_atom(a) + 1
               n_images = n_images + 1
               image_atom(n_images) = a
               image_cell(n_images) = j
               image_first_k(n_images) = first_k
               image_n_rows(n_images) = n_rows
               image_center(:, n_images) = center
               values_at_points(1:n_points, 1:n_ao) => val_g(1:n_points*n_ao)
               values_at_points(:, :) = 0.0_dp
               CALL evaluate_ao_basis_on_grid(values_at_points, points(:, 1:n_points), &
                                              ri_rs_kp%ri_rs%basis_set_AO(kind_of_atom(a))% &
                                              gto_basis_set, center, cell, &
                                              cutoff_squared=ao_radius(a)**2, &
                                              minimum_image=.FALSE.)
               ! f_l(r_g) += Σ_μ ϕ_μ^R(r_l) ϕ_μ^R(r_g) for the rows of the image
               CALL enlarge_matrix(product_rows, n_points, n_rows)
               first_value = value_start(a, j) + (first_k - row_start(a, j))*n_ao
               CALL dgemm('N', 'N', n_points, n_rows, n_ao, 1.0_dp, val_g, n_points, &
                          ao_values(first_value + 1), n_ao, 0.0_dp, product_rows, &
                          SIZE(product_rows, 1))
               DO k = 1, n_rows
                  l = rows_of(first_k + k - 1) - first_l + 1
                  f(1:n_points, l) = f(1:n_points, l) + product_rows(1:n_points, k)
               END DO
            END DO
         END DO
         IF (n_images == 0) CYCLE

         ! U^c_l(r_g) and Ũ_l(r_g) from the RI potentials of the cells T within the cutoff of the
         ! rows
         U(1:n_points, :, :) = 0.0_dp
         U_times_center(1:n_points, :, :) = 0.0_dp
         row_field_max(:) = MAXVAL(f(1:n_points, :)**2, DIM=1)
         DO c = 1, ri_rs_kp%ri_rs%n_atom
            n_P = ri_rs_kp%i_RI_end_from_atom(c) - ri_rs_kp%i_RI_start_from_atom(c) + 1
            decay = envelopes(2, c)*ri_rs_kp%ri_rs%ri_metric%omega**2/ &
                    (envelopes(2, c) + 2.0_dp*ri_rs_kp%ri_rs%ri_metric%omega**2)
            DO i_T = 1, n_cells_d
               IF (cell_start(i_T + 1, c) == cell_start(i_T, c)) CYCLE
               center(:) = image_position(ri_rs_kp, c, cells_d(:, i_T))
               distance = MAX(0.0_dp, NORM2(center - cube_center) - cube_radius)
               ! Rows whose field times the bound of the potential on the cube exceeds the
               ! threshold, as in integrate_potentials of the energy, then the points of the cube
               ! where it does for these rows
               n_rows = 0
               field_max = 0.0_dp
               DO k = cell_start(i_T, c), cell_start(i_T + 1, c) - 1
                  l = cell_row(k) - first_l + 1
                  IF (row_field_max(l)*envelopes(1, c)*EXP(-decay*distance**2) <= threshold) CYCLE
                  n_rows = n_rows + 1
                  selected_rows(n_rows) = k
                  field_max = MAX(field_max, row_field_max(l))
               END DO
               IF (n_rows == 0) CYCLE
               n_selected = 0
               DO i = 1, n_points
                  IF (field_max*envelopes(1, c)* &
                      EXP(-decay*SUM((points(:, i) - center)**2)) <= threshold) CYCLE
                  n_selected = n_selected + 1
                  selected_points(n_selected) = i
                  points_selected(:, n_selected) = points(:, i)
               END DO
               IF (n_selected == 0) CYCLE
               CALL contract_selected_ri_potentials(potential(1:n_selected, 1:n_P), &
                                                    points_selected(:, 1:n_selected), &
                                                    ri_rs_kp%ri_rs%basis_set_RI(kind_of_atom(c))% &
                                                    gto_basis_set, center, aux_potentials(c))
               CALL enlarge_matrix(B_sub, n_P, n_rows)
               DO k = 1, n_rows
                  value_offset = lattice_value_start(c) + &
                                 (cell_entry(selected_rows(k)) - entry_start(first_l, c))*n_P
                  B_sub(1:n_P, k) = B_lattice(value_offset + 1:value_offset + n_P)
               END DO
               CALL enlarge_matrix(product_rows, n_selected, n_rows)
               CALL dgemm('N', 'N', n_selected, n_rows, n_P, 1.0_dp, potential, &
                          SIZE(potential, 1), B_sub, SIZE(B_sub, 1), 0.0_dp, product_rows, &
                          SIZE(product_rows, 1))
               DO k = 1, n_rows
                  l = cell_row(selected_rows(k)) - first_l + 1
                  DO i = 1, n_selected
                     U(selected_points(i), l, c) = U(selected_points(i), l, c) + product_rows(i, k)
                     U_times_center(selected_points(i), l, &
                                    :) = U_times_center(selected_points(i), l, :) + &
                          center*product_rows(i, k)
                  END DO
               END DO
            END DO
         END DO
         ! K = 2 h³ prefactor f U, K^c = 2 h³ prefactor f U^c, K^Ũ = 2 h³ prefactor f Ũ
         K_components(1:n_points, :, 1) = 2.0_dp*settings%weight*prefactor*f(1:n_points, :)* &
                                          SUM(U(1:n_points, :, :), DIM=3)
         DO c = 1, ri_rs_kp%ri_rs%n_atom
            K_components(1:n_points, :, 1 + c) = 2.0_dp*settings%weight*prefactor*f(1:n_points, :)* &
                                                 U(1:n_points, :, c)
         END DO
         DO i_dir = 1, 3
            K_components(1:n_points, :, 1 + ri_rs_kp%ri_rs%n_atom + i_dir) = &
               2.0_dp*settings%weight*prefactor*f(1:n_points, :)*U_times_center(1:n_points, :, i_dir)
         END DO

         ! Terms of the grid points, the AO centres and the RI centres from every AO image
         grad_f_rows(:, :) = 0.0_dp
         DO i_image = 1, n_images
            a = image_atom(i_image)
            n_ao = ri_rs_kp%i_ao_end_from_atom(a) - ri_rs_kp%i_ao_start_from_atom(a) + 1
            n_rows = image_n_rows(i_image)
            first_k = image_first_k(i_image)
            j = image_cell(i_image)
            first_value = value_start(a, j) + (first_k - row_start(a, j))*n_ao
            ! ϕ_μ^R(r_g) and ∇ϕ_μ^R(r_g) of the image
            values_at_points(1:n_points, 1:n_ao) => val_g(1:n_points*n_ao)
            gradients_at_points(1:3, 1:n_points, 1:n_ao) => grad_g(1:3*n_points*n_ao)
            values_at_points(:, :) = 0.0_dp
            gradients_at_points(:, :, :) = 0.0_dp
            CALL evaluate_ao_basis_on_grid(values_at_points, points(:, 1:n_points), &
                                           ri_rs_kp%ri_rs%basis_set_AO(kind_of_atom(a))% &
                                           gto_basis_set, &
                                           image_center(:, i_image), cell, &
                                           dphi=gradients_at_points, &
                                           cutoff_squared=ao_radius(a)**2, minimum_image=.FALSE.)
            ! K_l of the rows of the image
            CALL enlarge_matrix(K_rows, n_points, n_rows)
            DO k = 1, n_rows
               K_rows(1:n_points, k) = K_components(1:n_points, &
                                                    rows_of(first_k + k - 1) - first_l + 1, 1)
            END DO
            ! X_μ(l) = Σ_g ϕ_μ(r_g) K_l(r_g), contracted with ∇ϕ_μ(r_l)
            CALL enlarge_matrix(X, n_ao, n_rows)
            CALL dgemm('T', 'N', n_ao, n_rows, n_points, 1.0_dp, val_g, n_points, K_rows, &
                       SIZE(K_rows, 1), 0.0_dp, X, SIZE(X, 1))
            DO k = 1, n_rows
               l = rows_of(first_k + k - 1)
               value_offset = first_value + (k - 1)*n_ao
               term(:) = MATMUL(ao_gradients(:, value_offset + 1:value_offset + n_ao), X(1:n_ao, k))
               dE_dR_thread(:, ri_rs_kp%ri_rs%grid_point_atom(l), thread) = &
                  dE_dR_thread(:, ri_rs_kp%ri_rs%grid_point_atom(l), thread) + term
               dE_dR_thread(:, a, thread) = dE_dR_thread(:, a, thread) - term
               CALL add_virial(virial_thread(:, :, thread), term, &
                               grid_atom_position(ri_rs_kp, l) - image_center(:, i_image))
            END DO
            ! Gradient of the image part of f_l(r_g), Σ_μ ϕ_μ(r_l) ∇ϕ_μ(r_g), indexed (Cartesian
            ! direction and point, row): term = Σ_lg K_l(r_g) times it is the term of the AO centre,
            ! its sum over the images is ∇f_l(r_g)
            CALL enlarge_matrix(grad_f, 3*n_points, n_rows)
            CALL dgemm('N', 'N', 3*n_points, n_rows, n_ao, 1.0_dp, grad_g, 3*n_points, &
                       ao_values(first_value + 1), n_ao, 0.0_dp, grad_f, SIZE(grad_f, 1))
            term(:) = 0.0_dp
            DO k = 1, n_rows
               l = rows_of(first_k + k - 1) - first_l + 1
               CALL dgemv('N', 3, n_points, 1.0_dp, grad_f(1, k), 3, K_rows(1, k), 1, 1.0_dp, &
                          term, 1)
               grad_f_rows(1:3*n_points, l) = grad_f_rows(1:3*n_points, l) + grad_f(1:3*n_points, k)
            END DO
            ! AO centre of the image: -term at its position
            dE_dR_thread(:, a, thread) = dE_dR_thread(:, a, thread) - term
            CALL add_virial(virial_thread(:, :, thread), -term, image_center(:, i_image))
         END DO
         ! term^i = Σ_lg K^i_l(r_g) ∇f_l(r_g) of the components i of the RI centres and of K^Ũ; K^i
         ! and ∇f_l are zero beyond n_points and for rows without an image
         CALL dgemm('N', 'N', 3, n_components - 1, points_per_cube*n_own, 1.0_dp, grad_f_rows, 3, &
                    K_components(1, 1, 2), points_per_cube*n_own, 0.0_dp, component_terms, 3)
         DO i = 1, n_components - 1
            IF (i <= ri_rs_kp%ri_rs%n_atom) THEN
               ! RI centre c = i; its virial is the term of K^Ũ below
               dE_dR_thread(:, i, thread) = dE_dR_thread(:, i, thread) + component_terms(:, i)
            ELSE
               ! Σ_lg K^Ũ ∇f_l: the RI centres with their positions R_P + T, component i_dir of the
               ! position
               virial_thread(:, i - ri_rs_kp%ri_rs%n_atom, &
                             thread) = virial_thread(:, i - ri_rs_kp%ri_rs%n_atom, thread) - &
                         component_terms(:, i)
            END IF
         END DO
      END DO
      !$OMP END DO
      DEALLOCATE (row_field_max, selected_rows)
      DEALLOCATE (f, U, U_times_center, K_components, grad_f_rows, image_atom, image_cell, &
                  image_first_k, image_n_rows, image_center, val_g, grad_g, potential)
      IF (ALLOCATED(product_rows)) DEALLOCATE (product_rows)
      IF (ALLOCATED(B_sub)) DEALLOCATE (B_sub)
      IF (ALLOCATED(K_rows)) DEALLOCATE (K_rows)
      IF (ALLOCATED(X)) DEALLOCATE (X)
      IF (ALLOCATED(grad_f)) DEALLOCATE (grad_f)
      DEALLOCATE (component_terms)
      !$OMP END PARALLEL
      CALL write_ri_rs_progress(ri_rs_kp%ri_rs%unit_nr, 'd_lP quadrature cubes (rank 0)', &
                                n_own_cubes, n_own_cubes, next_progress, start_time)
      dE_dR(:, :) = dE_dR + SUM(dE_dR_thread, DIM=3)
      virial(:, :) = virial + SUM(virial_thread, DIM=3)
      DEALLOCATE (row_start, rows_of, value_start, ao_values, ao_gradients)

      CALL timestop(handle)

   END SUBROUTINE forces_stress_from_d_lP_quadrature

! **************************************************************************************************
!> \brief Enlarges a matrix to at least n1 x n2 elements, without keeping its values.
!> \param matrix matrix, reallocated without its values if it is smaller
!> \param n1 smallest first dimension
!> \param n2 smallest second dimension
! **************************************************************************************************
   SUBROUTINE enlarge_matrix(matrix, n1, n2)
      REAL(KIND=dp), ALLOCATABLE, INTENT(INOUT)          :: matrix(:, :)
      INTEGER, INTENT(IN)                                :: n1, n2

      IF (ALLOCATED(matrix)) THEN
         IF (SIZE(matrix, 1) >= n1 .AND. SIZE(matrix, 2) >= n2) RETURN
         DEALLOCATE (matrix)
      END IF
      ALLOCATE (matrix(n1, n2))

   END SUBROUTINE enlarge_matrix

! **************************************************************************************************
!> \brief Adjoints of the RI metric M(q) and the Coulomb matrix V(q) of the solved q points from
!>        Γ_K = dE/dK of K = M^+ V M^+ at fixed Z_lP(q),
!>
!>          Γ^V = M^+ Γ_K M^+,   Γ^M = F[V M^+ Γ_K + Γ_K M^+ V] + Γ^V,
!>
!>        where F is the derivative of the regularized inverse M^+ (Daleckii-Krein formula of
!>        regularized_metric_inverse_adjoint). The products are formed in the eigenbasis of M(q),
!>        where M^+ scales rows and columns with f(λ), and Γ^M, Γ^V are rotated to the RI basis.
!> \param ri_rs_kp eigenvectors and eigenvalues of M(q), Uᴴ V(q) U and the regularization of M
!> \param gamma_K Γ_K(q) in the eigenbasis of M(q), indexed (P, Q, solved q owned by this rank)
!> \param gamma_M Γ^M(q) in the RI basis, same q points in the first entries of the last index;
!>        on even k meshes the owner of the q point N_k + 1 (q = 0) has one more entry, zero here
!> \param gamma_V Γ^V(q), same layout
! **************************************************************************************************
   SUBROUTINE metric_and_coulomb_adjoints(ri_rs_kp, gamma_K, gamma_M, gamma_V)
      TYPE(ri_rs_kp_type), INTENT(IN)                    :: ri_rs_kp
      COMPLEX(KIND=dp), INTENT(IN)                       :: gamma_K(:, :, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: gamma_M(:, :, :), gamma_V(:, :, :)

      COMPLEX(KIND=dp), ALLOCATABLE                      :: adjoint_inverse(:, :), &
                                                            adjoint_metric(:, :), &
                                                            inverse_gamma_K(:, :)
      INTEGER                                            :: i, ilocal, j, n_q_local, n_RI
      REAL(KIND=dp), ALLOCATABLE                         :: f_lambda(:)

      n_RI = ri_rs_kp%n_RI
      n_q_local = SIZE(ri_rs_kp%coulomb_in_metric_eigenbasis_q, 3)
      IF (ri_rs_kp%iq_zero == 0) THEN
         IF (MODULO(ri_rs_kp%nkp + 1, &
                    ri_rs_kp%ri_rs%para_env%num_pe) == ri_rs_kp%ri_rs%para_env%mepos) THEN
            n_q_local = n_q_local + 1
         END IF
      END IF
      ALLOCATE (gamma_M(n_RI, n_RI, n_q_local), gamma_V(n_RI, n_RI, n_q_local), SOURCE=z_zero)
      ALLOCATE (adjoint_inverse(n_RI, n_RI), adjoint_metric(n_RI, n_RI), &
                inverse_gamma_K(n_RI, n_RI), f_lambda(n_RI))
      DO ilocal = 1, SIZE(ri_rs_kp%coulomb_in_metric_eigenbasis_q, 3)
         ASSOCIATE (U => ri_rs_kp%metric_vectors(:, :, ilocal), &
                    lambda => ri_rs_kp%metric_eigenvalues(:, ilocal), &
                    G_K => gamma_K(:, :, ilocal))
            f_lambda(:) = regularized_inverse_eigenvalues(lambda, ri_rs_kp%regularization_RI)
            ! M^+ Γ_K, then V M^+ Γ_K + Γ_K M^+ V and Γ^V = M^+ Γ_K M^+ in the eigenbasis of M(q)
            DO j = 1, n_RI
               inverse_gamma_K(:, j) = f_lambda(:)*0.5_dp*(G_K(:, j) + CONJG(G_K(j, :)))
            END DO
            CALL ZGEMM("N", "N", n_RI, n_RI, n_RI, z_one, &
                       ri_rs_kp%coulomb_in_metric_eigenbasis_q(:, :, ilocal), n_RI, &
                       inverse_gamma_K, n_RI, z_zero, adjoint_inverse, n_RI)
            adjoint_inverse(:, :) = adjoint_inverse + CONJG(TRANSPOSE(adjoint_inverse))
            CALL regularized_metric_inverse_adjoint(lambda, ri_rs_kp%regularization_RI, &
                                                    adjoint_inverse, adjoint_metric)
            DO j = 1, n_RI
               DO i = 1, n_RI
                  inverse_gamma_K(i, j) = inverse_gamma_K(i, j)*f_lambda(j)
               END DO
            END DO
            CALL similarity_transform(U, .FALSE., inverse_gamma_K, gamma_V(:, :, ilocal))
            adjoint_metric(:, :) = adjoint_metric + inverse_gamma_K
            CALL similarity_transform(U, .FALSE., adjoint_metric, gamma_M(:, :, ilocal))
         END ASSOCIATE
      END DO
      DEALLOCATE (adjoint_inverse, adjoint_metric, inverse_gamma_K, f_lambda)

   END SUBROUTINE metric_and_coulomb_adjoints

END MODULE ri_rs_kp_forces_stress
