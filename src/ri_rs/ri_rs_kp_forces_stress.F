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
   USE basis_set_types,                      ONLY: gto_basis_set_type
   USE cell_types,                           ONLY: cell_type,&
                                                   pbc
   USE coulomb_integral_interface,           ONLY: compute_coulomb_2c_derivs,&
                                                   coulomb_integral_cleanup,&
                                                   coulomb_integral_context_type,&
                                                   coulomb_integral_init
   USE cp_array_utils,                       ONLY: cp_2d_r_p_type
   USE input_constants,                      ONLY: do_potential_short
   USE integral_library_types,               ONLY: cutoff_screen_factor,&
                                                   library_libint
   USE kinds,                                ONLY: dp,&
                                                   int_8
   USE kpoint_coulomb_2c,                    ONLY: ewald_reciprocal_forces_stress
   USE kpoint_transform,                     ONLY: cell_to_k_transform
   USE local_gemm_api,                       ONLY: local_dmatrix,&
                                                   local_gemm_ctxt_type,&
                                                   local_gemm_pool_type,&
                                                   prepare_matrices
   USE machine,                              ONLY: m_walltime
   USE mathconstants,                        ONLY: z_one,&
                                                   z_zero
   USE message_passing,                      ONLY: mp_mem_avail_per_rank_GB
   USE omp_lib,                              ONLY: omp_get_max_threads,&
                                                   omp_get_thread_num
   USE orbital_pointers,                     ONLY: ncoset
   USE qs_environment_types,                 ONLY: qs_environment_type
   USE r12_fundamentals,                     ONLY: r12_fundamentals_init
   USE ri_rs_ao_on_grid,                     ONLY: evaluate_ao_basis_on_grid
   USE ri_rs_kp_compute_Z_lP,                ONLY: solve_adjoint_Z_lP_q
   USE ri_rs_kp_compute_d_lP,                ONLY: cells_R_of_d_lP
   USE ri_rs_kp_compute_d_lP_analytic,       ONLY: &
        cell_bounds, contracted_ri_coefficients, crystal_space_group, d_lP_chunk_rows, &
        decode_integral_block, distinct_integral_blocks_of_orbit, flops_of_integral_block, &
        function_ranges_of_l_blocks, inverse_operations, message_chunk_GB, &
        order_ao_products_by_rows_needing_them, rank_group_size_for_ri_columns, &
        reference_ri_sets_of_block, reference_ri_sets_of_rank_in_group, &
        rotate_solid_harmonic_index, screening_fraction, unique_integral_blocks_of_rank_group
   USE ri_rs_kp_compute_d_lP_numeric,        ONLY: compute_d_lP_cutoffs,&
                                                   contract_selected_ri_potentials,&
                                                   d_lP_integration_accuracy,&
                                                   prepare_d_lP_integration_grid,&
                                                   ri_potential_bound,&
                                                   tabulate_ri_potentials,&
                                                   write_ri_rs_progress
   USE ri_rs_kp_metric_and_coulomb_matrices, ONLY: atom_contractions
   USE ri_rs_kp_orbitals_on_grid,            ONLY: ao_image_values_on_grid
   USE ri_rs_kp_types,                       ONLY: analytic_pair_type,&
                                                   d_lP_quadrature_grid_type,&
                                                   pair_slot_type,&
                                                   radial_interpolation_type,&
                                                   ri_rs_kp_type,&
                                                   space_group_type
   USE ri_rs_memory_budget,                  ONLY: budget_after_reserve,&
                                                   bytes_per_GB,&
                                                   complex_bytes,&
                                                   real_bytes
   USE ri_rs_regularized_metric_inverse,     ONLY: regularized_inverse_eigenvalues,&
                                                   regularized_metric_inverse_adjoint,&
                                                   similarity_transform
   USE ri_rs_three_centre_integrals,         ONLY: three_centre_context_create,&
                                                   three_centre_context_release,&
                                                   three_centre_integral_derivatives_of_atom_triple,&
                                                   three_centre_workspace_create,&
                                                   three_centre_workspace_release
   USE ri_rs_types,                          ONLY: ri_rs_env,&
                                                   rows_of_rank,&
                                                   three_centre_context_type,&
                                                   three_centre_workspace_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   ! One panel of screened RI images. Coefficients and positions refer to the same columns as V.
   TYPE :: potential_panel_type
      INTEGER, ALLOCATABLE :: atom(:)
      REAL(dp), ALLOCATABLE :: position(:, :), potential(:, :), weights(:, :), projection(:, :)
      TYPE(local_dmatrix) :: V, B, gradient, projected, total
   END TYPE potential_panel_type

   TYPE :: ao_shells_type
      TYPE(gto_basis_set_type), POINTER :: basis => NULL()
      INTEGER, ALLOCATABLE :: ranges(:, :)
   END TYPE ao_shells_type

   ! Shell norms can be cached even when the AO values and gradients do not fit.
   TYPE :: ao_frame_type
      REAL(dp), ALLOCATABLE :: adj(:, :, :), ao(:, :), norms(:, :)
   END TYPE ao_frame_type

   ! Read-only during the orbit sum. All arrays belong to one analytic derivative evaluation.
   TYPE :: derivative_grid_type
      ! Image cells, lookup tables for S' = S - R and T, and pairs ordered by (a, b, S').
      INTEGER :: nu_lower(3) = 0, d_lower(3) = 0, n_shifts_nu = 0
      INTEGER, ALLOCATABLE :: cells_active(:, :), nu_lookup(:, :, :), d_lookup(:, :, :)
      REAL(dp), ALLOCATABLE :: translation(:, :)
      TYPE(pair_slot_type), ALLOCATABLE :: pairs(:)
      ! Packed rows and AO offsets per atom image, with the largest value or gradient per row.
      INTEGER, ALLOCATABLE :: row_start(:, :), rows_of(:), value_start(:, :)
      REAL(dp), ALLOCATABLE :: values(:), gradients(:, :), row_max(:)
      TYPE(ao_shells_type), ALLOCATABLE :: atom(:)
      TYPE(ao_frame_type), ALLOCATABLE :: frame(:)
      ! Reference RI sets and column offsets of this rank and cutoff radii per atom.
      INTEGER, ALLOCATABLE :: own_sets(:, :), col_offset(:)
      REAL(dp), ALLOCATABLE :: set_share(:, :), cutoffs(:)
      ! N_k B(T) by RI column, signed phase class of T and grid row. U maps to contracted columns.
      INTEGER, ALLOCATABLE :: phase_class(:)
      REAL(dp), ALLOCATABLE :: B_lattice(:, :, :), U_atom(:, :, :)
   END TYPE derivative_grid_type

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_kp_forces_stress'

   ! Shares of the available memory per rank for B(T) of the derivative of d_lP, and for the
   ! matrices of a batch of lattice cells: g(Δ) and Ỹ(Δ) of the fit matrix D_ll'
   ! (forces_stress_from_D_llp), Γ̃(R) of the metric (forces_stress_from_metric_and_coulomb)
   REAL(KIND=dp), PARAMETER :: B_lattice_share = 0.25_dp, lattice_batch_share = 0.25_dp
   ! The products ϕ_μ ϕ_ν of the 3c derivative are screened with a threshold this much smaller than
   ! the rows: the virial weights them with the distance of r_l from the atoms
   REAL(KIND=dp), PARAMETER :: pair_screening_fraction = 1.0E-2_dp
   ! Screen up to max_rows_per_chunk rows of one integral block together. Within a chunk,
   ! split off a new DGEMM batch when the number of required products drops by more than 1/4.
   INTEGER, PARAMETER :: max_rows_per_chunk = 256, min_rows_per_batch = 16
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

   INTEGER, PARAMETER :: message_elements = INT(message_chunk_GB*bytes_per_GB/8.0_dp)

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
                                                            virial_local(3, 3)
      REAL(KIND=dp), ALLOCATABLE                         :: ao_gradients(:, :, :), ao_values(:, :), &
                                                            dE_dR_local(:, :), xi_R(:, :)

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
      ALLOCATE (xi_R(n_grid, ri_rs_kp%n_ao))
      ALLOCATE (dE_dR_local(3, ri_rs_kp%ri_rs%n_atom), SOURCE=0.0_dp)
      virial_local(:, :) = 0.0_dp
      DO i_cell = 1, n_cell
         IF (n_owned_k == 0) EXIT
         CALL ao_image_values_on_grid(ri_rs_kp, ri_rs_kp%ri_rs%grid_points, i_cell, ao_values, ao_gradients)
         IF (ALL(ao_gradients == 0.0_dp)) CYCLE

         ! Form Ξ(R) in parallel and sum the forces and virial in the original order.
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC, 1) &
         !$OMP SHARED(ri_rs_kp, xi_R, ao_gradients, phases, xi, i_cell, n_grid) &
         !$OMP PRIVATE(i_mu, ispin, l)
         DO i_mu = 1, ri_rs_kp%n_ao
            DO l = 1, n_grid
               xi_R(l, i_mu) = 0.0_dp
               IF (ALL(ao_gradients(:, l, i_mu) == 0.0_dp)) CYCLE
               DO ispin = 1, SIZE(xi, 4)
                  xi_R(l, i_mu) = xi_R(l, i_mu) + REAL(SUM(phases(i_cell, :)*xi(l, i_mu, :, ispin)), dp)
               END DO
            END DO
         END DO
         !$OMP END PARALLEL DO
         DO i_mu = 1, ri_rs_kp%n_ao
            atom_mu = atom_of_ao(i_mu)
            position_mu(:) = image_position(ri_rs_kp, atom_mu, ri_rs_kp%ao_image_cells(:, i_cell))
            DO l = 1, n_grid
               IF (xi_R(l, i_mu) == 0.0_dp) CYCLE
               atom_l = ri_rs_kp%ri_rs%grid_point_atom(l)
               term(:) = 2.0_dp*xi_R(l, i_mu)*ao_gradients(:, l, i_mu)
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

      DEALLOCATE (phases, atom_of_ao, ao_values, ao_gradients, dE_dR_local, xi_R, xi)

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
      INTEGER, ALLOCATABLE                               :: active_cells(:), cells_d(:, :), &
                                                            cells_D_llp(:, :), &
                                                            index_of_minus_q(:), owned_q(:), &
                                                            weighted_q(:)
      REAL(dp), ALLOCATABLE                              :: dE_dR_local(:, :), Y_rows(:)
      REAL(KIND=dp)                                      :: virial_local(3, 3)

      CALL timeset(routineN, handle)

      nkp = ri_rs_kp%nkp
      CALL q_points_with_partners(ri_rs_kp, index_of_minus_q, owned_q)
      n_q = SIZE(index_of_minus_q)
      ALLOCATE (weighted_q, SOURCE=PACK([(iq, iq=1, n_q)], [(index_of_minus_q(iq) >= iq, iq=1, n_q)]))
      CPASSERT(SUM(MERGE(2, 1, index_of_minus_q(weighted_q) > weighted_q)) == n_q)

      CALL solve_adjoint_Z_lP_q(ri_rs_kp, ri_rs_kp%ri_rs%grid_points, ri_rs_kp%local_index_of_q, &
                                chi_z_adjoint, B_lP_q, chi_z_adjoint_zero, B_lP_zero)
      DEALLOCATE (chi_z_adjoint)
      IF (ALLOCATED(chi_z_adjoint_zero)) DEALLOCATE (chi_z_adjoint_zero)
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
         CALL forces_stress_from_d_lP_analytic(ri_rs_kp, active_cells, cells_d, B_lP_q, owned_q, &
                                               weighted_q, index_of_minus_q, 2.0_dp/REAL(nkp, dp), &
                                               dE_dR_local, virial_local)
      END IF
      CALL ri_rs_kp%ri_rs%para_env%sum(dE_dR_local)
      dE_dR(:, :) = dE_dR + dE_dR_local
      CALL ri_rs_kp%ri_rs%para_env%sum(virial_local)
      virial(:, :) = virial + virial_local

      DEALLOCATE (dE_dR_local)

      CALL timestop(handle)

   END SUBROUTINE forces_stress_from_fit_coefficients

! **************************************************************************************************
!> \brief Adds (1/N_k) Σ_q Tr[Γ^M(q) dM(q) + Γ^V(q) dV_rec(q)] with Γ^M(q), Γ^V(q) from
!>        metric_coulomb_adjoint. M(q) = Σ_R p(q,R) M(R) with M_PQ(R) = (P 0|erfc(ωr)/r|Q R) of
!>        ri_2c_integrals_of_all_cells gives Σ_R Σ_PQ Γ̃_PQ(R) dM_PQ(R), Γ̃(R) = Re Σ_q w_q Γ^M(q)* p(q,R);
!>        V_rec is the reciprocal Ewald part of add_ewald_reciprocal. With AUTO_RI both adjoints
!>        stay in the contracted basis. The fixed, real U commutes with the q sum, so we expand
!>        Γ̃(R) only for local atom pairs. The reciprocal sum applies U to Fourier vectors.
!>        On even k meshes Γ^M(0) of the charge neutralisation is the q point N_k + 1 with
!>        w_q = 1 and p = 1.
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

      INTEGER                                            :: batch_end, batch_start, first_cell, &
                                                            handle, n_batch, n_metric_cells, n_ri, &
                                                            nkp
      INTEGER, ALLOCATABLE                               :: index_of_minus_q(:), owned_q(:)
      REAL(KIND=dp)                                      :: a_coulomb, available_GB, b_long_range, &
                                                            batch_elements, virial_local(3, 3)
      REAL(KIND=dp), ALLOCATABLE                         :: dE_dR_local(:, :), &
                                                            gamma_lattice(:, :, :), q_weights(:)
      TYPE(cp_2d_r_p_type), ALLOCATABLE                  :: contraction(:)

      CALL timeset(routineN, handle)

      a_coulomb = 1.0_dp
      b_long_range = 0.0_dp
      IF (PRESENT(scale_coulomb)) a_coulomb = scale_coulomb
      IF (PRESENT(scale_long_range)) b_long_range = scale_long_range

      nkp = ri_rs_kp%nkp
      CALL q_points_with_partners(ri_rs_kp, index_of_minus_q, owned_q)
      CPASSERT(SIZE(owned_q) == SIZE(gamma_M, 3))
      ALLOCATE (q_weights, SOURCE=MERGE(2.0_dp, 1.0_dp, index_of_minus_q(owned_q) > owned_q))

      ! ∂V(q)/∂M(q) = a. Combine the adjoints in the contracted basis.
      IF (a_coulomb /= 1.0_dp) gamma_M(:, :, :) = gamma_M + (a_coulomb - 1.0_dp)*gamma_V
      CALL atom_contractions(ri_rs_kp%auto_ri, contraction)

      CPASSERT(ALLOCATED(ri_rs_kp%metric_lattice_cells))
      ALLOCATE (dE_dR_local(3, ri_rs_kp%ri_rs%n_atom), SOURCE=0.0_dp)
      virial_local(:, :) = 0.0_dp
      CALL mp_mem_avail_per_rank_GB(ri_rs_kp%ri_rs%para_env, available_GB)
      n_metric_cells = SIZE(ri_rs_kp%metric_lattice_cells, 2)
      n_ri = SIZE(gamma_M, 1)
      batch_elements = lattice_batch_share*available_GB*1.0E9_dp/8.0_dp
      ! Each rank keeps at most ceil(n_batch/num_pe) cells. The phase construction
      ! still needs n_batch**2 unit images, and one RI column must fit the message.
      ASSOCIATE (num_pe => ri_rs_kp%ri_rs%para_env%num_pe)
         n_batch = MAX(1, INT(MIN(REAL(n_metric_cells, dp), SQRT(MIN(batch_elements, REAL(HUGE(0), dp))), &
                                  num_pe*MAX(1.0_dp, AINT(batch_elements/REAL(n_ri, dp)**2)))))
         IF (num_pe > 1) THEN
            CPASSERT(n_ri <= message_elements)
            n_batch = MIN(n_batch, message_elements/n_ri)
         END IF
      END ASSOCIATE
      DO batch_start = 1, n_metric_cells, n_batch
         batch_end = batch_start + MIN(n_batch - 1, n_metric_cells - batch_start)
         CALL q_to_lattice_adjoint(ri_rs_kp, gamma_M, owned_q, q_weights, &
                                   ri_rs_kp%metric_lattice_cells(:, batch_start:batch_end), &
                                   gamma_lattice, first_cell)
         CALL forces_stress_from_metric_lattice_sum(ri_rs_kp, &
                                                    ri_rs_kp%metric_lattice_cells(:, batch_start:batch_end), &
                                                    gamma_lattice, first_cell, 1.0_dp/REAL(nkp, dp), &
                                                    dE_dR_local, virial_local, contraction)
         DEALLOCATE (gamma_lattice)
      END DO
      DEALLOCATE (gamma_M)

      IF (a_coulomb /= 0.0_dp) THEN
         CALL ewald_reciprocal_forces_stress(gamma_V, qs_env, ri_rs_kp%qpoints, 'RI_AUX', &
                                             ri_rs_kp%ri_rs%ri_metric%omega, owned_q, &
                                             a_coulomb*q_weights/REAL(nkp, dp), &
                                             dE_dR_local, virial_local, contraction=contraction)
      END IF
      ! b erf(ω r)/r
      IF (b_long_range /= 0.0_dp) THEN
         CALL ewald_reciprocal_forces_stress(gamma_V, qs_env, ri_rs_kp%qpoints, 'RI_AUX', &
                                             omega_long_range, owned_q, &
                                             b_long_range*q_weights/REAL(nkp, dp), &
                                             dE_dR_local, virial_local, &
                                             without_q_plus_G_zero=.TRUE., contraction=contraction)
      END IF
      CALL ri_rs_kp%ri_rs%para_env%sum(dE_dR_local)
      dE_dR(:, :) = dE_dR + dE_dR_local
      CALL ri_rs_kp%ri_rs%para_env%sum(virial_local)
      virial(:, :) = virial + virial_local
      DEALLOCATE (dE_dR_local, gamma_V)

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
!>        gamma_lattice. With AUTO_RI only the block U_A Γ̃_AB(R) U_Bᵀ for the current pair
!>        is needed in the reference basis.
!> \param ri_rs_kp RI-RS k-point data: basis sets, cell, k mesh, RI-RS grid (ri_rs) and para_env
!> \param cells cells R of M(R)
!> \param gamma_lattice Γ̃(R) of this rank's cells in the same basis as Γ^M(q)
!> \param first_cell index in cells of the first cell of gamma_lattice
!> \param prefactor factor in front of the sum
!> \param dE_dR dE/dR_A of this rank, indexed (Cartesian direction, atom); the term is added
!> \param virial -dE/dε (CP2K convention of pv_virial) is added
!> \param contraction Atom-local reference-to-optimized basis transformations
! **************************************************************************************************
   SUBROUTINE forces_stress_from_metric_lattice_sum(ri_rs_kp, cells, gamma_lattice, first_cell, &
                                                    prefactor, dE_dR, virial, contraction)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      INTEGER, INTENT(IN)                                :: cells(:, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(IN), TARGET     :: gamma_lattice(:, :, :)
      INTEGER, INTENT(IN)                                :: first_cell
      REAL(KIND=dp), INTENT(IN)                          :: prefactor
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)
      TYPE(cp_2d_r_p_type), INTENT(IN), OPTIONAL         :: contraction(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'forces_stress_from_metric_lattice_sum'

      INTEGER                                            :: a, b, first_P, first_Q, handle, i_cell, &
                                                            i_xyz, iset, jset, max_am, max_ref, &
                                                            n_a, n_b, ncoi, ncoj, nsgfi, nsgfj, &
                                                            sgfi, sgfj
      REAL(KIND=dp)                                      :: dab, dr_ab, ra(3), rb(3), term(3)
      REAL(KIND=dp), ALLOCATABLE                         :: contracted(:, :), derivatives(:, :, :), &
                                                            work(:, :)
      REAL(KIND=dp), ALLOCATABLE, TARGET                 :: gamma_ref(:, :)
      REAL(KIND=dp), POINTER                             :: gamma_ab(:, :)
      TYPE(coulomb_integral_context_type)                :: context
      TYPE(gto_basis_set_type), POINTER                  :: basis_a, basis_b
      TYPE(ri_rs_env), POINTER                           :: ri_rs

      CALL timeset(routineN, handle)

      ! First derivatives need one extra order. Grow the shared table before any thread reads it.
      ri_rs => ri_rs_kp%ri_rs
      max_am = 0
      DO a = 1, ri_rs%n_atom
         basis_a => ri_rs%basis_set_RI(ri_rs%particle_set(a)%atomic_kind%kind_number)%gto_basis_set
         max_am = MAX(max_am, MAXVAL(basis_a%lmax))
      END DO
      CALL r12_fundamentals_init(2*max_am + 1, ri_rs%ri_metric, ri_rs%para_env)

      ! For the short-range metric use the same bound as the primitive screening in compute_coulomb_2c_derivs.
      dr_ab = HUGE(1.0_dp)
      IF (ri_rs%ri_metric%potential_type == do_potential_short) THEN
         dr_ab = ri_rs%ri_metric%cutoff_radius*cutoff_screen_factor
      END IF
      !$OMP PARALLEL DEFAULT(NONE) &
      !$OMP SHARED(ri_rs_kp, ri_rs, first_cell, gamma_lattice, cells, prefactor, ncoset, max_am, contraction, dr_ab) &
      !$OMP PRIVATE(context, A, b, basis_a, basis_b, first_P, first_Q, n_a, n_b, ra, rb, dab, i_cell, &
      !$OMP         iset, jset, ncoi, ncoj, sgfi, sgfj, nsgfi, nsgfj, i_xyz, term, &
      !$OMP         max_ref, gamma_ab, gamma_ref, work, derivatives, contracted) &
      !$OMP REDUCTION(+:dE_dR, virial)
      IF (PRESENT(contraction)) THEN
         max_ref = MAXVAL(ri_rs_kp%auto_ri%sizes_ref_RI)
         ALLOCATE (gamma_ref(max_ref, max_ref), work(max_ref, MAXVAL(ri_rs_kp%auto_ri%sizes_opt_RI)))
         gamma_ab => gamma_ref
      END IF
      context = coulomb_integral_context_type()
      CALL coulomb_integral_init(context, max_am_2c=max_am, derivative_order=1, library=library_libint)
      DO a = 1, ri_rs%n_atom
         first_P = ri_rs_kp%i_RI_start_from_atom(a)
         n_a = ri_rs_kp%i_RI_end_from_atom(a) - first_P + 1
         IF (n_a == 0) CYCLE
         basis_a => ri_rs%basis_set_RI(ri_rs%particle_set(a)%atomic_kind%kind_number)%gto_basis_set
         ra = pbc(ri_rs%particle_set(a)%r, ri_rs%cell)
         DO b = 1, ri_rs%n_atom
            first_Q = ri_rs_kp%i_RI_start_from_atom(b)
            n_b = ri_rs_kp%i_RI_end_from_atom(b) - first_Q + 1
            IF (n_b == 0) CYCLE
            basis_b => ri_rs%basis_set_RI(ri_rs%particle_set(b)%atomic_kind%kind_number)%gto_basis_set
            !$OMP DO SCHEDULE(DYNAMIC)
            DO i_cell = 1, SIZE(gamma_lattice, 3)
               IF (a == b .AND. ALL(cells(:, first_cell + i_cell - 1) == 0)) CYCLE
               rb = image_position(ri_rs_kp, b, cells(:, first_cell + i_cell - 1))
               dab = NORM2(rb - ra)
               IF (basis_a%kind_radius + basis_b%kind_radius + dr_ab < dab) CYCLE
               IF (PRESENT(contraction)) THEN
                  ! U_A Γ̃_AB(R) U_Bᵀ. Read the contracted block with its lattice leading dimension.
                  CALL dgemm('N', 'N', basis_a%nsgf, n_b, n_a, 1.0_dp, contraction(a)%array, basis_a%nsgf, &
                             gamma_lattice(first_P, first_Q, i_cell), SIZE(gamma_lattice, 1), 0.0_dp, work, max_ref)
                  CALL dgemm('N', 'T', basis_a%nsgf, basis_b%nsgf, n_b, 1.0_dp, work, max_ref, &
                             contraction(b)%array, basis_b%nsgf, 0.0_dp, gamma_ref, max_ref)
               ELSE
                  gamma_ab => gamma_lattice(first_P:first_P + n_a - 1, first_Q:first_Q + n_b - 1, i_cell)
               END IF
               DO iset = 1, basis_a%nset
                  ncoi = basis_a%npgf(iset)*ncoset(basis_a%lmax(iset))
                  sgfi = basis_a%first_sgf(1, iset)
                  nsgfi = basis_a%nsgf_set(iset)
                  DO jset = 1, basis_b%nset
                     IF (basis_a%set_radius(iset) + basis_b%set_radius(jset) + dr_ab < dab) CYCLE
                     ncoj = basis_b%npgf(jset)*ncoset(basis_b%lmax(jset))
                     sgfj = basis_b%first_sgf(1, jset)
                     nsgfj = basis_b%nsgf_set(jset)
                     ALLOCATE (derivatives(ncoi, ncoj, 3), contracted(nsgfi, nsgfj))
                     derivatives = 0.0_dp
                     CALL compute_coulomb_2c_derivs(derivatives, basis_a%lmin(iset), basis_a%lmax(iset), &
                                                    basis_a%npgf(iset), basis_a%zet(:, iset), basis_a%pgf_radius(:, iset), &
                                                    ra, basis_b%lmin(jset), basis_b%lmax(jset), basis_b%npgf(jset), &
                                                    basis_b%zet(:, jset), basis_b%pgf_radius(:, jset), rb, dab, &
                                                    context, ri_rs%ri_metric)
                     DO i_xyz = 1, 3
                        contracted = 0.0_dp
                        CALL ab_contract(contracted, derivatives(:, :, i_xyz), basis_a%sphi(:, sgfi:), &
                                         basis_b%sphi(:, sgfj:), ncoi, ncoj, nsgfi, nsgfj)
                        term(i_xyz) = prefactor*SUM(contracted*gamma_ab(sgfi:sgfi + nsgfi - 1, sgfj:sgfj + nsgfj - 1))
                     END DO
                     dE_dR(:, a) = dE_dR(:, a) + term
                     dE_dR(:, b) = dE_dR(:, b) - term
                     CALL add_virial(virial, term, ra - rb)
                     DEALLOCATE (derivatives, contracted)
                  END DO
               END DO
            END DO
            !$OMP END DO NOWAIT
         END DO
      END DO
      CALL coulomb_integral_cleanup(context)
      IF (PRESENT(contraction)) DEALLOCATE (gamma_ref, work)
      !$OMP END PARALLEL

      CALL timestop(handle)

   END SUBROUTINE forces_stress_from_metric_lattice_sum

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
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT), TARGET    :: lattice(:, :, :)
      INTEGER, INTENT(OUT)                               :: first_cell

      COMPLEX(KIND=dp), ALLOCATABLE                      :: phases(:, :)
      INTEGER                                            :: first_col, i_q, i_rank, last_col, ld, &
                                                            low, n_cell, n_cols, n_local, n_pack, &
                                                            n_phase, n_rows, num_pe
      INTEGER, ALLOCATABLE                               :: counts(:)
      REAL(dp), ALLOCATABLE                              :: packed(:, :, :), weights(:, :)
      REAL(dp), ALLOCATABLE, TARGET                      :: buffer(:, :), received(:)
      REAL(dp), CONTIGUOUS, POINTER                      :: local(:, :, :), output(:, :)

      n_cell = SIZE(cells, 2)
      n_rows = SIZE(values_q, 1)
      num_pe = ri_rs_kp%ri_rs%para_env%num_pe
      CALL rows_of_rank(n_cell, ri_rs_kp%ri_rs%para_env%mepos, num_pe, first_cell, n_rows=n_local)
      ALLOCATE (lattice(n_rows, SIZE(values_q, 2), n_local))

      CPASSERT(SIZE(owned_q, KIND=int_8) <= INT(HUGE(0), int_8)/2)
      n_phase = 2*SIZE(owned_q)
      ! All ranks must scatter the same columns, including ranks without q points.
      n_cols = MIN(SIZE(values_q, 2), MAX(1, 1048576/MAX(1, n_phase)/n_rows))
      IF (num_pe > 1) THEN
         CALL ri_rs_kp%ri_rs%para_env%min(n_cols)
         n_cols = MIN(n_cols, message_elements/n_cell/n_rows)
         ALLOCATE (buffer(n_rows*n_cols, n_cell), received(n_rows*n_cols*n_local), counts(num_pe))
         DO i_rank = 0, num_pe - 1
            CALL rows_of_rank(n_cell, i_rank, num_pe, low, n_rows=counts(i_rank + 1))
         END DO
      ELSE
         CPASSERT(SIZE(values_q, 2) <= HUGE(0)/n_rows)
      END IF
      IF (n_phase > 0) THEN
         CALL cell_phases_of_q(ri_rs_kp, owned_q, cells, phases)
         ! Re[conjg(Γ) p] = Re[Γ] Re[p] + Im[Γ] Im[p]. Pack a few RI columns at a
         ! time to avoid a second copy of the full complex matrix on the local q mesh.
         ALLOCATE (weights(n_phase, n_cell))
         DO i_q = 1, SIZE(owned_q)
            weights(2*i_q - 1, :) = q_weights(i_q)*REAL(phases(:, i_q), dp)
            weights(2*i_q, :) = q_weights(i_q)*AIMAG(phases(:, i_q))
         END DO
         DEALLOCATE (phases)
         ALLOCATE (packed(n_rows, n_cols, n_phase))
      END IF

      DO first_col = 1, SIZE(values_q, 2), n_cols
         n_pack = MIN(n_cols, SIZE(values_q, 2) - first_col + 1)
         last_col = first_col + (n_pack - 1)
         IF (num_pe > 1) THEN
            ! Keep cells consecutive even in the final, shorter column block.
            ld = n_rows*n_pack
            output(1:ld, 1:n_cell) => buffer
         ELSE
            ld = n_rows*SIZE(values_q, 2)
         END IF
         IF (n_phase > 0) THEN
            DO i_q = 1, SIZE(owned_q)
               packed(:, :n_pack, 2*i_q - 1) = REAL(values_q(:, first_col:last_col, i_q), dp)
               packed(:, :n_pack, 2*i_q) = AIMAG(values_q(:, first_col:last_col, i_q))
            END DO
            IF (num_pe > 1) THEN
               CALL dgemm('N', 'N', ld, n_cell, n_phase, 1.0_dp, packed, n_rows*n_cols, &
                          weights, n_phase, 0.0_dp, output, ld)
            ELSE
               CALL dgemm('N', 'N', n_rows*n_pack, n_cell, n_phase, 1.0_dp, packed, n_rows*n_cols, &
                          weights, n_phase, 0.0_dp, lattice(1, first_col, 1), ld)
            END IF
         ELSE IF (num_pe > 1) THEN
            output = 0.0_dp
         ELSE
            lattice(:, first_col:last_col, :) = 0.0_dp
         END IF
         IF (num_pe > 1) THEN
            CALL ri_rs_kp%ri_rs%para_env%sum_scatter(output, received(:ld*n_local), counts*ld)
            local(1:n_rows, 1:n_pack, 1:n_local) => received
            lattice(:, first_col:last_col, :) = local
         END IF
      END DO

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
   SUBROUTINE forces_stress_from_d_lP_analytic(ri_rs_kp, active_cells, cells_d, B_lP_q, owned_q, &
                                               weighted_q, index_of_minus_q, prefactor, dE_dR, virial)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      INTEGER, INTENT(IN)                                :: active_cells(:), cells_d(:, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(INOUT)       :: B_lP_q(:, :, :)
      INTEGER, INTENT(IN)                                :: owned_q(:), weighted_q(:), &
                                                            index_of_minus_q(:)
      REAL(KIND=dp), INTENT(IN)                          :: prefactor
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'forces_stress_from_d_lP_analytic'

      INTEGER :: a, active_lower(3), b, block(9), handle, i, i_pair, i_unique_block, j, l, &
         max_ao_per_atom, max_ri_per_atom, n_active_cells, n_ao, n_grid, n_owned_unique_blocks, &
         n_pairs, n_ranks_per_rank_group, n_rows, n_segments, next_progress, rank_in_rank_group, &
         row, rows_per_chunk, shift(3), thread, value_offset
      INTEGER(KIND=int_8)                                :: n_done, n_done_now, n_rows_orbit
      INTEGER(KIND=int_8), ALLOCATABLE                   :: owned_unique_block_indices(:)
      INTEGER(KIND=int_8), POINTER                       :: unique_block_indices(:)
      INTEGER, ALLOCATABLE :: active_lookup(:, :, :), inverse(:), largest_first(:), &
         n_owned_of_rank(:), own_functions(:, :), position_a(:), position_b(:), &
         segment_image(:, :), segment_n_rows(:), shifts_nu(:, :)
      REAL(dp)                                           :: center(3), column_GB, &
                                                            integral_buffer_GB, start_time, &
                                                            thread_buffers_GB, threshold
      REAL(dp), ALLOCATABLE :: cell_phases(:, :), class_phases(:, :), dE_dR_thread(:, :, :), &
         flops(:), kind_flops(:), pair_weight_buffer(:, :), positions_in_rank_group(:), &
         segment_amax(:), segment_center(:, :), segment_radius(:), virial_thread(:, :, :)
      TYPE(derivative_grid_type)                         :: grid
      TYPE(space_group_type)                             :: space_group
      TYPE(three_centre_context_type)                    :: integral_context
      TYPE(three_centre_workspace_type), ALLOCATABLE     :: derivative_workspace(:), &
                                                            integral_workspace(:)

      ! Each rank pairs arbitrary atom images, so it needs all nonzero rows.
      CALL ao_values_on_nonzero_rows(ri_rs_kp, active_cells, 1, ri_rs_kp%ri_rs%n_grid_points, &
                                     grid%row_start, grid%rows_of, grid%value_start, grid%values, grid%gradients)
      CALL timeset(routineN, handle)

      CPASSERT(ALLOCATED(ri_rs_kp%d_lP_derivative_blocks))
      CALL compute_d_lP_cutoffs(ri_rs_kp, grid%cutoffs)
      ! ALLOCATE with SOURCE= of a vector-subscripted section gives lower bounds 0 with gfortran 14
      n_active_cells = SIZE(active_cells)
      ALLOCATE (grid%cells_active(3, n_active_cells), grid%translation(3, n_active_cells))
      grid%cells_active(:, :) = ri_rs_kp%ao_image_cells(:, active_cells)
      DO i = 1, n_active_cells
         grid%translation(:, i) = MATMUL(ri_rs_kp%ri_rs%cell%hmat, REAL(grid%cells_active(:, i), dp))
      END DO
      CALL cell_lookup_table(grid%cells_active, active_lookup, active_lower)
      CALL cell_lookup_table(cells_d, grid%d_lookup, grid%d_lower)
      ! S' = S - R between image cells
      CALL cell_differences(grid%cells_active, grid%cells_active, shifts_nu)
      CALL cell_lookup_table(shifts_nu, grid%nu_lookup, grid%nu_lower)
      grid%n_shifts_nu = SIZE(shifts_nu, 2)
      CALL crystal_space_group(ri_rs_kp, cells_d, space_group)
      CALL weighted_cell_phases(ri_rs_kp, weighted_q, index_of_minus_q, cells_d, cell_phases)
      CALL cells_with_equal_phases(cell_phases, grid%phase_class, class_phases)
      DEALLOCATE (cell_phases)
      n_grid = ri_rs_kp%ri_rs%n_grid_points

      ! Largest AO value or AO gradient of every row of every image (a, R_i)
      ALLOCATE (grid%row_max(SIZE(grid%rows_of)))
      !$OMP PARALLEL DO DEFAULT(NONE) COLLAPSE(2) SCHEDULE(DYNAMIC) &
      !$OMP SHARED(ri_rs_kp, n_active_cells, grid) PRIVATE(A, i, j, n_ao, value_offset)
      DO i = 1, n_active_cells
         DO a = 1, ri_rs_kp%ri_rs%n_atom
            n_ao = ri_rs_kp%i_ao_end_from_atom(a) - ri_rs_kp%i_ao_start_from_atom(a) + 1
            DO j = grid%row_start(a, i), next_row_start(grid%row_start, a, i) - 1
               value_offset = grid%value_start(a, i) + (j - grid%row_start(a, i))*n_ao
               grid%row_max(j) = MAX(MAXVAL(ABS(grid%values(value_offset + 1:value_offset + n_ao))), &
                                     MAXVAL(ABS(grid%gradients(:, value_offset + 1:value_offset + n_ao))))
            END DO
         END DO
      END DO
      !$OMP END PARALLEL DO

      ! Pairs (a 0, b S') on every rank, with their segments: the image cells (i, j) of a and b with
      ! shared grid rows and the sphere around these rows, shifted by -R_i into the frame of the
      ! pair. Store the largest product of the row bounds for each segment.
      n_pairs = ri_rs_kp%ri_rs%n_atom**2*grid%n_shifts_nu
      ALLOCATE (grid%pairs(n_pairs))
      !$OMP PARALLEL DEFAULT(NONE) SHARED(ri_rs_kp, grid, active_lookup, active_lower, &
      !$OMP shifts_nu, n_active_cells, n_grid, n_pairs) PRIVATE(A, b, i, i_pair, j, n_rows, n_segments, &
      !$OMP        position_a, position_b, segment_image, segment_n_rows, segment_center, &
      !$OMP        segment_radius, segment_amax, center, l, row, shift)
      ALLOCATE (position_a(n_grid), position_b(n_grid), segment_image(2, n_active_cells), &
                segment_n_rows(n_active_cells), segment_center(3, n_active_cells), &
                segment_radius(n_active_cells), segment_amax(n_active_cells))
      !$OMP DO SCHEDULE(DYNAMIC)
      DO i_pair = 1, n_pairs
         a = (i_pair - 1)/(ri_rs_kp%ri_rs%n_atom*grid%n_shifts_nu) + 1
         b = MODULO((i_pair - 1)/grid%n_shifts_nu, ri_rs_kp%ri_rs%n_atom) + 1
         shift = shifts_nu(:, MODULO(i_pair - 1, grid%n_shifts_nu) + 1)
         n_segments = 0
         DO i = 1, n_active_cells
            j = cell_lookup(active_lookup, active_lower, grid%cells_active(:, i) + shift)
            IF (j == 0) CYCLE
            CALL intersect_sorted(grid%rows_of(grid%row_start(a, i):next_row_start(grid%row_start, a, i) - 1), &
                                  grid%rows_of(grid%row_start(b, j):next_row_start(grid%row_start, b, j) - 1), &
                                  position_a, position_b, n_rows)
            IF (n_rows == 0) CYCLE
            n_segments = n_segments + 1
            segment_image(:, n_segments) = [i, j]
            segment_n_rows(n_segments) = n_rows
            center(:) = 0.0_dp
            segment_amax(n_segments) = 0.0_dp
            DO l = 1, n_rows
               segment_amax(n_segments) = MAX(segment_amax(n_segments), &
                                              grid%row_max(grid%row_start(a, i) + position_a(l) - 1)* &
                                              grid%row_max(grid%row_start(b, j) + position_b(l) - 1))
               row = grid%rows_of(grid%row_start(a, i) + position_a(l) - 1)
               center(:) = center + ri_rs_kp%ri_rs%grid_points(:, row)
            END DO
            center(:) = center/REAL(n_rows, dp)
            segment_radius(n_segments) = 0.0_dp
            DO l = 1, n_rows
               row = grid%rows_of(grid%row_start(a, i) + position_a(l) - 1)
               segment_radius(n_segments) = MAX(segment_radius(n_segments), &
                                                NORM2(center - ri_rs_kp%ri_rs%grid_points(:, row)))
            END DO
            segment_center(:, n_segments) = center - grid%translation(:, i)
         END DO
         IF (n_segments == 0) CYCLE
         ALLOCATE (grid%pairs(i_pair)%pair)
         grid%pairs(i_pair)%pair%atom_a = a
         grid%pairs(i_pair)%pair%atom_b = b
         grid%pairs(i_pair)%pair%n_seg = n_segments
         ALLOCATE (grid%pairs(i_pair)%pair%seg_image, SOURCE=segment_image(:, 1:n_segments))
         ALLOCATE (grid%pairs(i_pair)%pair%seg_n_rows, SOURCE=segment_n_rows(1:n_segments))
         ALLOCATE (grid%pairs(i_pair)%pair%seg_center, SOURCE=segment_center(:, 1:n_segments))
         ALLOCATE (grid%pairs(i_pair)%pair%seg_radius, SOURCE=segment_radius(1:n_segments))
         ALLOCATE (grid%pairs(i_pair)%pair%seg_amax, SOURCE=segment_amax(1:n_segments))
      END DO
      !$OMP END DO
      DEALLOCATE (position_a, position_b, segment_image, segment_n_rows, segment_center, &
                  segment_radius, segment_amax)
      !$OMP END PARALLEL
      ! The forward fit saved the unique blocks at the derivative threshold on their listing
      ! ranks. Estimate the work on those blocks directly, using the derivative grid rows.
      unique_block_indices => ri_rs_kp%d_lP_derivative_blocks
      ALLOCATE (flops(SIZE(unique_block_indices)))
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) SHARED(ri_rs_kp, space_group, &
      !$OMP unique_block_indices, flops, grid) &
      !$OMP        PRIVATE(i, block, n_rows_orbit)
      DO i = 1, SIZE(unique_block_indices)
         flops(i) = 0.0_dp
         n_rows_orbit = estimated_rows_of_orbit(ri_rs_kp, space_group, unique_block_indices(i), grid)
         block = decode_integral_block(space_group, unique_block_indices(i))
         IF (n_rows_orbit > 0) flops(i) = flops_of_integral_block(ri_rs_kp, block(1), block(2), n_rows_orbit)
      END DO
      !$OMP END PARALLEL DO
      ! A column of B(T) of all rows and of the cells with different phases, the integral buffers of
      ! every thread and the chunks of B(q) exchanged between ranks. Per column, a thread holds
      ! n_ao(a) n_ao(b) values of: the integrals of the unique block and their derivatives for both
      ! AO centres (7), the pair weights (1), the kept integrals and weights (2) and, for B(T) in
      ! the contracted RI basis, the contracted integrals and weights and the reference weights (3).
      ! Each retained derivative also needs one index into the dense pair weights.
      ALLOCATE (n_owned_of_rank(ri_rs_kp%ri_rs%para_env%num_pe))
      CALL ri_rs_kp%ri_rs%para_env%allgather(SIZE(owned_q), n_owned_of_rank)
      CPASSERT(SUM(n_owned_of_rank) == SIZE(weighted_q))
      column_GB = 8.0_dp*REAL(SIZE(class_phases, 2), dp)*REAL(n_grid, dp)/1.0E9_dp
      max_ao_per_atom = MAXVAL(ri_rs_kp%ri_rs%sizes_AO)
      integral_buffer_GB = (13.0_dp*8.0_dp + STORAGE_SIZE(0)/8)*REAL(max_ao_per_atom, dp)**2/1.0E9_dp
      CALL rank_group_size_for_ri_columns(ri_rs_kp, space_group, unique_block_indices, flops, &
                                          column_GB, integral_buffer_GB, n_owned_of_rank, &
                                          n_ranks_per_rank_group, kind_flops, rows_per_chunk)
      rank_in_rank_group = MODULO(ri_rs_kp%ri_rs%para_env%mepos, n_ranks_per_rank_group)
      CALL reference_ri_sets_of_rank_in_group(ri_rs_kp, n_ranks_per_rank_group, rank_in_rank_group, &
                                              kind_flops, grid%own_sets, own_functions, grid%col_offset, &
                                              grid%set_share)
      ! N_k B_lp(T) = Re Σ_m w_m B_lp(q_m)* p_m(T) of every row l and of the cells T with
      ! different phases is formed once for all blocks: the time of the blocks does not grow with
      ! the k mesh
      CALL B_lattice_of_own_ri_columns(ri_rs_kp, B_lP_q, owned_q, weighted_q, class_phases, &
                                       n_ranks_per_rank_group, rank_in_rank_group, kind_flops, &
                                       n_owned_of_rank, rows_per_chunk, grid%B_lattice, grid%U_atom)
      DEALLOCATE (B_lP_q, class_phases, n_owned_of_rank)
      max_ri_per_atom = MAXVAL(grid%col_offset(2:) - grid%col_offset(:ri_rs_kp%ri_rs%n_atom))
      thread_buffers_GB = REAL(omp_get_max_threads(), dp)*integral_buffer_GB*max_ri_per_atom
      IF (ri_rs_kp%ri_rs%unit_nr > 0) THEN
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T72,I9)') &
            'RI-RS forces: ranks per rank group holding B(q) of all q:', n_ranks_per_rank_group
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T72,F9.2)') &
            'd_lP derivative B(T) of rank 0 [GB]:', 8.0_dp*REAL(SIZE(grid%B_lattice), dp)/1.0E9_dp
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T72,F9.2)') &
            'd_lP derivative integral buffers of the threads of rank 0 [GB]:', thread_buffers_GB
         FLUSH (ri_rs_kp%ri_rs%unit_nr)
      END IF
      CALL build_grid_cache(ri_rs_kp, space_group, thread_buffers_GB, grid)
      ! A full AO frame cache makes the packed input values and gradients redundant.
      ! Drop them before allocating the per-thread integral workspaces.  Partial caches
      ! retain the packed arrays because uncached operations still transform rows lazily.
      IF (ALL([(ALLOCATED(grid%frame(i)%ao), i=1, space_group%n_op)])) THEN
         DEALLOCATE (grid%values, grid%gradients)
      END IF
      CALL unique_integral_blocks_of_rank_group(ri_rs_kp, space_group, n_ranks_per_rank_group, &
                                                unique_block_indices, flops, owned_unique_block_indices, &
                                                positions_in_rank_group, largest_first)
      n_owned_unique_blocks = SIZE(owned_unique_block_indices)
      DEALLOCATE (flops)

      CALL three_centre_context_create(integral_context, ri_rs_kp%ri_rs%ri_metric, &
                                       ri_rs_kp%ri_rs%basis_set_AO, ri_rs_kp%ri_rs%basis_set_AO, &
                                       ri_rs_kp%ri_rs%basis_set_RI, &
                                       ri_rs_kp%ri_rs%atomic_kind_set, &
                                       ri_rs_kp%ri_rs%cell, ri_rs_kp%ri_rs%n_atom, &
                                       ri_rs_kp%ri_rs%para_env, &
                                       ri_rs_kp%ri_rs%particle_set, derivative_order=1)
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
      ALLOCATE (pair_weight_buffer(max_ao_per_atom**2*max_ri_per_atom, 0:omp_get_max_threads() - 1))
      dE_dR_thread(:, :, :) = 0.0_dp
      virial_thread(:, :, :) = 0.0_dp
      threshold = screening_fraction*d_lP_integration_accuracy(ri_rs_kp)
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
      CALL inverse_operations(space_group, inverse)
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) SHARED(ri_rs_kp, space_group, &
      !$OMP        inverse, owned_unique_block_indices, n_owned_unique_blocks, integral_context, &
      !$OMP integral_workspace, derivative_workspace, grid, threshold, prefactor, &
      !$OMP dE_dR_thread, virial_thread, n_done, &
      !$OMP        next_progress, start_time, positions_in_rank_group, largest_first, &
      !$OMP        pair_weight_buffer) PRIVATE(i, i_unique_block, n_done_now, thread)
      DO i = 1, n_owned_unique_blocks
         i_unique_block = largest_first(i)
         thread = omp_get_thread_num()
         CALL add_forces_stress_of_orbit(ri_rs_kp, space_group, inverse, owned_unique_block_indices(i_unique_block), &
                                         positions_in_rank_group(i_unique_block), integral_context, &
                                         integral_workspace(thread), derivative_workspace(thread), grid, &
                                         threshold, prefactor, pair_weight_buffer, dE_dR_thread, virial_thread)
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
!> \brief Cache AO values, gradients and shell norms in the frames used by the derivative.
!>        Cap the extra storage at a tenth of the memory per rank that is left after the reserve
!>        and the integral buffers of the threads. Cache the smaller shell norms first to avoid
!>        repeating the reductions for every chunk, then as many full AO frames as fit.
!> \param ri_rs_kp RI-RS k-point data
!> \param space_group crystal operations
!> \param thread_buffers_GB integral buffers of all threads of a rank, allocated after the cache [GB]
!> \param grid packed AO data and cached frames
! **************************************************************************************************
   SUBROUTINE build_grid_cache(ri_rs_kp, space_group, thread_buffers_GB, grid)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(space_group_type), INTENT(IN)                 :: space_group
      REAL(dp), INTENT(IN)                               :: thread_buffers_GB
      TYPE(derivative_grid_type), INTENT(INOUT)          :: grid

      REAL(dp), PARAMETER                                :: cache_share = 0.1_dp

      INTEGER                                            :: a, first, i, j, n, n_cached, n_full, &
                                                            n_norms, n_rows, n_values, nao, &
                                                            nshell, ofs, op
      INTEGER, ALLOCATABLE                               :: offsets(:)
      REAL(dp)                                           :: ao_GB, available_GB, cache_GB, norms_GB

      ALLOCATE (grid%atom(ri_rs_kp%ri_rs%n_atom), grid%frame(space_group%n_op))
      nshell = 0
      DO a = 1, SIZE(grid%atom)
         grid%atom(a)%basis => ri_rs_kp%ri_rs%basis_set_AO(ri_rs_kp%ri_rs%particle_set(a)%atomic_kind%kind_number)%gto_basis_set
         CALL function_ranges_of_l_blocks(grid%atom(a)%basis, grid%atom(a)%ranges)
         nshell = MAX(nshell, SIZE(grid%atom(a)%ranges, 2))
      END DO
      DO op = 1, space_group%n_op
         IF (space_group%is_pure_translation(op)) CYCLE
         ASSOCIATE (rot => space_group%sph_rot(:, :, :, op))
            ALLOCATE (grid%frame(op)%adj, SOURCE=RESHAPE(rot, SHAPE(rot), ORDER=[2, 1, 3]))
         END ASSOCIATE
      END DO

      n_rows = SIZE(grid%rows_of)
      n_values = SIZE(grid%values)
      CALL mp_mem_avail_per_rank_GB(ri_rs_kp%ri_rs%para_env, available_GB)
      IF (n_rows == 0 .OR. n_values == 0 .OR. nshell == 0) RETURN
      cache_GB = cache_share*MAX(0.0_dp, budget_after_reserve(available_GB)/bytes_per_GB - thread_buffers_GB)
      norms_GB = 8.0E-9_dp*REAL(nshell, dp)*n_rows
      ao_GB = 8.0E-9_dp*4.0_dp*n_values
      n_full = INT(MIN(REAL(space_group%n_op, dp), cache_GB/(ao_GB + norms_GB)))
      n_norms = INT(MIN(REAL(space_group%n_op, dp), cache_GB/norms_GB))
      n_cached = INT(MIN(REAL(n_norms, dp), MAX(0.0_dp, cache_GB - n_norms*norms_GB)/ao_GB))
      ! Keep the full frames if dropping one would add at most one set of shell norms.
      IF (n_norms - n_full <= n_full - n_cached) THEN
         n_norms = n_full
         n_cached = n_full
      END IF
      IF (n_norms == 0) RETURN
      DO op = 1, n_norms
         ALLOCATE (grid%frame(op)%norms(nshell, n_rows))
         IF (op <= n_cached) ALLOCATE (grid%frame(op)%ao(4, n_values))
      END DO
      !$OMP PARALLEL DO DEFAULT(NONE) COLLAPSE(2) SCHEDULE(DYNAMIC) &
      !$OMP SHARED(grid, n_norms) PRIVATE(op, A, i, n, nao, ofs, j, offsets, first)
      DO op = 1, n_norms
         DO a = 1, SIZE(grid%atom)
            nao = grid%atom(a)%basis%nsgf
            DO i = 1, SIZE(grid%cells_active, 2)
               first = grid%row_start(a, i)
               n = next_row_start(grid%row_start, a, i) - first
               IF (n == 0) CYCLE
               ofs = grid%value_start(a, i)
               ALLOCATE (offsets(n))
               offsets(:) = [(ofs + (j - 1)*nao, j=1, n)]
               IF (ALLOCATED(grid%frame(op)%ao)) THEN
                  CALL transform_ao_rows(grid%atom(a), grid%frame(op)%adj, grid%values, grid%gradients, offsets, &
                                         grid%frame(op)%ao(:, ofs + 1:ofs + n*nao), &
                                         grid%frame(op)%norms(:, first:first + n - 1))
               ELSE
                  CALL transform_ao_rows(grid%atom(a), grid%frame(op)%adj, grid%values, grid%gradients, offsets, &
                                         norms=grid%frame(op)%norms(:, first:first + n - 1))
               END IF
               DEALLOCATE (offsets)
            END DO
         END DO
      END DO
      !$OMP END PARALLEL DO
   END SUBROUTINE build_grid_cache

! **************************************************************************************************
!> \brief Transform the AO index of the values and gradients and take their joint shell norms.
!> \param atom AO basis and shell ranges of the atom
!> \param adj adjoint rotation, unallocated for pure translations
!> \param values packed AO values
!> \param gradients packed AO gradients
!> \param offsets offset of each row in the packed arrays
!> \param ao transformed values and gradients
!> \param norms transformed shell norms of each row
! **************************************************************************************************
   SUBROUTINE transform_ao_rows(atom, adj, values, gradients, offsets, ao, norms)
      TYPE(ao_shells_type), INTENT(IN)                   :: atom
      REAL(dp), ALLOCATABLE, INTENT(IN)                  :: adj(:, :, :)
      REAL(dp), INTENT(IN)                               :: values(:), gradients(:, :)
      INTEGER, INTENT(IN)                                :: offsets(:)
      REAL(dp), INTENT(OUT), OPTIONAL                    :: ao(:, :), norms(:, :)

      INTEGER                                            :: hi, j, l, lo, n, nao, ofs
      REAL(dp), ALLOCATABLE                              :: raw(:, :, :), rot(:, :, :)
      TYPE(gto_basis_set_type), POINTER                  :: basis

      basis => atom%basis
      n = SIZE(offsets)
      nao = basis%nsgf
      ALLOCATE (raw(4, n, nao))
      DO j = 1, n
         ofs = offsets(j)
         raw(1, j, :) = values(ofs + 1:ofs + nao)
         raw(2:4, j, :) = gradients(:, ofs + 1:ofs + nao)
      END DO
      IF (ALLOCATED(adj)) THEN
         ALLOCATE (rot(4, n, nao))
         CALL rotate_solid_harmonic_index(basis, [1, basis%nset], adj, 4*n, nao, raw, rot)
      ELSE
         CALL MOVE_ALLOC(raw, rot)
      END IF
      DO j = 1, n
         IF (PRESENT(ao)) ao(:, (j - 1)*nao + 1:j*nao) = rot(:, j, :)
         IF (.NOT. PRESENT(norms)) CYCLE
         DO l = 1, SIZE(atom%ranges, 2)
            lo = atom%ranges(1, l)
            hi = atom%ranges(2, l)
            norms(l, j) = NORM2([NORM2(rot(1, j, lo:hi)), NORM2(rot(2:4, j, lo:hi))])
         END DO
      END DO
   END SUBROUTINE transform_ao_rows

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
!> \brief Compute the integrals and derivatives once for a symmetry-unique block.
!>        Each OpenMP task handles one block of its orbit, including the contribution of the
!>        exchanged AO pair when both orders map to the unique block by the same rotation.
!> \param ri_rs_kp RI-RS k-point data: basis sets, cell, k mesh, RI-RS grid (ri_rs) and para_env
!> \param space_group space group of the crystal (crystal_space_group)
!> \param inverse Inverse space-group operations.
!> \param unique_block_index Packed index of the symmetry-unique block.
!> \param position_in_rank_group position of the block in its rank group, in [0, 1)
!>        (unique_integral_blocks_of_rank_group)
!> \param integral_context context of the three-centre integrals (μ ν|p) in the reference RI basis
!>        (three_centre_context_create)
!> \param integral_workspace workspace of the calling thread for the three-centre integrals
!> \param derivative_workspace workspace of the calling thread for the derivatives of the
!>        three-centre integrals
!> \param grid AO rows, image pairs and RI columns shared by the derivative blocks
!> \param threshold screening threshold: rows and AO products whose bound of the term lies below it
!>        are skipped
!> \param prefactor factor in front of the sum
!> \param pair_weight_buffer work space of every thread for Σ_l ϕ'_μ(r_l) ϕ'_ν(r_l) B'_lp(T) of a
!>        block
!> \param dE_dR_thread dE/dR_A of every thread of the rank, indexed (direction, atom, thread)
!> \param virial_thread virial of every thread of the rank
! **************************************************************************************************
   SUBROUTINE add_forces_stress_of_orbit(ri_rs_kp, space_group, inverse, unique_block_index, position_in_rank_group, &
                                         integral_context, integral_workspace, derivative_workspace, grid, &
                                         threshold, prefactor, pair_weight_buffer, dE_dR_thread, virial_thread)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(space_group_type), INTENT(IN)                 :: space_group
      INTEGER, INTENT(IN)                                :: inverse(:)
      INTEGER(KIND=int_8), INTENT(IN)                    :: unique_block_index
      REAL(KIND=dp), INTENT(IN)                          :: position_in_rank_group
      TYPE(three_centre_context_type), INTENT(IN)        :: integral_context
      TYPE(three_centre_workspace_type), INTENT(INOUT)   :: integral_workspace, derivative_workspace
      TYPE(derivative_grid_type), INTENT(IN)             :: grid
      REAL(dp), INTENT(IN)                               :: threshold, prefactor
      REAL(KIND=dp), CONTIGUOUS, INTENT(INOUT)           :: pair_weight_buffer(:, 0:)
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR_thread(:, :, 0:), &
                                                            virial_thread(:, :, 0:)

      INTEGER :: block_functions(2), block_sets(2), exchanged_op, first_column, i_operation, &
         i_orbit_block, i_shell, j_shell, kind_c, n_der, n_orbit_blocks, unique(9)
      INTEGER, ALLOCATABLE                               :: der_index(:), maps(:, :), &
                                                            orbit_block(:, :)
      LOGICAL                                            :: screened
      REAL(dp)                                           :: block_max, block_prefactor
      REAL(dp), ALLOCATABLE                              :: deriv(:, :), pair_bound(:), &
                                                            squares(:, :), &
                                                            unique_integrals(:, :, :)

      unique = decode_integral_block(space_group, unique_block_index)
      ! Symmetry preserves the RI kind and the sets assigned to this rank.
      kind_c = ri_rs_kp%ri_rs%particle_set(unique(6))%atomic_kind%kind_number
      CALL reference_ri_sets_of_block(ri_rs_kp%ri_rs%basis_set_RI(kind_c)%gto_basis_set, &
                                      grid%own_sets(:, unique(6)), grid%set_share(:, unique(6)), &
                                      position_in_rank_group, block_sets, block_functions, first_column)
      IF (block_sets(1) > block_sets(2)) RETURN
      ALLOCATE (unique_integrals(grid%atom(unique(1))%basis%nsgf, grid%atom(unique(2))%basis%nsgf, &
                                 block_functions(2) - block_functions(1) + 1))
      ALLOCATE (deriv(6, SIZE(unique_integrals)), der_index(SIZE(unique_integrals)))
      CALL three_centre_integral_derivatives_of_atom_triple(deriv, der_index, n_der, integral_context, &
                                                            derivative_workspace, unique(1), unique(2), unique(6), &
                                                            [0, 0, 0], unique(3:5), unique(7:9), block_sets, &
                                                            unique_integrals, integral_workspace, screened, block_max, squares)
      IF (screened) RETURN
      ! The norm over both AO shells, all RI functions and all seven components is rotation invariant.
      ASSOCIATE (sa => grid%atom(unique(1))%ranges, sb => grid%atom(unique(2))%ranges)
         ALLOCATE (pair_bound(SIZE(sa, 2)*SIZE(sb, 2)))
         DO j_shell = 1, SIZE(sb, 2)
            DO i_shell = 1, SIZE(sa, 2)
               pair_bound(i_shell + (j_shell - 1)*SIZE(sa, 2)) = &
                  SQRT(SUM(squares(sa(1, i_shell):sa(2, i_shell), sb(1, j_shell):sb(2, j_shell))))
            END DO
         END DO
      END ASSOCIATE

      CALL distinct_integral_blocks_of_orbit(space_group, unique_block_index, n_orbit_blocks, orbit_block, inverse, maps)
      DO i_orbit_block = 1, n_orbit_blocks
         ! A negative operation exchanges the AO centres before rotating. Its partner uses the
         ! same rows and B(T) in the same frame, with R and S interchanged. If two different
         ! rotations map the two orders to the unique block, keep both as in the full sum.
         i_operation = maps(1, i_orbit_block)
         IF (i_operation < 0) CYCLE
         exchanged_op = maps(2, i_orbit_block)
         block_prefactor = MERGE(2.0_dp, 1.0_dp, exchanged_op < 0)*prefactor
         !$OMP TASK DEFAULT(NONE) FIRSTPRIVATE(i_orbit_block, i_operation, block_prefactor) &
         !$OMP SHARED(ri_rs_kp, space_group, orbit_block, grid, first_column, block_sets, &
         !$OMP unique_integrals, deriv, der_index, n_der, block_max, pair_bound, threshold, &
         !$OMP pair_weight_buffer, dE_dR_thread, virial_thread)
         CALL add_forces_stress_of_orbit_block(ri_rs_kp, space_group, i_operation, orbit_block(:, i_orbit_block), &
                                               grid, first_column, block_sets, unique_integrals, &
                                               deriv(:, 1:n_der), der_index(1:n_der), block_max, pair_bound, &
                                               threshold, block_prefactor, &
                                               pair_weight_buffer(:, omp_get_thread_num()), &
                                               dE_dR_thread(:, :, omp_get_thread_num()), &
                                               virial_thread(:, :, omp_get_thread_num()))
         !$OMP END TASK
      END DO
      !$OMP TASKWAIT

   END SUBROUTINE add_forces_stress_of_orbit

! **************************************************************************************************
!> \brief Accumulate the gradient and virial of one symmetry-related block.
!>        Screen its grid rows and form the AO pair weights in the frame of the unique block.
!>        Contract the weights with the packed integral derivatives in that frame and rotate
!>        the two resulting Cartesian gradients back to the original frame.
!> \param ri_rs_kp RI-RS k-point data: basis sets, cell, k mesh, RI-RS grid (ri_rs) and para_env
!> \param space_group space group of the crystal (crystal_space_group)
!> \param i_operation space-group operation mapping the block to the unique block
!> \param block the block (a, b, S', c, T')
!> \param grid AO rows, image pairs and RI columns shared by the derivative blocks
!> \param first_column column of the first function of block_sets among the columns of an atom of
!>        this rank
!> \param block_sets first and last reference RI set of this rank for the block
!> \param unique_integrals integrals of the unique block in block_sets, indexed (μ, ν, p)
!> \param deriv packed derivatives on the first and second AO centre in the unique frame
!> \param der_index index of the pair weight for each derivative column
!> \param block_max largest absolute integral or derivative of the unique block
!> \param pair_bound norm of the integrals and their derivatives for each pair of AO shells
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
   SUBROUTINE add_forces_stress_of_orbit_block(ri_rs_kp, space_group, i_operation, block, grid, first_column, &
                                               block_sets, unique_integrals, deriv, der_index, &
                                               block_max, pair_bound, threshold, prefactor, pair_weight, dE_dR, virial)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(space_group_type), INTENT(IN)                 :: space_group
      INTEGER, INTENT(IN)                                :: i_operation, block(9)
      TYPE(derivative_grid_type), INTENT(IN)             :: grid
      INTEGER, INTENT(IN)                                :: first_column, block_sets(2)
      REAL(dp), CONTIGUOUS, INTENT(IN)                   :: unique_integrals(:, :, :)
      INTEGER, CONTIGUOUS, INTENT(IN)                    :: der_index(:)
      REAL(dp), INTENT(IN)                               :: deriv(6, SIZE(der_index)), block_max, &
                                                            pair_bound(:), threshold, prefactor
      REAL(KIND=dp), CONTIGUOUS, INTENT(INOUT)           :: pair_weight(:)
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      INTEGER                                            :: a, b, c, i, i_pair, i_shift_nu, &
                                                            n_selected_rows
      INTEGER, ALLOCATABLE                               :: selected_rows(:, :)
      REAL(KIND=dp)                                      :: rotation(3, 3), term(6), term_a(3), &
                                                            term_b(3)

      c = block(6)
      i_shift_nu = cell_lookup(grid%nu_lookup, grid%nu_lower, block(3:5))
      IF (i_shift_nu == 0) RETURN
      i_pair = ((block(1) - 1)*ri_rs_kp%ri_rs%n_atom + block(2) - 1)*grid%n_shifts_nu + i_shift_nu
      IF (.NOT. ALLOCATED(grid%pairs(i_pair)%pair)) RETURN
      CALL block_rows_within_cutoff(ri_rs_kp, grid%pairs(i_pair)%pair, c, block(7:9), grid, block_max, threshold, &
                                    selected_rows, n_selected_rows)
      IF (n_selected_rows == 0) RETURN

      CALL add_forces_stress_of_block_ao_values(ri_rs_kp, i_operation, grid%pairs(i_pair)%pair, c, block_sets, &
                                                unique_integrals, pair_bound, selected_rows, n_selected_rows, &
                                                grid, grid%col_offset(c) + first_column - 1, threshold, prefactor, &
                                                dE_dR, virial, pair_weight(1:SIZE(unique_integrals)))

      ! der_index maps the retained columns to the dense AO pair weights.
      term(:) = 0.0_dp
      DO i = 1, SIZE(der_index)
         term(:) = term + deriv(:, i)*pair_weight(der_index(i))
      END DO
      term(:) = prefactor*term
      rotation(:, :) = MATMUL(ri_rs_kp%ri_rs%cell%hmat, &
                              MATMUL(REAL(space_group%frac_rot(:, :, i_operation), dp), &
                                     ri_rs_kp%ri_rs%cell%h_inv))
      term_a(:) = MATMUL(term(1:3), rotation)
      term_b(:) = MATMUL(term(4:6), rotation)
      a = block(1)
      b = block(2)
      dE_dR(:, a) = dE_dR(:, a) + term_a
      dE_dR(:, b) = dE_dR(:, b) + term_b
      dE_dR(:, c) = dE_dR(:, c) - term_a - term_b
      CALL add_virial(virial, term_a, &
                      image_position(ri_rs_kp, a, [0, 0, 0]) - image_position(ri_rs_kp, c, block(7:9)))
      CALL add_virial(virial, term_b, image_position(ri_rs_kp, b, block(3:5)) - &
                      image_position(ri_rs_kp, c, block(7:9)))

   END SUBROUTINE add_forces_stress_of_orbit_block

! **************************************************************************************************
!> \brief Gradient and virial of one block (a 0, b S'|c T') from the derivatives of the AO values,
!>        expressed in the reference RI basis. B_lp(T) for the rows l of the block
!>        is contracted with the integrals and the derivatives of the AO values at r_l. The block is
!>        the unique block rotated by the operation i_operation; the AO values ϕ'_μ' = Σ_μ D(μ', μ)
!>        ϕ_μ, the AO gradients (their AO index) and B'_lp'(T) = Σ_p D(p', p) B_lp(T) are taken to
!>        the frame of the unique block. For contracted B(T), apply the RI transformation to
!>        the integrals and their weights instead. The caller contracts the returned weights
!>        Σ_l ϕ'_μ'(r_l) ϕ'_ν'(r_l) B'_lp'(T) with the derivatives in the reference basis.
!> \param ri_rs_kp RI-RS k-point data: basis sets, cell, k mesh, RI-RS grid (ri_rs) and para_env
!> \param i_operation space-group operation mapping the block to the unique block
!> \param pair the pair (a 0, b S') with its segments
!> \param c RI atom of the block
!> \param block_sets first and last reference RI set of this rank for the block
!> \param integrals integrals of the unique block in the reference RI basis, indexed (μ', ν', p')
!> \param pair_bound norm of the integrals and their derivatives for each pair of AO shells
!> \param selected_rows (row l, segment, index of T, position of l in the rows of a and of b) of the
!>        rows of the block kept by block_rows_within_cutoff, ordered by segment
!> \param n_selected_rows number of rows in selected_rows
!> \param grid AO rows, image pairs and RI columns shared by the derivative blocks
!> \param columns_before reference RI columns of this rank before the first reference RI function of
!>        the block
!> \param threshold skip shell pairs whose bound times both AO norms (including gradients)
!>        does not exceed pair_screening_fraction times this threshold
!> \param prefactor factor in front of the sum
!> \param dE_dR dE/dR_A of the executing thread, indexed (Cartesian direction, atom); the terms
!>        are added
!> \param virial virial of the executing thread, -dE/dε (CP2K convention of pv_virial); the terms
!>        are added
!> \param pair_weight Σ_l ϕ'_μ'(r_l) ϕ'_ν'(r_l) B'_lp'(T), indexed (μ' ν', p')
! **************************************************************************************************
   SUBROUTINE add_forces_stress_of_block_ao_values(ri_rs_kp, i_operation, pair, c, block_sets, integrals, &
                                                   pair_bound, selected_rows, n_selected_rows, grid, columns_before, &
                                                   threshold, prefactor, dE_dR, virial, pair_weight)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      INTEGER, INTENT(IN)                                :: i_operation
      TYPE(analytic_pair_type), INTENT(IN)               :: pair
      INTEGER, INTENT(IN)                                :: c, block_sets(2)
      REAL(dp), CONTIGUOUS, INTENT(IN), TARGET           :: integrals(:, :, :)
      REAL(dp), INTENT(IN)                               :: pair_bound(:)
      INTEGER, INTENT(IN)                                :: selected_rows(:, :), n_selected_rows
      TYPE(derivative_grid_type), INTENT(IN), TARGET     :: grid
      INTEGER, INTENT(IN)                                :: columns_before
      REAL(KIND=dp), INTENT(IN)                          :: threshold, prefactor
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)
      REAL(KIND=dp), CONTIGUOUS, INTENT(OUT), TARGET     :: pair_weight(:)

      INTEGER :: a, atom_l, b, chunk_start, first_row, i, i_class, i_keep, idx, j, k, l, ldb, mu, &
         n_ab, n_chunk, n_col, n_keep, n_mu, n_needed, n_new, n_nu, n_products, n_ref, n_rows, &
         n_sh1, n_sh2, n_used, offset, p0, row, segment, value_a, value_b
      INTEGER, ALLOCATABLE :: keep_mu(:), keep_nu(:), last_needed(:), offsets_a(:), offsets_b(:), &
         product_index(:), row_order(:), slot(:), used(:)
      LOGICAL                                            :: project, rotation
      REAL(dp)                                           :: ra(3), rb(3), rl(3), term_1(3), &
                                                            term_2(3), term_a(3), term_b(3)
      REAL(dp), ALLOCATABLE                              :: coeff(:, :), local_norms(:, :), &
                                                            ref_buffer(:, :), trans(:, :)
      REAL(dp), ALLOCATABLE, TARGET                      :: B_buffer(:, :), local_ao(:, :), &
                                                            opt_integrals(:, :), opt_weight(:, :)
      REAL(dp), CONTIGUOUS, POINTER :: ao_a(:, :), ao_b(:, :), B_ref(:, :), B_rotated(:, :), &
         block_columns(:, :), block_integrals(:, :), block_weight(:, :), weight(:, :)
      REAL(KIND=dp), ALLOCATABLE                         :: kept_integrals(:, :), kept_weight(:, :), &
                                                            norms_1(:, :), norms_2(:, :), &
                                                            pair_buffer(:, :)
      TYPE(ao_frame_type), POINTER                       :: frame
      TYPE(gto_basis_set_type), POINTER                  :: basis_c

      a = pair%atom_a
      b = pair%atom_b
      n_mu = grid%atom(a)%basis%nsgf
      n_nu = grid%atom(b)%basis%nsgf
      n_ab = n_mu*n_nu
      n_ref = SIZE(integrals, 3)
      CPASSERT(SIZE(integrals, 1) == n_mu .AND. SIZE(integrals, 2) == n_nu)
      block_columns(1:n_ab, 1:n_ref) => integrals
      weight(1:n_ab, 1:n_ref) => pair_weight
      basis_c => ri_rs_kp%ri_rs%basis_set_RI(ri_rs_kp%ri_rs%particle_set(c)%atomic_kind%kind_number)%gto_basis_set
      frame => grid%frame(i_operation)
      rotation = ALLOCATED(frame%adj)
      n_sh1 = SIZE(grid%atom(a)%ranges, 2)
      n_sh2 = SIZE(grid%atom(b)%ranges, 2)
      ! In the unique frame B' = B_opt C with C = U^T D. Factor C out of the row batches.
      ! I B'^T = (I C^T) B_opt^T and the adjoint weight of I is W_opt C.
      ! Use the reference integrals for the bounds and the selection of AO products.
      project = ALLOCATED(grid%U_atom)
      IF (project) THEN
         offset = ri_rs_kp%i_RI_start_from_atom(c) - 1
         n_col = ri_rs_kp%i_RI_end_from_atom(c) - offset
         p0 = basis_c%first_sgf(1, block_sets(1))
         ALLOCATE (trans(n_col, n_ref), opt_integrals(n_ab, n_col), opt_weight(n_ab, n_col))
         trans(:, :) = TRANSPOSE(grid%U_atom(p0:p0 + n_ref - 1, 1:n_col, c))
         IF (rotation) THEN
            ALLOCATE (coeff(n_col, n_ref))
            CALL rotate_solid_harmonic_index(basis_c, block_sets, frame%adj, n_col, n_ref, trans, coeff)
         ELSE
            CALL MOVE_ALLOC(trans, coeff)
         END IF
         ALLOCATE (slot(n_ab), used(n_ab), ref_buffer(n_ab, n_ref))
         slot(:) = 0
         n_used = 0
         block_integrals => opt_integrals
         block_weight => opt_weight
      ELSE
         n_col = n_ref
         offset = columns_before
         block_integrals => block_columns
         block_weight => weight
      END IF
      block_weight(:, :) = 0.0_dp
      n_chunk = MIN(max_rows_per_chunk, n_selected_rows)
      ALLOCATE (kept_integrals(n_ab, n_col), kept_weight(n_ab, n_col), &
                B_buffer(n_chunk*n_col, 2), product_index(n_ab), pair_buffer(n_ab, n_chunk))
      IF (ALLOCATED(frame%ao)) THEN
         ao_a => frame%ao
         ao_b => frame%ao
      ELSE
         ! Reuse one chunk of AO storage for both atoms across all image segments.
         ALLOCATE (local_ao(4, (n_mu + n_nu)*n_chunk))
         ao_a => local_ao(:, 1:n_mu*n_chunk)
         ao_b => local_ao(:, n_mu*n_chunk + 1:)
         IF (.NOT. ALLOCATED(frame%norms)) ALLOCATE (local_norms(MAX(n_sh1, n_sh2), n_chunk))
      END IF

      ! All image segments of this block share the integrals and the rotation. Screen and
      ! contract their rows together, keeping the image offsets and B(T) specific to each row.
      ra(:) = image_position(ri_rs_kp, a, [0, 0, 0])
      rb(:) = image_position(ri_rs_kp, b, [0, 0, 0])
      DO chunk_start = 1, n_selected_rows, max_rows_per_chunk
         n_chunk = MIN(max_rows_per_chunk, n_selected_rows - chunk_start + 1)
         ALLOCATE (norms_1(n_chunk, n_sh1), norms_2(n_chunk, n_sh2), offsets_a(n_chunk), offsets_b(n_chunk))
         DO k = 1, n_chunk
            row = chunk_start + k - 1
            segment = selected_rows(2, row)
            i = pair%seg_image(1, segment)
            j = pair%seg_image(2, segment)
            offsets_a(k) = grid%value_start(a, i) + (selected_rows(4, row) - 1)*n_mu
            offsets_b(k) = grid%value_start(b, j) + (selected_rows(5, row) - 1)*n_nu
            IF (ALLOCATED(frame%norms)) THEN
               norms_1(k, :) = frame%norms(1:n_sh1, grid%row_start(a, i) + selected_rows(4, row) - 1)
               norms_2(k, :) = frame%norms(1:n_sh2, grid%row_start(b, j) + selected_rows(5, row) - 1)
            END IF
         END DO
         IF (ALLOCATED(local_ao)) THEN
            ! An unallocated local_norms omits the optional output when norms are cached.
            CALL transform_ao_rows(grid%atom(a), frame%adj, grid%values, grid%gradients, offsets_a, ao_a, local_norms)
            IF (ALLOCATED(local_norms)) norms_1(:, :) = TRANSPOSE(local_norms(1:n_sh1, 1:n_chunk))
            CALL transform_ao_rows(grid%atom(b), frame%adj, grid%values, grid%gradients, offsets_b, ao_b, local_norms)
            IF (ALLOCATED(local_norms)) norms_2(:, :) = TRANSPOSE(local_norms(1:n_sh2, 1:n_chunk))
            DO k = 1, n_chunk
               offsets_a(k) = (k - 1)*n_mu
               offsets_b(k) = (k - 1)*n_nu
            END DO
         END IF
         ! Pairs of l blocks needed at each row: |ϕ'_s1| |ϕ'_s2| times the bound of
         ! the integrals and their derivatives above pair_screening_fraction times the threshold,
         ! with the norms over the AO values and AO gradients of an l block at the row. Products
         ! ordered by pairs of l blocks, the pairs needed at most rows first; each row contracts
         ! the products 1 ... last_needed(row)
         CALL order_ao_products_by_rows_needing_them(norms_1, norms_2, grid%atom(a)%ranges, grid%atom(b)%ranges, &
                                                     pair_bound, pair_screening_fraction*threshold, n_keep, &
                                                     keep_mu, keep_nu, last_needed, row_order, n_needed)
         product_index(1:n_keep) = keep_mu(1:n_keep) + (keep_nu(1:n_keep) - 1)*n_mu
         ! Project each product only once. Its slot in the adjoint is the same across chunks.
         IF (project) THEN
            n_new = 0
            DO i_keep = 1, n_keep
               idx = product_index(i_keep)
               IF (slot(idx) == 0) THEN
                  n_new = n_new + 1
                  used(n_used + n_new) = idx
                  slot(idx) = n_used + n_new
               END IF
               product_index(i_keep) = slot(idx)
            END DO
            IF (n_new > 0) THEN
               DO k = 1, n_ref
                  ref_buffer(1:n_new, k) = block_columns(used(n_used + 1:n_used + n_new), k)
               END DO
               CALL dgemm('N', 'T', n_new, n_col, n_ref, 1.0_dp, ref_buffer, n_ab, &
                          coeff, n_col, 0.0_dp, opt_integrals(n_used + 1, 1), n_ab)
               n_used = n_used + n_new
            END IF
         END IF
         DO k = 1, n_col
            kept_integrals(1:n_keep, k) = block_integrals(product_index(1:n_keep), k)
         END DO
         first_row = 1
         DO WHILE (first_row <= n_needed)
            ! Rows sorted by last_needed: a batch takes rows down to 3/4 of the products of its
            ! first row
            n_products = last_needed(row_order(first_row))
            n_rows = 1
            DO WHILE (first_row + n_rows <= n_needed)
               IF (4*last_needed(row_order(first_row + n_rows)) < 3*n_products .AND. &
                   n_rows >= min_rows_per_batch) EXIT
               n_rows = n_rows + 1
            END DO
            ! Read contracted RI columns contiguously. In the reference basis the rotation
            ! operates on all rows of each column at once.
            IF (project) THEN
               B_ref(1:n_col, 1:n_rows) => B_buffer(:, 1)
            ELSE
               B_ref(1:n_rows, 1:n_col) => B_buffer(:, 1)
            END IF
            B_rotated(1:n_rows, 1:n_col) => B_buffer(:, 2)
            DO k = 1, n_rows
               row = chunk_start - 1 + row_order(first_row + k - 1)
               ! B(T) = s(T) B(class) + B(constant), cells_with_equal_phases
               i_class = grid%phase_class(selected_rows(3, row))
               ASSOCIATE (cols => grid%B_lattice(offset + 1:offset + n_col, :, selected_rows(1, row)))
                  IF (project) THEN
                     B_ref(:, k) = SIGN(1.0_dp, REAL(i_class, dp))*cols(:, ABS(i_class)) + cols(:, SIZE(cols, 2))
                  ELSE
                     B_ref(k, :) = SIGN(1.0_dp, REAL(i_class, dp))*cols(:, ABS(i_class)) + cols(:, SIZE(cols, 2))
                  END IF
               END ASSOCIATE
            END DO
            ! For reference columns B'_lp'(T) = Σ_p D(p', p) B_lp(T)
            IF (rotation .AND. .NOT. project) THEN
               CALL rotate_solid_harmonic_index(basis_c, block_sets, frame%adj, n_rows, &
                                                n_col, B_ref, B_rotated)
            ELSE
               B_rotated => B_ref
            END IF
            ! Σ_p' (μ' ν'|p') B'_lp'(T) for every row, contracted with the derivatives of ϕ'_μ'(r_l)
            ! ϕ'_ν'(r_l)
            ldb = MERGE(n_col, n_rows, project)
            CALL dgemm('N', MERGE('N', 'T', project), n_products, n_rows, n_col, 1.0_dp, kept_integrals, n_ab, &
                       B_rotated, ldb, 0.0_dp, pair_buffer, n_ab)
            ! Replace each contraction by the AO product as soon as both gradients have used it.
            DO k = 1, n_rows
               row = row_order(first_row + k - 1)
               value_a = offsets_a(row)
               value_b = offsets_b(row)
               l = selected_rows(1, chunk_start - 1 + row)
               segment = selected_rows(2, chunk_start - 1 + row)
               term_1(:) = 0.0_dp
               term_2(:) = 0.0_dp
               DO i_keep = 1, n_products
                  i = value_a + keep_mu(i_keep)
                  j = value_b + keep_nu(i_keep)
                  term_1(:) = term_1 + ao_a(2:4, i)*(pair_buffer(i_keep, k)*ao_b(1, j))
                  term_2(:) = term_2 + ao_b(2:4, j)*(pair_buffer(i_keep, k)*ao_a(1, i))
                  pair_buffer(i_keep, k) = ao_a(1, i)*ao_b(1, j)
               END DO
               term_a(:) = prefactor*term_1
               term_b(:) = prefactor*term_2
               atom_l = ri_rs_kp%ri_rs%grid_point_atom(l)
               dE_dR(:, atom_l) = dE_dR(:, atom_l) + term_a + term_b
               dE_dR(:, a) = dE_dR(:, a) - term_a
               dE_dR(:, b) = dE_dR(:, b) - term_b
               rl(:) = grid_atom_position(ri_rs_kp, l)
               CALL add_virial(virial, term_a, rl - (ra + grid%translation(:, pair%seg_image(1, segment))))
               CALL add_virial(virial, term_b, rl - (rb + grid%translation(:, pair%seg_image(2, segment))))
            END DO
            ! Σ_l ϕ'_μ'(r_l) ϕ'_ν'(r_l) B'_lp'(T), contracted with the derivatives of the integrals
            ! The first batch covers all kept products; subsequent batches add to a prefix.
            CALL dgemm('N', MERGE('T', 'N', project), n_products, n_col, n_rows, 1.0_dp, pair_buffer, n_ab, B_rotated, &
                       ldb, MERGE(0.0_dp, 1.0_dp, first_row == 1), kept_weight, n_ab)
            first_row = first_row + n_rows
         END DO
         DO k = 1, n_col
            DO i_keep = 1, n_keep
               mu = product_index(i_keep)
               block_weight(mu, k) = block_weight(mu, k) + kept_weight(i_keep, k)
            END DO
         END DO
         DEALLOCATE (norms_1, norms_2, last_needed, row_order, offsets_a, offsets_b)
      END DO
      ! Back-transform once per block before contracting with the integral derivatives.
      IF (project) THEN
         weight(:, :) = 0.0_dp
         CALL dgemm('N', 'N', n_used, n_ref, n_col, 1.0_dp, opt_weight, n_ab, &
                    coeff, n_col, 0.0_dp, ref_buffer, n_ab)
         DO k = 1, n_ref
            weight(used(1:n_used), k) = ref_buffer(1:n_used, k)
         END DO
      END IF

   END SUBROUTINE add_forces_stress_of_block_ao_values

! **************************************************************************************************
!> \brief Grid rows of a block (a 0, b S'|c T') that enter d_lP(T): for every segment (image cells
!>        i, j of a and b), the shared rows l of a and b within the d_lP cutoff of P_c in cell T =
!>        R_i + T', with T a cell of d(T).
!> \param ri_rs_kp RI-RS k-point data: basis sets, cell, k mesh, RI-RS grid (ri_rs) and para_env
!> \param pair the pair (a 0, b S') with its segments
!> \param c RI atom of the block
!> \param cell_T cell T' of the RI centre relative to the cell of a
!> \param grid image rows, cell lookup tables and RI cutoffs
!> \param block_max largest absolute integral or derivative of the unique block
!> \param threshold skip rows with a product bound at or below this value
!> \param selected_rows (row l, segment, index of T, position of l in the rows of a and of b) of
!>        every selected row
!> \param n_selected_rows number of selected rows
! **************************************************************************************************
   SUBROUTINE block_rows_within_cutoff(ri_rs_kp, pair, c, cell_T, grid, block_max, threshold, &
                                       selected_rows, n_selected_rows)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(analytic_pair_type), INTENT(IN)               :: pair
      INTEGER, INTENT(IN)                                :: c, cell_T(3)
      TYPE(derivative_grid_type), INTENT(IN)             :: grid
      REAL(dp), INTENT(IN)                               :: block_max, threshold
      INTEGER, ALLOCATABLE, INTENT(INOUT)                :: selected_rows(:, :)
      INTEGER, INTENT(OUT)                               :: n_selected_rows

      INTEGER                                            :: i, i_row, i_segment, i_T, j, l, n_rows
      INTEGER, ALLOCATABLE                               :: grown(:, :), position_a(:), position_b(:)
      LOGICAL                                            :: inside
      REAL(KIND=dp)                                      :: center(3), center_i(3), distance

      n_selected_rows = 0
      center(:) = image_position(ri_rs_kp, c, cell_T)
      DO i_segment = 1, pair%n_seg
         ! Allow for roundoff in the different association of the three factors.
         IF (block_max*pair%seg_amax(i_segment) <= 0.5_dp*threshold) CYCLE
         distance = NORM2(center - pair%seg_center(:, i_segment))
         IF (distance - pair%seg_radius(i_segment) > grid%cutoffs(c)) CYCLE
         ! all rows of the segment lie within the cutoff sphere
         inside = distance + pair%seg_radius(i_segment) <= grid%cutoffs(c)
         i = pair%seg_image(1, i_segment)
         j = pair%seg_image(2, i_segment)
         i_T = cell_lookup(grid%d_lookup, grid%d_lower, grid%cells_active(:, i) + cell_T)
         IF (i_T == 0) CYCLE
         n_rows = next_row_start(grid%row_start, pair%atom_a, i) - grid%row_start(pair%atom_a, i)
         IF (ALLOCATED(position_a)) THEN
            IF (SIZE(position_a) < n_rows) DEALLOCATE (position_a, position_b)
         END IF
         IF (.NOT. ALLOCATED(position_a)) ALLOCATE (position_a(n_rows), position_b(n_rows))
         CALL intersect_sorted(grid%rows_of(grid%row_start(pair%atom_a, i): &
                                            next_row_start(grid%row_start, pair%atom_a, i) - 1), &
                               grid%rows_of(grid%row_start(pair%atom_b, j): &
                                            next_row_start(grid%row_start, pair%atom_b, j) - 1), &
                               position_a, position_b, n_rows)
         IF (.NOT. ALLOCATED(selected_rows)) ALLOCATE (selected_rows(5, MAX(1024, n_rows)))
         IF (n_selected_rows + n_rows > SIZE(selected_rows, 2)) THEN
            ALLOCATE (grown(5, 2*(n_selected_rows + n_rows)))
            grown(:, 1:n_selected_rows) = selected_rows(:, 1:n_selected_rows)
            CALL MOVE_ALLOC(grown, selected_rows)
         END IF
         center_i(:) = center + grid%translation(:, i)
         DO i_row = 1, n_rows
            IF (block_max*grid%row_max(grid%row_start(pair%atom_a, i) + position_a(i_row) - 1)* &
                grid%row_max(grid%row_start(pair%atom_b, j) + position_b(i_row) - 1) <= threshold) CYCLE
            l = grid%rows_of(grid%row_start(pair%atom_a, i) + position_a(i_row) - 1)
            IF (.NOT. inside) THEN
               IF (SUM((ri_rs_kp%ri_rs%grid_points(:, l) - center_i)**2) > grid%cutoffs(c)**2) CYCLE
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
!> \brief Form N_k B(T) from B(q) in chunks of grid rows, once per rank group.
!>        With AUTO_RI and a single rank per group keep B(T) in the contracted basis.
!>        Otherwise send the reference columns of each rank, B_lp(q) = Σ_P B_lP(q) U_pP.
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
!> \param n_owned_of_rank number of weighted q points owned by each rank
!> \param rows_per_chunk grid rows exchanged at once
!> \param B_lattice N_k B(T) on this rank, indexed (RI column, class, l)
!> \param U_atom RI contraction coefficients, returned only for contracted B(T)
! **************************************************************************************************
   SUBROUTINE B_lattice_of_own_ri_columns(ri_rs_kp, B_lP_q, owned_q, weighted_q, class_phases, &
                                          n_ranks_per_rank_group, rank_in_rank_group, kind_flops, &
                                          n_owned_of_rank, rows_per_chunk, B_lattice, U_atom)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      COMPLEX(KIND=dp), INTENT(IN)                       :: B_lP_q(:, :, :)
      INTEGER, INTENT(IN)                                :: owned_q(:), weighted_q(:)
      REAL(KIND=dp), INTENT(IN)                          :: class_phases(:, :)
      INTEGER, INTENT(IN)                                :: n_ranks_per_rank_group, &
                                                            rank_in_rank_group
      REAL(KIND=dp), INTENT(IN)                          :: kind_flops(:)
      INTEGER, INTENT(IN)                                :: n_owned_of_rank(:), rows_per_chunk
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: B_lattice(:, :, :), U_atom(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'B_lattice_of_own_ri_columns'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: B_ref(:, :)
      INTEGER :: c, first_l, first_P, handle, i_col, i_owned_q, i_position, i_q, i_rank, i_recv, &
         i_send, im_row, l, last_l, last_P, n_class, n_cols, n_grid, n_owned, n_phase, n_rows, &
         num_pe, offset
      INTEGER, ALLOCATABLE :: col_offset(:, :), col_offset_of_position(:), functions(:, :, :), &
         functions_of_position(:, :), m_displs(:), m_of_rank(:), owned_m(:), position_offset(:), &
         recv_counts(:), recv_displs(:), send_counts(:), send_displs(:), sets(:, :)
      LOGICAL                                            :: project
      REAL(KIND=dp), ALLOCATABLE                         :: buffer(:, :, :), recv_buffer(:), &
                                                            send_buffer(:), set_share(:, :)

      CALL timeset(routineN, handle)

      CALL contracted_ri_coefficients(ri_rs_kp, U_atom)
      project = ri_rs_kp%auto_ri%enabled .AND. n_ranks_per_rank_group == 1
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
         IF (project) THEN
            col_offset(1:ri_rs_kp%ri_rs%n_atom, i_position) = ri_rs_kp%i_RI_start_from_atom - 1
            col_offset(ri_rs_kp%ri_rs%n_atom + 1, i_position) = ri_rs_kp%n_RI
         ELSE
            col_offset(:, i_position) = col_offset_of_position
         END IF
         position_offset(i_position + 1) = position_offset(i_position) + &
                                           col_offset(ri_rs_kp%ri_rs%n_atom + 1, i_position)
      END DO
      n_cols = col_offset(ri_rs_kp%ri_rs%n_atom + 1, rank_in_rank_group)

      ! Positions m in weighted_q of the q points of every rank
      n_owned = SIZE(owned_q)
      ALLOCATE (owned_m(n_owned), m_displs(num_pe), m_of_rank(SIZE(weighted_q)))
      DO i_q = 1, n_owned
         owned_m(i_q) = FINDLOC(weighted_q, owned_q(i_q), DIM=1)
      END DO
      CPASSERT(ALL(owned_m > 0))
      m_displs(1) = 0
      DO i_rank = 2, num_pe
         m_displs(i_rank) = m_displs(i_rank - 1) + n_owned_of_rank(i_rank - 1)
      END DO
      CALL ri_rs_kp%ri_rs%para_env%allgatherv(owned_m, m_of_rank, n_owned_of_rank, &
                                              m_displs)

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
                  first_P = ri_rs_kp%i_RI_start_from_atom(c)
                  last_P = ri_rs_kp%i_RI_end_from_atom(c)
                  IF (project) THEN
                     ALLOCATE (B_ref, SOURCE=B_lP_q(first_l:last_l, first_P:last_P, i_owned_q))
                  ELSE
                     IF (functions(1, c, i_position) > functions(2, c, i_position)) CYCLE
                     ALLOCATE (B_ref, SOURCE=MATMUL(B_lP_q(first_l:last_l, first_P:last_P, &
                                                           i_owned_q), &
                                                    TRANSPOSE(U_atom(functions(1, c, i_position): &
                                                                     functions(2, c, i_position), &
                                                                     1:last_P - first_P + 1, c))))
                  END IF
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

      IF (.NOT. project) DEALLOCATE (U_atom)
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
!> \brief Estimated grid rows of all blocks of the orbit of a symmetry-unique block within the
!>        cutoff of their RI centre, the rows over which add_forces_stress_of_orbit contracts at
!>        most: the shared rows of every segment, all of them for a segment sphere inside the cutoff
!>        sphere, otherwise the volume fraction of the segment sphere inside the cutoff sphere (lens
!>        of two spheres).
!> \param ri_rs_kp RI-RS k-point data: basis sets, cell, k mesh, RI-RS grid (ri_rs) and para_env
!> \param space_group space group of the crystal (crystal_space_group)
!> \param unique_block_index packed index of the symmetry-unique block
!> \param grid image pairs, cell lookup tables and RI cutoffs
!> \return estimated number of grid rows
! **************************************************************************************************
   FUNCTION estimated_rows_of_orbit(ri_rs_kp, space_group, unique_block_index, grid) RESULT(n_rows)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(space_group_type), INTENT(IN)                 :: space_group
      INTEGER(KIND=int_8), INTENT(IN)                    :: unique_block_index
      TYPE(derivative_grid_type), INTENT(IN)             :: grid
      INTEGER(KIND=int_8)                                :: n_rows

      INTEGER                                            :: c, i_orbit_block, i_pair, i_segment, &
                                                            i_shift_nu, n_orbit_blocks
      INTEGER, ALLOCATABLE                               :: orbit_block(:, :)
      REAL(KIND=dp)                                      :: center(3), distance, fraction, r, rc, &
                                                            rows

      rows = 0.0_dp
      CALL distinct_integral_blocks_of_orbit(space_group, unique_block_index, n_orbit_blocks, orbit_block)
      DO i_orbit_block = 1, n_orbit_blocks
         i_shift_nu = cell_lookup(grid%nu_lookup, grid%nu_lower, orbit_block(3:5, i_orbit_block))
         IF (i_shift_nu == 0) CYCLE
         i_pair = ((orbit_block(1, i_orbit_block) - 1)*ri_rs_kp%ri_rs%n_atom + &
                   orbit_block(2, i_orbit_block) - 1)*grid%n_shifts_nu + i_shift_nu
         IF (.NOT. ALLOCATED(grid%pairs(i_pair)%pair)) CYCLE
         c = orbit_block(6, i_orbit_block)
         rc = grid%cutoffs(c)
         center(:) = image_position(ri_rs_kp, c, orbit_block(7:9, i_orbit_block))
         ASSOCIATE (pair => grid%pairs(i_pair)%pair)
            DO i_segment = 1, pair%n_seg
               distance = NORM2(center - pair%seg_center(:, i_segment))
               r = pair%seg_radius(i_segment)
               IF (distance - r > rc) CYCLE
               IF (cell_lookup(grid%d_lookup, grid%d_lower, grid%cells_active(:, pair%seg_image(1, i_segment)) + &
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
!> \brief Tabulate the inner part of the RI potentials once per rank. At mesh point m the
!>        potential of image T equals the home-cell potential at m - subdivisions*T.
!>        The table is read-only during the cube loop, including across OpenMP workers.
!> \param ri_rs_kp RI-RS cell, auxiliary basis sets and column ranges by atom
!> \param settings quadrature mesh and integration box
!> \param aux_potentials radial interpolation data for each atom's contracted RI potentials
!> \param kind_of_atom atomic kind indexing the auxiliary basis set for each atom
!> \param n_cells_d number of lattice images in the derivative
!> \param n_ranks_in_rank_group ranks sharing the integration box for this group of rows
!> \param budget bytes available after the mandatory workspaces
!> \param edge side of the table in mesh points, zero for direct evaluation
!> \param table values on the mesh centred at the quadrature origin, by RI column
! **************************************************************************************************
   SUBROUTINE tabulate_image_potentials(ri_rs_kp, settings, aux_potentials, kind_of_atom, n_cells_d, &
                                        n_ranks_in_rank_group, budget, edge, table)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(d_lP_quadrature_grid_type), INTENT(IN)        :: settings
      TYPE(radial_interpolation_type), INTENT(IN)        :: aux_potentials(:)
      INTEGER, INTENT(IN)                                :: kind_of_atom(:), n_cells_d, &
                                                            n_ranks_in_rank_group
      REAL(dp), INTENT(IN)                               :: budget
      INTEGER, INTENT(OUT)                               :: edge
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: table(:, :)

      INTEGER                                            :: c, first, first_p, i, last_p, m, &
                                                            max_images, mesh(3), n, stat
      INTEGER(KIND=int_8)                                :: fills_per_point
      REAL(dp)                                           :: center(3), points(3, points_per_cube)
      REAL(dp), ALLOCATABLE                              :: values(:, :)

      ! Require room for at least one period. Large cells have few translated copies.
      edge = MIN(MINVAL(settings%counts), INT((budget/(real_bytes*REAL(ri_rs_kp%n_RI, dp)))**(1.0_dp/3.0_dp)))
      IF (edge < MAXVAL(settings%subdivisions)) THEN
         edge = 0
         RETURN
      END IF
      ! Each rank fills a whole table, but the group visits each box point only once.
      ! Divide the fill count by the box dimensions to avoid overflowing the upper bound
      ! on hits. Rounding down is exact for comparison with an integer number of images.
      max_images = MIN(n_cells_d, PRODUCT(1 + (edge - 1)/settings%subdivisions, &
                                          MASK=ri_rs_kp%ri_rs%cell%perd == 1))
      fills_per_point = INT(n_ranks_in_rank_group, int_8)*INT(edge, int_8)**3
      DO i = 1, 3
         fills_per_point = fills_per_point/INT(settings%counts(i), int_8)
      END DO
      IF (fills_per_point >= INT(max_images, int_8)) THEN
         edge = 0
         RETURN
      END IF
      ALLOCATE (table(edge**3, ri_rs_kp%n_RI), STAT=stat)
      IF (stat /= 0) THEN
         edge = 0
         RETURN
      END IF

      !$OMP PARALLEL DEFAULT(NONE) SHARED(ri_rs_kp, settings, aux_potentials, kind_of_atom, edge, table) &
      !$OMP PRIVATE(c, first, first_p, i, last_p, m, mesh, n, center, points, values)
      ALLOCATE (values(points_per_cube, MAXVAL(ri_rs_kp%i_RI_end_from_atom - ri_rs_kp%i_RI_start_from_atom + 1)))
      !$OMP DO COLLAPSE(2)
      DO c = 1, SIZE(kind_of_atom)
         DO first = 1, edge**3, points_per_cube
            first_p = ri_rs_kp%i_RI_start_from_atom(c)
            last_p = ri_rs_kp%i_RI_end_from_atom(c)
            center = image_position(ri_rs_kp, c, [0, 0, 0])
            n = MIN(points_per_cube, edge**3 - first + 1)
            DO i = 1, n
               m = first + i - 2
               mesh = [MOD(m, edge), MOD(m/edge, edge), m/edge**2] - edge/2
               points(:, i) = settings%origin + MATMUL(settings%step, REAL(mesh, dp))
            END DO
            CALL contract_selected_ri_potentials(values(:, :last_p - first_p + 1), points(:, :n), &
                                                 ri_rs_kp%ri_rs%basis_set_RI(kind_of_atom(c))%gto_basis_set, &
                                                 center, aux_potentials(c))
            table(first:first + n - 1, first_p:last_p) = values(1:n, :last_p - first_p + 1)
         END DO
      END DO
      !$OMP END DO
      DEALLOCATE (values)
      !$OMP END PARALLEL
   END SUBROUTINE tabulate_image_potentials

! **************************************************************************************************
!> \brief Adds prefactor Σ_T Σ_lP N_k B_lP(T) d(d_lP(T)) for d_lP(T) from the quadrature d_lP(T) =
!>        h³
!>        Σ_g f_l(r_g)² v_PT(r_g) with f_l(r) = Σ_μR ϕ_μ^R(r_l) ϕ_μ^R(r). With the potential U_l(r)
!>        = Σ_PT N_k B_lP(T) v_PT(r) of row l and K_l(r_g) = 2 h³ prefactor f_l(r_g) U_l(r_g), the
!>        terms of the AO centres and of the grid points are Σ_lg K_l(r_g) ∂f_l(r_g)/∂R. The
!>        gradient ∇f_l(r_g) = Σ_μR ϕ_μ^R(r_l) ∇ϕ_μ^R(r_g) gives the RI-centre term by translation
!>        invariance: Σ_lg 2 h³ prefactor f_l(r_g) ∇f_l(r_g) N_k B_lP(T) v_PT(r_g) per column P,T.
!>        Contract over g first, then weight the result by B and the position of the image for
!>        the virial. This avoids keeping a potential and a K per atom. Each rank group owns rows l,
!>        each rank owns cubes, and each thread retains the AO values and gradients of one cube.
!> \param ri_rs_kp RI-RS k-point data: basis sets, cell, k mesh, RI-RS grid (ri_rs) and para_env
!> \param active_cells image cells R with nonzero AO values on the grid
!> \param cells_d cells T of d(T)
!> \param B_lP_q B(q) of the q points owned in para_env, MOD(q,P), released after forming B(T)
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
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(INOUT)       :: B_lP_q(:, :, :)
      INTEGER, INTENT(IN)                                :: owned_q(:), weighted_q(:), &
                                                            index_of_minus_q(:)
      REAL(KIND=dp), INTENT(IN)                          :: prefactor
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'forces_stress_from_d_lP_quadrature'

      INTEGER :: a, c, chunk_first, chunk_last, cube, cube_first(3), cube_size(3), first_k, &
         first_l, first_value, handle, i, i_dir, i_image, i_q, i_rank_group, i_T, j, j_rank_group, &
         k, l, last_l, m, max_ao_per_atom, max_ri_per_atom, mesh_index(3), n_active_cells, n_ao, &
         n_cells_d, n_cols, n_cube_ao, n_cubes(3), n_images, n_own, n_P, n_points, n_rank_groups, &
         n_ranks_in_rank_group, n_rows, n_selected, next_progress, offset, panel_width, &
         rank_in_rank_group, rows_per_chunk, selected_points(points_per_cube), table_edge, &
         table_first(3), table_index(points_per_cube), table_offset, thread, value_offset
      INTEGER(KIND=int_8)                                :: n_done, n_done_now, n_own_cubes
      INTEGER, ALLOCATABLE :: cell_entry(:), cell_row(:), cell_start(:, :), col_offset(:), &
         entry_cell(:), entry_start(:, :), image_atom(:), image_cell(:), image_first_k(:), &
         image_n_rows(:), kind_of_atom(:), lattice_value_start(:), n_per_cell(:, :), &
         row_start(:, :), rows_of(:), selected_rows(:), value_start(:, :)
      LOGICAL                                            :: first_panel, single_image, use_table
      REAL(dp), ALLOCATABLE                              :: potential_table(:, :)
      REAL(KIND=dp) :: ao_GB, available_GB, budget_GB, center(3), chunk_GB, cube_center(3), &
         cube_radius, decay, distance, field_max, grad_term(3), lattice_GB, &
         points(3, points_per_cube), points_selected(3, points_per_cube), start_time, term(3), &
         thread_GB, threshold
      REAL(KIND=dp), ALLOCATABLE :: ao_cube(:, :), ao_gradients(:, :), ao_radius(:), ao_values(:), &
         B_lattice(:), buffer(:, :, :), cell_phases(:, :), cutoffs(:), dE_dR_thread(:, :, :), &
         envelopes(:, :), f(:, :), image_center(:, :), K_rows(:, :), potential(:, :), &
         product_rows(:, :), row_field_max(:), virial_thread(:, :, :), X(:, :)
      REAL(KIND=dp), ALLOCATABLE, TARGET                 :: grad_f(:, :), grad_g(:), U(:, :), &
                                                            val_g(:)
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: values_at_points
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: gradients_at_points
      TYPE(cell_type), POINTER                           :: cell
      TYPE(d_lP_quadrature_grid_type)                    :: settings
      TYPE(local_gemm_pool_type)                         :: pool
      TYPE(potential_panel_type), TARGET                 :: panel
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

      ! B(T) and AO values coexist first with the reduction buffers, then with the thread arrays.
      ! The AO values and gradients of all rows (32 bytes per value) are counted on the
      ! rows of every rank. Each worker holds f, its gradient and U, and a panel of RI columns.
      ! Include the staging copies of U, the gradient and the panel in the estimate.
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
      max_ri_per_atom = MAXVAL(ri_rs_kp%i_RI_end_from_atom - ri_rs_kp%i_RI_start_from_atom + 1)
      panel_width = MAX(max_ri_per_atom, points_per_cube)
      thread_GB = 8.0_dp*omp_get_max_threads()*(REAL(ri_rs_kp%ri_rs%n_grid_points, dp)* &
                                              (9*points_per_cube + 8*panel_width) + 2.0_dp*points_per_cube*panel_width)/bytes_per_GB
      CALL mp_mem_avail_per_rank_GB(ri_rs_kp%ri_rs%para_env, available_GB)
      rows_per_chunk = d_lP_chunk_rows(ri_rs_kp%ri_rs%n_grid_points, complex_bytes*SIZE(weighted_q)*ri_rs_kp%n_RI)
      chunk_GB = complex_bytes*SIZE(weighted_q)*ri_rs_kp%n_RI*rows_per_chunk/bytes_per_GB
      budget_GB = MAX(B_lattice_share*available_GB, message_chunk_GB)
      n_rank_groups = MIN(ri_rs_kp%ri_rs%para_env%num_pe, &
                          MAX(1, CEILING((lattice_GB + ao_GB)/MAX(budget_GB - 2.0_dp*chunk_GB, message_chunk_GB)), &
                              CEILING((lattice_GB + ao_GB + thread_GB)/budget_GB)))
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
      rows_per_chunk = MIN(rows_per_chunk, (ri_rs_kp%ri_rs%n_grid_points + n_rank_groups - 1)/n_rank_groups)
      ALLOCATE (buffer(2*SIZE(weighted_q), ri_rs_kp%n_RI, rows_per_chunk))
      DO j_rank_group = 0, n_rank_groups - 1
         CALL rows_of_rank(ri_rs_kp%ri_rs%n_grid_points, j_rank_group, n_rank_groups, i, j)
         DO chunk_first = i, j, rows_per_chunk
            chunk_last = MIN(chunk_first + rows_per_chunk - 1, j)
            n_rows = chunk_last - chunk_first + 1
            buffer(:, :, :n_rows) = 0.0_dp
            DO i_q = 1, SIZE(owned_q)
               m = FINDLOC(weighted_q, owned_q(i_q), DIM=1)
               IF (m == 0) CYCLE
               DO l = chunk_first, chunk_last
                  buffer(2*m - 1, :, l - chunk_first + 1) = REAL(B_lP_q(l, :, i_q), dp)
                  buffer(2*m, :, l - chunk_first + 1) = AIMAG(B_lP_q(l, :, i_q))
               END DO
            END DO
            CALL ri_rs_kp%ri_rs%para_env%sum(buffer(:, :, :n_rows))
            IF (j_rank_group == i_rank_group) THEN
               CALL B_lattice_rows(ri_rs_kp, buffer(:, :, :n_rows), cell_phases, col_offset, entry_start, &
                                   entry_cell, first_l, chunk_first, chunk_last, &
                                   lattice_value_start, B_lattice)
            END IF
         END DO
      END DO
      DEALLOCATE (buffer, cell_phases, B_lP_q)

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
      IF (ri_rs_kp%ri_rs%cutoff_radius_ri_ao > 0.0_dp) ao_radius(:) = ri_rs_kp%ri_rs%cutoff_radius_ri_ao

      ! Reuse at most the space of two reduction buffers. Do not change the row distribution.
      budget_GB = MAX(0.0_dp, B_lattice_share*budget_after_reserve(available_GB)/bytes_per_GB - &
                      lattice_GB - ao_GB - thread_GB)
      table_edge = 0
      IF (n_cells_d > 1) THEN
         CALL tabulate_image_potentials(ri_rs_kp, settings, aux_potentials, kind_of_atom, n_cells_d, &
                                        n_ranks_in_rank_group, MIN(budget_GB, 2.0_dp*message_chunk_GB)*bytes_per_GB, &
                                        table_edge, potential_table)
      END IF

      ! For a short row axis, contract each image directly with H and reuse the product for U.
      ! Otherwise contract H with many columns of V at once and accumulate U across panels.
      single_image = n_own <= 3*max_ri_per_atom
      IF (.NOT. single_image) THEN
         CALL prepare_matrices(pool, omp_get_max_threads(), ri_rs_kp%ri_rs%para_env%num_pe, &
                               [3_int_8*points_per_cube*n_own, INT(points_per_cube, int_8)*n_own, &
                                INT(points_per_cube, int_8)*panel_width, 3_int_8*n_own*panel_width, &
                                INT(n_own, int_8)*panel_width], omp_get_max_threads()*[1, 1, 1, 1, 1])
      END IF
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
      !$OMP        potential_table, table_edge, col_offset, &
      !$OMP        n_ranks_in_rank_group, rank_in_rank_group, panel_width, prefactor, pool, single_image, &
      !$OMP        dE_dR_thread, virial_thread, n_done, next_progress, start_time, n_own_cubes, &
      !$OMP        ao_radius, n_active_cells, n_cells_d, kind_of_atom, max_ao_per_atom, &
      !$OMP        max_ri_per_atom) PRIVATE(A, c, center, cube, cube_center, &
      !$OMP        cube_radius, decay, distance, f, field_max, first_k, first_value, grad_g, &
      !$OMP        gradients_at_points, i, i_dir, i_T, i_image, image_atom, image_cell, &
      !$OMP        image_first_k, image_n_rows, image_center, j, k, l, mesh_index, n_ao, n_images, &
      !$OMP        n_P, n_points, n_rows, points, potential, product_rows, term, thread, U, val_g, &
      !$OMP        value_offset, values_at_points, n_selected, points_selected, row_field_max, &
      !$OMP        selected_points, selected_rows, K_rows, n_cube_ao, ao_cube, offset, grad_term, &
      !$OMP        grad_f, X, panel, first_panel, n_cols, n_done_now, cube_first, cube_size, &
      !$OMP        table_first, table_index, table_offset, use_table)
      thread = omp_get_thread_num()
      ALLOCATE (f(points_per_cube, n_own), U(points_per_cube, n_own), row_field_max(n_own), &
                selected_rows(MAXVAL(cell_start(2:, :) - cell_start(:n_cells_d, :))), &
                image_atom(n_active_cells*ri_rs_kp%ri_rs%n_atom), grad_f(points_per_cube, 3*n_own), &
                image_cell(n_active_cells*ri_rs_kp%ri_rs%n_atom), &
                potential(points_per_cube, max_ri_per_atom), &
                image_first_k(n_active_cells*ri_rs_kp%ri_rs%n_atom), &
                image_n_rows(n_active_cells*ri_rs_kp%ri_rs%n_atom), &
                image_center(3, n_active_cells*ri_rs_kp%ri_rs%n_atom), &
                val_g(points_per_cube*max_ao_per_atom), grad_g(3*points_per_cube*max_ao_per_atom))
      IF (single_image) THEN
         ALLOCATE (panel%weights(max_ri_per_atom, SIZE(selected_rows)), K_rows(points_per_cube, n_own))
      ELSE
         ALLOCATE (panel%atom(panel_width), panel%position(3, panel_width), panel%potential(points_per_cube, panel_width), &
                   panel%weights(n_own, panel_width), panel%projection(3*n_own, panel_width))
         CALL panel%V%create(pool, panel%potential)
         CALL panel%B%create(pool, panel%weights)
         CALL panel%projected%create(pool, panel%projection)
         CALL panel%gradient%create(pool, grad_f)
         CALL panel%total%create(pool, U)
      END IF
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
         cube_first = points_per_cube_edge*[MOD(cube, n_cubes(1)), MOD(cube/n_cubes(1), n_cubes(2)), &
                                            cube/(n_cubes(1)*n_cubes(2))]
         cube_size = MIN(points_per_cube_edge, settings%counts - cube_first)
         cube_first = cube_first + NINT(settings%lower)
         n_points = 0
         DO k = 0, points_per_cube - 1
            mesh_index = [MOD(k, points_per_cube_edge), MOD(k/points_per_cube_edge, points_per_cube_edge), &
                          k/points_per_cube_edge**2]
            IF (ANY(mesh_index >= cube_size)) CYCLE
            n_points = n_points + 1
            table_index(n_points) = 1 + mesh_index(1) + table_edge*(mesh_index(2) + table_edge*mesh_index(3))
            points(:, n_points) = settings%origin + &
                                  MATMUL(settings%step, REAL(cube_first + mesh_index, dp))
         END DO
         IF (n_points == 0) CYCLE
         cube_center(:) = SUM(points(:, 1:n_points), DIM=2)/REAL(n_points, dp)
         cube_radius = MAXVAL(NORM2(points(:, 1:n_points) - SPREAD(cube_center, 2, n_points), &
                                    DIM=1))

         ! Only AO images near this cube and with rows in this group contribute.
         n_cube_ao = 0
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
               n_cube_ao = n_cube_ao + n_ao
            END DO
         END DO
         IF (n_images == 0) CYCLE
         f(1:n_points, :) = 0.0_dp
         grad_f(:, :) = 0.0_dp
         CALL enlarge_matrix(ao_cube, points_per_cube, 4*n_cube_ao)
         offset = 0
         DO i_image = 1, n_images
            a = image_atom(i_image)
            j = image_cell(i_image)
            n_ao = ri_rs_kp%i_ao_end_from_atom(a) - ri_rs_kp%i_ao_start_from_atom(a) + 1
            n_rows = image_n_rows(i_image)
            first_k = image_first_k(i_image)
            first_value = value_start(a, j) + (first_k - row_start(a, j))*n_ao
            values_at_points(1:n_points, 1:n_ao) => val_g(1:n_points*n_ao)
            gradients_at_points(1:3, 1:n_points, 1:n_ao) => grad_g(1:3*n_points*n_ao)
            values_at_points(:, :) = 0.0_dp
            gradients_at_points(:, :, :) = 0.0_dp
            CALL evaluate_ao_basis_on_grid(values_at_points, points(:, 1:n_points), &
                                           ri_rs_kp%ri_rs%basis_set_AO(kind_of_atom(a))%gto_basis_set, &
                                           image_center(:, i_image), cell, dphi=gradients_at_points, &
                                           cutoff_squared=ao_radius(a)**2, minimum_image=.FALSE.)
            ! Four consecutive columns per AO: value, dx, dy, dz. Zero the tail of a boundary cube.
            DO i = 1, n_ao
               k = offset + 4*(i - 1) + 1
               ao_cube(1:n_points, k) = values_at_points(:, i)
               DO i_dir = 1, 3
                  ao_cube(1:n_points, k + i_dir) = gradients_at_points(i_dir, :, i)
               END DO
               ao_cube(n_points + 1:, k:k + 3) = 0.0_dp
            END DO
            CALL enlarge_matrix(product_rows, 4*points_per_cube, n_rows)
            CALL dgemm('N', 'N', 4*points_per_cube, n_rows, n_ao, 1.0_dp, ao_cube(1, offset + 1), &
                       4*points_per_cube, ao_values(first_value + 1), n_ao, 0.0_dp, product_rows, SIZE(product_rows, 1))
            DO k = 1, n_rows
               l = rows_of(first_k + k - 1) - first_l + 1
               f(1:n_points, l) = f(1:n_points, l) + product_rows(1:n_points, k)
               DO i_dir = 1, 3
                  i = i_dir*points_per_cube
                  grad_f(1:n_points, 3*(l - 1) + i_dir) = grad_f(1:n_points, 3*(l - 1) + i_dir) + &
                                                          product_rows(i + 1:i + n_points, k)
               END DO
            END DO
            offset = offset + 4*n_ao
         END DO

         ! H(g,l) = 2 h³ prefactor f_l(r_g) ∇f_l(r_g). Keep H and U across panels of RI images.
         row_field_max(:) = MAXVAL(f(1:n_points, :)**2, DIM=1)
         f(1:n_points, :) = (2.0_dp*settings%weight*prefactor)*f(1:n_points, :)
         DO l = 1, n_own
            DO i_dir = 3*l - 2, 3*l
               grad_f(1:n_points, i_dir) = grad_f(1:n_points, i_dir)*f(1:n_points, l)
            END DO
         END DO
         IF (.NOT. single_image) CALL panel%gradient%upload(grad_f)
         first_panel = .TRUE.
         n_cols = 0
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
               ! Keep the original cube and its screening. Only V translates; the weights and
               ! virial below still refer to the actual image T.
               use_table = .FALSE.
               IF (table_edge > 0) THEN
                  table_first = cube_first - settings%subdivisions*cells_d(:, i_T) + table_edge/2
                  use_table = ALL(table_first >= 0 .AND. table_first + cube_size <= table_edge)
               END IF
               IF (use_table) THEN
                  table_offset = table_first(1) + table_edge*(table_first(2) + table_edge*table_first(3))
                  DO i = 1, n_P
                     DO k = 1, n_selected
                        potential(k, i) = potential_table(table_offset + table_index(selected_points(k)), col_offset(c) + i)
                     END DO
                  END DO
               ELSE
                  CALL contract_selected_ri_potentials(potential(:, 1:n_P), points_selected(:, 1:n_selected), &
                                                       ri_rs_kp%ri_rs%basis_set_RI(kind_of_atom(c))%gto_basis_set, &
                                                       center, aux_potentials(c))
               END IF
               IF (single_image) THEN
                  ! Keep both axes compact. K_rows is available as scratch until the AO contraction.
                  DO k = 1, n_rows
                     value_offset = lattice_value_start(c) + &
                                    (cell_entry(selected_rows(k)) - entry_start(first_l, c))*n_P
                     panel%weights(1:n_P, k) = B_lattice(value_offset + 1:value_offset + n_P)
                  END DO
                  CALL dgemm('N', 'N', n_selected, n_rows, n_P, 1.0_dp, potential, SIZE(potential, 1), &
                             panel%weights, SIZE(panel%weights, 1), 0.0_dp, K_rows, SIZE(K_rows, 1))
                  IF (first_panel) U(1:n_points, :) = 0.0_dp
                  first_panel = .FALSE.
                  term(:) = 0.0_dp
                  DO k = 1, n_rows
                     l = cell_row(selected_rows(k)) - first_l + 1
                     DO i = 1, n_selected
                        j = selected_points(i)
                        U(j, l) = U(j, l) + K_rows(i, k)
                        term(:) = term + grad_f(j, 3*l - 2:3*l)*K_rows(i, k)
                     END DO
                  END DO
                  dE_dR_thread(:, c, thread) = dE_dR_thread(:, c, thread) + term
                  CALL add_virial(virial_thread(:, :, thread), term, center)
                  CYCLE
               END IF
               IF (n_cols > 0 .AND. n_cols + n_P > panel_width) THEN
                  CALL project_potentials(pool%worker(thread + 1), panel, n_points, n_cols, first_panel, &
                                          dE_dR_thread(:, :, thread), virial_thread(:, :, thread))
                  first_panel = .FALSE.
                  n_cols = 0
               END IF
               ! Zeros outside the screened submatrix preserve the row and point sets of each image.
               DO i = 1, n_P
                  k = n_cols + i
                  panel%atom(k) = c
                  panel%position(:, k) = center
                  panel%potential(:, k) = 0.0_dp
                  panel%potential(selected_points(:n_selected), k) = potential(1:n_selected, i)
               END DO
               panel%weights(:, n_cols + 1:n_cols + n_P) = 0.0_dp
               DO k = 1, n_rows
                  value_offset = lattice_value_start(c) + &
                                 (cell_entry(selected_rows(k)) - entry_start(first_l, c))*n_P
                  l = cell_row(selected_rows(k)) - first_l + 1
                  panel%weights(l, n_cols + 1:n_cols + n_P) = B_lattice(value_offset + 1:value_offset + n_P)
               END DO
               n_cols = n_cols + n_P
            END DO
         END DO
         IF (first_panel .AND. n_cols == 0) CYCLE
         IF (.NOT. single_image) THEN
            CALL project_potentials(pool%worker(thread + 1), panel, n_points, n_cols, first_panel, &
                                    dE_dR_thread(:, :, thread), virial_thread(:, :, thread))
            CALL panel%total%download(U)
         END IF
         U(1:n_points, :) = f(1:n_points, :)*U(1:n_points, :)

         ! Apply the same K to the AO values and gradients, reusing the cube without a second evaluation.
         offset = 0
         DO i_image = 1, n_images
            a = image_atom(i_image)
            n_ao = ri_rs_kp%i_ao_end_from_atom(a) - ri_rs_kp%i_ao_start_from_atom(a) + 1
            n_rows = image_n_rows(i_image)
            first_k = image_first_k(i_image)
            j = image_cell(i_image)
            first_value = value_start(a, j) + (first_k - row_start(a, j))*n_ao
            CALL enlarge_matrix(K_rows, n_points, n_rows)
            DO k = 1, n_rows
               l = rows_of(first_k + k - 1) - first_l + 1
               K_rows(1:n_points, k) = U(1:n_points, l)
            END DO
            CALL enlarge_matrix(X, 4*n_ao, n_rows)
            CALL dgemm('T', 'N', 4*n_ao, n_rows, n_points, 1.0_dp, ao_cube(1, offset + 1), points_per_cube, &
                       K_rows, SIZE(K_rows, 1), 0.0_dp, X, SIZE(X, 1))
            grad_term(:) = 0.0_dp
            DO k = 1, n_rows
               l = rows_of(first_k + k - 1)
               value_offset = first_value + (k - 1)*n_ao
               term(:) = 0.0_dp
               DO i = 1, n_ao
                  term(:) = term + ao_gradients(:, value_offset + i)*X(4*i - 3, k)
                  grad_term(:) = grad_term + ao_values(value_offset + i)*X(4*i - 2:4*i, k)
               END DO
               dE_dR_thread(:, ri_rs_kp%ri_rs%grid_point_atom(l), thread) = &
                  dE_dR_thread(:, ri_rs_kp%ri_rs%grid_point_atom(l), thread) + term
               dE_dR_thread(:, a, thread) = dE_dR_thread(:, a, thread) - term
               CALL add_virial(virial_thread(:, :, thread), term, &
                               grid_atom_position(ri_rs_kp, l) - image_center(:, i_image))
            END DO
            dE_dR_thread(:, a, thread) = dE_dR_thread(:, a, thread) - grad_term
            CALL add_virial(virial_thread(:, :, thread), -grad_term, image_center(:, i_image))
            offset = offset + 4*n_ao
         END DO
      END DO
      !$OMP END DO
      IF (.NOT. single_image) THEN
         CALL panel%total%free()
         CALL panel%gradient%free()
         CALL panel%projected%free()
         CALL panel%B%free()
         CALL panel%V%free()
         DEALLOCATE (panel%atom, panel%position, panel%potential, panel%projection)
      END IF
      DEALLOCATE (panel%weights)
      DEALLOCATE (row_field_max, selected_rows, f, U, grad_f, image_atom, image_cell, &
                  image_first_k, image_n_rows, image_center, val_g, grad_g, potential)
      IF (ALLOCATED(product_rows)) DEALLOCATE (product_rows)
      IF (ALLOCATED(ao_cube)) DEALLOCATE (ao_cube)
      IF (ALLOCATED(K_rows)) DEALLOCATE (K_rows)
      IF (ALLOCATED(X)) DEALLOCATE (X)
      !$OMP END PARALLEL
      IF (.NOT. single_image) CALL pool%release()
      CALL write_ri_rs_progress(ri_rs_kp%ri_rs%unit_nr, 'd_lP quadrature cubes (rank 0)', &
                                n_own_cubes, n_own_cubes, next_progress, start_time)
      dE_dR(:, :) = dE_dR + SUM(dE_dR_thread, DIM=3)
      virial(:, :) = virial + SUM(virial_thread, DIM=3)
      DEALLOCATE (row_start, rows_of, value_start, ao_values, ao_gradients)

      CALL timestop(handle)

   END SUBROUTINE forces_stress_from_d_lP_quadrature

! **************************************************************************************************
!> \brief Accumulate U = V Bᵀ and contract Hᵀ V against B before discarding this panel.
!> \param worker local GEMM context of the calling thread
!> \param panel matrices and RI centres for a batch of image columns
!> \param n_points number of integration points in the cube
!> \param n_cols number of occupied columns in the panel
!> \param first_panel initialize U instead of adding to it
!> \param dE_dR energy derivatives of this thread
!> \param virial virial of this thread
! **************************************************************************************************
   SUBROUTINE project_potentials(worker, panel, n_points, n_cols, first_panel, dE_dR, virial)
      TYPE(local_gemm_ctxt_type), INTENT(INOUT)          :: worker
      TYPE(potential_panel_type), INTENT(INOUT), TARGET  :: panel
      INTEGER, INTENT(IN)                                :: n_points, n_cols
      LOGICAL, INTENT(IN)                                :: first_panel
      REAL(dp), INTENT(INOUT)                            :: dE_dR(:, :), virial(3, 3)

      INTEGER                                            :: c, i, l, n_rows
      REAL(dp)                                           :: term(3)

      n_rows = SIZE(panel%weights, 1)
      CALL panel%V%upload(panel%potential, n_cols)
      CALL panel%B%upload(panel%weights, n_cols)
      CALL worker%gemm('N', 'T', n_points, n_rows, n_cols, 1.0_dp, panel%V, panel%B, &
                       MERGE(0.0_dp, 1.0_dp, first_panel), panel%total)
      CALL worker%gemm('T', 'N', 3*n_rows, n_cols, n_points, 1.0_dp, panel%gradient, panel%V, &
                       0.0_dp, panel%projected)
      CALL panel%projected%download(panel%projection)
      DO i = 1, n_cols
         c = panel%atom(i)
         term(:) = 0.0_dp
         DO l = 1, n_rows
            term(:) = term + panel%weights(l, i)*panel%projection(3*l - 2:3*l, i)
         END DO
         dE_dR(:, c) = dE_dR(:, c) + term
         CALL add_virial(virial, term, panel%position(:, i))
      END DO
   END SUBROUTINE project_potentials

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
