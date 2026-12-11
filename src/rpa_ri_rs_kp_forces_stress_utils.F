!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Forces and stress of the RI-RS RPA correlation energy and of E^EXX at fixed Kohn-Sham
!>        orbitals and eigenvalues (manuscript Eqs. 56-60): the derivatives of the AO values on the
!>        RI-RS grid, of the RI metric and Coulomb matrix and of the fit coefficients. The RI-RS
!>        grid points move with their atoms, r_l = R_{A_l} + s_l with fixed offsets s_l. The change
!>        of the orbitals with the atomic positions enters through the Z-vector equation
!>        (kpoint_z_vector_solver, called from rpa_ri_rs_kp_forces_stress).
! **************************************************************************************************
MODULE rpa_ri_rs_kp_forces_stress_utils
   USE ai_contraction,                  ONLY: ab_contract
   USE basis_set_types,                 ONLY: get_gto_basis_set,&
                                              gto_basis_set_type
   USE cell_types,                      ONLY: cell_type,&
                                              pbc
   USE coulomb_integral_interface,      ONLY: compute_coulomb_2c_derivs,&
                                              coulomb_integral_cleanup,&
                                              coulomb_integral_context_type,&
                                              coulomb_integral_init
   USE cp_fm_types,                     ONLY: cp_fm_release,&
                                              cp_fm_type
   USE gw_ri_rs_kp_lattice,             ONLY: assemble_AA_contraction,&
                                              build_full_cell_grid,&
                                              build_ri_2c_lattice,&
                                              complex_bytes,&
                                              grid_pair_indices,&
                                              grid_pair_panel_cols,&
                                              owned_mo_coefficients,&
                                              real_bytes
   USE gw_ri_rs_kp_types,               ONLY: gwkp_type,&
                                              ri_q_matrix_block_type
   USE gw_ri_rs_kp_utils,               ONLY: &
        add_grid_pair_matrices_times_vectors, budget_after_reserve, build_green_pairs, &
        coulomb_factor_to_interaction, count_time_loop_k_points, exchange_singular_mesh_sum, &
        exchange_singular_occupation_sum, execute_pair_fft, fft_panel_bytes, &
        gw_pair_fft_work_type, hermitian_columns_from_real, k_to_grid_pairs, library_bytes, &
        pair_exchange_width, prepare_pair_fft, project_auxiliary_q_to_fft_pairs, &
        project_fft_pairs_to_chi, regularized_metric_inverse_adjoint, release_pair_fft, &
        start_time_loop_progress, transform_with_vectors, zero_q_index
   USE gw_utils_compute_integrals,      ONLY: build_3c_derivative_block_ctx,&
                                              build_3c_integral_block_ctx,&
                                              gw_3c_ctx_create,&
                                              gw_3c_ctx_release,&
                                              gw_3c_ctx_type,&
                                              gw_3c_ws_create,&
                                              gw_3c_ws_release,&
                                              gw_3c_ws_type
   USE gw_utils_fm,                     ONLY: regularized_inverse_eigenvalues
   USE integral_library_types,          ONLY: library_libint
   USE kinds,                           ONLY: dp,&
                                              int_1_size,&
                                              int_8
   USE kpoint_coulomb_2c,               ONLY: ewald_reciprocal_forces_stress
   USE kpoint_transform,                ONLY: cell_to_k_transform
   USE machine,                         ONLY: m_walltime
   USE mathconstants,                   ONLY: pi,&
                                              twopi,&
                                              z_one,&
                                              z_zero
   USE mathlib,                         ONLY: det_3x3,&
                                              inv_3x3
   USE message_passing,                 ONLY: mp_mem_avail_per_rank_GB,&
                                              mp_para_env_type
   USE omp_lib,                         ONLY: omp_get_max_threads,&
                                              omp_get_thread_num
   USE orbital_pointers,                ONLY: ncoset,&
                                              nso
   USE post_scf_bandstructure_types,    ONLY: finite_temperature,&
                                              post_scf_bandstructure_type,&
                                              zero_temperature
   USE post_scf_bandstructure_utils,    ONLY: green_function_half_exponent,&
                                              occupied_and_empty_band_range,&
                                              orbital_occupation
   USE qs_environment_types,            ONLY: qs_environment_type
   USE ri_rs_kp_compute_Z_lP,           ONLY: evaluate_mu_rl_R,&
                                              solve_adjoint_Z_lP_q
   USE ri_rs_kp_compute_d_lP,           ONLY: build_cells_R_for_d_lP_R
   USE ri_rs_kp_compute_d_lP_analytic,  ONLY: &
        block_flops, contracted_ri_coefficients, crystal_space_group, decoded_block, &
        distinct_orbit_blocks, function_ranges_of_l_blocks, message_chunk_GB, nsgf_ri, &
        order_ao_products_by_rows_needing_them, rank_group_size_for_ri_columns, &
        reference_ri_sets_of_block, reference_ri_sets_of_rank_in_group, &
        rotate_solid_harmonic_index, screening_fraction_derivative, unique_block, &
        unique_blocks_of_rank, unique_blocks_of_rank_group
   USE ri_rs_kp_compute_d_lP_numeric,   ONLY: auxiliary_potential_bound,&
                                              compute_d_lP_cutoffs,&
                                              contract_selected_potentials,&
                                              d_lP_integration_accuracy,&
                                              prepare_aux_potentials,&
                                              prepare_d_lP_integration_grid
   USE ri_rs_kp_types,                  ONLY: analytic_pair_type,&
                                              radial_interpolation_type,&
                                              space_group_type,&
                                              uniform_settings_type
   USE ri_rs_utils,                     ONLY: evaluate_ao_basis_on_points,&
                                              get_local_l_range,&
                                              write_ri_rs_progress
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'rpa_ri_rs_kp_forces_stress_utils'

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

   PUBLIC :: compute_chi_z_adjoint, &
             compute_rpa_theta, &
             exchange_singular_correction_virial, &
             metric_coulomb_adjoint, &
             forces_stress_from_ao_values, &
             forces_stress_from_fit_coefficients, &
             forces_stress_from_metric_and_coulomb

CONTAINS

! **************************************************************************************************
!> \brief Adds dE_c/dR_A = 2 Re Σ_k Σ_lμ Ξ_lμ(k) ∂ϕ_μ(k,r_l)/∂R_A. With ϕ_μ(k,r_l) = Σ_R p(k,R)
!>        ϕ_μ(r_l - R - R_{A_μ}) and Ξ_lμ(R) = Re Σ_k p(k,R) Ξ_lμ(k), it equals 2 Σ_R Σ_lμ Ξ_lμ(R)
!>        ∇ϕ_μ(r_l - R - R_{A_μ}) (δ_{A A_l} - δ_{A A_μ}). The phases p(k,R) are those of
!>        cell_to_k_transform, which also builds ϕ_μ(k,r_l).
!> \param bs_env post-SCF environment: basis sets, cell, k-point meshes, RI-RS grid (ri_rs) and
!>        para_env
!> \param xi Ξ_lμ(k) of the k points owned in para_env, MOD(k-1,P), indexed (l, μ, local k, spin)
!> \param dE_dR dE/dR_A, indexed (Cartesian direction, atom), summed over all ranks on return
!> \param virial adds -dE/dε (CP2K convention of pv_virial) for the strain, the grid points moving
!>        with their atoms
! **************************************************************************************************
   SUBROUTINE forces_stress_from_ao_values(bs_env, xi, dE_dR, virial)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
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

      n_grid = bs_env%ri_rs%n_grid_points
      n_cell = bs_env%nimages_3c
      ALLOCATE (owned_k, &
                SOURCE=[(ikp_local, ikp_local=bs_env%para_env%mepos + 1, bs_env%nkp_scf_desymm, &
                         bs_env%para_env%num_pe)])
      n_owned_k = SIZE(owned_k)
      CPASSERT(n_owned_k == SIZE(xi, 3))

      CALL cell_phases_at_k_points(bs_env, bs_env%index_to_cell_3c, &
                                   bs_env%kpoints_scf_desymm%xkp(:, owned_k), phases)

      CALL ao_atoms(bs_env, atom_of_ao)

      ALLOCATE (ao_values(n_grid, bs_env%n_ao), ao_gradients(3, n_grid, bs_env%n_ao))
      ALLOCATE (dE_dR_local(3, bs_env%n_atom), SOURCE=0.0_dp)
      virial_local(:, :) = 0.0_dp
      DO i_cell = 1, n_cell
         IF (n_owned_k == 0) EXIT
         CALL evaluate_mu_rl_R(bs_env, bs_env%ri_rs%grid_points, i_cell, ao_values, ao_gradients)
         DO i_mu = 1, bs_env%n_ao
            atom_mu = atom_of_ao(i_mu)
            position_mu(:) = image_position(bs_env, atom_mu, bs_env%index_to_cell_3c(:, i_cell))
            DO l = 1, n_grid
               xi_R = 0.0_dp
               DO ispin = 1, bs_env%n_spin
                  xi_R = xi_R + REAL(SUM(phases(i_cell, :)*xi(l, i_mu, :, ispin)), dp)
               END DO
               IF (xi_R == 0.0_dp) CYCLE
               atom_l = bs_env%ri_rs%grid_point_atom(l)
               term(:) = 2.0_dp*xi_R*ao_gradients(:, l, i_mu)
               dE_dR_local(:, atom_l) = dE_dR_local(:, atom_l) + term
               dE_dR_local(:, atom_mu) = dE_dR_local(:, atom_mu) - term
               CALL add_virial(virial_local, term, grid_atom_position(bs_env, l) - position_mu)
            END DO
         END DO
      END DO
      CALL bs_env%para_env%sum(dE_dR_local)
      ALLOCATE (dE_dR, SOURCE=dE_dR_local)
      CALL bs_env%para_env%sum(virial_local)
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
!> \param bs_env post-SCF environment: basis sets, cell, k-point meshes, RI-RS grid (ri_rs) and
!>        para_env
!> \param Z_lP_q Z(q) of the solved q points owned in para_env, MOD(q,P), in the order of q_slot
!> \param chi_z_adjoint R(q) of the same q points from compute_chi_z_adjoint
!> \param Z_lP_zero Z(q=0) in the columns 2, 3, ... of Z_lP_zero(:, :, 1)
!> \param chi_z_adjoint_zero R(q=0) of chi_zero_adjoint_without_mesh_point, allocated on even k
!>        meshes
!> \param dE_dR dE/dR_A, indexed (Cartesian direction, atom), summed over all ranks on return
!> \param virial adds -dE/dε (CP2K convention of pv_virial)
! **************************************************************************************************
   SUBROUTINE forces_stress_from_fit_coefficients(bs_env, Z_lP_q, chi_z_adjoint, Z_lP_zero, &
                                                  chi_z_adjoint_zero, dE_dR, virial)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(IN)           :: Z_lP_q(:, :, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(INOUT)       :: chi_z_adjoint(:, :, :)
      COMPLEX(KIND=dp), INTENT(IN)                       :: Z_lP_zero(:, :, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(INOUT)       :: chi_z_adjoint_zero(:, :)
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'forces_stress_from_fit_coefficients'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: B_and_zero, B_lP_q, B_lP_zero, Z_and_zero
      INTEGER                                            :: handle, iq, n_owned_q, n_q, nkp
      INTEGER, ALLOCATABLE :: active_cells(:), cells_d(:, :), cells_D_llp(:, :), owned_q(:), &
         q_partner(:), row_start(:, :), rows_of(:), value_start(:, :), weighted_q(:)
      REAL(KIND=dp)                                      :: virial_local(3, 3)
      REAL(KIND=dp), ALLOCATABLE                         :: ao_gradients(:, :), ao_values(:), &
                                                            dE_dR_local(:, :), Y_rows(:)

      CALL timeset(routineN, handle)

      nkp = bs_env%nkp_scf_desymm
      CALL q_points_with_partners(bs_env, q_partner, owned_q)
      n_q = SIZE(q_partner)
      ALLOCATE (weighted_q, SOURCE=PACK([(iq, iq=1, n_q)], [(q_partner(iq) >= iq, iq=1, n_q)]))
      CPASSERT(SUM(MERGE(2, 1, q_partner(weighted_q) > weighted_q)) == n_q)

      CALL solve_adjoint_Z_lP_q(bs_env, bs_env%ri_rs%grid_points, bs_env%gwkp_env%q_slot, &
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
         CALL Y_q_on_owned_rows(bs_env, B_lP_q, Z_and_zero, owned_q, weighted_q, Y_rows)
         DEALLOCATE (Z_and_zero)
      ELSE
         CALL Y_q_on_owned_rows(bs_env, B_lP_q, Z_lP_q, owned_q, weighted_q, Y_rows)
      END IF

      CALL image_cells_with_ao_values(bs_env, active_cells)
      CALL cell_differences(bs_env%index_to_cell_3c(:, active_cells), &
                            bs_env%index_to_cell_3c(:, active_cells), cells_D_llp)

      ALLOCATE (dE_dR_local(3, bs_env%n_atom), SOURCE=0.0_dp)
      virial_local(:, :) = 0.0_dp
      CALL forces_stress_from_D_llp(bs_env, active_cells, cells_D_llp, Y_rows, weighted_q, &
                                    q_partner, &
                                    -2.0_dp/REAL(nkp, dp), dE_dR_local, virial_local)
      DEALLOCATE (Y_rows)
      CALL build_cells_R_for_d_lP_R(bs_env, bs_env%ri_rs%grid_points, cells_d)
      IF (bs_env%ri_rs%d_lP_by_quadrature) THEN
         CALL forces_stress_from_d_lP_quadrature(bs_env, active_cells, cells_d, B_lP_q, owned_q, &
                                                 weighted_q, &
                                                 q_partner, 2.0_dp/REAL(nkp, dp), dE_dR_local, &
                                                 virial_local)
      ELSE
         ! The analytic evaluation pairs the rows of any two atom images: AO values of all rows on
         ! every rank
         CALL ao_values_on_nonzero_rows(bs_env, active_cells, 1, bs_env%ri_rs%n_grid_points, &
                                        row_start, rows_of, value_start, ao_values, ao_gradients)
         CALL forces_stress_from_d_lP_analytic(bs_env, active_cells, row_start, rows_of, &
                                               value_start, &
                                               ao_values, ao_gradients, cells_d, B_lP_q, owned_q, &
                                               weighted_q, q_partner, 2.0_dp/REAL(nkp, dp), &
                                               dE_dR_local, &
                                               virial_local)
         DEALLOCATE (ao_values, ao_gradients)
      END IF
      CALL bs_env%para_env%sum(dE_dR_local)
      dE_dR(:, :) = dE_dR + dE_dR_local
      CALL bs_env%para_env%sum(virial_local)
      virial(:, :) = virial + virial_local

      DEALLOCATE (dE_dR_local, chi_z_adjoint)
      IF (ALLOCATED(chi_z_adjoint_zero)) DEALLOCATE (chi_z_adjoint_zero)

      CALL timestop(handle)

   END SUBROUTINE forces_stress_from_fit_coefficients

! **************************************************************************************************
!> \brief Adds (1/N_k) Σ_q Tr[Γ^M(q) dM(q) + Γ^V(q) dV_rec(q)] with Γ^M(q), Γ^V(q) from
!>        metric_coulomb_adjoint. M(q) = Σ_R p(q,R) M(R) with M_PQ(R) = (P 0|erfc(ωr)/r|Q R) of
!>        build_ri_2c_lattice gives Σ_R Σ_PQ Γ̃_PQ(R) dM_PQ(R), Γ̃(R) = Re Σ_q w_q Γ^M(q)* p(q,R);
!>        V_rec is the reciprocal Ewald part of add_ewald_reciprocal. With AUTO_RI, M(q) = Uᵀ
!>        M_ref(q) U of the reference RI basis and the fixed contraction U, so the integrals are
!>        differentiated in the reference basis with Γ_ref(q) = U Γ(q) Uᵀ. On even k meshes Γ^M(0)
!>        of the charge neutralisation is the q point N_k + 1 with w_q = 1 and p = 1.
!> \param bs_env post-SCF environment: basis sets, cell, k-point meshes, RI-RS grid (ri_rs) and
!>        para_env
!> \param qs_env Quickstep environment
!> \param gamma_M Γ^M(q) of the solved q points owned in para_env, MOD(q,P), in the order of q_slot
!> \param gamma_V Γ^V(q), same layout
!> \param dE_dR dE/dR_A, indexed (Cartesian direction, atom), summed over all ranks on return
!> \param virial adds -dE/dε (CP2K convention of pv_virial)
! **************************************************************************************************
   SUBROUTINE forces_stress_from_metric_and_coulomb(bs_env, qs_env, gamma_M, gamma_V, dE_dR, virial)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(INOUT)       :: gamma_M(:, :, :), gamma_V(:, :, :)
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'forces_stress_from_metric_and_coulomb'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: gamma_M_ref(:, :, :), &
                                                            gamma_times_U(:, :), &
                                                            gamma_V_ref(:, :, :), U_Pp(:, :)
      INTEGER                                            :: batch_end, batch_start, first_cell, &
                                                            handle, i_cell, i_q, n_batch, &
                                                            n_metric_cells, n_owned_q, n_ri_ref, &
                                                            nkp
      INTEGER, ALLOCATABLE                               :: metric_cells(:, :), owned_q(:), &
                                                            q_partner(:)
      REAL(KIND=dp)                                      :: available_GB, virial_local(3, 3)
      REAL(KIND=dp), ALLOCATABLE                         :: dE_dR_local(:, :), &
                                                            gamma_lattice(:, :, :), q_weights(:)
      TYPE(cp_fm_type), ALLOCATABLE                      :: fm_metric(:)

      CALL timeset(routineN, handle)

      nkp = bs_env%nkp_scf_desymm
      CALL q_points_with_partners(bs_env, q_partner, owned_q)
      n_owned_q = SIZE(owned_q)
      CPASSERT(n_owned_q == SIZE(gamma_M, 3))
      ALLOCATE (q_weights, SOURCE=MERGE(2.0_dp, 1.0_dp, q_partner(owned_q) > owned_q))

      IF (bs_env%auto_ri%enabled) THEN
         CALL assemble_AA_contraction(bs_env, U_Pp)
         ALLOCATE (gamma_M_ref(SIZE(U_Pp, 1), SIZE(U_Pp, 1), n_owned_q), &
                   gamma_V_ref(SIZE(U_Pp, 1), SIZE(U_Pp, 1), n_owned_q))
         ! U Γ Uᵀ
         n_ri_ref = SIZE(U_Pp, 1)
         ALLOCATE (gamma_times_U(bs_env%n_RI, n_ri_ref))
         DO i_q = 1, n_owned_q
            CALL ZGEMM("N", "T", bs_env%n_RI, n_ri_ref, bs_env%n_RI, z_one, gamma_M(:, :, i_q), &
                       bs_env%n_RI, U_Pp, n_ri_ref, z_zero, gamma_times_U, bs_env%n_RI)
            CALL ZGEMM("N", "N", n_ri_ref, n_ri_ref, bs_env%n_RI, z_one, U_Pp, n_ri_ref, &
                       gamma_times_U, bs_env%n_RI, z_zero, gamma_M_ref(:, :, i_q), n_ri_ref)
            CALL ZGEMM("N", "T", bs_env%n_RI, n_ri_ref, bs_env%n_RI, z_one, gamma_V(:, :, i_q), &
                       bs_env%n_RI, U_Pp, n_ri_ref, z_zero, gamma_times_U, bs_env%n_RI)
            CALL ZGEMM("N", "N", n_ri_ref, n_ri_ref, bs_env%n_RI, z_one, U_Pp, n_ri_ref, &
                       gamma_times_U, bs_env%n_RI, z_zero, gamma_V_ref(:, :, i_q), n_ri_ref)
         END DO
         DEALLOCATE (gamma_times_U)
      ELSE
         ALLOCATE (gamma_M_ref, SOURCE=gamma_M)
         ALLOCATE (gamma_V_ref, SOURCE=gamma_V)
      END IF

      CALL build_ri_2c_lattice(fm_metric, metric_cells, bs_env%ri_metric, 0.0_dp, bs_env, qs_env, &
                               reference_basis=bs_env%auto_ri%enabled)
      DO i_cell = 1, SIZE(fm_metric)
         CALL cp_fm_release(fm_metric(i_cell))
      END DO
      DEALLOCATE (fm_metric)
      ALLOCATE (dE_dR_local(3, bs_env%n_atom), SOURCE=0.0_dp)
      virial_local(:, :) = 0.0_dp
      ! Γ^M on the lattice for batches of cells: every rank holds the matrices of all cells of a
      ! batch before the ranks receive their cells, and the batch is the number of cells that fits
      ! into the memory share of a rank; the reduce-scatter of a batch counts its elements in a
      ! default integer (MoO3 on two 1.5 TB nodes: 2.7E9)
      CALL mp_mem_avail_per_rank_GB(bs_env%para_env, available_GB)
      n_metric_cells = SIZE(metric_cells, 2)
      n_ri_ref = SIZE(gamma_M_ref, 1)
      n_batch = MAX(1, MIN(n_metric_cells, &
                           INT(lattice_batch_share*available_GB*1.0E9_dp/ &
                               (8.0_dp*REAL(n_ri_ref, dp)**2)), &
                           INT(HUGE(0)/INT(n_ri_ref, int_8)**2)))
      DO batch_start = 1, n_metric_cells, n_batch
         batch_end = MIN(batch_start + n_batch - 1, n_metric_cells)
         CALL q_to_lattice_adjoint(bs_env, gamma_M_ref, owned_q, q_weights, &
                                   metric_cells(:, batch_start:batch_end), gamma_lattice, &
                                   first_cell)
         CALL forces_stress_from_metric_lattice_sum(bs_env, metric_cells(:, &
                                                                         batch_start:batch_end), &
                                                    gamma_lattice, first_cell, 1.0_dp/REAL(nkp, &
                                                                                           dp), &
                                                    dE_dR_local, virial_local)
         DEALLOCATE (gamma_lattice)
      END DO
      CALL ewald_reciprocal_forces_stress(gamma_V_ref, qs_env, bs_env%kpoints_chi_eps_W, 'RI_AUX', &
                                          bs_env%ri_metric%omega, owned_q, q_weights/REAL(nkp, &
                                                                                          dp), &
                                          dE_dR_local, virial_local)
      CALL bs_env%para_env%sum(dE_dR_local)
      dE_dR(:, :) = dE_dR + dE_dR_local
      CALL bs_env%para_env%sum(virial_local)
      virial(:, :) = virial + virial_local
      DEALLOCATE (dE_dR_local, gamma_M, gamma_V)

      CALL timestop(handle)

   END SUBROUTINE forces_stress_from_metric_and_coulomb

! **************************************************************************************************
!> \brief q points of the energy sums and the q points this rank owns. Every q with
!>        q_partner(q) > q stands for itself and -q, which contributes the complex conjugate
!>        (w_q = 2); q = -q has w_q = 1. On even k meshes q = 0 is not a mesh point and is the extra
!>        q point N_k + 1 (charge neutralisation of χ), with partner N_k + 1.
!> \param bs_env k mesh, q_partner of the mesh points and para_env
!> \param q_partner index of -q of every q point, including the extra q = 0 point
!> \param owned_q q points with q_partner(q) >= q owned by this rank, MOD(q,P)
! **************************************************************************************************
   SUBROUTINE q_points_with_partners(bs_env, q_partner, owned_q)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: q_partner(:), owned_q(:)

      INTEGER                                            :: iq, n_q, nkp

      nkp = bs_env%nkp_scf_desymm
      n_q = nkp + MERGE(1, 0, zero_q_index(bs_env) == 0)
      ALLOCATE (q_partner(n_q))
      q_partner(1:nkp) = bs_env%gwkp_env%q_partner
      IF (n_q > nkp) q_partner(n_q) = n_q
      ALLOCATE (owned_q, SOURCE=PACK([(iq, iq=1, n_q)], &
                                     [(MODULO(iq, bs_env%para_env%num_pe) == bs_env%para_env%mepos &
                                       .AND. q_partner(iq) >= iq, iq=1, n_q)]))

   END SUBROUTINE q_points_with_partners

! **************************************************************************************************
!> \brief Adds factor Σ_R Σ_PQ Γ̃_PQ(R) dM_PQ(R), M_PQ(R) = (P 0|erfc(ωr)/r|Q R) in the RI basis of
!>        basis_set_RI (the reference basis with AUTO_RI), with d/dR_(A_P) = -d/dR_(A_Q) from the
!>        derivative integrals of the first centre. Every rank takes the cells of its part of
!>        gamma_lattice.
!> \param bs_env post-SCF environment: basis sets, cell, k-point meshes, RI-RS grid (ri_rs) and
!>        para_env
!> \param cells cells R of M(R)
!> \param gamma_lattice Γ̃(R) of the cells first_cell, first_cell + 1, ... of this rank, indexed (P,
!>        Q, R)
!> \param first_cell index in cells of the first cell of gamma_lattice
!> \param factor prefactor of the sum
!> \param dE_dR dE/dR_A of this rank, indexed (Cartesian direction, atom); the term is added
!> \param virial -dE/dε (CP2K convention of pv_virial) is added
! **************************************************************************************************
   SUBROUTINE forces_stress_from_metric_lattice_sum(bs_env, cells, gamma_lattice, first_cell, &
                                                    factor, dE_dR, &
                                                    virial)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: cells(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: gamma_lattice(:, :, :)
      INTEGER, INTENT(IN)                                :: first_cell
      REAL(KIND=dp), INTENT(IN)                          :: factor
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
                                 max_am_2c=MAXVAL([(basis_lmax(bs_env, a), a=1, bs_env%n_atom)]), &
                                 derivative_order=1, library=library_libint)
      DO a = 1, bs_env%n_atom
         basis_a => bs_env%basis_set_RI(bs_env%ri_rs%particle_set(a)%atomic_kind%kind_number)% &
                    gto_basis_set
         CALL get_gto_basis_set(basis_a, first_sgf=first_sgf_i, lmax=lmax_i, lmin=lmin_i, &
                                npgf=npgfi, nset=nseti, nsgf_set=nsgfi, pgf_radius=rpgf_i, &
                                sphi=sphi_i, zet=zeti)
         first_P = 1 + SUM([(nsgf_ri(bs_env, i_atom), i_atom=1, a - 1)])
         ra = pbc(bs_env%ri_rs%particle_set(a)%r, bs_env%ri_rs%cell)
         DO b = 1, bs_env%n_atom
            basis_b => bs_env%basis_set_RI(bs_env%ri_rs%particle_set(b)%atomic_kind%kind_number)% &
                       gto_basis_set
            CALL get_gto_basis_set(basis_b, first_sgf=first_sgf_j, lmax=lmax_j, lmin=lmin_j, &
                                   npgf=npgfj, nset=nsetj, nsgf_set=nsgfj, pgf_radius=rpgf_j, &
                                   sphi=sphi_j, zet=zetj)
            first_Q = 1 + SUM([(nsgf_ri(bs_env, i_atom), i_atom=1, b - 1)])
            DO i_cell = first_cell, first_cell + SIZE(gamma_lattice, 3) - 1
               rb = pbc(bs_env%ri_rs%particle_set(b)%r, bs_env%ri_rs%cell) + &
                    MATMUL(bs_env%hmat, REAL(cells(:, i_cell), dp))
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
                                                    NORM2(rb - ra), context, bs_env%ri_metric)
                     DO i_xyz = 1, 3
                        contracted = 0.0_dp
                        CALL ab_contract(contracted, derivatives(:, :, i_xyz), sphi_i(:, sgfi:), &
                                         sphi_j(:, sgfj:), ncoi, ncoj, nsgfi(iset), nsgfj(jset))
                        term(i_xyz) = factor* &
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
!> \param bs_env post-SCF environment: basis sets, cell, k-point meshes, RI-RS grid (ri_rs) and
!>        para_env
!> \param atom index of the atom
!> \return largest angular momentum quantum number of the RI basis functions of the atom
! **************************************************************************************************
   INTEGER FUNCTION basis_lmax(bs_env, atom)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: atom

      INTEGER, DIMENSION(:), POINTER                     :: lmax

      CALL get_gto_basis_set(bs_env%basis_set_RI(bs_env%ri_rs%particle_set(atom)% &
                                                 atomic_kind%kind_number)%gto_basis_set, lmax=lmax)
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
!> \param bs_env post-SCF environment: basis sets, cell, k-point meshes, RI-RS grid (ri_rs) and
!>        para_env
!> \param l index of the RI-RS grid point
!> \return position of that atom, r_l - s_l [bohr]
! **************************************************************************************************
   PURE FUNCTION grid_atom_position(bs_env, l) RESULT(position)
      TYPE(post_scf_bandstructure_type), INTENT(IN)      :: bs_env
      INTEGER, INTENT(IN)                                :: l
      REAL(KIND=dp)                                      :: position(3)

      position(:) = bs_env%ri_rs%grid_points(:, l) - bs_env%ri_rs%grid_point_offset(:, l)

   END FUNCTION grid_atom_position

! **************************************************************************************************
!> \brief Position of atom a in image cell R, as in evaluate_mu_rl_R and the integral blocks.
!> \param bs_env post-SCF environment: basis sets, cell, k-point meshes, RI-RS grid (ri_rs) and
!>        para_env
!> \param a index of the atom
!> \param cell integer cell vector R
!> \return position of the atom wrapped into the cell plus the lattice vector of R [bohr]
! **************************************************************************************************
   FUNCTION image_position(bs_env, a, cell) RESULT(position)
      TYPE(post_scf_bandstructure_type), INTENT(IN)      :: bs_env
      INTEGER, INTENT(IN)                                :: a, cell(3)
      REAL(KIND=dp)                                      :: position(3)

      position(:) = pbc(bs_env%ri_rs%particle_set(a)%r, bs_env%ri_rs%cell) + &
                    MATMUL(bs_env%hmat, REAL(cell, dp))

   END FUNCTION image_position

! **************************************************************************************************
!> \brief lattice(:, :, c) = Re Σ_q w_q values(q)* p(q, T_c), summed over all ranks, with the
!>        phases p of cell_to_k_transform; the transform F(q) = Σ_T p(q, T) F(T) then gives
!>        Re Σ_q w_q values(q)* dF(q) = Σ_T Σ lattice(T) dF(T) for real dF(T). The cells are
!>        distributed over the ranks in consecutive ranges (get_local_l_range); every rank receives
!>        the sum for its cells only.
!> \param bs_env post-SCF environment: basis sets, cell, k-point meshes, RI-RS grid (ri_rs) and
!>        para_env
!> \param values_q values(q) of the owned q points
!> \param owned_q indices of the owned q points; N_k + 1 is q = 0 on even k meshes
!> \param q_weights w_q of the owned q points
!> \param cells integer cell vectors T, indexed (3, cell)
!> \param lattice result for the cells of this rank, indexed as values_q with the cell as last index
!> \param first_cell lattice(:, :, k) belongs to cell first_cell + k - 1
! **************************************************************************************************
   SUBROUTINE q_to_lattice_adjoint(bs_env, values_q, owned_q, q_weights, cells, lattice, &
                                   first_cell)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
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
         CALL cell_phases_of_q(bs_env, owned_q, cells, phases)
         DO i_q = 1, SIZE(owned_q)
            DO i_cell = 1, n_cell
               lattice_all(:, :, i_cell) = lattice_all(:, :, i_cell) + &
                                           q_weights(i_q)* &
                                           REAL(CONJG(values_q(:, :, i_q))*phases(i_cell, i_q), dp)
            END DO
         END DO
      END IF
      ALLOCATE (counts(bs_env%para_env%num_pe))
      DO i_rank = 0, bs_env%para_env%num_pe - 1
         CALL get_local_l_range(n_cell, bs_env%para_env%num_pe, i_rank, low, high)
         counts(i_rank + 1) = SIZE(values_q, 1)*SIZE(values_q, 2)*MAX(0, high - low + 1)
      END DO
      CALL get_local_l_range(n_cell, bs_env%para_env%num_pe, bs_env%para_env%mepos, first_cell, &
                             last_cell)
      ALLOCATE (received(MAX(1, counts(bs_env%para_env%mepos + 1))))
      ! one column: the serial branch of sum_scatter copies only the first column of the send buffer
      lattice_cells(1:SIZE(lattice_all), 1:1) => lattice_all
      CALL bs_env%para_env%sum_scatter(lattice_cells, received, counts)
      ALLOCATE (lattice(SIZE(values_q, 1), SIZE(values_q, 2), MAX(0, last_cell - first_cell + 1)))
      lattice(:, :, :) = RESHAPE(received(1:SIZE(lattice)), SHAPE(lattice))

   END SUBROUTINE q_to_lattice_adjoint

! **************************************************************************************************
!> \brief Adds factor Σ_Δ Σ_ll' Ỹ_ll'(Δ) d(D_ll'(Δ)) for D_ll'(Δ) = (g_ll'(Δ))², g_ll'(Δ) =
!>        Σ_(R-R'=Δ) Σ_μ ϕ_μ^R(r_l) ϕ_μ^R'(r_l'), and dϕ_μ^R(r_l)/dR_X = (δ_X,A_l - δ_X,A_μ)
!>        ∇ϕ_μ^R(r_l), with Ỹ(Δ) = Re Σ_q w_q Y(q)* p(q,Δ). Like D_ll'(Δ) in the energy, the rows l
!>        are distributed over the ranks (get_local_l_range); every rank holds the AO values of its
!>        rows l, evaluates those of all rows l' for one image R' at a time and forms Ỹ(Δ) and g(Δ)
!>        of its rows for a batch of translations Δ whose size follows from the free memory.
!> \param bs_env post-SCF environment: basis sets, cell, k-point meshes, RI-RS grid (ri_rs) and
!>        para_env
!> \param active_cells image cells R with nonzero AO values on the grid
!> \param cells_D translations Δ = R - R' of D_ll'(Δ)
!> \param Y_rows Y(q) of the weighted q on the rows of this rank, see Y_q_on_owned_rows
!> \param weighted_q ascending indices of all q points with w_q > 0 (q_partner(q) >= q); N_k + 1 is
!>        q = 0 on even k meshes
!> \param q_partner index of -q of every q point
!> \param factor prefactor of the sum
!> \param dE_dR dE/dR_A of this rank, indexed (Cartesian direction, atom); the term is added
!> \param virial -dE/dε (CP2K convention of pv_virial) is added
! **************************************************************************************************
   SUBROUTINE forces_stress_from_D_llp(bs_env, active_cells, cells_D, Y_rows, weighted_q, &
                                       q_partner, factor, &
                                       dE_dR, virial)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: active_cells(:), cells_D(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: Y_rows(:)
      INTEGER, INTENT(IN)                                :: weighted_q(:), q_partner(:)
      REAL(KIND=dp), INTENT(IN)                          :: factor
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
      REAL(KIND=dp)                                      :: dE_dR_sum(3, bs_env%n_atom)

      CALL timeset(routineN, handle)

      n_grid = bs_env%ri_rs%n_grid_points
      CALL get_local_l_range(n_grid, bs_env%para_env%num_pe, bs_env%para_env%mepos, first_l, last_l)
      n_local = last_l - first_l + 1
      n_active_cells = SIZE(active_cells)
      n_translations = SIZE(cells_D, 2)
      ALLOCATE (cell_pair(n_active_cells, n_active_cells))
      CALL cell_lookup_table(cells_D, D_lookup, D_lower)
      DO i = 1, n_active_cells
         DO j = 1, n_active_cells
            cell_pair(i, j) = cell_lookup(D_lookup, D_lower, &
                                          bs_env%index_to_cell_3c(:, active_cells(i)) - &
                                          bs_env%index_to_cell_3c(:, active_cells(j)))
         END DO
      END DO
      DEALLOCATE (D_lookup)
      CALL ao_values_on_nonzero_rows(bs_env, active_cells, first_l, last_l, row_start, rows_of, &
                                     value_start, ao_values, ao_gradients)
      CALL weighted_cell_phases(bs_env, weighted_q, q_partner, cells_D, cell_phases)
      n_phase = SIZE(cell_phases, 1)
      dE_dR_sum(:, :) = 0.0_dp
      virial_sum(:, :) = 0.0_dp

      ! g(Δ) and Ỹ(Δ) of the rows of this rank for a batch of translations Δ
      CALL mp_mem_avail_per_rank_GB(bs_env%para_env, available_GB)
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
            CALL ao_values_on_nonzero_rows(bs_env, active_cells(j:j), 1, n_grid, row_start_j, &
                                           rows_of_j, value_start_j, ao_values_j)
            !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) &
            !$OMP SHARED(bs_env, n_active_cells, cell_pair, first_shift, last_shift, row_start, &
            !$OMP        rows_of, &
            !$OMP        value_start, ao_values, row_start_j, rows_of_j, value_start_j, &
            !$OMP        ao_values_j, first_l, g_lattice, j) &
            !$OMP PRIVATE(A, i, i_shift, i_batch, k, k_j, l, l_local, n_ao, n_own, n_rows_j, &
            !$OMP        g_block)
            DO i = 1, n_active_cells
               i_shift = cell_pair(i, j)
               IF (i_shift < first_shift .OR. i_shift > last_shift) CYCLE
               i_batch = i_shift - first_shift + 1
               DO a = 1, bs_env%n_atom
                  n_ao = bs_env%i_ao_end_from_atom(a) - bs_env%i_ao_start_from_atom(a) + 1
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
            CALL ao_values_on_nonzero_rows(bs_env, active_cells(j:j), 1, n_grid, row_start_j, &
                                           rows_of_j, value_start_j, ao_values_j, ao_gradients_j)
            !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) &
            !$OMP SHARED(bs_env, active_cells, n_active_cells, cell_pair, first_shift, last_shift, &
            !$OMP        row_start, rows_of, value_start, ao_values, ao_gradients, row_start_j, &
            !$OMP        rows_of_j, value_start_j, ao_values_j, ao_gradients_j, first_l, &
            !$OMP        g_lattice, factor, j) &
            !$OMP PRIVATE(A, atom_l, i, i_shift, i_batch, k, k_j, l, l_local, n_ao, n_own, &
            !$OMP        n_rows_j, &
            !$OMP         first_i, first_j, g_block, position_i, position_j, T_first, T_second, &
            !$OMP         term) &
            !$OMP REDUCTION(+:dE_dR_sum, virial_sum)
            DO i = 1, n_active_cells
               i_shift = cell_pair(i, j)
               IF (i_shift < first_shift .OR. i_shift > last_shift) CYCLE
               i_batch = i_shift - first_shift + 1
               DO a = 1, bs_env%n_atom
                  n_ao = bs_env%i_ao_end_from_atom(a) - bs_env%i_ao_start_from_atom(a) + 1
                  n_own = next_row_start(row_start, a, i) - row_start(a, i)
                  n_rows_j = next_row_start(row_start_j, a, 1) - row_start_j(a, 1)
                  IF (n_own == 0 .OR. n_rows_j == 0) CYCLE
                  first_i = value_start(a, i)
                  first_j = value_start_j(a, 1)
                  position_i(:) = image_position(bs_env, a, &
                                                 bs_env%index_to_cell_3c(:, active_cells(i)))
                  position_j(:) = image_position(bs_env, a, &
                                                 bs_env%index_to_cell_3c(:, active_cells(j)))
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
                     atom_l = bs_env%ri_rs%grid_point_atom(l)
                     term(:) = factor*MATMUL(ao_gradients(:, first_i + (k - 1)*n_ao + 1: &
                                                          first_i + k*n_ao), T_first(:, k))
                     dE_dR_sum(:, atom_l) = dE_dR_sum(:, atom_l) + term
                     dE_dR_sum(:, a) = dE_dR_sum(:, a) - term
                     CALL add_virial(virial_sum, term, grid_atom_position(bs_env, l) - position_i)
                  END DO
                  DO k = 1, n_rows_j
                     l = rows_of_j(row_start_j(a, 1) + k - 1)
                     atom_l = bs_env%ri_rs%grid_point_atom(l)
                     term(:) = factor*MATMUL(ao_gradients_j(:, first_j + (k - 1)*n_ao + 1: &
                                                            first_j + k*n_ao), T_second(:, k))
                     dE_dR_sum(:, atom_l) = dE_dR_sum(:, atom_l) + term
                     dE_dR_sum(:, a) = dE_dR_sum(:, a) - term
                     CALL add_virial(virial_sum, term, grid_atom_position(bs_env, l) - position_j)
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
!> \brief Adds factor Σ_T Σ_lP N_k B_lP(T) d(d_lP(T)) for d_lP(T) = Σ_(μR νS) ϕ_μ^R(r_l) ϕ_ν^S(r_l)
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
!> \param bs_env post-SCF environment: basis sets, cell, k-point meshes, RI-RS grid (ri_rs) and
!>        para_env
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
!> \param owned_q indices of the q points of B_lP_q, in their order; N_k + 1 is q = 0 on even k
!>        meshes
!> \param weighted_q ascending indices of all q points with w_q > 0 (q_partner(q) >= q); N_k + 1 is
!>        q = 0 on even k meshes
!> \param q_partner index of -q of every q point
!> \param factor prefactor of the sum
!> \param dE_dR dE/dR_A of this rank, indexed (Cartesian direction, atom); the term is added
!> \param virial -dE/dε (CP2K convention of pv_virial) is added
! **************************************************************************************************
   SUBROUTINE forces_stress_from_d_lP_analytic(bs_env, active_cells, row_start, rows_of, &
                                               value_start, &
                                               ao_values, ao_gradients, cells_d, B_lP_q, owned_q, &
                                               weighted_q, q_partner, factor, dE_dR, virial)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: active_cells(:), row_start(:, :), &
                                                            rows_of(:), value_start(:, :)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: ao_values(:), ao_gradients(:, :)
      INTEGER, INTENT(IN)                                :: cells_d(:, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(INOUT)       :: B_lP_q(:, :, :)
      INTEGER, INTENT(IN)                                :: owned_q(:), weighted_q(:), q_partner(:)
      REAL(KIND=dp), INTENT(IN)                          :: factor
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
      TYPE(gw_3c_ctx_type)                               :: integral_context
      TYPE(gw_3c_ws_type), ALLOCATABLE                   :: derivative_workspace(:), &
                                                            integral_workspace(:)
      TYPE(space_group_type)                             :: space_group

      CALL timeset(routineN, handle)

      CPASSERT(ALLOCATED(bs_env%gwkp_env%d_lP_derivative_blocks))
      CALL compute_d_lP_cutoffs(bs_env, cutoffs)
      ! ALLOCATE with SOURCE= of a vector-subscripted section gives lower bounds 0 with gfortran 14
      n_active_cells = SIZE(active_cells)
      ALLOCATE (cells_active(3, n_active_cells))
      cells_active(:, :) = bs_env%index_to_cell_3c(:, active_cells)
      CALL cell_lookup_table(cells_active, active_lookup, active_lower)
      CALL cell_lookup_table(cells_d, d_lookup, d_lower)
      ! S' = S - R between image cells, T' = T - R from an image cell to a cell of d(T)
      CALL cell_differences(cells_active, cells_active, shifts_nu)
      CALL cell_lookup_table(shifts_nu, nu_lookup, nu_lower)
      CALL cell_differences(cells_d, cells_active, shifts_P)
      n_shifts_nu = SIZE(shifts_nu, 2)
      n_shifts_P = SIZE(shifts_P, 2)
      CALL crystal_space_group(bs_env, cells_d, space_group)
      CALL weighted_cell_phases(bs_env, weighted_q, q_partner, cells_d, cell_phases)
      CALL cells_with_equal_phases(cell_phases, phase_class, class_phases)
      DEALLOCATE (cell_phases)
      n_grid = bs_env%ri_rs%n_grid_points

      ! Pairs (a 0, b S') on every rank, with their segments: the image cells (i, j) of a and b with
      ! shared grid rows and the sphere around these rows, shifted by -R_i into the frame of the
      ! pair. The pairs of this rank list the blocks (c, T') whose RI centre lies within the d_lP
      ! cutoff of a segment sphere.
      n_pairs = bs_env%n_atom**2*n_shifts_nu
      ALLOCATE (pairs(n_pairs))
      !$OMP PARALLEL DEFAULT(NONE) SHARED(bs_env, cells_active, active_lookup, active_lower, &
      !$OMP        shifts_nu, shifts_P, row_start, rows_of, n_active_cells, n_grid, n_pairs, &
      !$OMP        n_shifts_nu, n_shifts_P, pairs, cutoffs) PRIVATE(A, b, c, i, i_pair, i_shift_P, &
      !$OMP        j, n_block, n_rows, n_segments, position_a, position_b, segment_image, &
      !$OMP        segment_n_rows, segment_center, segment_radius, block_list, center, &
      !$OMP        pair_center, pair_radius, l, row)
      ALLOCATE (position_a(n_grid), position_b(n_grid), segment_image(2, n_active_cells), &
                segment_n_rows(n_active_cells), segment_center(3, n_active_cells), &
                segment_radius(n_active_cells), block_list(4, bs_env%n_atom*n_shifts_P))
      !$OMP DO SCHEDULE(DYNAMIC)
      DO i_pair = 1, n_pairs
         a = (i_pair - 1)/(bs_env%n_atom*n_shifts_nu) + 1
         b = MODULO((i_pair - 1)/n_shifts_nu, bs_env%n_atom) + 1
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
               center(:) = center + bs_env%ri_rs%grid_points(:, row)
            END DO
            center(:) = center/REAL(n_rows, dp)
            segment_radius(n_segments) = 0.0_dp
            DO l = 1, n_rows
               row = rows_of(row_start(a, i) + position_a(l) - 1)
               segment_radius(n_segments) = MAX(segment_radius(n_segments), &
                                                NORM2(center - bs_env%ri_rs%grid_points(:, row)))
            END DO
            segment_center(:, n_segments) = center - &
                                            MATMUL(bs_env%hmat, REAL(cells_active(:, i), dp))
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
         IF (MODULO(i_pair, bs_env%para_env%num_pe) /= bs_env%para_env%mepos) CYCLE
         pair_center(:) = SUM(segment_center(:, 1:n_segments), DIM=2)/REAL(n_segments, dp)
         pair_radius = MAXVAL(NORM2(segment_center(:, 1:n_segments) - &
                                    SPREAD(pair_center, 2, n_segments), DIM=1) + &
                              segment_radius(1:n_segments))
         n_block = 0
         DO c = 1, bs_env%n_atom
            DO i_shift_P = 1, n_shifts_P
               center(:) = image_position(bs_env, c, shifts_P(:, i_shift_P))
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
      CALL unique_blocks_of_rank(bs_env, space_group, pairs, unique_block_indices)
      ALLOCATE (flops(SIZE(unique_block_indices)))
      ! Only the blocks above the bound of the analytic d_lP, owned by the same rank there: both
      ! lists are sorted, so one pass through both marks them
      ALLOCATE (is_derivative_block(SIZE(unique_block_indices)))
      is_derivative_block(:) = .FALSE.
      j = 1
      DO i = 1, SIZE(unique_block_indices)
         DO WHILE (j <= SIZE(bs_env%gwkp_env%d_lP_derivative_blocks))
            IF (bs_env%gwkp_env%d_lP_derivative_blocks(j) >= unique_block_indices(i)) EXIT
            j = j + 1
         END DO
         IF (j > SIZE(bs_env%gwkp_env%d_lP_derivative_blocks)) EXIT
         is_derivative_block(i) = &
            bs_env%gwkp_env%d_lP_derivative_blocks(j) == unique_block_indices(i)
      END DO
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) SHARED(bs_env, space_group, &
      !$OMP        unique_block_indices, flops, pairs, nu_lookup, nu_lower, n_shifts_nu, &
      !$OMP        cells_active, d_lookup, d_lower, cutoffs, is_derivative_block) &
      !$OMP        PRIVATE(i, block, n_rows_orbit)
      DO i = 1, SIZE(unique_block_indices)
         flops(i) = 0.0_dp
         IF (.NOT. is_derivative_block(i)) CYCLE
         n_rows_orbit = estimated_rows_of_orbit(bs_env, space_group, unique_block_indices(i), &
                                                pairs, nu_lookup, nu_lower, n_shifts_nu, &
                                                cells_active, d_lookup, d_lower, cutoffs)
         block = decoded_block(space_group, unique_block_indices(i))
         IF (n_rows_orbit > 0) flops(i) = block_flops(bs_env, block(1), block(2), n_rows_orbit)
      END DO
      !$OMP END PARALLEL DO
      DEALLOCATE (is_derivative_block)
      ! A column of B(T) of all rows and of the cells with different phases, the rotation buffer of
      ! every thread (three n_ao(a) n_ao(b) per column) and the chunks of B(q) summed over the ranks
      column_GB = 8.0_dp*REAL(SIZE(class_phases, 2), dp)*REAL(n_grid, dp)/1.0E9_dp
      max_ao_per_atom = MAXVAL(bs_env%i_ao_end_from_atom - bs_env%i_ao_start_from_atom + 1)
      rotation_buffer_GB = 3.0_dp*8.0_dp*REAL(max_ao_per_atom, dp)**2/1.0E9_dp
      CALL rank_group_size_for_ri_columns(bs_env, space_group, unique_block_indices, flops, &
                                          column_GB, rotation_buffer_GB, B_lattice_share, .TRUE., &
                                          n_ranks_per_rank_group, kind_flops)
      rank_in_rank_group = MODULO(bs_env%para_env%mepos, n_ranks_per_rank_group)
      CALL reference_ri_sets_of_rank_in_group(bs_env, n_ranks_per_rank_group, rank_in_rank_group, &
                                              kind_flops, own_sets, own_functions, col_offset, &
                                              set_share)
      ! N_k B_lp(T) = Re Σ_m w_m B_lp(q_m)* p_m(T) of every row l and of the cells T with
      ! different phases is formed once for all blocks: the time of the blocks does not grow with
      ! the k mesh
      CALL B_lattice_of_own_ri_columns(bs_env, B_lP_q, owned_q, weighted_q, class_phases, &
                                       n_ranks_per_rank_group, rank_in_rank_group, kind_flops, &
                                       B_lattice)
      DEALLOCATE (B_lP_q, class_phases)
      IF (bs_env%unit_nr > 0) WRITE (bs_env%unit_nr, '(T2,A,T72,I9)') &
         'RPA forces: ranks per rank group holding B(q) of all q:', n_ranks_per_rank_group
      CALL unique_blocks_of_rank_group(bs_env, space_group, n_ranks_per_rank_group, &
                                       unique_block_indices, flops, owned_unique_block_indices, &
                                       positions_in_rank_group, largest_first)
      n_owned_unique_blocks = SIZE(owned_unique_block_indices)
      DEALLOCATE (unique_block_indices, flops)

      CALL gw_3c_ctx_create(integral_context, bs_env, bs_env%ri_metric, &
                            basis_j=bs_env%basis_set_AO, basis_k=bs_env%basis_set_AO, &
                            basis_i=bs_env%basis_set_RI)
      ALLOCATE (integral_workspace(0:omp_get_max_threads() - 1), &
                derivative_workspace(0:omp_get_max_threads() - 1))
      !$OMP PARALLEL DEFAULT(NONE) SHARED(integral_context, integral_workspace, &
      !$OMP        derivative_workspace)
      CALL gw_3c_ws_create(integral_workspace(omp_get_thread_num()), integral_context)
      CALL gw_3c_ws_create(derivative_workspace(omp_get_thread_num()), integral_context, &
                           derivative_order=1)
      !$OMP END PARALLEL
      ALLOCATE (dE_dR_thread(3, bs_env%n_atom, 0:omp_get_max_threads() - 1), &
                virial_thread(3, 3, 0:omp_get_max_threads() - 1))
      ! Σ_l ϕ'_μ(r_l) ϕ'_ν(r_l) B'_lp(T) of a block in the frame of its unique block, per thread
      ALLOCATE (pair_weight_buffer(MAXVAL(bs_env%i_ao_end_from_atom - &
                                          bs_env%i_ao_start_from_atom + 1)**2* &
                                   MAXVAL(col_offset(2:) - col_offset(:bs_env%n_atom)), &
                                   0:omp_get_max_threads() - 1))
      dE_dR_thread(:, :, :) = 0.0_dp
      virial_thread(:, :, :) = 0.0_dp
      threshold = screening_fraction_derivative*d_lP_integration_accuracy(bs_env)
      ! Largest AO value or AO gradient of every row of every image (a, R_i)
      ALLOCATE (row_max(SIZE(rows_of)))
      !$OMP PARALLEL DO DEFAULT(NONE) COLLAPSE(2) SCHEDULE(DYNAMIC) SHARED(bs_env, n_active_cells, &
      !$OMP        row_start, value_start, ao_values, ao_gradients, row_max) PRIVATE(A, i, j, &
      !$OMP        n_ao, value_offset)
      DO i = 1, n_active_cells
         DO a = 1, bs_env%n_atom
            n_ao = bs_env%i_ao_end_from_atom(a) - bs_env%i_ao_start_from_atom(a) + 1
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
      IF (bs_env%unit_nr > 0) THEN
         WRITE (bs_env%unit_nr, '(T2,A,T72,I9)') 'd_lP derivative space-group operations:', &
            space_group%n_op
         WRITE (bs_env%unit_nr, &
                '(T2,A,T72,I9)') 'd_lP derivative symmetry-unique blocks of rank 0:', &
            n_owned_unique_blocks
      END IF
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) SHARED(bs_env, space_group, &
      !$OMP        owned_unique_block_indices, n_owned_unique_blocks, integral_context, &
      !$OMP        integral_workspace, derivative_workspace, pairs, nu_lookup, nu_lower, &
      !$OMP        n_shifts_nu, cells_active, d_lookup, d_lower, row_start, rows_of, value_start, &
      !$OMP        row_max, ao_values, ao_gradients, B_lattice, phase_class, own_sets, set_share, &
      !$OMP        col_offset, cutoffs, threshold, factor, dE_dR_thread, virial_thread, n_done, &
      !$OMP        next_progress, start_time, positions_in_rank_group, largest_first, &
      !$OMP        pair_weight_buffer) PRIVATE(i, i_unique_block, n_done_now, thread)
      DO i = 1, n_owned_unique_blocks
         i_unique_block = largest_first(i)
         thread = omp_get_thread_num()
         CALL add_forces_stress_of_orbit(bs_env, space_group, &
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
                                         col_offset, cutoffs, threshold, factor, &
                                         pair_weight_buffer, &
                                         dE_dR_thread, virial_thread)
         !$OMP ATOMIC CAPTURE
         n_done = n_done + 1
         n_done_now = n_done
         !$OMP END ATOMIC
         IF (thread == 0 .AND. bs_env%unit_nr > 0) THEN
            CALL write_ri_rs_progress(bs_env%unit_nr, 'd_lP derivative orbits (rank 0)', &
                                      n_done_now, &
                                      INT(n_owned_unique_blocks, int_8), next_progress, start_time)
         END IF
      END DO
      !$OMP END PARALLEL DO
      CALL write_ri_rs_progress(bs_env%unit_nr, 'd_lP derivative orbits (rank 0)', &
                                INT(n_owned_unique_blocks, int_8), &
                                INT(n_owned_unique_blocks, int_8), next_progress, start_time)
      dE_dR(:, :) = dE_dR + SUM(dE_dR_thread, DIM=3)
      virial(:, :) = virial + SUM(virial_thread, DIM=3)
      !$OMP PARALLEL DEFAULT(NONE) SHARED(integral_workspace, derivative_workspace)
      CALL gw_3c_ws_release(integral_workspace(omp_get_thread_num()))
      CALL gw_3c_ws_release(derivative_workspace(omp_get_thread_num()))
      !$OMP END PARALLEL
      CALL gw_3c_ctx_release(integral_context)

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
      INTEGER, DIMENSION(3)                              :: cell, lower, upper

      lower = MINVAL(cells_T, DIM=2) - MAXVAL(cells_R, DIM=2)
      upper = MAXVAL(cells_T, DIM=2) - MINVAL(cells_R, DIM=2)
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

      lower = MINVAL(cells, DIM=2)
      upper = MAXVAL(cells, DIM=2)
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
!> \param bs_env post-SCF environment: basis sets, cell, k-point meshes, RI-RS grid (ri_rs) and
!>        para_env
!> \param atom_of_ao atom index of every AO μ
! **************************************************************************************************
   SUBROUTINE ao_atoms(bs_env, atom_of_ao)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: atom_of_ao(:)

      INTEGER                                            :: atom_mu

      ALLOCATE (atom_of_ao(bs_env%n_ao))
      DO atom_mu = 1, bs_env%n_atom
         atom_of_ao(bs_env%i_ao_start_from_atom(atom_mu):bs_env%i_ao_end_from_atom(atom_mu)) = &
            atom_mu
      END DO

   END SUBROUTINE ao_atoms

! **************************************************************************************************
!> \brief All blocks (a 0, b S'|c T') in the orbit of one symmetry-unique block (the blocks g(unique
!>        block) and their exchange a <-> b for all operations g): the integrals and their
!>        derivatives are computed once for the unique block in the reference RI sets of this rank;
!>        every block of the orbit is one OpenMP task (add_forces_stress_of_orbit_block), so that
!>        the threads of the rank share the blocks of a large orbit.
!> \param bs_env post-SCF environment: basis sets, cell, k-point meshes, RI-RS grid (ri_rs) and
!>        para_env
!> \param space_group space group of the crystal (crystal_space_group)
!> \param unique_block_index packed index of the symmetry-unique block (unique_block)
!> \param position_in_rank_group position of the block in its rank group, in [0, 1)
!>        (unique_blocks_of_rank_group)
!> \param integral_context context of the three-centre integrals (μ ν|p) in the reference RI basis
!>        (gw_3c_ctx_create)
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
!> \param factor prefactor of the sum
!> \param pair_weight_buffer work space of every thread for Σ_l ϕ'_μ(r_l) ϕ'_ν(r_l) B'_lp(T) of a
!>        block
!> \param dE_dR_thread dE/dR_A of every thread of the rank, indexed (direction, atom, thread)
!> \param virial_thread virial of every thread of the rank
! **************************************************************************************************
   SUBROUTINE add_forces_stress_of_orbit(bs_env, space_group, unique_block_index, &
                                         position_in_rank_group, &
                                         integral_context, integral_workspace, &
                                         derivative_workspace, &
                                         pairs, nu_lookup, nu_lower, n_shifts_nu, cells_active, &
                                         d_lookup, &
                                         d_lower, row_start, rows_of, value_start, row_max, &
                                         ao_values, &
                                         ao_gradients, B_lattice, phase_class, own_sets, &
                                         set_share, &
                                         col_offset, cutoffs, threshold, factor, &
                                         pair_weight_buffer, &
                                         dE_dR_thread, virial_thread)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(space_group_type), INTENT(IN)                 :: space_group
      INTEGER(KIND=int_8), INTENT(IN)                    :: unique_block_index
      REAL(KIND=dp), INTENT(IN)                          :: position_in_rank_group
      TYPE(gw_3c_ctx_type), INTENT(IN)                   :: integral_context
      TYPE(gw_3c_ws_type), INTENT(INOUT)                 :: integral_workspace, derivative_workspace
      TYPE(analytic_pair_type), INTENT(IN)               :: pairs(:)
      INTEGER, INTENT(IN) :: nu_lookup(:, :, :), nu_lower(3), n_shifts_nu, cells_active(:, :), &
         d_lookup(:, :, :), d_lower(3), row_start(:, :), rows_of(:), value_start(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: row_max(:)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: ao_values(:), ao_gradients(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: B_lattice(:, :, :)
      INTEGER, INTENT(IN)                                :: phase_class(:), own_sets(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: set_share(:, :)
      INTEGER, INTENT(IN)                                :: col_offset(:)
      REAL(KIND=dp), INTENT(IN)                          :: cutoffs(:), threshold, factor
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

      unique = decoded_block(space_group, unique_block_index)
      ! A space-group operation maps the RI atom onto an atom of the same kind, with the same sets
      ! of this rank
      CALL reference_ri_sets_of_block(bs_env%basis_set_RI(bs_env%ri_rs%particle_set(unique(6))% &
                                                          atomic_kind%kind_number)%gto_basis_set, &
                                      own_sets(:, unique(6)), set_share(:, unique(6)), &
                                      position_in_rank_group, block_sets, block_functions, &
                                      first_column)
      IF (block_sets(1) > block_sets(2)) RETURN
      ALLOCATE (unique_integrals(bs_env%i_ao_end_from_atom(unique(1)) - &
                                 bs_env%i_ao_start_from_atom(unique(1)) + 1, &
                                 bs_env%i_ao_end_from_atom(unique(2)) - &
                                 bs_env%i_ao_start_from_atom(unique(2)) + 1, &
                                 block_functions(2) - block_functions(1) + 1))
      ALLOCATE (unique_der_a(SIZE(unique_integrals, 1), SIZE(unique_integrals, 2), &
                             SIZE(unique_integrals, 3), 3), &
                unique_der_b(SIZE(unique_integrals, 1), SIZE(unique_integrals, 2), &
                             SIZE(unique_integrals, 3), 3))
      unique_integrals = 0.0_dp
      CALL build_3c_integral_block_ctx(unique_integrals, integral_context, integral_workspace, &
                                       unique(1), unique(2), unique(6), [0, 0, 0], unique(3:5), &
                                       unique(7:9), i_offset=1 - block_functions(1), &
                                       screened=screened, i_sets=block_sets)
      IF (screened) RETURN
      CALL build_3c_derivative_block_ctx(unique_der_a, unique_der_b, integral_context, &
                                         derivative_workspace, unique(1), unique(2), unique(6), &
                                         [0, 0, 0], unique(3:5), unique(7:9), block_sets)
      block_max = MAX(MAXVAL(ABS(unique_integrals)), MAXVAL(ABS(unique_der_a)), &
                      MAXVAL(ABS(unique_der_b)))
      ! Bound of the integrals and derivatives of a product ϕ_μ ϕ_ν in every block of the orbit: the
      ! norm over the functions of the two AO l blocks, all p and all components does not change
      ! under the rotation
      ALLOCATE (squares, &
                SOURCE=SUM(unique_integrals**2, DIM=3) + SUM(SUM(unique_der_a**2, DIM=4), DIM=3) + &
                SUM(SUM(unique_der_b**2, DIM=4), DIM=3))
      ALLOCATE (pair_bound(SIZE(squares, 1), SIZE(squares, 2)))
      ASSOCIATE (basis_a => bs_env%basis_set_AO(bs_env%ri_rs%particle_set(unique(1))% &
                                                atomic_kind%kind_number)%gto_basis_set, &
                 basis_b => bs_env%basis_set_AO(bs_env%ri_rs%particle_set(unique(2))% &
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

      CALL distinct_orbit_blocks(space_group, unique_block_index, n_orbit_blocks, orbit_block)
      DO i_orbit_block = 1, n_orbit_blocks
         !$OMP TASK DEFAULT(NONE) FIRSTPRIVATE(i_orbit_block) SHARED(bs_env, space_group, &
         !$OMP        unique_block_index, orbit_block, pairs, nu_lookup, nu_lower, n_shifts_nu, &
         !$OMP        cells_active, d_lookup, d_lower, row_start, rows_of, value_start, row_max, &
         !$OMP        ao_values, ao_gradients, B_lattice, phase_class, col_offset, first_column, &
         !$OMP        block_sets, unique_integrals, unique_der_a, unique_der_b, block_max, &
         !$OMP        pair_bound, cutoffs, threshold, factor, pair_weight_buffer, dE_dR_thread, &
         !$OMP        virial_thread)
         CALL add_forces_stress_of_orbit_block(bs_env, space_group, unique_block_index, &
                                               orbit_block(:, i_orbit_block), pairs, nu_lookup, &
                                               nu_lower, &
                                               n_shifts_nu, cells_active, d_lookup, d_lower, &
                                               row_start, &
                                               rows_of, value_start, row_max, ao_values, &
                                               ao_gradients, &
                                               B_lattice, phase_class, col_offset, first_column, &
                                               block_sets, unique_integrals, unique_der_a, &
                                               unique_der_b, &
                                               block_max, pair_bound, cutoffs, threshold, factor, &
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
!> \param bs_env post-SCF environment: basis sets, cell, k-point meshes, RI-RS grid (ri_rs) and
!>        para_env
!> \param space_group space group of the crystal (crystal_space_group)
!> \param unique_block_index packed index of the symmetry-unique block (unique_block)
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
!> \param factor prefactor of the sum
!> \param pair_weight work space of the executing thread: Σ_l ϕ'_μ(r_l) ϕ'_ν(r_l) B'_lp(T) of the
!>        block in the frame of the unique block
!> \param dE_dR dE/dR_A of the executing thread, indexed (Cartesian direction, atom); the terms
!>        are added
!> \param virial virial of the executing thread, -dE/dε (CP2K convention of pv_virial); the terms
!>        are added
! **************************************************************************************************
   SUBROUTINE add_forces_stress_of_orbit_block(bs_env, space_group, unique_block_index, block, &
                                               pairs, &
                                               nu_lookup, nu_lower, n_shifts_nu, cells_active, &
                                               d_lookup, &
                                               d_lower, row_start, rows_of, value_start, row_max, &
                                               ao_values, ao_gradients, B_lattice, phase_class, &
                                               col_offset, first_column, block_sets, &
                                               unique_integrals, &
                                               unique_der_a, unique_der_b, block_max, pair_bound, &
                                               cutoffs, &
                                               threshold, factor, pair_weight, dE_dR, virial)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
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
                                                            threshold, factor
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
      i_pair = ((block(1) - 1)*bs_env%n_atom + block(2) - 1)*n_shifts_nu + i_shift_nu
      CALL block_rows_within_cutoff(bs_env, pairs(i_pair), c, block(7:9), cells_active, d_lookup, &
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
      CALL unique_block(space_group, block, unique_index_of_block, i_operation)
      CPASSERT(unique_index_of_block == unique_block_index)

      ! Terms with the derivatives of the AO values, and Σ_l ϕ'_μ(r_l) ϕ'_ν(r_l) B'_lp(T) of the
      ! block
      CALL add_forces_stress_of_block_ao_values(bs_env, space_group, i_operation, pairs(i_pair), &
                                                c, &
                                                block_sets, integrals_flat, pair_bound, &
                                                selected_rows, &
                                                n_selected_rows, cells_active, value_start, &
                                                ao_values, &
                                                ao_gradients, B_lattice, phase_class, &
                                                col_offset(c) + first_column - 1, n_p, threshold, &
                                                factor, &
                                                dE_dR, virial, pair_weight(1:n))

      ! Σ_l ϕ'_μ(r_l) ϕ'_ν(r_l) B'_lp(T) contracted with the derivatives of the integrals with
      ! respect to the two AO centres of the unique block, which are those of a and b for
      ! i_operation > 0 and of b and a for i_operation < 0; the three components rotate with the
      ! operation.
      DO i_dir = 1, 3
         term_first(i_dir) = factor* &
                             DOT_PRODUCT(pair_weight(1:n), der_a_flat((i_dir - 1)*n + 1:i_dir*n))
         term_second(i_dir) = factor* &
                              DOT_PRODUCT(pair_weight(1:n), der_b_flat((i_dir - 1)*n + 1:i_dir*n))
      END DO
      rotation(:, :) = MATMUL(bs_env%ri_rs%cell%hmat, &
                              MATMUL(REAL(space_group%frac_rot(:, :, ABS(i_operation)), dp), &
                                     bs_env%ri_rs%cell%h_inv))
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
                      image_position(bs_env, a, [0, 0, 0]) - image_position(bs_env, c, block(7:9)))
      CALL add_virial(virial, term_b, image_position(bs_env, b, pairs(i_pair)%cell) - &
                      image_position(bs_env, c, block(7:9)))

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
!> \param bs_env post-SCF environment: basis sets, cell, k-point meshes, RI-RS grid (ri_rs) and
!>        para_env
!> \param space_group space group of the crystal (crystal_space_group)
!> \param i_operation operation that maps the unique block onto this block (unique_block); its index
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
!> \param factor prefactor of the sum
!> \param dE_dR dE/dR_A of the executing thread, indexed (Cartesian direction, atom); the terms
!>        are added
!> \param virial virial of the executing thread, -dE/dε (CP2K convention of pv_virial); the terms
!>        are added
!> \param pair_weight Σ_l ϕ'_μ'(r_l) ϕ'_ν'(r_l) B'_lp'(T), indexed (μ' ν', p')
! **************************************************************************************************
   SUBROUTINE add_forces_stress_of_block_ao_values(bs_env, space_group, i_operation, pair, c, &
                                                   block_sets, &
                                                   integrals, pair_bound, selected_rows, &
                                                   n_selected_rows, &
                                                   cells_active, value_start, ao_values, &
                                                   ao_gradients, &
                                                   B_lattice, phase_class, columns_before, n_ref, &
                                                   threshold, factor, dE_dR, virial, pair_weight)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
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
      REAL(KIND=dp), INTENT(IN)                          :: threshold, factor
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
      n_mu = bs_env%i_ao_end_from_atom(a) - bs_env%i_ao_start_from_atom(a) + 1
      n_nu = bs_env%i_ao_end_from_atom(b) - bs_env%i_ao_start_from_atom(b) + 1
      n_ab = n_mu*n_nu
      IF (i_operation > 0) THEN
         atom_1 = a
         atom_2 = b
      ELSE
         atom_1 = b
         atom_2 = a
      END IF
      n_u1 = bs_env%i_ao_end_from_atom(atom_1) - bs_env%i_ao_start_from_atom(atom_1) + 1
      n_u2 = bs_env%i_ao_end_from_atom(atom_2) - bs_env%i_ao_start_from_atom(atom_2) + 1
      CPASSERT(SIZE(integrals) == n_ab*n_ref)
      block_columns(1:n_ab, 1:n_ref) => integrals(1:n_ab*n_ref)
      weight(1:n_ab, 1:n_ref) => pair_weight(1:n_ab*n_ref)
      weight(:, :) = 0.0_dp
      basis_1 => bs_env%basis_set_AO(bs_env%ri_rs%particle_set(atom_1)%atomic_kind%kind_number)% &
                 gto_basis_set
      basis_2 => bs_env%basis_set_AO(bs_env%ri_rs%particle_set(atom_2)%atomic_kind%kind_number)% &
                 gto_basis_set
      basis_c => bs_env%basis_set_RI(bs_env%ri_rs%particle_set(c)%atomic_kind%kind_number)% &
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
                  term_a(:) = factor*term_1
                  term_b(:) = factor*term_2
               ELSE
                  term_a(:) = factor*term_2
                  term_b(:) = factor*term_1
               END IF
               atom_l = bs_env%ri_rs%grid_point_atom(l)
               dE_dR(:, atom_l) = dE_dR(:, atom_l) + term_a + term_b
               dE_dR(:, a) = dE_dR(:, a) - term_a
               dE_dR(:, b) = dE_dR(:, b) - term_b
               CALL add_virial(virial, term_a, &
                               grid_atom_position(bs_env, l) - &
                               image_position(bs_env, a, cells_active(:, i)))
               CALL add_virial(virial, term_b, &
                               grid_atom_position(bs_env, l) - &
                               image_position(bs_env, b, cells_active(:, j)))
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
!> \param bs_env post-SCF environment: basis sets, cell, k-point meshes, RI-RS grid (ri_rs) and
!>        para_env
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
   SUBROUTINE block_rows_within_cutoff(bs_env, pair, c, cell_T, cells_active, d_lookup, d_lower, &
                                       row_start, rows_of, cutoffs, selected_rows, n_selected_rows)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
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
      center(:) = image_position(bs_env, c, cell_T)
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
         center_i(:) = center + MATMUL(bs_env%hmat, REAL(cells_active(:, i), dp))
         DO i_row = 1, n_rows
            l = rows_of(row_start(pair%atom_a, i) + position_a(i_row) - 1)
            IF (.NOT. inside) THEN
               IF (SUM((bs_env%ri_rs%grid_points(:, l) - center_i)**2) > cutoffs(c)**2) CYCLE
            END IF
            n_selected_rows = n_selected_rows + 1
            selected_rows(:, n_selected_rows) = [l, i_segment, i_T, position_a(i_row), &
                                                 position_b(i_row)]
         END DO
      END DO

   END SUBROUTINE block_rows_within_cutoff

! **************************************************************************************************
!> \brief Y(q) = B(q) Z(q)ᴴ + η diag(Re(B Zᴴ)_ll) of the q with w_q > 0, distributed over the ranks
!>        by the rows l of get_local_l_range as D_ll'(R) in the energy. In rounds of one q per rank,
!>        the owner of q forms the rows of one rank after the other and sends them in messages of
!>        at most message_chunk_GB; only the rows of this rank are kept for all these q.
!> \param bs_env post-SCF environment: basis sets, cell, k-point meshes, RI-RS grid (ri_rs) and
!>        para_env
!> \param B_lP_q B(q) of the q points owned in para_env, MOD(q,P)
!> \param Z_lP_q Z(q) of the same q points
!> \param owned_q indices of the q points of B_lP_q and Z_lP_q, in their order
!> \param weighted_q q points with w_q > 0
!> \param Y_rows Re Y_ll'(q_m) in column 2m - 1 and Im Y_ll'(q_m) in column 2m of a matrix with
!>        leading dimension n_grid times the number of rows of this rank, l' fastest
! **************************************************************************************************
   SUBROUTINE Y_q_on_owned_rows(bs_env, B_lP_q, Z_lP_q, owned_q, weighted_q, Y_rows)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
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

      n_grid = bs_env%ri_rs%n_grid_points
      num_pe = bs_env%para_env%num_pe
      CALL get_local_l_range(n_grid, num_pe, bs_env%para_env%mepos, first_l, last_l)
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
            m = sent_q(i_round, bs_env%para_env%mepos)
            IF (m > 0) THEN
               i_q = FINDLOC(owned_q, weighted_q(m), DIM=1)
               offset = 0
               DO i_rank = 0, num_pe - 1
                  CALL get_local_l_range(n_grid, num_pe, i_rank, low, high)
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
                                                bs_env%ri_rs%tikhonov* &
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
            CALL bs_env%para_env%alltoall(send_buffer, send_counts, send_displs, recv_buffer, &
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
!>        rank group holds B(T) once. B(q) of the columns of one position in the rank groups is
!>        summed over all ranks in chunks of rows l of at most message_chunk_GB, position after
!>        position, and the ranks at this position turn each chunk into B(T) at once: no rank holds
!>        B(q) of all rows.
!> \param bs_env post-SCF environment: basis sets, cell, k-point meshes, RI-RS grid (ri_rs) and
!>        para_env
!> \param B_lP_q B(q) of the q points owned in para_env, MOD(q,P)
!> \param owned_q indices of the q points of B_lP_q, in their order; N_k + 1 is q = 0 on even k
!>        meshes
!> \param weighted_q ascending indices of all q points with w_q > 0 (q_partner(q) >= q); N_k + 1 is
!>        q = 0 on even k meshes
!> \param class_phases weighted phases of the cells with different phases, indexed (2m, class)
!> \param n_ranks_per_rank_group ranks per rank group, consecutive ranks
!> \param rank_in_rank_group position of this rank in its rank group, counted from zero
!> \param kind_flops estimated flops of every RI-atom kind (reference_ri_sets_of_rank_in_group)
!> \param B_lattice N_k B_lp(T) of the columns of this rank, indexed (p, class, l)
! **************************************************************************************************
   SUBROUTINE B_lattice_of_own_ri_columns(bs_env, B_lP_q, owned_q, weighted_q, class_phases, &
                                          n_ranks_per_rank_group, rank_in_rank_group, kind_flops, &
                                          B_lattice)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      COMPLEX(KIND=dp), INTENT(IN)                       :: B_lP_q(:, :, :)
      INTEGER, INTENT(IN)                                :: owned_q(:), weighted_q(:)
      REAL(KIND=dp), INTENT(IN)                          :: class_phases(:, :)
      INTEGER, INTENT(IN)                                :: n_ranks_per_rank_group, &
                                                            rank_in_rank_group
      REAL(KIND=dp), INTENT(IN)                          :: kind_flops(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: B_lattice(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'B_lattice_of_own_ri_columns'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: B_ref(:, :)
      INTEGER                                            :: c, first_l, first_P, handle, i_q, &
                                                            i_rank, l, last_l, last_P, m, n_class, &
                                                            n_cols, n_grid, n_phase, rows_per_chunk
      INTEGER, ALLOCATABLE                               :: col_offset(:), functions(:, :), &
                                                            sets(:, :)
      REAL(KIND=dp), ALLOCATABLE                         :: buffer(:, :, :), set_share(:, :), &
                                                            U_atom(:, :, :)

      CALL timeset(routineN, handle)

      CALL contracted_ri_coefficients(bs_env, U_atom)
      n_grid = SIZE(B_lP_q, 1)
      n_phase = SIZE(class_phases, 1)
      n_class = SIZE(class_phases, 2)
      DO i_rank = 0, n_ranks_per_rank_group - 1
         CALL reference_ri_sets_of_rank_in_group(bs_env, n_ranks_per_rank_group, i_rank, &
                                                 kind_flops, sets, functions, col_offset, set_share)
         n_cols = col_offset(bs_env%n_atom + 1)
         IF (i_rank == rank_in_rank_group) ALLOCATE (B_lattice(n_cols, n_class, n_grid))
         rows_per_chunk = MAX(1, MIN(n_grid, &
                                     INT(message_chunk_GB*1.0E9_dp/ &
                                         (16.0_dp*REAL(SIZE(weighted_q), dp)* &
                                          REAL(MAX(1, n_cols), dp)))))
         ALLOCATE (buffer(2*SIZE(weighted_q), n_cols, rows_per_chunk))
         DO first_l = 1, n_grid, rows_per_chunk
            last_l = MIN(first_l + rows_per_chunk - 1, n_grid)
            buffer(:, :, :) = 0.0_dp
            DO i_q = 1, SIZE(owned_q)
               m = FINDLOC(weighted_q, owned_q(i_q), DIM=1)
               IF (m == 0) CYCLE
               DO c = 1, bs_env%n_atom
                  IF (functions(1, c) > functions(2, c)) CYCLE
                  first_P = bs_env%i_RI_start_from_atom(c)
                  last_P = bs_env%i_RI_end_from_atom(c)
                  ALLOCATE (B_ref, SOURCE=MATMUL(B_lP_q(first_l:last_l, first_P:last_P, i_q), &
                                                 TRANSPOSE(U_atom(functions(1, c):functions(2, c), &
                                                                  1:last_P - first_P + 1, c))))
                  DO l = first_l, last_l
                     buffer(2*m - 1, col_offset(c) + 1:col_offset(c + 1), l - first_l + 1) = &
                        REAL(B_ref(l - first_l + 1, :), dp)
                     buffer(2*m, col_offset(c) + 1:col_offset(c + 1), &
                            l - first_l + 1) = AIMAG(B_ref(l - first_l + 1, :))
                  END DO
                  DEALLOCATE (B_ref)
               END DO
            END DO
            CALL bs_env%para_env%sum(buffer)
            IF (i_rank /= rank_in_rank_group) CYCLE
            !$OMP PARALLEL DO DEFAULT(NONE) SHARED(buffer, class_phases, B_lattice, first_l, &
            !$OMP        last_l, n_class, n_cols, n_phase) PRIVATE(l)
            DO l = first_l, last_l
               CALL dgemm('T', 'N', n_cols, n_class, n_phase, 1.0_dp, &
                          buffer(:, :, l - first_l + 1), n_phase, class_phases, n_phase, 0.0_dp, &
                          B_lattice(:, :, l), MAX(1, n_cols))
            END DO
            !$OMP END PARALLEL DO
         END DO
         DEALLOCATE (buffer)
      END DO

      CALL timestop(handle)

   END SUBROUTINE B_lattice_of_own_ri_columns

! **************************************************************************************************
!> \brief Image cells R (indices of index_to_cell_3c) whose AO values are nonzero on at least one
!>        grid point.
!> \param bs_env post-SCF environment: basis sets, cell, k-point meshes, RI-RS grid (ri_rs) and
!>        para_env
!> \param active_cells indices of these image cells in index_to_cell_3c, ascending
! **************************************************************************************************
   SUBROUTINE image_cells_with_ao_values(bs_env, active_cells)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: active_cells(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'image_cells_with_ao_values'

      INTEGER                                            :: handle, i_cell, n_active
      INTEGER, ALLOCATABLE                               :: cells_with_values(:)
      REAL(KIND=dp), ALLOCATABLE                         :: values_dense(:, :)

      CALL timeset(routineN, handle)

      ALLOCATE (values_dense(bs_env%ri_rs%n_grid_points, bs_env%n_ao), &
                cells_with_values(bs_env%nimages_3c))
      n_active = 0
      DO i_cell = 1, bs_env%nimages_3c
         CALL evaluate_mu_rl_R(bs_env, bs_env%ri_rs%grid_points, i_cell, values_dense)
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
!> \param bs_env post-SCF environment: basis sets, cell, k-point meshes, RI-RS grid (ri_rs) and
!>        para_env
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
   SUBROUTINE ao_values_on_nonzero_rows(bs_env, cells, first_l, last_l, row_start, rows_of, &
                                        value_start, ao_values, ao_gradients)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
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
      ASSOCIATE (points => bs_env%ri_rs%grid_points(:, first_l:last_l))
         ALLOCATE (values_dense(SIZE(points, 2), bs_env%n_ao), n_rows(bs_env%n_atom, n_cells))
         DO i = 1, n_cells
            CALL evaluate_mu_rl_R(bs_env, points, cells(i), values_dense)
            DO a = 1, bs_env%n_atom
               first_ao = bs_env%i_ao_start_from_atom(a)
               last_ao = bs_env%i_ao_end_from_atom(a)
               n_rows(a, i) = COUNT(ANY(values_dense(:, first_ao:last_ao) /= 0.0_dp, DIM=2))
            END DO
         END DO
         ! value_start and the indices of ao_values are default integers
         IF (SUM(MATMUL(INT(bs_env%i_ao_end_from_atom - bs_env%i_ao_start_from_atom + 1, int_8), &
                        INT(n_rows, int_8))) > INT(HUGE(0), int_8)) THEN
            CALL cp_abort(__LOCATION__, &
                          "RI_RS_RPA forces and stress: the values of the atomic orbitals at "// &
                          "the RI-RS grid points are more than 2^31 numbers.")
         END IF
         ALLOCATE (row_start(bs_env%n_atom, n_cells + 1), value_start(bs_env%n_atom, n_cells))
         k = 1
         n_values = 0
         DO i = 1, n_cells
            DO a = 1, bs_env%n_atom
               row_start(a, i) = k
               value_start(a, i) = n_values
               k = k + n_rows(a, i)
               n_values = n_values + &
                          n_rows(a, i)* &
                          (bs_env%i_ao_end_from_atom(a) - bs_env%i_ao_start_from_atom(a) + 1)
            END DO
         END DO
         row_start(:, n_cells + 1) = k
         ALLOCATE (rows_of(k - 1), ao_values(n_values))
         IF (PRESENT(ao_gradients)) ALLOCATE (ao_gradients(3, n_values), &
                                              gradients_dense(3, SIZE(points, 2), bs_env%n_ao))

         DO i = 1, n_cells
            IF (PRESENT(ao_gradients)) THEN
               CALL evaluate_mu_rl_R(bs_env, points, cells(i), values_dense, gradients_dense)
            ELSE
               CALL evaluate_mu_rl_R(bs_env, points, cells(i), values_dense)
            END IF
            DO a = 1, bs_env%n_atom
               first_ao = bs_env%i_ao_start_from_atom(a)
               last_ao = bs_env%i_ao_end_from_atom(a)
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
!> \param bs_env post-SCF environment: basis sets, cell, k-point meshes, RI-RS grid (ri_rs) and
!>        para_env
!> \param weighted_q indices of the q points with w_q > 0; N_k + 1 is q = 0 on even k meshes
!> \param q_partner index of -q
!> \param cells integer cell vectors T, indexed (3, cell)
!> \param cell_phases weighted phases, indexed (2m - 1 and 2m for the m-th q point, cell T)
! **************************************************************************************************
   SUBROUTINE weighted_cell_phases(bs_env, weighted_q, q_partner, cells, cell_phases)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: weighted_q(:), q_partner(:), cells(:, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: cell_phases(:, :)

      COMPLEX(KIND=dp), ALLOCATABLE                      :: phases(:, :)
      INTEGER                                            :: m
      REAL(KIND=dp)                                      :: weight

      CALL cell_phases_of_q(bs_env, weighted_q, cells, phases)
      ALLOCATE (cell_phases(2*SIZE(weighted_q), SIZE(cells, 2)))
      DO m = 1, SIZE(weighted_q)
         weight = MERGE(2.0_dp, 1.0_dp, q_partner(weighted_q(m)) > weighted_q(m))
         cell_phases(2*m - 1, :) = weight*REAL(phases(:, m), dp)
         cell_phases(2*m, :) = weight*AIMAG(phases(:, m))
      END DO

   END SUBROUTINE weighted_cell_phases

! **************************************************************************************************
!> \brief Phases p(q, T) of cell_to_k_transform for q points of the mesh of χ and, on even k
!>        meshes where q = 0 is not a mesh point, for q = 0 as the q point N_k + 1 (p = 1).
!> \param bs_env post-SCF environment: basis sets, cell, k-point meshes, RI-RS grid (ri_rs) and
!>        para_env
!> \param q_indices ascending indices of the q points
!> \param cells integer cell vectors T, indexed (3, cell)
!> \param phases indexed (cell, q)
! **************************************************************************************************
   SUBROUTINE cell_phases_of_q(bs_env, q_indices, cells, phases)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: q_indices(:), cells(:, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: phases(:, :)

      COMPLEX(KIND=dp), ALLOCATABLE                      :: phases_mesh(:, :)
      INTEGER                                            :: n_mesh

      n_mesh = COUNT(q_indices <= bs_env%nkp_scf_desymm)
      ALLOCATE (phases(SIZE(cells, 2), SIZE(q_indices)))
      phases(:, n_mesh + 1:) = z_one
      IF (n_mesh == 0) RETURN
      CALL cell_phases_at_k_points(bs_env, cells, &
                                   bs_env%kpoints_chi_eps_W%xkp(:, q_indices(1:n_mesh)), &
                                   phases_mesh)
      phases(:, 1:n_mesh) = phases_mesh

   END SUBROUTINE cell_phases_of_q

! **************************************************************************************************
!> \brief Phases p(k,R) with which cell_to_k_transform forms F(k) = Σ_R p(k,R) F(R), obtained as
!>        the transform of unit images.
!> \param bs_env k mesh of the SCF without symmetry (size and transform of cell_to_k_transform)
!> \param cells integer cell vectors R, indexed (3, cell)
!> \param xkp k points in fractional coordinates, indexed (3, k)
!> \param phases p(k,R), indexed (cell, k)
! **************************************************************************************************
   SUBROUTINE cell_phases_at_k_points(bs_env, cells, xkp, phases)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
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
      CALL cell_to_k_transform(unit_images, cells, xkp, bs_env%kpoints_scf_desymm%nkp_grid, &
                               phases_images, bs_env%kpoints_scf_desymm%rskp_transform)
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
!> \param bs_env post-SCF environment: basis sets, cell, k-point meshes, RI-RS grid (ri_rs) and
!>        para_env
!> \param space_group space group of the crystal (crystal_space_group)
!> \param unique_block_index packed index of the symmetry-unique block (unique_block)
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
   FUNCTION estimated_rows_of_orbit(bs_env, space_group, unique_block_index, pairs, nu_lookup, &
                                    nu_lower, n_shifts_nu, cells_active, d_lookup, d_lower, &
                                    cutoffs) RESULT(n_rows)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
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
      CALL distinct_orbit_blocks(space_group, unique_block_index, n_orbit_blocks, orbit_block)
      DO i_orbit_block = 1, n_orbit_blocks
         i_shift_nu = cell_lookup(nu_lookup, nu_lower, orbit_block(3:5, i_orbit_block))
         IF (i_shift_nu == 0) CYCLE
         i_pair = ((orbit_block(1, i_orbit_block) - 1)*bs_env%n_atom + &
                   orbit_block(2, i_orbit_block) - 1)*n_shifts_nu + i_shift_nu
         c = orbit_block(6, i_orbit_block)
         rc = cutoffs(c)
         center(:) = image_position(bs_env, c, orbit_block(7:9, i_orbit_block))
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
!> \param bs_env post-SCF environment: basis sets, cell, k-point meshes, RI-RS grid (ri_rs) and
!>        para_env
!> \param cells_d cells T of d(T)
!> \param cutoffs d_lP cutoff of every atom
!> \param entry_start first entry of every row l and atom c, indexed (l, c); entry_start(n_grid + 1,
!>        c) is the first entry of atom c + 1
!> \param entry_cell index of the cell T in cells_d of every entry
! **************************************************************************************************
   SUBROUTINE lattice_rows_within_cutoff(bs_env, cells_d, cutoffs, entry_start, entry_cell)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: cells_d(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: cutoffs(:)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: entry_start(:, :), entry_cell(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'lattice_rows_within_cutoff'

      INTEGER                                            :: c, handle, i_T, l, n, n_cells_d, n_grid
      INTEGER, ALLOCATABLE                               :: n_entries(:, :)
      REAL(KIND=dp)                                      :: radius2
      REAL(KIND=dp), ALLOCATABLE                         :: centers(:, :)

      CALL timeset(routineN, handle)

      n_grid = bs_env%ri_rs%n_grid_points
      n_cells_d = SIZE(cells_d, 2)
      ALLOCATE (n_entries(n_grid, bs_env%n_atom), entry_start(n_grid + 1, bs_env%n_atom), &
                centers(3, n_cells_d))
      DO c = 1, bs_env%n_atom
         DO i_T = 1, n_cells_d
            centers(:, i_T) = image_position(bs_env, c, cells_d(:, i_T))
         END DO
         radius2 = (cutoffs(c)*(1.0_dp + cutoff_widening))**2
         !$OMP PARALLEL DO DEFAULT(NONE) SHARED(bs_env, c, centers, radius2, n_entries, n_cells_d, &
         !$OMP        n_grid) PRIVATE(l)
         DO l = 1, n_grid
            n_entries(l, &
                      c) = COUNT(SUM((centers - &
                                      SPREAD(bs_env%ri_rs%grid_points(:, l), 2, n_cells_d))**2, &
                                     DIM=1) <= radius2)
         END DO
         !$OMP END PARALLEL DO
      END DO
      n = 1
      DO c = 1, bs_env%n_atom
         DO l = 1, n_grid
            entry_start(l, c) = n
            n = n + n_entries(l, c)
         END DO
         entry_start(n_grid + 1, c) = n
      END DO
      ALLOCATE (entry_cell(n - 1))
      DO c = 1, bs_env%n_atom
         DO i_T = 1, n_cells_d
            centers(:, i_T) = image_position(bs_env, c, cells_d(:, i_T))
         END DO
         radius2 = (cutoffs(c)*(1.0_dp + cutoff_widening))**2
         !$OMP PARALLEL DO DEFAULT(NONE) &
         !$OMP SHARED(bs_env, c, centers, radius2, entry_start, entry_cell, n_cells_d, n_grid) &
         !$OMP PRIVATE(i_T, l, n)
         DO l = 1, n_grid
            n = entry_start(l, c)
            DO i_T = 1, n_cells_d
               IF (SUM((centers(:, i_T) - bs_env%ri_rs%grid_points(:, l))**2) > radius2) CYCLE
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
!> \param bs_env post-SCF environment: basis sets, cell, k-point meshes, RI-RS grid (ri_rs) and
!>        para_env
!> \param col_offset columns p of atom c are col_offset(c) + 1, ..., col_offset(c + 1)
!> \param entry_start see lattice_rows_within_cutoff
!> \param first_l first row l of B_lattice
!> \param last_l last row l of B_lattice
!> \param B_lattice B(T) of the entries of atom c of the rows first_l to last_l, indexed (p, entry),
!>        atom after atom
!> \param value_start position in B_lattice before the first entry of every atom
! **************************************************************************************************
   SUBROUTINE allocate_B_lattice_rows(bs_env, col_offset, entry_start, first_l, last_l, B_lattice, &
                                      value_start)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: col_offset(:), entry_start(:, :), &
                                                            first_l, last_l
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: B_lattice(:)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: value_start(:)

      INTEGER                                            :: c
      INTEGER(KIND=int_8)                                :: first

      ALLOCATE (value_start(bs_env%n_atom))
      first = 0
      DO c = 1, bs_env%n_atom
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
!> \param bs_env post-SCF environment: basis sets, cell, k-point meshes, RI-RS grid (ri_rs) and
!>        para_env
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
   SUBROUTINE B_lattice_rows(bs_env, B_chunk, cell_phases, col_offset, entry_start, entry_cell, &
                             first_l, chunk_first, chunk_last, value_start, B_lattice)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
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
      DO c = 1, bs_env%n_atom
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
!> \brief Adds factor Σ_T Σ_lP N_k B_lP(T) d(d_lP(T)) for d_lP(T) from the quadrature d_lP(T) = h³
!>        Σ_g f_l(r_g)² v_PT(r_g) with f_l(r) = Σ_μR ϕ_μ^R(r_l) ϕ_μ^R(r). With the potential U_l(r)
!>        = Σ_PT N_k B_lP(T) v_PT(r) of row l and K_l(r_g) = 2 h³ factor f_l(r_g) U_l(r_g), the
!>        terms of the AO centres and of the grid points are Σ_lg K_l(r_g) ∂f_l(r_g)/∂R, evaluated
!>        as X_μ(l) = Σ_g ϕ_μ(r_g) K_l(r_g) with ∇ϕ_μ(r_l) and Σ_lg K_l(r_g) ∇_g f_l(r_g), ∇_g
!>        f_l(r_g) = Σ_μ ϕ_μ(r_l) ∇ϕ_μ(r_g) formed once per AO image for K_l and the components
!>        K^c_l, K^Ũ_l below. The term of the RI centre c follows from the translation invariance of
!>        every d_lP(T): minus the sum of the other terms, Σ_lg 2 h³ factor f_l(r_g) U^c_l(r_g)
!>        ∇f_l(r_g) with U^c_l the part of U_l from the RI functions of atom c. The virial uses the
!>        position of every centre, that of the RI centres through Ũ_l(r) = Σ_PT N_k B_lP(T) v_PT(r)
!>        (R_P + T), the potential U_l weighted with the RI-centre positions. Forces and virial
!>        equal the derivative of the quadrature sum up to the quadrature error. The rows l are
!>        split over the smallest number of rank groups whose B(T) and AO values ϕ_μ^R(r_l),
!>        ∇ϕ_μ^R(r_l) fit into memory; the ranks of a rank group share the cubes of integration
!>        points, the threads of a rank take one cube at a time. ϕ_μ^R(r_g) and ∇ϕ_μ^R(r_g) of an AO
!>        image are evaluated for f_l and again for X and ∇_g f_l, so that a thread holds them for
!>        one image only.
!> \param bs_env post-SCF environment: basis sets, cell, k-point meshes, RI-RS grid (ri_rs) and
!>        para_env
!> \param active_cells image cells R with nonzero AO values on the grid
!> \param cells_d cells T of d(T)
!> \param B_lP_q B(q) of the q points owned in para_env, MOD(q,P)
!> \param owned_q indices of the q points of B_lP_q, in their order; N_k + 1 is q = 0 on even k
!>        meshes
!> \param weighted_q ascending indices of all q points with w_q > 0 (q_partner(q) >= q); N_k + 1 is
!>        q = 0 on even k meshes
!> \param q_partner index of -q of every q point
!> \param factor prefactor of the sum
!> \param dE_dR dE/dR_A of this rank, indexed (Cartesian direction, atom); the term is added
!> \param virial -dE/dε (CP2K convention of pv_virial) is added
! **************************************************************************************************
   SUBROUTINE forces_stress_from_d_lP_quadrature(bs_env, active_cells, cells_d, B_lP_q, owned_q, &
                                                 weighted_q, &
                                                 q_partner, factor, dE_dR, virial)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: active_cells(:), cells_d(:, :)
      COMPLEX(KIND=dp), INTENT(IN)                       :: B_lP_q(:, :, :)
      INTEGER, INTENT(IN)                                :: owned_q(:), weighted_q(:), q_partner(:)
      REAL(KIND=dp), INTENT(IN)                          :: factor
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
      TYPE(radial_interpolation_type), ALLOCATABLE       :: aux_potentials(:)
      TYPE(uniform_settings_type)                        :: settings

      CALL timeset(routineN, handle)

      cell => bs_env%ri_rs%cell
      n_active_cells = SIZE(active_cells)
      n_cells_d = SIZE(cells_d, 2)
      CALL compute_d_lP_cutoffs(bs_env, cutoffs)
      CALL weighted_cell_phases(bs_env, weighted_q, q_partner, cells_d, cell_phases)
      CALL prepare_d_lP_integration_grid(bs_env, bs_env%ri_rs%grid_points, settings)
      CALL prepare_aux_potentials(bs_env, settings, aux_potentials)
      CALL auxiliary_potential_bound(bs_env, aux_potentials, envelopes)
      ! Same screening of the RI potentials of a cube as integrate_potentials of the energy
      threshold = 0.5_dp* &
                  settings%accuracy/(REAL(PRODUCT(INT(settings%counts, int_8)), dp)*settings%weight)

      ! Rank groups of rows l: the smallest number of rank groups whose B(T), AO values and arrays
      ! of the threads fit into the memory share of a rank, next to one chunk of B(q) and its
      ! reduction. The AO values and gradients of all rows (32 bytes per value) are counted on the
      ! rows of every rank. Every thread holds f_l, ∇_g f_l, U_l of every RI atom, Ũ_l and the
      ! components of K_l at the integration points of one cube for all rows l of its rank group.
      CALL lattice_rows_within_cutoff(bs_env, cells_d, cutoffs, entry_start, entry_cell)
      lattice_GB = 0.0_dp
      DO c = 1, bs_env%n_atom
         lattice_GB = lattice_GB + &
                      8.0_dp*REAL(entry_start(SIZE(entry_start, 1), c) - entry_start(1, c), dp)* &
                      REAL(bs_env%i_RI_end_from_atom(c) - bs_env%i_RI_start_from_atom(c) + 1, &
                           dp)/1.0E9_dp
      END DO
      CALL get_local_l_range(bs_env%ri_rs%n_grid_points, bs_env%para_env%num_pe, &
                             bs_env%para_env%mepos, first_l, last_l)
      CALL ao_values_on_nonzero_rows(bs_env, active_cells, first_l, last_l, row_start, rows_of, &
                                     value_start, ao_values)
      ao_GB = 32.0_dp*REAL(SIZE(ao_values), dp)/1.0E9_dp
      CALL bs_env%para_env%sum(ao_GB)
      DEALLOCATE (row_start, rows_of, value_start, ao_values)
      thread_GB = 8.0_dp*REAL(omp_get_max_threads(), dp)*REAL(points_per_cube, dp)* &
                  REAL(bs_env%ri_rs%n_grid_points, dp)*REAL(2*bs_env%n_atom + 11, dp)/1.0E9_dp
      CALL mp_mem_avail_per_rank_GB(bs_env%para_env, available_GB)
      n_rank_groups = MIN(bs_env%para_env%num_pe, &
                          MAX(1, CEILING((lattice_GB + ao_GB + thread_GB)/ &
                                         MAX(B_lattice_share*available_GB - &
                                             2.0_dp*message_chunk_GB, message_chunk_GB))))
      i_rank_group = MODULO(bs_env%para_env%mepos, n_rank_groups)
      rank_in_rank_group = bs_env%para_env%mepos/n_rank_groups
      n_ranks_in_rank_group = (bs_env%para_env%num_pe - 1 - i_rank_group)/n_rank_groups + 1
      CALL get_local_l_range(bs_env%ri_rs%n_grid_points, n_rank_groups, i_rank_group, first_l, &
                             last_l)
      n_own = last_l - first_l + 1
      IF (bs_env%unit_nr > 0) THEN
         WRITE (bs_env%unit_nr, &
                '(T2,A,T72,I9)') 'd_lP derivative by quadrature, rank groups of rows l:', &
            n_rank_groups
         WRITE (bs_env%unit_nr, &
                '(T2,A,T71,F10.2)') 'd_lP derivative by quadrature, B(T) of all rows [GB]:', &
            lattice_GB
         WRITE (bs_env%unit_nr, &
                '(T2,A,T71,F10.2)') 'd_lP derivative by quadrature, AO values of all rows [GB]:', &
            ao_GB
         WRITE (bs_env%unit_nr, '(T2,A,T71,F10.2)') &
            'd_lP derivative by quadrature, thread arrays of all rows [GB]:', thread_GB
      END IF
      CALL ao_values_on_nonzero_rows(bs_env, active_cells, first_l, last_l, row_start, rows_of, &
                                     value_start, ao_values, ao_gradients)

      ! B(q) in the RI basis P of the rows of every rank group, summed over all ranks in chunks of
      ! rows of at most message_chunk_GB, rank group after rank group; the rank group of the rows
      ! turns each chunk into B(T) at once
      ALLOCATE (col_offset(bs_env%n_atom + 1))
      col_offset(1:bs_env%n_atom) = bs_env%i_RI_start_from_atom - 1
      col_offset(bs_env%n_atom + 1) = bs_env%n_RI
      CALL allocate_B_lattice_rows(bs_env, col_offset, entry_start, first_l, last_l, B_lattice, &
                                   lattice_value_start)
      rows_per_chunk = MAX(1, &
                           INT(message_chunk_GB* &
                               1.0E9_dp/(16.0_dp*REAL(SIZE(weighted_q), dp)* &
                                         REAL(bs_env%n_RI, dp))))
      ALLOCATE (buffer(2*SIZE(weighted_q), bs_env%n_RI, rows_per_chunk))
      DO j_rank_group = 0, n_rank_groups - 1
         CALL get_local_l_range(bs_env%ri_rs%n_grid_points, n_rank_groups, j_rank_group, i, j)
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
            CALL bs_env%para_env%sum(buffer)
            IF (j_rank_group == i_rank_group) THEN
               CALL B_lattice_rows(bs_env, buffer, cell_phases, col_offset, entry_start, &
                                   entry_cell, first_l, chunk_first, chunk_last, &
                                   lattice_value_start, B_lattice)
            END IF
         END DO
      END DO
      DEALLOCATE (buffer, cell_phases)

      ! Entries of every RI atom c and cell T: the rows l of this rank group (cell_row) and their
      ! entries (cell_entry)
      ALLOCATE (n_per_cell(n_cells_d, bs_env%n_atom), SOURCE=0)
      DO c = 1, bs_env%n_atom
         DO k = entry_start(first_l, c), entry_start(last_l + 1, c) - 1
            n_per_cell(entry_cell(k), c) = n_per_cell(entry_cell(k), c) + 1
         END DO
      END DO
      ALLOCATE (cell_start(n_cells_d + 1, bs_env%n_atom))
      k = 1
      DO c = 1, bs_env%n_atom
         DO i_T = 1, n_cells_d
            cell_start(i_T, c) = k
            k = k + n_per_cell(i_T, c)
         END DO
         cell_start(n_cells_d + 1, c) = k
      END DO
      ALLOCATE (cell_row(k - 1), cell_entry(k - 1))
      n_per_cell(:, :) = 0
      DO c = 1, bs_env%n_atom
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

      ! Radius of the AO values of every atom, as in evaluate_mu_rl_R
      ALLOCATE (ao_radius(bs_env%n_atom))
      ao_radius(:) = bs_env%ri_rs%radius_ao_per_atom(1:bs_env%n_atom)
      ALLOCATE (kind_of_atom(bs_env%n_atom))
      DO a = 1, bs_env%n_atom
         kind_of_atom(a) = bs_env%ri_rs%particle_set(a)%atomic_kind%kind_number
      END DO
      max_ao_per_atom = MAXVAL(bs_env%i_ao_end_from_atom - bs_env%i_ao_start_from_atom + 1)
      max_ri_per_atom = MAXVAL(bs_env%i_RI_end_from_atom - bs_env%i_RI_start_from_atom + 1)
      IF (bs_env%ri_rs%cutoff_radius_ri_ao > 0.0_dp) ao_radius(:) = bs_env%ri_rs%cutoff_radius_ri_ao

      ! Components of K: K_l (1), K^c_l of every RI atom c (2 to n_atom + 1), K^Ũ_l (three Cartesian
      ! components)
      n_components = 1 + bs_env%n_atom + 3
      n_cubes(:) = (settings%counts + points_per_cube_edge - 1)/points_per_cube_edge
      n_own_cubes = (PRODUCT(INT(n_cubes, int_8)) - rank_in_rank_group + n_ranks_in_rank_group - &
                     1)/n_ranks_in_rank_group
      ALLOCATE (dE_dR_thread(3, bs_env%n_atom, 0:omp_get_max_threads() - 1), SOURCE=0.0_dp)
      ALLOCATE (virial_thread(3, 3, 0:omp_get_max_threads() - 1), SOURCE=0.0_dp)
      n_done = 0
      next_progress = 1
      start_time = m_walltime()

      !$OMP PARALLEL DEFAULT(NONE) SHARED(bs_env, cell, active_cells, row_start, rows_of, &
      !$OMP        value_start, ao_values, ao_gradients, cells_d, settings, aux_potentials, &
      !$OMP        envelopes, threshold, cutoffs, entry_start, cell_start, cell_row, cell_entry, &
      !$OMP        B_lattice, lattice_value_start, first_l, last_l, n_own, n_cubes, &
      !$OMP        n_ranks_in_rank_group, rank_in_rank_group, n_components, factor, &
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
      ALLOCATE (f(points_per_cube, n_own), U(points_per_cube, n_own, bs_env%n_atom), &
                U_times_center(points_per_cube, n_own, 3), row_field_max(n_own), &
                component_terms(3, n_components), &
                selected_rows(MAXVAL(cell_start(2:, :) - cell_start(:n_cells_d, :))), &
                image_atom(n_active_cells*bs_env%n_atom), grad_f_rows(3*points_per_cube, n_own), &
                image_cell(n_active_cells*bs_env%n_atom), &
                potential(points_per_cube, max_ri_per_atom), &
                image_first_k(n_active_cells*bs_env%n_atom), &
                image_n_rows(n_active_cells*bs_env%n_atom), &
                image_center(3, n_active_cells*bs_env%n_atom), &
                val_g(points_per_cube*max_ao_per_atom), grad_g(3*points_per_cube*max_ao_per_atom))
      ALLOCATE (K_components(points_per_cube, n_own, n_components), SOURCE=0.0_dp)
      !$OMP DO SCHEDULE(DYNAMIC)
      DO cube = rank_in_rank_group, INT(PRODUCT(INT(n_cubes, int_8)) - 1), n_ranks_in_rank_group
         !$OMP ATOMIC CAPTURE
         n_done = n_done + 1
         n_done_now = n_done
         !$OMP END ATOMIC
         IF (thread == 0 .AND. bs_env%unit_nr > 0) THEN
            CALL write_ri_rs_progress(bs_env%unit_nr, 'd_lP quadrature cubes (rank 0)', &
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
            DO a = 1, bs_env%n_atom
               center(:) = image_position(bs_env, a, bs_env%index_to_cell_3c(:, active_cells(j)))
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
               n_ao = bs_env%i_ao_end_from_atom(a) - bs_env%i_ao_start_from_atom(a) + 1
               n_images = n_images + 1
               image_atom(n_images) = a
               image_cell(n_images) = j
               image_first_k(n_images) = first_k
               image_n_rows(n_images) = n_rows
               image_center(:, n_images) = center
               values_at_points(1:n_points, 1:n_ao) => val_g(1:n_points*n_ao)
               values_at_points(:, :) = 0.0_dp
               CALL evaluate_ao_basis_on_points(values_at_points, points(:, 1:n_points), &
                                                bs_env%basis_set_AO(kind_of_atom(a))% &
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
         DO c = 1, bs_env%n_atom
            n_P = bs_env%i_RI_end_from_atom(c) - bs_env%i_RI_start_from_atom(c) + 1
            decay = envelopes(2, c)* &
                    bs_env%ri_metric%omega**2/(envelopes(2, c) + 2.0_dp*bs_env%ri_metric%omega**2)
            DO i_T = 1, n_cells_d
               IF (cell_start(i_T + 1, c) == cell_start(i_T, c)) CYCLE
               center(:) = image_position(bs_env, c, cells_d(:, i_T))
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
               CALL contract_selected_potentials(potential(1:n_selected, 1:n_P), &
                                                 points_selected(:, 1:n_selected), &
                                                 bs_env%basis_set_RI(kind_of_atom(c))% &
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
         ! K = 2 h³ factor f U, K^c = 2 h³ factor f U^c, K^Ũ = 2 h³ factor f Ũ
         K_components(1:n_points, :, 1) = 2.0_dp*settings%weight*factor*f(1:n_points, :)* &
                                          SUM(U(1:n_points, :, :), DIM=3)
         DO c = 1, bs_env%n_atom
            K_components(1:n_points, :, 1 + c) = 2.0_dp*settings%weight*factor*f(1:n_points, :)* &
                                                 U(1:n_points, :, c)
         END DO
         DO i_dir = 1, 3
            K_components(1:n_points, :, 1 + bs_env%n_atom + i_dir) = &
               2.0_dp*settings%weight*factor*f(1:n_points, :)*U_times_center(1:n_points, :, i_dir)
         END DO

         ! Terms of the grid points, the AO centres and the RI centres from every AO image
         grad_f_rows(:, :) = 0.0_dp
         DO i_image = 1, n_images
            a = image_atom(i_image)
            n_ao = bs_env%i_ao_end_from_atom(a) - bs_env%i_ao_start_from_atom(a) + 1
            n_rows = image_n_rows(i_image)
            first_k = image_first_k(i_image)
            j = image_cell(i_image)
            first_value = value_start(a, j) + (first_k - row_start(a, j))*n_ao
            ! ϕ_μ^R(r_g) and ∇ϕ_μ^R(r_g) of the image
            values_at_points(1:n_points, 1:n_ao) => val_g(1:n_points*n_ao)
            gradients_at_points(1:3, 1:n_points, 1:n_ao) => grad_g(1:3*n_points*n_ao)
            values_at_points(:, :) = 0.0_dp
            gradients_at_points(:, :, :) = 0.0_dp
            CALL evaluate_ao_basis_on_points(values_at_points, points(:, 1:n_points), &
                                             bs_env%basis_set_AO(kind_of_atom(a))%gto_basis_set, &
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
               dE_dR_thread(:, bs_env%ri_rs%grid_point_atom(l), thread) = &
                  dE_dR_thread(:, bs_env%ri_rs%grid_point_atom(l), thread) + term
               dE_dR_thread(:, a, thread) = dE_dR_thread(:, a, thread) - term
               CALL add_virial(virial_thread(:, :, thread), term, &
                               grid_atom_position(bs_env, l) - image_center(:, i_image))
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
            IF (i <= bs_env%n_atom) THEN
               ! RI centre c = i; its virial is the term of K^Ũ below
               dE_dR_thread(:, i, thread) = dE_dR_thread(:, i, thread) + component_terms(:, i)
            ELSE
               ! Σ_lg K^Ũ ∇f_l: the RI centres with their positions R_P + T, component i_dir of the
               ! position
               virial_thread(:, i - bs_env%n_atom, &
                             thread) = virial_thread(:, i - bs_env%n_atom, thread) - &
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
      CALL write_ri_rs_progress(bs_env%unit_nr, 'd_lP quadrature cubes (rank 0)', &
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
!> \brief Order of the k or q points in the exchange of add_grid_pair_matrices_times_vectors:
!>        exchange j sends the j-th needed point of every rank, and the owner of point i is
!>        MODULO(i - owner_shift, n_rank). On its owner, the j-th received point is its j-th own
!>        point.
!> \param needed points that are exchanged
!> \param n_rank number of MPI ranks that own the points
!> \param owner_shift 0 for the q points of χ and W, MOD(q,P); 1 for the k points of ψ_nk,
!>        MOD(k-1,P)
!> \param order needed points in exchange order
!> \param counts counts(r), number of needed points of rank r
! **************************************************************************************************
   SUBROUTINE mesh_points_in_exchange_order(needed, n_rank, owner_shift, order, counts)
      LOGICAL, INTENT(IN)                                :: needed(:)
      INTEGER, INTENT(IN)                                :: n_rank, owner_shift
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: order(:), counts(:)

      INTEGER                                            :: i, i_order, i_rank, job
      INTEGER, ALLOCATABLE                               :: owned(:, :)

      ALLOCATE (counts(0:n_rank - 1), SOURCE=0)
      DO i = 1, SIZE(needed)
         IF (.NOT. needed(i)) CYCLE
         i_rank = MODULO(i - owner_shift, n_rank)
         counts(i_rank) = counts(i_rank) + 1
      END DO
      ALLOCATE (owned(MAXVAL(counts), 0:n_rank - 1), order(SUM(counts)))
      counts(:) = 0
      DO i = 1, SIZE(needed)
         IF (.NOT. needed(i)) CYCLE
         i_rank = MODULO(i - owner_shift, n_rank)
         counts(i_rank) = counts(i_rank) + 1
         owned(counts(i_rank), i_rank) = i
      END DO
      i_order = 0
      DO job = 1, MAXVAL(counts)
         DO i_rank = 0, n_rank - 1
            IF (job > counts(i_rank)) CYCLE
            i_order = i_order + 1
            order(i_order) = owned(job, i_rank)
         END DO
      END DO
      DEALLOCATE (owned)

   END SUBROUTINE mesh_points_in_exchange_order

! **************************************************************************************************
!> \brief Fewest batches of grid columns of the packed pair triangle for Θ or χ Z A of the RPA
!>        derivatives whose grid-pair arrays and exchange buffers fit into the free memory per rank,
!>        as self_energy_pair_batches. If (n_grid+1)/2 batches do not fit either, a warning is
!>        printed.
!> \param bs_env number of grid points, k points, RI functions and ranks; output unit
!> \param gwkp_env Z_lP_q; only its number of owned q points is used
!> \param fixed_bytes bytes per rank of the arrays that do not depend on the grid pairs
!> \param quantity Θ(iτ) or χ Z A, for the output
!> \return number of batches
! **************************************************************************************************
   FUNCTION rpa_derivative_pair_batches(bs_env, gwkp_env, fixed_bytes, quantity) RESULT(n_batches)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(IN)                        :: gwkp_env
      REAL(KIND=dp), INTENT(IN)                          :: fixed_bytes
      CHARACTER(LEN=*), INTENT(IN)                       :: quantity
      INTEGER                                            :: n_batches

      INTEGER                                            :: k_batch, max_batches, n_batch_cols, &
                                                            n_cells, n_grid, n_k, n_rank, &
                                                            previous_batches
      INTEGER(KIND=int_8)                                :: n_batch_pairs, n_pairs_total
      REAL(KIND=dp)                                      :: available_GB, budget, pair_bytes, peak, &
                                                            previous_peak

      n_grid = bs_env%ri_rs%n_grid_points
      n_k = bs_env%nkp_scf_desymm
      n_rank = bs_env%para_env%num_pe
      n_cells = PRODUCT(bs_env%kpoints_scf_desymm%nkp_grid)
      n_pairs_total = INT(n_grid, int_8)*(n_grid + 1)/2
      ! Per local pair: values on the k or q mesh, the FFT input, W(R) of Θ or the FFT output of χ,
      ! stencil weights and lattice images
      pair_bytes = complex_bytes*REAL(2*n_k, dp) + real_bytes*REAL(n_k + n_cells + 3, dp) + &
                   REAL(int_1_size*(n_cells + 3) + 3*STORAGE_SIZE(0)/8 + 1, dp)
      CALL mp_mem_avail_per_rank_GB(bs_env%para_env, available_GB)
      budget = budget_after_reserve(available_GB)
      max_batches = MAX(1, (n_grid + 1)/2)
      n_batches = 1
      previous_peak = HUGE(0.0_dp)
      DO
         ! A batch ends with a full column, so it holds at most n_grid pairs more than its share.
         n_batch_pairs = MIN(n_pairs_total, n_pairs_total/n_batches + n_grid)
         k_batch = pair_exchange_width(n_batch_pairs, n_k, n_rank)
         n_batch_cols = MIN(n_grid, CEILING(SQRT(2.0_dp*REAL(n_batch_pairs, dp))) + 1)
         ! Pair arrays, the exchange of G and of Z W Zᴴ, Z W on the batch rows, the receive buffer
         ! and the block of grid columns of the products with the grid vectors
         peak = fixed_bytes + pair_bytes*REAL((n_batch_pairs + n_rank - 1)/n_rank, dp) + &
                complex_bytes*REAL(n_batch_pairs, dp)*REAL(k_batch + 1, dp) + &
                complex_bytes*REAL(n_batch_cols, dp)*REAL(bs_env%n_RI, &
                                                          dp)*REAL(MIN(SIZE(gwkp_env%Z_lP_q, 3), &
                                                                       k_batch), dp) + &
                complex_bytes*REAL(n_grid, dp)*REAL(MIN(n_grid, grid_pair_panel_cols), dp) + &
                REAL(fft_panel_bytes, dp) + library_bytes
         CALL bs_env%para_env%max(peak)
         IF (peak <= budget .OR. n_batches == max_batches) EXIT
         ! More batches only repeat the per-batch work once the memory left is not held by the grid
         ! pairs.
         IF (previous_peak - peak < 0.01_dp*budget) THEN
            n_batches = previous_batches
            peak = previous_peak
            EXIT
         END IF
         previous_peak = peak
         previous_batches = n_batches
         n_batches = MIN(max_batches, 2*n_batches)
      END DO
      IF (peak > budget) THEN
         CPWARN("RPA "//quantity//": estimated memory exceeds the available memory")
      END IF
      IF (bs_env%unit_nr > 0 .AND. n_batches > 1) THEN
         WRITE (bs_env%unit_nr, '(T2,A,T71,I10)') &
            'RPA '//quantity//': batches of grid columns of the grid pairs', n_batches
      END IF

   END FUNCTION rpa_derivative_pair_batches

! **************************************************************************************************
!> \brief Θ_pq(k) and Θ̃_pq(k): the first-order change of E_c^RPA with the Kohn-Sham orbitals and
!>        eigenvalues of the SCF mesh. With
!>
!>          χ_ll'(R,iτ) = s G^occ_ll'(R,iτ) G^emp_ll'(R,iτ),
!>          G_ll'(k,iτ) = Σ_n ψ_nk(r_l) ψ_nk(r_l')* g_n(τ),
!>
!>        where g^occ_n(τ) = exp(-τ|ε_nk - ε_F|) for occupied and 0 for empty n (g^emp the other
!>        way round), and the adjoint A_ll'(R,iτ) = dE_c/dχ_ll'(R,iτ) on the grid pairs (W_PQ_tau
!>        of compute_W0 on the cells R of compute_chi),
!>
!>          Θ_pq(k) = (s/N_k) Σ_τ [J^emp_pq(k,iτ) g^occ_pq + J^occ_pq(k,iτ) g^emp_pq],
!>          J_pq(k,iτ) = ⟨ψ_pk|A G|ψ_qk⟩,
!>
!>        J^emp built from G^emp, J^occ from G^occ, and the divided differences
!>        g_pq = (g_p - g_q)/(ε_p - ε_q), g_pp = dg/dε; Θ̃ uses ε g instead of g,
!>        Θ_nn(k) = dE_c/dε_nk.
!>        At fixed C and ε, E_c depends on the AO values ϕ_μ(k,r_l) through
!>        ψ_nk(r_l) = Σ_μ ϕ_μ(k,r_l) C_μnk:
!>
!>          dE_c = 2 Re Σ_kμl Ξ_lμ(k) dϕ_μ(k,r_l),
!>          Ξ_lμ(k) = (s/N_k) Σ_τ Σ_n [A G ψ_nk]_l* g_n(τ) C_μnk,
!>
!>        with G^emp for occupied n and G^occ for empty n.
!>        Θ, Θ̃ and Ξ include E^EXX and Θ, Θ̃ the energy Σ_k Σ_i ⟨ψ_ik|O|ψ_ik⟩ s/N_k of a one-body
!>        operator O (-v_xc for -E_xc[n]), i.e. they belong to E_c + E^EXX + that energy.
!>
!> \param bs_env SCF mesh, imaginary-time grid, RI-RS grid, spin degeneracy s and para_env that
!>        owns the k points
!> \param gwkp_env W_PQ_tau = dE_c/dχ_PQ(q,iτ) of the solved q, ψ_nk(r_l) of the SCF mesh
!> \param one_body_mo ⟨ψ_pk|O|ψ_qk⟩, indexed (p, q, local k, spin) as theta
!> \param theta Θ_pq(k), indexed (p, q, local k, spin), for the k points owned in bs_env%para_env,
!>        MOD(k-1,P)
!> \param theta_energy Θ̃_pq(k), same layout
!> \param xi Ξ_lμ(k), indexed (l, μ, local k, spin)
! **************************************************************************************************
   SUBROUTINE compute_rpa_theta(bs_env, gwkp_env, one_body_mo, theta, theta_energy, xi)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(INOUT), TARGET             :: gwkp_env
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(INOUT)       :: one_body_mo(:, :, :, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: theta(:, :, :, :), &
                                                            theta_energy(:, :, :, :), &
                                                            xi(:, :, :, :)

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'compute_rpa_theta'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: J_psi(:, :, :), mo_coeff(:, :, :, :), &
                                                            values_k(:, :, :)
      INTEGER :: first_col, handle, i_batch, i_component, i_t, il, iq, ispin, last_col, n_ao, &
         n_cells, n_grid, n_pair_batches, n_rank, nkp, nkp_local
      INTEGER(KIND=int_8)                                :: n_pairs_total
      INTEGER, ALLOCATABLE                               :: full_cells(:, :), k_counts(:), k_order(:)
      LOGICAL, ALLOCATABLE                               :: all_k(:), cell_active(:)
      REAL(KIND=dp)                                      :: batch_fraction, fixed_bytes, tau
      REAL(KIND=dp), ALLOCATABLE                         :: green_norms(:, :), W_R(:, :, :)
      TYPE(gw_pair_fft_work_type)                        :: fft_work
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(ri_q_matrix_block_type), ALLOCATABLE          :: minus_coulomb_q(:)

      CALL timeset(routineN, handle)

      para_env => bs_env%para_env
      nkp = bs_env%nkp_scf_desymm
      n_ao = bs_env%n_ao
      n_grid = bs_env%ri_rs%n_grid_points
      n_rank = para_env%num_pe
      n_pairs_total = INT(n_grid, int_8)*(n_grid + 1)/2
      CALL build_full_cell_grid(bs_env, full_cells)
      n_cells = SIZE(full_cells, 2)
      ALLOCATE (all_k(nkp), SOURCE=.TRUE.)
      CALL mesh_points_in_exchange_order(all_k, n_rank, 1, k_order, k_counts)
      nkp_local = k_counts(para_env%mepos)
      ! A G ψ, the MO coefficients, Θ, Θ̃ and Ξ; W_PQ_tau and ψ_nk(r_l) are already counted in the
      ! available memory.
      fixed_bytes = complex_bytes*REAL(n_grid, dp)*REAL(n_ao, &
                                                        dp)*REAL(nkp_local*(1 + bs_env%n_spin), &
                                                                 dp) + &
                    complex_bytes*REAL(n_ao, dp)**2*REAL(nkp_local*3*bs_env%n_spin, dp)
      n_pair_batches = rpa_derivative_pair_batches(bs_env, gwkp_env, fixed_bytes, 'Θ(iτ)')
      ALLOCATE (J_psi(n_grid, n_ao, nkp_local))
      ALLOCATE (theta(n_ao, n_ao, nkp_local, bs_env%n_spin), SOURCE=z_zero)
      ALLOCATE (theta_energy(n_ao, n_ao, nkp_local, bs_env%n_spin), SOURCE=z_zero)
      ALLOCATE (xi(n_grid, n_ao, nkp_local, bs_env%n_spin), SOURCE=z_zero)
      ALLOCATE (green_norms(n_cells, 2), cell_active(n_cells))
      CALL owned_mo_coefficients(bs_env, bs_env%cfm_mo_coeff_kp(1:nkp, :), mo_coeff)
      ! E^EXX = Σ_R Σ_ll' V_ll'(R) Φ_l'l(R) with Φ = -(s/2) D², D = G^occ(iτ = 0), and V the grid
      ! transform of Z K Zᴴ, K = M⁻¹ V M⁻¹: dE^EXX/dD = -s V D, the term of Θ and Ξ with A -> -K
      ! and G^occ at τ = 0.
      CALL coulomb_factor_to_interaction(gwkp_env%metric_coulomb_factor, minus_coulomb_q)
      DO iq = 1, SIZE(minus_coulomb_q)
         minus_coulomb_q(iq)%values(:, :, :) = -minus_coulomb_q(iq)%values
      END DO

      CALL start_time_loop_progress(bs_env, 'Θ(iτ)', 'k points of G and S', 1, n_rank, &
                                    INT(n_pair_batches*bs_env%n_spin, int_8)* &
                                    INT(4*bs_env%num_time_freq_points + 2, int_8)*INT(nkp, int_8))
      ! Θ, Θ̃ and Ξ are sums over the grid pairs: each batch of grid columns adds its pairs.
      last_col = 0
      DO i_batch = 1, n_pair_batches
         first_col = last_col + 1
         CALL grid_pair_indices(INT(n_pairs_total*i_batch/n_pair_batches), il, last_col)
         batch_fraction = REAL(INT(last_col, int_8)*(last_col + 1)/2 - &
                               INT(first_col - 1, int_8)*first_col/2, dp)/ &
                          REAL(n_pairs_total, dp)
         CALL prepare_pair_fft(bs_env, full_cells, first_col, last_col, para_env, fft_work, &
                               .FALSE., k_order, &
                               gwkp_env%q_partner)
         ALLOCATE (values_k(fft_work%n_pairs, 1, nkp), W_R(fft_work%n_pairs, 1, n_cells))
         DO i_t = 1, bs_env%num_time_freq_points
            CALL project_auxiliary_q_to_fft_pairs(n_grid, bs_env%n_RI, gwkp_env%Z_lP_q, &
                                                  gwkp_env%W_PQ_tau, i_t, &
                                                  para_env, fft_work, values_k)
            CALL k_to_grid_pairs(values_k, fft_work, values_R=W_R)
            tau = bs_env%time_frequency_grid%imaginary_time(i_t)
            DO ispin = 1, bs_env%n_spin
               ! The cells of χ in compute_chi need the norms of both G before the first product is
               ! transformed. k_to_grid_pairs writes G A into the FFT input of fft_work, so each
               ! product is transformed at once. i_component = 1: J^occ from G^occ, multiplied by
               ! g^emp_pq; 2: J^emp, multiplied by g^occ_pq
               CALL build_green_pairs(bs_env, gwkp_env%psi_lm_k(:, :, :, ispin), para_env, tau, &
                                      ispin, .FALSE., &
                                      fft_work, values_k)
               CALL k_to_grid_pairs(values_k, fft_work, norm_squared=green_norms(:, 2))
               DO i_component = 1, 2
                  CALL build_green_pairs(bs_env, gwkp_env%psi_lm_k(:, :, :, ispin), para_env, &
                                         tau, ispin, &
                                         i_component == 1, fft_work, values_k)
                  IF (i_component == 1) THEN
                     CALL k_to_grid_pairs(values_k, fft_work, multiply_R=W_R, &
                                          product_scale=1.0_dp, &
                                          norm_squared=green_norms(:, 1))
                     CALL para_env%sum(green_norms)
                     green_norms(:, :) = green_norms/batch_fraction
                     cell_active(:) = .NOT. (SQRT(green_norms(:, 1))/REAL(bs_env%n_atom, dp)**2 < &
                                             bs_env%eps_filter) .AND. &
                                      .NOT. (SQRT(green_norms(:, 2))/REAL(bs_env%n_atom, dp)**2 < &
                                             bs_env%eps_filter)
                  ELSE
                     CALL k_to_grid_pairs(values_k, fft_work, multiply_R=W_R, product_scale=1.0_dp)
                  END IF
                  CALL execute_pair_fft(fft_work, values_k, cell_active, &
                                        'RPA Θ: product A G of a time point')
                  J_psi(:, :, :) = z_zero
                  CALL add_grid_pair_matrices_times_vectors(values_k, para_env, fft_work, &
                                                            k_counts, &
                                                            gwkp_env%psi_lm_k(:, :, :, ispin), &
                                                            J_psi)
                  IF (ALLOCATED(gwkp_env%chi_zero_adjoint_g) .AND. i_batch == 1) THEN
                     CALL add_chi_zero_adjoint_times_green(bs_env, gwkp_env, i_t, ispin, &
                                                           i_component == 1, J_psi)
                  END IF
                  CALL accumulate_theta_and_xi(bs_env, gwkp_env, ispin, tau, i_component == 2, &
                                               J_psi, mo_coeff, &
                                               theta, theta_energy, xi)
                  CALL count_time_loop_k_points(bs_env, INT(nkp, int_8))
               END DO
            END DO
         END DO
         CALL project_auxiliary_q_to_fft_pairs(n_grid, bs_env%n_RI, gwkp_env%Z_lP_q, &
                                               minus_coulomb_q, 1, &
                                               para_env, fft_work, values_k)
         CALL k_to_grid_pairs(values_k, fft_work, values_R=W_R)
         cell_active(:) = .TRUE.
         DO ispin = 1, bs_env%n_spin
            CALL build_green_pairs(bs_env, gwkp_env%psi_lm_k(:, :, :, ispin), para_env, 0.0_dp, &
                                   ispin, .TRUE., &
                                   fft_work, values_k)
            CALL k_to_grid_pairs(values_k, fft_work, multiply_R=W_R, product_scale=1.0_dp)
            CALL execute_pair_fft(fft_work, values_k, cell_active, &
                                  'RPA Θ: product of E^EXX')
            J_psi(:, :, :) = z_zero
            CALL add_grid_pair_matrices_times_vectors(values_k, para_env, fft_work, k_counts, &
                                                      gwkp_env%psi_lm_k(:, :, :, ispin), J_psi)
            ! the one-body operator belongs to no grid pair, it is added once
            IF (i_batch == 1) THEN
               CALL accumulate_theta_and_xi(bs_env, gwkp_env, ispin, 0.0_dp, .TRUE., J_psi, &
                                            mo_coeff, &
                                            theta, theta_energy, xi, one_body_mo)
            ELSE
               CALL accumulate_theta_and_xi(bs_env, gwkp_env, ispin, 0.0_dp, .TRUE., J_psi, &
                                            mo_coeff, &
                                            theta, theta_energy, xi)
            END IF
            CALL count_time_loop_k_points(bs_env, INT(nkp, int_8))
         END DO
         CALL release_pair_fft(fft_work)
         DEALLOCATE (values_k, W_R)
      END DO
      gwkp_env%k_points_total = 0
      IF (ALLOCATED(gwkp_env%chi_zero_adjoint_g)) THEN
         DEALLOCATE (gwkp_env%chi_zero_adjoint_g, gwkp_env%chi_zero_adjoint_h, &
                     gwkp_env%chi_zero_adjoint_beta)
      END IF
      CALL add_exchange_singular_orbital_energy_derivative(bs_env, theta, theta_energy)
      IF (ALLOCATED(gwkp_env%intraband_fit_adjoint)) THEN
         CALL add_intraband_density_derivative(bs_env, gwkp_env, J_psi, mo_coeff, theta, &
                                               theta_energy, xi)
      END IF

      DEALLOCATE (full_cells, all_k, k_order, k_counts, minus_coulomb_q, J_psi, mo_coeff, &
                  green_norms, &
                  cell_active)
      DEALLOCATE (one_body_mo)

      CALL timestop(handle)

   END SUBROUTINE compute_rpa_theta

! **************************************************************************************************
!> \brief Adds the terms of one time point, spin and Green's function to Θ, Θ̃ and Ξ of
!>        compute_rpa_theta:
!>
!>          J_pq(k) = ⟨ψ_pk|J ψ_qk⟩ (+ ⟨ψ_pk|O|ψ_qk⟩),
!>          Θ_pq(k) += (s/N_k) g_pq J_pq(k),   Θ̃_pq(k) += (s/N_k) (εg)_pq J_pq(k),
!>          Ξ_lμ(k) += (s/N_k) Σ_n [J ψ_nk]_l* g_n C_μnk,
!>
!>        J ψ_nk = A G ψ_nk on the grid, with the divided differences g_pq, (εg)_pq of
!>        green_divided_differences.
!>
!> \param bs_env SCF mesh, occupations, Fermi level, spin degeneracy s and para_env that owns the k
!>        points
!> \param gwkp_env ψ_nk(r_l) and ε_nk of the SCF mesh
!> \param ispin spin of the orbitals
!> \param tau imaginary time τ of g_n(τ)
!> \param occupied g_n of the occupied orbitals
!> \param J_psi A G ψ_nk on the grid, indexed (l, n, local k)
!> \param mo_coeff C_μnk, indexed (μ, n, local k, spin)
!> \param theta Θ_pq(k), indexed (p, q, local k, spin)
!> \param theta_energy Θ̃_pq(k), same layout as theta
!> \param xi Ξ_lμ(k), indexed (l, μ, local k, spin)
!> \param one_body_mo ⟨ψ_pk|O|ψ_qk⟩, indexed (p, q, local k, spin)
!> \param intraband g_n = f_n (1 - f_n) of the density of the pairs n = m instead of g_n(τ)
! **************************************************************************************************
   SUBROUTINE accumulate_theta_and_xi(bs_env, gwkp_env, ispin, tau, occupied, J_psi, mo_coeff, &
                                      theta, theta_energy, xi, one_body_mo, intraband)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(IN)                        :: gwkp_env
      INTEGER, INTENT(IN)                                :: ispin
      REAL(KIND=dp), INTENT(IN)                          :: tau
      LOGICAL, INTENT(IN)                                :: occupied
      COMPLEX(KIND=dp), INTENT(IN)                       :: J_psi(:, :, :), mo_coeff(:, :, :, :)
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: theta(:, :, :, :), &
                                                            theta_energy(:, :, :, :), &
                                                            xi(:, :, :, :)
      COMPLEX(KIND=dp), INTENT(IN), OPTIONAL             :: one_body_mo(:, :, :, :)
      LOGICAL, INTENT(IN), OPTIONAL                      :: intraband

      COMPLEX(KIND=dp), ALLOCATABLE                      :: J_pq(:, :), scaled_J_psi(:, :)
      INTEGER                                            :: ikp, ikp_local, n, n_ao, n_grid, n_rank, &
                                                            nkp
      LOGICAL                                            :: intraband_weight
      REAL(KIND=dp)                                      :: weight
      REAL(KIND=dp), ALLOCATABLE                         :: divided(:, :), divided_energy(:, :), &
                                                            green_factor(:)

      n_ao = bs_env%n_ao
      n_grid = bs_env%ri_rs%n_grid_points
      nkp = bs_env%nkp_scf_desymm
      n_rank = bs_env%para_env%num_pe
      weight = bs_env%spin_degeneracy/REAL(nkp, dp)
      intraband_weight = .FALSE.
      IF (PRESENT(intraband)) intraband_weight = intraband
      ALLOCATE (J_pq(n_ao, n_ao), scaled_J_psi(n_grid, n_ao), divided(n_ao, n_ao), &
                divided_energy(n_ao, n_ao), &
                green_factor(n_ao))
      DO ikp = bs_env%para_env%mepos + 1, nkp, n_rank
         ikp_local = (ikp - 1)/n_rank + 1
         CALL zgemm('C', 'N', n_ao, n_ao, n_grid, z_one, &
                    gwkp_env%psi_lm_k(:, :, ikp_local, ispin), n_grid, &
                    J_psi(:, :, ikp_local), n_grid, z_zero, J_pq, n_ao)
         IF (PRESENT(one_body_mo)) J_pq(:, :) = J_pq + one_body_mo(:, :, ikp_local, ispin)
         IF (intraband_weight) THEN
            CALL intraband_divided_differences(bs_env, gwkp_env%eigenvalues_G(:, ikp, ispin), &
                                               ispin, green_factor, divided, divided_energy)
         ELSE
            CALL green_divided_differences(bs_env, gwkp_env%eigenvalues_G(:, ikp, ispin), ispin, &
                                           tau, occupied, &
                                           green_factor, divided, divided_energy)
         END IF
         DO n = 1, n_ao
            scaled_J_psi(:, n) = CONJG(J_psi(:, n, ikp_local))*weight*green_factor(n)
         END DO
         CALL zgemm('N', 'T', n_grid, n_ao, n_ao, z_one, scaled_J_psi, n_grid, &
                    mo_coeff(:, :, ikp_local, ispin), &
                    n_ao, z_one, xi(:, :, ikp_local, ispin), n_grid)
         theta(:, :, ikp_local, ispin) = theta(:, :, ikp_local, ispin) + weight*divided*J_pq
         theta_energy(:, :, ikp_local, ispin) = theta_energy(:, :, ikp_local, ispin) + &
                                                weight*divided_energy*J_pq
      END DO
      DEALLOCATE (J_pq, scaled_J_psi, divided, divided_energy, green_factor)

   END SUBROUTINE accumulate_theta_and_xi

! **************************************************************************************************
!> \brief Finite temperature: adds to Θ, Θ̃ and Ξ the derivative of E_c through the density of the
!>        pairs n = m and their number (compute_charge_leak_q0),
!>
!>          dE_c = 2 Re(aᴴ dŶ) + b dN,   Ŷ = Z(0)ᴴ ρ,
!>          ρ_l = (s/N_k) Σ_kn f_nk (1 - f_nk) |ψ_nk(r_l)|²,   N = (s/N_k) Σ_kn f_nk (1 - f_nk),
!>
!>        with a, b of chi_adjoint_to_time. At fixed Z(0), dE_c = Σ_l h_l dρ_l + b dN, h = 2 Re(Z(0) a):
!>        ρ is the diagonal of a Green's function with g_n = f(1 - f), so h ψ_nk enters
!>        accumulate_theta_and_xi like A G ψ_nk; N depends only on the orbital energies,
!>        Θ_nn(k) += (s/N_k) b f'(1 - 2f), Θ̃_nn(k) += ε_nk times that. The Z(0) part is added in
!>        compute_chi_z_adjoint.
!> \param bs_env SCF mesh, Fermi level, k_B T, spin degeneracy s and para_env that owns the k points
!> \param gwkp_env Z(0), ψ_nk(r_l), ε_nk, intraband_fit_adjoint a, intraband_count_adjoint b
!> \param J_psi work array, indexed (l, n, local k)
!> \param mo_coeff C_μnk, indexed (μ, n, local k, spin)
!> \param theta Θ_pq(k), indexed (p, q, local k, spin)
!> \param theta_energy Θ̃_pq(k), same layout as theta
!> \param xi Ξ_lμ(k), indexed (l, μ, local k, spin)
! **************************************************************************************************
   SUBROUTINE add_intraband_density_derivative(bs_env, gwkp_env, J_psi, mo_coeff, theta, &
                                               theta_energy, xi)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(IN)                        :: gwkp_env
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: J_psi(:, :, :)
      COMPLEX(KIND=dp), INTENT(IN)                       :: mo_coeff(:, :, :, :)
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: theta(:, :, :, :), &
                                                            theta_energy(:, :, :, :), &
                                                            xi(:, :, :, :)

      INTEGER                                            :: ikp, ikp_local, ispin, n, n_rank
      REAL(KIND=dp)                                      :: derivative, energy, occupation
      REAL(KIND=dp), ALLOCATABLE                         :: h(:)

      n_rank = bs_env%para_env%num_pe
      ALLOCATE (h(bs_env%ri_rs%n_grid_points))
      h(:) = 2.0_dp*REAL(MATMUL(gwkp_env%Z_lP_zero(:, 2:, 1), gwkp_env%intraband_fit_adjoint), dp)
      DO ispin = 1, bs_env%n_spin
         DO ikp = bs_env%para_env%mepos + 1, bs_env%nkp_scf_desymm, n_rank
            ikp_local = (ikp - 1)/n_rank + 1
            DO n = 1, bs_env%n_ao
               J_psi(:, n, ikp_local) = h*gwkp_env%psi_lm_k(:, n, ikp_local, ispin)
               energy = gwkp_env%eigenvalues_G(n, ikp, ispin) - bs_env%e_fermi(ispin)
               occupation = orbital_occupation(energy, bs_env%kT, bs_env%temperature)
               derivative = -bs_env%spin_degeneracy/REAL(bs_env%nkp_scf_desymm, dp)* &
                            gwkp_env%intraband_count_adjoint*occupation* &
                            orbital_occupation(-energy, bs_env%kT, bs_env%temperature)* &
                            (1.0_dp - 2.0_dp*occupation)/bs_env%kT
               theta(n, n, ikp_local, ispin) = theta(n, n, ikp_local, ispin) + derivative
               theta_energy(n, n, ikp_local, ispin) = theta_energy(n, n, ikp_local, ispin) + &
                                                      gwkp_env%eigenvalues_G(n, ikp, ispin)*derivative
            END DO
         END DO
         CALL accumulate_theta_and_xi(bs_env, gwkp_env, ispin, 0.0_dp, .TRUE., J_psi, mo_coeff, &
                                      theta, theta_energy, xi, intraband=.TRUE.)
      END DO
      DEALLOCATE (h)

   END SUBROUTINE add_intraband_density_derivative

! **************************************************************************************************
!> \brief Right-hand side of the adjoint RI-RS equations in imaginary time:
!>        R_lP(q) = Σ_t Σ_l'Q χ_ll'(q,iτ_t) Z_l'Q(q) A_QP(q,iτ_t)
!>        with A = dE_c/dχ_PQ(q,iτ) from compute_W0. At fixed orbitals, χ_PQ = Zᴴ χ Z gives
!>        dE_c = (1/N_k) Σ_q 2 Re Σ_lP R_lP(q)* dZ_lP(q). χ_ll'(q,iτ) is recomputed on the cells of
!>        compute_chi, for the q points solved there (-q gives R(q)*). E^EXX adds R += Φ Z K and
!>        Φ_PQ to gamma_K (dE^EXX/dK), so that R, B and the metric adjoints belong to E_c + E^EXX.
!> \param bs_env SCF mesh, imaginary-time grid, RI-RS grid, spin degeneracy s and para_env
!> \param gwkp_env W_PQ_tau = A of the solved q, Z_lP_q and ψ_nk(r_l) of the SCF mesh
!> \param chi_z_adjoint R_lP(q), indexed
!>        (l, P, solved q owned by this rank, MOD(q,P), in the order of gwkp_env%q_slot)
! **************************************************************************************************
   SUBROUTINE compute_chi_z_adjoint(bs_env, gwkp_env, chi_z_adjoint)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(INOUT), TARGET             :: gwkp_env
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: chi_z_adjoint(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_chi_z_adjoint'

      COMPLEX(KIND=dp), ALLOCATABLE :: chi_grid_q(:, :, :), G_grid_k(:, :, :), interaction(:, :), &
         interaction_metric_basis(:, :), z_interaction(:, :, :)
      INTEGER :: first_col, handle, i_batch, i_t, ikp, il, iq_local, iq_zero, ispin, last_col, &
         n_cells, n_grid, n_pair_batches, n_q_local, n_q_needed, n_RI, nkp
      INTEGER(KIND=int_8)                                :: n_pairs_total
      INTEGER, ALLOCATABLE                               :: full_cells(:, :), needed_q(:), &
                                                            q_counts(:)
      LOGICAL, ALLOCATABLE                               :: cell_active(:), needed(:)
      REAL(KIND=dp)                                      :: batch_fraction, &
                                                            discarded_projection_seconds, &
                                                            fixed_bytes, tau
      REAL(KIND=dp), ALLOCATABLE                         :: green_norms(:, :)
      TYPE(gw_pair_fft_work_type)                        :: fft_work
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(ri_q_matrix_block_type), ALLOCATABLE          :: coulomb_interaction_q(:), &
                                                            exchange_chi_q(:)

      CALL timeset(routineN, handle)

      para_env => bs_env%para_env
      nkp = bs_env%nkp_scf_desymm
      n_grid = bs_env%ri_rs%n_grid_points
      n_RI = bs_env%n_RI
      n_q_local = SIZE(gwkp_env%Z_lP_q, 3)
      n_pairs_total = INT(n_grid, int_8)*(n_grid + 1)/2
      CALL build_full_cell_grid(bs_env, full_cells)
      n_cells = SIZE(full_cells, 2)
      ALLOCATE (needed(nkp))
      needed(:) = gwkp_env%q_slot > 0
      CALL mesh_points_in_exchange_order(needed, para_env%num_pe, 0, needed_q, q_counts)
      n_q_needed = SIZE(needed_q)
      CPASSERT(q_counts(para_env%mepos) == n_q_local)
      ! R(q), Z A of one τ, K(q) and Φ_PQ(q); W_PQ_tau and Z_lP_q are already counted in the
      ! available memory.
      fixed_bytes = complex_bytes*REAL(n_grid, dp)*REAL(n_RI, dp)*REAL(2*n_q_local, dp) + &
                    2.0_dp*real_bytes*REAL(n_RI, dp)**2*REAL(n_q_local, dp)
      n_pair_batches = rpa_derivative_pair_batches(bs_env, gwkp_env, fixed_bytes, 'dE_c/dZ_lP(q)')
      ALLOCATE (chi_z_adjoint(n_grid, n_RI, n_q_local), SOURCE=z_zero)
      ALLOCATE (z_interaction(n_grid, n_RI, n_q_local), interaction(n_RI, n_RI), &
                interaction_metric_basis(n_RI, n_RI))
      ALLOCATE (green_norms(n_cells, 2), cell_active(n_cells))
      ! E^EXX = (1/N_k) Σ_q Tr[K(q) Φ_PQ(q)], Φ_PQ = Zᴴ Φ Z with Φ_ll'(R) = -(s/2) D_ll'(R)²,
      ! D = G^occ(iτ = 0): R += Φ Z K, and dE^EXX/dK = Φ_PQ/N_k is added to gamma_K
      CALL coulomb_factor_to_interaction(gwkp_env%metric_coulomb_factor, coulomb_interaction_q)
      ALLOCATE (exchange_chi_q(n_q_local))
      DO iq_local = 1, n_q_local
         ALLOCATE (exchange_chi_q(iq_local)%values(n_RI, n_RI, 1), SOURCE=0.0_dp)
      END DO

      CALL start_time_loop_progress(bs_env, 'dE_c/dZ_lP(q)', 'k points of G and q points of χ', 1, &
                                    para_env%num_pe, &
                                    INT(n_pair_batches*bs_env%n_spin, int_8)* &
                                    INT(bs_env%num_time_freq_points*(2*nkp + n_q_needed) + nkp + &
                                        n_q_needed, int_8))
      ! R is a sum over the grid pairs: each batch of grid columns adds its pairs.
      last_col = 0
      DO i_batch = 1, n_pair_batches
         first_col = last_col + 1
         CALL grid_pair_indices(INT(n_pairs_total*i_batch/n_pair_batches), il, last_col)
         batch_fraction = REAL(INT(last_col, int_8)*(last_col + 1)/2 - &
                               INT(first_col - 1, int_8)*first_col/2, dp)/ &
                          REAL(n_pairs_total, dp)
         CALL prepare_pair_fft(bs_env, full_cells, first_col, last_col, para_env, fft_work, &
                               .FALSE., needed_q)
         ALLOCATE (G_grid_k(fft_work%n_pairs, 1, nkp), chi_grid_q(fft_work%n_pairs, 1, n_q_needed))
         DO i_t = 1, bs_env%num_time_freq_points
            DO iq_local = 1, n_q_local
               CALL hermitian_columns_from_real(gwkp_env%W_PQ_tau(iq_local)%values(:, :, i_t), 1, &
                                                n_RI, interaction)
               CALL zgemm('N', 'N', n_grid, n_RI, n_RI, z_one, gwkp_env%Z_lP_q(:, :, iq_local), &
                          n_grid, interaction, &
                          n_RI, z_zero, z_interaction(:, :, iq_local), n_grid)
            END DO
            tau = bs_env%time_frequency_grid%imaginary_time(i_t)
            DO ispin = 1, bs_env%n_spin
               ! χ_ll'(q,iτ) on the cells of compute_chi
               CALL build_green_pairs(bs_env, gwkp_env%psi_lm_k(:, :, :, ispin), para_env, tau, &
                                      ispin, &
                                      .TRUE., fft_work, G_grid_k)
               CALL k_to_grid_pairs(G_grid_k, fft_work, norm_squared=green_norms(:, 1))
               CALL build_green_pairs(bs_env, gwkp_env%psi_lm_k(:, :, :, ispin), para_env, tau, &
                                      ispin, &
                                      .FALSE., fft_work, G_grid_k)
               CALL k_to_grid_pairs(G_grid_k, fft_work, norm_squared=green_norms(:, 2), &
                                    product_scale=bs_env%spin_degeneracy)
               CALL para_env%sum(green_norms)
               green_norms(:, :) = green_norms/batch_fraction
               cell_active(:) = .NOT. (SQRT(green_norms(:, 1))/REAL(bs_env%n_atom, dp)**2 < &
                                       bs_env%eps_filter) .AND. &
                                .NOT. (SQRT(green_norms(:, 2))/REAL(bs_env%n_atom, dp)**2 < &
                                       bs_env%eps_filter)
               CALL execute_pair_fft(fft_work, chi_grid_q, cell_active, &
                                     'RPA χ Z A: product G^occ G^emp of a time point')
               CALL add_grid_pair_matrices_times_vectors(chi_grid_q, para_env, fft_work, &
                                                         q_counts, z_interaction, &
                                                         chi_z_adjoint)
               CALL count_time_loop_k_points(bs_env, INT(n_q_needed, int_8))
            END DO
         END DO
         DO iq_local = 1, n_q_local
            CALL hermitian_columns_from_real(coulomb_interaction_q(iq_local)%values(:, :, 1), 1, &
                                             n_RI, interaction)
            CALL zgemm('N', 'N', n_grid, n_RI, n_RI, z_one, gwkp_env%Z_lP_q(:, :, iq_local), &
                       n_grid, interaction, &
                       n_RI, z_zero, z_interaction(:, :, iq_local), n_grid)
         END DO
         cell_active(:) = .TRUE.
         DO ispin = 1, bs_env%n_spin
            CALL build_green_pairs(bs_env, gwkp_env%psi_lm_k(:, :, :, ispin), para_env, 0.0_dp, &
                                   ispin, &
                                   .TRUE., fft_work, G_grid_k)
            CALL k_to_grid_pairs(G_grid_k, fft_work)
            CALL k_to_grid_pairs(G_grid_k, fft_work, product_scale=-0.5_dp*bs_env%spin_degeneracy)
            CALL execute_pair_fft(fft_work, chi_grid_q, cell_active, &
                                  'RPA χ Z A: exchange product of E^EXX')
            CALL add_grid_pair_matrices_times_vectors(chi_grid_q, para_env, fft_work, q_counts, &
                                                      z_interaction, &
                                                      chi_z_adjoint)
            CALL project_fft_pairs_to_chi(chi_grid_q, para_env, fft_work, q_counts, n_grid, n_RI, &
                                          gwkp_env%Z_lP_q, &
                                          exchange_chi_q, 1, 1, 1, discarded_projection_seconds)
            CALL count_time_loop_k_points(bs_env, INT(n_q_needed, int_8))
         END DO
         CALL release_pair_fft(fft_work)
         DEALLOCATE (G_grid_k, chi_grid_q)
      END DO
      gwkp_env%k_points_total = 0
      ! E^EXX = (1/N_k) Σ_q Tr[K(q) Φ_PQ(q)] for compute_exchange_energy_ri_rs; -q is not solved and
      ! counts in its partner q
      gwkp_env%e_exx_from_exchange_adjoint = 0.0_dp
      DO ikp = 1, nkp
         IF (gwkp_env%q_slot(ikp) == 0) CYCLE
         IF (MODULO(ikp, para_env%num_pe) /= para_env%mepos) CYCLE
         iq_local = gwkp_env%q_slot(ikp)
         CALL hermitian_columns_from_real(coulomb_interaction_q(iq_local)%values(:, :, 1), 1, &
                                          n_RI, interaction_metric_basis)
         CALL hermitian_columns_from_real(exchange_chi_q(iq_local)%values(:, :, 1), 1, n_RI, &
                                          interaction)
         gwkp_env%e_exx_from_exchange_adjoint = &
            gwkp_env%e_exx_from_exchange_adjoint + &
            MERGE(1.0_dp, 2.0_dp, gwkp_env%q_partner(ikp) == ikp)/REAL(nkp, dp)* &
            REAL(SUM(interaction_metric_basis*TRANSPOSE(interaction)), dp)
         ASSOCIATE (U => gwkp_env%metric_vectors(:, :, iq_local))
            CALL transform_with_vectors(U, .TRUE., interaction, interaction_metric_basis)
            gwkp_env%gamma_K(:, :, iq_local) = gwkp_env%gamma_K(:, :, iq_local) + &
                                               interaction_metric_basis
         END ASSOCIATE
      END DO
      CALL para_env%sum(gwkp_env%e_exx_from_exchange_adjoint)

      DEALLOCATE (full_cells, needed, needed_q, q_counts, green_norms, cell_active, &
                  coulomb_interaction_q, &
                  exchange_chi_q, z_interaction, interaction, interaction_metric_basis)
      ! dE_c/dχ_PQ(q,iτ) and ψ_nk(r_l) are last used here
      DEALLOCATE (gwkp_env%W_PQ_tau, gwkp_env%psi_lm_k)
      ! Finite temperature: 2 Re(aᴴ dŶ), Ŷ = Z(0)ᴴ ρ, of add_intraband_density_derivative at fixed
      ! ρ is (1/N_k) 2 Re Σ_lP R_lP(0)* dZ_lP(0) with R(0) = N_k ρ aᴴ
      IF (ALLOCATED(gwkp_env%intraband_fit_adjoint)) THEN
         iq_zero = zero_q_index(bs_env)
         IF (iq_zero == 0) THEN
            CALL zgerc(n_grid, n_RI, CMPLX(REAL(nkp, dp), 0.0_dp, dp), &
                       CMPLX(gwkp_env%intraband_density, 0.0_dp, dp), 1, &
                       gwkp_env%intraband_fit_adjoint, 1, gwkp_env%chi_z_adjoint_zero, n_grid)
         ELSE IF (MODULO(iq_zero, para_env%num_pe) == para_env%mepos) THEN
            CALL zgerc(n_grid, n_RI, CMPLX(REAL(nkp, dp), 0.0_dp, dp), &
                       CMPLX(gwkp_env%intraband_density, 0.0_dp, dp), 1, &
                       gwkp_env%intraband_fit_adjoint, 1, &
                       chi_z_adjoint(:, :, gwkp_env%q_slot(iq_zero)), n_grid)
         END IF
         DEALLOCATE (gwkp_env%intraband_density, gwkp_env%intraband_fit_adjoint)
      END IF

      CALL timestop(handle)

   END SUBROUTINE compute_chi_z_adjoint

! **************************************************************************************************
!> \brief Even k meshes: adds the q = 0 term
!>
!>          (1/N_k) Σ_l' A0_ll'(iτ_t) G_ll'(k,iτ_t) ψ_nk(r_l')
!>
!>        to A G ψ_nk (J_psi) of compute_rpa_theta, with the adjoint of χ_ll'(q=0,iτ_t) on the grid
!>
!>          A0_ll'(iτ_t) = g_l (β_t g_l' - h_l't)* - h_lt g_l'*
!>
!>        (g, h_t, β_t of chi_zero_adjoint_without_mesh_point) and
!>        G_ll'(k,iτ) = Σ_m ψ_mk(r_l) g_m(τ) ψ_mk(r_l')* of the occupied or empty band range of
!>        occupied_and_empty_band_range with the factors g_m(τ) of build_green_pairs.
!>
!> \param bs_env SCF mesh, occupations, Fermi level, imaginary times and para_env that owns the k
!>        points
!> \param gwkp_env chi_zero_adjoint_g, chi_zero_adjoint_h, chi_zero_adjoint_beta, ψ_nk(r_l) of the
!>        SCF mesh
!> \param i_t index t of the imaginary time
!> \param ispin spin of the orbitals
!> \param occupied G of the occupied orbitals
!> \param J_psi A G ψ_nk on the grid for the k points owned in bs_env%para_env, MOD(k-1,P), indexed
!>        (l, n, local k)
! **************************************************************************************************
   SUBROUTINE add_chi_zero_adjoint_times_green(bs_env, gwkp_env, i_t, ispin, occupied, J_psi)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(IN)                        :: gwkp_env
      INTEGER, INTENT(IN)                                :: i_t, ispin
      LOGICAL, INTENT(IN)                                :: occupied
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: J_psi(:, :, :)

      COMPLEX(KIND=dp), ALLOCATABLE                      :: green_psi(:, :), left(:, :), &
                                                            overlap(:, :), psi_right(:, :), &
                                                            right(:, :)
      INTEGER                                            :: first_band, first_empty, i_term, ikp, &
                                                            ikp_local, last_occupied, m, n, n_ao, &
                                                            n_bands, n_grid, n_rank, nkp
      REAL(KIND=dp)                                      :: tau_E
      REAL(KIND=dp), ALLOCATABLE                         :: green_factor(:)

      n_grid = bs_env%ri_rs%n_grid_points
      n_ao = bs_env%n_ao
      nkp = bs_env%nkp_scf_desymm
      n_rank = bs_env%para_env%num_pe
      CALL occupied_and_empty_band_range(bs_env, gwkp_env%eigenvalues_G(:, :, ispin), ispin, &
                                         last_occupied, first_empty)
      first_band = MERGE(1, first_empty, occupied)
      n_bands = MERGE(last_occupied, n_ao - first_empty + 1, occupied)
      IF (n_bands == 0) RETURN
      ! A0 = Σ_term left_term right_termᴴ
      ALLOCATE (left(n_grid, 2), right(n_grid, 2), green_factor(n_bands), &
                psi_right(n_grid, n_bands), &
                overlap(n_bands, n_ao), green_psi(n_grid, n_ao))
      left(:, 1) = gwkp_env%chi_zero_adjoint_g
      right(:, 1) = gwkp_env%chi_zero_adjoint_beta(i_t)*gwkp_env%chi_zero_adjoint_g - &
                    gwkp_env%chi_zero_adjoint_h(:, i_t)
      left(:, 2) = -gwkp_env%chi_zero_adjoint_h(:, i_t)
      right(:, 2) = gwkp_env%chi_zero_adjoint_g
      DO ikp = bs_env%para_env%mepos + 1, nkp, n_rank
         ikp_local = (ikp - 1)/n_rank + 1
         green_factor(:) = 0.0_dp
         DO m = 1, n_bands
            tau_E = gwkp_env%eigenvalues_G(first_band + m - 1, ikp, ispin) - bs_env%e_fermi(ispin)
            tau_E = green_function_half_exponent(bs_env, MERGE(tau_E, -tau_E, occupied), &
                                                 bs_env%time_frequency_grid%imaginary_time(i_t))
            IF (tau_E < bs_env%stabilize_exp) green_factor(m) = EXP(-2.0_dp*tau_E)
         END DO
         ASSOCIATE (psi => gwkp_env%psi_lm_k(:, :, ikp_local, ispin), &
                    psi_green => gwkp_env%psi_lm_k(:, first_band:first_band + n_bands - 1, &
                                                   ikp_local, ispin))
            DO i_term = 1, 2
               ! Σ_l' right_l'* G_ll' ψ_n(r_l') = Σ_m ψ_m(r_l) f_m ⟨ψ_m right|ψ_n⟩
               DO m = 1, n_bands
                  psi_right(:, m) = psi_green(:, m)*right(:, i_term)
               END DO
               CALL zgemm('C', 'N', n_bands, n_ao, n_grid, z_one, psi_right, n_grid, psi, n_grid, &
                          z_zero, overlap, n_bands)
               DO n = 1, n_ao
                  overlap(:, n) = overlap(:, n)*green_factor
               END DO
               CALL zgemm('N', 'N', n_grid, n_ao, n_bands, z_one, psi_green, n_grid, overlap, &
                          n_bands, &
                          z_zero, green_psi, n_grid)
               DO n = 1, n_ao
                  J_psi(:, n, ikp_local) = J_psi(:, n, ikp_local) + &
                                           left(:, i_term)*green_psi(:, n)/REAL(nkp, dp)
               END DO
            END DO
         END ASSOCIATE
      END DO
      DEALLOCATE (left, right, green_factor, psi_right, overlap, green_psi)

   END SUBROUTINE add_chi_zero_adjoint_times_green

! **************************************************************************************************
!> \brief Divided differences g_pq = (g_p - g_q)/(ε_p - ε_q) and (ε_p g_p - ε_q g_q)/(ε_p - ε_q) of
!>        the Green's function factor g_n(τ) = exp(-τ|ε_n - ε_F|) of the occupied (or empty)
!>        orbitals, g_n = 0 for the others; for ε_p = ε_q the derivatives dg/dε and g + ε dg/dε.
!>        At the electronic temperature k_B T, all orbitals have g_n(τ) = f_n e^{τ(ε_n-μ)}
!>        (occupied part) and (1 - f_n) e^{-τ(ε_n-μ)} (empty part), at fixed μ.
!> \param bs_env number of occupied orbitals n_occ, Fermi level, largest exponent stabilize_exp
!> \param eps ε_n of one k point and spin (Hartree), indexed (n)
!> \param ispin spin of the orbitals
!> \param tau imaginary time τ (1/Hartree)
!> \param occupied g of the occupied orbitals
!> \param green_factor g_n, indexed (n)
!> \param divided g_pq, indexed (p, q)
!> \param divided_energy the same for ε g, indexed (p, q)
! **************************************************************************************************
   SUBROUTINE green_divided_differences(bs_env, eps, ispin, tau, occupied, green_factor, divided, &
                                        divided_energy)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: eps(:)
      INTEGER, INTENT(IN)                                :: ispin
      REAL(KIND=dp), INTENT(IN)                          :: tau
      LOGICAL, INTENT(IN)                                :: occupied
      REAL(KIND=dp), INTENT(OUT)                         :: green_factor(:), divided(:, :), &
                                                            divided_energy(:, :)

      INTEGER                                            :: n, n_ao
      REAL(KIND=dp)                                      :: energy, half_exponent, other_part
      REAL(KIND=dp), ALLOCATABLE                         :: df(:)

      n_ao = bs_env%n_ao
      ALLOCATE (df(n_ao), SOURCE=0.0_dp)
      green_factor(:) = 0.0_dp
      DO n = 1, n_ao
         IF (bs_env%temperature == zero_temperature .AND. &
             ((n <= bs_env%n_occ(ispin)) .NEQV. occupied)) CYCLE
         ! y = ε_n - μ (occupied) or μ - ε_n (empty); g_n = f(y) e^{τy}
         energy = MERGE(1.0_dp, -1.0_dp, occupied)*(eps(n) - bs_env%e_fermi(ispin))
         half_exponent = green_function_half_exponent(bs_env, energy, tau)
         IF (half_exponent >= bs_env%stabilize_exp) CYCLE
         green_factor(n) = EXP(-2.0_dp*half_exponent)
         ! dg/dε = ±[τ - (1 - f(y))/k_BT] g, f' = -f (1 - f)/k_BT; at T = 0 ±τ g
         other_part = 0.0_dp
         IF (bs_env%temperature == finite_temperature) THEN
            other_part = orbital_occupation(-energy, bs_env%kT, bs_env%temperature)/bs_env%kT
         END IF
         df(n) = MERGE(1.0_dp, -1.0_dp, occupied)*(tau - other_part)*green_factor(n)
      END DO
      CALL divided_differences(eps, green_factor, df, divided, divided_energy)
      DEALLOCATE (df)

   END SUBROUTINE green_divided_differences

! **************************************************************************************************
!> \brief green_divided_differences for the weight g_n = f_n (1 - f_n) of the density of the pairs
!>        n = m (compute_charge_leak_q0), dg/dε = f'(1 - 2f), f' = -f (1 - f)/k_BT, at fixed μ.
!> \param bs_env Fermi level, k_B T
!> \param eps ε_n of one k point and spin (Hartree), indexed (n)
!> \param ispin spin of the orbitals
!> \param green_factor g_n, indexed (n)
!> \param divided g_pq, indexed (p, q)
!> \param divided_energy (εg)_pq, indexed (p, q)
! **************************************************************************************************
   SUBROUTINE intraband_divided_differences(bs_env, eps, ispin, green_factor, divided, divided_energy)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: eps(:)
      INTEGER, INTENT(IN)                                :: ispin
      REAL(KIND=dp), INTENT(OUT)                         :: green_factor(:), divided(:, :), &
                                                            divided_energy(:, :)

      REAL(KIND=dp), ALLOCATABLE                         :: df(:), occupation(:)

      ALLOCATE (occupation(SIZE(eps)), df(SIZE(eps)))
      occupation(:) = orbital_occupation(eps - bs_env%e_fermi(ispin), bs_env%kT, bs_env%temperature)
      green_factor(:) = occupation*orbital_occupation(bs_env%e_fermi(ispin) - eps, bs_env%kT, &
                                                      bs_env%temperature)
      df(:) = -green_factor*(1.0_dp - 2.0_dp*occupation)/bs_env%kT
      CALL divided_differences(eps, green_factor, df, divided, divided_energy)
      DEALLOCATE (occupation, df)

   END SUBROUTINE intraband_divided_differences

! **************************************************************************************************
!> \brief Divided differences g_pq = (g_p - g_q)/(ε_p - ε_q) and (εg)_pq of a function g(ε) of the
!>        orbital energies; for ε_p = ε_q the derivatives dg/dε and g + ε dg/dε.
!> \param eps ε_n, indexed (n)
!> \param values g_n, indexed (n)
!> \param derivatives dg/dε at ε_n, indexed (n)
!> \param divided g_pq, indexed (p, q)
!> \param divided_energy (εg)_pq, indexed (p, q)
! **************************************************************************************************
   PURE SUBROUTINE divided_differences(eps, values, derivatives, divided, divided_energy)
      REAL(KIND=dp), INTENT(IN)                          :: eps(:), values(:), derivatives(:)
      REAL(KIND=dp), INTENT(OUT)                         :: divided(:, :), divided_energy(:, :)

      INTEGER                                            :: p, q

      DO q = 1, SIZE(eps)
         DO p = 1, SIZE(eps)
            IF (ABS(eps(p) - eps(q)) < 1.0E-10_dp) THEN
               divided(p, q) = 0.5_dp*(derivatives(p) + derivatives(q))
               divided_energy(p, q) = 0.5_dp*(values(p) + eps(p)*derivatives(p) + values(q) + &
                                              eps(q)*derivatives(q))
            ELSE
               divided(p, q) = (values(p) - values(q))/(eps(p) - eps(q))
               divided_energy(p, q) = (eps(p)*values(p) - eps(q)*values(q))/(eps(p) - eps(q))
            END IF
         END DO
      END DO

   END SUBROUTINE divided_differences

! **************************************************************************************************
!> \brief Adjoints of the RI metric M(q) and the Coulomb matrix V(q) of the owned q:
!>        dE_c = (1/N_k) Σ_q Tr[Γ^M(q) dM(q) + Γ^V(q) dV_rec(q)]
!>        at fixed Z_lP(q) and χ_ll'(q,iτ), where V = M + V_rec (Ewald). With Γ_K = dE_c/dK
!>        (gamma_K) for K = M^+ V M^+,
!>
!>          Γ^V = M^+ Γ_K M^+,
!>          Γ^M = F[V M^+ Γ_K + Γ_K M^+ V] + Γ^V + Γ^e,
!>
!>        where F is the derivative of the regularized inverse M^+ (Daleckii-Krein formula of
!>        regularized_metric_inverse_adjoint) and Γ^e (gamma_metric) the direct dependence of the
!>        charge-neutralisation vectors e(q), X(q) on M(q). All products are formed in the
!>        eigenbasis of M(q), where M^+ scales rows and columns with f(λ), and Γ^M, Γ^V are rotated
!>        to the RI basis at
!>        the end. Releases the stored eigenvectors and eigenvalues of M(q), the Coulomb and
!>        neutralisation data.
!> \param bs_env cell, q mesh, regularization of M and para_env that owns the q points
!> \param gwkp_env gamma_K, gamma_metric, eigenvectors and eigenvalues of M(q), Uᴴ V(q) U; released
!>        here
!> \param gamma_M Γ^M_PQ(q), indexed
!>        (P, Q, solved q owned by this rank, MOD(q,P), in the order of gwkp_env%q_slot); on even k
!>        meshes followed by Γ^M(0) as the q point N_k + 1 on its owner
!> \param gamma_V Γ^V(q), same layout
!> \param dE_dR dE/dR_A, indexed (Cartesian direction, atom); receives the derivative of the
!>        Bloch phases exp(i q.τ_A) of the charge-neutralisation vectors, (1/N_k)
!>        leak_bloch_phase_gradient of accumulate_metric_coulomb_adjoint in Cartesian coordinates.
!>        These phases do not change under a strain of the cell.
! **************************************************************************************************
   SUBROUTINE metric_coulomb_adjoint(bs_env, gwkp_env, gamma_M, gamma_V, dE_dR)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(INOUT)                     :: gwkp_env
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: gamma_M(:, :, :), gamma_V(:, :, :)
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'metric_coulomb_adjoint'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: adjoint_inverse(:, :), &
                                                            adjoint_metric(:, :), &
                                                            inverse_gamma_K(:, :)
      INTEGER                                            :: handle, i, ilocal, j, n_q_local, &
                                                            n_q_solved, n_RI
      REAL(KIND=dp), ALLOCATABLE                         :: f_lambda(:)

      CALL timeset(routineN, handle)

      n_RI = bs_env%n_RI
      ! solved q points owned by this rank
      n_q_solved = SIZE(gwkp_env%coulomb_q, 3)
      n_q_local = n_q_solved
      IF (ALLOCATED(gwkp_env%gamma_metric_zero)) THEN
         ! Even k meshes: Γ^M(0) of chi_adjoint_to_time as the q point N_k + 1 on its owner, without
         ! Γ^V
         IF (MODULO(bs_env%nkp_scf_desymm + 1, &
                    bs_env%para_env%num_pe) == bs_env%para_env%mepos) THEN
            n_q_local = n_q_local + 1
         END IF
      END IF
      ALLOCATE (gamma_M(n_RI, n_RI, n_q_local), gamma_V(n_RI, n_RI, n_q_local))
      IF (n_q_local > n_q_solved) THEN
         gamma_M(:, :, n_q_local) = gwkp_env%gamma_metric_zero
         gamma_V(:, :, n_q_local) = z_zero
      END IF
      ALLOCATE (adjoint_inverse(n_RI, n_RI), adjoint_metric(n_RI, n_RI), &
                inverse_gamma_K(n_RI, n_RI), f_lambda(n_RI))
      DO ilocal = 1, n_q_solved
         ASSOCIATE (U => gwkp_env%metric_vectors(:, :, ilocal), &
                    lambda => gwkp_env%metric_eigenvalues(:, ilocal), &
                    G_K => gwkp_env%gamma_K(:, :, ilocal))
            f_lambda(:) = regularized_inverse_eigenvalues(lambda, bs_env%regularization_RI)
            ! M^+ Γ_K, then V M^+ Γ_K + Γ_K M^+ V and Γ^V = M^+ Γ_K M^+ in the eigenbasis of M(q)
            DO j = 1, n_RI
               inverse_gamma_K(:, j) = f_lambda(:)*0.5_dp*(G_K(:, j) + CONJG(G_K(j, :)))
            END DO
            CALL ZGEMM("N", "N", n_RI, n_RI, n_RI, z_one, gwkp_env%coulomb_q(:, :, ilocal), n_RI, &
                       inverse_gamma_K, n_RI, z_zero, &
                       adjoint_inverse, n_RI)
            adjoint_inverse(:, :) = adjoint_inverse + CONJG(TRANSPOSE(adjoint_inverse))
            CALL regularized_metric_inverse_adjoint(lambda, bs_env%regularization_RI, &
                                                    adjoint_inverse, adjoint_metric)
            DO j = 1, n_RI
               DO i = 1, n_RI
                  inverse_gamma_K(i, j) = inverse_gamma_K(i, j)*f_lambda(j)
               END DO
            END DO
            CALL transform_with_vectors(U, .FALSE., inverse_gamma_K, gamma_V(:, :, ilocal))
            adjoint_metric(:, :) = adjoint_metric + inverse_gamma_K
            CALL transform_with_vectors(U, .FALSE., adjoint_metric, gamma_M(:, :, ilocal))
            gamma_M(:, :, ilocal) = gamma_M(:, :, ilocal) + gwkp_env%gamma_metric(:, :, ilocal)
         END ASSOCIATE
      END DO
      CALL bs_env%para_env%sum(gwkp_env%leak_bloch_phase_gradient)
      dE_dR(:, :) = dE_dR + MATMUL(TRANSPOSE(inv_3x3(bs_env%hmat)), &
                                   gwkp_env%leak_bloch_phase_gradient)/ &
                    REAL(bs_env%nkp_scf_desymm, dp)
      DEALLOCATE (adjoint_inverse, adjoint_metric, inverse_gamma_K, f_lambda, &
                  gwkp_env%metric_vectors, &
                  gwkp_env%metric_eigenvalues, gwkp_env%coulomb_q, gwkp_env%gamma_K, &
                  gwkp_env%gamma_metric, gwkp_env%leak_charge_direction, gwkp_env%leak_x_zero, &
                  gwkp_env%leak_x_coefficients, &
                  gwkp_env%leak_bloch_phases, gwkp_env%leak_bloch_phase_gradient, &
                  gwkp_env%ri_function_atom)
      IF (ALLOCATED(gwkp_env%gamma_metric_zero)) DEALLOCATE (gwkp_env%gamma_metric_zero)

      CALL timestop(handle)

   END SUBROUTINE metric_coulomb_adjoint

! **************************************************************************************************
!> \brief Adds -dC/dε (CP2K convention of pv_virial) of the correction C of the 1/q² singularity of
!>        E^EXX from exchange_energy_singular_correction,
!>
!>          C = a [K Ω/√α - S/N_q],   a = -2π (s/N_k) Σ_σ,nk f_nk²/Ω,   K = 2π^1.5/(2π)³,
!>
!>        with the mesh sum S and α of exchange_singular_mesh_sum. Under the strain,
!>        Ω -> (1 + tr ε) Ω.
!>
!> \param bs_env cell hmat, q mesh of χ, ε and W, occupations and spin degeneracy s
!> \param virial virial in the convention of pv_virial (Hartree), indexed (i, j); -dC/dε_ij is added
! **************************************************************************************************
   SUBROUTINE exchange_singular_correction_virial(bs_env, virial)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(INOUT)                       :: virial(3, 3)

      REAL(KIND=dp), PARAMETER :: k_factor = 2.0_dp*pi**1.5_dp/twopi**3

      INTEGER                                            :: i, n_q
      LOGICAL                                            :: gamma_on_mesh
      REAL(KIND=dp)                                      :: a_singular, alpha, cell_volume, &
                                                            d_alpha(3, 3), d_mesh_sum(3, 3), &
                                                            mesh_sum

      n_q = PRODUCT(bs_env%nkp_grid_chi_eps_W_orig)
      cell_volume = ABS(det_3x3(bs_env%hmat))
      a_singular = -twopi*exchange_singular_occupation_sum(bs_env)/cell_volume
      CALL exchange_singular_mesh_sum(bs_env, alpha, mesh_sum, gamma_on_mesh, d_alpha, d_mesh_sum)

      ! -dC/dε_ij = δ_ij (C - a K Ω/√α) - a [-K Ω/(2 α^1.5) dα/dε_ij - dS/dε_ij/N_q]
      !           = -δ_ij a S/N_q - a [-K Ω/(2 α^1.5) dα/dε_ij - dS/dε_ij/N_q]
      DO i = 1, 3
         virial(i, i) = virial(i, i) - a_singular*mesh_sum/REAL(n_q, dp)
      END DO
      virial(:, :) = virial - a_singular*(-0.5_dp*k_factor*cell_volume/alpha**1.5_dp*d_alpha - &
                                          d_mesh_sum/REAL(n_q, dp))

   END SUBROUTINE exchange_singular_correction_virial

! **************************************************************************************************
!> \brief Electronic temperature k_B T: adds the derivative of the correction C of the 1/q²
!>        singularity of E^EXX (exchange_singular_correction_virial) with respect to the orbital
!>        energies at fixed μ to Θ and Θ̃,
!>
!>          dC/dε_nk = (C/a) (-2π/Ω) (s/N_k) 2 f_nk f'_nk,   f' = -f (1 - f)/k_BT,
!>          Θ_nn(k) += dC/dε_nk,   Θ̃_nn(k) += ε_nk dC/dε_nk.
!>
!>        At T = 0, C does not depend on the orbital energies.
!> \param bs_env cell hmat, q mesh, ε_nk, μ, k_B T, spin degeneracy s and para_env that owns the
!>        k points
!> \param theta Θ_pq(k), indexed (p, q, local k, spin), k points owned MOD(k-1,P)
!> \param theta_energy Θ̃_pq(k), same layout
! **************************************************************************************************
   SUBROUTINE add_exchange_singular_orbital_energy_derivative(bs_env, theta, theta_energy)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: theta(:, :, :, :), &
                                                            theta_energy(:, :, :, :)

      REAL(KIND=dp), PARAMETER :: k_factor = 2.0_dp*pi**1.5_dp/twopi**3

      INTEGER                                            :: ikp, ispin, n, n_rank
      LOGICAL                                            :: gamma_on_mesh
      REAL(KIND=dp)                                      :: alpha, cell_volume, derivative, energy, &
                                                            mesh_sum, occupation, prefactor

      IF (bs_env%temperature == zero_temperature) RETURN
      cell_volume = ABS(det_3x3(bs_env%hmat))
      CALL exchange_singular_mesh_sum(bs_env, alpha, mesh_sum, gamma_on_mesh)
      ! (C/a) (-2π/Ω) (s/N_k)
      prefactor = (k_factor*cell_volume/SQRT(alpha) - &
                   mesh_sum/REAL(PRODUCT(bs_env%nkp_grid_chi_eps_W_orig), dp))* &
                  (-twopi/cell_volume)*bs_env%spin_degeneracy/REAL(bs_env%nkp_scf_desymm, dp)
      n_rank = bs_env%para_env%num_pe
      DO ispin = 1, bs_env%n_spin
         DO ikp = bs_env%para_env%mepos + 1, bs_env%nkp_scf_desymm, n_rank
            DO n = 1, bs_env%n_ao
               energy = bs_env%eigenval_scf(n, ikp, ispin) - bs_env%e_fermi(ispin)
               occupation = orbital_occupation(energy, bs_env%kT, bs_env%temperature)
               derivative = -prefactor*2.0_dp*occupation**2* &
                            orbital_occupation(-energy, bs_env%kT, bs_env%temperature)/bs_env%kT
               ASSOCIATE (ikp_local => (ikp - 1)/n_rank + 1)
                  theta(n, n, ikp_local, ispin) = theta(n, n, ikp_local, ispin) + derivative
                  theta_energy(n, n, ikp_local, ispin) = theta_energy(n, n, ikp_local, ispin) + &
                                                         bs_env%eigenval_scf(n, ikp, ispin)*derivative
               END ASSOCIATE
            END DO
         END DO
      END DO

   END SUBROUTINE add_exchange_singular_orbital_energy_derivative

END MODULE rpa_ri_rs_kp_forces_stress_utils
