!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Interface of the RI-RS code in src/ri_rs: everything that code outside the
!>        folder uses is re-exported here. Files in the folder never use this module.
! **************************************************************************************************
MODULE ri_rs_api
   USE ri_rs_ao_on_grid,                     ONLY: evaluate_ao_basis_on_grid,&
                                                   min_screening_exponent
   USE ri_rs_first_geometry_restart,         ONLY: auto_ri_basis_from_first_geometry,&
                                                   discard_auto_ri_basis_of_first_geometry,&
                                                   grid_and_auto_ri_from_first_geometry,&
                                                   store_auto_ri_basis_of_first_geometry,&
                                                   store_grid_and_auto_ri_of_first_geometry
   USE ri_rs_gamma_dbcsr_matrices,           ONLY: choose_grid_block_batches,&
                                                   create_fm_from_dbcsr,&
                                                   ri_2c_matrix_gamma
   USE ri_rs_gamma_exchange,                 ONLY: add_madelung_exchange_term,&
                                                   create_ao_matrix_in_phi_layout,&
                                                   create_ao_matrix_without_symmetry,&
                                                   exchange_interaction_forces_stress,&
                                                   exchange_interaction_in_ri_basis,&
                                                   exchange_matrix_gamma,&
                                                   madelung_constant_3d
   USE ri_rs_gamma_forces_stress,            ONLY: add_elementwise_product_times_matrix,&
                                                   forces_stress_from_ao_values_gamma,&
                                                   forces_stress_from_fit_coefficients_gamma,&
                                                   forces_stress_from_two_centre_integrals
   USE ri_rs_grid_optimization,              ONLY: rs_ao_ratio_of_kind
   USE ri_rs_input,                          ONLY: read_ri_rs_input,&
                                                   set_ri_rs_gamma_ri_metric,&
                                                   set_ri_rs_kp_defaults
   USE ri_rs_kp_G_ll,                        ONLY: G_ll_minus_k_from_conjugate_G_ll_k,&
                                                   compute_G_ll_k_from_MOs
   USE ri_rs_kp_X_ll_fft,                    ONLY: &
        X_ll_fft_batch_bytes, X_ll_fft_create, X_ll_fft_execute, X_ll_k_to_cells, &
        add_hermitian_columns_to_real, add_ll_matrices_times_vectors, columns_per_mpi_batch, &
        hermitian_columns_from_real, image_weights_of_ll, ll_batch_cols, ll_images_at_k_points, &
        ll_images_batch, ll_indices, mesh_points_in_exchange_order, project_X_ll_to_ri_basis, &
        project_ri_matrix_to_X_ll, ri_columns_per_batch, unpack_ll_columns
   USE ri_rs_kp_compute_d_lP_numeric,        ONLY: write_ri_rs_progress
   USE ri_rs_kp_exchange_energy,             ONLY: &
        accumulate_exchange_phi_z, add_exchange_energy_singular_correction, &
        add_exchange_singular_correction_orbital_energy_derivative, add_exchange_singular_weight, &
        compute_exchange_energy_ri_rs, coulomb_interaction_of_ll, &
        exchange_energy_and_derivative_from_Phi_PQ, exchange_operator_times_orbitals, &
        exchange_singular_correction_virial, exchange_singular_mesh_sum, &
        finish_exchange_derivatives, ll_fft_and_coulomb_matrices
   USE ri_rs_kp_forces_stress,               ONLY: forces_stress_from_ao_values,&
                                                   forces_stress_from_fit_coefficients,&
                                                   forces_stress_from_metric_and_coulomb,&
                                                   metric_and_coulomb_adjoints
   USE ri_rs_kp_metric_and_coulomb_matrices, ONLY: atom_contractions,&
                                                   charges_of_ri_functions,&
                                                   compute_K_q_from_metric_and_coulomb,&
                                                   compute_metric_inverse_at_q_zero,&
                                                   coulomb_matrix_from_K_q,&
                                                   neutralise_fitted_ll_charge,&
                                                   ri_2c_integrals_cells_to_q,&
                                                   ri_2c_integrals_of_all_cells
   USE ri_rs_kp_orbitals_on_grid,            ONLY: ao_bloch_sums_on_grid,&
                                                   ao_image_values_on_grid,&
                                                   bloch_orbitals_on_grid,&
                                                   mo_coefficients_of_rank
   USE ri_rs_kp_setup,                       ONLY: full_k_mesh_of_scf,&
                                                   ri_rs_kp_create
   USE ri_rs_kp_types,                       ONLY: X_ll_fft_release,&
                                                   X_ll_fft_type,&
                                                   ri_matrix_of_q_type,&
                                                   ri_rs_kp_release
   USE ri_rs_memory_budget,                  ONLY: budget_after_reserve,&
                                                   bytes_per_GB,&
                                                   complex_bytes,&
                                                   library_bytes,&
                                                   real_bytes
   USE ri_rs_regularized_metric_inverse,     ONLY: local_complex_power,&
                                                   regularized_inverse_eigenvalues,&
                                                   regularized_metric_inverse,&
                                                   regularized_metric_inverse_adjoint,&
                                                   similarity_transform
   USE ri_rs_setup,                          ONLY: build_ri_rs_grid_and_Z_lP_gamma,&
                                                   ri_sizes_of_atoms
   USE ri_rs_steep_products,                 ONLY: add_exchange_of_steep_products,&
                                                   density_matrix_of_steep_products,&
                                                   diffuse_parts_of_orbitals,&
                                                   fit_steep_products,&
                                                   interaction_of_steep_products,&
                                                   split_ao_basis_and_create_auxiliary_functions
   USE ri_rs_steep_products_forces,          ONLY: interaction_forces_stress_with_steep_functions,&
                                                   steep_products_forces_stress
   USE ri_rs_three_centre_integrals,         ONLY: build_3c_integral_block
   USE ri_rs_types,                          ONLY: ri_rs_env,&
                                                   ri_rs_first_geometry_type,&
                                                   ri_rs_grid_opt_type,&
                                                   ri_rs_set_basis_and_parallel_environment,&
                                                   rows_of_rank

   IMPLICIT NONE

   PRIVATE

   ! RI-RS environment, basis sets and ranks
   PUBLIC :: ri_rs_env, ri_rs_first_geometry_type, ri_rs_grid_opt_type, &
             ri_rs_set_basis_and_parallel_environment, rows_of_rank

   ! RI_RS input section
   PUBLIC :: read_ri_rs_input, set_ri_rs_gamma_ri_metric, set_ri_rs_kp_defaults

   ! sizes of stored numbers and the memory RI-RS arrays may use
   PUBLIC :: budget_after_reserve, bytes_per_GB, complex_bytes, library_bytes, real_bytes

   ! AO values on the RI-RS grid
   PUBLIC :: evaluate_ao_basis_on_grid, min_screening_exponent

   ! RI-RS grid
   PUBLIC :: rs_ao_ratio_of_kind

   ! RI-RS grid r_l, ϕ_μ(r_l) and Z_lP of the Γ-only and molecular RI-RS GW and RT-BSE
   PUBLIC :: build_ri_rs_grid_and_Z_lP_gamma, ri_sizes_of_atoms

   ! Γ-point and molecular RI-RS exchange K = ϕᵀ[(ϕPϕᵀ) ∘ (ZM⁺VM⁺Zᵀ)]ϕ, the Madelung
   ! term, the panels of grid rows and the RI two-centre matrices
   PUBLIC :: add_madelung_exchange_term, choose_grid_block_batches, &
             create_ao_matrix_in_phi_layout, create_ao_matrix_without_symmetry, &
             exchange_interaction_in_ri_basis, exchange_matrix_gamma, madelung_constant_3d, &
             ri_2c_matrix_gamma

   ! all-electron basis sets: exchange of the products of atomic orbitals with a steep part
   PUBLIC :: interaction_forces_stress_with_steep_functions, steep_products_forces_stress
   PUBLIC :: add_exchange_of_steep_products, density_matrix_of_steep_products, &
             diffuse_parts_of_orbitals, fit_steep_products, interaction_of_steep_products, &
             split_ao_basis_and_create_auxiliary_functions

   ! forces and stress of a molecule or of the Γ-point from the derivatives of an energy with
   ! respect to ϕ_μ(r_l), Z_lP and V
   PUBLIC :: add_elementwise_product_times_matrix, create_fm_from_dbcsr, &
             exchange_interaction_forces_stress, &
             forces_stress_from_ao_values_gamma, forces_stress_from_fit_coefficients_gamma, &
             forces_stress_from_two_centre_integrals

   ! three-centre integrals (μν|P) of all or selected atom triples
   PUBLIC :: build_3c_integral_block

   ! regularised inverse of the RI metric and matrix powers
   PUBLIC :: local_complex_power, regularized_inverse_eigenvalues, regularized_metric_inverse, &
             regularized_metric_inverse_adjoint, similarity_transform

   ! RI-RS data of a k-point calculation
   PUBLIC :: ri_matrix_of_q_type, ri_rs_kp_release, X_ll_fft_type

   ! set-up of the RI-RS data of a k-point calculation: grid, Z_lP(q), ±q
   PUBLIC :: full_k_mesh_of_scf, ri_rs_kp_create

   ! progress line of long loops
   PUBLIC :: write_ri_rs_progress

   ! AOs and Bloch orbitals on the RI-RS grid
   PUBLIC :: ao_bloch_sums_on_grid, ao_image_values_on_grid, bloch_orbitals_on_grid, &
             mo_coefficients_of_rank

   ! RI metric M(q), Coulomb matrix V(q), K(q) = M(q)⁻¹ V(q)^½ and charge neutralisation
   PUBLIC :: atom_contractions, charges_of_ri_functions, compute_K_q_from_metric_and_coulomb, &
             compute_metric_inverse_at_q_zero, coulomb_matrix_from_K_q, &
             neutralise_fitted_ll_charge, ri_2c_integrals_cells_to_q, ri_2c_integrals_of_all_cells

   ! matrices X_ll'(k) and X_ll'(R) on (r_l, r_l'): FFT, projection on the RI basis
   PUBLIC :: add_hermitian_columns_to_real, add_ll_matrices_times_vectors, columns_per_mpi_batch, &
             hermitian_columns_from_real, image_weights_of_ll, ll_batch_cols, &
             ll_images_at_k_points, ll_images_batch, ll_indices, mesh_points_in_exchange_order, &
             project_ri_matrix_to_X_ll, project_X_ll_to_ri_basis, ri_columns_per_batch, &
             unpack_ll_columns, X_ll_fft_batch_bytes, X_ll_fft_create, X_ll_fft_execute, &
             X_ll_fft_release, X_ll_k_to_cells

   ! G_ll'(k) = Σ_n w_nk ψ_n(k,r_l) ψ_n*(k,r_l'): Green's function, density matrix
   PUBLIC :: compute_G_ll_k_from_MOs, G_ll_minus_k_from_conjugate_G_ll_k

   ! exact-exchange energy and its derivatives
   PUBLIC :: accumulate_exchange_phi_z, add_exchange_energy_singular_correction, &
             add_exchange_singular_correction_orbital_energy_derivative, &
             add_exchange_singular_weight, compute_exchange_energy_ri_rs, &
             coulomb_interaction_of_ll, ll_fft_and_coulomb_matrices, &
             exchange_energy_and_derivative_from_Phi_PQ, exchange_operator_times_orbitals, &
             exchange_singular_correction_virial, exchange_singular_mesh_sum, &
             finish_exchange_derivatives

   ! forces and stress from the derivatives of an energy
   PUBLIC :: forces_stress_from_ao_values, forces_stress_from_fit_coefficients, &
             forces_stress_from_metric_and_coulomb, metric_and_coulomb_adjoints

   ! RI-RS grid and AUTO_RI basis of the first geometry of an MD or optimisation
   PUBLIC :: auto_ri_basis_from_first_geometry, discard_auto_ri_basis_of_first_geometry, &
             grid_and_auto_ri_from_first_geometry, store_auto_ri_basis_of_first_geometry, &
             store_grid_and_auto_ri_of_first_geometry

END MODULE ri_rs_api
