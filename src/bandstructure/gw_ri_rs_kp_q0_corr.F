!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Γ-point (q = 0) correction of W and Σ for periodic RI-RS GW.
!> \author Jan Wilhelm (with help of ChatGPT, GPT-6 Sol and GPT-6 Astra)
! **************************************************************************************************
MODULE gw_ri_rs_kp_q0_corr
   USE atomic_kind_types,               ONLY: get_atomic_kind
   USE auto_ri_types,                   ONLY: auto_ri_contraction_of_all_atoms,&
                                              auto_ri_contraction_of_atom,&
                                              auto_ri_type
   USE cell_types,                      ONLY: cell_type,&
                                              get_cell,&
                                              pbc,&
                                              real_to_scaled
   USE cp_blacs_env,                    ONLY: cp_blacs_env_create,&
                                              cp_blacs_env_release,&
                                              cp_blacs_env_type
   USE cp_cfm_basic_linalg,             ONLY: cp_cfm_column_scale,&
                                              cp_cfm_hermitian_part
   USE cp_cfm_diag,                     ONLY: cp_cfm_heevd
   USE cp_cfm_types,                    ONLY: cp_cfm_create,&
                                              cp_cfm_get_info,&
                                              cp_cfm_get_submatrix,&
                                              cp_cfm_release,&
                                              cp_cfm_set_submatrix,&
                                              cp_cfm_to_cfm,&
                                              cp_cfm_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_copy,&
                                              dbcsr_get_info,&
                                              dbcsr_get_readonly_block_p,&
                                              dbcsr_p_type,&
                                              dbcsr_type_antisymmetric,&
                                              dbcsr_type_no_symmetry
   USE cp_dbcsr_operations,             ONLY: dbcsr_allocate_matrix_set,&
                                              dbcsr_deallocate_matrix_set
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_get_info,&
                                              cp_fm_release,&
                                              cp_fm_type
   USE cp_log_handling,                 ONLY: cp_to_string
   USE cryssym,                         ONLY: crys_sym_gen,&
                                              csym_type,&
                                              kpoint_gen,&
                                              release_csym_type
   USE gw_ri_rs_kp_types,               ONLY: gamma_atom_projection_type,&
                                              gamma_correction_type,&
                                              gwkp_type
   USE input_constants,                 ONLY: do_potential_short,&
                                              do_potential_truncated
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE kpoint_coulomb_2c,               ONLY: add_ewald_reciprocal,&
                                              build_2c_coulomb_matrix_kp_dense
   USE kpoint_lattice_fft,              ONLY: k_grid_to_cell_fft
   USE kpoint_methods,                  ONLY: kpoint_init_cell_index
   USE kpoint_transform,                ONLY: kp_transform_plan_create,&
                                              kp_transform_plan_type
   USE kpoint_types,                    ONLY: get_kpoint_info,&
                                              kpoint_create,&
                                              kpoint_release,&
                                              kpoint_type
   USE mathconstants,                   ONLY: fourpi,&
                                              gaussi,&
                                              pi,&
                                              twopi,&
                                              z_one,&
                                              z_zero
   USE mathlib,                         ONLY: det_3x3,&
                                              diag_complex,&
                                              diamat_all,&
                                              gauss_legendre,&
                                              get_pseudo_inverse_diag,&
                                              inv_3x3,&
                                              vector_product
   USE message_passing,                 ONLY: mp_comm_split_type_shared,&
                                              mp_comm_type,&
                                              mp_mem_avail_per_rank_GB,&
                                              mp_para_env_type
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE particle_types,                  ONLY: particle_type
   USE physcon,                         ONLY: angstrom,&
                                              evolt
   USE post_scf_bandstructure_types,    ONLY: post_scf_bandstructure_type
   USE post_scf_bandstructure_utils,    ONLY: greens_function_half_exponent,&
                                              occupied_and_empty_band_range,&
                                              orbital_occupation
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_moments,                      ONLY: build_local_moment_matrix_rs_img
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
   USE ri_rs_api,                       ONLY: &
        X_ll_fft_type, budget_after_reserve, cells_of_k_mesh, charges_of_ri_functions, &
        complex_bytes, eps_equal_image_length, find_shortest_images, index_of_cell_of_k_mesh, &
        ll_indices, local_complex_power, mo_coefficients_of_rank, real_bytes, &
        regularized_inverse_eigenvalues, regularized_metric_inverse, ri_2c_integrals_cells_to_q, &
        ri_2c_integrals_of_all_cells, rows_of_rank, supercell_lattice_vectors
   USE util,                            ONLY: sort
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'gw_ri_rs_kp_q0_corr'

   PUBLIC :: add_gamma_corr_ll, gamma_point_correction, prepare_ri_rs_gamma_correction, &
             gamma_value_from_shell_average, q_mesh_and_gamma_shell_weights, &
             singular_head_cell_coefficients, ri_metric_head_zero

   INTEGER, PARAMETER :: gamma_reduce_elements = INT(32.0_dp*1024.0_dp**2/complex_bytes)
   ! smallest and largest number of sub-cubes along an edge of a cube of the adaptive k mesh of the
   ! Fermi window (sub_cubes_per_edge). The bands are extrapolated linearly with their velocities from
   ! the centre of the cube to the sub-cubes.
   INTEGER, PARAMETER :: min_sub_cubes_per_edge = 4, max_sub_cubes_per_edge = 16
   ! largest number for the averages of G and the pairs of the head, which are smooth on the scale of
   ! k_BT and cost more per sub-cube than the integrals over the Fermi surface
   INTEGER, PARAMETER :: max_sub_cubes_per_edge_of_pairs = 8
   ! The Gaussian factors exp(-x) of the Γ-point model are left out where x > gaussian_cutoff,
   ! exp(-36) = 2E-16.
   REAL(KIND=dp), PARAMETER :: gaussian_cutoff = 36.0_dp
   ! largest |q|/σ in sums over exp(-|q|²/σ²)
   REAL(KIND=dp), PARAMETER :: max_q_over_sigma = SQRT(gaussian_cutoff)
   ! Quadrature nodes in |q| and in the polar angle for R = 0; one node in |q| and two in the angle
   ! are added per radian of the largest phase q·R
   INTEGER, PARAMETER :: min_radial_nodes = 32, min_angle_nodes = 32
   ! A wave vector q with |q| below eps_q_gamma (bohr⁻¹) is the Γ point.
   REAL(KIND=dp), PARAMETER :: eps_q_gamma = 1.0E-8_dp
   ! A metal gets the Gaussian model 4π/k² exp(-αq²) of its regular head 4π/(qᵀEq + k²) when
   ! q_iᵀ|E|q_i is at most this fraction of k² for the steps q_i = b_i/N_i of the q mesh
   REAL(KIND=dp), PARAMETER :: metallic_head_flatness = 0.5_dp
   ! The self-energy of the free carriers is computed separately when their Drude term 4πD/ω² in the
   ! dielectric tensor exceeds this value at the lowest frequency ω > 0
   REAL(KIND=dp), PARAMETER :: free_carrier_threshold = 1.0E-6_dp
   ! a pair of bands closer than this (Hartree) has no interband dipole, which divides by the difference
   REAL(KIND=dp), PARAMETER :: smallest_dipole_energy = 1.0E-10_dp
   ! bands of a GW k point closer than this (Hartree) are one degenerate group
   REAL(KIND=dp), PARAMETER :: degenerate_band_tolerance = 1.0E-8_dp
   ! largest difference (Hartree) of the band energies at two GW k points that a symmetry operation of the
   ! crystal connects; a larger one means that the electrons break the symmetry (e.g. magnetic order)
   REAL(KIND=dp), PARAMETER :: equivalent_k_tolerance = 1.0E-5_dp
   ! a cube or sub-cube of the adaptive k mesh resolves a band when the band energy changes within it by at
   ! most this fraction of k_BT, and a pair of bands when their difference changes by at most this fraction
   ! of the larger of the difference and k_BT
   REAL(KIND=dp), PARAMETER :: resolved_energy_change = 0.5_dp
   ! a cube of the adaptive k mesh is split into 2 x 2 x 2 cubes of the next level
   REAL(KIND=dp), PARAMETER :: parts_of_split_cube = 8.0_dp

CONTAINS

! **************************************************************************************************
!> \brief Preserve distributed AO position, Hamiltonian and overlap images before QS release.
!> Only the sparse operators and their immutable image traversal survive; SCF grids and
!> neighbor lists can be released by the common GW initialization path.
!> \param qs_env Converged Quickstep state.
!> \param bs_env Band-structure settings.
! **************************************************************************************************
   SUBROUTINE prepare_ri_rs_gamma_correction(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'prepare_ri_rs_gamma_correction'

      INTEGER                                            :: handle, i_ao, i_atom, i_image, i_spin, &
                                                            n_img
      LOGICAL                                            :: created_scf_image_map
      TYPE(cell_type), POINTER                           :: cell
      TYPE(dbcsr_p_type), POINTER                        :: matrix_h(:, :), matrix_s(:, :)
      TYPE(gwkp_type), POINTER                           :: gwkp_env
      TYPE(kpoint_type), POINTER                         :: kpoints_all, kpoints_scf
      TYPE(neighbor_list_set_p_type), POINTER            :: sab_all(:), sab_kp(:)
      TYPE(particle_type), POINTER                       :: particle_set(:)

      CALL timeset(routineN, handle)

      CPASSERT(.NOT. ALLOCATED(bs_env%gwkp_env))
      ALLOCATE (bs_env%gwkp_env)
      gwkp_env => bs_env%gwkp_env
      ALLOCATE (gwkp_env%eigenvalues_G, SOURCE=bs_env%eigenval_scf(:, 1:bs_env%kpoints_G%nkp, :))

      NULLIFY (kpoints_all)

      CALL get_qs_env(qs_env, kpoints=kpoints_scf, matrix_ks_kp=matrix_h, matrix_s_kp=matrix_s, &
                      sab_all=sab_all, sab_kp=sab_kp)
      CPASSERT(ASSOCIATED(sab_all) .AND. ASSOCIATED(sab_kp))
      CPASSERT(ASSOCIATED(matrix_h) .AND. ASSOCIATED(matrix_s))
      CPASSERT(.NOT. ASSOCIATED(gwkp_env%gamma_corr_d))
      created_scf_image_map = .NOT. ASSOCIATED(kpoints_scf)
      IF (created_scf_image_map) THEN
         CALL kpoint_create(kpoints_scf)
         CALL kpoint_init_cell_index(kpoints_scf, sab_kp, bs_env%para_env, n_img)
      END IF
      CALL kpoint_create(kpoints_all)
      CALL kpoint_init_cell_index(kpoints_all, sab_all, bs_env%para_env, n_img)
      CALL gw_gamma_cell_index_union(kpoints_all, kpoints_scf, &
                                     gwkp_env%gamma_corr_index_to_cell, gwkp_env%gamma_corr_cell_to_index)
      CALL dbcsr_allocate_matrix_set(gwkp_env%gamma_corr_d, 3, SIZE(kpoints_all%index_to_cell, 2))
      CALL build_local_moment_matrix_rs_img(qs_env, gwkp_env%gamma_corr_d)
      ! centres of the AOs, in the same cell as in the moments
      CALL get_qs_env(qs_env, cell=cell, particle_set=particle_set)
      ALLOCATE (gwkp_env%ao_centre(3, bs_env%n_ao))
      DO i_atom = 1, SIZE(particle_set)
         DO i_ao = bs_env%i_ao_start_from_atom(i_atom), bs_env%i_ao_end_from_atom(i_atom)
            gwkp_env%ao_centre(:, i_ao) = pbc(particle_set(i_atom)%r, cell)
         END DO
      END DO
      IF (bs_env%temperature > 0.0_dp .AND. ALL(bs_env%periodic == 1) .AND. .NOT. bs_env%do_ri_rs_rpa) THEN
         ! the adaptive k mesh is built from H(R), which does not contain the +U potential of DFT+U with k points
         IF (ALLOCATED(kpoints_scf%hubbard_v)) THEN
            IF (ANY(kpoints_scf%hubbard_v /= 0.0_dp)) THEN
               CPABORT("GW of metals (periodic in x, y, z) with DFT+U not implemented")
            END IF
         END IF
         ALLOCATE (gwkp_env%symmetry_orbit_of_k(bs_env%kpoints_sigma_mesh%nkp))
         gwkp_env%symmetry_orbit_of_k(:) = symmetry_orbits_of_k_points( &
                                           bs_env%kpoints_sigma_mesh, particle_set, cell, kpoints_scf%eps_geo)
      END IF
      CALL kp_transform_plan_create(gwkp_env%gamma_corr_plan, kpoints_all%sab_nl, &
                                    kpoints_all%cell_to_index, SIZE(gwkp_env%gamma_corr_d, 2))
      CALL kp_transform_plan_create(gwkp_env%gamma_corr_scf_plan, kpoints_scf%sab_nl, &
                                    kpoints_scf%cell_to_index, SIZE(matrix_h, 2))
      CALL dbcsr_allocate_matrix_set(gwkp_env%gamma_corr_h, SIZE(matrix_h, 1), SIZE(matrix_h, 2))
      CALL dbcsr_allocate_matrix_set(gwkp_env%gamma_corr_s, SIZE(matrix_s, 1), SIZE(matrix_s, 2))
      DO i_image = 1, SIZE(matrix_h, 2)
         DO i_spin = 1, SIZE(matrix_h, 1)
            ALLOCATE (gwkp_env%gamma_corr_h(i_spin, i_image)%matrix)
            CALL dbcsr_copy(gwkp_env%gamma_corr_h(i_spin, i_image)%matrix, matrix_h(i_spin, i_image)%matrix)
         END DO
      END DO
      DO i_image = 1, SIZE(matrix_s, 2)
         DO i_spin = 1, SIZE(matrix_s, 1)
            ALLOCATE (gwkp_env%gamma_corr_s(i_spin, i_image)%matrix)
            CALL dbcsr_copy(gwkp_env%gamma_corr_s(i_spin, i_image)%matrix, matrix_s(i_spin, i_image)%matrix)
         END DO
      END DO
      CALL kpoint_release(kpoints_all)
      IF (created_scf_image_map) CALL kpoint_release(kpoints_scf)

      CALL timestop(handle)

   END SUBROUTINE prepare_ri_rs_gamma_correction

! **************************************************************************************************
!> \brief Orbits of the k points of a mesh under the symmetry operations of the crystal and time reversal: k
!>        points with the same number are connected by an operation that maps the k mesh onto itself.
!> \param kpoints k mesh
!> \param particle_set ...
!> \param cell ...
!> \param position_tolerance EPS_SYMMETRY of the SCF
!> \return ...
! **************************************************************************************************
   FUNCTION symmetry_orbits_of_k_points(kpoints, particle_set, cell, position_tolerance) RESULT(orbit)
      TYPE(kpoint_type), INTENT(IN), POINTER             :: kpoints
      TYPE(particle_type), INTENT(IN)                    :: particle_set(:)
      TYPE(cell_type), INTENT(IN), POINTER               :: cell
      REAL(KIND=dp), INTENT(IN)                          :: position_tolerance
      INTEGER                                            :: orbit(kpoints%nkp)

      INTEGER                                            :: i_atom
      REAL(KIND=dp)                                      :: first_k(3)
      TYPE(csym_type)                                    :: crystal_symmetry
      REAL(KIND=dp) :: scaled_position(3, SIZE(particle_set))
      INTEGER                                            :: atom_kind(SIZE(particle_set))

      DO i_atom = 1, SIZE(particle_set)
         CALL get_atomic_kind(particle_set(i_atom)%atomic_kind, kind_number=atom_kind(i_atom))
         CALL real_to_scaled(scaled_position(:, i_atom), particle_set(i_atom)%r, cell)
      END DO
      ! SPGLIB finds all operations for every orientation of the cell; without it, K290 may miss some
      CALL crys_sym_gen(crystal_symmetry, scaled_position, atom_kind, cell%hmat, delta=position_tolerance)
      ! first point of the Monkhorst-Pack mesh without shift
      first_k(:) = REAL(1 - kpoints%nkp_grid, dp)/REAL(2*kpoints%nkp_grid, dp)
      CALL kpoint_gen(crystal_symmetry, kpoints%nkp_grid, symm=.TRUE., shift=kpoints%xkp(:, 1) - first_k, &
                      use_spglib_reduction=crystal_symmetry%symlib, use_spglib_backend=crystal_symmetry%symlib)
      orbit(:) = 0
      orbit(k_points_with_cells_around(kpoints, crystal_symmetry%kpmesh)) = crystal_symmetry%kplink(1, :)
      CPASSERT(ALL(orbit > 0))
      CALL release_csym_type(crystal_symmetry)

   END FUNCTION symmetry_orbits_of_k_points

! **************************************************************************************************
!> \brief Γ-point correction: head and wing coefficients, integrated over the Brillouin zone.
!> The q → 0 limit of the dielectric function is a quadratic form in q̂ per frequency,
!> ε_00(q̂) = q̂ᵀ E q̂ in 3D and ε_00(q) = 1 + 2π|q| q̂ᵀ A q̂ in 2D. Head and wings follow from the
!> SCF transition dipoles, the other elements from Z_lP(q=0), fitted at q = 0 with all Gaussian
!> RI functions.
!> \param bs_env ...
!> \param qs_env ...
!> \param gwkp_env RI-RS work data and Γ-point correction.
! **************************************************************************************************
   SUBROUTINE gamma_point_correction(bs_env, qs_env, gwkp_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(gwkp_type), INTENT(INOUT)                     :: gwkp_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gamma_point_correction'

      COMPLEX(KIND=dp), ALLOCATABLE :: dense_head(:, :, :), dipole(:, :, :, :, :), &
         eps_P_cartesian(:, :), F_external(:, :), F_response_cartesian(:, :), F_zero(:, :), &
         intraband_head(:, :, :), metric_ref_zero(:, :), metric_rows(:, :), metric_zero(:, :), &
         pi_cartesian(:, :), response_cartesian(:, :), schur_cartesian(:, :), time_head(:, :, :), &
         time_head_gw_k_mesh(:, :, :), time_response(:, :, :), V_sqrt_zero(:, :)
      INTEGER                                            :: first_row, handle, i, j_w, n_grid, t
      INTEGER, ALLOCATABLE                               :: metric_cells(:, :)
      INTEGER, DIMENSION(2)                              :: first_empty, last_occupied
      LOGICAL                                            :: is_slab
      REAL(KIND=dp)                                      :: drude(3, 3), pi_trace_gw_k_mesh, &
                                                            slab_b(3, 2), thomas_fermi_k2, volume
      REAL(KIND=dp), ALLOCATABLE                         :: free_carrier_screening(:), q_mesh(:, :), &
                                                            response_tensor(:, :, :), &
                                                            shell_weights(:)
      TYPE(cp_fm_type), ALLOCATABLE                      :: fm_metric(:)

      CALL timeset(routineN, handle)

      is_slab = ALL(bs_env%periodic == [1, 1, 0])
      volume = bs_env%ri_rs%cell%deth
      IF (is_slab) CALL slab_reciprocal_vectors(bs_env, slab_b, volume)
      CALL q_mesh_and_gamma_shell_weights(bs_env, q_mesh, shell_weights)
      ALLOCATE (response_tensor(3, 3, bs_env%num_time_freq_points))
      ! The finite RI metric at q=0 retains its complete Gaussian channel.
      ! The singular full-Coulomb Γ-correction head is integrated separately.
      ALLOCATE (metric_zero(bs_env%n_RI, bs_env%n_RI), F_zero(bs_env%n_RI, bs_env%n_RI))
      CALL ri_2c_integrals_of_all_cells(fm_metric, metric_cells, bs_env%ri_metric, &
                                        0.0_dp, qs_env, bs_env%basis_set_RI)
      IF (bs_env%auto_ri%enabled) THEN
         CALL gamma_metric_contract_atoms(fm_metric, bs_env%auto_ri, metric_zero)
         IF (.NOT. is_slab) THEN
            ALLOCATE (metric_ref_zero(SUM(bs_env%auto_ri%sizes_ref_RI), SUM(bs_env%auto_ri%sizes_ref_RI)))
            CALL ri_2c_integrals_cells_to_q(fm_metric, metric_cells, [0.0_dp, 0.0_dp, 0.0_dp], metric_ref_zero)
         END IF
      ELSE
         CALL ri_2c_integrals_cells_to_q(fm_metric, metric_cells, [0.0_dp, 0.0_dp, 0.0_dp], metric_zero)
         IF (.NOT. is_slab) ALLOCATE (metric_ref_zero, SOURCE=metric_zero)
      END IF
      CALL cp_fm_release(fm_metric)
      DEALLOCATE (metric_cells)
      IF (is_slab) THEN
         CALL slab_gamma_F_density_and_F_external(qs_env, bs_env, metric_zero, F_zero, F_external)
      ELSE
         CALL coulomb_matrix_gamma(qs_env, bs_env, V_sqrt_zero, metric_ref_zero)
         DEALLOCATE (metric_ref_zero)
         CALL F_from_metric_and_coulomb_distributed(bs_env%para_env, bs_env%regularization_RI, &
                                                    metric_zero, V_sqrt_zero, F_zero)
         DEALLOCATE (V_sqrt_zero)
      END IF
      DEALLOCATE (metric_zero)
      ! In 3D the two matrices of the Γ-point correction are equal, F_external = F_density.
      IF (.NOT. is_slab) ALLOCATE (F_external, SOURCE=F_zero)

      ! Γ-correction matrix elements in the actual SCF MO gauge.  q_x cancels analytically against
      ! the 1/q and 1/q² factors, so q_x=1 is used after the limit has been taken.
      ! All-electron GW: the transition moments need the eigenvectors of H(k); the orbitals
      ! projected onto the valence basis are none (∂H/∂k of the hard functions does not cancel).
      CALL gw_gamma_transition_moments(bs_env, gwkp_env, bs_env%kpoints_G, &
                                       bs_env%cfm_mo_coeff_kp(1:bs_env%kpoints_G%nkp, :), &
                                       gwkp_env%eigenvalues_G, last_occupied(1:bs_env%n_spin), &
                                       first_empty(1:bs_env%n_spin), volume, dipole, &
                                       intraband_head, thomas_fermi_k2, drude, dense_head)
      ! k² in 3D, κ = k²/2 in 2D (volume is the area of a slab), at ω = 0 only
      ALLOCATE (free_carrier_screening(bs_env%num_time_freq_points), SOURCE=0.0_dp)
      WHERE (bs_env%time_frequency_grid%frequency == 0.0_dp) &
         free_carrier_screening = MERGE(0.5_dp, 1.0_dp, is_slab)*thomas_fermi_k2
      IF (bs_env%unit_nr > 0 .AND. bs_env%temperature > 0.0_dp .AND. is_slab) THEN
         WRITE (bs_env%unit_nr, '(T2,A,T61,F20.6)') &
            'Γ-point correction: 2D Thomas-Fermi wave vector (1/Å)', 0.5_dp*thomas_fermi_k2/angstrom
      END IF

      ALLOCATE (eps_P_cartesian(bs_env%n_RI, 3), pi_cartesian(3, 3), &
                response_cartesian(bs_env%n_RI, 3), schur_cartesian(3, 3), &
                F_response_cartesian(bs_env%n_RI, 3))
      ALLOCATE (gwkp_env%gamma_correction%wing_cartesian(bs_env%ri_rs%n_grid_points, 3, &
                                                         bs_env%num_time_freq_points))
      n_grid = bs_env%ri_rs%n_grid_points
      CALL accumulate_time_state(bs_env, gwkp_env%psi_lm_k, dipole, volume, last_occupied, &
                                 first_empty, first_row, time_response, time_head)
      ! used in the wings and the head only
      IF (ALLOCATED(gwkp_env%cell_averaged_pair_weights)) DEALLOCATE (gwkp_env%cell_averaged_pair_weights)
      IF (ALLOCATED(dense_head)) THEN
         IF (bs_env%unit_nr > 0) THEN
            WRITE (bs_env%unit_nr, '(T2,A,T61,F10.3,F10.3)') &
               'Head of χ(q → 0, τ_1), Tr/3, GW k mesh and dense k mesh:', &
               REAL(time_head(1, 1, 1) + time_head(2, 2, 1) + time_head(3, 3, 1), dp)/3.0_dp, &
               REAL(dense_head(1, 1, 1) + dense_head(2, 2, 1) + dense_head(3, 3, 1), dp)/3.0_dp
         END IF
         ! The wings come from the transitions of the GW k mesh, which bias the head and the
         ! local-field term E†B⁻¹E in the same way: the local-field term of the GW k mesh is
         ! scaled by the ratio of the heads of the dense and the GW k mesh.
         CALL MOVE_ALLOC(time_head, time_head_gw_k_mesh)
         CALL MOVE_ALLOC(dense_head, time_head)
      END IF
      CALL metric_grid_rows(bs_env%ri_rs_kp%Z_lP_zero(:, 2:, 1), F_zero, first_row, SIZE(time_response, 1), metric_rows)
      DO j_w = 1, bs_env%num_time_freq_points
         CALL gamma_ao_time_response(bs_env, time_response(:, :n_grid, :), time_response(:, n_grid + 1:, :), &
                                     time_head, metric_rows, first_row, j_w, &
                                     eps_P_cartesian, pi_cartesian, response_cartesian)
         ! pairs of the Fermi window (3D) or with |ε_m - ε_n| ≤ k_BT (slab), including the intraband
         ! Drude term, summed analytically in frequency
         pi_cartesian(:, :) = pi_cartesian + intraband_head(:, :, j_w)
         CALL zgemm('C', 'N', 3, 3, bs_env%n_RI, CMPLX(fourpi, 0.0_dp, dp), &
                    eps_P_cartesian, bs_env%n_RI, response_cartesian, bs_env%n_RI, &
                    z_zero, schur_cartesian, 3)
         IF (ALLOCATED(time_head_gw_k_mesh)) THEN
            pi_trace_gw_k_mesh = 0.0_dp
            DO t = 1, bs_env%num_time_freq_points
               pi_trace_gw_k_mesh = pi_trace_gw_k_mesh + &
                                    bs_env%time_frequency_grid%cosine_time_to_frequency(j_w, t)* &
                                    REAL(time_head_gw_k_mesh(1, 1, t) + time_head_gw_k_mesh(2, 2, t) + &
                                         time_head_gw_k_mesh(3, 3, t), dp)
            END DO
            IF (pi_trace_gw_k_mesh > 0.0_dp) THEN
               schur_cartesian(:, :) = schur_cartesian*REAL(pi_cartesian(1, 1) + pi_cartesian(2, 2) + &
                                                            pi_cartesian(3, 3), dp)/pi_trace_gw_k_mesh
            END IF
         END IF
         ! The 2D Coulomb kernel is 2π/q, the 3D one 4π/q².
         CALL zgemm('N', 'N', bs_env%n_RI, 3, bs_env%n_RI, z_one, &
                    F_external, bs_env%n_RI, response_cartesian, bs_env%n_RI, &
                    z_zero, F_response_cartesian, bs_env%n_RI)
         CALL zgemm('N', 'N', bs_env%ri_rs%n_grid_points, 3, bs_env%n_RI, &
                    CMPLX(MERGE(twopi, fourpi, is_slab)/ri_metric_head_zero(bs_env%ri_metric), 0.0_dp, dp), &
                    bs_env%ri_rs_kp%Z_lP_zero(:, 2:, 1), bs_env%ri_rs%n_grid_points, F_response_cartesian, bs_env%n_RI, &
                    z_zero, gwkp_env%gamma_correction%wing_cartesian(:, :, j_w), bs_env%ri_rs%n_grid_points)
         ! The Schur complement S = 4π e† B⁻¹ e is Hermitian, so for real q̂ only the symmetric real
         ! part of a matrix enters q̂ᵀ(...)q̂. 3D: E = 1 + 4πΠ - S; 2D: A = Π - S/(4π) is the
         ! screened polarizability of the slab.
         IF (is_slab) THEN
            response_tensor(:, :, j_w) = REAL(pi_cartesian - schur_cartesian/fourpi, dp)
         ELSE
            response_tensor(:, :, j_w) = REAL(fourpi*pi_cartesian - schur_cartesian, dp)
            DO i = 1, 3
               response_tensor(i, i, j_w) = response_tensor(i, i, j_w) + 1.0_dp
            END DO
         END IF
         response_tensor(:, :, j_w) = 0.5_dp*(response_tensor(:, :, j_w) + &
                                              TRANSPOSE(response_tensor(:, :, j_w)))
      END DO

      CALL gamma_corr_cell_integrals(bs_env, q_mesh, shell_weights, response_tensor, &
                                     free_carrier_screening, gwkp_env%gamma_correction, &
                                     gwkp_env%gamma_zone_integral, gwkp_env%q_near_gamma, &
                                     gwkp_env%weights_near_gamma)
      CALL free_carrier_part_of_gamma_correction(bs_env, q_mesh, shell_weights, response_tensor, drude, &
                                                 gwkp_env%gamma_correction, &
                                                 gwkp_env%free_carrier_W_tau)
      DEALLOCATE (free_carrier_screening, intraband_head, q_mesh, response_tensor, shell_weights)
      DEALLOCATE (time_response, time_head, metric_rows)
      IF (ALLOCATED(time_head_gw_k_mesh)) DEALLOCATE (time_head_gw_k_mesh)
      DEALLOCATE (F_external)

      DEALLOCATE (dipole, &
                  eps_P_cartesian, F_zero, &
                  pi_cartesian, response_cartesian, schur_cartesian, &
                  F_response_cartesian)

      CALL timestop(handle)

   END SUBROUTINE gamma_point_correction

! **************************************************************************************************
!> \brief Coulomb matrix V_PQ(q=0) in the (AUTO_RI contracted) RI basis.
!> In 3D, V(0) is the erfc RI metric M(0) plus the reciprocal Ewald sum, whose q=0 term
!> -π/(Ω ω²) F(0) F(0)^H leaves V without its singular G=0 Fourier coefficient.
!> The 2D Ewald sum has no q=0 limit; slabs sum the lattice directly and project the RI charge
!> out afterwards.
!> \param qs_env ...
!> \param bs_env ...
!> \param V_zero ...
!> \param metric_ref_zero M(0) in the reference RI basis, required in 3D
! **************************************************************************************************
   SUBROUTINE coulomb_matrix_gamma(qs_env, bs_env, V_zero, metric_ref_zero)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: V_zero(:, :)
      COMPLEX(KIND=dp), INTENT(IN), OPTIONAL             :: metric_ref_zero(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'coulomb_matrix_gamma'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: U(:, :), V_contracted(:, :), &
                                                            V_owned(:, :, :)
      INTEGER                                            :: handle, n_local, n_ref
      TYPE(kpoint_type), POINTER                         :: gamma_kp

      CALL timeset(routineN, handle)

      n_ref = bs_env%n_RI
      IF (bs_env%auto_ri%enabled) n_ref = SUM(bs_env%auto_ri%sizes_ref_RI)
      n_local = 0
      IF (MODULO(1, bs_env%para_env%num_pe) == bs_env%para_env%mepos) n_local = 1
      ALLOCATE (gamma_kp, V_owned(n_ref, n_ref, n_local), V_zero(n_ref, n_ref))
      ALLOCATE (gamma_kp%xkp(3, 1))
      gamma_kp%xkp = 0.0_dp
      gamma_kp%nkp = 1
      gamma_kp%nkp_grid = bs_env%nkp_grid_chi_eps_W_orig
      V_owned = z_zero
      IF (ALL(bs_env%periodic == [1, 1, 0])) THEN
         CALL build_2c_coulomb_matrix_kp_dense(V_owned, qs_env, gamma_kp, &
                                               bs_env%size_lattice_sum_V, 'RI_AUX', 1, 1)
      ELSE
         CPASSERT(PRESENT(metric_ref_zero))
         IF (n_local == 1) V_owned(:, :, 1) = metric_ref_zero
         CALL add_ewald_reciprocal(V_owned, qs_env, gamma_kp%xkp(:, :n_local), 'RI_AUX', bs_env%ri_metric%omega)
      END IF
      V_zero(:, :) = z_zero
      IF (n_local == 1) V_zero(:, :) = V_owned(:, :, 1)
      CALL bs_env%para_env%sum(V_zero)
      DEALLOCATE (gamma_kp%xkp)
      DEALLOCATE (gamma_kp, V_owned)
      IF (bs_env%auto_ri%enabled) THEN
         CALL auto_ri_contraction_of_all_atoms(bs_env%auto_ri, U)
         ALLOCATE (V_contracted(bs_env%n_RI, bs_env%n_RI))
         V_contracted(:, :) = MATMUL(CONJG(TRANSPOSE(U)), MATMUL(V_zero, U))
         CALL MOVE_ALLOC(V_contracted, V_zero)
         DEALLOCATE (U)
      END IF

      CALL timestop(handle)

   END SUBROUTINE coulomb_matrix_gamma

! **************************************************************************************************
!> \brief Reciprocal lattice and volume element of the q integrals of the Γ-point model.
!> \param bs_env ...
!> \param bmat reciprocal lattice vectors b_i (columns); for a slab b₁, b₂ and b₃ = 0
!> \param n_dim number of periodic directions, 2 or 3
!> \param measure volume element Ω/(2π)³ in 3D, A/(2π)² in 2D
! **************************************************************************************************
   SUBROUTINE reciprocal_lattice(bs_env, bmat, n_dim, measure)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(OUT)                         :: bmat(3, 3)
      INTEGER, INTENT(OUT)                               :: n_dim
      REAL(KIND=dp), INTENT(OUT)                         :: measure

      REAL(KIND=dp)                                      :: area

      IF (ALL(bs_env%periodic == [1, 1, 0])) THEN
         n_dim = 2
         CALL slab_reciprocal_vectors(bs_env, bmat(:, 1:2), area)
         bmat(:, 3) = 0.0_dp
         measure = area/twopi**2
      ELSE
         n_dim = 3
         bmat = twopi*TRANSPOSE(inv_3x3(bs_env%hmat))
         measure = bs_env%ri_rs%cell%deth/twopi**3
      END IF

   END SUBROUTINE reciprocal_lattice

! **************************************************************************************************
!> \brief Gaussian exponent of the Γ-point model.
!> The model of W at small q is multiplied by a Gaussian and summed over all reciprocal lattice
!> vectors G, which makes it periodic and smooth everywhere except at the Γ-point. Its integral
!> over the Brillouin zone, times exp(-iq·R) for a lattice vector R, is then the integral of the
!> G = 0 term over all q, which does not depend on the shape of the zone. The exponent
!> α = 1/|G_min|², with the shortest reciprocal lattice vector G_min, keeps the Gaussian broad
!> (exp(-1/4) on the nearest zone face) and below 1E-15 at |q| = 6/√α. The mesh sum of the
!> model also contains the images R + L of R in the supercell of the k mesh, weighted with
!> erfc(|L|/(2√α))/|L|; α <= |L_min|²/144, with the shortest supercell vector L_min, keeps
!> them below erfc(6) = 2E-17 also in long cells with few mesh points along the long axis.
!> \param bs_env ...
!> \param nkp_grid size of the k mesh
!> \param bmat reciprocal lattice vectors b_i (columns)
!> \param n_dim number of periodic directions, 2 or 3
!> \return Gaussian exponent α
! **************************************************************************************************
   FUNCTION gaussian_exponent_of_gamma_model(bs_env, nkp_grid, bmat, n_dim) RESULT(alpha)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: nkp_grid(3)
      REAL(KIND=dp), INTENT(IN)                          :: bmat(3, 3)
      INTEGER, INTENT(IN)                                :: n_dim
      REAL(KIND=dp)                                      :: alpha

      INTEGER                                            :: i
      REAL(KIND=dp)                                      :: g_min, l_min, supercell(3, 3)
      REAL(KIND=dp), ALLOCATABLE                         :: g_vectors(:, :), lengths(:), &
                                                            supercell_vectors(:, :)

      ! the shortest G is not longer than the shortest b_i
      CALL lattice_vectors_within_radius(bmat, n_dim, MINVAL(NORM2(bmat(:, 1:n_dim), DIM=1)), &
                                         g_vectors)
      ALLOCATE (lengths(SIZE(g_vectors, 2)))
      lengths(:) = NORM2(g_vectors, DIM=1)
      g_min = MINVAL(lengths, MASK=lengths > 0.0_dp)
      DEALLOCATE (g_vectors, lengths)
      ! the shortest supercell vector is not longer than the shortest N_i a_i
      DO i = 1, 3
         supercell(:, i) = REAL(nkp_grid(i), dp)*bs_env%hmat(:, i)
      END DO
      CALL lattice_vectors_within_radius(supercell, n_dim, &
                                         MINVAL(NORM2(supercell(:, 1:n_dim), DIM=1)), &
                                         supercell_vectors)
      ALLOCATE (lengths(SIZE(supercell_vectors, 2)))
      lengths(:) = NORM2(supercell_vectors, DIM=1)
      l_min = MINVAL(lengths, MASK=lengths > 0.0_dp)
      alpha = MIN(1.0_dp/g_min**2, l_min**2/(4.0_dp*gaussian_cutoff))
      DEALLOCATE (supercell_vectors, lengths)
   END FUNCTION gaussian_exponent_of_gamma_model

! **************************************************************************************************
!> \brief All lattice vectors v = Σ_i n_i basis_i (i = 1, ..., n_dim) with |v| <= radius.
!> |n_i| <= radius (g⁻¹)_ii^(1/2) with the metric g_ij = basis_i·basis_j, also in a skewed cell.
!> \param basis lattice vectors (columns)
!> \param n_dim number of lattice vectors used, 2 or 3
!> \param radius ...
!> \param vectors Cartesian lattice vectors, the zero vector included
! **************************************************************************************************
   SUBROUTINE lattice_vectors_within_radius(basis, n_dim, radius, vectors)
      REAL(KIND=dp), INTENT(IN)                          :: basis(3, 3)
      INTEGER, INTENT(IN)                                :: n_dim
      REAL(KIND=dp), INTENT(IN)                          :: radius
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: vectors(:, :)

      INTEGER                                            :: i_pass, n1, n2, n3, n_max(3), n_vectors
      REAL(KIND=dp)                                      :: metric(3, 3), metric_inverse(3, 3), v(3)

      metric(:, :) = MATMUL(TRANSPOSE(basis), basis)
      IF (n_dim == 2) THEN
         metric(:, 3) = [0.0_dp, 0.0_dp, 1.0_dp]
         metric(3, :) = [0.0_dp, 0.0_dp, 1.0_dp]
      END IF
      metric_inverse(:, :) = inv_3x3(metric)
      DO n1 = 1, 3
         n_max(n1) = FLOOR(radius*SQRT(metric_inverse(n1, n1)) + 1.0E-8_dp)
      END DO
      IF (n_dim == 2) n_max(3) = 0
      n_vectors = 0
      DO i_pass = 1, 2
         n_vectors = 0
         DO n1 = -n_max(1), n_max(1)
            DO n2 = -n_max(2), n_max(2)
               DO n3 = -n_max(3), n_max(3)
                  v(:) = MATMUL(basis, REAL([n1, n2, n3], dp))
                  IF (NORM2(v) > radius*(1.0_dp + 1.0E-8_dp)) CYCLE
                  n_vectors = n_vectors + 1
                  IF (i_pass == 2) vectors(:, n_vectors) = v
               END DO
            END DO
         END DO
         IF (i_pass == 1) ALLOCATE (vectors(3, n_vectors))
      END DO
   END SUBROUTINE lattice_vectors_within_radius

! **************************************************************************************************
!> \brief Shortest images q + G of the χ/W mesh points. A mesh point on the boundary of the
!> Wigner-Seitz cell (even meshes) has several equally short images; all of them are returned.
!> \param bmat reciprocal lattice vectors (columns)
!> \param n_dim number of periodic directions, 2 or 3
!> \param q Cartesian q of the mesh points
!> \param q_images Cartesian q + G of all shortest images
!> \param image_point mesh point of each image
! **************************************************************************************************
   SUBROUTINE shortest_images_of_mesh_points(bmat, n_dim, q, q_images, image_point)
      REAL(KIND=dp), INTENT(IN)                          :: bmat(3, 3)
      INTEGER, INTENT(IN)                                :: n_dim
      REAL(KIND=dp), INTENT(IN)                          :: q(:, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: q_images(:, :)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: image_point(:)

      INTEGER                                            :: i_g, i_pass, iq, n_g, n_images
      REAL(KIND=dp)                                      :: shortest
      REAL(KIND=dp), ALLOCATABLE                         :: g_vectors(:, :), lengths(:)

      ! the shortest image is not longer than q, so |G| <= 2|q|
      CALL lattice_vectors_within_radius(bmat, n_dim, 2.0_dp*MAXVAL(NORM2(q, DIM=1)), g_vectors)
      n_g = SIZE(g_vectors, 2)
      ALLOCATE (lengths(n_g))
      n_images = 0
      DO i_pass = 1, 2
         n_images = 0
         DO iq = 1, SIZE(q, 2)
            DO i_g = 1, n_g
               lengths(i_g) = NORM2(q(:, iq) + g_vectors(:, i_g))
            END DO
            shortest = MINVAL(lengths)
            DO i_g = 1, n_g
               IF (lengths(i_g) > shortest + eps_equal_image_length*MAX(1.0_dp, shortest)) CYCLE
               n_images = n_images + 1
               IF (i_pass == 1) CYCLE
               q_images(:, n_images) = q(:, iq) + g_vectors(:, i_g)
               image_point(n_images) = iq
            END DO
         END DO
         IF (i_pass == 1) ALLOCATE (q_images(3, n_images), image_point(n_images))
      END DO
      DEALLOCATE (g_vectors, lengths)
   END SUBROUTINE shortest_images_of_mesh_points

! **************************************************************************************************
!> \brief Cartesian q of the χ/W mesh, folded into |q_i| <= 1/2, and the weights of the shells
!> around the Γ-point whose weighted average replaces the value at q = 0 of a Γ-centred mesh.
!> W - M is smooth at the Γ-point up to a direction-dependent limit c(q̂) of the wings and pair densities,
!> odd or a quadratic form q̂ᵀ C q̂. The mesh sum of c is exact if its value at q = 0 is tr(C T),
!> with T the value at q = 0 of the unit dyad q̂ q̂ᵀ, derived here by Poisson summation:
!> T = ∫ q̂ q̂ᵀ exp(-|q|²/σ²) d^dq / V_cell - Σ_m≠0 m̂ m̂ᵀ exp(-|m|²/σ²)
!> with the mesh vectors m and the volume (2D: area) V_cell of a mesh cell. The integral is
!> P π^(d/2) σ^d / d with the projector P on the periodic directions. T is independent of σ
!> up to exp(-σ²|G|²/4) for the reciprocal vectors G of the mesh, i.e. below 1E-16 for
!> σ = 2 max|m_i|. Weights with
!> Σ_q w_q q̂ q̂ᵀ = T give Σ_q w_q c(q̂) = tr(C T); ±q get equal weights and cancel the odd part.
!> Shells of neighbours of the Γ-point are added by increasing |q| until T is reproduced. On cubic and
!> hexagonal meshes T = I/d and the nearest shell has equal weights; anisotropic meshes need
!> further shells with weights of both signs. The error is O(1/N) in a mesh point of weight 1/N^d.
!> The neighbours are the shortest images q + G of the mesh points; a point with several equally
!> short images (on the zone boundary of small even meshes) enters with all of them, so the
!> weights keep the point symmetry of the crystal.
!> \param bs_env ...
!> \param q_mesh Cartesian q of all mesh points
!> \param shell_weights weights w_q of the mesh points in the value at q = 0 (summed over their
!>        images), 0 elsewhere and on shifted meshes
!> \param q_images Cartesian shortest images q + G of the mesh points
!> \param image_point mesh point of each image
!> \param image_weights weights of the images, w_q of a mesh point is the sum over its images; all
!>        zero if the mesh has no point q = 0 or no other point
!> \param q_near_gamma slab: further points next to the Γ-point (slab_q_points_next_to_gamma)
!> \param weights_near_gamma their weights in the value at q = 0, 1 - Σ of which is the factor of
!>        the average over the neighbours
! **************************************************************************************************
   SUBROUTINE q_mesh_and_gamma_shell_weights(bs_env, q_mesh, shell_weights, q_images, image_point, &
                                             image_weights, q_near_gamma, weights_near_gamma)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT), OPTIONAL  :: q_mesh(:, :), shell_weights(:), &
                                                            q_images(:, :)
      INTEGER, ALLOCATABLE, INTENT(OUT), OPTIONAL        :: image_point(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT), OPTIONAL  :: image_weights(:), q_near_gamma(:, :), &
                                                            weights_near_gamma(:)

      REAL(KIND=dp), PARAMETER :: eps_dyad_average = 1.0E-8_dp, eps_equal_radius = 1.0E-6_dp, &
         eps_singular_overlap = 1.0E-10_dp, min_sum_of_weights = 0.1_dp

      INTEGER                                            :: i, i_image, m1, m2, m3, m_max(3), n_dim, &
                                                            n_images, nk
      INTEGER, ALLOCATABLE                               :: points(:)
      LOGICAL, ALLOCATABLE                               :: in_shells(:), neighbour(:)
      REAL(KIND=dp) :: basis(3, 3), bmat(3, 3), cell_volume, d(3), dyad_gamma(6), &
         dyad_overlap(6, 6), dyad_overlap_inverse(6, 6), measure, mesh_vectors(3, 3), normal(3), &
         projector(3, 3), r2, radius, sigma, x(3)
      REAL(KIND=dp), ALLOCATABLE                         :: dyads(:, :), images(:, :), q(:, :), &
                                                            q_frac(:, :), q_norm(:), &
                                                            shell_dyads(:, :), weights(:)

! eps_dyad_average: largest error of T; eps_equal_radius: relative difference of |q| in one shell;
! eps_singular_overlap: eigenvalues of A Aᵀ left out of its pseudo-inverse;
! min_sum_of_weights: smallest |Σ_q w_q| (1 if T is reproduced) that is normalised to one

      nk = PRODUCT(bs_env%nkp_grid_chi_eps_W_orig)
      CALL reciprocal_lattice(bs_env, bmat, n_dim, measure)
      ALLOCATE (q_frac(3, nk), q(3, nk))
      q_frac(:, :) = bs_env%kpoints_chi_eps_W%xkp(1:3, 1:nk) - ANINT(bs_env%kpoints_chi_eps_W%xkp(1:3, 1:nk))
      q(:, :) = MATMUL(bmat, q_frac)
      CALL shortest_images_of_mesh_points(bmat, n_dim, q, images, points)
      n_images = SIZE(points)
      ALLOCATE (q_norm(n_images))
      q_norm(:) = NORM2(images, DIM=1)
      ALLOCATE (weights(n_images), SOURCE=0.0_dp)
      IF (MINVAL(q_norm) < eps_q_gamma .AND. nk > 1) THEN
         DO i = 1, 3
            mesh_vectors(:, i) = bmat(:, i)/REAL(bs_env%nkp_grid_chi_eps_W_orig(i), dp)
         END DO
         basis(:, :) = mesh_vectors
         projector(:, :) = 0.0_dp
         DO i = 1, 3
            projector(i, i) = 1.0_dp
         END DO
         IF (n_dim == 2) THEN
            normal(:) = vector_product(mesh_vectors(:, 1), mesh_vectors(:, 2))
            normal(:) = normal/NORM2(normal)
            basis(:, 3) = normal
            DO i = 1, 3
               projector(:, i) = projector(:, i) - normal(i)*normal
            END DO
         END IF
         cell_volume = ABS(DOT_PRODUCT(basis(:, 1), vector_product(basis(:, 2), basis(:, 3))))
         sigma = 2.0_dp*MAXVAL(NORM2(mesh_vectors, DIM=1))
         ! |m_i| <= |m| |row i of basis⁻¹|
         m_max(:) = CEILING(max_q_over_sigma*sigma*NORM2(inv_3x3(basis), DIM=2))
         IF (n_dim == 2) m_max(3) = 0
         dyad_gamma(:) = pi**(0.5_dp*n_dim)*sigma**n_dim/(n_dim*cell_volume)* &
                         [projector(1, 1), projector(2, 2), projector(3, 3), &
                          projector(1, 2), projector(1, 3), projector(2, 3)]
         DO m1 = -m_max(1), m_max(1)
            DO m2 = -m_max(2), m_max(2)
               DO m3 = -m_max(3), m_max(3)
                  x(:) = MATMUL(mesh_vectors, REAL([m1, m2, m3], dp))
                  r2 = SUM(x**2)
                  IF (r2 == 0.0_dp .OR. r2 > (max_q_over_sigma*sigma)**2) CYCLE
                  dyad_gamma(:) = dyad_gamma - EXP(-r2/sigma**2)/r2* &
                                  [x(1)**2, x(2)**2, x(3)**2, x(1)*x(2), x(1)*x(3), x(2)*x(3)]
               END DO
            END DO
         END DO
         ! Neighbours of the Γ-point: all images q + G /= 0, taken in shells of increasing |q + G|.
         ALLOCATE (neighbour(n_images), in_shells(n_images), dyads(6, n_images), &
                   shell_dyads(6, n_images))
         neighbour(:) = q_norm > eps_q_gamma
         dyads(:, :) = 0.0_dp
         DO i_image = 1, n_images
            IF (.NOT. neighbour(i_image)) CYCLE
            d(:) = images(:, i_image)/q_norm(i_image)
            dyads(:, i_image) = [d(1)**2, d(2)**2, d(3)**2, d(1)*d(2), d(1)*d(3), d(2)*d(3)]
         END DO
         radius = 0.0_dp
         DO
            radius = MINVAL(q_norm, MASK=neighbour .AND. q_norm > radius* &
                            (1.0_dp + eps_equal_radius))
            in_shells(:) = neighbour .AND. q_norm < radius*(1.0_dp + eps_equal_radius)
            ! Minimum-norm weights w = Aᵀ (A Aᵀ)⁺ T with the unit dyads A of the selected shells.
            shell_dyads(:, :) = dyads*SPREAD(MERGE(1.0_dp, 0.0_dp, in_shells), 1, 6)
            dyad_overlap(:, :) = MATMUL(shell_dyads, TRANSPOSE(shell_dyads))
            CALL get_pseudo_inverse_diag(dyad_overlap, dyad_overlap_inverse, eps_singular_overlap)
            weights(:) = MATMUL(MATMUL(dyad_overlap_inverse, dyad_gamma), shell_dyads)
            IF (NORM2(MATMUL(shell_dyads, weights) - dyad_gamma) < eps_dyad_average .OR. &
                ALL(in_shells .EQV. neighbour)) EXIT
         END DO
         ! If no shells reproduce T (N x 1 or N x N x 1 mesh of a crystal), the weights are the
         ! least-squares fit of T, whose sum is not 1. If it is too small to normalise the weights
         ! to Σ_q w_q = 1, take the mean of the nearest shell.
         IF (ABS(SUM(weights)) < min_sum_of_weights) THEN
            radius = MINVAL(q_norm, MASK=neighbour)
            in_shells(:) = neighbour .AND. q_norm < radius*(1.0_dp + eps_equal_radius)
            weights(:) = MERGE(1.0_dp, 0.0_dp, in_shells)
         END IF
         ! Σ_q w_q = tr(T) = 1
         weights(:) = weights/SUM(weights)
         IF (PRESENT(q_near_gamma)) THEN
            CPASSERT(PRESENT(weights_near_gamma) .AND. n_dim == 2)
            CALL slab_q_points_next_to_gamma(mesh_vectors, bs_env%hmat, cell_volume, images, &
                                             weights, q_near_gamma, weights_near_gamma)
         END IF
      END IF
      IF (PRESENT(q_mesh)) CALL MOVE_ALLOC(q, q_mesh)
      IF (PRESENT(shell_weights)) THEN
         ALLOCATE (shell_weights(nk), SOURCE=0.0_dp)
         DO i_image = 1, n_images
            shell_weights(points(i_image)) = shell_weights(points(i_image)) + weights(i_image)
         END DO
      END IF
      IF (PRESENT(q_images)) CALL MOVE_ALLOC(images, q_images)
      IF (PRESENT(image_point)) CALL MOVE_ALLOC(points, image_point)
      IF (PRESENT(image_weights)) CALL MOVE_ALLOC(weights, image_weights)

   END SUBROUTINE q_mesh_and_gamma_shell_weights

! **************************************************************************************************
!> \brief Replace the value at q = 0 of a Γ-centred mesh by the weighted average over the shells of
!>        neighbours of the Γ-point (q_mesh_and_gamma_shell_weights).
!> \param bs_env ...
!> \param values_q values on the χ/W mesh, last index q; the value at q = 0 is replaced
!> \param plan the q of each column and the (r_l, r_l') of each row of values_q; the rows carry a
!>        phase exp(i q·d), so the average runs over exp(-i (q + G)·d) values_q of the images q +
!>        G, which is smooth in q. d = r_l - r_l' of the grid points folded into the cell; when the
!>        zone integral of the Γ-point model replaces its mesh sum (gamma_zone_integral of
!>        gwkp_env), W minus the model is averaged: d is then the lattice vector with the
!>        components of r_l - r_l' along the cell vectors rounded, as for the model in
!>        add_gamma_corr_ll; for a component halfway between two integers their mean
!> \param values_near_gamma values at the points λ m, the further q points of plan, indexed as
!>        values_q; the value at q = 0 then also contains these points
!> \param gwkp_env the points λ m of values_near_gamma and their weights
! **************************************************************************************************
   SUBROUTINE gamma_value_from_shell_average(bs_env, values_q, plan, values_near_gamma, gwkp_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: values_q(:, :, :)
      TYPE(X_ll_fft_type), INTENT(IN)                    :: plan
      COMPLEX(KIND=dp), INTENT(IN), OPTIONAL             :: values_near_gamma(:, :, :)
      TYPE(gwkp_type), INTENT(IN), OPTIONAL              :: gwkp_env

      INTEGER                                            :: col, i, i_image, i_ll, i_q0
      INTEGER, ALLOCATABLE                               :: image_point(:)
      LOGICAL                                            :: model_split_off
      REAL(KIND=dp)                                      :: area, b(3, 2), mesh_weight, q_near(3)
      REAL(KIND=dp), ALLOCATABLE                         :: image_weights(:), ll_vector(:, :), &
                                                            q_images(:, :)

      CALL q_mesh_and_gamma_shell_weights(bs_env, q_images=q_images, image_point=image_point, &
                                          image_weights=image_weights)
      IF (ALL(image_weights == 0.0_dp)) RETURN
      model_split_off = .FALSE.
      IF (PRESENT(gwkp_env)) model_split_off = ALLOCATED(gwkp_env%gamma_zone_integral%head_cell_tau)
      IF (model_split_off) THEN
         ALLOCATE (ll_vector, SOURCE=MATMUL(bs_env%hmat, plan%image_shift + 0.5_dp*plan%image_tie))
      ELSE
         ALLOCATE (ll_vector, SOURCE=plan%displacement)
      END IF
      i_q0 = plan%native_to_input(image_point(MINLOC(NORM2(q_images, DIM=1), 1)))
      values_q(:, 1, i_q0) = z_zero
      mesh_weight = 1.0_dp
      IF (PRESENT(values_near_gamma)) THEN
         CPASSERT(PRESENT(gwkp_env))
         mesh_weight = 1.0_dp - SUM(gwkp_env%weights_near_gamma)
         CALL slab_reciprocal_vectors(bs_env, b, area)
         DO col = 1, SIZE(plan%further_q_to_native)
            i = plan%further_q_to_native(col) - SIZE(plan%input_to_native)
            q_near(:) = MATMUL(b, gwkp_env%q_near_gamma(1:2, i))
            DO i_ll = 1, SIZE(values_q, 1)
               values_q(i_ll, 1, i_q0) = values_q(i_ll, 1, i_q0) + &
                                         gwkp_env%weights_near_gamma(i)* &
                                         values_near_gamma(i_ll, 1, col)* &
                                         EXP(-gaussi*DOT_PRODUCT(ll_vector(:, i_ll), q_near))
            END DO
         END DO
      END IF
      DO i_image = 1, SIZE(image_weights)
         IF (image_weights(i_image) == 0.0_dp) CYCLE
         col = plan%native_to_input(image_point(i_image))
         DO i_ll = 1, SIZE(values_q, 1)
            values_q(i_ll, 1, i_q0) = values_q(i_ll, 1, i_q0) + &
                                      mesh_weight*image_weights(i_image)*values_q(i_ll, 1, col)* &
                                      EXP(-gaussi*DOT_PRODUCT(ll_vector(:, i_ll), &
                                                              q_images(:, i_image)))
         END DO
      END DO

   END SUBROUTINE gamma_value_from_shell_average

! **************************************************************************************************
!> \brief q points λ m next to the Γ-point of a slab, m the neighbours of the Γ-point in the q mesh.
!>        The difference D(q) of W and the Γ-point model has terms linear in |q| on the scale of the
!>        inverse screening length of the slab, which the mesh does not resolve. Its value at q = 0
!>        is therefore
!>
!>          D(0) = a Σ_m w_m D(λ m) + (1 - a) Σ_m w_m D(m),   a = 1/(1 - λ²),
!>
!>        with the weights w_m of the average over the neighbours. The mesh sum of D is then exact
!>        for a constant and for quadratic forms in q, whose value at q = 0 is zero, and with
!>
!>          λ = u/(Σ_m w_m |m| - u),   u = 1/Ω ∫ |q| exp(-|q|²/σ²) d²q - Σ_q |q| exp(-|q|²/σ²),
!>
!>        also for |q|; Ω is the area per mesh point and u the value at q = 0 that makes the mesh
!>        sum of |q| exact for large σ (Poisson summation). Hexagonal lattice: λ = 0.266.
!> \param mesh_vectors vectors between neighbouring points of the q mesh
!> \param hmat cell matrix
!> \param area_per_point Ω
!> \param q_images points q + G of the mesh
!> \param image_weights w_m, zero for all points but the neighbours of the Γ-point
!> \param q_near_gamma points λ m in units of the reciprocal lattice vectors, not allocated unless
!>        0 < λ < max_lambda: on very anisotropic meshes a and 1 - a are large and of opposite sign
!> \param weights_near_gamma a w_m
! **************************************************************************************************
   SUBROUTINE slab_q_points_next_to_gamma(mesh_vectors, hmat, area_per_point, q_images, &
                                          image_weights, &
                                          q_near_gamma, weights_near_gamma)
      REAL(KIND=dp), INTENT(IN)                          :: mesh_vectors(3, 3), hmat(3, 3), &
                                                            area_per_point, q_images(:, :), &
                                                            image_weights(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: q_near_gamma(:, :), weights_near_gamma(:)

      REAL(KIND=dp), PARAMETER                           :: max_lambda = 0.5_dp, &
                                                            relative_sigma = 8.0_dp

      INTEGER                                            :: i, i_image, m1, m2, m_max(2)
      REAL(KIND=dp)                                      :: lambda, mean_distance, q_norm, sigma, &
                                                            value_at_zero

! relative_sigma: σ in units of the longest mesh vector (λ to 0.1 %)

      sigma = relative_sigma*MAXVAL(NORM2(mesh_vectors(:, 1:2), DIM=1))
      ! |m_1| <= |q| |b_2|/Ω and |m_2| <= |q| |b_1|/Ω for q = m_1 b_1 + m_2 b_2
      m_max(:) = CEILING(max_q_over_sigma*sigma* &
                         NORM2(mesh_vectors(:, [2, 1]), DIM=1)/area_per_point)
      value_at_zero = 0.5_dp*pi*SQRT(pi)*sigma**3/area_per_point
      DO m1 = -m_max(1), m_max(1)
         DO m2 = -m_max(2), m_max(2)
            q_norm = NORM2(m1*mesh_vectors(:, 1) + m2*mesh_vectors(:, 2))
            value_at_zero = value_at_zero - q_norm*EXP(-(q_norm/sigma)**2)
         END DO
      END DO
      mean_distance = SUM(image_weights*NORM2(q_images, DIM=1))
      IF (value_at_zero <= 0.0_dp .OR. mean_distance <= value_at_zero) RETURN
      lambda = value_at_zero/(mean_distance - value_at_zero)
      IF (lambda >= max_lambda) RETURN
      ALLOCATE (q_near_gamma(3, COUNT(image_weights /= 0.0_dp)))
      ALLOCATE (weights_near_gamma, &
                SOURCE=PACK(image_weights, image_weights /= 0.0_dp)/(1.0_dp - lambda**2))
      i = 0
      DO i_image = 1, SIZE(image_weights)
         IF (image_weights(i_image) == 0.0_dp) CYCLE
         i = i + 1
         q_near_gamma(:, i) = lambda/twopi*MATMUL(q_images(:, i_image), hmat)
      END DO

   END SUBROUTINE slab_q_points_next_to_gamma

! **************************************************************************************************
!> \brief Fourier integral of the Gaussian-damped screened Coulomb potential (derived here),
!>
!>    Y(x) = ∫ d³p exp(-a(p² + k²)) exp(-ip·x) / (p² + k²)
!>         = π²/x [exp(-kx) erfc(k√a - x/(2√a)) - exp(kx) erfc(k√a + x/(2√a))],
!>    Y(0) = 2π² [exp(-ak²)/√(πa) - k erfc(k√a)],   for k = 0: Y(x) = 2π² erf(x/(2√a))/x,
!>
!> and dY/dx. Both exp(±kx) erfc(...) are written as exp(-ak² - x²/(4a)) erfc_scaled(...) where the
!> argument of erfc is positive, so nothing overflows.
!> \param x |x|
!> \param a Gaussian exponent
!> \param k screening wave vector
!> \param y Y(x)
!> \param dy dY/dx, zero at x = 0
! **************************************************************************************************
   ELEMENTAL SUBROUTINE gaussian_damped_coulomb_integral(x, a, k, y, dy)
      REAL(KIND=dp), INTENT(IN)                          :: x, a, k
      REAL(KIND=dp), INTENT(OUT)                         :: y, dy

      REAL(KIND=dp)                                      :: b, db, gauss, sqrt_a, t1, t2, z1, z2

      sqrt_a = SQRT(a)
      IF (x < 1.0E-8_dp*sqrt_a) THEN
         y = 2.0_dp*pi**2*(EXP(-a*k*k)/SQRT(pi*a) - k*ERFC(k*sqrt_a))
         dy = 0.0_dp
         RETURN
      END IF
      z1 = k*sqrt_a - 0.5_dp*x/sqrt_a
      z2 = k*sqrt_a + 0.5_dp*x/sqrt_a
      gauss = EXP(-a*k*k - 0.25_dp*x*x/a)
      IF (z1 >= 0.0_dp) THEN
         t1 = gauss*ERFC_SCALED(z1)
      ELSE
         t1 = EXP(-k*x)*ERFC(z1)
      END IF
      t2 = gauss*ERFC_SCALED(z2)
      b = t1 - t2
      db = -k*(t1 + t2) + 2.0_dp*gauss/SQRT(pi*a)
      y = pi**2*b/x
      dy = pi**2*(db/x - b/(x*x))
   END SUBROUTINE gaussian_damped_coulomb_integral

! **************************************************************************************************
!> \brief G = 0 term of the Gaussian-damped model of head and wings of Wc at p /= 0,
!> 3D: Wc_00 = 4π exp(-a(pᵀEp + k²))/(pᵀEp + k²) - 4π exp(-α p²)/p²,
!>     Wc_l0 = -t_l·p exp(-a(pᵀEp + k²))/(pᵀEp + k²),
!>     with ε_00(p) = (pᵀEp + k²)/p² and a = α/λ_max(E), so the screened Gaussian is at most as
!>     narrow as the bare one; a metal, whose head is regular at p = 0, has instead
!>     Wc_00 = 4π/k² exp(-α p²) - 4π exp(-α p²)/p², Wc_l0 = -t_l·p/k² exp(-α p²);
!> 2D: Wc_00 = 2π (ε⁻¹_00 - 1)/|p| exp(-α p²), Wc_l0 = -t_l·p̂ ε⁻¹_00 exp(-α p²),
!>     ε_00(p) = 1 + 2π|p| p̂ᵀAp̂ + κ/|p|.
!> head is Wc_00 without the factor 1/M_0(0)², wing the vector multiplying t_l.
!> At p = 0 (3D, mesh of one point) head is the regular part of Wc_00, as in the Ewald sum:
!> 4π(α - a) for an insulator (k = 0), 4π(exp(-a k²)/k² + α) with free carriers, 4π(1/k² + α) for
!> the model of a metal; the singular part
!> 4π/(pᵀEp) - 4π/p² and the wings, odd in p, are left to the zone integral.
!> \param p Cartesian q + G
!> \param is_slab ...
!> \param metallic the 3D model of a metal
!> \param response_tensor E (3D) or A (2D)
!> \param screening k² (3D) or κ (2D) of the free carriers
!> \param screened_exponent a (3D)
!> \param alpha α
!> \param head ...
!> \param wing ...
! **************************************************************************************************
   PURE SUBROUTINE gaussian_damped_head_and_wing(p, is_slab, metallic, response_tensor, screening, &
                                                 screened_exponent, alpha, head, wing)
      REAL(KIND=dp), INTENT(IN)                          :: p(3)
      LOGICAL, INTENT(IN)                                :: is_slab, metallic
      REAL(KIND=dp), INTENT(IN)                          :: response_tensor(3, 3), screening, &
                                                            screened_exponent, alpha
      REAL(KIND=dp), INTENT(OUT)                         :: head, wing(3)

      REAL(KIND=dp)                                      :: eps_inverse, gauss, p2, p_norm, quadratic

      head = 0.0_dp
      wing(:) = 0.0_dp
      p2 = DOT_PRODUCT(p, p)
      IF (is_slab) THEN
         IF (alpha*p2 > gaussian_cutoff) RETURN
         p_norm = SQRT(p2)
         gauss = EXP(-alpha*p2)
         quadratic = MAX(0.0_dp, DOT_PRODUCT(p, MATMUL(response_tensor, p)))
         eps_inverse = p_norm/(p_norm + twopi*quadratic + screening)
         head = twopi*(eps_inverse - 1.0_dp)/p_norm*gauss
         wing(:) = -eps_inverse*gauss*p/p_norm
      ELSE IF (NORM2(p) < eps_q_gamma) THEN
         IF (metallic) THEN
            head = fourpi*(1.0_dp/screening + alpha)
         ELSE IF (screening > 0.0_dp) THEN
            head = fourpi*(EXP(-screened_exponent*screening)/screening + alpha)
         ELSE
            head = fourpi*(alpha - screened_exponent)
         END IF
      ELSE IF (metallic) THEN
         IF (alpha*p2 <= gaussian_cutoff) THEN
            gauss = EXP(-alpha*p2)
            head = fourpi*gauss*(1.0_dp/screening - 1.0_dp/p2)
            wing(:) = -gauss*p/screening
         END IF
      ELSE
         quadratic = DOT_PRODUCT(p, MATMUL(response_tensor, p)) + screening
         IF (screened_exponent*quadratic <= gaussian_cutoff) THEN
            gauss = EXP(-screened_exponent*quadratic)
            head = fourpi*gauss/quadratic
            wing(:) = -gauss*p/quadratic
         END IF
         IF (alpha*p2 <= gaussian_cutoff) head = head - fourpi*EXP(-alpha*p2)/p2
      END IF
   END SUBROUTINE gaussian_damped_head_and_wing

! **************************************************************************************************
!> \brief Quadrature of the slab plane, ∫ d²q f(q) A/(2π)², for the G = 0 term of the
!> Gaussian-damped model times exp(-iq·R): uniform in the polar angle, which is exact for the
!> periodic angular dependence up to the order of the nodes, Gauss-Legendre in |q| ∈ [0, 6/√α].
!> exp(-iq·R) runs through up to 6|R|/√α radians; the node counts follow from the largest cell.
!> \param bs_env ...
!> \param cells integer lattice vectors of the cells
!> \param alpha Gaussian exponent α
!> \param nodes Cartesian q of the nodes
!> \param weights weights, including |q| d|q| dθ A/(2π)²
! **************************************************************************************************
   SUBROUTINE slab_plane_quadrature(bs_env, cells, alpha, nodes, weights)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: cells(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: alpha
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: nodes(:, :), weights(:)

      INTEGER                                            :: i_angle, i_cell, i_node, i_radial, &
                                                            n_angle, n_radial
      REAL(KIND=dp)                                      :: area, b(3, 2), e1(3), e2(3), phase_max, &
                                                            q_max, theta
      REAL(KIND=dp), ALLOCATABLE                         :: radial_nodes(:), radial_weights(:)

      CALL slab_reciprocal_vectors(bs_env, b, area)
      e1(:) = b(:, 1)/NORM2(b(:, 1))
      e2(:) = b(:, 2) - DOT_PRODUCT(b(:, 2), e1)*e1
      e2(:) = e2/NORM2(e2)
      q_max = SQRT(gaussian_cutoff/alpha)
      phase_max = 0.0_dp
      DO i_cell = 1, SIZE(cells, 2)
         phase_max = MAX(phase_max, q_max*NORM2(MATMUL(bs_env%hmat, REAL(cells(:, i_cell), dp))))
      END DO
      n_radial = min_radial_nodes + CEILING(phase_max)
      n_angle = min_angle_nodes + 2*CEILING(phase_max)
      ALLOCATE (radial_nodes(n_radial), radial_weights(n_radial))
      CALL gauss_legendre(n_radial, radial_nodes, radial_weights)
      ALLOCATE (nodes(3, n_radial*n_angle), weights(n_radial*n_angle))
      i_node = 0
      DO i_angle = 1, n_angle
         theta = twopi*REAL(i_angle, dp)/REAL(n_angle, dp)
         DO i_radial = 1, n_radial
            i_node = i_node + 1
            nodes(:, i_node) = 0.5_dp*q_max*(radial_nodes(i_radial) + 1.0_dp)* &
                               (COS(theta)*e1 + SIN(theta)*e2)
            weights(i_node) = area/twopi**2*twopi/REAL(n_angle, dp)*0.5_dp*q_max* &
                              radial_weights(i_radial)*NORM2(nodes(:, i_node))
         END DO
      END DO
      DEALLOCATE (radial_nodes, radial_weights)
   END SUBROUTINE slab_plane_quadrature

! **************************************************************************************************
!> \brief Integrate the 1/q² (3D) or 1/|q| (2D slab) head of V over the Brillouin zone, minus its
!> sum over the mesh. 1/q² is damped by exp(-α q²) and summed over all G (Gaussian-damped
!> model, gaussian_exponent_of_gamma_model), so the zone integral is
!>
!>    Ω/(2π)³ ∫ d³q exp(-α q²) exp(-iq·R')/q² = Ω/(2π)³ 2π² erf(|R'|/(2√α))/|R'|
!>
!> in 3D, a radial quadrature in 2D. R' are the shortest images R + N L of the cell in the
!> supercell of the mesh, exp(iq₁·(R' - R)) with a mesh point q₁ the Bloch phase of a shifted
!> mesh. The mesh sum at q /= 0 is subtracted by the lattice FFT, the shell average of the value at
!> q = 0 of a Γ-centred mesh once more with phase 1. If the operator keeps its exact value at the
!> mesh point q = 0 instead of the shell average, the model enters there with its terms G /= 0.
!> In 3D the returned coefficient multiplies the factored head density
!> 4π Z_l0(0)*conjg(Z_l'0(0))/M_0(0)²; in 2D it has units of inverse in-plane momentum.
!> \param bs_env ...
!> \param mesh q mesh of V, the k mesh or for a slab the refined mesh
!> \param full_slab_coulomb_at_q_zero the operator at the mesh point q = 0 is its value there
!>        (Ewald sum without the singular term at q + G = 0), not the average over the neighbours
!> \param coefficients ...
! **************************************************************************************************
   SUBROUTINE singular_head_cell_coefficients(bs_env, mesh, full_slab_coulomb_at_q_zero, &
                                              coefficients)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(kpoint_type), INTENT(IN)                      :: mesh
      LOGICAL, INTENT(IN)                                :: full_slab_coulomb_at_q_zero
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: coefficients(:)

      COMPLEX(KIND=dp)                                   :: bloch_phase
      COMPLEX(KIND=dp), ALLOCATABLE                      :: mesh_cells(:, :, :), mesh_values(:, :, :)
      INTEGER                                            :: i_cell_image, i_g, icell, iq, n_dim, &
                                                            n_radial, nk
      INTEGER, ALLOCATABLE                               :: cells(:, :)
      LOGICAL                                            :: is_slab
      REAL(KIND=dp)                                      :: alpha, bmat(3, 3), cell_image_weight, &
                                                            distance, dy, measure, p(3), p2, &
                                                            q_max, y
      REAL(KIND=dp), ALLOCATABLE                         :: cell_images(:, :), g_vectors(:, :), &
                                                            q_mesh(:, :), q_nodes(:), &
                                                            shell_weights(:), weights(:)

      nk = PRODUCT(mesh%nkp_grid)
      ALLOCATE (cells, SOURCE=cells_of_k_mesh(mesh%nkp_grid))
      is_slab = ALL(bs_env%periodic == [1, 1, 0])
      CALL reciprocal_lattice(bs_env, bmat, n_dim, measure)
      alpha = gaussian_exponent_of_gamma_model(bs_env, mesh%nkp_grid, bmat, n_dim)
      IF (full_slab_coulomb_at_q_zero) THEN
         ALLOCATE (shell_weights(nk), SOURCE=0.0_dp)
         ALLOCATE (q_mesh, SOURCE=MATMUL(bmat, mesh%xkp(:, :nk) - ANINT(mesh%xkp(:, :nk))))
      ELSE
         CPASSERT(ALL(mesh%nkp_grid == bs_env%nkp_grid_chi_eps_W_orig))
         CALL q_mesh_and_gamma_shell_weights(bs_env, q_mesh, shell_weights)
      END IF
      q_max = SQRT(gaussian_cutoff/alpha)
      ALLOCATE (coefficients(SIZE(cells, 2)), SOURCE=z_zero)
      DO icell = bs_env%para_env%mepos + 1, SIZE(cells, 2), bs_env%para_env%num_pe
         CALL supercell_images_of_cell(bs_env, mesh%nkp_grid, cells(:, icell), cell_images, &
                                       cell_image_weight)
         distance = NORM2(cell_images(:, 1))
         IF (is_slab) THEN
            ! A/(2π)² ∫ d²q exp(-α q²) exp(-iq·R')/|q| = A/(2π) ∫ dq exp(-α q²) J₀(q|R'|), the same
            ! for all images R', which are equally long
            n_radial = min_radial_nodes + CEILING(q_max*distance)
            ALLOCATE (q_nodes(n_radial), weights(n_radial))
            CALL gauss_legendre(n_radial, q_nodes, weights)
            q_nodes(:) = 0.5_dp*q_max*(q_nodes + 1.0_dp)
            y = twopi*0.5_dp*q_max*SUM(weights*EXP(-alpha*q_nodes**2)*BESSEL_J0(q_nodes*distance))
            DEALLOCATE (q_nodes, weights)
         ELSE
            CALL gaussian_damped_coulomb_integral(distance, alpha, 0.0_dp, y, dy)
         END IF
         DO i_cell_image = 1, SIZE(cell_images, 2)
            bloch_phase = cell_image_weight* &
                          EXP(gaussi*DOT_PRODUCT(q_mesh(:, 1), cell_images(:, i_cell_image) - &
                                                 MATMUL(bs_env%hmat, REAL(cells(:, icell), dp))))
            coefficients(icell) = coefficients(icell) + bloch_phase*measure*y
         END DO
         DEALLOCATE (cell_images)
      END DO
      CALL bs_env%para_env%sum(coefficients)

      ! (1/N_q) Σ_q≠0 Σ_G exp(-α|q+G|²) exp(-iqR)/|q+G|^(d-1) for all cells R at once; the mesh
      ! point q = 0 enters only through the shell average, or, on a mesh of one point or for an
      ! exact value at q = 0, with the terms G /= 0, which V(q = 0) keeps, and in 3D with the
      ! regular part -α of the term G = 0, exp(-α q²)/q² = 1/q² - α + O(q²), like the Ewald sum
      CALL lattice_vectors_within_radius(bmat, n_dim, q_max + MAXVAL(NORM2(q_mesh, DIM=1)), &
                                         g_vectors)
      ALLOCATE (mesh_values(1, 1, nk), SOURCE=z_zero)
      ALLOCATE (mesh_cells(1, 1, SIZE(cells, 2)))
      DO iq = bs_env%para_env%mepos + 1, nk, bs_env%para_env%num_pe
         IF (nk > 1 .AND. NORM2(q_mesh(:, iq)) < eps_q_gamma .AND. &
             .NOT. full_slab_coulomb_at_q_zero) CYCLE
         DO i_g = 1, SIZE(g_vectors, 2)
            p(:) = q_mesh(:, iq) + g_vectors(:, i_g)
            p2 = DOT_PRODUCT(p, p)
            IF (alpha*p2 > gaussian_cutoff) CYCLE
            IF (NORM2(p) < eps_q_gamma) THEN
               IF (n_dim == 3) mesh_values(1, 1, iq) = mesh_values(1, 1, iq) - alpha
               CYCLE
            END IF
            mesh_values(1, 1, iq) = mesh_values(1, 1, iq) + EXP(-alpha*p2)/SQRT(p2)**(n_dim - 1)
         END DO
      END DO
      CALL bs_env%para_env%sum(mesh_values)
      CALL k_grid_to_cell_fft(mesh_values, mesh%xkp(:, :nk), mesh%nkp_grid, cells, mesh_cells)
      coefficients(:) = coefficients - mesh_cells(1, 1, :) - SUM(shell_weights*mesh_values(1, 1, :))/REAL(nk, dp)
      DEALLOCATE (g_vectors, mesh_cells, mesh_values, q_mesh, shell_weights)
   END SUBROUTINE singular_head_cell_coefficients

! **************************************************************************************************
!> \brief 2D slab: the two matrices F_density and F_external of the Γ-point correction.
!> With the vector f of the charges of the RI functions, P=I-ff†/(f†f) removes the net charge
!> and V_b=P V_reg(0) P is the Coulomb matrix at the Γ-point between neutral RI densities.
!> F_density = M⁺ P V_b¹ᐟ² multiplies the induced density, F_external = M⁺ V_reg P V_b⁻¹ᐟ² the
!> external potential, with M⁺ the smooth regularized inverse of the metric
!> (regularized_metric_inverse), the same as for M(q). F_external differs from F_density by the
!> finite coupling in V_reg between the net charge and the neutral densities.
!> \param qs_env ...
!> \param bs_env ...
!> \param metric ...
!> \param F_density ...
!> \param F_external ...
! **************************************************************************************************
   SUBROUTINE slab_gamma_F_density_and_F_external(qs_env, bs_env, metric, F_density, F_external)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      COMPLEX(KIND=dp), INTENT(IN)                       :: metric(:, :)
      COMPLEX(KIND=dp), INTENT(OUT)                      :: F_density(:, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: F_external(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'slab_gamma_F_density_and_F_external'

      COMPLEX(KIND=dp), ALLOCATABLE :: body_inverse(:, :), body_sqrt(:, :), charge(:), &
         charge_contracted(:), metric_inverse(:, :), projector(:, :), U(:, :), V_regular(:, :)
      INTEGER                                            :: handle, i_col, i_row, n_ref, n_ri

      CALL timeset(routineN, handle)

      n_ri = bs_env%n_RI
      n_ref = n_ri
      IF (bs_env%auto_ri%enabled) n_ref = SUM(bs_env%auto_ri%sizes_ref_RI)
      CALL coulomb_matrix_gamma(qs_env, bs_env, V_regular)
      ALLOCATE (charge(n_ref))
      CALL charges_of_ri_functions(qs_env, charge)
      IF (bs_env%auto_ri%enabled) THEN
         CALL auto_ri_contraction_of_all_atoms(bs_env%auto_ri, U)
         ALLOCATE (charge_contracted(n_ri))
         charge_contracted(:) = MATMUL(CONJG(TRANSPOSE(U)), charge)
         CALL MOVE_ALLOC(charge_contracted, charge)
         DEALLOCATE (U)
      END IF
      CPASSERT(REAL(DOT_PRODUCT(charge, charge), dp) > 0.0_dp)
      charge(:) = charge/SQRT(REAL(DOT_PRODUCT(charge, charge), dp))
      ALLOCATE (projector(n_ri, n_ri), body_sqrt(n_ri, n_ri), body_inverse(n_ri, n_ri), metric_inverse(n_ri, n_ri))
      DO i_col = 1, n_ri
         DO i_row = 1, n_ri
            projector(i_row, i_col) = -charge(i_row)*CONJG(charge(i_col))
         END DO
         projector(i_col, i_col) = projector(i_col, i_col) + z_one
      END DO
      body_sqrt(:, :) = MATMUL(projector, MATMUL(V_regular, projector))
      body_inverse(:, :) = body_sqrt
      CALL local_complex_power(body_sqrt, 0.5_dp, 0.0_dp, relative_eps=bs_env%regularization_RI)
      CALL local_complex_power(body_inverse, -0.5_dp, 0.0_dp, relative_eps=bs_env%regularization_RI)
      CALL regularized_metric_inverse(metric, bs_env%regularization_RI, metric_inverse)
      F_density = MATMUL(metric_inverse, MATMUL(projector, body_sqrt))
      ALLOCATE (F_external(n_ri, n_ri))
      F_external(:, :) = MATMUL(metric_inverse, MATMUL(V_regular, MATMUL(projector, body_inverse)))
      DEALLOCATE (V_regular, charge, projector, body_sqrt, body_inverse, metric_inverse)

      CALL timestop(handle)

   END SUBROUTINE slab_gamma_F_density_and_F_external

! **************************************************************************************************
!> \brief In-plane reciprocal vectors and area for an arbitrary XY cell.
!> \param bs_env ...
!> \param b ...
!> \param area ...
! **************************************************************************************************
   SUBROUTINE slab_reciprocal_vectors(bs_env, b, area)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(OUT)                         :: b(3, 2), area

      REAL(KIND=dp)                                      :: normal(3)

      normal = vector_product(bs_env%hmat(:, 1), bs_env%hmat(:, 2))
      area = NORM2(normal)
      CPASSERT(area > 0.0_dp)
      normal = normal/area
      b(:, 1) = twopi*vector_product(bs_env%hmat(:, 2), normal)/area
      b(:, 2) = twopi*vector_product(normal, bs_env%hmat(:, 1))/area
   END SUBROUTINE slab_reciprocal_vectors

! **************************************************************************************************
!> \brief Integrate head and wings of the Γ-point correction over the Brillouin zone, in 2D and 3D.
!> The model of Wc at small q is damped by a Gaussian and summed over all G
!> (gaussian_damped_head_and_wing), which makes it periodic and smooth except at the Γ-point. Its
!> zone integral times exp(-iq·R') is the integral of the G = 0 term over all q, in closed form in
!> 3D (derived here, E = LLᵀ, ρ = (R'ᵀE⁻¹R')^(1/2), Y from gaussian_damped_coulomb_integral):
!>
!>    ∫ d³q exp(-a(qᵀEq + k²)) exp(-iq·R')/(qᵀEq + k²) = det(E)^(-1/2) Y(ρ),
!>    ∫ d³q exp(-a(qᵀEq + k²)) q exp(-iq·R')/(qᵀEq + k²) = i det(E)^(-1/2) dY/dρ E⁻¹R'/ρ,
!>
!> and a quadrature of the plane in 2D. R' are the shortest images R + N L of the cell in the
!> supercell of the mesh, exp(iq₁·(R' - R)) with a mesh point q₁ the Bloch phase of a shifted
!> mesh. The regular mesh sum already contains the model at all mesh points q /= 0, which is
!> subtracted here with exp(-iqR) for all cells R by one lattice FFT. The value at q = 0 of a
!> Γ-centred mesh is the weighted shell average (q_mesh_and_gamma_shell_weights), so the shells
!> are subtracted once more with phase 1. Per cell only the head and one Cartesian wing coefficient
!> per frequency are stored; the wing on the grid is wing_cartesian(ω) times that coefficient.
!> \param bs_env ...
!> \param q_mesh Cartesian q of the mesh points
!> \param shell_weights weights of the mesh points in the value at q = 0
!> \param response_tensor E(ω) in 3D, ε_00(q̂) = q̂ᵀEq̂; A(ω) in 2D, ε_00(q) = 1 + 2π|q| q̂ᵀAq̂
!> \param free_carrier_screening static screening of free carriers at the electronic temperature,
!>        3D: k² in ε_00(q) = (qᵀEq + k²)/q², 2D: κ in ε_00(q) = 1 + 2π|q| q̂ᵀAq̂ + κ/|q|
!> \param model Γ-point correction per real-space cell, slab: without the zone integral
!> \param zone_integral slab: the zone integral on the cells of the mesh of G in Σ; this long-range
!>        part of W decays beyond the supercell of the q mesh and is therefore not continued
!>        periodically
!> \param q_near_gamma slab: q points next to the Γ-point
!> \param weights_near_gamma their weights in the value at q = 0
! **************************************************************************************************
   SUBROUTINE gamma_corr_cell_integrals(bs_env, q_mesh, shell_weights, response_tensor, &
                                        free_carrier_screening, model, zone_integral, &
                                        q_near_gamma, weights_near_gamma)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: q_mesh(:, :), shell_weights(:), &
                                                            response_tensor(:, :, :), &
                                                            free_carrier_screening(:)
      TYPE(gamma_correction_type), INTENT(INOUT)         :: model
      TYPE(gamma_correction_type), INTENT(INOUT), &
         OPTIONAL                                        :: zone_integral
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: q_near_gamma(:, :), weights_near_gamma(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gamma_corr_cell_integrals'

      COMPLEX(KIND=dp)                                   :: bloch_phase
      COMPLEX(KIND=dp), ALLOCATABLE :: head_frequency(:, :), head_integral(:, :), &
         mesh_cells(:, :, :), mesh_values(:, :, :), shell_average(:, :)
      INTEGER                                            :: handle, i_cell, i_cell_image, i_dir, &
                                                            i_frequency, i_g, iq, n_cells, n_dim, &
                                                            n_frequency, n_near_gamma, nk
      INTEGER, ALLOCATABLE                               :: cells(:, :)
      LOGICAL                                            :: is_slab
      LOGICAL, ALLOCATABLE                               :: metallic(:)
      REAL(KIND=dp) :: alpha, bmat(3, 3), cell_image_weight, dy, dy_bare, eigenvalues(3), gauss, &
         head, head_scale, measure, mesh_step(3), mesh_weight, p(3), p_max, q(3), r(3), rho, &
         tensor_inverse(3, 3), wing(3), y, y_bare
      REAL(KIND=dp), ALLOCATABLE                         :: cell_images(:, :), determinant(:), &
                                                            g_vectors(:, :), screened_exponent(:), &
                                                            tensor_eigenvectors(:, :)

      CALL timeset(routineN, handle)

      is_slab = ALL(bs_env%periodic == [1, 1, 0])
      CPASSERT(PRESENT(zone_integral) .OR. .NOT. is_slab)
      ALLOCATE (cells, SOURCE=bs_env%ri_rs_kp%cells_R_of_k_mesh)
      nk = PRODUCT(bs_env%nkp_grid_chi_eps_W_orig)
      n_cells = SIZE(cells, 2)
      n_frequency = bs_env%num_time_freq_points
      head_scale = 1.0_dp/ri_metric_head_zero(bs_env%ri_metric)**2
      CALL reciprocal_lattice(bs_env, bmat, n_dim, measure)
      alpha = gaussian_exponent_of_gamma_model(bs_env, bs_env%nkp_grid_chi_eps_W_orig, bmat, n_dim)
      ! 3D: exponent a = α/λ_max(E) of the screened Gaussian, which reaches exp(-36) at
      ! |q| = 6/√(a λ_min(E)); 2D: α. With free carriers the head 4π/(qᵀEq + k²) is regular; where
      ! it is flat over a step q_i of the q mesh, q_iᵀ|E|q_i ≤ metallic_head_flatness k², the
      ! correction only has to add its value 4π/k² at q = 0, and E, which then hardly matters and
      ! need not be positive definite, is left out: the metallic model 4π/k² exp(-αq²)
      ALLOCATE (screened_exponent(n_frequency), determinant(n_frequency), tensor_eigenvectors(3, 3), &
                metallic(n_frequency))
      screened_exponent(:) = alpha
      metallic(:) = .FALSE.
      p_max = SQRT(gaussian_cutoff/alpha)
      IF (.NOT. is_slab) THEN
         DO i_frequency = 1, n_frequency
            tensor_eigenvectors(:, :) = response_tensor(:, :, i_frequency)
            CALL diamat_all(tensor_eigenvectors, eigenvalues)
            ! q_iᵀ|E|q_i = Σ_j |λ_j| (v_j·q_i)² with the eigenvectors v_j of E
            metallic(i_frequency) = free_carrier_screening(i_frequency) > 0.0_dp
            DO i_dir = 1, 3
               mesh_step(:) = MATMUL(TRANSPOSE(tensor_eigenvectors), bmat(:, i_dir))/ &
                              REAL(bs_env%nkp_grid_chi_eps_W_orig(i_dir), dp)
               metallic(i_frequency) = metallic(i_frequency) .AND. SUM(ABS(eigenvalues)*mesh_step**2) <= &
                  metallic_head_flatness*free_carrier_screening(i_frequency)
            END DO
            IF (.NOT. metallic(i_frequency)) THEN
               IF (eigenvalues(1) <= 0.0_dp) THEN
                  CPABORT("Γ-point dielectric tensor is not positive definite")
               END IF
               screened_exponent(i_frequency) = alpha/eigenvalues(3)
               determinant(i_frequency) = det_3x3(response_tensor(:, :, i_frequency))
               p_max = MAX(p_max, SQRT(gaussian_cutoff/ &
                                       (screened_exponent(i_frequency)*eigenvalues(1))))
            END IF
         END DO
      END IF
      ALLOCATE (head_frequency(n_cells, n_frequency), SOURCE=z_zero)
      ALLOCATE (model%wing_cell_frequency(3, n_frequency, n_cells), SOURCE=z_zero)
      IF (is_slab) THEN
         ! zone integral on the cells of the mesh of G in Σ, model at the mesh points on those of
         ! the q mesh
         CALL slab_zone_integral_of_model(bs_env, q_mesh(:, 1), response_tensor, &
                                          free_carrier_screening, alpha, &
                                          head_scale, head_integral, &
                                          zone_integral%wing_cell_frequency)
         ALLOCATE (zone_integral%head_cell_tau(SIZE(head_integral, 1), n_frequency))
         zone_integral%head_cell_tau(:, :) = MATMUL(head_integral, &
                                                    TRANSPOSE(bs_env%time_frequency_grid%cosine_frequency_to_time))
         DEALLOCATE (head_integral)
         ALLOCATE (zone_integral%wing_cartesian, SOURCE=model%wing_cartesian)
      ELSE
         DO i_cell = bs_env%para_env%mepos + 1, n_cells, bs_env%para_env%num_pe
            CALL supercell_images_of_cell(bs_env, bs_env%nkp_grid_chi_eps_W_orig, &
                                          cells(:, i_cell), &
                                          cell_images, cell_image_weight)
            DO i_cell_image = 1, SIZE(cell_images, 2)
               r(:) = cell_images(:, i_cell_image)
               bloch_phase = cell_image_weight* &
                             EXP(gaussi*DOT_PRODUCT(q_mesh(:, 1), r - &
                                                    MATMUL(bs_env%hmat, REAL(cells(:, i_cell), &
                                                                             dp))))
               CALL gaussian_damped_coulomb_integral(NORM2(r), alpha, 0.0_dp, y_bare, dy_bare)
               DO i_frequency = 1, n_frequency
                  IF (metallic(i_frequency)) THEN
                     ! ∫ d³q exp(-αq²) exp(-iq·R') = (π/α)^(3/2) exp(-R'²/(4α)), and q times the
                     ! integrand gives -i R'/(2α) times that
                     gauss = (pi/alpha)**1.5_dp*EXP(-0.25_dp*DOT_PRODUCT(r, r)/alpha)
                     head_frequency(i_cell, i_frequency) = head_frequency(i_cell, i_frequency) + &
                                                           bloch_phase*measure*head_scale*fourpi* &
                                                           (gauss/free_carrier_screening(i_frequency) - y_bare)
                     model%wing_cell_frequency(:, i_frequency, i_cell) = &
                        model%wing_cell_frequency(:, i_frequency, i_cell) + &
                        bloch_phase*measure*0.5_dp*gaussi*gauss/(alpha*free_carrier_screening(i_frequency))*r
                     CYCLE
                  END IF
                  tensor_inverse(:, :) = inv_3x3(response_tensor(:, :, i_frequency))
                  rho = SQRT(DOT_PRODUCT(r, MATMUL(tensor_inverse, r)))
                  CALL gaussian_damped_coulomb_integral(rho, screened_exponent(i_frequency), &
                                                        SQRT(free_carrier_screening(i_frequency)), &
                                                        y, dy)
                  head_frequency(i_cell, i_frequency) = head_frequency(i_cell, i_frequency) + &
                                                        bloch_phase*measure*head_scale*fourpi* &
                                                        (y/SQRT(determinant(i_frequency)) - y_bare)
                  IF (rho > 0.0_dp) model%wing_cell_frequency(:, i_frequency, i_cell) = &
                     model%wing_cell_frequency(:, i_frequency, i_cell) - &
                     bloch_phase*measure*gaussi*dy/(SQRT(determinant(i_frequency))*rho)* &
                     MATMUL(tensor_inverse, r)
               END DO
            END DO
            DEALLOCATE (cell_images)
         END DO
         CALL bs_env%para_env%sum(head_frequency)
         CALL bs_env%para_env%sum(model%wing_cell_frequency)
      END IF

      ! Model head (index 1) and wings (2:4) at the mesh points q /= 0, summed over G, without
      ! the factor 1/N_q of the mesh sum, which the lattice FFT applies. The mesh point q = 0
      ! enters only through the shell average, or, on a mesh of one point, with the terms G /= 0
      ! and in 3D with the regular part of the term G = 0 (gaussian_damped_head_and_wing at p = 0).
      CALL lattice_vectors_within_radius(bmat, n_dim, p_max + MAXVAL(NORM2(q_mesh, DIM=1)), &
                                         g_vectors)
      n_near_gamma = 0
      IF (PRESENT(weights_near_gamma)) n_near_gamma = SIZE(weights_near_gamma)
      ALLOCATE (mesh_values(4, n_frequency, nk + n_near_gamma), SOURCE=z_zero)
      ALLOCATE (mesh_cells(4, n_frequency, n_cells), shell_average(4, n_frequency))
      DO iq = bs_env%para_env%mepos + 1, nk + n_near_gamma, bs_env%para_env%num_pe
         IF (iq > nk) THEN
            q(:) = MATMUL(bmat, q_near_gamma(:, iq - nk))
         ELSE
            q(:) = q_mesh(:, iq)
         END IF
         IF (nk > 1 .AND. NORM2(q) < eps_q_gamma) CYCLE
         DO i_g = 1, SIZE(g_vectors, 2)
            p(:) = q + g_vectors(:, i_g)
            IF (NORM2(p) > p_max .OR. (is_slab .AND. NORM2(p) < eps_q_gamma)) CYCLE
            DO i_frequency = 1, n_frequency
               CALL gaussian_damped_head_and_wing(p, is_slab, metallic(i_frequency), &
                                                  response_tensor(:, :, i_frequency), &
                                                  free_carrier_screening(i_frequency), &
                                                  screened_exponent(i_frequency), alpha, head, wing)
               mesh_values(1, i_frequency, iq) = mesh_values(1, i_frequency, iq) + head_scale*head
               mesh_values(2:4, i_frequency, iq) = mesh_values(2:4, i_frequency, iq) + wing
            END DO
         END DO
      END DO
      CALL bs_env%para_env%sum(mesh_values)
      CALL k_grid_to_cell_fft(mesh_values(:, :, 1:nk), bs_env%kpoints_chi_eps_W%xkp(1:3, 1:nk), &
                              bs_env%nkp_grid_chi_eps_W_orig, cells, mesh_cells)
      ! the same combination as for W in gamma_value_from_shell_average
      mesh_weight = 1.0_dp
      IF (n_near_gamma > 0) mesh_weight = 1.0_dp - SUM(weights_near_gamma)
      shell_average(:, :) = z_zero
      DO iq = 1, nk
         shell_average(:, :) = shell_average + mesh_weight*shell_weights(iq)* &
                               mesh_values(:, :, iq)/REAL(nk, dp)
      END DO
      DO iq = 1, n_near_gamma
         shell_average(:, :) = shell_average + weights_near_gamma(iq)* &
                               mesh_values(:, :, nk + iq)/REAL(nk, dp)
      END DO
      DO i_cell = 1, n_cells
         head_frequency(i_cell, :) = head_frequency(i_cell, :) - mesh_cells(1, :, i_cell) - shell_average(1, :)
         model%wing_cell_frequency(:, :, i_cell) = model%wing_cell_frequency(:, :, i_cell) - &
                                                   mesh_cells(2:4, :, i_cell) - shell_average(2:4, :)
      END DO

      ALLOCATE (model%head_cell_tau(n_cells, n_frequency))
      model%head_cell_tau(:, :) = MATMUL(head_frequency, &
                                         TRANSPOSE(bs_env%time_frequency_grid%cosine_frequency_to_time))
      DEALLOCATE (cells, determinant, screened_exponent, g_vectors, head_frequency, mesh_cells, &
                  mesh_values, metallic, shell_average, tensor_eigenvectors)

      CALL timestop(handle)

   END SUBROUTINE gamma_corr_cell_integrals

! **************************************************************************************************
!> \brief Part W_D of the Γ-point correction of W from the free carriers: the correction minus the
!>        one without the Drude term 4πD/ω² (ω > 0) and the Thomas-Fermi term k² (ω = 0). The free
!>        carriers give W and Σ^c a sharp pole at the plasma frequency, which is close to the
!>        quasiparticle energies at low carrier density and is not continued by Padé.
!>        At q -> 0 the head of W couples an orbital only to itself, with the head M(0)/√V of the
!>        charges Z_l0 of a normalized density (M: RI metric, V: volume). The sum of ΔW(q) over the
!>        k mesh is its value in the cell R = 0, so (self_energy_of_free_carriers)
!>
!>          W_D(iτ) = M(0)²/V Re ΔW_head(R=0,iτ),   Σ_D,nn(k,∓iτ) = ∓W_D(iτ) w∓_nk(τ)
!>
!>        with the weights w∓_nk(τ) of band n in G. The wings are left out.
!>        Nothing is allocated without free carriers, or when the dielectric tensor without them is
!>        not positive definite (interband terms at the Fermi level of a metal).
!> \param bs_env ...
!> \param q_mesh Cartesian q of the mesh points
!> \param shell_weights weights of the mesh points in the value at q = 0
!> \param response_tensor E(ω) with the Drude term
!> \param drude D = s/V Σ_k Σ_n (-∂f_nk/∂ε) v v^T
!> \param gamma_correction Γ-point correction with the free carriers
!> \param free_carrier_W_tau W_D(iτ_j)
! **************************************************************************************************
   SUBROUTINE free_carrier_part_of_gamma_correction(bs_env, q_mesh, shell_weights, response_tensor, drude, &
                                                    gamma_correction, free_carrier_W_tau)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: q_mesh(:, :), shell_weights(:), &
                                                            response_tensor(:, :, :), drude(3, 3)
      TYPE(gamma_correction_type), INTENT(IN)            :: gamma_correction
      REAL(KIND=dp), ALLOCATABLE, INTENT(INOUT)          :: free_carrier_W_tau(:)

      INTEGER                                            :: i_cell, i_frequency
      REAL(KIND=dp)                                      :: eigenvalues(3), eigenvectors(3, 3)
      REAL(KIND=dp), ALLOCATABLE                         :: no_screening(:), &
                                                            response_no_drude(:, :, :)
      TYPE(gamma_correction_type)                        :: correction_no_drude

      ASSOCIATE (frequency => bs_env%time_frequency_grid%frequency)
         IF (fourpi*MAXVAL(ABS(drude)) <= free_carrier_threshold* &
             MINVAL(frequency, MASK=frequency > 0.0_dp)**2) RETURN
         ALLOCATE (response_no_drude, SOURCE=response_tensor)
         DO i_frequency = 1, SIZE(response_tensor, 3)
            IF (frequency(i_frequency) > 0.0_dp) response_no_drude(:, :, i_frequency) = &
               response_no_drude(:, :, i_frequency) - fourpi*drude/frequency(i_frequency)**2
            eigenvectors(:, :) = response_no_drude(:, :, i_frequency)
            CALL diamat_all(eigenvectors, eigenvalues)
            IF (eigenvalues(1) <= 0.0_dp) THEN
               CALL cp_warn(__LOCATION__, &
                            "The dielectric tensor without the free carriers is not "// &
                            "positive definite. The self-energy of the free carriers stays in the "// &
                            "Pade continuation, which is less accurate next to its poles.")
               RETURN
            END IF
         END DO
      END ASSOCIATE

      ALLOCATE (no_screening(SIZE(response_tensor, 3)), SOURCE=0.0_dp)
      CALL gamma_corr_cell_integrals(bs_env, q_mesh, shell_weights, response_no_drude, no_screening, &
                                     correction_no_drude)
      ALLOCATE (free_carrier_W_tau(bs_env%num_time_freq_points))
      ASSOCIATE (cells => bs_env%ri_rs_kp%cells_R_of_k_mesh)
         DO i_cell = 1, SIZE(cells, 2)
            IF (ANY(cells(:, i_cell) /= 0)) CYCLE
            free_carrier_W_tau(:) = ri_metric_head_zero(bs_env%ri_metric)**2/bs_env%ri_rs%cell%deth* &
                                    REAL(gamma_correction%head_cell_tau(i_cell, :) - &
                                         correction_no_drude%head_cell_tau(i_cell, :), dp)
         END DO
      END ASSOCIATE

   END SUBROUTINE free_carrier_part_of_gamma_correction

! **************************************************************************************************
!> \brief Slab: integral of the G = 0 term of the Γ-point model of W (gaussian_damped_head_and_wing)
!>        times exp(-iq·R') over the plane, for the cells R of the mesh of G in Σ
!>        (kpoints_sigma_mesh), see gamma_corr_cell_integrals. The model at the quadrature nodes
!>        does not depend on the cell, so the sum over the nodes is a matrix product, for a batch
!>        of nodes at a time.
!> \param bs_env ...
!> \param q_first first point of the q mesh, whose Bloch phase the cells carry
!> \param response_tensor A(ω)
!> \param free_carrier_screening κ(ω)
!> \param alpha Gaussian exponent α
!> \param head_scale factor of the head
!> \param head_integral integral of the head, indexed (cell, ω)
!> \param wing_integral integral of the wing vector, indexed (direction, ω, cell)
! **************************************************************************************************
   SUBROUTINE slab_zone_integral_of_model(bs_env, q_first, response_tensor, &
                                          free_carrier_screening, alpha, &
                                          head_scale, head_integral, wing_integral)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: q_first(3), response_tensor(:, :, :), &
                                                            free_carrier_screening(:), alpha, &
                                                            head_scale
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: head_integral(:, :), &
                                                            wing_integral(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'slab_zone_integral_of_model'
      INTEGER, PARAMETER                                 :: nodes_per_batch = 2048

      COMPLEX(KIND=dp)                                   :: bloch_phase
      COMPLEX(KIND=dp), ALLOCATABLE                      :: integral(:, :, :), &
                                                            model_at_node(:, :, :), &
                                                            phase_of_cell(:, :)
      INTEGER                                            :: first_node, handle, i_cell, i_frequency, &
                                                            i_image, i_local, i_node, n_batch, &
                                                            n_cells, n_frequency, n_local
      INTEGER, ALLOCATABLE                               :: cells(:, :)
      REAL(KIND=dp)                                      :: cell_image_weight, head, r(3), wing(3)
      REAL(KIND=dp), ALLOCATABLE                         :: cell_images(:, :), nodes(:, :), &
                                                            weights(:)

      CALL timeset(routineN, handle)

      ALLOCATE (cells, SOURCE=cells_of_k_mesh(bs_env%kpoints_sigma_mesh%nkp_grid))
      n_cells = SIZE(cells, 2)
      n_frequency = SIZE(free_carrier_screening)
      n_local = (n_cells - bs_env%para_env%mepos + bs_env%para_env%num_pe - &
                 1)/bs_env%para_env%num_pe
      CALL slab_plane_quadrature(bs_env, cells, alpha, nodes, weights)
      ! head (index 1) and wing (2:4) times the weight of the node
      ALLOCATE (integral(4, n_frequency, n_local), SOURCE=z_zero)
      ALLOCATE (model_at_node(4, n_frequency, nodes_per_batch), &
                phase_of_cell(nodes_per_batch, n_local))
      DO first_node = 1, SIZE(weights), nodes_per_batch
         n_batch = MIN(nodes_per_batch, SIZE(weights) - first_node + 1)
         !$OMP PARALLEL DEFAULT(NONE) &
         !$OMP SHARED(alpha, bs_env, cells, first_node, free_carrier_screening, head_scale, model_at_node) &
         !$OMP SHARED(n_batch, n_frequency, n_local, nodes, phase_of_cell, q_first, response_tensor, weights) &
         !$OMP PRIVATE(bloch_phase, cell_image_weight, cell_images, head, i_cell, i_frequency, i_image, i_local) &
         !$OMP PRIVATE(i_node, r, wing)
         !$OMP DO
         DO i_node = 1, n_batch
            DO i_frequency = 1, n_frequency
               CALL gaussian_damped_head_and_wing(nodes(:, first_node + i_node - 1), .TRUE., .FALSE., &
                                                  response_tensor(:, :, i_frequency), &
                                                  free_carrier_screening(i_frequency), alpha, &
                                                  alpha, head, wing)
               model_at_node(1, i_frequency, i_node) = weights(first_node + i_node - 1)* &
                                                       head_scale*head
               model_at_node(2:4, i_frequency, i_node) = weights(first_node + i_node - 1)*wing
            END DO
         END DO
         !$OMP END DO
         !$OMP DO
         DO i_local = 1, n_local
            i_cell = bs_env%para_env%mepos + 1 + (i_local - 1)*bs_env%para_env%num_pe
            CALL supercell_images_of_cell(bs_env, bs_env%kpoints_sigma_mesh%nkp_grid, &
                                          cells(:, i_cell), &
                                          cell_images, cell_image_weight)
            phase_of_cell(:, i_local) = z_zero
            DO i_image = 1, SIZE(cell_images, 2)
               r(:) = cell_images(:, i_image)
               bloch_phase = cell_image_weight* &
                             EXP(gaussi*DOT_PRODUCT(q_first, r - &
                                                    MATMUL(bs_env%hmat, REAL(cells(:, i_cell), dp))))
               DO i_node = 1, n_batch
                  phase_of_cell(i_node, i_local) = phase_of_cell(i_node, i_local) + bloch_phase* &
                                                   EXP(-gaussi*DOT_PRODUCT(r, &
                                                                           nodes(:, first_node + i_node - 1)))
               END DO
            END DO
            DEALLOCATE (cell_images)
         END DO
         !$OMP END DO
         !$OMP END PARALLEL
         IF (n_local > 0) CALL zgemm('N', 'N', 4*n_frequency, n_local, n_batch, z_one, &
                                     model_at_node, 4*n_frequency, &
                                     phase_of_cell, nodes_per_batch, z_one, integral, 4*n_frequency)
      END DO

      ALLOCATE (head_integral(n_cells, n_frequency), SOURCE=z_zero)
      ALLOCATE (wing_integral(3, n_frequency, n_cells), SOURCE=z_zero)
      DO i_local = 1, n_local
         i_cell = bs_env%para_env%mepos + 1 + (i_local - 1)*bs_env%para_env%num_pe
         head_integral(i_cell, :) = integral(1, :, i_local)
         wing_integral(:, :, i_cell) = integral(2:4, :, i_local)
      END DO
      CALL bs_env%para_env%sum(head_integral)
      CALL bs_env%para_env%sum(wing_integral)
      DEALLOCATE (cells, integral, model_at_node, nodes, phase_of_cell, weights)

      CALL timestop(handle)

   END SUBROUTINE slab_zone_integral_of_model

! **************************************************************************************************
!> \brief Cartesian lattice vectors at which the zone integral of the Γ correction is taken for a
!> cell R of the Born-von Karman supercell of the k mesh. The mesh sum and G(R) are periodic in the
!> supercell, the zone integral is not. The cell is represented by its shortest images
!> R + N L, which lie in the Wigner-Seitz supercell; cells on its boundary (always on even meshes)
!> share their weight equally among all shortest images, so the correction keeps the point
!> symmetry of the crystal and does not depend on the choice of the cell vectors.
!> \param bs_env ...
!> \param nkp_grid size of the k mesh
!> \param cell integer lattice vector R of the cell
!> \param cell_images Cartesian R + N L of the images
!> \param cell_image_weight share of each image in the cell
! **************************************************************************************************
   SUBROUTINE supercell_images_of_cell(bs_env, nkp_grid, cell, cell_images, cell_image_weight)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: nkp_grid(3), cell(3)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: cell_images(:, :)
      REAL(KIND=dp), INTENT(OUT)                         :: cell_image_weight

      INTEGER                                            :: i_dim
      INTEGER, ALLOCATABLE                               :: image_cells(:, :)
      LOGICAL, ALLOCATABLE                               :: is_shortest(:)
      REAL(KIND=dp)                                      :: inscribed_radius, r(3)
      REAL(KIND=dp), ALLOCATABLE                         :: image_vectors(:, :)

      r(:) = MATMUL(bs_env%hmat, REAL(cell, dp))
      CALL supercell_lattice_vectors(nkp_grid, bs_env%hmat, bs_env%periodic, NORM2(r), &
                                     image_cells, &
                                     image_vectors, inscribed_radius)
      ALLOCATE (is_shortest(SIZE(image_vectors, 2)))
      CALL find_shortest_images(-r, image_vectors, is_shortest)
      ALLOCATE (cell_images(3, COUNT(is_shortest)))
      DO i_dim = 1, 3
         cell_images(i_dim, :) = r(i_dim) + PACK(image_vectors(i_dim, :), is_shortest)
      END DO
      cell_image_weight = 1.0_dp/REAL(COUNT(is_shortest), dp)
      DEALLOCATE (image_cells, image_vectors, is_shortest)
   END SUBROUTINE supercell_images_of_cell

! **************************************************************************************************
!> \brief Transform cached response and solve (I+F^H Z^H B Z F) X = F^H Z^H E.
!> Z_lP and F are existing metric maps. All three right sides use the same
!> row-distributed frequency matrix. Head and wings use the same time transform.
!> \param bs_env ...
!> \param chi_tau Owned grid rows of B(τ).
!> \param wing_tau Owned grid rows of E(τ).
!> \param head_tau P(τ).
!> \param metric_rows Owned grid rows of T = Z F.
!> \param first_row First owned grid row.
!> \param j_w Frequency index.
!> \param E ...
!> \param P ...
!> \param X ...
! **************************************************************************************************
   SUBROUTINE gamma_ao_time_response(bs_env, chi_tau, wing_tau, head_tau, metric_rows, first_row, &
                                     j_w, E, P, X)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      COMPLEX(KIND=dp), INTENT(IN)                       :: chi_tau(:, :, :), wing_tau(:, :, :), &
                                                            head_tau(:, :, :), metric_rows(:, :)
      INTEGER, INTENT(IN)                                :: first_row, j_w
      COMPLEX(KIND=dp), INTENT(OUT)                      :: E(:, :), P(:, :), X(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gamma_ao_time_response'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: chi_frequency(:, :), wing_frequency(:, :)
      INTEGER                                            :: handle, nr, t

      CALL timeset(routineN, handle)

      ! Apply the existing cosine coefficients to the local cache, without rebuilding the Green's
      ! functions.
      nr = SIZE(chi_tau, 1)
      ALLOCATE (chi_frequency(nr, SIZE(chi_tau, 2)), wing_frequency(nr, 3), SOURCE=z_zero)
      P = z_zero
      DO t = 1, bs_env%num_time_freq_points
         chi_frequency(:, :) = chi_frequency + &
                               bs_env%time_frequency_grid%cosine_time_to_frequency(j_w, t)*chi_tau(:, :, t)
         wing_frequency(:, :) = wing_frequency + &
                                bs_env%time_frequency_grid%cosine_time_to_frequency(j_w, t)*wing_tau(:, :, t)
         P = P + bs_env%time_frequency_grid%cosine_time_to_frequency(j_w, t)*head_tau(:, :, t)
      END DO
      ! Project the wing as E_Qc = sum_l conjg(T_lQ) E_lc over disjoint rows.
      E = z_zero
      IF (nr > 0) CALL zgemm('C', 'N', SIZE(metric_rows, 2), 3, nr, z_one, metric_rows, nr, &
                             wing_frequency, nr, z_zero, E, SIZE(E, 1))
      CALL bs_env%para_env%sum(E)
      CALL solve_gamma_corr_body(bs_env, metric_rows, chi_frequency, first_row, E, X)

      CALL timestop(handle)

   END SUBROUTINE gamma_ao_time_response

! **************************************************************************************************
!> \brief Warn if sampled transform errors over the physical transition interval exceed the tolerance.
!>        The interval spans the smallest gap and the largest transition energy of all k points.
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE validate_time_transform(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      INTEGER, PARAMETER                                 :: n_sampled_gaps = 32
      REAL(KIND=dp), PARAMETER :: eps_gamma_time_transform = 1.0E-5_dp

      CHARACTER(LEN=256)                                 :: error_message
      INTEGER                                            :: i, no, nv, spin, t, w
      REAL(KIND=dp)                                      :: approximate, delta, exact, hi, lo, &
                                                            omega, worst
      TYPE(gwkp_type), POINTER                           :: gwkp_env

      gwkp_env => bs_env%gwkp_env

      lo = HUGE(1.0_dp)
      hi = 0.0_dp
      DO spin = 1, bs_env%n_spin
         no = bs_env%n_occ(spin)
         nv = bs_env%n_mo_retained - no
         CPASSERT(nv >= 0)
         IF (no == 0 .OR. nv == 0) CYCLE
         lo = MIN(lo, MINVAL(gwkp_env%eigenvalues_G(no + 1, :, spin) - &
                             gwkp_env%eigenvalues_G(no, :, spin)))
         hi = MAX(hi, MAXVAL(gwkp_env%eigenvalues_G(no + nv, :, spin) - &
                             gwkp_env%eigenvalues_G(bs_env%n_frozen_core_bands + 1, &
                                                    :, spin)))
      END DO
      IF (hi == 0.0_dp) RETURN
      IF (lo <= 0.0_dp) THEN
         CPABORT('Gamma response requires a positive transition gap')
      END IF
      worst = 0.0_dp
      DO i = 1, n_sampled_gaps
         delta = lo*(hi/lo)**(REAL(i - 1, dp)/REAL(n_sampled_gaps - 1, dp))
         DO w = 1, bs_env%num_time_freq_points
            omega = bs_env%time_frequency_grid%frequency(w)
            exact = 2.0_dp*delta/(delta*delta + omega*omega)
            approximate = 0.0_dp
            DO t = 1, bs_env%num_time_freq_points
               approximate = approximate + bs_env%time_frequency_grid%cosine_time_to_frequency(w, t)* &
                             EXP(-delta*bs_env%time_frequency_grid%imaginary_time(t))
            END DO
            worst = MAX(worst, ABS(approximate - exact)/exact)
         END DO
      END DO
      IF (worst > eps_gamma_time_transform) THEN
         WRITE (error_message, '(A,ES12.4,A,ES12.4,A)') &
            'Gamma time transform relative error ', worst, &
            ' exceeds tolerance ', eps_gamma_time_transform, &
            '. Increase NUM_TIME_FREQ_POINTS and check convergence.'
         CPWARN(TRIM(error_message))
      END IF
   END SUBROUTINE validate_time_transform

! **************************************************************************************************
!> \brief Cache Γ-point correction response in imaginary time, distributed by RI-RS grid rows.
!>
!> Let ψ_li=sum_μ ϕ_μ(r_l) C_μ,i(k), and let m be the midpoint
!> between the highest occupied and lowest virtual eigenvalue at each k/spin.
!> Gocc_ll'(τ)=sum_i ψ_li conjg(ψ_l'i) exp[(ε_i-m)τ].
!> Gvir_ll'(τ)=sum_a ψ_la conjg(ψ_l'a) exp[-(ε_a-m)τ].
!> These are the projected Green's functions in the AO basis, evaluated associatively.
!> With f_k=spin_degeneracy*w_k and d_ia,c=-i dipole_ia,c/sqrt(volume):
!> B_ll'(τ)=sum_k f_k conjg(Gocc_ll') Gvir_ll'.
!> E_lc(τ)=sum_kia f_k conjg(ψ_li) ψ_la d_ia,c exp[-Δ_ia τ].
!> P_cd(τ)=sum_kia f_k conjg(d_ia,c) d_ia,d exp[-Δ_ia τ].
!> Each k-owner broadcasts within its group. Groups compute partial sums of B and E,
!> then reduce them across groups and distribute disjoint rows. The small P is replicated.
!> The cache is created once and reused for all frequencies. The existing
!> minimax cosine transform approximates 2Δ/(Δ²+ω²);
!> its relative kernel error is checked independently of the iterative solve.
!> \param bs_env ...
!> \param psi ...
!> \param dipole ...
!> \param volume ...
!> \param last_occupied last band of G(-iτ) per spin
!> \param first_empty first band of G(+iτ) per spin
!> \param first_row First owned grid row.
!> \param response_tau Owned grid rows of B(τ) followed by the three columns of E(τ).
!> \param head_tau P(τ).
! **************************************************************************************************
   SUBROUTINE accumulate_time_state(bs_env, psi, dipole, volume, last_occupied, first_empty, &
                                    first_row, response_tau, head_tau)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      COMPLEX(KIND=dp), INTENT(IN)                       :: psi(:, :, :, :), dipole(:, :, :, :, :)
      REAL(KIND=dp), INTENT(IN)                          :: volume
      INTEGER, INTENT(IN)                                :: last_occupied(:), first_empty(:)
      INTEGER, INTENT(OUT)                               :: first_row
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT), TARGET :: response_tau(:, :, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: head_tau(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'accumulate_time_state'

      CLASS(mp_comm_type), POINTER                       :: k_comm
      COMPLEX(KIND=dp), ALLOCATABLE                      :: gamma_corr(:, :, :), orbitals(:, :)
      COMPLEX(KIND=dp), ALLOCATABLE, TARGET              :: partial(:, :, :)
      INTEGER :: c, first_group_row, group, group_size, handle, k, local_k, n_grid, n_groups, n_k, &
         n_rank, n_rows, n_time, no, nv, owner, rank, row_rank, spin
      INTEGER, ALLOCATABLE                               :: rank_slot(:)
      TYPE(mp_comm_type)                                 :: column_env
      TYPE(mp_comm_type), TARGET                         :: group_env

      CALL timeset(routineN, handle)

      CPASSERT(volume > 0.0_dp)
      n_grid = bs_env%ri_rs%n_grid_points
      n_time = bs_env%num_time_freq_points
      n_k = bs_env%kpoints_G%nkp
      n_rank = bs_env%para_env%num_pe
      rank = bs_env%para_env%mepos
      ALLOCATE (rank_slot(0:n_rank - 1))
      n_groups = 1
      IF (n_rank > 1 .AND. n_k > 1) THEN
         BLOCK
            INTEGER :: g, i, largest_group, leader, n_mo, n_occ, node_ranks, rows, smallest_group
            INTEGER, ALLOCATABLE :: k_prefix(:), node_leaders(:), order(:)
            INTEGER(KIND=int_8), ALLOCATABLE :: node_keys(:)
            REAL(KIND=dp) :: available_GB, best_cost, broadcast_bytes, bytes_per_row, calc_workspace, cost, &
                           dipole_elements(bs_env%n_spin), final_bytes, group_bytes, imbalance, reduction_bytes, reduction_workspace
            TYPE(mp_comm_type) :: node_env

            ! Order ranks by shared-memory node, preserving rank order within each node.
            CALL node_env%from_split_type(bs_env%para_env, mp_comm_split_type_shared, key=rank)
            leader = rank
            CALL node_env%min(leader)
            node_ranks = node_env%num_pe
            CALL node_env%free()
            CALL bs_env%para_env%max(node_ranks)
            ! On multiple nodes, concurrent column reductions share the network link of a node.
            IF (node_ranks == n_rank) node_ranks = 1
            ALLOCATE (node_leaders(n_rank), node_keys(n_rank), order(n_rank), k_prefix(0:n_rank))
            CALL bs_env%para_env%allgather(leader, node_leaders)
            node_keys(:) = INT(node_leaders, int_8)*INT(n_rank, int_8) + [(INT(i, int_8), i=0, n_rank - 1)]
            CALL sort(node_keys, n_rank, order)
            k_prefix(0) = 0
            DO i = 1, n_rank
               owner = order(i) - 1
               rank_slot(owner) = i - 1
               k_prefix(i) = k_prefix(i - 1) + n_k/n_rank + MERGE(1, 0, owner < MODULO(n_k, n_rank))
            END DO

            CALL mp_mem_avail_per_rank_GB(bs_env%para_env, available_GB)
            n_mo = bs_env%n_mo_retained
            n_occ = MAXVAL(last_occupied(:bs_env%n_spin))
            dipole_elements(:) = 3.0_dp*REAL(last_occupied(:bs_env%n_spin), dp)* &
                                 REAL(n_mo - first_empty(:bs_env%n_spin) + 1, dp)
            broadcast_bytes = complex_bytes*(REAL(n_grid, dp)*REAL(n_mo, dp)*REAL(bs_env%n_spin, dp) + SUM(dipole_elements))
            bytes_per_row = complex_bytes*REAL(n_grid + 3, dp)*REAL(n_time, dp)
            final_bytes = bytes_per_row*REAL(1 + (n_grid - 1)/n_rank, dp)
            best_cost = broadcast_bytes*REAL(n_k, dp)
            DO g = 2, MIN(n_rank, n_k)
               IF (MODULO(n_rank, g) /= 0) CYCLE
               group_size = n_rank/g
               smallest_group = MINVAL(k_prefix(group_size:n_rank:group_size) - k_prefix(0:n_rank - group_size:group_size))
               IF (smallest_group == 0) CYCLE
               largest_group = MAXVAL(k_prefix(group_size:n_rank:group_size) - k_prefix(0:n_rank - group_size:group_size))
               rows = 1 + (n_grid - 1)/group_size
               IF (rows > gamma_reduce_elements) CYCLE
               group_bytes = bytes_per_row*REAL(rows, dp)
               calc_workspace = complex_bytes*(REAL(rows, dp)*(2.0_dp*REAL(n_grid, dp) + REAL(n_mo + n_occ, dp)) + &
                                               REAL(n_grid, dp)*REAL(n_mo, dp) + MAXVAL(dipole_elements))
               reduction_workspace = final_bytes + MIN(group_bytes, complex_bytes*REAL(gamma_reduce_elements, dp))
               ! Use the same half-of-available-memory budget as other GW stages for extra grouping.
               IF (group_bytes + MAX(calc_workspace, reduction_workspace) > 0.5E9_dp*available_GB) CYCLE
               reduction_bytes = final_bytes*REAL(g - 1, dp)*REAL(node_ranks, dp)
               imbalance = MAX(1.0_dp, REAL(rows, dp)*REAL(largest_group, dp)*REAL(n_rank, dp)/ &
                               (REAL(n_grid, dp)*REAL(n_k, dp)))
               cost = imbalance*(MERGE(broadcast_bytes*REAL(largest_group, dp), 0.0_dp, group_size > 1) + reduction_bytes)
               IF (cost >= best_cost) CYCLE
               n_groups = g
               best_cost = cost
            END DO
         END BLOCK
      END IF

      ! A single group uses the original communicator and its rank order.
      IF (n_groups == 1) rank_slot(:) = [(owner, owner=0, n_rank - 1)]
      group_size = n_rank/n_groups
      group = rank_slot(rank)/group_size
      row_rank = MODULO(rank_slot(rank), group_size)
      k_comm => bs_env%para_env
      IF (n_groups > 1 .AND. group_size > 1) THEN
         CALL group_env%from_split(bs_env%para_env, group, key=row_rank)
         k_comm => group_env
      END IF
      IF (bs_env%unit_nr > 0) THEN
         WRITE (bs_env%unit_nr, '(T2,A,I0,A,I0,A)') 'GW Gamma response: ', n_groups, &
            ' k group(s) of ', group_size, ' MPI rank(s)'
      END IF
      CALL rows_of_rank(n_grid, row_rank, group_size, first_group_row, n_rows=n_rows)
      ALLOCATE (partial(n_rows, n_grid + 3, n_time), head_tau(3, 3, n_time), SOURCE=z_zero)
      ! at the electronic temperature, the transform error is reported by
      ! build_finite_temperature_minimax_grid
      IF (bs_env%temperature == 0.0_dp) CALL validate_time_transform(bs_env)
      DO spin = 1, bs_env%n_spin
         no = last_occupied(spin)
         nv = bs_env%n_mo_retained - first_empty(spin) + 1
         CPASSERT(nv >= 0)
         IF (no == 0 .OR. nv == 0) CYCLE
         ALLOCATE (orbitals(n_grid, bs_env%n_mo_retained), gamma_corr(no, nv, 3))
         DO k = 1, n_k
            owner = MODULO(k - 1, n_rank)
            IF (rank_slot(owner)/group_size /= group) CYCLE
            IF (rank == owner) THEN
               local_k = (k - 1)/n_rank + 1
               CPASSERT(local_k <= SIZE(psi, 3))
               orbitals(:, :) = psi(:, 1:bs_env%n_mo_retained, local_k, spin)
               DO c = 1, 3
                  gamma_corr(:, :, c) = -gaussi*dipole(spin, local_k, c, 1:no, 1:nv)/SQRT(volume)
               END DO
            END IF
            IF (group_size > 1) THEN
               CALL k_comm%bcast(orbitals, MODULO(rank_slot(owner), group_size))
               CALL k_comm%bcast(gamma_corr, MODULO(rank_slot(owner), group_size))
            END IF
            CALL accumulate_k_time_rows(bs_env, orbitals, gamma_corr, k, spin, no, &
                                        first_empty(spin), owner, first_group_row, partial, &
                                        head_tau)
         END DO
         DEALLOCATE (orbitals, gamma_corr)
      END DO
      NULLIFY (k_comm)
      IF (n_groups > 1 .AND. group_size > 1) CALL group_env%free()
      CALL bs_env%para_env%sum(head_tau)

      IF (n_groups == 1) THEN
         first_row = first_group_row
         CALL MOVE_ALLOC(partial, response_tau)
      ELSE
         BLOCK
            CHARACTER(LEN=*), PARAMETER :: reduce_name = 'reduce_gamma_time_rows'
            COMPLEX(KIND=dp), ALLOCATABLE, TARGET :: send_buffer(:)
            COMPLEX(KIND=dp), CONTIGUOUS, POINTER :: local_matrix(:, :), packed(:, :), recv(:), source(:, :)
            INTEGER :: batch_cols, g, n_rows_local, offset, reduce_handle, rows
            INTEGER :: counts(0:n_groups - 1), starts(0:n_groups - 1), widths(0:n_groups - 1)
            INTEGER(KIND=int_8) :: first_col, i_col, last_col, n_cols

            CALL timeset(reduce_name, reduce_handle)
            CALL column_env%from_split(bs_env%para_env, row_rank, key=group)
            ! Subdivide each group's row block among the ranks of this column communicator.
            DO g = 0, n_groups - 1
               CALL rows_of_rank(n_grid, row_rank*n_groups + g, n_rank, starts(g), &
                                 n_rows=widths(g))
            END DO
            first_row = starts(group)
            n_rows_local = widths(group)
            ALLOCATE (response_tau(n_rows_local, n_grid + 3, n_time))
            IF (n_rows > 0 .AND. n_time > 0) THEN
               n_cols = INT(n_grid + 3, int_8)*INT(n_time, int_8)
               batch_cols = INT(MIN(n_cols, INT(gamma_reduce_elements/n_rows, int_8)))
               ALLOCATE (send_buffer(n_rows*batch_cols))
               source(1:n_rows, 1:n_cols) => partial
               local_matrix(1:n_rows_local, 1:n_cols) => response_tau
               starts(:) = starts - first_group_row + 1
               DO first_col = 1_int_8, n_cols, INT(batch_cols, int_8)
                  last_col = MIN(n_cols, first_col + INT(batch_cols - 1, int_8))
                  counts(:) = widths*INT(last_col - first_col + 1_int_8)
                  offset = 0
                  DO g = 0, n_groups - 1
                     rows = widths(g)
                     DO i_col = first_col, last_col
                        send_buffer(offset + 1:offset + rows) = source(starts(g):starts(g) + rows - 1, i_col)
                        offset = offset + rows
                     END DO
                  END DO
                  packed(1:offset, 1:1) => send_buffer(:offset)
                  recv(1:counts(group)) => local_matrix(:, first_col:last_col)
                  CALL column_env%sum_scatter(packed, recv, counts)
               END DO
            END IF
            CALL column_env%free()
            CALL timestop(reduce_handle)
         END BLOCK
      END IF

      CALL timestop(handle)

   END SUBROUTINE accumulate_time_state

! **************************************************************************************************
!> \brief Weight only owned orbital rows in the products of the Green's function and of the Γ-point
!> correction; accumulate the tiny head once.
!> Gocc_ll'=sum_i [ψ_li exp(-2h_i)] conjg(ψ_l'i) over the bands i of G(-iτ), and analogously for
!> Gvir, exp(-2h_i) = f_i exp(τ(ε_i-μ)) and (1-f_a) exp(-τ(ε_a-μ)) (greens_function_half_exponent).
!> The wing uses both fully weighted orbital values: conjg(ψ_li) ψ_la d_ia exp(-2h_i-2h_a).
!> In 3D at T > 0 the bands of the Fermi window carry the band weights mixed with their average
!> over the cell of k (cell_averaged_band_weights), as in χ(iτ), and a wing pair of two window bands
!> the mixed product of its weights (cell_averaged_pair_weights). Pairs with a window band are left
!> out of the head, they are summed analytically in add_k_point_to_window_head.
!> Global orbitals remain unweighted, avoiding a replicated time-weighted orbital array.
!> \param bs_env ...
!> \param orbitals all bands at the RI-RS grid points
!> \param gamma_corr Transition moments entering the Γ-point correction.
!> \param k ...
!> \param spin ...
!> \param no last band of G(-iτ)
!> \param first_empty first band of G(+iτ)
!> \param owner ...
!> \param first_row ...
!> \param response_tau Group-local rows of the body and wing contributions.
!> \param head_tau ...
! **************************************************************************************************
   SUBROUTINE accumulate_k_time_rows(bs_env, orbitals, gamma_corr, k, spin, no, first_empty, &
                                     owner, first_row, response_tau, head_tau)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      COMPLEX(KIND=dp), INTENT(IN)                       :: orbitals(:, :), gamma_corr(:, :, :)
      INTEGER, INTENT(IN)                                :: k, spin, no, first_empty, owner, &
                                                            first_row
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: response_tau(:, :, :), head_tau(:, :, :)

      COMPLEX(KIND=dp), ALLOCATABLE                      :: block(:, :), go(:, :), gv(:, :), &
                                                            scaled(:, :)
      INTEGER                                            :: a, c, d, first, i, last, ng, nr, nv, t
      LOGICAL, ALLOCATABLE                               :: in_window(:)
      REAL(KIND=dp)                                      :: head_weight, pair_weight_change, tau, &
                                                            weight
      REAL(KIND=dp), ALLOCATABLE                         :: occ_weight(:), vir_weight(:), xi(:)
      TYPE(gwkp_type), POINTER                           :: gwkp_env

      gwkp_env => bs_env%gwkp_env

      nv = bs_env%n_mo_retained - first_empty + 1
      ng = bs_env%ri_rs%n_grid_points
      nr = SIZE(response_tau, 1)
      first = first_row
      last = first + nr - 1
      weight = bs_env%spin_degeneracy*bs_env%kpoints_G%wkp(k)
      ALLOCATE (xi(bs_env%n_mo_retained), occ_weight(no), vir_weight(nv), scaled(nr, no + nv))
      xi(:) = gwkp_env%eigenvalues_G(1:bs_env%n_mo_retained, k, spin) - bs_env%e_fermi(spin)
      ALLOCATE (go(nr, ng), gv(nr, ng), block(nr, no))
      ! bands of the Fermi window of the adaptive k mesh
      ALLOCATE (in_window(bs_env%n_mo_retained), SOURCE=.FALSE.)
      IF (ALLOCATED(gwkp_env%cell_averaged_band_weights)) THEN
         ASSOCIATE (averaged => gwkp_env%cell_averaged_band_weights)
            in_window(LBOUND(averaged, 1):UBOUND(averaged, 1)) = .TRUE.
         END ASSOCIATE
      END IF
      DO t = 1, bs_env%num_time_freq_points
         tau = bs_env%time_frequency_grid%imaginary_time(t)
         occ_weight(:) = EXP(-2.0_dp*greens_function_half_exponent(bs_env, xi(1:no), tau))
         ! the frozen core bands of all-electron GW are left out of the response, as in χ(iτ)
         occ_weight(1:bs_env%n_frozen_core_bands) = 0.0_dp
         vir_weight(:) = EXP(-2.0_dp*greens_function_half_exponent(bs_env, -xi(first_empty:), tau))
         IF (bs_env%para_env%mepos == owner) THEN
            DO a = 1, nv
               IF (in_window(first_empty + a - 1)) CYCLE
               DO i = 1, no
                  IF (in_window(i)) CYCLE
                  head_weight = weight*occ_weight(i)*vir_weight(a)
                  DO d = 1, 3
                     DO c = 1, 3
                        head_tau(c, d, t) = head_tau(c, d, t) + &
                                            head_weight*CONJG(gamma_corr(i, a, c))*gamma_corr(i, a, d)
                     END DO
                  END DO
               END DO
            END DO
         END IF
         DO i = 1, no
            IF (in_window(i)) occ_weight(i) = gwkp_env%cell_averaged_band_weights(i, k, t, 1, spin)
         END DO
         DO a = 1, nv
            IF (in_window(first_empty + a - 1)) THEN
               vir_weight(a) = gwkp_env%cell_averaged_band_weights(first_empty + a - 1, k, t, 2, spin)
            END IF
         END DO
         DO i = 1, no
            scaled(:, i) = orbitals(first:last, i)*occ_weight(i)
         END DO
         DO a = 1, nv
            scaled(:, no + a) = orbitals(first:last, first_empty + a - 1)*vir_weight(a)
         END DO
         IF (nr > 0) THEN
            CALL zgemm('N', 'C', nr, ng, no, z_one, scaled, nr, &
                       orbitals, ng, z_zero, go, nr)
            CALL zgemm('N', 'C', nr, ng, nv, z_one, scaled(1, no + 1), nr, &
                       orbitals(:, first_empty:), ng, z_zero, gv, nr)
            response_tau(:, :ng, t) = response_tau(:, :ng, t) + weight*CONJG(go)*gv
            DO c = 1, 3
               CALL zgemm('N', 'T', nr, no, nv, z_one, scaled(1, no + 1), nr, &
                          gamma_corr(:, :, c), no, z_zero, block, nr)
               response_tau(:, ng + c, t) = response_tau(:, ng + c, t) + &
                                            weight*SUM(CONJG(scaled(:, 1:no))*block, DIM=2)
            END DO
            ! a pair of two window bands gets the mixed product of its weights
            DO a = 1, nv
               IF (.NOT. in_window(first_empty + a - 1)) CYCLE
               DO i = 1, no
                  IF (.NOT. in_window(i)) CYCLE
                  pair_weight_change = weight*(gwkp_env%cell_averaged_pair_weights(i, first_empty + a - 1, k, t, spin) - &
                                               occ_weight(i)*vir_weight(a))
                  DO c = 1, 3
                     response_tau(:, ng + c, t) = response_tau(:, ng + c, t) + pair_weight_change*gamma_corr(i, a, c)* &
                                                  CONJG(orbitals(first:last, i))*orbitals(first:last, first_empty + a - 1)
                  END DO
               END DO
            END DO
         END IF
      END DO
      DEALLOCATE (occ_weight, vir_weight, scaled, go, gv, block, xi, in_window)
   END SUBROUTINE accumulate_k_time_rows

! **************************************************************************************************
!> \brief Form T_lQ = sum_P Z_lP F_PQ once on the owned grid rows.
!> The same T is reused for all frequencies; no replicated grid-by-RI map is formed.
!> \param Z ...
!> \param F ...
!> \param first_row First owned grid row.
!> \param nr Number of owned grid rows.
!> \param metric_rows ...
! **************************************************************************************************
   SUBROUTINE metric_grid_rows(Z, F, first_row, nr, metric_rows)
      COMPLEX(KIND=dp), INTENT(IN)                       :: Z(:, :), F(:, :)
      INTEGER, INTENT(IN)                                :: first_row, nr
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: metric_rows(:, :)

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'metric_grid_rows'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: Z_rows(:, :)
      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      ALLOCATE (metric_rows(nr, SIZE(F, 2)))
      IF (nr > 0) THEN
         ALLOCATE (Z_rows, SOURCE=Z(first_row:first_row + nr - 1, :))
         CALL zgemm('N', 'N', nr, SIZE(F, 2), SIZE(F, 1), z_one, &
                    Z_rows, nr, F, SIZE(F, 1), z_zero, metric_rows, nr)
         DEALLOCATE (Z_rows)
      END IF

      CALL timestop(handle)

   END SUBROUTINE metric_grid_rows

! **************************************************************************************************
!> \brief Apply T^H χ T with distributed rows and reductions of three-column vectors.
!> The grid vector is assembled from disjoint row contributions, never from replicated T.
!> \param bs_env ...
!> \param T_rows ...
!> \param chi ...
!> \param first_row ...
!> \param x ...
!> \param y ...
!> \param aux_y ...
!> \param grid_x ...
!> \param grid_y ...
! **************************************************************************************************
   SUBROUTINE apply_gamma_corr_body(bs_env, T_rows, chi, first_row, x, y, aux_y, grid_x, grid_y)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      COMPLEX(KIND=dp), INTENT(IN)                       :: T_rows(:, :), chi(:, :)
      INTEGER, INTENT(IN)                                :: first_row
      COMPLEX(KIND=dp), INTENT(IN)                       :: x(:, :)
      COMPLEX(KIND=dp), INTENT(OUT)                      :: y(:, :)
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: aux_y(:, :), grid_x(:, :), grid_y(:, :)

      INTEGER                                            :: i_last, nc, nr

      nr = SIZE(chi, 1)
      nc = SIZE(x, 2)
      i_last = first_row + nr - 1
      grid_x = z_zero
      IF (nr > 0) THEN
         CALL zgemm('N', 'N', nr, nc, SIZE(T_rows, 2), z_one, T_rows, nr, &
                    x, SIZE(x, 1), z_zero, grid_y, nr)
         grid_x(first_row:i_last, :) = grid_y
      END IF
      CALL bs_env%para_env%sum(grid_x)
      aux_y = z_zero
      IF (nr > 0) THEN
         CALL zgemm('N', 'N', nr, nc, SIZE(chi, 2), z_one, chi, nr, &
                    grid_x, SIZE(grid_x, 1), z_zero, grid_y, nr)
         CALL zgemm('C', 'N', SIZE(T_rows, 2), nc, nr, z_one, T_rows, nr, &
                    grid_y, nr, z_zero, aux_y, SIZE(aux_y, 1))
      END IF
      CALL bs_env%para_env%sum(aux_y)
      y = aux_y
   END SUBROUTINE apply_gamma_corr_body

! **************************************************************************************************
!> \brief Independent conjugate gradients for three directions, sharing matrix actions and reductions.
!> Each column c retains its own α_c, β_c and convergence test; columns are not coupled.
!> \param bs_env ...
!> \param T_rows ...
!> \param chi ...
!> \param first_row ...
!> \param b ...
!> \param x ...
! **************************************************************************************************
   SUBROUTINE solve_gamma_corr_body(bs_env, T_rows, chi, first_row, b, x)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      COMPLEX(KIND=dp), INTENT(IN)                       :: T_rows(:, :), chi(:, :)
      INTEGER, INTENT(IN)                                :: first_row
      COMPLEX(KIND=dp), INTENT(IN)                       :: b(:, :)
      COMPLEX(KIND=dp), INTENT(OUT)                      :: x(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'solve_gamma_corr_body'
      REAL(KIND=dp), PARAMETER                           :: tolerance = 1.0E-12_dp

      COMPLEX(KIND=dp)                                   :: denominator
      COMPLEX(KIND=dp), ALLOCATABLE                      :: A_direction(:, :), aux_y(:, :), &
                                                            direction(:, :), grid_x(:, :), &
                                                            grid_y(:, :), r(:, :)
      INTEGER                                            :: handle, i_c, i_iter, nc
      REAL(KIND=dp)                                      :: alpha, rr(SIZE(b, 2)), &
                                                            rr_converged(SIZE(b, 2)), rr_new

      CALL timeset(routineN, handle)

      nc = SIZE(b, 2)
      x = z_zero
      DO i_c = 1, nc
         rr(i_c) = REAL(DOT_PRODUCT(b(:, i_c), b(:, i_c)), dp)
      END DO
      rr_converged = tolerance**2*rr
      ALLOCATE (grid_x(SIZE(chi, 2), nc), grid_y(SIZE(chi, 1), nc), aux_y(SIZE(T_rows, 2), nc))
      ALLOCATE (r, SOURCE=b)
      ALLOCATE (direction, SOURCE=b)
      ALLOCATE (A_direction(SIZE(b, 1), nc))
      DO i_iter = 1, 4*SIZE(b, 1)
         IF (ALL(rr <= rr_converged)) EXIT
         CALL apply_gamma_corr_body(bs_env, T_rows, chi, first_row, direction, A_direction, aux_y, grid_x, grid_y)
         A_direction(:, :) = A_direction + direction
         DO i_c = 1, nc
            IF (rr(i_c) <= rr_converged(i_c)) CYCLE
            denominator = DOT_PRODUCT(direction(:, i_c), A_direction(:, i_c))
            IF (REAL(denominator, dp) <= 0.0_dp) THEN
               CPABORT('Gamma body action is not positive')
            END IF
            alpha = rr(i_c)/REAL(denominator, dp)
            x(:, i_c) = x(:, i_c) + alpha*direction(:, i_c)
            r(:, i_c) = r(:, i_c) - alpha*A_direction(:, i_c)
            rr_new = REAL(DOT_PRODUCT(r(:, i_c), r(:, i_c)), dp)
            direction(:, i_c) = r(:, i_c) + (rr_new/rr(i_c))*direction(:, i_c)
            rr(i_c) = rr_new
         END DO
      END DO
      IF (ANY(rr > rr_converged)) THEN
         CALL cp_warn(__LOCATION__, "Gamma-point body CG not converged after "// &
                      TRIM(cp_to_string(4*SIZE(b, 1)))//" iterations")
      END IF

      CALL timestop(handle)

   END SUBROUTINE solve_gamma_corr_body

! **************************************************************************************************
!> \brief Contract M_pq=Σ_ABPQ U^A_Pp [Σ_R S_AB,PQ(R)] U^B_Qq using atom-local U (1).
!> P,Q enumerate reference functions on atoms A,B; p,q enumerate their optimized
!> functions. Each distributed S element contributes once. No atom pair, image,
!> or coefficient is screened. Sum the resulting optimized columns over MPI (2).
!> Only atom-local transformation rows and one atom-pair intermediate are stored;
!> the final optimized M remains replicated. This is exactly the real q=0 metric.
!> \param images ...
!> \param auto_ri ...
!> \param metric ...
! **************************************************************************************************
   SUBROUTINE gamma_metric_contract_atoms(images, auto_ri, metric)
      TYPE(cp_fm_type), INTENT(IN)                       :: images(:)
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      COMPLEX(KIND=dp), INTENT(OUT)                      :: metric(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gamma_metric_contract_atoms'

      INTEGER                                            :: handle
      TYPE(gamma_atom_projection_type), ALLOCATABLE      :: left(:), right(:)

      CALL timeset(routineN, handle)

      CALL prepare_gamma_atom_projections(images, auto_ri, left, right)
      CALL accumulate_gamma_atom_metric(images, left, right, metric)
      DEALLOCATE (left, right)

      CALL timestop(handle)

   END SUBROUTINE gamma_metric_contract_atoms

! **************************************************************************************************
!> \brief Extract the distributed reference rows of each atom-local U in equation (1).
!> \param images ...
!> \param auto_ri ...
!> \param left ...
!> \param right ...
! **************************************************************************************************
   SUBROUTINE prepare_gamma_atom_projections(images, auto_ri, left, right)
      TYPE(cp_fm_type), INTENT(IN)                       :: images(:)
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      TYPE(gamma_atom_projection_type), ALLOCATABLE, &
         INTENT(OUT)                                     :: left(:), right(:)

      INTEGER                                            :: nc, ngc, ngr, nr
      INTEGER, POINTER                                   :: cols(:), rows(:)
      LOGICAL                                            :: valid_layout

      CPASSERT(SIZE(images) > 0)
      CPASSERT(auto_ri%ready)
      CPASSERT(ALLOCATED(auto_ri%sizes_ref_RI))
      CPASSERT(ALLOCATED(auto_ri%sizes_opt_RI))
      CPASSERT(ALLOCATED(auto_ri%U_Pp_atom))
      CPASSERT(ALLOCATED(auto_ri%U_Pp_atom_offset))
      CPASSERT(SIZE(auto_ri%sizes_ref_RI) > 0)
      CPASSERT(SIZE(auto_ri%sizes_ref_RI) == SIZE(auto_ri%sizes_opt_RI))
      valid_layout = ALL(auto_ri%sizes_ref_RI > 0) .AND. ALL(auto_ri%sizes_opt_RI > 0) .AND. &
                     SIZE(auto_ri%U_Pp_atom_offset) == SIZE(auto_ri%sizes_ref_RI)
      CPASSERT(valid_layout)
      CALL cp_fm_get_info(images(1), nrow_local=nr, ncol_local=nc, &
                          nrow_global=ngr, ncol_global=ngc, row_indices=rows, col_indices=cols)
      CPASSERT(ngr == SUM(auto_ri%sizes_ref_RI) .AND. ngc == ngr)
      CALL extract_gamma_atom_rows(auto_ri, rows(1:nr), left)
      CALL extract_gamma_atom_rows(auto_ri, cols(1:nc), right)
   END SUBROUTINE prepare_gamma_atom_projections

! **************************************************************************************************
!> \brief Map local reference indices onto their atom blocks in equation (1).
!> \param auto_ri ...
!> \param indices ...
!> \param blocks ...
! **************************************************************************************************
   SUBROUTINE extract_gamma_atom_rows(auto_ri, indices, blocks)
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      INTEGER, INTENT(IN)                                :: indices(:)
      TYPE(gamma_atom_projection_type), ALLOCATABLE, &
         INTENT(OUT)                                     :: blocks(:)

      INTEGER                                            :: first_opt, first_ref, iatom, ilocal, &
                                                            ipos, irow, nopt, nref
      REAL(KIND=dp), ALLOCATABLE                         :: U_Pp(:, :)

      ALLOCATE (blocks(SIZE(auto_ri%sizes_ref_RI)))
      first_ref = 1
      first_opt = 1
      DO iatom = 1, SIZE(blocks)
         nref = auto_ri%sizes_ref_RI(iatom)
         nopt = auto_ri%sizes_opt_RI(iatom)
         CALL auto_ri_contraction_of_atom(auto_ri, iatom, U_Pp)
         ALLOCATE (blocks(iatom)%positions(COUNT(indices >= first_ref .AND. indices < first_ref + nref)))
         ALLOCATE (blocks(iatom)%values(SIZE(blocks(iatom)%positions), nopt))
         blocks(iatom)%first = first_opt
         ipos = 0
         DO ilocal = 1, SIZE(indices)
            irow = indices(ilocal) - first_ref + 1
            IF (irow < 1 .OR. irow > nref) CYCLE
            ipos = ipos + 1
            blocks(iatom)%positions(ipos) = ilocal
            blocks(iatom)%values(ipos, :) = U_Pp(irow, :)
         END DO
         first_ref = first_ref + nref
         first_opt = first_opt + nopt
      END DO
   END SUBROUTINE extract_gamma_atom_rows

! **************************************************************************************************
!> \brief Evaluate atom-pair products (1) locally and reduce optimized columns (2).
!> \param images ...
!> \param left ...
!> \param right ...
!> \param metric ...
! **************************************************************************************************
   SUBROUTINE accumulate_gamma_atom_metric(images, left, right, metric)
      TYPE(cp_fm_type), INTENT(IN)                       :: images(:)
      TYPE(gamma_atom_projection_type), INTENT(IN)       :: left(:), right(:)
      COMPLEX(KIND=dp), INTENT(OUT)                      :: metric(:, :)

      INTEGER                                            :: ia, ib, icell, n_opt_total, nc, noleft, &
                                                            nopt, noright, nr, nref, pfirst, qfirst
      REAL(KIND=dp), ALLOCATABLE                         :: block(:, :), block_right(:, :), &
                                                            value(:, :)

      nopt = MAXVAL([(SIZE(left(ia)%values, 2), ia=1, SIZE(left))])
      nref = MAX(1, MAXVAL([(SIZE(left(ia)%positions), ia=1, SIZE(left))]), &
                 MAXVAL([(SIZE(right(ib)%positions), ib=1, SIZE(right))]))
      n_opt_total = SUM([(SIZE(left(ia)%values, 2), ia=1, SIZE(left))])
      CPASSERT(ALL(SHAPE(metric) == n_opt_total))
      ALLOCATE (block(nref, nref), block_right(nref, nopt), value(nopt, nopt))
      metric = z_zero
      DO ib = 1, SIZE(right)
         nc = SIZE(right(ib)%positions)
         noright = SIZE(right(ib)%values, 2)
         qfirst = right(ib)%first
         DO ia = 1, SIZE(left)
            nr = SIZE(left(ia)%positions)
            IF (nr == 0 .OR. nc == 0) CYCLE
            noleft = SIZE(left(ia)%values, 2)
            pfirst = left(ia)%first
            block(1:nr, 1:nc) = 0.0_dp
            DO icell = 1, SIZE(images)
               block(1:nr, 1:nc) = block(1:nr, 1:nc) + &
                                   images(icell)%local_data(left(ia)%positions, right(ib)%positions)
            END DO
            CALL dgemm('N', 'N', nr, noright, nc, 1.0_dp, block, nref, &
                       right(ib)%values, nc, 0.0_dp, block_right, nref)
            CALL dgemm('T', 'N', noleft, noright, nr, 1.0_dp, left(ia)%values, nr, &
                       block_right, nref, 0.0_dp, value, nopt)
            metric(pfirst:pfirst + noleft - 1, qfirst:qfirst + noright - 1) = &
               CMPLX(value(1:noleft, 1:noright), 0.0_dp, dp)
         END DO
         CPASSERT(noright <= HUGE(0)/SIZE(metric, 1))
         CALL images(1)%matrix_struct%para_env%sum(metric(:, qfirst:qfirst + noright - 1))
      END DO
      DEALLOCATE (block, block_right, value)
   END SUBROUTINE accumulate_gamma_atom_metric

! **************************************************************************************************
!> \brief Construct F=M^-1 V^1/2 with distributed Hermitian eigensystems.
!> For each input A, first set A=(A+Aᴴ)/2 (1), then diagonalize A=U diag(λ) Uᴴ.
!> M⁺=U diag(λ/(λ²+μ²)) Uᴴ, μ=ε Tr(M)/n, is the same smooth regularized inverse as for M(q) in χ and W
!> (regularized_inverse_eigenvalues); V^1/2 keeps the positive eigenvalues of V. Finally F=M⁺ (V^1/2)ᴴ (3).
!> Inputs and the final F remain replicated; eigenvectors and matrix products are block-cyclic distributed.
!> \param para_env ...
!> \param relative_eps ε of REGULARIZATION_RI
!> \param metric ...
!> \param coulomb ...
!> \param F_matrix ...
! **************************************************************************************************
   SUBROUTINE F_from_metric_and_coulomb_distributed(para_env, relative_eps, metric, coulomb, F_matrix)
      TYPE(mp_para_env_type), INTENT(INOUT), TARGET      :: para_env
      REAL(KIND=dp), INTENT(IN)                          :: relative_eps
      COMPLEX(KIND=dp), INTENT(IN)                       :: metric(:, :), coulomb(:, :)
      COMPLEX(KIND=dp), INTENT(OUT)                      :: F_matrix(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'F_from_metric_and_coulomb_distributed'

      INTEGER                                            :: handle, n
      TYPE(cp_blacs_env_type), POINTER                   :: blacs
      TYPE(cp_cfm_type)                                  :: coulomb_d, F_d, metric_d, work_d
      TYPE(cp_fm_struct_type), POINTER                   :: structure

      CALL timeset(routineN, handle)

      n = SIZE(metric, 1)
      CALL cp_blacs_env_create(blacs, para_env)
      CALL cp_fm_struct_create(structure, context=blacs, nrow_global=n, ncol_global=n)
      CALL cp_cfm_create(metric_d, structure)
      CALL cp_cfm_create(coulomb_d, structure)
      CALL cp_cfm_create(work_d, structure)
      CALL cp_cfm_create(F_d, structure)
      CALL cp_cfm_set_submatrix(metric_d, metric)
      CALL cp_cfm_set_submatrix(coulomb_d, coulomb)
      CALL hermitian_spectral_function(metric_d, work_d, F_d, n, relative_eps, metric_inverse=.TRUE.)
      CALL hermitian_spectral_function(coulomb_d, work_d, F_d, n, relative_eps, metric_inverse=.FALSE.)
      CALL parallel_gemm('N', 'C', n, n, n, z_one, metric_d, coulomb_d, z_zero, F_d)
      CALL collect_matrix_columns(F_d, F_matrix)
      CALL cp_cfm_release(metric_d)
      CALL cp_cfm_release(coulomb_d)
      CALL cp_cfm_release(work_d)
      CALL cp_cfm_release(F_d)
      CALL cp_fm_struct_release(structure)
      CALL cp_blacs_env_release(blacs)

      CALL timestop(handle)

   END SUBROUTINE F_from_metric_and_coulomb_distributed

! **************************************************************************************************
!> \brief Hermitization (1), then A := U diag(g(λ)) Uᴴ with g(λ) = λ/(λ²+μ²) (smooth regularized inverse of
!>        the metric, regularized_inverse_eigenvalues) or g(λ) = λ^1/2 for λ > 0 and 0 otherwise (V^1/2).
!> \param matrix A on input, g(A) on output
!> \param eigenvectors work matrix, U on output
!> \param work work matrix
!> \param n matrix size
!> \param relative_eps ε of REGULARIZATION_RI, used for the metric only
!> \param metric_inverse .TRUE.: M⁺, .FALSE.: V^1/2
! **************************************************************************************************
   SUBROUTINE hermitian_spectral_function(matrix, eigenvectors, work, n, relative_eps, metric_inverse)
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: matrix, eigenvectors, work
      INTEGER, INTENT(IN)                                :: n
      REAL(KIND=dp), INTENT(IN)                          :: relative_eps
      LOGICAL, INTENT(IN)                                :: metric_inverse

      COMPLEX(KIND=dp), ALLOCATABLE                      :: scales(:)
      REAL(KIND=dp), ALLOCATABLE                         :: eigenvalues(:)

      CALL cp_cfm_hermitian_part(matrix, work)
      ALLOCATE (eigenvalues(n), scales(n))
      CALL cp_cfm_heevd(matrix, eigenvectors, eigenvalues)
      IF (metric_inverse) THEN
         scales(:) = CMPLX(regularized_inverse_eigenvalues(eigenvalues, relative_eps), 0.0_dp, dp)
      ELSE
         scales(:) = CMPLX(SQRT(MAX(eigenvalues, 0.0_dp)), 0.0_dp, dp)
      END IF
      CALL cp_cfm_to_cfm(eigenvectors, work)
      CALL cp_cfm_column_scale(work, scales)
      CALL parallel_gemm('N', 'C', n, n, n, z_one, work, eigenvectors, z_zero, matrix)
      DEALLOCATE (eigenvalues, scales)
   END SUBROUTINE hermitian_spectral_function

! **************************************************************************************************
!> \brief Collect the matrix (3) by BLACS column blocks with bounded MPI element counts.
!> \param matrix ...
!> \param F_matrix ...
! **************************************************************************************************
   SUBROUTINE collect_matrix_columns(matrix, F_matrix)
      TYPE(cp_cfm_type), INTENT(IN)                      :: matrix
      COMPLEX(KIND=dp), INTENT(OUT)                      :: F_matrix(:, :)

      INTEGER                                            :: i_column, i_last, n_columns, n_rows

      n_rows = SIZE(F_matrix, 1)
      CPASSERT(n_rows > 0)
      n_columns = MIN(matrix%matrix_struct%ncol_block, HUGE(0)/n_rows)
      CPASSERT(n_columns > 0)
      i_column = 1
      DO
         i_last = i_column + (MIN(n_columns, SIZE(F_matrix, 2) - i_column + 1) - 1)
         CALL cp_cfm_get_submatrix(matrix, F_matrix(:, i_column:i_last), start_col=i_column)
         IF (i_last == SIZE(F_matrix, 2)) EXIT
         i_column = i_last + 1
      END DO
   END SUBROUTINE collect_matrix_columns

! **************************************************************************************************
!> \brief Form Γ-point correction d_ia^α(k) for cyclically owned k-mesh points.
!> Reuses the existing AO integral builders and Bloch transformation.
!> \brief Interband Γ-point correction moments in the same SCF MO gauge as the GW body.
!> The SCF Hamiltonian contains the nonlocal pseudopotential; its k derivative
!> therefore includes the nonlocal contribution without a separate commutator.
!> At the electronic temperature, the pairs (n,m) with |ε_m - ε_n| ≤ k_BT, including n = m, are not
!> transformed from imaginary time: their dipoles p/(ε_m - ε_n) are large or undefined, while their
!> contribution to the head is finite. In 3D the head of the pairs near the Fermi level and the
!> Thomas-Fermi term are summed on an adaptive k mesh (fermi_window_head_on_adaptive_k_mesh), and
!> its μ replaces μ of the SCF in bs_env%e_fermi for all of G₀W₀ and the band ranges. For
!> slabs the head of the pairs with |ε_m - ε_n| ≤ k_BT is summed analytically at the frequencies
!> ω_j > 0 on the GW k mesh,
!>
!>   s w_k/V Σ_nm P^a*_nm P^b_nm (f_n - f_m)/((ε_m-ε_n)((ε_m-ε_n)² + ω_j²)),
!>
!> with the limit (-∂f/∂ε)/ω_j² for ε_m = ε_n (Drude) and P^a_nm = U^a_nm of band_velocity_matrix. Their
!> wings carry the factor f_n - f_m, which vanishes linearly in ε_m - ε_n, and are left out.
!> At ω_j = 0 these pairs are left out as well: the Thomas-Fermi term of gamma_point_correction
!> counts every state n with the overlap |<n,k+q|n,k>|² = 1, while to order q² this overlap is
!>
!>   1 - Σ_{m≠n} |q P_nm|²/(ε_m-ε_n)²   (the states m at k+q are complete).
!>
!> The static term of the pair, (f_n - f_m)/(ε_m-ε_n)³ P^a*_nm P^b_nm, and this reduction of the
!> overlap of n and m, (∂f_n/∂ε + ∂f_m/∂ε)/(2(ε_m-ε_n)²) P^a*_nm P^b_nm, cancel up to the fraction
!> ((ε_m-ε_n)/k_BT)²/12 of the static term; alone it would diverge as 1/(ε_m-ε_n)².
!>
!> \param bs_env ...
!> \param gwkp_env Γ-point correction AO operators, released after their contraction.
!> \param kpoints ...
!> \param mo_coeff ...
!> \param eigenvalues ...
!> \param last_occupied last band of G(-iτ) per spin, with μ of the adaptive k mesh in 3D at T > 0
!> \param first_empty first band of G(+iτ) per spin, with μ of the adaptive k mesh in 3D at T > 0
!> \param volume V of the cell, area of a slab
!> \param dipole ...
!> \param intraband_head head of the pairs of the Fermi window (3D) or of the pairs with
!>        |ε_m - ε_n| ≤ k_BT (slab) at the frequencies ω_j, zero at T = 0
!> \param thomas_fermi_k2 k² = 4π s/V Σ_k w_k Σ_n (-∂f_nk/∂ε) of the free carriers, zero at T = 0
!> \param drude D = s/V Σ_k Σ_n (-∂f_nk/∂ε) v v^T on the adaptive k mesh, zero for slabs and at T = 0
!> \param dense_head head P_cd(τ) of χ(q → 0) from a dense k mesh, allocated for all-electron GW of 3D
!>        systems at T = 0 only
! **************************************************************************************************
   SUBROUTINE gw_gamma_transition_moments(bs_env, gwkp_env, kpoints, mo_coeff, eigenvalues, &
                                          last_occupied, first_empty, volume, dipole, &
                                          intraband_head, thomas_fermi_k2, drude, dense_head)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(INOUT)                     :: gwkp_env
      TYPE(kpoint_type), INTENT(IN), POINTER             :: kpoints
      TYPE(cp_cfm_type), DIMENSION(:, :), INTENT(IN)     :: mo_coeff
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: eigenvalues
      INTEGER, DIMENSION(:), INTENT(OUT)                 :: last_occupied, first_empty
      REAL(KIND=dp), INTENT(IN)                          :: volume
      COMPLEX(KIND=dp), ALLOCATABLE, &
         DIMENSION(:, :, :, :, :), INTENT(OUT)           :: dipole
      COMPLEX(KIND=dp), ALLOCATABLE, &
         DIMENSION(:, :, :), INTENT(OUT)                 :: intraband_head
      REAL(KIND=dp), INTENT(OUT)                         :: thomas_fermi_k2, drude(3, 3)
      COMPLEX(KIND=dp), ALLOCATABLE, &
         DIMENSION(:, :, :), INTENT(OUT)                 :: dense_head

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gw_gamma_transition_moments'

      COMPLEX(KIND=dp)                                   :: velocity_product(3, 3)
      COMPLEX(KIND=dp), ALLOCATABLE                      :: coeff_owned(:, :, :, :), &
                                                            operators_k(:, :, :, :), u(:, :, :)
      INTEGER :: first_k, first_of_rank, handle, i_dir, i_k, i_k_local, i_mo_a, i_mo_i, i_spin, &
         j_w, n_ao, n_img, n_k, n_k_local, n_mo, n_mo_matrix, n_of_rank, n_row_matrix, n_spin, &
         n_virt, nocc
      INTEGER, ALLOCATABLE                               :: nmo_spin(:)
      INTEGER, DIMENSION(3)                              :: periodic
      INTEGER, DIMENSION(:, :), POINTER                  :: index_to_cell
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index
      LOGICAL :: fermi_window_on_adaptive_k_mesh, valid_layout
      REAL(KIND=dp) :: analytic_pair_energy, chemical_potential(2), energy_a, energy_diff, &
         energy_i, hmat(3, 3), k_weight, mu, occupation_a, occupation_i, omega, pair_weight
      REAL(KIND=dp), ALLOCATABLE                         :: cell_cartesian(:, :), &
                                                            d_cols(:, :, :, :), &
                                                            h_cols(:, :, :, :), s_cols(:, :, :, :)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      cell => bs_env%ri_rs%cell
      para_env => bs_env%para_env
      index_to_cell => gwkp_env%gamma_corr_index_to_cell
      cell_to_index => gwkp_env%gamma_corr_cell_to_index
      CPASSERT(ASSOCIATED(index_to_cell) .AND. ASSOCIATED(cell_to_index))
      CALL get_cell(cell=cell, h=hmat, periodic=periodic)
      CALL get_kpoint_info(kpoints, nkp=n_k)
      n_spin = bs_env%n_spin
      CPASSERT(SIZE(mo_coeff, 1) >= n_k .AND. SIZE(mo_coeff, 2) == n_spin)
      valid_layout = SIZE(eigenvalues, 2) >= n_k .AND. SIZE(eigenvalues, 3) == n_spin
      CPASSERT(valid_layout)
      valid_layout = SIZE(last_occupied) == n_spin .AND. SIZE(first_empty) == n_spin
      CPASSERT(valid_layout)
      ALLOCATE (nmo_spin(n_spin))
      DO i_spin = 1, n_spin
         CALL cp_cfm_get_info(mo_coeff(1, i_spin), nrow_global=n_row_matrix, ncol_global=n_mo_matrix)
         IF (i_spin == 1) n_ao = n_row_matrix
         valid_layout = n_row_matrix == n_ao .AND. n_mo_matrix == SIZE(eigenvalues, 1)
         CPASSERT(valid_layout)
         nmo_spin(i_spin) = n_mo_matrix
      END DO
      ! pairs closer than analytic_pair_energy are summed analytically in frequency (finite T) or
      ! are degenerate and have no dipole (T = 0)
      analytic_pair_energy = MERGE(bs_env%temperature, smallest_dipole_energy, &
                                   bs_env%temperature > 0.0_dp)
      fermi_window_on_adaptive_k_mesh = bs_env%temperature > 0.0_dp .AND. ALL(periodic == 1)
      ALLOCATE (intraband_head(3, 3, bs_env%num_time_freq_points), SOURCE=z_zero)

      ! Each rank receives all rows and images of its AO columns; no rank holds all images.
      n_img = SIZE(index_to_cell, 2)
      CALL gamma_corr_image_columns(gwkp_env%gamma_corr_s, gwkp_env%gamma_corr_scf_plan, cell_to_index, &
                                    n_ao, n_img, para_env, s_cols)
      CALL gamma_corr_image_columns(gwkp_env%gamma_corr_h, gwkp_env%gamma_corr_scf_plan, cell_to_index, &
                                    n_ao, n_img, para_env, h_cols)
      CALL gamma_corr_image_columns(gwkp_env%gamma_corr_d, gwkp_env%gamma_corr_plan, cell_to_index, &
                                    n_ao, n_img, para_env, d_cols)
      CALL dbcsr_deallocate_matrix_set(gwkp_env%gamma_corr_s)
      CALL dbcsr_deallocate_matrix_set(gwkp_env%gamma_corr_h)
      CALL dbcsr_deallocate_matrix_set(gwkp_env%gamma_corr_d)
      gwkp_env%gamma_corr_plan = kp_transform_plan_type()
      gwkp_env%gamma_corr_scf_plan = kp_transform_plan_type()
      ALLOCATE (cell_cartesian(3, n_img))
      cell_cartesian(:, :) = MATMUL(hmat, REAL(index_to_cell, dp))

      ! 3D at T > 0: head of the pairs of the Fermi window, k_TF and μ on the adaptive k mesh. μ is
      ! used in all of G₀W₀ from here on: in a metal, μ of the SCF scatters with the k mesh
      ! (gw_calc_ri_rs_kp restores μ of the SCF after G₀W₀).
      thomas_fermi_k2 = 0.0_dp
      drude(:, :) = 0.0_dp
      IF (fermi_window_on_adaptive_k_mesh) THEN
         CALL fermi_window_head_on_adaptive_k_mesh(bs_env, s_cols, h_cols, d_cols, index_to_cell, &
                                                   cell_cartesian, n_ao, kpoints, eigenvalues, volume, &
                                                   intraband_head, thomas_fermi_k2, drude, &
                                                   chemical_potential(1:n_spin))
         bs_env%e_fermi(1:n_spin) = chemical_potential(1:n_spin)
      END IF
      ! Bands 1, ..., last_occupied enter G(-iτ), bands first_empty, ..., n_mo G(+iτ); at T = 0
      ! n_occ and n_occ + 1.
      DO i_spin = 1, n_spin
         CALL occupied_and_empty_band_range(bs_env, eigenvalues(:, :, i_spin), i_spin, &
                                            last_occupied(i_spin), first_empty(i_spin))
      END DO

      n_k_local = (n_k + para_env%num_pe - 1 - para_env%mepos)/para_env%num_pe
      ALLOCATE (dipole(n_spin, n_k_local, 3, MAXVAL(last_occupied), &
                       MAXVAL(nmo_spin - first_empty + 1)), source=z_zero)
      ! Each rank works only on its own k points, with their MO coefficients redistributed to it.
      CALL mo_coefficients_of_rank(bs_env%para_env, mo_coeff(1:n_k, :), coeff_owned)
      ! k points are owned cyclically: rank r gets the k point first_k + r of the batch
      DO first_k = 1, n_k, para_env%num_pe
         CALL ao_matrices_and_k_derivatives_of_batch( &
            bs_env, s_cols, h_cols, d_cols, index_to_cell, cell_cartesian, n_ao, &
            kpoints%xkp(:, first_k:MIN(n_k, first_k + para_env%num_pe - 1)), first_of_rank, n_of_rank, operators_k)
         IF (n_of_rank == 0) CYCLE
         i_k = first_k + para_env%mepos
         i_k_local = (first_k - 1)/para_env%num_pe + 1
         DO i_spin = 1, n_spin
            n_mo = nmo_spin(i_spin)
            nocc = last_occupied(i_spin)
            n_virt = n_mo - first_empty(i_spin) + 1
            IF (nocc == 0 .OR. n_virt == 0) CYCLE
            ALLOCATE (u(3, n_virt, nocc))
            CALL band_velocity_matrix(operators_k(:, :, :, 1), coeff_owned(:, :, i_k_local, i_spin), &
                                      eigenvalues(:, i_k, i_spin), i_spin, first_empty(i_spin), n_mo, 1, nocc, u)
            mu = bs_env%e_fermi(i_spin)
            k_weight = bs_env%spin_degeneracy*kpoints%wkp(i_k)/volume
            DO i_mo_i = 1, nocc
               DO i_mo_a = 1, n_virt
                  energy_a = eigenvalues(first_empty(i_spin) + i_mo_a - 1, i_k, i_spin)
                  energy_i = eigenvalues(i_mo_i, i_k, i_spin)
                  energy_diff = energy_a - energy_i
                  IF (ABS(energy_diff) > analytic_pair_energy) THEN
                     dipole(i_spin, i_k_local, :, i_mo_i, i_mo_a) = -gaussi*u(:, i_mo_a, i_mo_i)/energy_diff
                     CYCLE
                  END IF
                  ! slab at T > 0: head of the close pairs, summed analytically in frequency
                  IF (bs_env%temperature == 0.0_dp .OR. fermi_window_on_adaptive_k_mesh) CYCLE
                  occupation_i = orbital_occupation(energy_i - mu, bs_env%temperature)
                  occupation_a = orbital_occupation(energy_a - mu, bs_env%temperature)
                  DO i_dir = 1, 3
                     velocity_product(:, i_dir) = CONJG(u(:, i_mo_a, i_mo_i))*u(i_dir, i_mo_a, i_mo_i)
                  END DO
                  DO j_w = 1, bs_env%num_time_freq_points
                     omega = bs_env%time_frequency_grid%frequency(j_w)
                     IF (omega == 0.0_dp) CYCLE
                     IF (ABS(energy_diff) <= smallest_dipole_energy) THEN
                        ! -∂f/∂ε = f(1-f)/k_BT
                        pair_weight = occupation_i*(1.0_dp - occupation_i)/(bs_env%temperature*omega**2)
                     ELSE
                        pair_weight = (occupation_i - occupation_a)/(energy_diff*(energy_diff**2 + omega**2))
                     END IF
                     intraband_head(:, :, j_w) = intraband_head(:, :, j_w) + k_weight*pair_weight*velocity_product
                  END DO
               END DO
            END DO
            DEALLOCATE (u)
         END DO
      END DO
      ! Static screening of the free carriers at the electronic temperature (Thomas-Fermi, Debye),
      !
      !   3D: ε_00(q, ω = 0) = ... + k²/q²,  k² = 4π s/V Σ_k w_k Σ_n (-∂f_nk/∂ε)
      !   2D: ε_00(q, ω = 0) = ... + κ/q,    κ  = 2π s/A Σ_k w_k Σ_n (-∂f_nk/∂ε)
      !
      ! In 3D at T > 0 k² comes from the adaptive k mesh above.
      IF (.NOT. fermi_window_on_adaptive_k_mesh .AND. bs_env%temperature > 0.0_dp) THEN
         CALL para_env%sum(intraband_head)
         DO i_spin = 1, n_spin
            DO i_k = 1, n_k
               thomas_fermi_k2 = thomas_fermi_k2 + kpoints%wkp(i_k)/bs_env%temperature* &
                                 SUM(orbital_occupation(eigenvalues(:, i_k, i_spin) - bs_env%e_fermi(i_spin), &
                                                        bs_env%temperature)* &
                                     orbital_occupation(bs_env%e_fermi(i_spin) - eigenvalues(:, i_k, i_spin), &
                                                        bs_env%temperature))
            END DO
         END DO
         thomas_fermi_k2 = fourpi*bs_env%spin_degeneracy*thomas_fermi_k2/volume
      END IF
      IF (ALLOCATED(bs_env%cfm_mo_coeff_kp_valence) .AND. ALL(periodic == 1) .AND. &
          bs_env%temperature == 0.0_dp) THEN
         CALL dense_k_mesh_chi_head(bs_env, s_cols, h_cols, d_cols, index_to_cell, cell_cartesian, &
                                    n_ao, dense_head)
      END IF
      DEALLOCATE (cell_cartesian, coeff_owned, d_cols, h_cols, nmo_spin, s_cols)
      IF (ALLOCATED(operators_k)) DEALLOCATE (operators_k)
      DEALLOCATE (gwkp_env%gamma_corr_index_to_cell, gwkp_env%gamma_corr_cell_to_index)
      NULLIFY (gwkp_env%gamma_corr_index_to_cell, gwkp_env%gamma_corr_cell_to_index)

      CALL timestop(handle)

   END SUBROUTINE gw_gamma_transition_moments

! **************************************************************************************************
!> \brief Scatter cell panels of the low-rank Γ-point correction into centred (r_l, r_l') images.
!> For s=nearest_integer[H^{-1}(r_l-r_l')], C_ll'(R)=C0_ll'(R-s).
!> R-s is wrapped into the finite FFT cell with its transfer-mesh Bloch twist. Half-cell
!> ties average adjacent integer images, retaining Hermiticity and cell-wrapping covariance.
!> The mirrored conjugate-transpose contribution enforces reciprocity also on Nyquist faces.
!> No (r_l, r_l') angular tensor is formed. values_R holds the (r_l, r_l') of this rank in the batch
!> of the plan.
!> \param bs_env ...
!> \param head_scalar head amplitude at each source cell
!> \param head_vector ...
!> \param plan (r_l, r_l') of this rank in the batch, their nearest lattice images s and
!>        the directions with two equidistant images (X_ll_fft_create)
!> \param values_R ...
!> \param model optional frequency-domain wings for the correlation correction
!> \param i_t time point of the optional wing correction
! **************************************************************************************************
   SUBROUTINE add_gamma_corr_ll(bs_env, head_scalar, head_vector, plan, values_R, model, i_t)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      COMPLEX(KIND=dp), INTENT(IN)                       :: head_scalar(:), head_vector(:)
      TYPE(X_ll_fft_type), INTENT(IN)                    :: plan
      REAL(KIND=dp), INTENT(INOUT)                       :: values_R(:, :, :)
      TYPE(gamma_correction_type), INTENT(IN), OPTIONAL  :: model
      INTEGER, INTENT(IN), OPTIONAL                      :: i_t

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'add_gamma_corr_ll'

      COMPLEX(KIND=dp)                                   :: amplitude(2), head_ll
      COMPLEX(KIND=dp), ALLOCATABLE                      :: coefficient(:, :, :, :), twist(:, :, :), &
                                                            wing(:, :, :)
      INTEGER :: cell_first, cell_width, handle, high(3), icell, iimage, il, ilocal, ilp, imirror, &
         ix, iy, iz, j_w, jcell, jlocal, low(3), ncell, nfrequency, ngrid, nmesh(3), shift(3), &
         translated(3), wrapped(3)
      INTEGER, ALLOCATABLE                               :: cells(:, :), destination(:, :, :)
      REAL(KIND=dp)                                      :: cell_bytes, qoffset(3), weight

      CALL timeset(routineN, handle)
      CPASSERT(PRESENT(model) .EQV. PRESENT(i_t))
      ALLOCATE (cells, SOURCE=cells_of_k_mesh(plan%nmesh))
      CPASSERT(SIZE(head_scalar) == SIZE(cells, 2))
      ngrid = bs_env%ri_rs%n_grid_points
      nfrequency = 0
      IF (PRESENT(model)) nfrequency = SIZE(model%wing_cartesian, 3)
      ! Bound wing, coefficient and image-map storage to 64 MiB, or one source cell.
      cell_bytes = complex_bytes*54.0_dp + REAL(54*STORAGE_SIZE(0)/8, dp)
      IF (PRESENT(model)) cell_bytes = cell_bytes + complex_bytes*(2.0_dp*ngrid + 6.0_dp*nfrequency)
      cell_width = MAX(1, MIN(SIZE(cells, 2), INT(64.0_dp*1024.0_dp**2/cell_bytes)))
      ALLOCATE (destination(27, 2, cell_width), twist(27, 2, cell_width))
      IF (PRESENT(model)) ALLOCATE (coefficient(3, nfrequency, 2, cell_width), wing(ngrid, 2, cell_width))
      nmesh = plan%nmesh
      qoffset = bs_env%kpoints_chi_eps_W%xkp(1:3, 1)
      CPASSERT(SIZE(values_R, 1) == plan%n_ll)
      DO cell_first = 1, SIZE(cells, 2), cell_width
         ncell = MIN(cell_width, SIZE(cells, 2) - cell_first + 1)
         DO jcell = 1, ncell
            icell = cell_first + jcell - 1
            IF (PRESENT(model)) THEN
               DO j_w = 1, nfrequency
                  coefficient(:, j_w, 1, jcell) = bs_env%time_frequency_grid%cosine_frequency_to_time(i_t, j_w)* &
                                                  model%wing_cell_frequency(:, j_w, icell)
               END DO
               coefficient(:, :, 2, jcell) = CONJG(coefficient(:, :, 1, jcell))
            END IF
            DO iz = -1, 1
               DO iy = -1, 1
                  DO ix = -1, 1
                     shift = [ix, iy, iz]
                     iimage = 1 + ix + 1 + 3*(iy + 1) + 9*(iz + 1)
                     DO imirror = 1, 2
                        translated = (3 - 2*imirror)*cells(:, icell) + shift
                        destination(iimage, imirror, jcell) = &
                           index_of_cell_of_k_mesh(translated, nmesh)
                        wrapped = cells(:, destination(iimage, imirror, jcell))
                        twist(iimage, imirror, jcell) = EXP(CMPLX(0.0_dp, &
                                                                  twopi*DOT_PRODUCT(qoffset, REAL(translated - wrapped, dp)), dp))
                     END DO
                  END DO
               END DO
            END DO
         END DO
         IF (PRESENT(model)) THEN
            ! Each cell contributes two adjacent GEMM columns, including the conjugate-side wing.
            CALL zgemm('N', 'N', ngrid, 2*ncell, 3*nfrequency, z_one, model%wing_cartesian, ngrid, &
                       coefficient, 3*nfrequency, z_zero, wing, ngrid)
            wing(:, 2, :ncell) = CONJG(wing(:, 2, :ncell))
         END IF
         ! Every (r_l, r_l') of this rank receives its own images, so threads never share an
         ! element.
         !$OMP PARALLEL DO DEFAULT(NONE) COLLAPSE(2) SCHEDULE(STATIC) &
         !$OMP SHARED(values_R, plan, head_scalar, head_vector, &
         !$OMP        model, wing, destination, twist, cell_first, ncell) &
         !$OMP PRIVATE(jlocal, ilocal, il, ilp, low, high, weight, amplitude, iz, iy, ix, iimage, imirror) &
         !$OMP PRIVATE(jcell, icell, head_ll)
         DO jlocal = 1, SIZE(values_R, 2)
            DO ilocal = 1, SIZE(values_R, 1)
               CALL ll_indices(plan%first_ll + ilocal - 1, il, ilp)
               low = plan%image_shift(:, ilocal)
               high = low + plan%image_tie(:, ilocal)
               weight = 0.5_dp/REAL(PRODUCT(high - low + 1), dp)
               head_ll = head_vector(il)*CONJG(head_vector(ilp))
               DO jcell = 1, ncell
                  icell = cell_first + jcell - 1
                  amplitude(1) = head_scalar(icell)*head_ll
                  amplitude(2) = CONJG(head_scalar(icell))*head_ll
                  IF (PRESENT(model)) THEN
                     amplitude(1) = amplitude(1) + &
                                    head_vector(il)*wing(ilp, 2, jcell) + wing(il, 1, jcell)*CONJG(head_vector(ilp))
                     amplitude(2) = amplitude(2) + &
                                    CONJG(head_vector(ilp)*wing(il, 2, jcell) + wing(ilp, 1, jcell)*CONJG(head_vector(il)))
                  END IF
                  DO iz = low(3), high(3)
                     DO iy = low(2), high(2)
                        DO ix = low(1), high(1)
                           iimage = 1 + ix + 1 + 3*(iy + 1) + 9*(iz + 1)
                           DO imirror = 1, 2
                              values_R(ilocal, jlocal, destination(iimage, imirror, jcell)) = &
                                 values_R(ilocal, jlocal, destination(iimage, imirror, jcell)) + &
                                 weight*REAL(twist(iimage, imirror, jcell)*amplitude(imirror), dp)
                           END DO
                        END DO
                     END DO
                  END DO
               END DO
            END DO
         END DO
         !$OMP END PARALLEL DO
      END DO
      CALL timestop(handle)
   END SUBROUTINE add_gamma_corr_ll

! **************************************************************************************************
!> \brief Gather the sparse Γ-point correction AO images as column slices of their dense form.
!> Rank r receives all rows and images of its AO columns rows_of_rank(n_ao, r), so no rank holds
!> all images. Blocks keep the block and mirror conventions of replicate_rs_matrices.
!> \param matrices Distributed sparse AO image matrices, indexed (component, source image).
!> \param plan Prepared source image and atom-pair traversal.
!> \param cell_to_index Common Γ-point correction image map.
!> \param n_ao ...
!> \param n_img ...
!> \param para_env ...
!> \param values values(μ, ν, image, component) for the owned AO columns ν
! **************************************************************************************************
   SUBROUTINE gamma_corr_image_columns(matrices, plan, cell_to_index, n_ao, n_img, para_env, values)
      TYPE(dbcsr_p_type), POINTER                        :: matrices(:, :)
      TYPE(kp_transform_plan_type), INTENT(IN)           :: plan
      INTEGER, POINTER                                   :: cell_to_index(:, :, :)
      INTEGER, INTENT(IN)                                :: n_ao, n_img
      TYPE(mp_para_env_type), POINTER                    :: para_env
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: values(:, :, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gamma_corr_image_columns'

      CHARACTER                                          :: symmetry
      INTEGER :: cell(3), first, first_col, handle, i_col, i_comp, i_entry, i_header, i_image, &
         i_mirror, i_pass, i_rank, i_row, i_source, i_swap, i_value, n_col, n_local, n_rank
      INTEGER, ALLOCATABLE :: col_owner(:), header_counts(:), header_displs(:), header_recv(:), &
         header_recv_counts(:), header_recv_displs(:), header_send(:), value_counts(:), &
         value_displs(:), value_recv_counts(:), value_recv_displs(:)
      INTEGER, POINTER                                   :: col_offsets(:), row_offsets(:)
      LOGICAL                                            :: found
      REAL(dp)                                           :: mirror_sign
      REAL(dp), ALLOCATABLE                              :: value_recv(:), value_send(:)
      REAL(dp), POINTER                                  :: block(:, :)

      CALL timeset(routineN, handle)

      n_rank = para_env%num_pe
      ALLOCATE (col_owner(n_ao))
      DO i_rank = 0, n_rank - 1
         CALL rows_of_rank(n_ao, i_rank, n_rank, first, n_rows=n_local)
         col_owner(first:first + n_local - 1) = i_rank
      END DO
      CALL rows_of_rank(n_ao, para_env%mepos, n_rank, first_col, n_rows=n_col)
      CALL dbcsr_get_info(matrices(1, 1)%matrix, matrix_type=symmetry, &
                          row_blk_offset=row_offsets, col_blk_offset=col_offsets)
      mirror_sign = MERGE(-1.0_dp, 1.0_dp, symmetry == dbcsr_type_antisymmetric)
      ALLOCATE (header_counts(0:n_rank - 1), header_displs(0:n_rank - 1), &
                value_counts(0:n_rank - 1), value_displs(0:n_rank - 1), &
                header_recv_counts(0:n_rank - 1), header_recv_displs(0:n_rank - 1), &
                value_recv_counts(0:n_rank - 1), value_recv_displs(0:n_rank - 1))
      ! The first pass counts the pieces for each column owner, the second packs them.
      DO i_pass = 1, 2
         IF (i_pass == 2) THEN
            header_displs(0) = 0
            value_displs(0) = 0
            DO i_rank = 1, n_rank - 1
               header_displs(i_rank) = header_displs(i_rank - 1) + header_counts(i_rank - 1)
               value_displs(i_rank) = value_displs(i_rank - 1) + value_counts(i_rank - 1)
            END DO
            ALLOCATE (header_send(MAX(1, SUM(header_counts))), value_send(MAX(1, SUM(value_counts))))
         END IF
         header_counts(:) = 0
         value_counts(:) = 0
         DO i_comp = 1, SIZE(matrices, 1)
            DO i_entry = 1, plan%nentry
               i_source = plan%image(i_entry)
               i_row = plan%row(i_entry)
               i_col = plan%col(i_entry)
               cell = plan%cell(:, i_entry)
               IF (plan%symmetry_sign(i_entry) < 0.0_dp) THEN
                  i_swap = i_row
                  i_row = i_col
                  i_col = i_swap
               END IF
               IF (symmetry /= dbcsr_type_no_symmetry .AND. i_row > i_col) THEN
                  i_swap = i_row
                  i_row = i_col
                  i_col = i_swap
                  cell = -cell
               END IF
               CALL dbcsr_get_readonly_block_p(matrices(i_comp, i_source)%matrix, row=i_row, col=i_col, &
                                               block=block, found=found)
               IF (.NOT. found) CYCLE
               i_image = cell_to_index(cell(1), cell(2), cell(3))
               CPASSERT(i_image > 0)
               CALL pack_image_piece(block, [i_comp, i_image, row_offsets(i_row)], col_offsets(i_col), &
                                     col_owner, i_pass == 2, header_counts, value_counts, header_displs, &
                                     value_displs, header_send, value_send)
               IF (symmetry /= dbcsr_type_no_symmetry .AND. i_row /= i_col) THEN
                  i_mirror = cell_to_index(-cell(1), -cell(2), -cell(3))
                  CPASSERT(i_mirror > 0)
                  CALL pack_image_piece(mirror_sign*TRANSPOSE(block), [i_comp, i_mirror, col_offsets(i_col)], &
                                        row_offsets(i_row), col_owner, i_pass == 2, header_counts, &
                                        value_counts, header_displs, value_displs, header_send, value_send)
               END IF
            END DO
         END DO
      END DO
      CALL para_env%alltoall(header_counts, header_recv_counts, 1)
      CALL para_env%alltoall(value_counts, value_recv_counts, 1)
      header_recv_displs(0) = 0
      value_recv_displs(0) = 0
      DO i_rank = 1, n_rank - 1
         header_recv_displs(i_rank) = header_recv_displs(i_rank - 1) + header_recv_counts(i_rank - 1)
         value_recv_displs(i_rank) = value_recv_displs(i_rank - 1) + value_recv_counts(i_rank - 1)
      END DO
      ALLOCATE (header_recv(MAX(1, SUM(header_recv_counts))), value_recv(MAX(1, SUM(value_recv_counts))))
      CALL para_env%alltoall(header_send, header_counts, header_displs, header_recv, header_recv_counts, &
                             header_recv_displs)
      CALL para_env%alltoall(value_send, value_counts, value_displs, value_recv, value_recv_counts, &
                             value_recv_displs)
      DEALLOCATE (header_send, value_send)

      ! Header (component, image, first row, rows, first column, columns); values column-major.
      ALLOCATE (values(n_ao, n_col, n_img, SIZE(matrices, 1)), SOURCE=0.0_dp)
      i_value = 0
      DO i_header = 1, SUM(header_recv_counts), 6
         ASSOCIATE (h => header_recv(i_header:i_header + 5))
            values(h(3):h(3) + h(4) - 1, h(5) - first_col + 1:h(5) - first_col + h(6), h(2), h(1)) = &
               RESHAPE(value_recv(i_value + 1:i_value + h(4)*h(6)), [h(4), h(6)])
            i_value = i_value + h(4)*h(6)
         END ASSOCIATE
      END DO
      DEALLOCATE (col_owner, header_counts, header_displs, header_recv, header_recv_counts, &
                  header_recv_displs, value_counts, value_displs, value_recv, value_recv_counts, &
                  value_recv_displs)

      CALL timestop(handle)

   END SUBROUTINE gamma_corr_image_columns

! **************************************************************************************************
!> \brief Count or pack one dense AO-image piece for the owners of its columns.
!> \param piece block values, rows varying fastest
!> \param label component, image and first AO row of the piece
!> \param first_col first AO column of the piece
!> \param col_owner rank owning each AO column
!> \param fill pack into the buffers; otherwise only count
!> \param header_counts ...
!> \param value_counts ...
!> \param header_displs ...
!> \param value_displs ...
!> \param header_send ...
!> \param value_send ...
! **************************************************************************************************
   SUBROUTINE pack_image_piece(piece, label, first_col, col_owner, fill, header_counts, value_counts, &
                               header_displs, value_displs, header_send, value_send)
      REAL(dp), INTENT(IN)                               :: piece(:, :)
      INTEGER, INTENT(IN)                                :: label(3), first_col, col_owner(:)
      LOGICAL, INTENT(IN)                                :: fill
      INTEGER, INTENT(INOUT)                             :: header_counts(0:), value_counts(0:)
      INTEGER, INTENT(IN)                                :: header_displs(0:), value_displs(0:)
      INTEGER, ALLOCATABLE, INTENT(INOUT)                :: header_send(:)
      REAL(dp), ALLOCATABLE, INTENT(INOUT)               :: value_send(:)

      INTEGER                                            :: i_first, n_cols, n_rows, owner

      n_rows = SIZE(piece, 1)
      i_first = 1
      DO WHILE (i_first <= SIZE(piece, 2))
         owner = col_owner(first_col + i_first - 1)
         n_cols = 1
         DO WHILE (i_first + n_cols <= SIZE(piece, 2))
            IF (col_owner(first_col + i_first + n_cols - 1) /= owner) EXIT
            n_cols = n_cols + 1
         END DO
         IF (fill) THEN
            header_send(header_displs(owner) + header_counts(owner) + 1: &
                        header_displs(owner) + header_counts(owner) + 6) = &
               [label, n_rows, first_col + i_first - 1, n_cols]
            value_send(value_displs(owner) + value_counts(owner) + 1: &
                       value_displs(owner) + value_counts(owner) + n_rows*n_cols) = &
               RESHAPE(piece(:, i_first:i_first + n_cols - 1), [n_rows*n_cols])
         END IF
         header_counts(owner) = header_counts(owner) + 6
         value_counts(owner) = value_counts(owner) + n_rows*n_cols
         i_first = i_first + n_cols
      END DO
   END SUBROUTINE pack_image_piece

! **************************************************************************************************
!> \brief Head P_cd(τ) of χ(q → 0) from a dense Γ-centred k mesh.
!>        On the k mesh of GW the interband transitions near the band edges are few and far apart,
!>        and
!>        ε⁻¹_00(ω) built from them has spurious poles between them (zeros of ε_00 between two
!>        isolated
!>        transitions). They enter Σ^c of the band edges through the Γ correction and split its
!>        quasiparticle solution. H(k), S(k) and the moments are exact Bloch sums of the AO images,
!>        so the
!>        head is computed here on a mesh fine enough to resolve the onset of the transitions:
!>        P_cd(τ) = Σ_kia f_k conjg(g_ia,c) g_ia,d exp[-(ε_a - ε_i)τ], g_ia,c = -i
!>        d_ia,c/sqrt(volume),
!>        f_k = spin_degeneracy/N_k; the frozen core bands are left out, as in χ(iτ).
!> \param bs_env ...
!> \param s_cols S(R), owned AO columns
!> \param h_cols H(R) per spin, owned AO columns
!> \param d_cols position-operator images per direction, owned AO columns
!> \param index_to_cell ...
!> \param cell_cartesian ...
!> \param n_ao ...
!> \param head_tau P_cd(τ)
! **************************************************************************************************
   SUBROUTINE dense_k_mesh_chi_head(bs_env, s_cols, h_cols, d_cols, index_to_cell, cell_cartesian, &
                                    n_ao, head_tau)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: s_cols(:, :, :, :), h_cols(:, :, :, :), &
                                                            d_cols(:, :, :, :)
      INTEGER, INTENT(IN)                                :: index_to_cell(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: cell_cartesian(:, :)
      INTEGER, INTENT(IN)                                :: n_ao
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: head_tau(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'dense_k_mesh_chi_head'
      INTEGER, PARAMETER                                 :: n_mesh = 24

      COMPLEX(KIND=dp), ALLOCATABLE                      :: coeff(:, :, :, :), g(:, :, :), &
                                                            operators_k(:, :, :, :)
      INTEGER :: c, d, first_k, first_of_rank, handle, i, i_k, i_local, i_spin, ib, j, n_batch, &
         n_frozen, n_k, n_of_rank, n_spin, n_time, n_virt, nocc, t
      INTEGER, ALLOCATABLE                               :: n_mo(:)
      REAL(KIND=dp)                                      :: energy_diff, f_k, time_weight
      REAL(KIND=dp), ALLOCATABLE                         :: eigenvalues(:, :, :), xk(:, :)
      TYPE(mp_para_env_type), POINTER                    :: para_env

! number of k points per direction of the mesh of the head

      CALL timeset(routineN, handle)

      para_env => bs_env%para_env
      n_spin = bs_env%n_spin
      n_time = bs_env%num_time_freq_points
      n_frozen = bs_env%n_frozen_core_bands
      n_k = n_mesh**3
      f_k = bs_env%spin_degeneracy/REAL(n_k, dp)
      IF (bs_env%unit_nr > 0) THEN
         WRITE (bs_env%unit_nr, '(T2,A,T71,I3,A,I3,A,I3)') &
            'k mesh of the head of ε for the Γ-point correction of W:', n_mesh, ' x', n_mesh, &
            ' x', n_mesh
      END IF

      ALLOCATE (head_tau(3, 3, n_time), SOURCE=z_zero)
      ALLOCATE (xk(3, k_points_per_batch(bs_env, n_ao)))
      DO first_k = 1, n_k, SIZE(xk, 2)
         n_batch = MIN(SIZE(xk, 2), n_k - first_k + 1)
         DO ib = 1, n_batch
            i_k = first_k + ib - 2
            xk(:, ib) = REAL([i_k/(n_mesh*n_mesh), MODULO(i_k/n_mesh, n_mesh), &
                              MODULO(i_k, n_mesh)], dp)/REAL(n_mesh, dp)
         END DO
         CALL eigenvectors_and_k_derivatives_of_batch(bs_env, s_cols, h_cols, d_cols, index_to_cell, &
                                                      cell_cartesian, n_ao, xk(:, 1:n_batch), first_of_rank, &
                                                      n_of_rank, operators_k, coeff, eigenvalues, n_mo)
         DO i_local = 1, n_of_rank
         DO i_spin = 1, n_spin
            nocc = bs_env%n_occ(i_spin)
            n_virt = n_mo(i_local) - nocc
            IF (nocc <= n_frozen .OR. n_virt <= 0) CYCLE
            ALLOCATE (g(3, n_virt, n_frozen + 1:nocc))
            CALL band_velocity_matrix(operators_k(:, :, :, i_local), coeff(:, :, i_spin, i_local), &
                                      eigenvalues(:, i_spin, i_local), i_spin, nocc + 1, n_mo(i_local), &
                                      n_frozen + 1, nocc, g)
            DO i = n_frozen + 1, nocc
               DO j = 1, n_virt
                  energy_diff = eigenvalues(nocc + j, i_spin, i_local) - eigenvalues(i, i_spin, i_local)
                  IF (ABS(energy_diff) <= smallest_dipole_energy) THEN
                     g(:, j, i) = z_zero
                  ELSE
                     g(:, j, i) = -g(:, j, i)/(energy_diff*SQRT(bs_env%ri_rs%cell%deth))
                  END IF
               END DO
            END DO
            DO t = 1, n_time
               DO j = 1, n_virt
                  DO i = n_frozen + 1, nocc
                     energy_diff = eigenvalues(nocc + j, i_spin, i_local) - eigenvalues(i, i_spin, i_local)
                     time_weight = f_k*EXP(-energy_diff* &
                                           bs_env%time_frequency_grid%imaginary_time(t))
                     DO d = 1, 3
                        DO c = 1, 3
                           head_tau(c, d, t) = head_tau(c, d, t) + &
                                               time_weight*CONJG(g(c, j, i))*g(d, j, i)
                        END DO
                     END DO
                  END DO
               END DO
            END DO
            DEALLOCATE (g)
         END DO
         END DO
      END DO
      CALL para_env%sum(head_tau)
      DEALLOCATE (xk, operators_k, coeff, eigenvalues, n_mo)

      CALL timestop(handle)

   END SUBROUTINE dense_k_mesh_chi_head

! **************************************************************************************************
!> \brief AO matrices and their k derivatives for a batch of k points: rank r gets the k points
!>        r m + 1, ..., r m + m of the batch, m = ceiling(n_batch/P). H(k), S(k), ∂H/∂k_α, ∂S/∂k_α and
!>        the position-operator moments d_α(k) are exact Bloch sums of the AO images,
!>        ∂X(k)/∂k_α = Σ_R i R_α e^{ikR} X(R), with one GEMM per matrix for the whole batch. The
!>        derivatives and moments of the directions without periodicity are zero.
!> \param bs_env ...
!> \param s_cols S(R), owned AO columns
!> \param h_cols H(R) per spin, owned AO columns
!> \param d_cols position-operator images per direction, owned AO columns
!> \param index_to_cell ...
!> \param cell_cartesian ...
!> \param n_ao ...
!> \param xk k points of the batch in reduced coordinates
!> \param first_of_rank index in the batch of the first k point of this rank
!> \param n_of_rank number of k points of this rank
!> \param operators_k ∂S/∂k_α (1:3), d_α (4:6), ∂H/∂k_α of spin s (3(1+s)+α), S and H per spin
!>        (3(2+n_spin)+1 and following) at the k points of this rank
! **************************************************************************************************
   SUBROUTINE ao_matrices_and_k_derivatives_of_batch(bs_env, s_cols, h_cols, d_cols, index_to_cell, &
                                                     cell_cartesian, n_ao, xk, first_of_rank, n_of_rank, &
                                                     operators_k)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: s_cols(:, :, :, :), h_cols(:, :, :, :), &
                                                            d_cols(:, :, :, :)
      INTEGER, INTENT(IN)                                :: index_to_cell(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: cell_cartesian(:, :)
      INTEGER, INTENT(IN)                                :: n_ao
      REAL(KIND=dp), INTENT(IN)                          :: xk(:, :)
      INTEGER, INTENT(OUT)                               :: first_of_rank, n_of_rank
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(INOUT)       :: operators_k(:, :, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'ao_matrices_and_k_derivatives_of_batch'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: bloch(:, :, :, :), recv_buffer(:)
      INTEGER :: first_col, first_rank_col, handle, i_dir, i_rank, i_s, i_spin, ib, k_per_rank, &
         n_batch, n_col, n_img, n_k_of_rank, n_mat, n_rank_col, n_received, n_spin, periodic(3)
      INTEGER, ALLOCATABLE                               :: recv_counts(:), recv_displs(:), &
                                                            send_counts(:), send_displs(:)
      REAL(KIND=dp), ALLOCATABLE                         :: phase_angle(:, :), phase_cos(:, :), &
                                                            phase_sin(:, :), weight_im(:, :), &
                                                            weight_re(:, :)
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      para_env => bs_env%para_env
      CALL get_cell(cell=bs_env%ri_rs%cell, periodic=periodic)
      n_spin = bs_env%n_spin
      n_img = SIZE(index_to_cell, 2)
      n_batch = SIZE(xk, 2)
      i_s = 3*(2 + n_spin) + 1
      n_mat = i_s + n_spin
      k_per_rank = (n_batch + para_env%num_pe - 1)/para_env%num_pe
      IF (ALLOCATED(operators_k)) THEN
         IF (SIZE(operators_k, 4) < k_per_rank) DEALLOCATE (operators_k)
      END IF
      IF (.NOT. ALLOCATED(operators_k)) ALLOCATE (operators_k(n_ao, n_ao, n_mat, k_per_rank))
      first_of_rank = para_env%mepos*k_per_rank + 1
      n_of_rank = MAX(0, MIN(k_per_rank, n_batch - first_of_rank + 1))
      CALL rows_of_rank(n_ao, para_env%mepos, para_env%num_pe, first_col, n_rows=n_col)
      ALLOCATE (bloch(n_ao, n_col, n_mat, n_batch), SOURCE=z_zero)
      ALLOCATE (phase_angle(n_img, n_batch), phase_cos(n_img, n_batch), phase_sin(n_img, n_batch), &
                weight_re(n_img, n_batch), weight_im(n_img, n_batch), &
                recv_buffer(n_ao*n_ao*n_mat*MAX(1, n_of_rank)), &
                send_counts(0:para_env%num_pe - 1), send_displs(0:para_env%num_pe - 1), &
                recv_counts(0:para_env%num_pe - 1), recv_displs(0:para_env%num_pe - 1))
      phase_angle(:, :) = twopi*MATMUL(TRANSPOSE(REAL(index_to_cell, dp)), xk)
      phase_cos(:, :) = COS(phase_angle)
      phase_sin(:, :) = SIN(phase_angle)
      CALL bloch_sum_columns(s_cols(:, :, :, 1), phase_cos, phase_sin, n_batch, bloch(:, :, i_s, :))
      DO i_spin = 1, n_spin
         CALL bloch_sum_columns(h_cols(:, :, :, i_spin), phase_cos, phase_sin, n_batch, &
                                bloch(:, :, i_s + i_spin, :))
      END DO
      DO i_dir = 1, 3
         IF (periodic(i_dir) == 0) CYCLE
         DO ib = 1, n_batch
            weight_re(:, ib) = -cell_cartesian(i_dir, :)*phase_sin(:, ib)
            weight_im(:, ib) = cell_cartesian(i_dir, :)*phase_cos(:, ib)
         END DO
         CALL bloch_sum_columns(s_cols(:, :, :, 1), weight_re, weight_im, n_batch, bloch(:, :, i_dir, :))
         CALL bloch_sum_columns(d_cols(:, :, :, i_dir), phase_cos, phase_sin, n_batch, &
                                bloch(:, :, 3 + i_dir, :))
         DO i_spin = 1, n_spin
            CALL bloch_sum_columns(h_cols(:, :, :, i_spin), weight_re, weight_im, n_batch, &
                                   bloch(:, :, 3*(1 + i_spin) + i_dir, :))
         END DO
      END DO
      ! transpose the column slices to the owner of each k point
      n_received = 0
      DO i_rank = 0, para_env%num_pe - 1
         n_k_of_rank = MAX(0, MIN(k_per_rank, n_batch - i_rank*k_per_rank))
         send_displs(i_rank) = n_ao*n_col*n_mat*MIN(i_rank*k_per_rank, n_batch)
         send_counts(i_rank) = n_ao*n_col*n_mat*n_k_of_rank
         CALL rows_of_rank(n_ao, i_rank, para_env%num_pe, first_rank_col, n_rows=n_rank_col)
         recv_displs(i_rank) = n_received
         recv_counts(i_rank) = n_ao*n_rank_col*n_mat*n_of_rank
         n_received = n_received + recv_counts(i_rank)
      END DO
      CALL para_env%alltoall(RESHAPE(bloch, [SIZE(bloch)]), send_counts, send_displs, &
                             recv_buffer, recv_counts, recv_displs)
      IF (n_of_rank > 0) THEN
         DO i_rank = 0, para_env%num_pe - 1
            CALL rows_of_rank(n_ao, i_rank, para_env%num_pe, first_rank_col, n_rows=n_rank_col)
            operators_k(:, first_rank_col:first_rank_col + n_rank_col - 1, :, 1:n_of_rank) = &
               RESHAPE(recv_buffer(recv_displs(i_rank) + 1:recv_displs(i_rank) + recv_counts(i_rank)), &
                       [n_ao, n_rank_col, n_mat, n_of_rank])
         END DO
      END IF
      DEALLOCATE (bloch, phase_angle, phase_cos, phase_sin, weight_re, weight_im, recv_buffer, send_counts, &
                  send_displs, recv_counts, recv_displs)

      CALL timestop(handle)

   END SUBROUTINE ao_matrices_and_k_derivatives_of_batch

! **************************************************************************************************
!> \brief Eigenvectors of H(k) and the k derivatives of the AO matrices for a batch of k points
!>        distributed as in ao_matrices_and_k_derivatives_of_batch. The basis is orthogonalized
!>        canonically, X = U s^-1/2 over the overlap eigenvalues above EPS_EIGVAL of the SCF, the
!>        same cut as for the orbitals of the GW k mesh.
!> \param bs_env ...
!> \param s_cols S(R), owned AO columns
!> \param h_cols H(R) per spin, owned AO columns
!> \param d_cols position-operator images per direction, owned AO columns
!> \param index_to_cell ...
!> \param cell_cartesian ...
!> \param n_ao ...
!> \param xk k points of the batch in reduced coordinates, at most k_points_per_batch
!> \param first_of_rank index in the batch of the first k point of this rank
!> \param n_of_rank number of k points of this rank
!> \param operators_k see ao_matrices_and_k_derivatives_of_batch
!> \param coeff eigenvectors of spin s in the columns 1, ..., n_mo of coeff(:, :, s, k)
!> \param eigenvalues ...
!> \param n_mo number of bands per k point
! **************************************************************************************************
   SUBROUTINE eigenvectors_and_k_derivatives_of_batch(bs_env, s_cols, h_cols, d_cols, index_to_cell, &
                                                      cell_cartesian, n_ao, xk, first_of_rank, n_of_rank, &
                                                      operators_k, coeff, eigenvalues, n_mo)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: s_cols(:, :, :, :), h_cols(:, :, :, :), &
                                                            d_cols(:, :, :, :)
      INTEGER, INTENT(IN)                                :: index_to_cell(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: cell_cartesian(:, :)
      INTEGER, INTENT(IN)                                :: n_ao
      REAL(KIND=dp), INTENT(IN)                          :: xk(:, :)
      INTEGER, INTENT(OUT)                               :: first_of_rank, n_of_rank
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(INOUT)       :: operators_k(:, :, :, :), &
                                                            coeff(:, :, :, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(INOUT)          :: eigenvalues(:, :, :)
      INTEGER, ALLOCATABLE, INTENT(INOUT)                :: n_mo(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'eigenvectors_and_k_derivatives_of_batch'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: h_orth(:, :), u_orth(:, :), x_orth(:, :)
      INTEGER                                            :: handle, i, i_k, i_s, i_spin, j, &
                                                            k_per_rank, n_kept
      REAL(KIND=dp), ALLOCATABLE                         :: s_values(:)

      CALL timeset(routineN, handle)

      CALL ao_matrices_and_k_derivatives_of_batch(bs_env, s_cols, h_cols, d_cols, index_to_cell, &
                                                  cell_cartesian, n_ao, xk, first_of_rank, n_of_rank, &
                                                  operators_k)
      k_per_rank = SIZE(operators_k, 4)
      IF (ALLOCATED(n_mo)) THEN
         IF (SIZE(n_mo) < k_per_rank) DEALLOCATE (coeff, eigenvalues, n_mo)
      END IF
      IF (.NOT. ALLOCATED(n_mo)) THEN
         ALLOCATE (coeff(n_ao, n_ao, bs_env%n_spin, k_per_rank), eigenvalues(n_ao, bs_env%n_spin, k_per_rank), &
                   n_mo(k_per_rank))
      END IF
      ! S is the last matrix before the matrices H of the spins
      i_s = 3*(2 + bs_env%n_spin) + 1
      ALLOCATE (u_orth(n_ao, n_ao), s_values(n_ao))
      DO i_k = 1, n_of_rank
         CALL diag_complex(0.5_dp*(operators_k(:, :, i_s, i_k) + &
                                   CONJG(TRANSPOSE(operators_k(:, :, i_s, i_k)))), u_orth, s_values)
         ! the SCF also keeps an eigenvalue equal to the cutoff
         n_kept = COUNT(s_values >= bs_env%eps_eigval_mat_s)
         n_mo(i_k) = MIN(bs_env%n_mo_retained, n_kept)
         ALLOCATE (x_orth(n_ao, n_kept), h_orth(n_kept, n_kept))
         j = 0
         DO i = 1, n_ao
            IF (s_values(i) < bs_env%eps_eigval_mat_s) CYCLE
            j = j + 1
            x_orth(:, j) = u_orth(:, i)/SQRT(s_values(i))
         END DO
         DO i_spin = 1, bs_env%n_spin
            CALL project_operator_on_bands(operators_k(:, :, i_s + i_spin, i_k), x_orth, x_orth, h_orth)
            h_orth(:, :) = 0.5_dp*(h_orth + CONJG(TRANSPOSE(h_orth)))
            CALL diag_complex(h_orth, u_orth(1:n_kept, 1:n_kept), eigenvalues(1:n_kept, i_spin, i_k))
            CALL zgemm('N', 'N', n_ao, n_kept, n_kept, z_one, x_orth, n_ao, u_orth, n_ao, &
                       z_zero, coeff(:, :, i_spin, i_k), n_ao)
         END DO
         DEALLOCATE (x_orth, h_orth)
      END DO
      DEALLOCATE (u_orth, s_values)

      CALL timestop(handle)

   END SUBROUTINE eigenvectors_and_k_derivatives_of_batch

! **************************************************************************************************
!> \brief Number of k points of a batch of eigenvectors_and_k_derivatives_of_batch: up to
!>        max_k_per_rank per rank, such that the AO matrices of the k points of a rank take at most
!>        about max_bytes_per_rank.
!> \param bs_env ...
!> \param n_ao ...
!> \return ...
! **************************************************************************************************
   FUNCTION k_points_per_batch(bs_env, n_ao) RESULT(n_batch)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: n_ao
      INTEGER                                            :: n_batch

      INTEGER, PARAMETER                                 :: max_k_per_rank = 32
      REAL(KIND=dp), PARAMETER                           :: max_bytes_per_rank = 2.0E8_dp

      INTEGER                                            :: n_mat

      n_mat = 3*(2 + bs_env%n_spin) + 1 + bs_env%n_spin
      n_batch = bs_env%para_env%num_pe* &
                MAX(1, MIN(max_k_per_rank, INT(max_bytes_per_rank/(complex_bytes*REAL(n_ao, dp)**2*n_mat))))

   END FUNCTION k_points_per_batch

! **************************************************************************************************
!> \brief Head of χ(q → 0) of the pairs with a band near the Fermi level at the electronic
!>        temperature (3D) and the Thomas-Fermi wave vector. On the k mesh of GW the Fermi surface of
!>        a semimetal or a metal is hit by a few k points only, and the free-carrier screening jumps
!>        with the k mesh. H(k), S(k) and their k derivatives are exact Bloch sums of the AO images,
!>        so every pair (n,m) in which n or m is a band of the Fermi window n_lo..n_hi (the bands
!>        within 2 E_w + 10 k_BT of μ, E_w = max(15 k_BT, 0.5 eV)) is summed here on an adaptive k mesh:
!>        cubes of a uniform mesh of spacing 0.1 bohr⁻¹ are split into 8 cubes where a band near μ
!>        or the energy difference of a pair across μ changes by more than k_BT/2 or half the
!>        difference within the cube (adaptive_k_cubes_to_split). Within a cube the energies are
!>        extrapolated linearly with the band velocities to up to 16 x 16 x 16
!>        sub-cubes (sub_cubes_per_edge), so a band near μ splits its cube only where the part of its change
!>        that is not linear, or the coupling to a band within k_BT, exceeds k_BT/2. μ, one for
!>        both spins, gives the number of electrons on the adaptive mesh and is used in all of G₀W₀.
!>        With Δ = ε_m - ε_n, U_nm = P_nm + i Δ D_nm,
!>        P^a_nm = <m|∂H/∂k_a - ε_m ∂S/∂k_a|n>, D^a_nm = <m|d_a|n>, derived here from the
!>        Adler-Wiser head to order q²:
!>
!>          ω > 0:  Π_ab = s/V Σ_k Σ_nm U^a*_nm U^b_nm (f_n - f_m)/(Δ (Δ² + ω²)),
!>                  with the Drude limit (-∂f/∂ε) v_a v_b/ω² for n = m,
!>          ω = 0:  Π_ab = s/V Σ_k Σ_{n≠m} U^a*_nm U^b_nm/Δ² [(f_n - f_m)/Δ + ∂f_n/∂ε].
!>
!>        The second term at ω = 0 is the reduction of the overlap |<n,k+q|n,k>|² by all other bands
!>        m. In a metal the two terms at ω = 0 are large and nearly cancel, so both are summed with
!>        the same weights. For nearly degenerate bands they give f'''(ε̄)/6 + f⁽⁵⁾(ε̄) Δ²/240 per pair,
!>        ε̄ = (ε_n + ε_m)/2. A pair is summed on the adaptive mesh with the share
!>        1 - (1 - s_nk)(1 - s_mk) of the cell of its GW k point k (fine_mesh_share_of_bands) and with
!>        the rest, (1 - s_nk)(1 - s_mk), at the GW k point k itself, both with the kernels above.
!>        Pairs far from μ are thus taken from the same k mesh as the wings and χ(q): their k mesh
!>        errors cancel in the band gap, those of two k meshes do not. The intraband term (n = m) and
!>        the pairs of bands degenerate at the GW k point are taken from the adaptive mesh alone;
!>        beyond the Drude limit the intraband term is left out.
!> \param bs_env ...
!> \param s_cols S(R), owned AO columns
!> \param h_cols H(R) per spin, owned AO columns
!> \param d_cols position-operator images per direction, owned AO columns
!> \param index_to_cell ...
!> \param cell_cartesian ...
!> \param n_ao ...
!> \param kpoints k mesh of GW
!> \param eigenvalues ε_nk of the k mesh of GW
!> \param volume ...
!> \param window_head Π_ab at the frequencies ω_j
!> \param thomas_fermi_k2 k² = 4π s/V Σ_k Σ_n (-∂f_nk/∂ε) on the adaptive k mesh
!> \param drude D = s/V Σ_k Σ_n (-∂f_nk/∂ε) v v^T on the adaptive k mesh
!> \param chemical_potential μ per spin on the adaptive k mesh
! **************************************************************************************************
   SUBROUTINE fermi_window_head_on_adaptive_k_mesh(bs_env, s_cols, h_cols, d_cols, index_to_cell, &
                                                   cell_cartesian, n_ao, kpoints, eigenvalues, volume, &
                                                   window_head, thomas_fermi_k2, drude, chemical_potential)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: s_cols(:, :, :, :), h_cols(:, :, :, :), &
                                                            d_cols(:, :, :, :)
      INTEGER, INTENT(IN)                                :: index_to_cell(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: cell_cartesian(:, :)
      INTEGER, INTENT(IN)                                :: n_ao
      TYPE(kpoint_type), INTENT(IN), POINTER             :: kpoints
      REAL(KIND=dp), INTENT(IN)                          :: eigenvalues(:, :, :), volume
      COMPLEX(KIND=dp), INTENT(OUT)                      :: window_head(:, :, :)
      REAL(KIND=dp), INTENT(OUT)                         :: thomas_fermi_k2, drude(3, 3), &
                                                            chemical_potential(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'fermi_window_head_on_adaptive_k_mesh'
      INTEGER, PARAMETER                                 :: cubes_per_cell = 2, &
                                                            max_k_points = 2000000
      REAL(KIND=dp), PARAMETER :: band_margin_ev = 1.0_dp, integral_tolerance = 2.0E-2_dp, &
         max_occupation_change = 1.0E-1_dp, mesh_spacing = 0.1_dp, min_window_ev = 0.5_dp, &
         negligible_drude = 1.0E-3_dp, negligible_occupation_change = 1.0E-3_dp, &
         occupation_reach = 10.0_dp, occupation_tolerance = 6.0E-2_dp, window_per_kT = 15.0_dp

      INTEGER                                            :: handle, i_child, i_cube, i_k, i_new, &
                                                            i_spin, j_w, n, n_cubes, n_hi, &
                                                            n_level0, n_lo, n_new, n_per_cell, &
                                                            n_spin, previous_level
      INTEGER, ALLOCATABLE :: cube_edge(:), cube_k(:), cube_level(:), cube_parent(:), &
         grown_level(:), grown_parent(:), level0_neighbour(:, :)
      INTEGER, DIMENSION(3)                              :: corner, grid, mesh
      LOGICAL                                            :: steady, too_many_k_points, &
                                                            window_too_narrow
      LOGICAL, ALLOCATABLE                               :: cube_active(:), grown_active(:), split(:)
      REAL(KIND=dp) :: b_cart(3, 3), band_margin, band_reach, e_window, electron_count, &
         fermi_carriers, fermi_drude(3, 3), grid_shift(3), gw_mesh_electrons, h_inv(3, 3), &
         half_diagonal, kT, plasma_frequency, previous_carriers, previous_drude(3, 3), &
         previous_mu, unresolved_weight
      REAL(KIND=dp), ALLOCATABLE :: cell_occupation(:, :, :), cube_weight(:), cube_x(:, :), &
         eps(:, :, :), grown_x(:, :), mu(:), mu_scf(:), previous_occupation(:, :, :), &
         vel(:, :, :, :), vnorm(:, :, :)

! cubes_per_cell: the level-0 cubes per point of the mesh of G in Σ and direction are a multiple of this
! even number, so these k points, which include the GW k points, lie on cube corners; a cube centred
! on a GW k point at a band extremum (zero velocity) extrapolates a flat band over its whole cell and misses a pocket
! integral_tolerance: relative change of k² and D from one level to the next that counts as steady;
! the finer level is used, whose error is smaller than this change when the levels converge,
! occupation_tolerance: the same for the occupations f of each band and spin averaged over the cells of
! the GW k points, root mean square change over the cells, (Σ_k (δf)²/Σ_k f (1 - f))^1/2. A band that
! is empty or full but for rounding has a change below negligible_occupation_change,
! max_occupation_change: largest change of the occupation of one band in one cell; without it, a cell
! with a small pocket would be lost in the mean over many cells. The absolute change counts: G has the
! occupation of a cell with the weight 1/N_k,
! negligible_drude: a smaller element D_aa/tr D is checked against this fraction of tr D,
! E_w = max(window_per_kT k_BT, min_window_ev)

      CALL timeset(routineN, handle)

      n_spin = bs_env%n_spin
      kT = bs_env%temperature
      e_window = MAX(window_per_kT*kT, min_window_ev/evolt)
      ! bands that may pair with a band within the window are at most 2 E_w + 10 k_BT from μ on the
      ! adaptive mesh; on the GW k mesh they are taken up to 1 eV further away
      band_reach = 2.0_dp*e_window + occupation_reach*kT

      ALLOCATE (mu(n_spin), mu_scf(n_spin))
      electron_count = REAL(SUM(bs_env%n_electron(1:n_spin)), dp)/bs_env%spin_degeneracy
      mu_scf(:) = bs_env%e_fermi(1:n_spin)
      band_margin = band_margin_ev/evolt

      ! level 0: midpoints of the cubes of a uniform mesh, b_i in the columns of b_cart; the mesh is a
      ! multiple of cubes_per_cell times the mesh of G in Σ and shifted with the GW k mesh, so that every
      ! cube lies in the cell of one point of each mesh (cell_averaged_band_and_pair_weights)
      CALL get_cell(cell=bs_env%ri_rs%cell, h_inv=h_inv)
      b_cart(:, :) = twopi*TRANSPOSE(h_inv)
      grid(:) = kpoints%nkp_grid
      CPASSERT(kpoints%nkp == PRODUCT(grid))
      DO n = 1, 3
         n_per_cell = cubes_per_cell*bs_env%kpoints_sigma_mesh%nkp_grid(n)
         mesh(n) = n_per_cell*MAX(1, CEILING(NORM2(b_cart(:, n))/(mesh_spacing*n_per_cell)))
      END DO
      grid_shift(:) = kpoints%xkp(:, 1)*grid - ANINT(kpoints%xkp(:, 1)*grid)
      ! the four diagonals of a cube: (1,1,1), (-1,1,1), (1,-1,1), (1,1,-1)
      half_diagonal = 0.0_dp
      DO i_child = 0, 3
         corner(:) = 1
         corner(MAX(i_child, 1)) = MERGE(-1, 1, i_child > 0)
         half_diagonal = MAX(half_diagonal, NORM2(MATMUL(b_cart, REAL(corner, dp)/REAL(2*mesh, dp))))
      END DO

      ! bands n_lo, ..., n_hi come within band_reach + band_margin of μ on the GW k mesh; the bands
      ! below are occupied. When a band outside comes within band_reach of μ on the adaptive k mesh,
      ! band_margin is doubled and the adaptive k mesh is built again.
      window: DO
         n_lo = bs_env%n_mo_retained + 1
         n_hi = 0
         DO i_spin = 1, n_spin
            DO n = bs_env%n_frozen_core_bands + 1, bs_env%n_mo_retained
               IF (MAXVAL(eigenvalues(n, 1:kpoints%nkp, i_spin)) > &
                   mu_scf(i_spin) - band_reach - band_margin .AND. &
                   MINVAL(eigenvalues(n, 1:kpoints%nkp, i_spin)) < &
                   mu_scf(i_spin) + band_reach + band_margin) THEN
                  n_lo = MIN(n_lo, n)
                  n_hi = MAX(n_hi, n)
               END IF
            END DO
         END DO
         CPASSERT(n_lo <= n_hi)
         mu(:) = mu_scf

         CALL half_of_level0_cubes(grid, grid_shift, mesh, cube_x, level0_neighbour)
         n_level0 = SIZE(cube_x, 2)
         n_cubes = n_level0
         ALLOCATE (cube_level(n_cubes), cube_parent(n_cubes), cube_active(n_cubes))
         cube_level(:) = 0
         cube_parent(:) = 0
         cube_active(:) = .TRUE.
         CALL band_energies_and_velocities_at_k_points(bs_env, s_cols, h_cols, d_cols, index_to_cell, &
                                                       cell_cartesian, n_ao, cube_x, n_lo, n_hi, mu_scf, &
                                                       band_reach, eps, vel, vnorm, window_too_narrow)
         IF (bs_env%unit_nr > 0) THEN
            WRITE (bs_env%unit_nr, '(T2,A,T68,I3,A,I3,A,I3)') &
               'Γ-point correction: k mesh of the Fermi window, level 0:', mesh(1), ' x', mesh(2), &
               ' x', mesh(3)
            FLUSH (bs_env%unit_nr)
         END IF

         ! level by level: update μ, then split the cubes at μ until no cube has to be split. Once k², D
         ! and the occupations of all bands in all cells of the GW k mesh are steady from one level to
         ! the next, only cubes that may hide a pocket are split: over a large Fermi surface the errors
         ! of the single cubes average out. Splits that only follow a change of μ do not reach a new
         ! level and are not compared.
         too_many_k_points = .FALSE.
         steady = .FALSE.
         previous_level = 0
         DO
            IF (window_too_narrow) EXIT
            IF (ALLOCATED(cube_weight)) DEALLOCATE (cube_k, cube_weight)
            ALLOCATE (cube_k(n_cubes), cube_weight(n_cubes))
            cube_k(:) = k_points_with_cells_around(kpoints, cube_x)
            cube_weight(:) = 1.0_dp/(REAL(n_level0, dp)*parts_of_split_cube**cube_level(:))
            ! the sub-cubes are chosen for the bands near μ: again when μ changes by more than k_BT. Their
            ! number per cube never decreases, so the loop ends.
            IF (ALLOCATED(cube_edge)) DEALLOCATE (cube_edge)
            ALLOCATE (cube_edge(n_cubes), SOURCE=min_sub_cubes_per_edge)
            DO
               previous_mu = mu(1)
               cube_edge(:) = MAX(cube_edge, sub_cubes_per_edge(cube_level, cube_active, eps, vel, vnorm, &
                                                                half_diagonal, kT, occupation_reach, mu))
               CALL chemical_potential_and_fermi_surface_integrals( &
                  bs_env%para_env, cube_active, cube_level, cube_edge, cube_weight, cube_k, eps, vel, mesh, b_cart, &
                  n_lo - 1, bs_env%ri_rs_kp%index_of_minus_q(1:kpoints%nkp), kT, electron_count, e_window, &
                  mu, cell_occupation, fermi_carriers, fermi_drude)
               IF (ABS(mu(1) - previous_mu) <= kT) EXIT
            END DO
            IF (MAXVAL(cube_level) > previous_level) THEN
               steady = ABS(fermi_carriers - previous_carriers) <= integral_tolerance*fermi_carriers .AND. &
                        MAXVAL(ABS(cell_occupation - previous_occupation)) <= max_occupation_change .AND. &
                        ALL(SUM((cell_occupation - previous_occupation)**2, 2) <= &
                            occupation_tolerance**2*SUM(cell_occupation*(1.0_dp - cell_occupation), 2) + &
                            negligible_occupation_change**2)
               DO n = 1, 3
                  steady = steady .AND. ABS(fermi_drude(n, n) - previous_drude(n, n)) <= integral_tolerance* &
                           MAX(fermi_drude(n, n), negligible_drude*(fermi_drude(1, 1) + fermi_drude(2, 2) + &
                                                                    fermi_drude(3, 3)))
               END DO
            END IF
            previous_level = MAXVAL(cube_level)
            CALL MOVE_ALLOC(cell_occupation, previous_occupation)
            previous_carriers = fermi_carriers
            previous_drude(:, :) = fermi_drude
            CALL adaptive_k_cubes_to_split(cube_x, cube_level, cube_edge, cube_parent, cube_active, eps, vel, &
                                           vnorm, level0_neighbour, mesh, b_cart, half_diagonal, kT, e_window, &
                                           occupation_reach, mu, steady, split, unresolved_weight)
            n_new = NINT(parts_of_split_cube)*COUNT(split)
            IF (n_new == 0) EXIT
            IF (n_cubes + n_new > max_k_points) THEN
               too_many_k_points = .TRUE.
               EXIT
            END IF
            ! append the 8 parts of the split cubes
            ALLOCATE (grown_x(3, n_cubes + n_new), grown_level(n_cubes + n_new), grown_parent(n_cubes + n_new), &
                      grown_active(n_cubes + n_new))
            grown_x(:, 1:n_cubes) = cube_x(:, :)
            grown_level(1:n_cubes) = cube_level(:)
            grown_parent(1:n_cubes) = cube_parent(:)
            grown_active(1:n_cubes) = cube_active(:) .AND. .NOT. split(:)
            grown_active(n_cubes + 1:) = .TRUE.
            i_new = n_cubes
            DO i_cube = 1, n_cubes
               IF (.NOT. split(i_cube)) CYCLE
               DO i_child = 0, 7
                  i_new = i_new + 1
                  corner(:) = 2*[i_child/4, MODULO(i_child/2, 2), MODULO(i_child, 2)] - 1
                  grown_x(:, i_new) = cube_x(:, i_cube) + REAL(corner, dp)/ &
                                      (4.0_dp*REAL(mesh, dp)*2.0_dp**cube_level(i_cube))
                  grown_level(i_new) = cube_level(i_cube) + 1
                  grown_parent(i_new) = i_cube
               END DO
            END DO
            CALL MOVE_ALLOC(grown_x, cube_x)
            CALL MOVE_ALLOC(grown_level, cube_level)
            CALL MOVE_ALLOC(grown_parent, cube_parent)
            CALL MOVE_ALLOC(grown_active, cube_active)
            n_cubes = n_cubes + n_new
            CALL band_energies_and_velocities_at_k_points(bs_env, s_cols, h_cols, d_cols, index_to_cell, &
                                                          cell_cartesian, n_ao, cube_x, n_lo, n_hi, mu_scf, &
                                                          band_reach, eps, vel, vnorm, window_too_narrow)
            IF (window_too_narrow) EXIT
            IF (bs_env%unit_nr > 0) THEN
               WRITE (bs_env%unit_nr, '(T2,A,I3,T71,I10)') &
                  'Γ-point correction: Fermi-window k points up to level', MAXVAL(cube_level), &
                  COUNT(cube_active)
               FLUSH (bs_env%unit_nr)
            END IF
         END DO
         IF (ALLOCATED(previous_occupation)) DEALLOCATE (previous_occupation)
         IF (.NOT. window_too_narrow) EXIT window
         IF (ALLOCATED(cube_weight)) DEALLOCATE (cube_k, cube_weight)
         DEALLOCATE (cube_x, cube_level, cube_parent, cube_active, eps, vel, vnorm)
         band_margin = 2.0_dp*band_margin
      END DO window
      IF (too_many_k_points) THEN
         CALL cp_warn(__LOCATION__, "The adaptive k mesh of the Fermi window reached "// &
                      TRIM(cp_to_string(max_k_points))//" k points; the head of the Γ-point "// &
                      "correction of W is not converged in the k mesh.")
      END IF
      IF (unresolved_weight > 0.0_dp) THEN
         CALL cp_warn(__LOCATION__, "A fraction of "//TRIM(cp_to_string(unresolved_weight))// &
                      " of the Brillouin zone is not resolved at the finest level of the adaptive "// &
                      "k mesh of the Fermi window.")
      END IF

      CALL band_weights_averaged_over_k_cells( &
         bs_env, s_cols, h_cols, d_cols, index_to_cell, cell_cartesian, n_ao, kpoints, eigenvalues, cube_active, &
         cube_x, cube_level, cube_edge, cube_weight, eps, vel, mesh, b_cart, n_lo, n_hi, mu, volume, &
         bs_env%gwkp_env%cell_averaged_band_weights, bs_env%gwkp_env%cell_averaged_pair_weights, window_head)
      ! G in Σ on a finer mesh than in χ: averages over the smaller cells
      IF (bs_env%kpoints_sigma_mesh%nkp > kpoints%nkp) THEN
         CALL band_weights_averaged_over_k_cells( &
            bs_env, s_cols, h_cols, d_cols, index_to_cell, cell_cartesian, n_ao, bs_env%kpoints_sigma_mesh, &
            bs_env%eigenval_scf(:, 1:bs_env%kpoints_sigma_mesh%nkp, :), cube_active, cube_x, cube_level, &
            cube_edge, cube_weight, eps, vel, mesh, b_cart, n_lo, n_hi, mu, volume, &
            bs_env%gwkp_env%sigma_mesh_band_weights)
      END IF
      ! intraband terms: Thomas-Fermi term at ω = 0, Drude limit at ω > 0
      thomas_fermi_k2 = fourpi*bs_env%spin_degeneracy*fermi_carriers/volume
      drude(:, :) = bs_env%spin_degeneracy*fermi_drude/volume
      DO j_w = 1, SIZE(window_head, 3)
         IF (bs_env%time_frequency_grid%frequency(j_w) > 0.0_dp) window_head(:, :, j_w) = &
            window_head(:, :, j_w) + drude/bs_env%time_frequency_grid%frequency(j_w)**2
      END DO
      plasma_frequency = SQRT(fourpi*(drude(1, 1) + drude(2, 2) + drude(3, 3))/3.0_dp)
      ! electrons on the GW k mesh at μ, a measure of its k sampling error of the Fermi surface
      gw_mesh_electrons = 0.0_dp
      DO i_spin = 1, n_spin
         DO i_k = 1, kpoints%nkp
            gw_mesh_electrons = gw_mesh_electrons + kpoints%wkp(i_k)* &
                                SUM(orbital_occupation(eigenvalues(1:bs_env%n_mo_retained, i_k, i_spin) &
                                                       - mu(i_spin), kT))
         END DO
      END DO
      IF (bs_env%unit_nr > 0) THEN
         WRITE (bs_env%unit_nr, '(T2,A,T61,I20)') &
            'Γ-point correction: k points of the Fermi window', COUNT(cube_active)
         WRITE (bs_env%unit_nr, '(T2,A,T61,F20.3)') &
            'Γ-point correction: μ shift, Fermi window - SCF (meV)', 1000.0_dp*(mu(1) - mu_scf(1))*evolt
         WRITE (bs_env%unit_nr, '(T2,A,T61,F20.6)') &
            'Γ-point correction: electrons on the GW k mesh minus N', &
            bs_env%spin_degeneracy*(gw_mesh_electrons - electron_count)
         WRITE (bs_env%unit_nr, '(T2,A,T61,F20.6)') &
            'Γ-point correction: Thomas-Fermi wave vector (1/Å)', SQRT(thomas_fermi_k2)/angstrom
         WRITE (bs_env%unit_nr, '(T2,A,T61,F20.6)') 'Γ-point correction: plasma frequency (eV)', &
            plasma_frequency*evolt
      END IF
      chemical_potential(:) = mu
      IF (ALLOCATED(cell_occupation)) DEALLOCATE (cell_occupation)
      DEALLOCATE (eps, cube_active, cube_edge, cube_k, cube_level, cube_parent, cube_weight, cube_x, &
                  level0_neighbour, mu, mu_scf, split, vel, vnorm)

      CALL timestop(handle)

   END SUBROUTINE fermi_window_head_on_adaptive_k_mesh

! **************************************************************************************************
!> \brief Band weights of G(iτ) near μ, averaged over the cells of a k mesh with the cubes of the
!>        adaptive k mesh. For the GW k mesh also the weights of the pairs of bands and the head
!>        of χ(q → 0) from the pairs of the Fermi window.
!> \param bs_env ...
!> \param s_cols ...
!> \param h_cols ...
!> \param d_cols ...
!> \param index_to_cell ...
!> \param cell_cartesian ...
!> \param n_ao ...
!> \param kpoints k mesh whose first points are the GW k points
!> \param eigenvalues ε_nk of this k mesh
!> \param cube_active cubes of the adaptive k mesh in use
!> \param cube_x centres of the cubes in reduced coordinates
!> \param cube_level ...
!> \param cube_edge sub_cubes_per_edge
!> \param cube_weight ...
!> \param eps ...
!> \param vel ...
!> \param mesh level-0 mesh
!> \param b_cart reciprocal lattice vectors in the columns
!> \param n_lo ...
!> \param n_hi ...
!> \param mu ...
!> \param volume ...
!> \param weights cell_averaged_band_and_pair_weights
!> \param pair_weights cell_averaged_band_and_pair_weights
!> \param window_head window_head_and_band_characters
! **************************************************************************************************
   SUBROUTINE band_weights_averaged_over_k_cells(bs_env, s_cols, h_cols, d_cols, index_to_cell, cell_cartesian, &
                                                 n_ao, kpoints, eigenvalues, cube_active, cube_x, cube_level, &
                                                 cube_edge, cube_weight, eps, vel, mesh, b_cart, n_lo, n_hi, mu, &
                                                 volume, weights, pair_weights, window_head)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: s_cols(:, :, :, :), h_cols(:, :, :, :), &
                                                            d_cols(:, :, :, :)
      INTEGER, INTENT(IN)                                :: index_to_cell(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: cell_cartesian(:, :)
      INTEGER, INTENT(IN)                                :: n_ao
      TYPE(kpoint_type), INTENT(IN), POINTER             :: kpoints
      REAL(KIND=dp), INTENT(IN)                          :: eigenvalues(:, :, :)
      LOGICAL, INTENT(IN)                                :: cube_active(:)
      REAL(KIND=dp), INTENT(IN)                          :: cube_x(:, :)
      INTEGER, INTENT(IN)                                :: cube_level(:), cube_edge(:)
      REAL(KIND=dp), INTENT(IN)                          :: cube_weight(:), eps(:, :, :), &
                                                            vel(:, :, :, :)
      INTEGER, INTENT(IN)                                :: mesh(3)
      REAL(KIND=dp), INTENT(IN)                          :: b_cart(3, 3)
      INTEGER, INTENT(IN)                                :: n_lo, n_hi
      REAL(KIND=dp), INTENT(IN)                          :: mu(:), volume
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: weights(:, :, :, :, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT), OPTIONAL  :: pair_weights(:, :, :, :, :)
      COMPLEX(KIND=dp), INTENT(OUT), OPTIONAL            :: window_head(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'band_weights_averaged_over_k_cells'

      INTEGER                                            :: handle, i_spin
      INTEGER, ALLOCATABLE                               :: cube_k(:), first_equivalent_k(:), &
                                                            own_cubes(:)
      REAL(KIND=dp), ALLOCATABLE                         :: band_character(:, :, :, :), &
                                                            fine_mesh_share(:, :, :)

      CALL timeset(routineN, handle)

      ALLOCATE (cube_k, SOURCE=k_points_with_cells_around(kpoints, cube_x))
      ALLOCATE (first_equivalent_k, SOURCE=first_equivalent_k_points( &
                eigenvalues(n_lo:n_hi, :, :), bs_env%gwkp_env%symmetry_orbit_of_k(1:kpoints%nkp), &
                k_points_with_cells_around(kpoints, -kpoints%xkp(:, 1:kpoints%nkp))))
      IF (ALLOCATED(bs_env%gwkp_env%degenerate_group_end)) DEALLOCATE (bs_env%gwkp_env%degenerate_group_end)
      ALLOCATE (bs_env%gwkp_env%degenerate_group_end(n_hi - n_lo + 1, kpoints%nkp, bs_env%n_spin))
      DO i_spin = 1, bs_env%n_spin
         bs_env%gwkp_env%degenerate_group_end(:, :, i_spin) = &
            last_bands_of_degenerate_groups(eigenvalues(n_lo:n_hi, :, i_spin), first_equivalent_k)
      END DO
      CALL fine_mesh_share_of_bands(cube_active, cube_level, cube_k, eps, vel, mesh, b_cart, &
                                    eigenvalues(n_lo:n_hi, :, :), first_equivalent_k, &
                                    bs_env%gwkp_env%degenerate_group_end, bs_env%temperature, mu, n_lo, &
                                    fine_mesh_share)
      CALL window_head_and_band_characters(bs_env, s_cols, h_cols, d_cols, index_to_cell, cell_cartesian, &
                                           n_ao, kpoints, cube_active, cube_x, cube_level, cube_edge, &
                                           cube_weight, cube_k, mesh, b_cart, fine_mesh_share, n_lo, n_hi, mu, &
                                           volume, own_cubes, band_character, window_head)
      CALL cell_averaged_band_and_pair_weights(bs_env, kpoints, eigenvalues, own_cubes, band_character, &
                                               cube_level, cube_edge, cube_weight, cube_k, eps, vel, mesh, &
                                               b_cart, fine_mesh_share, first_equivalent_k, n_lo, n_hi, mu, &
                                               weights, pair_weights)
      DEALLOCATE (band_character, cube_k, fine_mesh_share, first_equivalent_k, own_cubes)

      CALL timestop(handle)

   END SUBROUTINE band_weights_averaged_over_k_cells

! **************************************************************************************************
!> \brief Level-0 cubes of the adaptive k mesh, one of each pair of cubes at k and -k. By time
!>        reversal ε_n(-k) = ε_n(k), and |<m|∂/∂k|n>|² and the band characters are the same at both, so
!>        one of them has the weight of both. No cube centre equals its -k: the sum of their indices
!>        is odd (origin) and the mesh even.
!> \param grid GW k mesh
!> \param grid_shift shift of the GW k mesh in units of its spacing, 0 or 1/2
!> \param mesh level-0 mesh
!> \param cube_x centres of the cubes in reduced coordinates
!> \param neighbour the six neighbours along ± b_1, ± b_2, ± b_3 of each cube, or the cube at -k that
!>        represents the neighbour
! **************************************************************************************************
   SUBROUTINE half_of_level0_cubes(grid, grid_shift, mesh, cube_x, neighbour)
      INTEGER, INTENT(IN)                                :: grid(3)
      REAL(KIND=dp), INTENT(IN)                          :: grid_shift(3)
      INTEGER, INTENT(IN)                                :: mesh(3)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: cube_x(:, :)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: neighbour(:, :)

      INTEGER                                            :: i, i_cube, i_dir, j, l, n_cubes
      INTEGER, ALLOCATABLE                               :: cube_of_indices(:, :, :)
      INTEGER, DIMENSION(3)                              :: indices, indices_minus_k, origin
      REAL(KIND=dp)                                      :: first_x(3)

      ! x = (indices + 1/2)/mesh + (shift - 1/2)/grid; -x has the indices origin - indices
      first_x(:) = 0.5_dp/REAL(mesh, dp) + (grid_shift - 0.5_dp)/REAL(grid, dp)
      origin(:) = NINT(-2.0_dp*first_x*mesh)
      ALLOCATE (cube_of_indices(0:mesh(1) - 1, 0:mesh(2) - 1, 0:mesh(3) - 1), SOURCE=0)
      ALLOCATE (cube_x(3, PRODUCT(mesh)/2), neighbour(6, PRODUCT(mesh)/2))
      n_cubes = 0
      DO i = 0, mesh(1) - 1
         DO j = 0, mesh(2) - 1
            DO l = 0, mesh(3) - 1
               IF (cube_of_indices(i, j, l) > 0) CYCLE
               n_cubes = n_cubes + 1
               cube_x(:, n_cubes) = REAL([i, j, l], dp)/REAL(mesh, dp) + first_x
               indices_minus_k(:) = MODULO(origin - [i, j, l], mesh)
               cube_of_indices(i, j, l) = n_cubes
               cube_of_indices(indices_minus_k(1), indices_minus_k(2), indices_minus_k(3)) = n_cubes
            END DO
         END DO
      END DO
      CPASSERT(n_cubes == SIZE(cube_x, 2))
      DO i_cube = 1, n_cubes
         DO i_dir = 1, 6
            indices(:) = NINT((cube_x(:, i_cube) - first_x)*mesh)
            i = (i_dir + 1)/2
            indices(i) = MODULO(indices(i) + MERGE(1, -1, MODULO(i_dir, 2) == 1), mesh(i))
            neighbour(i_dir, i_cube) = cube_of_indices(indices(1), indices(2), indices(3))
         END DO
      END DO
      DEALLOCATE (cube_of_indices)

   END SUBROUTINE half_of_level0_cubes

! **************************************************************************************************
!> \brief Points of a k mesh whose cells contain the points x.
!> \param kpoints k mesh
!> \param x points in reduced coordinates, e.g. the centres of the cubes of the adaptive k mesh
!> \return index of the k point
! **************************************************************************************************
   FUNCTION k_points_with_cells_around(kpoints, x) RESULT(k_of_point)
      TYPE(kpoint_type), INTENT(IN), POINTER             :: kpoints
      REAL(KIND=dp), INTENT(IN)                          :: x(:, :)
      INTEGER                                            :: k_of_point(SIZE(x, 2))

      INTEGER                                            :: i_k, i_point
      INTEGER, ALLOCATABLE                               :: k_of_cell(:, :, :)
      INTEGER, DIMENSION(3)                              :: cell, grid
      REAL(KIND=dp)                                      :: grid_shift(3)

      grid(:) = kpoints%nkp_grid
      grid_shift(:) = kpoints%xkp(:, 1)*grid - ANINT(kpoints%xkp(:, 1)*grid)
      ! cell of the k mesh of a point x: MODULO(NINT(x grid - shift), grid)
      ALLOCATE (k_of_cell(0:grid(1) - 1, 0:grid(2) - 1, 0:grid(3) - 1), SOURCE=0)
      DO i_k = 1, kpoints%nkp
         cell(:) = MODULO(NINT(kpoints%xkp(:, i_k)*grid - grid_shift), grid)
         k_of_cell(cell(1), cell(2), cell(3)) = i_k
      END DO
      CPASSERT(ALL(k_of_cell > 0))
      DO i_point = 1, SIZE(x, 2)
         cell(:) = MODULO(NINT(x(:, i_point)*grid - grid_shift), grid)
         k_of_point(i_point) = k_of_cell(cell(1), cell(2), cell(3))
      END DO

   END FUNCTION k_points_with_cells_around

! **************************************************************************************************
!> \brief Share s_nk of the adaptive k mesh in the Green's function and the head of band n in the
!>        cell of the k point k; the k mesh itself has the share 1 - s_nk:
!>
!>          s_nk = exp(-(max(0, d_nk - full_share_reach)/share_decay)²),
!>
!>        d_nk is the distance of μ from the energies of the band in the cell in units of k_BT, zero
!>        when the band crosses μ. A partly occupied band needs the adaptive mesh. A band far from μ
!>        is taken from the k mesh of χ(q), because the k mesh errors of W then cancel in the band
!>        gap. The form of s_nk is a choice; it is smooth, so no level changes its treatment abruptly
!>        with the k mesh. Bands degenerate at the k point get the largest share of their group, so
!>        that nothing depends on the rotation of the eigenvectors within the degenerate space.
!>        The cells are parallelepipeds without the symmetry of the crystal, so the range of the
!>        energies is taken over the cells of all k points equivalent by symmetry.
!> \param cube_active cubes of the adaptive k mesh in use
!> \param cube_level ...
!> \param cube_k k point in whose cell each cube lies
!> \param eps energies of the bands from n_lo at the centres of the cubes
!> \param vel band velocities at the centres of the cubes
!> \param mesh level-0 mesh
!> \param b_cart reciprocal lattice vectors in the columns
!> \param eigenvalues ε_nk of the bands from n_lo at the k points
!> \param first_equivalent_k first_equivalent_k_points
!> \param degenerate_group_end last_bands_of_degenerate_groups at each k point
!> \param kT ...
!> \param mu ...
!> \param n_lo ...
!> \param share s_nk, indexed (band from n_lo, k, spin)
! **************************************************************************************************
   SUBROUTINE fine_mesh_share_of_bands(cube_active, cube_level, cube_k, eps, vel, mesh, b_cart, &
                                       eigenvalues, first_equivalent_k, degenerate_group_end, kT, mu, n_lo, share)
      LOGICAL, INTENT(IN)                                :: cube_active(:)
      INTEGER, INTENT(IN)                                :: cube_level(:), cube_k(:)
      REAL(KIND=dp), INTENT(IN)                          :: eps(:, :, :), vel(:, :, :, :)
      INTEGER, INTENT(IN)                                :: mesh(3)
      REAL(KIND=dp), INTENT(IN)                          :: b_cart(3, 3), eigenvalues(:, :, :)
      INTEGER, INTENT(IN)                                :: first_equivalent_k(:), &
                                                            degenerate_group_end(:, :, :)
      REAL(KIND=dp), INTENT(IN)                          :: kT, mu(:)
      INTEGER, INTENT(IN)                                :: n_lo
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: share(:, :, :)

      REAL(KIND=dp), PARAMETER                           :: full_share_reach = 2.5_dp, &
                                                            negligible_share = 1.0E-10_dp, &
                                                            share_decay = 1.0_dp

      INTEGER                                            :: i_cube, i_k, i_spin, n, n_last
      REAL(KIND=dp)                                      :: change, distance
      REAL(KIND=dp), ALLOCATABLE                         :: highest(:, :, :), lowest(:, :, :)

! a band closer to μ than full_share_reach k_BT is taken from the adaptive k mesh alone, beyond
! it the share of the adaptive mesh decays within share_decay k_BT; a band with less than
! negligible_share keeps its weight at the k point

      ALLOCATE (lowest, SOURCE=eigenvalues)
      ALLOCATE (highest, SOURCE=eigenvalues)
      DO i_cube = 1, SIZE(cube_active)
         IF (.NOT. cube_active(i_cube)) CYCLE
         i_k = cube_k(i_cube)
         DO i_spin = 1, SIZE(mu)
            DO n = 1, SIZE(eps, 1)
               ! linear change from the centre to the corners of the cube
               change = 0.5_dp*SUM(ABS(MATMUL(vel(:, n, i_spin, i_cube), b_cart))/ &
                                   (REAL(mesh, dp)*2.0_dp**cube_level(i_cube)))
               lowest(n, i_k, i_spin) = MIN(lowest(n, i_k, i_spin), eps(n, i_spin, i_cube) - change)
               highest(n, i_k, i_spin) = MAX(highest(n, i_k, i_spin), eps(n, i_spin, i_cube) + change)
            END DO
         END DO
      END DO
      ! first_equivalent_k(i_k) <= i_k: collect the range at the first k point, then copy it
      DO i_k = 1, SIZE(eigenvalues, 2)
         lowest(:, first_equivalent_k(i_k), :) = MIN(lowest(:, first_equivalent_k(i_k), :), lowest(:, i_k, :))
         highest(:, first_equivalent_k(i_k), :) = MAX(highest(:, first_equivalent_k(i_k), :), highest(:, i_k, :))
      END DO
      lowest(:, :, :) = lowest(:, first_equivalent_k, :)
      highest(:, :, :) = highest(:, first_equivalent_k, :)
      ALLOCATE (share(n_lo:n_lo + SIZE(eigenvalues, 1) - 1, SIZE(eigenvalues, 2), SIZE(mu)))
      DO i_spin = 1, SIZE(mu)
         DO i_k = 1, SIZE(eigenvalues, 2)
            DO n = 1, SIZE(eigenvalues, 1)
               distance = MAX(0.0_dp, lowest(n, i_k, i_spin) - mu(i_spin), mu(i_spin) - highest(n, i_k, i_spin))/kT
               share(n_lo + n - 1, i_k, i_spin) = EXP(-(MAX(0.0_dp, distance - full_share_reach)/share_decay)**2)
            END DO
            ! largest share of each degenerate group
            n = 1
            DO WHILE (n <= SIZE(eigenvalues, 1))
               n_last = degenerate_group_end(n, i_k, i_spin)
               share(n_lo + n - 1:n_lo + n_last - 1, i_k, i_spin) = &
                  MAXVAL(share(n_lo + n - 1:n_lo + n_last - 1, i_k, i_spin))
               n = n_last + 1
            END DO
         END DO
      END DO
      WHERE (share < negligible_share) share = 0.0_dp

   END SUBROUTINE fine_mesh_share_of_bands

! **************************************************************************************************
!> \brief First of the k points equivalent to each k point: -k, and the k points that a symmetry
!>        operation of the crystal connects with k or -k when their band energies are equal.
!> \param eigenvalues ε_nk of the bands of the Fermi window at the k points
!> \param symmetry_orbit_of_k symmetry_orbits_of_k_points
!> \param index_of_minus_k k point -k
!> \return ...
! **************************************************************************************************
   PURE FUNCTION first_equivalent_k_points(eigenvalues, symmetry_orbit_of_k, index_of_minus_k) &
      RESULT(first_equivalent_k)
      REAL(KIND=dp), INTENT(IN)                          :: eigenvalues(:, :, :)
      INTEGER, INTENT(IN)                                :: symmetry_orbit_of_k(:), &
                                                            index_of_minus_k(:)
      INTEGER :: first_equivalent_k(SIZE(symmetry_orbit_of_k))

      INTEGER                                            :: i_k, j_k

      DO i_k = 1, SIZE(symmetry_orbit_of_k)
         first_equivalent_k(i_k) = i_k
         IF (index_of_minus_k(i_k) < i_k) THEN
            first_equivalent_k(i_k) = first_equivalent_k(index_of_minus_k(i_k))
            CYCLE
         END IF
         DO j_k = 1, i_k - 1
            IF (first_equivalent_k(j_k) /= j_k) CYCLE
            IF (ALL(symmetry_orbit_of_k([i_k, index_of_minus_k(i_k)]) /= symmetry_orbit_of_k(j_k))) CYCLE
            IF (ANY(ABS(eigenvalues(:, i_k, :) - eigenvalues(:, j_k, :)) > equivalent_k_tolerance)) CYCLE
            first_equivalent_k(i_k) = j_k
            EXIT
         END DO
      END DO

   END FUNCTION first_equivalent_k_points

! **************************************************************************************************
!> \brief Last band of the degenerate group of each band at each k point. Neighbouring bands are in one
!>        group when they are degenerate at any of the k points equivalent by symmetry.
!> \param eigenvalues ε_nk of one spin, in ascending order at each k point
!> \param first_equivalent_k first_equivalent_k_points
!> \return ...
! **************************************************************************************************
   PURE FUNCTION last_bands_of_degenerate_groups(eigenvalues, first_equivalent_k) RESULT(group_end)
      REAL(KIND=dp), INTENT(IN)                          :: eigenvalues(:, :)
      INTEGER, INTENT(IN)                                :: first_equivalent_k(:)
      INTEGER :: group_end(SIZE(eigenvalues, 1), SIZE(eigenvalues, 2))

      INTEGER                                            :: i_first, i_k, n, n_b
      LOGICAL :: degenerate_with_next(SIZE(eigenvalues, 1), SIZE(eigenvalues, 2))

      n_b = SIZE(eigenvalues, 1)
      degenerate_with_next(:, :) = .FALSE.
      DO i_k = 1, SIZE(eigenvalues, 2)
         i_first = first_equivalent_k(i_k)
         degenerate_with_next(1:n_b - 1, i_first) = degenerate_with_next(1:n_b - 1, i_first) .OR. &
                                                    eigenvalues(2:n_b, i_k) - eigenvalues(1:n_b - 1, i_k) <= &
                                                    degenerate_band_tolerance
      END DO
      group_end(n_b, :) = n_b
      DO i_k = 1, SIZE(eigenvalues, 2)
         DO n = n_b - 1, 1, -1
            group_end(n, i_k) = MERGE(group_end(n + 1, i_k), n, degenerate_with_next(n, first_equivalent_k(i_k)))
         END DO
      END DO

   END FUNCTION last_bands_of_degenerate_groups

! **************************************************************************************************
!> \brief Head of χ(q → 0) from the pairs of the Fermi window (add_k_point_to_window_head) and the
!>        characters of the bands (band_character_of_cube), both from one diagonalisation at each k
!>        point and each cube of the adaptive k mesh.
!> \param bs_env ...
!> \param s_cols ...
!> \param h_cols ...
!> \param d_cols ...
!> \param index_to_cell ...
!> \param cell_cartesian ...
!> \param n_ao ...
!> \param kpoints k mesh
!> \param cube_active cubes of the adaptive k mesh in use
!> \param cube_x centres of the cubes in reduced coordinates
!> \param cube_level ...
!> \param cube_edge sub_cubes_per_edge
!> \param cube_weight ...
!> \param cube_k k point in whose cell each cube lies
!> \param mesh level-0 mesh
!> \param b_cart reciprocal lattice vectors in the columns
!> \param fine_mesh_share s_nk; cells where no band has a share need no characters
!> \param n_lo ...
!> \param n_hi ...
!> \param mu ...
!> \param volume ...
!> \param own_cubes cubes with characters on this rank
!> \param band_character B_ni, indexed (n from n_lo, i from n_lo, spin, own cube)
!> \param window_head Π_ab at the frequencies ω_j; absent: only the characters are computed
! **************************************************************************************************
   SUBROUTINE window_head_and_band_characters(bs_env, s_cols, h_cols, d_cols, index_to_cell, cell_cartesian, &
                                              n_ao, kpoints, cube_active, cube_x, cube_level, cube_edge, &
                                              cube_weight, cube_k, mesh, b_cart, fine_mesh_share, n_lo, n_hi, &
                                              mu, volume, own_cubes, band_character, window_head)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: s_cols(:, :, :, :), h_cols(:, :, :, :), &
                                                            d_cols(:, :, :, :)
      INTEGER, INTENT(IN)                                :: index_to_cell(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: cell_cartesian(:, :)
      INTEGER, INTENT(IN)                                :: n_ao
      TYPE(kpoint_type), INTENT(IN), POINTER             :: kpoints
      LOGICAL, INTENT(IN)                                :: cube_active(:)
      REAL(KIND=dp), INTENT(IN)                          :: cube_x(:, :)
      INTEGER, INTENT(IN)                                :: cube_level(:), cube_edge(:)
      REAL(KIND=dp), INTENT(IN)                          :: cube_weight(:)
      INTEGER, INTENT(IN)                                :: cube_k(:), mesh(3)
      REAL(KIND=dp), INTENT(IN)                          :: b_cart(3, 3), fine_mesh_share(:, :, :)
      INTEGER, INTENT(IN)                                :: n_lo, n_hi
      REAL(KIND=dp), INTENT(IN)                          :: mu(:), volume
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: own_cubes(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: band_character(:, :, :, :)
      COMPLEX(KIND=dp), INTENT(OUT), OPTIONAL            :: window_head(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'window_head_and_band_characters'
      REAL(KIND=dp), PARAMETER                           :: at_k_point(3, 1) = 0.0_dp

      COMPLEX(KIND=dp), ALLOCATABLE                      :: coeff(:, :, :, :), &
                                                            coeff_k_mesh(:, :, :, :), &
                                                            operators_k(:, :, :, :)
      INTEGER                                            :: first, first_of_rank, handle, i, i_cube, &
                                                            i_k, i_local, i_point, n_b, n_batch, &
                                                            n_edge, n_k_mesh, n_of_rank, n_own, &
                                                            n_points
      INTEGER, ALLOCATABLE                               :: n_mo(:), point_cube(:), used_cubes(:)
      LOGICAL, ALLOCATABLE                               :: cube_needed(:)
      REAL(KIND=dp)                                      :: delta(3)
      REAL(KIND=dp), ALLOCATABLE                         :: eigenvalues(:, :, :), xk(:, :)

      CALL timeset(routineN, handle)

      IF (PRESENT(window_head)) window_head(:, :, :) = z_zero
      n_b = n_hi - n_lo + 1
      ! list of k points: the k points, whose orbitals the characters need, then the cubes
      n_k_mesh = kpoints%nkp
      ALLOCATE (cube_needed, SOURCE=cube_active)
      IF (.NOT. PRESENT(window_head)) THEN
         DO i_cube = 1, SIZE(cube_k)
            cube_needed(i_cube) = cube_active(i_cube) .AND. ANY(fine_mesh_share(:, cube_k(i_cube), :) > 0.0_dp)
         END DO
      END IF
      n_points = n_k_mesh + COUNT(cube_needed)
      ALLOCATE (point_cube(n_k_mesh + 1:n_points), xk(3, n_points))
      point_cube(:) = PACK([(i, i=1, SIZE(cube_k))], cube_needed)
      xk(:, :n_k_mesh) = kpoints%xkp(:, 1:n_k_mesh)
      xk(:, n_k_mesh + 1:) = cube_x(:, point_cube)
      ALLOCATE (coeff_k_mesh(n_ao, n_b, bs_env%n_spin, n_k_mesh), SOURCE=z_zero)
      ! at most this many cubes of a batch are on one rank, and only cells with a share have characters
      n_batch = k_points_per_batch(bs_env, n_ao)
      n_own = MIN(((n_points - n_k_mesh)/n_batch + 1)*((n_batch - 1)/bs_env%para_env%num_pe + 1), &
                  COUNT([(ANY(fine_mesh_share(:, cube_k(point_cube(i)), :) > 0.0_dp), i=n_k_mesh + 1, n_points)]))
      ALLOCATE (own_cubes(n_own), band_character(n_b, n_b, bs_env%n_spin, n_own))
      n_own = 0
      first = 1
      DO WHILE (first <= n_points)
         ! the k points and the cubes are in separate batches
         n_batch = MIN(k_points_per_batch(bs_env, n_ao), MERGE(n_k_mesh, n_points, first <= n_k_mesh) - first + 1)
         CALL eigenvectors_and_k_derivatives_of_batch(bs_env, s_cols, h_cols, d_cols, index_to_cell, &
                                                      cell_cartesian, n_ao, xk(:, first:first + n_batch - 1), &
                                                      first_of_rank, n_of_rank, operators_k, coeff, &
                                                      eigenvalues, n_mo)
         DO i_local = 1, n_of_rank
            i_point = first + first_of_rank + i_local - 2
            CPASSERT(n_mo(i_local) >= n_hi)
            IF (i_point <= n_k_mesh) THEN
               coeff_k_mesh(:, :, :, i_point) = coeff(:, n_lo:n_hi, :, i_local)
               IF (PRESENT(window_head)) THEN
                  CALL add_k_point_to_window_head(bs_env, operators_k(:, :, :, i_local), coeff(:, :, :, i_local), &
                                                  eigenvalues(:, :, i_local), n_mo(i_local), kpoints%wkp(i_point), &
                                                  at_k_point, i_point, .FALSE., fine_mesh_share, n_lo, n_hi, mu, &
                                                  volume, window_head)
               END IF
               CYCLE
            END IF
            i_cube = point_cube(i_point)
            i_k = cube_k(i_cube)
            n_edge = MIN(cube_edge(i_cube), max_sub_cubes_per_edge_of_pairs)
            IF (PRESENT(window_head)) THEN
               CALL add_k_point_to_window_head(bs_env, operators_k(:, :, :, i_local), coeff(:, :, :, i_local), &
                                               eigenvalues(:, :, i_local), n_mo(i_local), cube_weight(i_cube), &
                                               sub_cube_offsets(b_cart, mesh, cube_level(i_cube), n_edge), i_k, &
                                               .TRUE., fine_mesh_share, n_lo, n_hi, mu, volume, window_head)
            END IF
            IF (ALL(fine_mesh_share(:, i_k, :) == 0.0_dp)) CYCLE
            n_own = n_own + 1
            own_cubes(n_own) = i_cube
            delta(:) = xk(:, i_point) - xk(:, i_k)
            delta(:) = MATMUL(b_cart, delta - ANINT(delta))
            CALL band_character_of_cube(bs_env, operators_k(:, :, :, i_local), coeff(:, :, :, i_local), &
                                        coeff_k_mesh(:, :, :, i_k), delta, i_k, fine_mesh_share, n_lo, n_hi, &
                                        band_character(:, :, :, n_own))
         END DO
         first = first + n_batch
         IF (first == n_k_mesh + 1) CALL bs_env%para_env%sum(coeff_k_mesh)
      END DO
      IF (PRESENT(window_head)) CALL bs_env%para_env%sum(window_head)
      ! keep the entries in use only
      ALLOCATE (used_cubes(n_own))
      used_cubes(:) = own_cubes(:n_own)
      CALL MOVE_ALLOC(used_cubes, own_cubes)
      DEALLOCATE (coeff, coeff_k_mesh, cube_needed, eigenvalues, n_mo, operators_k, point_cube, xk)

      CALL timestop(handle)

   END SUBROUTINE window_head_and_band_characters

! **************************************************************************************************
!> \brief Character C_ni(k,k') = |U_ni|² of band i at the centre k' of a cube of the adaptive k mesh in
!>        the orbital n at the k point k of its cell. Near a band crossing the orbitals exchange
!>        their character within the cell although the order of the energies stays the same. U is the
!>        unitary matrix closest to the overlap <u_nk|u_ik'> of the lattice-periodic parts
!>        within the bands n_lo, ..., n_hi, so that Σ_n C_ni = Σ_i C_ni = 1 keeps the number of
!>        electrons. With e^{-iδ·r}, δ = k' - k, expanded to first order around the centre R_μ of the
!>        AO μ, which makes the result independent of the origin of the coordinates,
!>
!>          <u_nk|u_ik'> = Σ_μν C_μn(k)* e^{-iδ·R_μ} [(1 + i δ·R_μ) S_μν(k') - i δ·d_μν(k')] C_νi(k')
!>
!>        with the overlap S and the moments d of the AO Bloch sums at k'. A band i passes on its
!>        character only with its share s_i of the adaptive mesh: the routine returns
!>        B_ni = s_i (C_ni + C_in)/2 for i /= n and B_nn = 1 - Σ_{i/=n} B_ni. With the share s_n of the
!>        orbital n, applied later, the weight of orbital n changes by
!>
!>          Σ_i s_n s_i (C_ni + C_in)/2 (w_i - w_n),
!>
!>        whose sum over n is zero: the number of electrons does not change, also when s_n /= s_i.
!>        When a band exchanges its character with a band outside the window, a singular value of the
!>        overlap is close to zero and U is ill-conditioned for this band; C still conserves the electrons.
!> \param bs_env ...
!> \param operators_k AO matrices at k', see eigenvectors_and_k_derivatives_of_batch
!> \param coeff eigenvectors per spin at k'
!> \param coeff_k_mesh eigenvectors of the bands n_lo, ..., n_hi per spin at k
!> \param delta k' - k
!> \param i_k index of k
!> \param fine_mesh_share s_nk
!> \param n_lo ...
!> \param n_hi ...
!> \param band_character B_ni, indexed (n from n_lo, i from n_lo, spin)
! **************************************************************************************************
   SUBROUTINE band_character_of_cube(bs_env, operators_k, coeff, coeff_k_mesh, delta, i_k, fine_mesh_share, &
                                     n_lo, n_hi, band_character)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      COMPLEX(KIND=dp), INTENT(IN)                       :: operators_k(:, :, :), coeff(:, :, :), &
                                                            coeff_k_mesh(:, :, :)
      REAL(KIND=dp), INTENT(IN)                          :: delta(3)
      INTEGER, INTENT(IN)                                :: i_k
      REAL(KIND=dp), INTENT(IN)                          :: fine_mesh_share(:, :, :)
      INTEGER, INTENT(IN)                                :: n_lo, n_hi
      REAL(KIND=dp), INTENT(OUT)                         :: band_character(:, :, :)

      COMPLEX(KIND=dp), ALLOCATABLE                      :: left(:, :), overlap(:, :), right(:, :), &
                                                            shifted_overlap(:, :), work(:)
      INTEGER                                            :: a, i, i_s, i_spin, info, n_ao, n_b, &
                                                            n_group, n_work
      INTEGER, ALLOCATABLE                               :: group_end(:)
      REAL(KIND=dp)                                      :: phase
      REAL(KIND=dp), ALLOCATABLE                         :: rwork(:), singular_values(:)

      n_ao = bs_env%n_ao
      n_b = n_hi - n_lo + 1
      n_work = 3*n_b
      ALLOCATE (left(n_b, n_b), overlap(n_b, n_b), right(n_b, n_b), rwork(5*n_b), shifted_overlap(n_ao, n_ao), &
                singular_values(n_b), work(n_work), group_end(n_b))
      ! S is the last matrix before the n_spin matrices H
      i_s = SIZE(operators_k, 3) - bs_env%n_spin
      shifted_overlap(:, :) = z_zero
      DO a = 1, 3
         shifted_overlap(:, :) = shifted_overlap - gaussi*delta(a)*operators_k(:, :, 3 + a)
      END DO
      DO i = 1, n_ao
         phase = DOT_PRODUCT(delta, bs_env%gwkp_env%ao_centre(:, i))
         shifted_overlap(i, :) = EXP(-gaussi*phase)* &
                                 (shifted_overlap(i, :) + (1.0_dp + gaussi*phase)*operators_k(i, :, i_s))
      END DO
      DO i_spin = 1, bs_env%n_spin
         CALL project_operator_on_bands(shifted_overlap, coeff_k_mesh(:, :, i_spin), &
                                        coeff(:, n_lo:n_hi, i_spin), overlap)
         CALL zgesvd('A', 'A', n_b, n_b, overlap, n_b, singular_values, left, n_b, right, n_b, &
                     work, n_work, rwork, info)
         IF (info /= 0) CPABORT("Singular value decomposition failed")
         ASSOCIATE (character_of_cube => band_character(:, :, i_spin), &
                    share => fine_mesh_share(:, i_k, i_spin))
            character_of_cube(:, :) = ABS(MATMUL(left, right))**2
            ! orbitals degenerate at the k point get the mean character of their group, which
            ! does not depend on the rotation of the orbitals within the degenerate space
            group_end(:) = bs_env%gwkp_env%degenerate_group_end(:, i_k, i_spin)
            i = 1
            DO WHILE (i <= n_b)
               n_group = group_end(i) - i + 1
               character_of_cube(i:group_end(i), :) = SPREAD(SUM(character_of_cube(i:group_end(i), :), 1), 1, n_group)/ &
                  REAL(n_group, dp)
               i = group_end(i) + 1
            END DO
            ! symmetric, so that the shares conserve the number of electrons. Two bands that cross have a
            ! symmetric character anyway; a cyclic exchange among three bands is averaged
            character_of_cube(:, :) = 0.5_dp*(character_of_cube + TRANSPOSE(character_of_cube))*SPREAD(share, 1, n_b)
            DO i = 1, n_b
               character_of_cube(i, i) = 1.0_dp - SUM(character_of_cube(i, :)) + character_of_cube(i, i)
            END DO
         END ASSOCIATE
      END DO
      DEALLOCATE (group_end, left, overlap, right, rwork, shifted_overlap, singular_values, work)

   END SUBROUTINE band_character_of_cube

! **************************************************************************************************
!> \brief Band weights of G(iτ) of the bands n_lo, ..., n_hi, averaged over the cell of each k point
!>        of the k mesh with the sub-cubes of the adaptive k mesh of the Fermi window,
!>
!>          w⁻_nk(τ) = <Σ_i B_ni f(ξ_i) e^{τξ_i}>_cell,   ξ_i = ε_i(k') - μ,
!>          w⁺_nk(τ) = <Σ_i B_ni (1 - f(ξ_i)) e^{-τξ_i}>_cell,
!>
!>        with the character B_ni(k,k') of band i at k' in the orbital n at the k point
!>        (band_character_of_cube), because G is formed with the orbitals at the k points. The
!>        pair weights of the wings are the averages of the products of the two sums, which differ
!>        from w⁻_nk w⁺_mk when both bands cross μ within the cell.
!>        A partly occupied band of a metal then enters with the occupation of the whole cell
!>        instead of the one of the k point, so the free carriers of the k mesh no longer depend on
!>        whether a k point falls into a small Fermi pocket. The level-0 mesh is an even multiple
!>        of the mesh of G in Σ, which contains the k mesh, and is shifted with it, so every cube lies
!>        in the cell of one point of either mesh. A band far from μ in
!>        the cell keeps its weight at the k point: the average has the share s_nk of
!>        fine_mesh_share_of_bands, in the pair weights 1 - (1 - s_nk)(1 - s_mk).
!> \param bs_env ...
!> \param kpoints k mesh of G
!> \param eigenvalues ε_nk of this k mesh
!> \param own_cubes cubes of this rank in the cells with a share of the adaptive mesh
!> \param band_character B_ni of the cubes of this rank, indexed (n, i, spin, own cube)
!> \param cube_level ...
!> \param cube_edge sub_cubes_per_edge
!> \param cube_weight ...
!> \param cube_k k point in whose cell each cube lies
!> \param eps ...
!> \param vel ...
!> \param mesh level-0 mesh
!> \param b_cart reciprocal lattice vectors in the columns
!> \param fine_mesh_share s_nk
!> \param first_equivalent_k first_equivalent_k_points
!> \param n_lo ...
!> \param n_hi ...
!> \param mu ...
!> \param weights indexed (band, k, time point 0..n_t with τ_0 = 0, occupied 1 / empty 2, spin)
!> \param pair_weights indexed (occupied band n, empty band m, k, time point 1..n_t, spin), needed for
!>        the GW k mesh only
! **************************************************************************************************
   SUBROUTINE cell_averaged_band_and_pair_weights(bs_env, kpoints, eigenvalues, own_cubes, band_character, cube_level, cube_edge, &
                                                  cube_weight, cube_k, eps, vel, mesh, b_cart, fine_mesh_share, &
                                                  first_equivalent_k, n_lo, n_hi, mu, weights, pair_weights)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(kpoint_type), INTENT(IN), POINTER             :: kpoints
      REAL(KIND=dp), INTENT(IN)                          :: eigenvalues(:, :, :)
      INTEGER, INTENT(IN)                                :: own_cubes(:)
      REAL(KIND=dp), INTENT(IN)                          :: band_character(:, :, :, :)
      INTEGER, INTENT(IN)                                :: cube_level(:), cube_edge(:)
      REAL(KIND=dp), INTENT(IN)                          :: cube_weight(:)
      INTEGER, INTENT(IN)                                :: cube_k(:)
      REAL(KIND=dp), INTENT(IN)                          :: eps(:, :, :), vel(:, :, :, :)
      INTEGER, INTENT(IN)                                :: mesh(3)
      REAL(KIND=dp), INTENT(IN)                          :: b_cart(3, 3)
      INTEGER, INTENT(IN)                                :: first_equivalent_k(:), n_lo
      REAL(KIND=dp), INTENT(IN)                          :: fine_mesh_share(n_lo:, :, :)
      INTEGER, INTENT(IN)                                :: n_hi
      REAL(KIND=dp), INTENT(IN)                          :: mu(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: weights(:, :, :, :, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT), OPTIONAL  :: pair_weights(:, :, :, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cell_averaged_band_and_pair_weights'
      REAL(KIND=dp), PARAMETER :: cell_weight_tolerance = 1.0E-8_dp

      INTEGER                                            :: handle, i_cube, i_first, i_k, i_own, &
                                                            i_spin, i_t, m, m_last, n, n_edge, &
                                                            n_last, n_t, n_t_pairs
      INTEGER, ALLOCATABLE                               :: group_end(:), n_equivalent(:)
      REAL(KIND=dp)                                      :: available_GB, pair_share, sub_weight
      REAL(KIND=dp), ALLOCATABLE :: cell_weight(:), empty_at_k(:), empty_weight(:, :), &
         occupied_at_k(:), occupied_weight(:, :), pairs(:, :, :, :, :), taus(:), xi(:, :)

! allowed relative deviation of the summed weights of the cubes in a cell from its volume

      CALL timeset(routineN, handle)

      n_t = bs_env%num_time_freq_points
      n_t_pairs = MERGE(n_t, 0, PRESENT(pair_weights))
      ALLOCATE (taus(0:n_t))
      taus(0) = 0.0_dp
      taus(1:n_t) = bs_env%time_frequency_grid%imaginary_time(1:n_t)
      CALL mp_mem_avail_per_rank_GB(bs_env%para_env, available_GB)
      IF (real_bytes*REAL(n_hi - n_lo + 1, dp)**2*REAL(kpoints%nkp, dp)*REAL(n_t_pairs*bs_env%n_spin, dp) > &
          budget_after_reserve(available_GB)) THEN
         CPWARN("GW with smearing: the band pair weights need most of the memory")
      END IF
      ALLOCATE (weights(n_lo:n_hi, kpoints%nkp, 0:n_t, 2, bs_env%n_spin), SOURCE=0.0_dp)
      ALLOCATE (pairs(n_lo:n_hi, n_lo:n_hi, kpoints%nkp, n_t_pairs, bs_env%n_spin), SOURCE=0.0_dp)
      ALLOCATE (cell_weight(kpoints%nkp), SOURCE=0.0_dp)
      ALLOCATE (occupied_at_k(n_lo:n_hi), empty_at_k(n_lo:n_hi), group_end(n_lo:n_hi))
      DO i_own = 1, SIZE(own_cubes)
         i_cube = own_cubes(i_own)
         n_edge = MIN(cube_edge(i_cube), max_sub_cubes_per_edge_of_pairs)
         ALLOCATE (xi(n_lo:n_hi, n_edge**3), occupied_weight(n_lo:n_hi, n_edge**3), empty_weight(n_lo:n_hi, n_edge**3))
         sub_weight = cube_weight(i_cube)/REAL(n_edge**3, dp)
         i_k = cube_k(i_cube)
         cell_weight(i_k) = cell_weight(i_k) + cube_weight(i_cube)
         DO i_spin = 1, bs_env%n_spin
            xi(:, :) = SPREAD(eps(:, i_spin, i_cube) - mu(i_spin), 2, n_edge**3) + &
                       MATMUL(TRANSPOSE(vel(:, :, i_spin, i_cube)), &
                              sub_cube_offsets(b_cart, mesh, cube_level(i_cube), n_edge))
            !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) PRIVATE(empty_weight, i_t, occupied_weight) &
            !$OMP SHARED(band_character, bs_env, i_k, i_own, i_spin, n_hi, n_lo, n_t, n_t_pairs, pairs, sub_weight, &
            !$OMP        taus, weights, xi)
            DO i_t = 0, n_t
               ! weights of the orbitals n at the sub-cubes
               occupied_weight(:, :) = MATMUL(band_character(:, :, i_spin, i_own), &
                                              EXP(-2.0_dp*greens_function_half_exponent(bs_env, xi, taus(i_t))))
               empty_weight(:, :) = MATMUL(band_character(:, :, i_spin, i_own), &
                                           EXP(-2.0_dp*greens_function_half_exponent(bs_env, -xi, taus(i_t))))
               weights(:, i_k, i_t, 1, i_spin) = weights(:, i_k, i_t, 1, i_spin) + sub_weight*SUM(occupied_weight, 2)
               weights(:, i_k, i_t, 2, i_spin) = weights(:, i_k, i_t, 2, i_spin) + sub_weight*SUM(empty_weight, 2)
               IF (i_t == 0 .OR. i_t > n_t_pairs) CYCLE
               pairs(:, :, i_k, i_t, i_spin) = pairs(:, :, i_k, i_t, i_spin) + &
                                               sub_weight*MATMUL(occupied_weight, TRANSPOSE(empty_weight))
            END DO
            !$OMP END PARALLEL DO
         END DO
         DEALLOCATE (xi, occupied_weight, empty_weight)
      END DO
      DO i_spin = 1, bs_env%n_spin
         CALL bs_env%para_env%sum(weights(:, :, :, :, i_spin))
         CALL bs_env%para_env%sum(pairs(:, :, :, :, i_spin))
      END DO
      CALL bs_env%para_env%sum(cell_weight)
      ! mean over the k points equivalent by symmetry: the cells are parallelepipeds without the symmetry
      ! of the crystal, and the cubes at k and -k are represented by one of them (half_of_level0_cubes).
      ! first_equivalent_k(i_k) <= i_k: collect the sum at the first k point, then copy it
      ALLOCATE (n_equivalent(kpoints%nkp), SOURCE=0)
      DO i_k = 1, kpoints%nkp
         i_first = first_equivalent_k(i_k)
         n_equivalent(i_first) = n_equivalent(i_first) + 1
         IF (i_first == i_k) CYCLE
         cell_weight(i_first) = cell_weight(i_first) + cell_weight(i_k)
         weights(:, i_first, :, :, :) = weights(:, i_first, :, :, :) + weights(:, i_k, :, :, :)
         pairs(:, :, i_first, :, :) = pairs(:, :, i_first, :, :) + pairs(:, :, i_k, :, :)
      END DO
      DO i_k = kpoints%nkp, 1, -1
         i_first = first_equivalent_k(i_k)
         cell_weight(i_k) = cell_weight(i_first)/REAL(n_equivalent(i_first), dp)
         weights(:, i_k, :, :, :) = weights(:, i_first, :, :, :)/REAL(n_equivalent(i_first), dp)
         pairs(:, :, i_k, :, :) = pairs(:, :, i_first, :, :)/REAL(n_equivalent(i_first), dp)
      END DO
      IF (ANY(cell_weight > 0.0_dp .AND. ABS(cell_weight*kpoints%nkp - 1.0_dp) > cell_weight_tolerance)) THEN
         CPABORT("The cubes of the adaptive k mesh do not fill the cells of the k mesh.")
      END IF
      weights(:, :, :, :, :) = weights*kpoints%nkp
      pairs(:, :, :, :, :) = pairs*kpoints%nkp
      ! mix with the weights at the k point
      DO i_spin = 1, bs_env%n_spin
         DO i_k = 1, kpoints%nkp
            DO i_t = 0, n_t
               occupied_at_k(:) = EXP(-2.0_dp*greens_function_half_exponent( &
                                      bs_env, eigenvalues(n_lo:n_hi, i_k, i_spin) - mu(i_spin), taus(i_t)))
               empty_at_k(:) = EXP(-2.0_dp*greens_function_half_exponent( &
                                   bs_env, mu(i_spin) - eigenvalues(n_lo:n_hi, i_k, i_spin), taus(i_t)))
               ASSOCIATE (share => fine_mesh_share(:, i_k, i_spin))
                  weights(:, i_k, i_t, 1, i_spin) = (1.0_dp - share)*occupied_at_k + &
                                                    share*weights(:, i_k, i_t, 1, i_spin)
                  weights(:, i_k, i_t, 2, i_spin) = (1.0_dp - share)*empty_at_k + &
                                                    share*weights(:, i_k, i_t, 2, i_spin)
               END ASSOCIATE
               IF (i_t == 0 .OR. i_t > n_t_pairs) CYCLE
               DO m = n_lo, n_hi
                  DO n = n_lo, n_hi
                     pair_share = 1.0_dp - (1.0_dp - fine_mesh_share(n, i_k, i_spin))* &
                                  (1.0_dp - fine_mesh_share(m, i_k, i_spin))
                     pairs(n, m, i_k, i_t, i_spin) = &
                        (1.0_dp - pair_share)*occupied_at_k(n)*empty_at_k(m) + &
                        pair_share*pairs(n, m, i_k, i_t, i_spin)
                  END DO
               END DO
            END DO
         END DO
      END DO
      ! bands degenerate at the k point get the mean weight of their group, and pairs the mean
      ! weight of their two groups, so that G and the wings do not depend on the rotation of the
      ! eigenvectors within the degenerate space
      DO i_spin = 1, bs_env%n_spin
         DO i_k = 1, kpoints%nkp
            group_end(:) = n_lo - 1 + bs_env%gwkp_env%degenerate_group_end(:, i_k, i_spin)
            n = n_lo
            DO WHILE (n <= n_hi)
               n_last = group_end(n)
               weights(n:n_last, i_k, :, :, i_spin) = SPREAD(SUM(weights(n:n_last, i_k, :, :, i_spin), 1), 1, &
                                                             n_last - n + 1)/REAL(n_last - n + 1, dp)
               m = n_lo
               DO WHILE (m <= n_hi)
                  m_last = group_end(m)
                  DO i_t = 1, n_t_pairs
                     pairs(n:n_last, m:m_last, i_k, i_t, i_spin) = &
                        SUM(pairs(n:n_last, m:m_last, i_k, i_t, i_spin))/REAL((n_last - n + 1)*(m_last - m + 1), dp)
                  END DO
                  m = m_last + 1
               END DO
               n = n_last + 1
            END DO
         END DO
      END DO
      IF (bs_env%unit_nr > 0) THEN
         WRITE (bs_env%unit_nr, '(T2,A,2(I0,A),I0,A,T61,F20.6)') 'Cells of the ', kpoints%nkp_grid(1), 'x', &
            kpoints%nkp_grid(2), 'x', kpoints%nkp_grid(3), ' k mesh: electrons in G minus N', &
            bs_env%spin_degeneracy*(SUM(weights(:, :, 0, 1, :))/REAL(kpoints%nkp, dp) + &
                                    REAL(n_lo - 1, dp)*bs_env%n_spin - &
                                    REAL(SUM(bs_env%n_electron(1:bs_env%n_spin)), dp)/bs_env%spin_degeneracy)
      END IF
      IF (PRESENT(pair_weights)) CALL MOVE_ALLOC(pairs, pair_weights)
      DEALLOCATE (cell_weight, empty_at_k, group_end, n_equivalent, occupied_at_k, taus)

      CALL timestop(handle)

   END SUBROUTINE cell_averaged_band_and_pair_weights

! **************************************************************************************************
!> \brief Energies ε_n, band velocities v_n = Re U_nn and the norms of the velocity couplings to
!>        the other bands within k_BT, |U_n| = (Σ_{m≠n: |ε_m-ε_n| < k_BT} Σ_a |U^a_mn|²)^1/2, of the
!>        bands n_lo, ..., n_hi at a list of k points; the coupling is the change of a band within a
!>        cube that the linear extrapolation with v_n misses where bands cross.
!> \param bs_env ...
!> \param s_cols ...
!> \param h_cols ...
!> \param d_cols ...
!> \param index_to_cell ...
!> \param cell_cartesian ...
!> \param n_ao ...
!> \param xk k points in reduced coordinates
!> \param n_lo ...
!> \param n_hi ...
!> \param mu ...
!> \param band_reach the bands below n_lo and above n_hi must be further from μ
!> \param eps on entry not allocated or ε_n at the first k points of the list, on exit at all k points
!> \param vel the same for v_n
!> \param vnorm the same for |U_n|
!> \param window_too_narrow a band below n_lo that is no frozen core band or a band above n_hi comes
!>        within band_reach of μ
! **************************************************************************************************
   SUBROUTINE band_energies_and_velocities_at_k_points(bs_env, s_cols, h_cols, d_cols, index_to_cell, &
                                                       cell_cartesian, n_ao, xk, n_lo, n_hi, mu, &
                                                       band_reach, eps, vel, vnorm, window_too_narrow)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: s_cols(:, :, :, :), h_cols(:, :, :, :), &
                                                            d_cols(:, :, :, :)
      INTEGER, INTENT(IN)                                :: index_to_cell(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: cell_cartesian(:, :)
      INTEGER, INTENT(IN)                                :: n_ao
      REAL(KIND=dp), INTENT(IN)                          :: xk(:, :)
      INTEGER, INTENT(IN)                                :: n_lo, n_hi
      REAL(KIND=dp), INTENT(IN)                          :: mu(:), band_reach
      REAL(KIND=dp), ALLOCATABLE, INTENT(INOUT)          :: eps(:, :, :), vel(:, :, :, :), &
                                                            vnorm(:, :, :)
      LOGICAL, INTENT(OUT)                               :: window_too_narrow

      CHARACTER(LEN=*), PARAMETER :: routineN = 'band_energies_and_velocities_at_k_points'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: coeff(:, :, :, :), &
                                                            operators_k(:, :, :, :), u(:, :, :)
      INTEGER                                            :: first, first_of_rank, handle, i_local, &
                                                            i_point, i_spin, m, n, n_b, n_batch, &
                                                            n_close, n_known, n_of_rank, n_points
      INTEGER, ALLOCATABLE                               :: n_mo(:)
      REAL(KIND=dp), ALLOCATABLE                         :: all_eps(:, :, :), all_vel(:, :, :, :), &
                                                            all_vnorm(:, :, :), &
                                                            eigenvalues(:, :, :)

      CALL timeset(routineN, handle)

      n_points = SIZE(xk, 2)
      n_b = n_hi - n_lo + 1
      n_known = 0
      IF (ALLOCATED(eps)) n_known = SIZE(eps, 3)
      ALLOCATE (all_eps(n_b, bs_env%n_spin, n_points), all_vel(3, n_b, bs_env%n_spin, n_points), &
                all_vnorm(n_b, bs_env%n_spin, n_points), SOURCE=0.0_dp)
      ALLOCATE (u(3, n_b, n_b))
      n_close = 0
      DO first = n_known + 1, n_points, k_points_per_batch(bs_env, n_ao)
         n_batch = MIN(k_points_per_batch(bs_env, n_ao), n_points - first + 1)
         CALL eigenvectors_and_k_derivatives_of_batch(bs_env, s_cols, h_cols, d_cols, index_to_cell, &
                                                      cell_cartesian, n_ao, xk(:, first:first + n_batch - 1), &
                                                      first_of_rank, n_of_rank, operators_k, coeff, &
                                                      eigenvalues, n_mo)
         DO i_local = 1, n_of_rank
            IF (n_hi > n_mo(i_local)) CPABORT("Too few bands for the Fermi window.")
            i_point = first + first_of_rank + i_local - 2
            DO i_spin = 1, bs_env%n_spin
               ! bands outside the window; the frozen core bands never belong to it
               IF (n_hi < n_mo(i_local)) THEN
                  IF (eigenvalues(n_hi + 1, i_spin, i_local) < mu(i_spin) + band_reach) n_close = n_close + 1
               END IF
               IF (n_lo > bs_env%n_frozen_core_bands + 1) THEN
                  IF (eigenvalues(n_lo - 1, i_spin, i_local) > mu(i_spin) - band_reach) n_close = n_close + 1
               END IF
               ASSOCIATE (energies => eigenvalues(n_lo:n_hi, i_spin, i_local))
                  all_eps(:, i_spin, i_point) = energies
                  CALL band_velocity_matrix(operators_k(:, :, :, i_local), coeff(:, :, i_spin, i_local), &
                                            eigenvalues(:, i_spin, i_local), i_spin, n_lo, n_hi, n_lo, n_hi, u)
                  DO n = 1, n_b
                     all_vel(:, n, i_spin, i_point) = REAL(u(:, n, n), dp)
                     DO m = 1, n_b
                        IF (m /= n .AND. ABS(energies(m) - energies(n)) < bs_env%temperature) THEN
                           all_vnorm(n, i_spin, i_point) = all_vnorm(n, i_spin, i_point) + SUM(ABS(u(:, m, n))**2)
                        END IF
                     END DO
                  END DO
               END ASSOCIATE
            END DO
         END DO
      END DO
      all_vnorm(:, :, :) = SQRT(all_vnorm)
      CALL bs_env%para_env%sum(all_eps(:, :, n_known + 1:))
      CALL bs_env%para_env%sum(all_vel(:, :, :, n_known + 1:))
      CALL bs_env%para_env%sum(all_vnorm(:, :, n_known + 1:))
      IF (n_known > 0) THEN
         all_eps(:, :, 1:n_known) = eps
         all_vel(:, :, :, 1:n_known) = vel
         all_vnorm(:, :, 1:n_known) = vnorm
      END IF
      CALL MOVE_ALLOC(all_eps, eps)
      CALL MOVE_ALLOC(all_vel, vel)
      CALL MOVE_ALLOC(all_vnorm, vnorm)
      CALL bs_env%para_env%sum(n_close)
      window_too_narrow = n_close > 0
      DEALLOCATE (coeff, eigenvalues, n_mo, operators_k, u)

      CALL timestop(handle)

   END SUBROUTINE band_energies_and_velocities_at_k_points

! **************************************************************************************************
!> \brief Cubes of the adaptive k mesh of the Fermi window to be split into 8. r is the half diagonal
!>        of the cube. Within the cube the energies are extrapolated linearly with the velocities v_n
!>        to the sub-cubes (sub_cube_offsets). The spread of band n is
!>        δ_n = max(|v_n| r/(2 n_edge), |U_n| r + c_n), with the linear change within one of the
!>        n_edge³ sub-cubes, the coupling |U_n| to bands within k_BT (band crossings) and the part c_n
!>        that is not linear in k: at level 0 the
!>        largest |ε_n(k') - ε_n(k) - v_n·(k' - k)| over the six neighbouring cubes k', which also finds
!>        band extrema between the midpoints, at higher levels 2 |ε_n(k_p) - ε_n(k) - v_n·(k_p - k)|
!>        with the midpoint k_p of the parent cube. The spread of a pair is
!>        δ_nm = max(|v_n - v_m| r/(2 n_edge), (|U_n| + |U_m|) r + c_n + c_m). A cube is split when
!>        (a) a band with x = max(0, |ε_n - μ| - Δ_n)/k_BT < 10 has δ_n > exp(x/2) k_BT/2, or
!>        (b) a pair with ε_m - ε_n < 2 E_w + δ_nm and a band with |ε - μ| < 10 k_BT + Δ has
!>            δ_nm > max(ε_m - ε_n, k_BT)/2,
!>        with the change Δ_n = |v_n| r + |U_n| r + c_n of band n within the whole cube. When the
!>        integrals over the Fermi surface are steady, a cube is split only when a band that does not
!>        reach μ in the linear extrapolation may reach it with |U_n| r + c_n > k_BT/2, so that no
!>        pocket is missed.
!> \param cube_x ...
!> \param cube_level ...
!> \param cube_edge sub_cubes_per_edge
!> \param cube_parent ...
!> \param cube_active ...
!> \param eps ...
!> \param vel ...
!> \param vnorm ...
!> \param level0_neighbour the six neighbours of the cubes of level 0, see half_of_level0_cubes
!> \param mesh ...
!> \param b_cart ...
!> \param half_diagonal_level0 ...
!> \param kT ...
!> \param e_window ...
!> \param occupation_reach ...
!> \param mu ...
!> \param integrals_steady the integrals over the Fermi surface no longer change with the level
!> \param split ...
!> \param unresolved_weight weight of the cubes at the finest level that would be split
! **************************************************************************************************
   SUBROUTINE adaptive_k_cubes_to_split(cube_x, cube_level, cube_edge, cube_parent, cube_active, eps, vel, vnorm, &
                                        level0_neighbour, mesh, b_cart, half_diagonal_level0, kT, e_window, &
                                        occupation_reach, mu, integrals_steady, split, &
                                        unresolved_weight)
      REAL(KIND=dp), INTENT(IN)                          :: cube_x(:, :)
      INTEGER, INTENT(IN)                                :: cube_level(:), cube_edge(:), &
                                                            cube_parent(:)
      LOGICAL, INTENT(IN)                                :: cube_active(:)
      REAL(KIND=dp), INTENT(IN)                          :: eps(:, :, :), vel(:, :, :, :), &
                                                            vnorm(:, :, :)
      INTEGER, INTENT(IN)                                :: level0_neighbour(:, :), mesh(3)
      REAL(KIND=dp), INTENT(IN)                          :: b_cart(3, 3), half_diagonal_level0, kT, &
                                                            e_window, occupation_reach, mu(:)
      LOGICAL, INTENT(IN)                                :: integrals_steady
      LOGICAL, ALLOCATABLE, INTENT(INOUT)                :: split(:)
      REAL(KIND=dp), INTENT(OUT)                         :: unresolved_weight

      CHARACTER(LEN=*), PARAMETER :: routineN = 'adaptive_k_cubes_to_split'
      INTEGER, PARAMETER                                 :: max_level = 8

      INTEGER                                            :: handle, i_cube, i_nb, i_spin, m, n, n_b, &
                                                            n_level0
      LOGICAL                                            :: refine
      REAL(KIND=dp)                                      :: change, delta, distance, dk(3), &
                                                            nonlinear_change, pair_spread, r, x
      REAL(KIND=dp), ALLOCATABLE                         :: curvature(:), energy_change(:), &
                                                            energy_spread(:)

      CALL timeset(routineN, handle)

      n_b = SIZE(eps, 1)
      n_level0 = SIZE(level0_neighbour, 2)
      IF (ALLOCATED(split)) DEALLOCATE (split)
      ALLOCATE (split(SIZE(cube_level)), SOURCE=.FALSE.)
      ALLOCATE (curvature(n_b), energy_change(n_b), energy_spread(n_b))
      unresolved_weight = 0.0_dp
      DO i_cube = 1, SIZE(cube_level)
         IF (.NOT. cube_active(i_cube)) CYCLE
         r = half_diagonal_level0/2.0_dp**cube_level(i_cube)
         IF (cube_level(i_cube) > 0) dk(:) = MATMUL(b_cart, cube_x(:, cube_parent(i_cube)) - cube_x(:, i_cube))
         refine = .FALSE.
         DO i_spin = 1, SIZE(eps, 2)
            ! curvature: the part of the change of a band within the cube that is not linear in k,
            ! from the neighbours (level 0) or from the centre of the parent cube
            curvature(:) = 0.0_dp
            IF (cube_level(i_cube) == 0) THEN
               DO i_nb = 1, 6
                  n = (i_nb + 1)/2
                  dk(:) = MERGE(1.0_dp, -1.0_dp, MODULO(i_nb, 2) == 1)*b_cart(:, n)/REAL(mesh(n), dp)
                  DO m = 1, n_b
                     change = eps(m, i_spin, level0_neighbour(i_nb, i_cube)) - eps(m, i_spin, i_cube)
                     curvature(m) = MAX(curvature(m), ABS(change - DOT_PRODUCT(vel(:, m, i_spin, i_cube), dk)))
                  END DO
               END DO
            ELSE
               DO n = 1, n_b
                  curvature(n) = 2.0_dp*ABS(eps(n, i_spin, cube_parent(i_cube)) - eps(n, i_spin, i_cube) - &
                                            DOT_PRODUCT(vel(:, n, i_spin, i_cube), dk))
               END DO
            END IF
            IF (integrals_steady) THEN
               ! distance of μ from the linearly extrapolated energies of the cube
               DO n = 1, n_b
                  distance = ABS(eps(n, i_spin, i_cube) - mu(i_spin)) - &
                             0.5_dp*SUM(ABS(MATMUL(vel(:, n, i_spin, i_cube), b_cart))/ &
                                        (REAL(mesh, dp)*2.0_dp**cube_level(i_cube)))
                  nonlinear_change = vnorm(n, i_spin, i_cube)*r + curvature(n)
                  refine = refine .OR. (distance > 0.0_dp .AND. &
                                        nonlinear_change > MAX(distance, resolved_energy_change*kT))
               END DO
               CYCLE
            END IF
            ! change of a band within a sub-cube of the linear extrapolation and within the whole cube
            DO n = 1, n_b
               energy_spread(n) = MAX(0.5_dp*NORM2(vel(:, n, i_spin, i_cube))*r/REAL(cube_edge(i_cube), dp), &
                                      vnorm(n, i_spin, i_cube)*r + curvature(n))
               energy_change(n) = (NORM2(vel(:, n, i_spin, i_cube)) + vnorm(n, i_spin, i_cube))*r + curvature(n)
            END DO
            ! (a) bands near μ; f and ∂f/∂ε fall off as exp(-x) at x = |ε - μ|/k_BT outside the cube,
            ! so the change allowed within the cube grows as exp(x/2) for the same weighted error
            DO n = 1, n_b
               x = MAX(0.0_dp, ABS(eps(n, i_spin, i_cube) - mu(i_spin)) - energy_change(n))/kT
               IF (x < occupation_reach) refine = refine .OR. &
                                                  energy_spread(n) > resolved_energy_change*kT*EXP(0.5_dp*x)
            END DO
            ! (b) pairs within the window whose occupations can differ
            DO n = 1, n_b - 1
               DO m = n + 1, n_b
                  IF (refine) EXIT
                  delta = eps(m, i_spin, i_cube) - eps(n, i_spin, i_cube)
                  pair_spread = MAX(0.5_dp*NORM2(vel(:, m, i_spin, i_cube) - vel(:, n, i_spin, i_cube))*r/ &
                                    REAL(MIN(cube_edge(i_cube), max_sub_cubes_per_edge_of_pairs), dp), &
                                    (vnorm(n, i_spin, i_cube) + vnorm(m, i_spin, i_cube))*r + curvature(n) + curvature(m))
                  IF (delta > 2.0_dp*e_window + pair_spread) CYCLE
                  ! only pairs with a band whose occupation changes within the cube; for the
                  ! others the sum is smooth and the level-0 mesh is as dense as the k mesh of GW
                  IF (ABS(eps(n, i_spin, i_cube) - mu(i_spin)) > occupation_reach*kT + energy_change(n) .AND. &
                      ABS(eps(m, i_spin, i_cube) - mu(i_spin)) > occupation_reach*kT + energy_change(m)) CYCLE
                  refine = pair_spread > resolved_energy_change*MAX(delta, kT)
               END DO
            END DO
         END DO
         IF (refine .AND. cube_level(i_cube) == max_level) THEN
            unresolved_weight = unresolved_weight + 1.0_dp/(REAL(n_level0, dp)*parts_of_split_cube**max_level)
         ELSE
            split(i_cube) = refine
         END IF
      END DO
      DEALLOCATE (curvature, energy_change, energy_spread)

      CALL timestop(handle)

   END SUBROUTINE adaptive_k_cubes_to_split

! **************************************************************************************************
!> \brief Chemical potential μ, one for both spins as in the SCF, with the electron count on the
!>        adaptive k mesh of the Fermi window, by Newton steps kept inside a bisection bracket of ± E_w
!>        around the previous μ; the bands below the window are occupied. The occupations are averaged over
!>        the sub-cubes of each cube with the energies extrapolated linearly with the band velocities.
!>        The cubes are distributed over the MPI ranks; Smearkp of smearing_utils needs all k points
!>        and bands on every rank, which does not fit up to 2e6 k points with 64 sub-cubes each.
!>        In a gap that is large compared with k_BT the number of electrons does not depend on μ within
!>        its numerical accuracy; μ then stays where it is, at the value of the SCF.
!>        Also returns the integrals at μ that tell whether the adaptive k mesh is converged.
!> \param para_env ...
!> \param cube_active ...
!> \param cube_level ...
!> \param cube_edge sub_cubes_per_edge
!> \param cube_weight ...
!> \param cube_k GW k point in whose cell each cube lies
!> \param eps ...
!> \param vel band velocities
!> \param mesh level-0 mesh
!> \param b_cart reciprocal lattice vectors in the columns
!> \param n_below number of bands below the window
!> \param index_of_minus_k GW k point -k
!> \param kT ...
!> \param electron_count number of electrons divided by the spin degeneracy
!> \param bracket ...
!> \param mu μ, the same for each spin
!> \param cell_occupation <f_nk'> over the cell of each GW k point, indexed (band of the window, k, spin)
!> \param carriers Σ_k Σ_n (-∂f_nk/∂ε), summed over the spins
!> \param drude Σ_k Σ_n (-∂f_nk/∂ε) v_a v_b, summed over the spins
! **************************************************************************************************
   SUBROUTINE chemical_potential_and_fermi_surface_integrals( &
      para_env, cube_active, cube_level, cube_edge, cube_weight, cube_k, eps, vel, mesh, b_cart, n_below, &
      index_of_minus_k, kT, &
      electron_count, bracket, mu, cell_occupation, carriers, drude)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      LOGICAL, INTENT(IN)                                :: cube_active(:)
      INTEGER, INTENT(IN)                                :: cube_level(:), cube_edge(:)
      REAL(KIND=dp), INTENT(IN)                          :: cube_weight(:)
      INTEGER, INTENT(IN)                                :: cube_k(:)
      REAL(KIND=dp), INTENT(IN)                          :: eps(:, :, :), vel(:, :, :, :)
      INTEGER, INTENT(IN)                                :: mesh(3)
      REAL(KIND=dp), INTENT(IN)                          :: b_cart(3, 3)
      INTEGER, INTENT(IN)                                :: n_below, index_of_minus_k(:)
      REAL(KIND=dp), INTENT(IN)                          :: kT, electron_count, bracket
      REAL(KIND=dp), INTENT(INOUT)                       :: mu(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: cell_occupation(:, :, :)
      REAL(KIND=dp), INTENT(OUT)                         :: carriers, drude(3, 3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'chemical_potential_and_fermi_surface_integrals'
      INTEGER, PARAMETER                                 :: max_iterations = 100
      REAL(KIND=dp), PARAMETER :: electron_tolerance = 1.0E-11_dp, largest_shift = 0.99_dp, &
         mu_tolerance = 1.0E-8_dp

      INTEGER                                            :: a, b, handle, i_cube, i_mine, i_spin, &
                                                            iter, n, n_mine
      INTEGER, ALLOCATABLE                               :: my_cubes(:)
      LOGICAL                                            :: converged
      REAL(KIND=dp)                                      :: counts(2), minus_df, missing_electrons, &
                                                            mu_high, mu_low, mu_new, mu_step, &
                                                            room, sub_weight
      REAL(KIND=dp), ALLOCATABLE                         :: occupation(:, :)

! μ is converged when its step is below mu_tolerance k_BT or the number of electrons is right within
! the fraction electron_tolerance, the accuracy of the sums over the cubes
! largest_shift: μ further than this fraction of the bracket from the previous μ is an error

      CALL timeset(routineN, handle)

      n_mine = COUNT(cube_active(para_env%mepos + 1::para_env%num_pe))
      ALLOCATE (my_cubes(n_mine))
      my_cubes(:) = PACK([(i_cube, i_cube=para_env%mepos + 1, SIZE(cube_active), para_env%num_pe)], &
                         cube_active(para_env%mepos + 1::para_env%num_pe))
      mu_low = mu(1) - bracket
      mu_high = mu(1) + bracket
      mu_new = mu(1)
      DO iter = 1, max_iterations
         ! electron count and its derivative with respect to μ
         counts(:) = 0.0_dp
         !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(NONE) SCHEDULE(DYNAMIC) REDUCTION(+:counts) &
         !$OMP SHARED(b_cart, eps, kT, cube_edge, cube_level, my_cubes, cube_weight, mesh, mu, mu_new, n_mine, vel) &
         !$OMP PRIVATE(i_cube, i_mine, i_spin, occupation, sub_weight)
         DO i_spin = 1, SIZE(mu)
            DO i_mine = 1, n_mine
               i_cube = my_cubes(i_mine)
               CALL occupations_of_sub_cubes(eps(:, i_spin, i_cube), vel(:, :, i_spin, i_cube), mesh, b_cart, &
                                             cube_level(i_cube), cube_edge(i_cube), mu_new, kT, occupation)
               sub_weight = cube_weight(i_cube)/REAL(cube_edge(i_cube)**3, dp)
               counts(1) = counts(1) + sub_weight*SUM(occupation)
               counts(2) = counts(2) + sub_weight*SUM(occupation*(1.0_dp - occupation))/kT
            END DO
         END DO
         !$OMP END PARALLEL DO
         CALL para_env%sum(counts)
         missing_electrons = electron_count - counts(1) - REAL(n_below*SIZE(mu), dp)
         converged = ABS(missing_electrons) <= electron_tolerance*electron_count
         IF (converged) EXIT
         ! Newton step if it stays inside the bracket, bisection otherwise
         IF (missing_electrons > 0.0_dp) THEN
            mu_low = mu_new
            room = mu_high - mu_new
         ELSE
            mu_high = mu_new
            room = mu_new - mu_low
         END IF
         IF (ABS(missing_electrons) < counts(2)*room) THEN
            mu_step = missing_electrons/counts(2)
         ELSE
            mu_step = 0.5_dp*(mu_low + mu_high) - mu_new
         END IF
         converged = ABS(mu_step) < mu_tolerance*kT
         mu_new = mu_new + mu_step
         IF (converged) EXIT
      END DO
      IF (.NOT. converged) THEN
         CPABORT("μ of the Fermi-window k mesh did not converge.")
      END IF
      IF (ABS(mu_new - mu(1)) > largest_shift*bracket) THEN
         CPABORT("μ of the Fermi-window k mesh is far from the μ of the SCF.")
      END IF
      mu(:) = mu_new

      ALLOCATE (cell_occupation(SIZE(eps, 1), SIZE(index_of_minus_k), SIZE(mu)), SOURCE=0.0_dp)
      carriers = 0.0_dp
      drude(:, :) = 0.0_dp
      DO i_spin = 1, SIZE(mu)
         DO i_mine = 1, n_mine
            i_cube = my_cubes(i_mine)
            CALL occupations_of_sub_cubes(eps(:, i_spin, i_cube), vel(:, :, i_spin, i_cube), mesh, b_cart, &
                                          cube_level(i_cube), cube_edge(i_cube), mu_new, kT, occupation)
            sub_weight = cube_weight(i_cube)/REAL(cube_edge(i_cube)**3, dp)
            cell_occupation(:, cube_k(i_cube), i_spin) = cell_occupation(:, cube_k(i_cube), i_spin) + &
                                                         sub_weight*SUM(occupation, 2)
            DO n = 1, SIZE(eps, 1)
               minus_df = sub_weight*SUM(occupation(n, :)*(1.0_dp - occupation(n, :)))/kT
               carriers = carriers + minus_df
               DO b = 1, 3
                  DO a = 1, 3
                     drude(a, b) = drude(a, b) + minus_df*vel(a, n, i_spin, i_cube)*vel(b, n, i_spin, i_cube)
                  END DO
               END DO
            END DO
         END DO
      END DO
      CALL para_env%sum(cell_occupation)
      ! the cubes at k and -k are represented by one of them, see half_of_level0_cubes
      cell_occupation(:, :, :) = 0.5_dp*SIZE(index_of_minus_k)*(cell_occupation + cell_occupation(:, index_of_minus_k, :))
      CALL para_env%sum(carriers)
      CALL para_env%sum(drude)
      DEALLOCATE (my_cubes)
      IF (ALLOCATED(occupation)) DEALLOCATE (occupation)

      CALL timestop(handle)

   END SUBROUTINE chemical_potential_and_fermi_surface_integrals

! **************************************************************************************************
!> \brief Occupations f_n at the sub-cubes of a cube of the adaptive k mesh, with the energies
!>        extrapolated linearly from the centre of the cube, ε_n + v_n·(k' - k).
!> \param eps ε_n at the centre of the cube
!> \param vel v_n at the centre of the cube
!> \param mesh level-0 mesh
!> \param b_cart reciprocal lattice vectors in the columns
!> \param level level of the cube
!> \param n_edge number of sub-cubes along an edge
!> \param mu ...
!> \param kT ...
!> \param occupation f_n, indexed (n, sub-cube)
! **************************************************************************************************
   SUBROUTINE occupations_of_sub_cubes(eps, vel, mesh, b_cart, level, n_edge, mu, kT, occupation)
      REAL(KIND=dp), INTENT(IN)                          :: eps(:), vel(:, :)
      INTEGER, INTENT(IN)                                :: mesh(3)
      REAL(KIND=dp), INTENT(IN)                          :: b_cart(3, 3)
      INTEGER, INTENT(IN)                                :: level, n_edge
      REAL(KIND=dp), INTENT(IN)                          :: mu, kT
      REAL(KIND=dp), ALLOCATABLE, INTENT(INOUT)          :: occupation(:, :)

      IF (ALLOCATED(occupation)) THEN
         IF (SIZE(occupation, 2) /= n_edge**3) DEALLOCATE (occupation)
      END IF
      IF (.NOT. ALLOCATED(occupation)) ALLOCATE (occupation(SIZE(eps), n_edge**3))
      occupation(:, :) = orbital_occupation(SPREAD(eps, 2, n_edge**3) + &
                                            MATMUL(TRANSPOSE(vel), sub_cube_offsets(b_cart, mesh, level, n_edge)) - mu, kT)

   END SUBROUTINE occupations_of_sub_cubes

! **************************************************************************************************
!> \brief Cartesian offsets of the centres of the sub-cubes of a cube of the adaptive k mesh of the
!>        Fermi window from the centre of the cube.
!> \param b_cart reciprocal lattice vectors in the columns
!> \param mesh level-0 mesh
!> \param level level of the cube
!> \param n_edge number of sub-cubes along an edge
!> \return ...
! **************************************************************************************************
   PURE FUNCTION sub_cube_offsets(b_cart, mesh, level, n_edge) RESULT(offsets)
      REAL(KIND=dp), INTENT(IN)                          :: b_cart(3, 3)
      INTEGER, INTENT(IN)                                :: mesh(3), level, n_edge
      REAL(KIND=dp)                                      :: offsets(3, n_edge**3)

      INTEGER                                            :: i, i_sub, j, l
      REAL(KIND=dp)                                      :: edge(3), position(n_edge)

      edge(:) = 1.0_dp/(REAL(mesh, dp)*2.0_dp**level)
      position(:) = (REAL([(i, i=1, n_edge)], dp) - 0.5_dp)/REAL(n_edge, dp) - 0.5_dp
      i_sub = 0
      DO i = 1, n_edge
         DO j = 1, n_edge
            DO l = 1, n_edge
               i_sub = i_sub + 1
               offsets(:, i_sub) = MATMUL(b_cart, [position(i), position(j), position(l)]*edge)
            END DO
         END DO
      END DO

   END FUNCTION sub_cube_offsets

! **************************************************************************************************
!> \brief Number of sub-cubes along the edges of the cubes of the adaptive k mesh of the Fermi window:
!>        the smallest of min_sub_cubes_per_edge, times 2, 4, ..., max_sub_cubes_per_edge for which
!>        the linear change of a band n near μ and of the energy difference of a pair within a sub-cube
!>        are small, with the half diagonal r of the cube and x = |ε_n - μ|/k_BT outside the cube:
!>
!>          |v_n| r/n_edge <= exp(x/2) k_BT,   |v_n - v_m| r/n_edge <= max(|ε_n - ε_m|, k_BT).
!>
!> \param cube_level ...
!> \param cube_active ...
!> \param eps ...
!> \param vel ...
!> \param vnorm ...
!> \param half_diagonal_level0 ...
!> \param kT ...
!> \param occupation_reach distance from μ in k_BT from which on a band is occupied or empty
!> \param mu ...
!> \return ...
! **************************************************************************************************
   PURE FUNCTION sub_cubes_per_edge(cube_level, cube_active, eps, vel, vnorm, half_diagonal_level0, kT, &
                                    occupation_reach, mu) RESULT(n_edge)
      INTEGER, INTENT(IN)                                :: cube_level(:)
      LOGICAL, INTENT(IN)                                :: cube_active(:)
      REAL(KIND=dp), INTENT(IN)                          :: eps(:, :, :), vel(:, :, :, :), &
                                                            vnorm(:, :, :), half_diagonal_level0, &
                                                            kT, occupation_reach, mu(:)
      INTEGER                                            :: n_edge(SIZE(cube_level))

      INTEGER                                            :: i_cube, i_spin, m, n
      REAL(KIND=dp)                                      :: r, smallest_n_edge, x

      n_edge(:) = min_sub_cubes_per_edge
      DO i_cube = 1, SIZE(cube_level)
         IF (.NOT. cube_active(i_cube)) CYCLE
         r = half_diagonal_level0/2.0_dp**cube_level(i_cube)
         smallest_n_edge = 0.0_dp
         DO i_spin = 1, SIZE(mu)
            DO n = 1, SIZE(eps, 1)
               x = MAX(0.0_dp, ABS(eps(n, i_spin, i_cube) - mu(i_spin)) - &
                       (NORM2(vel(:, n, i_spin, i_cube)) + vnorm(n, i_spin, i_cube))*r)/kT
               IF (x >= occupation_reach) CYCLE
               smallest_n_edge = MAX(smallest_n_edge, NORM2(vel(:, n, i_spin, i_cube))*r/(kT*EXP(0.5_dp*x)))
               DO m = 1, SIZE(eps, 1)
                  smallest_n_edge = MAX(smallest_n_edge, NORM2(vel(:, m, i_spin, i_cube) - vel(:, n, i_spin, i_cube))*r/ &
                                        MAX(ABS(eps(m, i_spin, i_cube) - eps(n, i_spin, i_cube)), kT))
               END DO
            END DO
         END DO
         DO WHILE (n_edge(i_cube) < max_sub_cubes_per_edge .AND. REAL(n_edge(i_cube), dp) < smallest_n_edge)
            n_edge(i_cube) = 2*n_edge(i_cube)
         END DO
      END DO

   END FUNCTION sub_cubes_per_edge

! **************************************************************************************************
!> \brief Add the pairs n ≠ m of one k point of the adaptive mesh or of the GW k mesh to the head of the
!>        Fermi window, see fermi_window_head_on_adaptive_k_mesh.
!> \param bs_env ...
!> \param operators_k AO matrices of eigenvectors_and_k_derivatives_of_batch
!> \param coeff eigenvectors per spin
!> \param eigenvalues ...
!> \param n_mo number of bands
!> \param k_weight ...
!> \param offsets sub-cubes, to which the energies of the window bands are extrapolated linearly with
!>        their velocities; the matrix elements U_nm are the ones of the k point
!> \param gw_k GW k point in whose cell the k point lies. Pairs of bands degenerate there are taken
!>        from the adaptive mesh alone, as the intraband terms, with which they mix when the
!>        eigenvectors are rotated within the degenerate space
!> \param on_adaptive_mesh .FALSE.: k point of the GW k mesh with the share (1 - s_nk)(1 - s_mk)
!> \param fine_mesh_share s_nk, see fine_mesh_share_of_bands
!> \param n_lo ...
!> \param n_hi ...
!> \param mu ...
!> \param volume ...
!> \param window_head Π_ab at the frequencies ω_j
! **************************************************************************************************
   SUBROUTINE add_k_point_to_window_head(bs_env, operators_k, coeff, eigenvalues, n_mo, k_weight, offsets, &
                                         gw_k, on_adaptive_mesh, fine_mesh_share, n_lo, n_hi, mu, volume, &
                                         window_head)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      COMPLEX(KIND=dp), INTENT(IN)                       :: operators_k(:, :, :), coeff(:, :, :)
      REAL(KIND=dp), INTENT(IN)                          :: eigenvalues(:, :)
      INTEGER, INTENT(IN)                                :: n_mo
      REAL(KIND=dp), INTENT(IN)                          :: k_weight, offsets(:, :)
      INTEGER, INTENT(IN)                                :: gw_k
      LOGICAL, INTENT(IN)                                :: on_adaptive_mesh
      INTEGER, INTENT(IN)                                :: n_lo
      REAL(KIND=dp), INTENT(IN)                          :: fine_mesh_share(n_lo:, :, :)
      INTEGER, INTENT(IN)                                :: n_hi
      REAL(KIND=dp), INTENT(IN)                          :: mu(:), volume
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: window_head(:, :, :)

      REAL(KIND=dp), PARAMETER                           :: series_below = 1.0E-2_dp

      COMPLEX(KIND=dp), ALLOCATABLE                      :: u(:, :, :)
      INTEGER                                            :: a, b, i_spin, i_sub, j_w, m, n, n_b, &
                                                            n_first, n_sub, n_w
      INTEGER, ALLOCATABLE                               :: group_end(:)
      REAL(KIND=dp)                                      :: delta, divided_difference, f_mid, g_mid, &
                                                            gw_mesh_share, kT, mesh_share, &
                                                            pair(3, 3), static_kernel, w_k
      REAL(KIND=dp), ALLOCATABLE :: d_occupation(:, :), d_occupation_m(:), eps_m(:), &
         eps_window(:, :), frequency(:), kernel(:), occupation(:, :), occupation_m(:)

! below series_below k_BT, the kernels of a pair are expanded in its energy difference

      kT = bs_env%temperature
      n_b = n_hi - n_lo + 1
      ! the frozen core bands are left out of the response, as in χ(iτ)
      n_first = bs_env%n_frozen_core_bands + 1
      n_sub = SIZE(offsets, 2)
      n_w = bs_env%num_time_freq_points
      ALLOCATE (occupation(n_b, n_sub), d_occupation(n_b, n_sub), eps_window(n_b, n_sub), kernel(n_w), &
                frequency(n_w), eps_m(n_sub), occupation_m(n_sub), d_occupation_m(n_sub), group_end(n_b), &
                u(3, n_mo - n_first + 1, n_b))
      frequency(:) = bs_env%time_frequency_grid%frequency(1:n_w)
      w_k = bs_env%spin_degeneracy*k_weight/(volume*REAL(n_sub, dp))
      DO i_spin = 1, bs_env%n_spin
         ! u(:, m, n) = U_nm with the bra m from n_first and the ket n from n_lo
         CALL band_velocity_matrix(operators_k, coeff(:, :, i_spin), &
                                   eigenvalues(:, i_spin), i_spin, n_first, n_mo, n_lo, n_hi, u)
         ! energies and occupations of the window bands at the sub-cubes
         DO i_sub = 1, n_sub
            DO n = 1, n_b
               eps_window(n, i_sub) = eigenvalues(n_lo + n - 1, i_spin) + &
                                      DOT_PRODUCT(REAL(u(:, n_lo + n - n_first, n), dp), offsets(:, i_sub))
            END DO
         END DO
         occupation(:, :) = orbital_occupation(eps_window(:, :) - mu(i_spin), kT)
         d_occupation(:, :) = -occupation(:, :)*(1.0_dp - occupation(:, :))/kT
         group_end(:) = bs_env%gwkp_env%degenerate_group_end(:, gw_k, i_spin)
         ! pairs of a window band n with every other band m of χ(iτ), each pair once; bands
         ! outside the window keep the energy of the cube centre. Pairs that are occupied or
         ! empty at all sub-cubes do not contribute.
         DO n = 1, n_b
            DO m = n_first, MIN(n_mo, bs_env%n_mo_retained)
               IF (m >= n_lo .AND. m <= n_lo + n - 1) CYCLE
               ! (1 - s_nk)(1 - s_mk), s_mk = 0 outside the window
               gw_mesh_share = 1.0_dp - fine_mesh_share(n_lo + n - 1, gw_k, i_spin)
               IF (m >= n_lo .AND. m <= n_hi) THEN
                  gw_mesh_share = gw_mesh_share*(1.0_dp - fine_mesh_share(m, gw_k, i_spin))
                  IF (m <= n_lo - 1 + group_end(n)) gw_mesh_share = 0.0_dp
                  eps_m(:) = eps_window(m - n_lo + 1, :)
                  occupation_m(:) = occupation(m - n_lo + 1, :)
                  d_occupation_m(:) = d_occupation(m - n_lo + 1, :)
               ELSE
                  eps_m(:) = eigenvalues(m, i_spin)
                  occupation_m(:) = orbital_occupation(eps_m(:) - mu(i_spin), kT)
                  d_occupation_m(:) = -occupation_m(:)*(1.0_dp - occupation_m(:))/kT
               END IF
               mesh_share = MERGE(1.0_dp - gw_mesh_share, gw_mesh_share, on_adaptive_mesh)
               IF (mesh_share == 0.0_dp) CYCLE
               IF (ALL(occupation(n, :) == occupation_m(:) .AND. &
                       d_occupation(n, :) == 0.0_dp .AND. d_occupation_m(:) == 0.0_dp)) CYCLE
               kernel(:) = 0.0_dp
               DO i_sub = 1, n_sub
                  delta = eps_m(i_sub) - eps_window(n, i_sub)
                  IF (ABS(delta) < series_below*kT) THEN
                     f_mid = orbital_occupation(0.5_dp*(eps_m(i_sub) + eps_window(n, i_sub)) - mu(i_spin), kT)
                     g_mid = f_mid*(1.0_dp - f_mid)
                     ! f'''/6 + f⁽⁵⁾ Δ²/240 with f''' = g(6g-1)/k_BT³, f⁽⁵⁾ = g(-120g²+30g-1)/k_BT⁵
                     static_kernel = g_mid*(6.0_dp*g_mid - 1.0_dp)/(6.0_dp*kT**3) + &
                                     g_mid*(-120.0_dp*g_mid**2 + 30.0_dp*g_mid - 1.0_dp)*delta**2/(240.0_dp*kT**5)
                     divided_difference = g_mid/kT
                  ELSE
                     static_kernel = 2.0_dp*(occupation(n, i_sub) - occupation_m(i_sub))/delta**3 + &
                                     (d_occupation(n, i_sub) + d_occupation_m(i_sub))/delta**2
                     divided_difference = (occupation(n, i_sub) - occupation_m(i_sub))/delta
                  END IF
                  DO j_w = 1, n_w
                     IF (frequency(j_w) > 0.0_dp) THEN
                        kernel(j_w) = kernel(j_w) + 2.0_dp*divided_difference/(delta**2 + frequency(j_w)**2)
                     ELSE
                        kernel(j_w) = kernel(j_w) + static_kernel
                     END IF
                  END DO
               END DO
               ! U_mn = U_nm*, so both orders give the same real symmetric part
               DO b = 1, 3
                  DO a = 1, 3
                     pair(a, b) = REAL(CONJG(u(a, m - n_first + 1, n))*u(b, m - n_first + 1, n), dp)
                  END DO
               END DO
               pair(:, :) = mesh_share*pair
               DO j_w = 1, n_w
                  window_head(:, :, j_w) = window_head(:, :, j_w) + w_k*kernel(j_w)*pair
               END DO
            END DO
         END DO
      END DO
      DEALLOCATE (d_occupation, d_occupation_m, eps_m, eps_window, frequency, group_end, kernel, occupation, &
                  occupation_m, u)

   END SUBROUTINE add_k_point_to_window_head

! **************************************************************************************************
!> \brief U^a_nm = <m|∂H/∂k_a - ε_m ∂S/∂k_a|n> + i (ε_m - ε_n) <m|d_a|n> of the bra bands
!>        first_bra, ..., last_bra and the ket bands first_ket, ..., last_ket; d_nm = -i U_nm/(ε_m - ε_n)
!>        is the dipole of gw_gamma_transition_moments.
!> \param operators_k AO matrices of eigenvectors_and_k_derivatives_of_batch
!> \param coeff eigenvectors
!> \param eigenvalues ...
!> \param i_spin ...
!> \param first_bra ...
!> \param last_bra ...
!> \param first_ket ...
!> \param last_ket ...
!> \param u U^a_nm in u(a, m - first_bra + 1, n - first_ket + 1)
! **************************************************************************************************
   SUBROUTINE band_velocity_matrix(operators_k, coeff, eigenvalues, i_spin, first_bra, last_bra, &
                                   first_ket, last_ket, u)
      COMPLEX(KIND=dp), INTENT(IN)                       :: operators_k(:, :, :), coeff(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: eigenvalues(:)
      INTEGER, INTENT(IN)                                :: i_spin, first_bra, last_bra, first_ket, &
                                                            last_ket
      COMPLEX(KIND=dp), INTENT(OUT)                      :: u(:, :, :)

      COMPLEX(KIND=dp), ALLOCATABLE                      :: projected(:, :, :)
      INTEGER                                            :: a, i_op, m, n, n_bra, n_ket
      INTEGER, DIMENSION(3)                              :: operator_index

      n_bra = last_bra - first_bra + 1
      n_ket = last_ket - first_ket + 1
      ALLOCATE (projected(n_bra, n_ket, 3))
      DO a = 1, 3
         ! ∂H/∂k_a, ∂S/∂k_a, d_a
         operator_index(:) = [3*(1 + i_spin) + a, a, 3 + a]
         DO i_op = 1, 3
            CALL project_operator_on_bands(operators_k(:, :, operator_index(i_op)), &
                                           coeff(:, first_bra:last_bra), coeff(:, first_ket:last_ket), &
                                           projected(:, :, i_op))
         END DO
         DO n = 1, n_ket
            DO m = 1, n_bra
               u(a, m, n) = projected(m, n, 1) - eigenvalues(first_bra + m - 1)*projected(m, n, 2) + &
                            gaussi*(eigenvalues(first_bra + m - 1) - eigenvalues(first_ket + n - 1))* &
                            projected(m, n, 3)
            END DO
         END DO
      END DO
      DEALLOCATE (projected)

   END SUBROUTINE band_velocity_matrix

! **************************************************************************************************
!> \brief Bloch sums of AO-image column slices for a batch of k points with one GEMM each,
!>        X(k) = Σ_R (w_re(R,k) + i w_im(R,k)) X(R).
!> \param images X(R), indexed (row, owned column, image)
!> \param weight_re ...
!> \param weight_im ...
!> \param n_batch number of k points
!> \param bloch X(k), indexed (row, owned column, k)
! **************************************************************************************************
   SUBROUTINE bloch_sum_columns(images, weight_re, weight_im, n_batch, bloch)
      REAL(dp), INTENT(IN)                               :: images(:, :, :), weight_re(:, :), &
                                                            weight_im(:, :)
      INTEGER, INTENT(IN)                                :: n_batch
      COMPLEX(dp), INTENT(INOUT)                         :: bloch(:, :, :)

      INTEGER                                            :: n_img, n_values
      REAL(dp), ALLOCATABLE                              :: sum_im(:, :), sum_re(:, :)

      n_values = SIZE(images, 1)*SIZE(images, 2)
      n_img = SIZE(images, 3)
      IF (n_values == 0) RETURN
      ALLOCATE (sum_re(n_values, n_batch), sum_im(n_values, n_batch))
      CALL dgemm('N', 'N', n_values, n_batch, n_img, 1.0_dp, images, n_values, weight_re, SIZE(weight_re, 1), &
                 0.0_dp, sum_re, n_values)
      CALL dgemm('N', 'N', n_values, n_batch, n_img, 1.0_dp, images, n_values, weight_im, SIZE(weight_im, 1), &
                 0.0_dp, sum_im, n_values)
      bloch(:, :, 1:n_batch) = RESHAPE(CMPLX(sum_re, sum_im, KIND=dp), [SIZE(images, 1), SIZE(images, 2), n_batch])
      DEALLOCATE (sum_re, sum_im)
   END SUBROUTINE bloch_sum_columns

! **************************************************************************************************
!> \brief Project an AO operator between two sets of MOs, C_bra^H X C_ket.
!> \param operator_ao ...
!> \param coeff_bra MO coefficients of the bra bands
!> \param coeff_ket MO coefficients of the ket bands
!> \param projected ...
! **************************************************************************************************
   SUBROUTINE project_operator_on_bands(operator_ao, coeff_bra, coeff_ket, projected)
      COMPLEX(dp), INTENT(IN)                            :: operator_ao(:, :), coeff_bra(:, :), &
                                                            coeff_ket(:, :)
      COMPLEX(dp), INTENT(OUT)                           :: projected(:, :)

      COMPLEX(dp), ALLOCATABLE                           :: work(:, :)
      INTEGER                                            :: n_ao, n_bra, n_ket

      n_ao = SIZE(operator_ao, 1)
      n_bra = SIZE(coeff_bra, 2)
      n_ket = SIZE(coeff_ket, 2)
      ALLOCATE (work(n_ao, n_ket))
      CALL zgemm('N', 'N', n_ao, n_ket, n_ao, z_one, operator_ao, n_ao, coeff_ket, n_ao, &
                 z_zero, work, n_ao)
      CALL zgemm('C', 'N', n_bra, n_ket, n_ao, z_one, coeff_bra, n_ao, work, n_ao, z_zero, &
                 projected, n_bra)
      DEALLOCATE (work)
   END SUBROUTINE project_operator_on_bands

! **************************************************************************************************
!> \brief Collect SCF and position-operator image cells, including mirrored images.
!> \param kp_a ...
!> \param kp_b ...
!> \param index_to_cell ...
!> \param cell_to_index ...
! **************************************************************************************************
   SUBROUTINE gw_gamma_cell_index_union(kp_a, kp_b, index_to_cell, cell_to_index)
      TYPE(kpoint_type), POINTER                         :: kp_a, kp_b
      INTEGER, DIMENSION(:, :), POINTER                  :: index_to_cell
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index

      INTEGER                                            :: i, ic, isgn, n
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: list
      INTEGER, DIMENSION(3)                              :: image, max_image
      INTEGER, DIMENSION(:, :), POINTER                  :: itc_a, itc_b

      NULLIFY (itc_a, itc_b)
      CALL get_kpoint_info(kp_a, index_to_cell=itc_a)
      CALL get_kpoint_info(kp_b, index_to_cell=itc_b)
      CPASSERT(ASSOCIATED(itc_a) .AND. ASSOCIATED(itc_b))
      DO i = 1, 3
         max_image(i) = MAX(MAXVAL(ABS(itc_a(i, :))), MAXVAL(ABS(itc_b(i, :))))
      END DO
      ALLOCATE (cell_to_index(-max_image(1):max_image(1), -max_image(2):max_image(2), &
                              -max_image(3):max_image(3)), source=0)
      ALLOCATE (list(3, 2*(SIZE(itc_a, 2) + SIZE(itc_b, 2))))
      n = 0
      DO isgn = 1, -1, -2
         DO ic = 1, SIZE(itc_a, 2)
            image = isgn*itc_a(:, ic)
            IF (cell_to_index(image(1), image(2), image(3)) /= 0) CYCLE
            n = n + 1
            cell_to_index(image(1), image(2), image(3)) = n
            list(:, n) = image
         END DO
      END DO
      DO isgn = 1, -1, -2
         DO ic = 1, SIZE(itc_b, 2)
            image = isgn*itc_b(:, ic)
            IF (cell_to_index(image(1), image(2), image(3)) /= 0) CYCLE
            n = n + 1
            cell_to_index(image(1), image(2), image(3)) = n
            list(:, n) = image
         END DO
      END DO
      ALLOCATE (index_to_cell(3, n))
      index_to_cell = list(:, 1:n)
      DEALLOCATE (list)
   END SUBROUTINE gw_gamma_cell_index_union

! **************************************************************************************************
!> \brief Zero-wave-vector Fourier value of the selected RI metric kernel.
!> \param ri_metric ...
!> \return ...
! **************************************************************************************************
   FUNCTION ri_metric_head_zero(ri_metric) RESULT(head)
      TYPE(coulomb_operator_type), INTENT(IN)            :: ri_metric
      REAL(KIND=dp)                                      :: head

      IF (ri_metric%potential_type == do_potential_short) THEN
         IF (ri_metric%omega <= 0.0_dp) THEN
            CPABORT('RI attenuation must be positive')
         END IF
         head = pi/ri_metric%omega**2
      ELSE
         IF (ri_metric%potential_type /= do_potential_truncated) THEN
            CPABORT('Unsupported RI metric')
         END IF
         head = twopi*ri_metric%cutoff_radius**2
      END IF
   END FUNCTION ri_metric_head_zero

END MODULE gw_ri_rs_kp_q0_corr
