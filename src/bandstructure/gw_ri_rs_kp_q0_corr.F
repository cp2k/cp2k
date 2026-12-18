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
   USE auto_ri_types,                   ONLY: auto_ri_contraction_of_all_atoms,&
                                              auto_ri_contraction_of_atom,&
                                              auto_ri_type
   USE cell_types,                      ONLY: cell_type,&
                                              get_cell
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
   USE mathlib,                         ONLY: diag_complex,&
                                              gauss_legendre,&
                                              get_pseudo_inverse_diag,&
                                              inv_3x3,&
                                              vector_product
   USE message_passing,                 ONLY: mp_comm_split_type_shared,&
                                              mp_comm_type,&
                                              mp_mem_avail_per_rank_GB,&
                                              mp_para_env_type
   USE parallel_gemm_api,               ONLY: parallel_gemm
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
        X_ll_fft_type, charges_of_ri_functions, complex_bytes, ll_indices, local_complex_power, &
        mo_coefficients_of_rank, regularized_inverse_eigenvalues, regularized_metric_inverse, &
        ri_2c_integrals_cells_to_q, ri_2c_integrals_of_all_cells, rows_of_rank
   USE util,                            ONLY: sort
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'gw_ri_rs_kp_q0_corr'

   PUBLIC :: add_gamma_corr_ll, gamma_point_correction, prepare_ri_rs_gamma_correction, &
             q_mesh_and_gamma_shell_average, singular_head_cell_coefficients, ri_metric_head_zero

   ! Below |a L| = taylor_switch, radial phase moments use their Taylor series.
   REAL(KIND=dp), PARAMETER :: taylor_switch = 1.0E-4_dp
   INTEGER, PARAMETER :: gamma_reduce_elements = INT(32.0_dp*1024.0_dp**2/complex_bytes)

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

      INTEGER                                            :: handle, i_image, i_spin, n_img
      LOGICAL                                            :: created_scf_image_map
      TYPE(dbcsr_p_type), POINTER                        :: matrix_h(:, :), matrix_s(:, :)
      TYPE(gwkp_type), POINTER                           :: gwkp_env
      TYPE(kpoint_type), POINTER                         :: kpoints_all, kpoints_scf
      TYPE(neighbor_list_set_p_type), POINTER            :: sab_all(:), sab_kp(:)

      CALL timeset(routineN, handle)

      CPASSERT(.NOT. ALLOCATED(bs_env%gwkp_env))
      ALLOCATE (bs_env%gwkp_env)
      gwkp_env => bs_env%gwkp_env
      ALLOCATE (gwkp_env%eigenvalues_G(bs_env%n_ao, bs_env%nkp_scf_desymm, bs_env%n_spin))
      gwkp_env%eigenvalues_G(:, :, :) = bs_env%eigenval_scf(:, 1:bs_env%nkp_scf_desymm, :)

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
!> \brief Γ-point correction: head and wing coefficients, integrated over the Brillouin zone.
!> The q → 0 limit of the dielectric function is computed along the directions q̂ of the angular
!> integration rule and of the χ/W mesh points. Head and wings follow from the SCF transition
!> dipoles, the other elements from Z_lP(q=0), fitted at q = 0 with all Gaussian RI functions.
!> \param bs_env ...
!> \param qs_env ...
!> \param gwkp_env RI-RS work data and Γ-point correction.
! **************************************************************************************************
   SUBROUTINE gamma_point_correction(bs_env, qs_env, gwkp_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(gwkp_type), INTENT(INOUT)                     :: gwkp_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gamma_point_correction'

      COMPLEX(KIND=dp)                                   :: eps_00, pi_00, pi_00_gw_k_mesh, pi_q(3), &
                                                            q_direction_complex(3), &
                                                            schur_contribution, schur_denom
      COMPLEX(KIND=dp), ALLOCATABLE :: dense_head(:, :, :), dipole(:, :, :, :, :), &
         eps_P_cartesian(:, :), F_external(:, :), F_response_cartesian(:, :), F_zero(:, :), &
         intraband_head(:, :, :), metric_ref_zero(:, :), metric_rows(:, :), metric_zero(:, :), &
         pi_cartesian(:, :), response_cartesian(:, :), schur_cartesian(:, :), time_head(:, :, :), &
         time_head_gw_k_mesh(:, :, :), time_response(:, :, :), V_sqrt_zero(:, :)
      COMPLEX(KIND=dp), DIMENSION(3, 3)                  :: pi_cartesian_gw_k_mesh
      INTEGER                                            :: first_row, handle, i_cartesian, &
                                                            i_direction, i_image, ikp, ispin, &
                                                            j_cartesian, j_w, n_angular, &
                                                            n_directions, n_grid, t
      INTEGER, ALLOCATABLE                               :: image_point(:), metric_cells(:, :)
      INTEGER, DIMENSION(2)                              :: first_empty, last_occupied
      LOGICAL                                            :: is_slab, wigner_seitz
      REAL(KIND=dp)                                      :: cosine_weight, q_norm, slab_b(3, 2), &
                                                            thomas_fermi_k2, volume
      REAL(KIND=dp), ALLOCATABLE :: angular_directions(:, :), angular_radii(:), &
         angular_weights(:), directions(:, :), free_carrier_screening(:), head_response(:, :), &
         image_weights(:), q_images(:, :), q_mesh(:, :), shell_weights(:), xi(:)
      TYPE(cp_fm_type), ALLOCATABLE                      :: fm_metric(:)

      CALL timeset(routineN, handle)

      is_slab = ALL(bs_env%periodic == [1, 1, 0])
      ! All-electron GW: Σˣ takes the Ewald V(q = 0) without its Γ-point correction. The Γ-point
      ! correction of W must then have the point symmetry of the crystal by itself, so it is
      ! integrated over the Wigner-Seitz cell of the reciprocal lattice; the direction-dependent
      ! part
      ! of the parallelepiped |q_i| <= 1/2 cancels only against the same part in Σˣ.
      wigner_seitz = bs_env%n_frozen_core_bands > 0 .AND. .NOT. is_slab
      volume = bs_env%ri_rs%cell%deth
      IF (is_slab) THEN
         CALL slab_reciprocal_vectors(bs_env, slab_b, volume)
         CALL slab_cell_face_directions(bs_env, angular_directions, angular_weights, angular_radii)
      ELSE IF (wigner_seitz) THEN
         CALL wigner_seitz_cell_directions(bs_env, angular_directions, angular_weights, &
                                           angular_radii)
      ELSE
         CALL gamma_cell_face_directions(bs_env, angular_directions, angular_weights, angular_radii)
      END IF
      n_angular = SIZE(angular_weights)
      IF (bs_env%unit_nr > 0) THEN
         WRITE (bs_env%unit_nr, '(T2,A,T72,I10)') &
            'Number of angular points for the Γ-point correction of W:', n_angular
      END IF
      ! Directions: the angular rule, then q/|q| of the images of the mesh points (zero vector for q
      ! = 0).
      CALL q_mesh_and_gamma_shell_average(bs_env, q_mesh, shell_weights)
      CALL q_mesh_images(bs_env, q_mesh, wigner_seitz, q_images, image_weights, image_point)
      n_directions = n_angular + SIZE(q_images, 2)
      ALLOCATE (directions(3, n_directions), SOURCE=0.0_dp)
      directions(:, 1:n_angular) = angular_directions
      DEALLOCATE (angular_directions)
      DO i_image = 1, SIZE(q_images, 2)
         q_norm = NORM2(q_images(:, i_image))
         IF (q_norm > 1.0E-8_dp) directions(:, n_angular + i_image) = q_images(:, i_image)/q_norm
      END DO
      ALLOCATE (head_response(n_directions, bs_env%num_time_freq_points))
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

      ! Bands 1, ..., last_occupied enter G(-iτ), bands first_empty, ..., n_mo G(+iτ); at T = 0
      ! n_occ and n_occ + 1.
      DO ispin = 1, bs_env%n_spin
         CALL occupied_and_empty_band_range(bs_env, gwkp_env%eigenvalues_G(:, :, ispin), ispin, &
                                            last_occupied(ispin), first_empty(ispin))
      END DO
      ! Γ-correction matrix elements in the actual SCF MO gauge.  q_x cancels analytically against
      ! the 1/q and 1/q² factors, so q_x=1 is used after the limit has been taken.
      IF (ALLOCATED(bs_env%cfm_mo_coeff_kp_valence)) THEN
         ! all-electron GW: the transition moments need the eigenvectors of H(k); the orbitals
         ! projected onto the valence basis are none (∂H/∂k of the hard functions does not cancel)
         CALL gw_gamma_transition_moments(bs_env, gwkp_env, bs_env%kpoints_scf_desymm, &
                                          bs_env%cfm_mo_coeff_kp(1:bs_env%nkp_scf_desymm, :), &
                                          gwkp_env%eigenvalues_G, last_occupied(1:bs_env%n_spin), &
                                          first_empty(1:bs_env%n_spin), volume, dipole, &
                                          intraband_head, &
                                          dense_head)
      ELSE
         CALL gw_gamma_transition_moments(bs_env, gwkp_env, bs_env%kpoints_scf_desymm, &
                                          bs_env%cfm_mo_coeff_kp(1:bs_env%nkp_scf_desymm, :), &
                                          gwkp_env%eigenvalues_G, last_occupied(1:bs_env%n_spin), &
                                          first_empty(1:bs_env%n_spin), volume, dipole, &
                                          intraband_head)
      END IF
      ! Static screening of the free carriers at the electronic temperature (Thomas-Fermi, Debye),
      !
      !   3D: ε_00(q, ω = 0) = ... + k²/q²,  k² = 4π s/V Σ_k w_k Σ_n (-∂f_nk/∂ε)
      !   2D: ε_00(q, ω = 0) = ... + κ/q,    κ  = 2π s/A Σ_k w_k Σ_n (-∂f_nk/∂ε)
      !
      thomas_fermi_k2 = 0.0_dp
      IF (bs_env%temperature > 0.0_dp) THEN
         ALLOCATE (xi(bs_env%n_ao))
         DO ispin = 1, bs_env%n_spin
            DO ikp = 1, bs_env%nkp_scf_desymm
               xi(:) = gwkp_env%eigenvalues_G(:, ikp, ispin) - bs_env%e_fermi(ispin)
               thomas_fermi_k2 = thomas_fermi_k2 + &
                                 bs_env%kpoints_scf_desymm%wkp(ikp)/bs_env%temperature* &
                                 SUM(orbital_occupation(xi, bs_env%temperature)* &
                                     orbital_occupation(-xi, bs_env%temperature))
            END DO
         END DO
         thomas_fermi_k2 = fourpi*bs_env%spin_degeneracy*thomas_fermi_k2/volume
         DEALLOCATE (xi)
      END IF
      ! k² in 3D, κ = k²/2 in 2D (volume is the area of a slab), at ω = 0 only
      ALLOCATE (free_carrier_screening(bs_env%num_time_freq_points), SOURCE=0.0_dp)
      WHERE (bs_env%time_frequency_grid%frequency == 0.0_dp) &
         free_carrier_screening = MERGE(0.5_dp, 1.0_dp, is_slab)*thomas_fermi_k2
      IF (bs_env%unit_nr > 0 .AND. bs_env%temperature > 0.0_dp .AND. is_slab) THEN
         WRITE (bs_env%unit_nr, '(T2,A,T61,F20.6)') &
            'Γ-point correction: 2D Thomas-Fermi wave vector (1/Å)', 0.5_dp*thomas_fermi_k2/angstrom
      ELSE IF (bs_env%unit_nr > 0 .AND. bs_env%temperature > 0.0_dp) THEN
         WRITE (bs_env%unit_nr, '(T2,A,T61,F20.6)') &
            'Γ-point correction: Thomas-Fermi wave vector (1/Å)', SQRT(thomas_fermi_k2)/angstrom
         WRITE (bs_env%unit_nr, '(T2,A,T61,F20.6)') 'Γ-point correction: plasma frequency (eV)', &
            SQRT(fourpi*REAL(intraband_head(1, 1, bs_env%num_time_freq_points) + &
                             intraband_head(2, 2, bs_env%num_time_freq_points) + &
                             intraband_head(3, 3, bs_env%num_time_freq_points), dp)/3.0_dp)* &
            bs_env%time_frequency_grid%frequency(bs_env%num_time_freq_points)*evolt
      END IF

      ALLOCATE (eps_P_cartesian(bs_env%n_RI, 3), pi_cartesian(3, 3), &
                response_cartesian(bs_env%n_RI, 3), schur_cartesian(3, 3), &
                F_response_cartesian(bs_env%n_RI, 3))
      ALLOCATE (gwkp_env%gamma_correction%wing_cartesian(bs_env%ri_rs%n_grid_points, 3, &
                                                         bs_env%num_time_freq_points))
      n_grid = bs_env%ri_rs%n_grid_points
      CALL accumulate_time_state(bs_env, gwkp_env%psi_lm_k, dipole, volume, last_occupied, &
                                 first_empty, first_row, time_response, time_head)
      IF (ALLOCATED(dense_head)) THEN
         IF (bs_env%unit_nr > 0) THEN
            WRITE (bs_env%unit_nr, '(T2,A,T61,F10.3,F10.3)') &
               'Head of χ(q → 0, τ_1), Tr/3, GW k mesh and dense k mesh:', &
               REAL(time_head(1, 1, 1) + time_head(2, 2, 1) + time_head(3, 3, 1), dp)/3.0_dp, &
               REAL(dense_head(1, 1, 1) + dense_head(2, 2, 1) + dense_head(3, 3, 1), dp)/3.0_dp
         END IF
         ! The wings come from the transitions of the GW k mesh, which bias the head and the
         ! local-field term E†B⁻¹E in the same way: the macroscopic susceptibility of the GW k mesh,
         ! local fields included, is scaled by the ratio of the heads of the dense and the GW k
         ! mesh.
         CALL MOVE_ALLOC(time_head, time_head_gw_k_mesh)
         CALL MOVE_ALLOC(dense_head, time_head)
      END IF
      CALL metric_grid_rows(bs_env%ri_rs_kp%Z_lP_zero(:, 2:, 1), F_zero, first_row, SIZE(time_response, 1), metric_rows)
      DO j_w = 1, bs_env%num_time_freq_points
         CALL gamma_ao_time_response(bs_env, time_response(:, :n_grid, :), time_response(:, n_grid + 1:, :), &
                                     time_head, metric_rows, first_row, j_w, &
                                     eps_P_cartesian, pi_cartesian, response_cartesian)
         ! pairs (n,m) with |ε_m - ε_n| ≤ k_BT, including the intraband Drude term, summed
         ! analytically in frequency for ω_j > 0
         pi_cartesian(:, :) = pi_cartesian + intraband_head(:, :, j_w)
         CALL zgemm('C', 'N', 3, 3, bs_env%n_RI, CMPLX(fourpi, 0.0_dp, dp), &
                    eps_P_cartesian, bs_env%n_RI, response_cartesian, bs_env%n_RI, &
                    z_zero, schur_cartesian, 3)
         ! The 2D Coulomb kernel is 2π/q, the 3D one 4π/q².
         CALL zgemm('N', 'N', bs_env%n_RI, 3, bs_env%n_RI, z_one, &
                    F_external, bs_env%n_RI, response_cartesian, bs_env%n_RI, &
                    z_zero, F_response_cartesian, bs_env%n_RI)
         CALL zgemm('N', 'N', bs_env%ri_rs%n_grid_points, 3, bs_env%n_RI, &
                    CMPLX(MERGE(twopi, fourpi, is_slab)/ri_metric_head_zero(bs_env%ri_metric), 0.0_dp, dp), &
                    bs_env%ri_rs_kp%Z_lP_zero(:, 2:, 1), bs_env%ri_rs%n_grid_points, F_response_cartesian, bs_env%n_RI, &
                    z_zero, gwkp_env%gamma_correction%wing_cartesian(:, :, j_w), bs_env%ri_rs%n_grid_points)
         IF (ALLOCATED(time_head_gw_k_mesh)) THEN
            pi_cartesian_gw_k_mesh(:, :) = z_zero
            DO t = 1, bs_env%num_time_freq_points
               cosine_weight = bs_env%time_frequency_grid%cosine_time_to_frequency(j_w, t)
               pi_cartesian_gw_k_mesh(:, :) = pi_cartesian_gw_k_mesh + &
                                              cosine_weight*time_head_gw_k_mesh(:, :, t)
            END DO
         END IF
         DO i_direction = 1, n_directions
            q_direction_complex(:) = CMPLX(directions(:, i_direction), 0.0_dp, dp)
            pi_q(:) = MATMUL(pi_cartesian, q_direction_complex)
            pi_00 = DOT_PRODUCT(q_direction_complex, pi_q)
            eps_00 = z_one + fourpi*pi_00
            schur_contribution = z_zero
            DO j_cartesian = 1, 3
               DO i_cartesian = 1, 3
                  schur_contribution = schur_contribution + &
                                       CONJG(q_direction_complex(i_cartesian))* &
                                       schur_cartesian(i_cartesian, j_cartesian)*q_direction_complex(j_cartesian)
               END DO
            END DO
            IF (is_slab) THEN
               ! A(d,ω) = d†[α - E† B⁻¹ E]d is the screened 2D polarizability.
               head_response(i_direction, j_w) = MAX(0.0_dp, REAL(pi_00 - schur_contribution/fourpi, dp))
               CYCLE
            END IF
            IF (ALLOCATED(time_head_gw_k_mesh)) THEN
               pi_00_gw_k_mesh = DOT_PRODUCT(q_direction_complex, MATMUL(pi_cartesian_gw_k_mesh, &
                                                                         q_direction_complex))
               ! The image q = 0 has the direction d = 0, where both heads vanish.
               IF (REAL(pi_00_gw_k_mesh, dp) > 0.0_dp) THEN
                  schur_contribution = schur_contribution*REAL(pi_00, dp)/REAL(pi_00_gw_k_mesh, dp)
               END IF
            END IF
            schur_denom = eps_00 - schur_contribution
            IF (REAL(schur_denom, dp) <= 0.0_dp) THEN
               CPABORT("Gamma dielectric Schur complement is not positive")
            END IF
            ! The Schur complement is a Hermitian quadratic form in the real d, so ε⁻¹_00(d) is real.
            head_response(i_direction, j_w) = REAL(z_one/schur_denom, dp)
         END DO

      END DO

      CALL gamma_corr_cell_integrals(bs_env, directions, angular_weights, angular_radii, q_images, &
                                     image_weights, image_point, shell_weights, head_response, &
                                     free_carrier_screening, wigner_seitz, &
                                     gwkp_env%gamma_correction)
      DEALLOCATE (angular_radii, angular_weights, directions, free_carrier_screening, &
                  head_response, image_point, image_weights, intraband_head, q_images, q_mesh, &
                  shell_weights)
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
!> \brief Angular cubature over the Brillouin zone, the parallelepiped |q_i| <= 1/2 in
!> fractional coordinates. The face Jacobian is Ω_BZ/(8 r³).
!> \param bs_env ...
!> \param directions ...
!> \param weights ...
!> \param radii ...
! **************************************************************************************************
   SUBROUTINE gamma_cell_face_directions(bs_env, directions, weights, radii)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: directions(:, :), weights(:), radii(:)

      INTEGER                                            :: face, i, ia, ib, j, k, n, n_angular, &
                                                            sign_index
      REAL(KIND=dp)                                      :: bmat(3, 3), q(3), qfrac(3), volume
      REAL(KIND=dp), ALLOCATABLE                         :: nodes(:), rule_weights(:)

      ! Over a face, the phase exp(-iqR) runs through up to N/2 periods for the largest cells
      ! |R_i| = N/2; 2N Gauss-Legendre nodes per face direction integrate it to machine precision.
      n = MAX(18, 2*MAXVAL(bs_env%nkp_grid_chi_eps_W_orig))
      n_angular = 6*n*n
      volume = bs_env%ri_rs%cell%deth
      bmat = twopi*TRANSPOSE(inv_3x3(bs_env%hmat))
      ALLOCATE (nodes(n), rule_weights(n))
      CALL gauss_legendre(n, nodes, rule_weights)
      ALLOCATE (directions(3, n_angular), weights(n_angular), radii(n_angular))
      face = 0
      DO i = 1, 3
         j = MODULO(i, 3) + 1
         k = MODULO(i + 1, 3) + 1
         DO sign_index = -1, 1, 2
            DO ia = 1, n
               DO ib = 1, n
                  face = face + 1
                  qfrac(i) = 0.5_dp*REAL(sign_index, dp)
                  qfrac(j) = 0.5_dp*nodes(ia)
                  qfrac(k) = 0.5_dp*nodes(ib)
                  q = MATMUL(bmat, qfrac)
                  radii(face) = NORM2(q)
                  directions(:, face) = q/radii(face)
                  weights(face) = (twopi**3/volume)/(8.0_dp*fourpi*radii(face)**3)* &
                                  rule_weights(ia)*rule_weights(ib)
               END DO
            END DO
         END DO
      END DO
      CPASSERT(face == n_angular)
      DEALLOCATE (nodes, rule_weights)
   END SUBROUTINE gamma_cell_face_directions

! **************************************************************************************************
!> \brief Angular rule over the Wigner-Seitz cell of the reciprocal lattice (3D): Gauss-Legendre in
!> cos θ times a uniform φ rule, the weights are the solid angle over 4π. The radius along d is the
!> distance to the nearest Bragg plane, min over G with d·G > 0 of |G|²/(2 d·G).
!> \param bs_env ...
!> \param directions ...
!> \param weights ...
!> \param radii ...
! **************************************************************************************************
   SUBROUTINE wigner_seitz_cell_directions(bs_env, directions, weights, radii)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: directions(:, :), weights(:), radii(:)

      INTEGER                                            :: g1, g2, g3, i_direction, i_phi, i_theta, &
                                                            n_phi, n_theta
      REAL(KIND=dp)                                      :: bmat(3, 3), g(3), phi, projection, &
                                                            sin_theta
      REAL(KIND=dp), ALLOCATABLE                         :: cos_theta(:), theta_weights(:)

      ! exp(-iqR) runs through up to N/2 periods over the zone; 24 polar nodes give the Γ correction
      ! of ZnO on 3x3x3 to 1 meV (24 vs 40).
      n_theta = MAX(24, 4*MAXVAL(bs_env%nkp_grid_chi_eps_W_orig))
      n_phi = 2*n_theta
      bmat = twopi*TRANSPOSE(inv_3x3(bs_env%hmat))
      ALLOCATE (cos_theta(n_theta), theta_weights(n_theta))
      CALL gauss_legendre(n_theta, cos_theta, theta_weights)
      ALLOCATE (directions(3, n_theta*n_phi), weights(n_theta*n_phi), radii(n_theta*n_phi))
      i_direction = 0
      DO i_theta = 1, n_theta
         sin_theta = SQRT(1.0_dp - cos_theta(i_theta)**2)
         DO i_phi = 1, n_phi
            i_direction = i_direction + 1
            phi = twopi*(REAL(i_phi, dp) - 0.5_dp)/REAL(n_phi, dp)
            directions(:, i_direction) = [sin_theta*COS(phi), sin_theta*SIN(phi), &
                                          cos_theta(i_theta)]
            weights(i_direction) = theta_weights(i_theta)/REAL(2*n_phi, dp)
            radii(i_direction) = HUGE(1.0_dp)
            DO g1 = -2, 2
               DO g2 = -2, 2
                  DO g3 = -2, 2
                     g(:) = MATMUL(bmat, REAL([g1, g2, g3], dp))
                     projection = DOT_PRODUCT(directions(:, i_direction), g)
                     IF (projection > 1.0E-12_dp) THEN
                        radii(i_direction) = MIN(radii(i_direction), &
                                                 0.5_dp*DOT_PRODUCT(g, g)/projection)
                     END IF
                  END DO
               END DO
            END DO
         END DO
      END DO
      DEALLOCATE (cos_theta, theta_weights)
   END SUBROUTINE wigner_seitz_cell_directions

! **************************************************************************************************
!> \brief Images q + G of the mesh points at which the Γ-correction model is evaluated. On the
!> parallelepiped |q_i| <= 1/2 every mesh point has one image. In the Wigner-Seitz cell a point has
!> the shortest q + G; points on its boundary (even meshes) share their weight equally among all
!> shortest images, so the mesh sum keeps the point symmetry.
!> \param bs_env ...
!> \param q_mesh Cartesian q of the mesh points, folded into |q_i| <= 1/2
!> \param wigner_seitz images in the Wigner-Seitz cell instead of the parallelepiped
!> \param q_images Cartesian q + G of all images
!> \param image_weights share of each image in its mesh point
!> \param image_point mesh point of each image
! **************************************************************************************************
   SUBROUTINE q_mesh_images(bs_env, q_mesh, wigner_seitz, q_images, image_weights, image_point)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: q_mesh(:, :)
      LOGICAL, INTENT(IN)                                :: wigner_seitz
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: q_images(:, :), image_weights(:)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: image_point(:)

      INTEGER                                            :: g1, g2, g3, i_candidate, iq, n_images, &
                                                            n_shortest, nk
      INTEGER, ALLOCATABLE                               :: buffer_point(:)
      LOGICAL                                            :: shortest(125)
      REAL(KIND=dp)                                      :: bmat(3, 3), candidates(3, 125), &
                                                            lengths(125)
      REAL(KIND=dp), ALLOCATABLE                         :: buffer_q(:, :), buffer_weights(:)

      nk = SIZE(q_mesh, 2)
      IF (.NOT. wigner_seitz) THEN
         ALLOCATE (q_images, SOURCE=q_mesh)
         ALLOCATE (image_weights(nk), SOURCE=1.0_dp)
         ALLOCATE (image_point(nk))
         image_point(:) = [(iq, iq=1, nk)]
         RETURN
      END IF
      bmat = twopi*TRANSPOSE(inv_3x3(bs_env%hmat))
      ALLOCATE (buffer_q(3, 125*nk), buffer_weights(125*nk), buffer_point(125*nk))
      n_images = 0
      DO iq = 1, nk
         i_candidate = 0
         DO g1 = -2, 2
            DO g2 = -2, 2
               DO g3 = -2, 2
                  i_candidate = i_candidate + 1
                  candidates(:, i_candidate) = q_mesh(:, iq) + MATMUL(bmat, REAL([g1, g2, g3], dp))
                  lengths(i_candidate) = NORM2(candidates(:, i_candidate))
               END DO
            END DO
         END DO
         shortest(:) = lengths <= MINVAL(lengths) + 1.0E-8_dp*MAX(1.0_dp, MINVAL(lengths))
         n_shortest = COUNT(shortest)
         DO i_candidate = 1, 125
            IF (.NOT. shortest(i_candidate)) CYCLE
            n_images = n_images + 1
            buffer_q(:, n_images) = candidates(:, i_candidate)
            buffer_weights(n_images) = 1.0_dp/REAL(n_shortest, dp)
            buffer_point(n_images) = iq
         END DO
      END DO
      ALLOCATE (q_images, SOURCE=buffer_q(:, 1:n_images))
      ALLOCATE (image_weights, SOURCE=buffer_weights(1:n_images))
      ALLOCATE (image_point, SOURCE=buffer_point(1:n_images))
      DEALLOCATE (buffer_q, buffer_weights, buffer_point)
   END SUBROUTINE q_mesh_images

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
!> \param bs_env ...
!> \param q_mesh Cartesian q of all mesh points
!> \param shell_weights weights w_q of the shells around the Γ-point, 0 elsewhere and on shifted meshes
!> \param values_q values on the χ/W mesh, last index q; the value at q = 0 is replaced by the
!>        weighted shell average
!> \param q_order native q index of each column of values_q
!> \param ll_displacement r_l - r_l' of each row of values_q; the rows carry the phase
!>        exp(i q·(r_l - r_l')) of the grid points folded into the cell, so the average runs over
!>        exp(-i q·(r_l - r_l')) values_q, which is smooth in q
! **************************************************************************************************
   SUBROUTINE q_mesh_and_gamma_shell_average(bs_env, q_mesh, shell_weights, values_q, q_order, &
                                             ll_displacement)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT), OPTIONAL  :: q_mesh(:, :), shell_weights(:)
      COMPLEX(KIND=dp), INTENT(INOUT), OPTIONAL          :: values_q(:, :, :)
      INTEGER, INTENT(IN), OPTIONAL                      :: q_order(:)
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: ll_displacement(:, :)

      INTEGER                                            :: col, i, i_ll, i_q0, iq, m1, m2, m3, &
                                                            m_max(3), n_dim, nk
      INTEGER, ALLOCATABLE                               :: shell_columns(:)
      LOGICAL, ALLOCATABLE                               :: in_shells(:), neighbour(:)
      REAL(KIND=dp) :: area, basis(3, 3), bmat(3, 3), cell_volume, d(3), dyad_gamma(6), &
         dyad_overlap(6, 6), dyad_overlap_inverse(6, 6), mesh_vectors(3, 3), normal(3), &
         projector(3, 3), r2, radius, sigma, x(3)
      REAL(KIND=dp), ALLOCATABLE                         :: dyads(:, :), q(:, :), q_frac(:, :), &
                                                            q_norm(:), shell_dyads(:, :), &
                                                            weights(:)

      nk = PRODUCT(bs_env%nkp_grid_chi_eps_W_orig)
      IF (ALL(bs_env%periodic == [1, 1, 0])) THEN
         CALL slab_reciprocal_vectors(bs_env, bmat(:, 1:2), area)
         bmat(:, 3) = 0.0_dp
      ELSE
         bmat = twopi*TRANSPOSE(inv_3x3(bs_env%hmat))
      END IF
      ALLOCATE (q_frac(3, nk), q(3, nk), q_norm(nk), weights(nk))
      q_frac(:, :) = bs_env%kpoints_chi_eps_W%xkp(1:3, 1:nk) - ANINT(bs_env%kpoints_chi_eps_W%xkp(1:3, 1:nk))
      q(:, :) = MATMUL(bmat, q_frac)
      q_norm(:) = NORM2(q, DIM=1)
      weights(:) = 0.0_dp
      i_q0 = MINLOC(q_norm, 1)
      IF (q_norm(i_q0) < 1.0E-8_dp .AND. nk > 1) THEN
         DO i = 1, 3
            mesh_vectors(:, i) = bmat(:, i)/REAL(bs_env%nkp_grid_chi_eps_W_orig(i), dp)
            q_frac(i, :) = q_frac(i, :)*REAL(bs_env%nkp_grid_chi_eps_W_orig(i), dp)
         END DO
         n_dim = 3
         basis(:, :) = mesh_vectors
         projector(:, :) = 0.0_dp
         DO i = 1, 3
            projector(i, i) = 1.0_dp
         END DO
         IF (ALL(mesh_vectors(:, 3) == 0.0_dp)) THEN
            n_dim = 2
            normal(:) = vector_product(mesh_vectors(:, 1), mesh_vectors(:, 2))
            normal(:) = normal/NORM2(normal)
            basis(:, 3) = normal
            DO i = 1, 3
               projector(:, i) = projector(:, i) - normal(i)*normal
            END DO
         END IF
         cell_volume = ABS(DOT_PRODUCT(basis(:, 1), vector_product(basis(:, 2), basis(:, 3))))
         sigma = 2.0_dp*MAXVAL(NORM2(mesh_vectors, DIM=1))
         ! |m_i| <= |m| |row i of basis⁻¹|; the Gaussian is below 1E-15 beyond |m| = 6σ.
         m_max(:) = CEILING(6.0_dp*sigma*NORM2(inv_3x3(basis), DIM=2))
         IF (n_dim == 2) m_max(3) = 0
         dyad_gamma(:) = pi**(0.5_dp*n_dim)*sigma**n_dim/(n_dim*cell_volume)* &
                         [projector(1, 1), projector(2, 2), projector(3, 3), &
                          projector(1, 2), projector(1, 3), projector(2, 3)]
         DO m1 = -m_max(1), m_max(1)
            DO m2 = -m_max(2), m_max(2)
               DO m3 = -m_max(3), m_max(3)
                  x(:) = MATMUL(mesh_vectors, REAL([m1, m2, m3], dp))
                  r2 = SUM(x**2)
                  IF (r2 == 0.0_dp .OR. r2 > 36.0_dp*sigma**2) CYCLE
                  dyad_gamma(:) = dyad_gamma - EXP(-r2/sigma**2)/r2* &
                                  [x(1)**2, x(2)**2, x(3)**2, x(1)*x(2), x(1)*x(3), x(2)*x(3)]
               END DO
            END DO
         END DO
         ! Neighbours of the Γ-point: mesh points with integer mesh coordinates m_i = -1, 0, 1, m /= 0.
         ALLOCATE (neighbour(nk), in_shells(nk), dyads(6, nk), shell_dyads(6, nk))
         neighbour(:) = q_norm > 1.0E-8_dp .AND. ALL(ABS(q_frac) < 1.5_dp, DIM=1)
         dyads(:, :) = 0.0_dp
         DO iq = 1, nk
            IF (.NOT. neighbour(iq)) CYCLE
            d(:) = q(:, iq)/q_norm(iq)
            dyads(:, iq) = [d(1)**2, d(2)**2, d(3)**2, d(1)*d(2), d(1)*d(3), d(2)*d(3)]
         END DO
         radius = 0.0_dp
         DO
            radius = MINVAL(q_norm, MASK=neighbour .AND. q_norm > radius*(1.0_dp + 1.0E-6_dp))
            in_shells(:) = neighbour .AND. q_norm < radius*(1.0_dp + 1.0E-6_dp)
            ! Minimum-norm weights w = Aᵀ (A Aᵀ)⁺ T with the unit dyads A of the selected shells.
            shell_dyads(:, :) = dyads*SPREAD(MERGE(1.0_dp, 0.0_dp, in_shells), 1, 6)
            dyad_overlap(:, :) = MATMUL(shell_dyads, TRANSPOSE(shell_dyads))
            CALL get_pseudo_inverse_diag(dyad_overlap, dyad_overlap_inverse, 1.0E-10_dp)
            weights(:) = MATMUL(MATMUL(dyad_overlap_inverse, dyad_gamma), shell_dyads)
            IF (NORM2(MATMUL(shell_dyads, weights) - dyad_gamma) < 1.0E-8_dp .OR. &
                ALL(in_shells .EQV. neighbour)) EXIT
         END DO
         IF (PRESENT(values_q)) THEN
            CPASSERT(PRESENT(q_order) .AND. PRESENT(ll_displacement))
            CPASSERT(SIZE(q_order) == nk)
            i_q0 = FINDLOC(q_order, i_q0, DIM=1)
            CPASSERT(i_q0 > 0)
            ALLOCATE (shell_columns(COUNT(weights(q_order) /= 0.0_dp)))
            shell_columns(:) = PACK([(col, col=1, nk)], weights(q_order) /= 0.0_dp)
            DO i_ll = 1, SIZE(values_q, 1)
               values_q(i_ll, 1, i_q0) = SUM(weights(q_order(shell_columns))*values_q(i_ll, 1, shell_columns)* &
                                             EXP(CMPLX(0.0_dp, -MATMUL(ll_displacement(:, i_ll), &
                                                                       q(:, q_order(shell_columns))), KIND=dp)))
            END DO
         END IF
      END IF
      IF (PRESENT(q_mesh)) CALL MOVE_ALLOC(q, q_mesh)
      IF (PRESENT(shell_weights)) CALL MOVE_ALLOC(weights, shell_weights)

   END SUBROUTINE q_mesh_and_gamma_shell_average

! **************************************************************************************************
!> \brief Radial moments f0 = int_0^L exp(-i a q) dq and f1 = int_0^L q exp(-i a q) dq.
!> A Taylor series replaces the closed forms where they cancel for small |a L|.
!> \param a ...
!> \param L ...
!> \param f0 ...
!> \param f1 ...
! **************************************************************************************************
   PURE SUBROUTINE radial_phase_moments(a, L, f0, f1)
      REAL(KIND=dp), INTENT(IN)                          :: a, L
      COMPLEX(KIND=dp), INTENT(OUT)                      :: f0
      COMPLEX(KIND=dp), INTENT(OUT), OPTIONAL            :: f1

      COMPLEX(KIND=dp)                                   :: phase

      IF (ABS(a*L) < taylor_switch) THEN
         f0 = CMPLX(L - a*a*L**3/6.0_dp + a**4*L**5/120.0_dp, &
                    -a*L*L/2.0_dp + a**3*L**4/24.0_dp, dp)
         IF (PRESENT(f1)) f1 = CMPLX(L*L/2.0_dp - a*a*L**4/8.0_dp, &
                                     -a*L**3/3.0_dp + a**3*L**5/30.0_dp, dp)
      ELSE
         phase = EXP(-gaussi*a*L)
         f0 = (z_one - phase)/(gaussi*a)
         IF (PRESENT(f1)) f1 = (phase*(z_one + gaussi*a*L) - z_one)/(a*a)
      END IF

   END SUBROUTINE radial_phase_moments

! **************************************************************************************************
!> \brief Integrate 1/q² (3D) or 1/|q| (2D slab) over the Brillouin zone.
!> The regular mesh sum already contains the model at all mesh points q /= 0, which is
!> subtracted here by the lattice FFT; the nearest-shell average is subtracted once more with
!> phase 1 for the value at q = 0 of a Γ-centred mesh. In 3D the returned coefficient multiplies
!> the factored head density 4π Z_l0(0)*conjg(Z_l'0(0))/M_0(0)²; in 2D it has units of
!> inverse in-plane momentum. The face-to-polar Jacobian resolves the integrable singularity
!> without evaluating q=0.
!> \param bs_env ...
!> \param cells ...
!> \param coefficients ...
! **************************************************************************************************
   SUBROUTINE singular_head_cell_coefficients(bs_env, cells, coefficients)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: cells(:, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: coefficients(:)

      COMPLEX(KIND=dp)                                   :: f0
      COMPLEX(KIND=dp), ALLOCATABLE                      :: mesh_cells(:, :, :), mesh_values(:, :, :)
      INTEGER                                            :: icell, idir, iq, n_dim, nk
      REAL(KIND=dp)                                      :: area, b(3, 2), q_norm, rcart(3), scale
      REAL(KIND=dp), ALLOCATABLE                         :: directions(:, :), q_mesh(:, :), &
                                                            radii(:), shell_weights(:), weights(:)

      nk = PRODUCT(bs_env%nkp_grid_chi_eps_W_orig)
      IF (ALL(bs_env%periodic == [1, 1, 0])) THEN
         n_dim = 2
         CALL slab_cell_face_directions(bs_env, directions, weights, radii)
         CALL slab_reciprocal_vectors(bs_env, b, area)
         scale = area/twopi**2
      ELSE
         n_dim = 3
         CALL gamma_cell_face_directions(bs_env, directions, weights, radii)
         scale = bs_env%ri_rs%cell%deth*fourpi/(twopi**3)
      END IF
      ALLOCATE (coefficients(SIZE(cells, 2)), SOURCE=z_zero)
      DO icell = bs_env%para_env%mepos + 1, SIZE(cells, 2), bs_env%para_env%num_pe
         rcart = MATMUL(bs_env%hmat, REAL(cells(:, icell), dp))
         DO idir = 1, SIZE(weights)
            CALL radial_phase_moments(DOT_PRODUCT(directions(:, idir), rcart), radii(idir), f0)
            coefficients(icell) = coefficients(icell) + scale*weights(idir)*f0
         END DO
      END DO
      CALL bs_env%para_env%sum(coefficients)

      ! (1/N_q) Σ_q≠0 exp(-iqR)/|q|^(d-1) for all cells R at once
      CALL q_mesh_and_gamma_shell_average(bs_env, q_mesh, shell_weights)
      ALLOCATE (mesh_values(1, 1, nk), SOURCE=z_zero)
      ALLOCATE (mesh_cells(1, 1, SIZE(cells, 2)))
      DO iq = 1, nk
         q_norm = NORM2(q_mesh(:, iq))
         IF (q_norm > 1.0E-8_dp) mesh_values(1, 1, iq) = 1.0_dp/q_norm**(n_dim - 1)
      END DO
      CALL k_grid_to_cell_fft(mesh_values, bs_env%kpoints_chi_eps_W%xkp(1:3, 1:nk), &
                              bs_env%nkp_grid_chi_eps_W_orig, cells, mesh_cells)
      coefficients(:) = coefficients - mesh_cells(1, 1, :) - SUM(shell_weights*mesh_values(1, 1, :))/REAL(nk, dp)
      DEALLOCATE (directions, weights, radii, q_mesh, shell_weights, mesh_values, mesh_cells)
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
!> \brief Polar boundary quadrature of the in-plane Brillouin zone |q_i| <= 1/2.
!> Directions d, radii L and weights approximate dθ on the bounding parallelogram.
!> \param bs_env ...
!> \param directions ...
!> \param weights ...
!> \param radii ...
! **************************************************************************************************
   SUBROUTINE slab_cell_face_directions(bs_env, directions, weights, radii)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: directions(:, :), weights(:), radii(:)

      INTEGER                                            :: i_axis, i_direction, i_node, i_sign, &
                                                            j_axis, n_face
      REAL(KIND=dp)                                      :: area, b(3, 2), dq(3), q(3)
      REAL(KIND=dp), ALLOCATABLE                         :: nodes(:), rule(:)

      ! Along an edge, exp(-iqR) runs through up to N/2 periods for the largest cells |R_i| = N/2.
      n_face = MAX(24, 2*MAXVAL(bs_env%nkp_grid_chi_eps_W_orig))
      CALL slab_reciprocal_vectors(bs_env, b, area)
      ALLOCATE (nodes(n_face), rule(n_face))
      CALL gauss_legendre(n_face, nodes, rule)
      ALLOCATE (directions(3, 4*n_face), weights(4*n_face), radii(4*n_face))
      i_direction = 0
      DO i_axis = 1, 2
         j_axis = 3 - i_axis
         dq = 0.5_dp*b(:, j_axis)
         DO i_sign = -1, 1, 2
            DO i_node = 1, n_face
               i_direction = i_direction + 1
               q = 0.5_dp*REAL(i_sign, dp)*b(:, i_axis) + nodes(i_node)*dq
               radii(i_direction) = NORM2(q)
               directions(:, i_direction) = q/radii(i_direction)
               weights(i_direction) = rule(i_node)*NORM2(vector_product(q, dq))/SUM(q*q)
            END DO
         END DO
      END DO
      DEALLOCATE (nodes, rule)
   END SUBROUTINE slab_cell_face_directions

! **************************************************************************************************
!> \brief Integrate head and wings of the Γ-point correction over the Brillouin zone, in 2D and 3D.
!> The regular mesh sum already contains the model at all mesh points q /= 0, which is subtracted
!> here with exp(-iqR) for all real-space cells R by one lattice FFT. The value at q = 0 of a
!> Γ-centred mesh is the weighted shell average (q_mesh_and_gamma_shell_average), so the shells
!> are subtracted once more with phase 1.
!> Integrating over the whole zone instead of the cells next to the Γ-point removes the discretization error
!> of the non-analytic model on the mesh, which does not decay with N in 2D (2π/(q(1+2πqA))
!> changes from 1/q to 1/q² within the first mesh cells) and decays only as 1/N in 3D. Γ-centred
!> and shifted meshes then converge to the same value.
!> Per cell only the head and one Cartesian wing coefficient per frequency are stored; the wing
!> on the grid is wing_cartesian(ω) times that coefficient.
!> 3D: ε⁻¹_00(d,ω) does not depend on |q|, so Wc_00 = 4π(ε⁻¹_00-1)/q² and Wc_l0 = -4π ε⁻¹_00 t_l·d/q
!>     have time-independent radial moments.
!> 2D: with A(d,ω)=d†[α-E†B⁻¹E]d, v=2π/q and ε_00(q,ω) = 1 + 2πqA + κ/q, Wc_00=2π(ε⁻¹_00-1)/q
!>     and Wc_l0=-2π t_l·d ε⁻¹_00 are integrated radially by Gauss-Legendre. With free carriers
!>     ε⁻¹_00 → q/κ, so W_00 stays finite at q = 0.
!> \param bs_env ...
!> \param directions unit directions d of the angular rule, then q/|q| of the mesh images
!> \param weights weights of the angular rule
!> \param radii extent of the Brillouin zone along the directions of the angular rule
!> \param q_images Cartesian q + G of the images of the mesh points (q_mesh_images)
!> \param image_weights share of each image in its mesh point
!> \param image_point mesh point of each image
!> \param shell_weights weights of the mesh points in the value at q = 0
!> \param head_response ε⁻¹_00(d,ω) in 3D, A(d,ω) in 2D, for all directions
!> \param free_carrier_screening static screening of free carriers at the electronic temperature,
!>        3D: k² in ε⁻¹_00(q,ω) = q²/(q²/ε⁻¹_00(d,ω) + k²), integrated radially by Gauss-Legendre;
!>        2D: κ
!> \param wigner_seitz the integral of a cell is taken at its images in the Wigner-Seitz supercell
!> \param model Γ-point correction per real-space cell
! **************************************************************************************************
   SUBROUTINE gamma_corr_cell_integrals(bs_env, directions, weights, radii, q_images, &
                                        image_weights, &
                                        image_point, shell_weights, head_response, &
                                        free_carrier_screening, wigner_seitz, model)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: directions(:, :), weights(:), radii(:), &
                                                            q_images(:, :), image_weights(:)
      INTEGER, INTENT(IN)                                :: image_point(:)
      REAL(KIND=dp), INTENT(IN)                          :: shell_weights(:), head_response(:, :), &
                                                            free_carrier_screening(:)
      LOGICAL, INTENT(IN)                                :: wigner_seitz
      TYPE(gamma_correction_type), INTENT(INOUT)         :: model

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gamma_corr_cell_integrals'

      COMPLEX(KIND=dp)                                   :: f0, f1, head, wing
      COMPLEX(KIND=dp), ALLOCATABLE                      :: head_frequency(:, :), &
                                                            mesh_cells(:, :, :), &
                                                            mesh_values(:, :, :), radial_phase(:), &
                                                            shell_average(:, :)
      INTEGER                                            :: handle, i_cell, i_cell_image, &
                                                            i_direction, i_frequency, i_image, iq, &
                                                            n_angular, n_cells, n_frequency, &
                                                            n_radial, nk
      INTEGER, ALLOCATABLE                               :: cells(:, :)
      LOGICAL                                            :: is_slab
      REAL(KIND=dp)                                      :: area, b(3, 2), head_scale, length, &
                                                            measure, projection, rcart(3), response
      REAL(KIND=dp), ALLOCATABLE                         :: cell_image_weights(:), &
                                                            cell_images(:, :), nodes(:), &
                                                            q_nodes(:), response_q(:), rule(:)

      CALL timeset(routineN, handle)

      is_slab = ALL(bs_env%periodic == [1, 1, 0])
      ALLOCATE (cells, SOURCE=bs_env%ri_rs_kp%cells_R_of_k_mesh)
      nk = SIZE(shell_weights)
      n_angular = SIZE(weights)
      n_cells = SIZE(cells, 2)
      n_frequency = bs_env%num_time_freq_points
      head_scale = 1.0_dp/ri_metric_head_zero(bs_env%ri_metric)**2
      ! Volume element of the angular rule: Ω/(2π)³ times the 4π of the solid angle in 3D,
      ! A/(2π)² in 2D.
      IF (is_slab) THEN
         CALL slab_reciprocal_vectors(bs_env, b, area)
         measure = area/twopi**2
         ! Along d, exp(-iqR) runs through up to N/2 periods, as along an edge of the zone.
         n_radial = MAX(32, 2*MAXVAL(bs_env%nkp_grid_chi_eps_W_orig))
         ALLOCATE (nodes(n_radial), rule(n_radial), q_nodes(n_radial), radial_phase(n_radial), &
                   response_q(n_radial))
         CALL gauss_legendre(n_radial, nodes, rule)
      ELSE
         measure = bs_env%ri_rs%cell%deth*fourpi/twopi**3
         IF (ANY(free_carrier_screening > 0.0_dp)) THEN
            n_radial = MAX(32, 2*MAXVAL(bs_env%nkp_grid_chi_eps_W_orig))
            ALLOCATE (nodes(n_radial), rule(n_radial), q_nodes(n_radial), radial_phase(n_radial), &
                      response_q(n_radial))
            CALL gauss_legendre(n_radial, nodes, rule)
         END IF
      END IF
      ALLOCATE (head_frequency(n_cells, n_frequency), SOURCE=z_zero)
      ALLOCATE (model%wing_cell_frequency(3, n_frequency, n_cells), SOURCE=z_zero)
      DO i_cell = bs_env%para_env%mepos + 1, n_cells, bs_env%para_env%num_pe
         CALL supercell_images_of_cell(bs_env, cells(:, i_cell), wigner_seitz, cell_images, &
                                       cell_image_weights)
         DO i_cell_image = 1, SIZE(cell_image_weights)
            rcart = cell_images(:, i_cell_image)
            DO i_direction = 1, n_angular
               length = radii(i_direction)
               projection = DOT_PRODUCT(directions(:, i_direction), rcart)
               IF (is_slab) THEN
                  q_nodes(:) = 0.5_dp*length*(nodes + 1.0_dp)
                  radial_phase(:) = 0.5_dp*length*rule*q_nodes*EXP(-gaussi*q_nodes*projection)
               ELSE
                  CALL radial_phase_moments(projection, length, f0, f1)
                  IF (ALLOCATED(nodes)) THEN
                     q_nodes(:) = 0.5_dp*length*(nodes + 1.0_dp)
                     radial_phase(:) = 0.5_dp*length*rule*EXP(-gaussi*q_nodes*projection)
                  END IF
               END IF
               DO i_frequency = 1, n_frequency
                  response = head_response(i_direction, i_frequency)
                  IF (is_slab) THEN
                     ! ε⁻¹_00(q) = 1/(1 + 2πqA + κ/q)
                     response_q(:) = q_nodes/(q_nodes + twopi*response*q_nodes**2 + &
                                              free_carrier_screening(i_frequency))
                     head = measure*weights(i_direction)*twopi* &
                            SUM(radial_phase/q_nodes*(response_q - 1.0_dp))
                     wing = -measure*weights(i_direction)*SUM(radial_phase*response_q)
                  ELSE IF (free_carrier_screening(i_frequency) > 0.0_dp) THEN
                     response_q(:) = response*q_nodes**2/ &
                                     (q_nodes**2 + response*free_carrier_screening(i_frequency))
                     head = measure*weights(i_direction)*fourpi*SUM(radial_phase*(response_q &
                                                                                  - 1.0_dp))
                     wing = -measure*weights(i_direction)*SUM(radial_phase*q_nodes*response_q)
                  ELSE
                     head = measure*weights(i_direction)*fourpi*(response - 1.0_dp)*f0
                     wing = -measure*weights(i_direction)*response*f1
                  END IF
                  head_frequency(i_cell, i_frequency) = &
                     head_frequency(i_cell, i_frequency) + &
                     cell_image_weights(i_cell_image)*head_scale*head
                  model%wing_cell_frequency(:, i_frequency, i_cell) = &
                     model%wing_cell_frequency(:, i_frequency, i_cell) + &
                     cell_image_weights(i_cell_image)*wing*directions(:, i_direction)
               END DO
            END DO
         END DO
         DEALLOCATE (cell_images, cell_image_weights)
      END DO
      CALL bs_env%para_env%sum(head_frequency)
      CALL bs_env%para_env%sum(model%wing_cell_frequency)

      ! Model head (index 1) and wings (2:4) at the mesh points q /= 0, the weighted sum over their
      ! images, without the factor 1/N_q of the mesh sum, which the lattice FFT applies.
      ALLOCATE (mesh_values(4, n_frequency, nk), SOURCE=z_zero)
      ALLOCATE (mesh_cells(4, n_frequency, n_cells), shell_average(4, n_frequency))
      DO i_image = 1, SIZE(image_point)
         iq = image_point(i_image)
         length = NORM2(q_images(:, i_image))
         IF (length < 1.0E-8_dp) CYCLE
         i_direction = n_angular + i_image
         DO i_frequency = 1, n_frequency
            response = head_response(i_direction, i_frequency)
            IF (is_slab) THEN
               response = length/(length + twopi*response*length**2 + &
                                  free_carrier_screening(i_frequency))
               mesh_values(1, i_frequency, iq) = mesh_values(1, i_frequency, &
                                                             iq) + image_weights(i_image)* &
                                                 head_scale*twopi*(response - 1.0_dp)/length
               mesh_values(2:4, i_frequency, iq) = mesh_values(2:4, i_frequency, &
                                                               iq) - image_weights(i_image)* &
                                                   response*directions(:, i_direction)
            ELSE
               IF (free_carrier_screening(i_frequency) > 0.0_dp) THEN
                  response = response*length**2/ &
                             (length**2 + response*free_carrier_screening(i_frequency))
               END IF
               mesh_values(1, i_frequency, iq) = mesh_values(1, i_frequency, &
                                                             iq) + image_weights(i_image)* &
                                                 head_scale*fourpi*(response - 1.0_dp)/length**2
               mesh_values(2:4, i_frequency, iq) = mesh_values(2:4, i_frequency, &
                                                               iq) - image_weights(i_image)* &
                                                   response*directions(:, i_direction)/length
            END IF
         END DO
      END DO
      CALL k_grid_to_cell_fft(mesh_values, bs_env%kpoints_chi_eps_W%xkp(1:3, 1:nk), &
                              bs_env%nkp_grid_chi_eps_W_orig, cells, mesh_cells)
      shell_average(:, :) = z_zero
      DO iq = 1, nk
         shell_average(:, :) = shell_average + shell_weights(iq)*mesh_values(:, :, iq)/REAL(nk, dp)
      END DO
      DO i_cell = 1, n_cells
         head_frequency(i_cell, :) = head_frequency(i_cell, :) - mesh_cells(1, :, i_cell) - shell_average(1, :)
         model%wing_cell_frequency(:, :, i_cell) = model%wing_cell_frequency(:, :, i_cell) - &
                                                   mesh_cells(2:4, :, i_cell) - shell_average(2:4, :)
      END DO

      ALLOCATE (model%head_cell_tau(n_cells, n_frequency))
      model%head_cell_tau(:, :) = MATMUL(head_frequency, &
                                         TRANSPOSE(bs_env%time_frequency_grid%cosine_frequency_to_time))
      DEALLOCATE (cells, head_frequency, mesh_cells, mesh_values, shell_average)
      IF (ALLOCATED(nodes)) DEALLOCATE (nodes, rule, q_nodes, radial_phase)
      IF (ALLOCATED(response_q)) DEALLOCATE (response_q)

      CALL timestop(handle)

   END SUBROUTINE gamma_corr_cell_integrals

! **************************************************************************************************
!> \brief Cartesian lattice vectors at which the zone integral of the Γ correction is taken for a
!> cell R of the Born-von Karman supercell of the k mesh. The mesh sum and G(R) are periodic in the
!> supercell, the zone integral is not. In the Wigner-Seitz supercell the cell is represented by its
!> shortest images R + N L; cells on its boundary (always on even meshes) share their weight
!> equally among all shortest images, so the correction keeps the point symmetry of the crystal.
!> On the parallelepiped -N/2 <= R_i < N/2 the cell is taken as it is.
!> \param bs_env ...
!> \param cell integer lattice vector R of the cell
!> \param wigner_seitz images in the Wigner-Seitz supercell instead of R itself
!> \param cell_images Cartesian R + N L of the images
!> \param cell_image_weights share of each image in the cell
! **************************************************************************************************
   SUBROUTINE supercell_images_of_cell(bs_env, cell, wigner_seitz, cell_images, cell_image_weights)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: cell(3)
      LOGICAL, INTENT(IN)                                :: wigner_seitz
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: cell_images(:, :), cell_image_weights(:)

      INTEGER                                            :: i_candidate, l1, l2, l3, n_supercell(3)
      LOGICAL                                            :: shortest(125)
      REAL(KIND=dp)                                      :: candidates(3, 125), lengths(125)

      IF (.NOT. wigner_seitz) THEN
         ALLOCATE (cell_images(3, 1), cell_image_weights(1))
         cell_images(:, 1) = MATMUL(bs_env%hmat, REAL(cell, dp))
         cell_image_weights(1) = 1.0_dp
         RETURN
      END IF
      n_supercell(:) = bs_env%kpoints_scf_desymm%nkp_grid
      i_candidate = 0
      DO l1 = -2, 2
         DO l2 = -2, 2
            DO l3 = -2, 2
               i_candidate = i_candidate + 1
               candidates(:, i_candidate) = MATMUL(bs_env%hmat, REAL(cell + n_supercell*[l1, l2, &
                                                                                         l3], dp))
               lengths(i_candidate) = NORM2(candidates(:, i_candidate))
            END DO
         END DO
      END DO
      shortest(:) = lengths <= MINVAL(lengths) + 1.0E-8_dp*MAX(1.0_dp, MINVAL(lengths))
      ALLOCATE (cell_images(3, COUNT(shortest)), cell_image_weights(COUNT(shortest)))
      cell_images(1, :) = PACK(candidates(1, :), shortest)
      cell_images(2, :) = PACK(candidates(2, :), shortest)
      cell_images(3, :) = PACK(candidates(3, :), shortest)
      cell_image_weights(:) = 1.0_dp/REAL(COUNT(shortest), dp)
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
         lo = MIN(lo, MINVAL(gwkp_env%eigenvalues_G(no + 1, 1:bs_env%nkp_scf_desymm, spin) - &
                             gwkp_env%eigenvalues_G(no, 1:bs_env%nkp_scf_desymm, spin)))
         hi = MAX(hi, MAXVAL(gwkp_env%eigenvalues_G(no + nv, 1:bs_env%nkp_scf_desymm, spin) - &
                             gwkp_env%eigenvalues_G(bs_env%n_frozen_core_bands + 1, &
                                                    1:bs_env%nkp_scf_desymm, spin)))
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
      n_k = bs_env%nkp_scf_desymm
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
      REAL(KIND=dp)                                      :: head_weight, tau, weight
      REAL(KIND=dp), ALLOCATABLE                         :: occ_weight(:), vir_weight(:), xi(:)
      TYPE(gwkp_type), POINTER                           :: gwkp_env

      gwkp_env => bs_env%gwkp_env

      nv = bs_env%n_mo_retained - first_empty + 1
      ng = bs_env%ri_rs%n_grid_points
      nr = SIZE(response_tau, 1)
      first = first_row
      last = first + nr - 1
      weight = bs_env%spin_degeneracy*bs_env%kpoints_scf_desymm%wkp(k)
      ALLOCATE (xi(bs_env%n_mo_retained), occ_weight(no), vir_weight(nv), scaled(nr, no + nv))
      xi(:) = gwkp_env%eigenvalues_G(1:bs_env%n_mo_retained, k, spin) - bs_env%e_fermi(spin)
      ALLOCATE (go(nr, ng), gv(nr, ng), block(nr, no))
      DO t = 1, bs_env%num_time_freq_points
         tau = bs_env%time_frequency_grid%imaginary_time(t)
         occ_weight(:) = EXP(-greens_function_half_exponent(bs_env, xi(1:no), tau))
         ! the frozen core bands of all-electron GW are left out of the response, as in χ(iτ)
         occ_weight(1:bs_env%n_frozen_core_bands) = 0.0_dp
         vir_weight(:) = EXP(-greens_function_half_exponent(bs_env, -xi(first_empty:), tau))
         DO i = 1, no
            scaled(:, i) = orbitals(first:last, i)*occ_weight(i)**2
         END DO
         DO a = 1, nv
            scaled(:, no + a) = orbitals(first:last, first_empty + a - 1)*vir_weight(a)**2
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
         END IF
         IF (bs_env%para_env%mepos == owner) THEN
            DO a = 1, nv
               DO i = 1, no
                  head_weight = weight*(occ_weight(i)*vir_weight(a))**2
                  DO d = 1, 3
                     DO c = 1, 3
                        head_tau(c, d, t) = head_tau(c, d, t) + &
                                            head_weight*CONJG(gamma_corr(i, a, c))*gamma_corr(i, a, d)
                     END DO
                  END DO
               END DO
            END DO
         END IF
      END DO
      DEALLOCATE (occ_weight, vir_weight, scaled, go, gv, block, xi)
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
!> \brief Form Γ-point correction d_ia^α(k) for cyclically owned SCF k points.
!> Reuses the existing AO integral builders and Bloch transformation.
!> \brief Interband Γ-point correction moments in the same SCF MO gauge as the GW body.
!> The SCF Hamiltonian contains the nonlocal pseudopotential; its k derivative
!> therefore includes the nonlocal contribution without a separate commutator.
!> At the electronic temperature, the pairs (n,m) with |ε_m - ε_n| ≤ k_BT, including n = m, are not
!> transformed from imaginary time: their dipoles p/(ε_m - ε_n) are large or undefined, while their
!> contribution to the head is finite. Their head is summed analytically at the frequencies
!> ω_j > 0,
!>
!>   s w_k/V Σ_nm P^a*_nm P^b_nm (f_n - f_m)/((ε_m-ε_n)((ε_m-ε_n)² + ω_j²)),
!>
!> with the limit (-∂f/∂ε)/ω_j² for ε_m = ε_n (Drude), P^a_nm = <m|∂H/∂k_a - ε_m ∂S/∂k_a|n>. Their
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
!> \param last_occupied last band of G(-iτ) per spin
!> \param first_empty first band of G(+iτ) per spin
!> \param volume V of the cell, area of a slab
!> \param dipole ...
!> \param intraband_head head of the pairs with |ε_m - ε_n| ≤ k_BT at the frequencies ω_j > 0,
!>        zero at T = 0
!> \param dense_head head P_cd(τ) of χ(q → 0) from a dense k mesh (3D only, all-electron GW)
! **************************************************************************************************
   SUBROUTINE gw_gamma_transition_moments(bs_env, gwkp_env, kpoints, mo_coeff, eigenvalues, &
                                          last_occupied, first_empty, volume, dipole, &
                                          intraband_head, dense_head)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(INOUT)                     :: gwkp_env
      TYPE(kpoint_type), INTENT(IN), POINTER             :: kpoints
      TYPE(cp_cfm_type), DIMENSION(:, :), INTENT(IN)     :: mo_coeff
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: eigenvalues
      INTEGER, DIMENSION(:), INTENT(IN)                  :: last_occupied, first_empty
      REAL(KIND=dp), INTENT(IN)                          :: volume
      COMPLEX(KIND=dp), ALLOCATABLE, &
         DIMENSION(:, :, :, :, :), INTENT(OUT)           :: dipole
      COMPLEX(KIND=dp), ALLOCATABLE, &
         DIMENSION(:, :, :), INTENT(OUT)                 :: intraband_head
      COMPLEX(KIND=dp), ALLOCATABLE, &
         DIMENSION(:, :, :), INTENT(OUT), OPTIONAL       :: dense_head

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gw_gamma_transition_moments'
      REAL(KIND=dp), PARAMETER                           :: eps_degenerate = 1.0E-10_dp

      COMPLEX(KIND=dp)                                   :: velocity, velocity_product(3, 3)
      COMPLEX(KIND=dp), ALLOCATABLE :: analytic_pair_velocity(:, :), bloch(:, :, :, :), &
         coeff_owned(:, :, :, :), operators_k(:, :, :), projected_d(:, :), projected_h(:, :), &
         projected_s(:, :), recv_buffer(:)
      INTEGER :: first_col, first_k, first_rank_col, handle, i_dir, i_k, i_k_local, i_mo_a, &
         i_mo_i, i_pair, i_rank, i_spin, ib, j_w, n_analytic, n_ao, n_batch, n_col, n_img, n_k, &
         n_k_local, n_mat, n_mo, n_mo_matrix, n_rank_col, n_row_matrix, n_spin, n_virt, nocc
      INTEGER, ALLOCATABLE                               :: nmo_spin(:), recv_counts(:), &
                                                            recv_displs(:), send_counts(:), &
                                                            send_displs(:)
      INTEGER, DIMENSION(3)                              :: periodic
      INTEGER, DIMENSION(:, :), POINTER                  :: index_to_cell
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index
      LOGICAL                                            :: valid_layout
      REAL(KIND=dp) :: analytic_pair_energy, energy_a, energy_diff, energy_i, hmat(3, 3), &
         k_weight, mu, occupation_a, occupation_i, omega, pair_weight
      REAL(KIND=dp), ALLOCATABLE :: cell_cartesian(:, :), d_cols(:, :, :, :), h_cols(:, :, :, :), &
         phase_angle(:, :), phase_cos(:, :), phase_sin(:, :), s_cols(:, :, :, :), weight_im(:, :), &
         weight_re(:, :)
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
      valid_layout = ALL(last_occupied >= 0 .AND. last_occupied <= nmo_spin .AND. first_empty >= 1)
      CPASSERT(valid_layout)
      ! pairs closer than analytic_pair_energy are summed analytically in frequency (finite T) or
      ! are degenerate and have no dipole (T = 0)
      analytic_pair_energy = MERGE(bs_env%temperature, eps_degenerate, &
                                   bs_env%temperature > 0.0_dp)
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
      CALL rows_of_rank(n_ao, para_env%mepos, para_env%num_pe, first_col, n_rows=n_col)
      ALLOCATE (cell_cartesian(3, n_img))
      cell_cartesian(:, :) = MATMUL(hmat, REAL(index_to_cell, dp))
      ALLOCATE (phase_angle(n_img, n_k))
      phase_angle(:, :) = twopi*MATMUL(TRANSPOSE(REAL(index_to_cell, dp)), kpoints%xkp(:, 1:n_k))

      n_k_local = (n_k + para_env%num_pe - 1 - para_env%mepos)/para_env%num_pe
      ALLOCATE (dipole(n_spin, n_k_local, 3, MAXVAL(last_occupied), &
                       MAXVAL(nmo_spin - first_empty + 1)), source=z_zero)
      ! Each rank works only on its own k points, with their MO coefficients redistributed to it.
      CALL mo_coefficients_of_rank(bs_env%para_env, mo_coeff(1:n_k, :), coeff_owned)
      ! Per direction α: ∂S/∂k_α, the moment d_α and ∂H/∂k_α of each spin.
      n_mat = 3*(2 + n_spin)
      ALLOCATE (bloch(n_ao, n_col, n_mat, para_env%num_pe), operators_k(n_ao, n_ao, n_mat), &
                phase_cos(n_img, para_env%num_pe), phase_sin(n_img, para_env%num_pe), &
                weight_re(n_img, para_env%num_pe), weight_im(n_img, para_env%num_pe), &
                recv_buffer(n_ao*n_ao*n_mat), &
                send_counts(0:para_env%num_pe - 1), send_displs(0:para_env%num_pe - 1), &
                recv_counts(0:para_env%num_pe - 1), recv_displs(0:para_env%num_pe - 1))
      ! k points are owned cyclically: batch k_first..k_first+P-1 gives rank r the k point k_first+r.
      DO first_k = 1, n_k, para_env%num_pe
         n_batch = MIN(para_env%num_pe, n_k - first_k + 1)
         DO ib = 1, n_batch
            phase_cos(:, ib) = COS(phase_angle(:, first_k + ib - 1))
            phase_sin(:, ib) = SIN(phase_angle(:, first_k + ib - 1))
         END DO
         bloch(:, :, :, 1:n_batch) = z_zero
         DO i_dir = 1, 3
            IF (periodic(i_dir) == 0) CYCLE
            ! ∂X(k)/∂k_α = Σ_R i R_α e^{ikR} X(R)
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
         ! Transpose the column slices to the owner of each k point.
         DO i_rank = 0, para_env%num_pe - 1
            send_displs(i_rank) = n_ao*n_col*n_mat*i_rank
            send_counts(i_rank) = MERGE(n_ao*n_col*n_mat, 0, i_rank < n_batch)
            CALL rows_of_rank(n_ao, i_rank, para_env%num_pe, first_rank_col, n_rows=n_rank_col)
            recv_displs(i_rank) = n_ao*(first_rank_col - 1)*n_mat
            recv_counts(i_rank) = MERGE(n_ao*n_rank_col*n_mat, 0, para_env%mepos < n_batch)
         END DO
         CALL para_env%alltoall(RESHAPE(bloch, [SIZE(bloch)]), send_counts, send_displs, &
                                recv_buffer, recv_counts, recv_displs)
         IF (para_env%mepos >= n_batch) CYCLE
         DO i_rank = 0, para_env%num_pe - 1
            CALL rows_of_rank(n_ao, i_rank, para_env%num_pe, first_rank_col, n_rows=n_rank_col)
            operators_k(:, first_rank_col:first_rank_col + n_rank_col - 1, :) = &
               RESHAPE(recv_buffer(recv_displs(i_rank) + 1:recv_displs(i_rank) + recv_counts(i_rank)), &
                       [n_ao, n_rank_col, n_mat])
         END DO
         i_k = first_k + para_env%mepos
         i_k_local = (first_k - 1)/para_env%num_pe + 1
         DO i_spin = 1, n_spin
            n_mo = nmo_spin(i_spin)
            nocc = last_occupied(i_spin)
            n_virt = n_mo - first_empty(i_spin) + 1
            IF (nocc == 0 .OR. n_virt == 0) CYCLE
            ALLOCATE (projected_h(n_virt, nocc), projected_s(n_virt, nocc), &
                      projected_d(n_virt, nocc))
            ! P^α_nm of the pairs that are summed analytically in frequency, in the order of the
            ! loops over n and m
            n_analytic = 0
            DO i_mo_i = 1, nocc
               n_analytic = n_analytic + &
                            COUNT(ABS(eigenvalues(first_empty(i_spin):n_mo, i_k, i_spin) - &
                                      eigenvalues(i_mo_i, i_k, i_spin)) <= analytic_pair_energy)
            END DO
            ALLOCATE (analytic_pair_velocity(3, n_analytic), SOURCE=z_zero)
            DO i_dir = 1, 3
               IF (periodic(i_dir) == 0) CYCLE
               CALL project_virtual_occupied(operators_k(:, :, 3*(1 + i_spin) + i_dir), &
                                             coeff_owned(:, 1:n_mo, i_k_local, i_spin), nocc, &
                                             first_empty(i_spin), projected_h)
               CALL project_virtual_occupied(operators_k(:, :, i_dir), &
                                             coeff_owned(:, 1:n_mo, i_k_local, i_spin), nocc, &
                                             first_empty(i_spin), projected_s)
               CALL project_virtual_occupied(operators_k(:, :, 3 + i_dir), &
                                             coeff_owned(:, 1:n_mo, i_k_local, i_spin), nocc, &
                                             first_empty(i_spin), projected_d)
               i_pair = 0
               DO i_mo_i = 1, nocc
                  DO i_mo_a = 1, n_virt
                     energy_a = eigenvalues(first_empty(i_spin) + i_mo_a - 1, i_k, i_spin)
                     energy_diff = energy_a - eigenvalues(i_mo_i, i_k, i_spin)
                     velocity = projected_h(i_mo_a, i_mo_i) - energy_a*projected_s(i_mo_a, i_mo_i)
                     IF (ABS(energy_diff) <= analytic_pair_energy) THEN
                        i_pair = i_pair + 1
                        analytic_pair_velocity(i_dir, i_pair) = velocity
                     ELSE
                        dipole(i_spin, i_k_local, i_dir, i_mo_i, i_mo_a) = &
                           projected_d(i_mo_a, i_mo_i) - gaussi*velocity/energy_diff
                     END IF
                  END DO
               END DO
            END DO
            IF (bs_env%temperature > 0.0_dp) THEN
               mu = bs_env%e_fermi(i_spin)
               k_weight = bs_env%spin_degeneracy*kpoints%wkp(i_k)/volume
               i_pair = 0
               DO i_mo_i = 1, nocc
                  DO i_mo_a = 1, n_virt
                     energy_a = eigenvalues(first_empty(i_spin) + i_mo_a - 1, i_k, i_spin)
                     energy_i = eigenvalues(i_mo_i, i_k, i_spin)
                     energy_diff = energy_a - energy_i
                     IF (ABS(energy_diff) > analytic_pair_energy) CYCLE
                     i_pair = i_pair + 1
                     occupation_i = orbital_occupation(energy_i - mu, bs_env%temperature)
                     occupation_a = orbital_occupation(energy_a - mu, bs_env%temperature)
                     DO i_dir = 1, 3
                        velocity_product(:, i_dir) = CONJG(analytic_pair_velocity(:, i_pair))* &
                                                     analytic_pair_velocity(i_dir, i_pair)
                     END DO
                     DO j_w = 1, bs_env%num_time_freq_points
                        omega = bs_env%time_frequency_grid%frequency(j_w)
                        IF (omega == 0.0_dp) CYCLE
                        IF (ABS(energy_diff) <= eps_degenerate) THEN
                           ! -∂f/∂ε = f(1-f)/k_BT
                           pair_weight = occupation_i*(1.0_dp - occupation_i)/ &
                                         (bs_env%temperature*omega**2)
                        ELSE
                           pair_weight = (occupation_i - occupation_a)/ &
                                         (energy_diff*(energy_diff**2 + omega**2))
                        END IF
                        intraband_head(:, :, j_w) = intraband_head(:, :, j_w) + &
                                                    k_weight*pair_weight*velocity_product
                     END DO
                  END DO
               END DO
            END IF
            DEALLOCATE (projected_h, projected_s, projected_d, analytic_pair_velocity)
         END DO
      END DO
      CALL para_env%sum(intraband_head)
      IF (PRESENT(dense_head) .AND. ALL(periodic == 1)) THEN
         CALL dense_k_mesh_chi_head(bs_env, s_cols, h_cols, d_cols, index_to_cell, cell_cartesian, &
                                    n_ao, dense_head)
      END IF
      DEALLOCATE (bloch, cell_cartesian, coeff_owned, d_cols, h_cols, nmo_spin, operators_k, phase_angle, phase_cos, &
                  phase_sin, recv_buffer, recv_counts, recv_displs, s_cols, send_counts, send_displs, &
                  weight_im, weight_re)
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
!> \param cells ...
!> \param head_scalar head amplitude at each source cell
!> \param head_vector ...
!> \param plan (r_l, r_l') of this rank in the batch, their nearest lattice images s and
!>        the directions with two equidistant images (X_ll_fft_create)
!> \param values_R ...
!> \param model optional frequency-domain wings for the correlation correction
!> \param i_t time point of the optional wing correction
! **************************************************************************************************
   SUBROUTINE add_gamma_corr_ll(bs_env, cells, head_scalar, head_vector, plan, values_R, model, i_t)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: cells(:, :)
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
         ix, iy, iz, j_w, jcell, jlocal, low(3), lower(3), ncell, nfrequency, ngrid, nmesh(3), &
         shift(3), translated(3), wrapped(3)
      INTEGER, ALLOCATABLE                               :: destination(:, :, :)
      REAL(KIND=dp)                                      :: cell_bytes, qoffset(3), weight

      CALL timeset(routineN, handle)
      CPASSERT(PRESENT(model) .EQV. PRESENT(i_t))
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
      nmesh = bs_env%kpoints_scf_desymm%nkp_grid
      lower = -nmesh/2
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
                        wrapped = MODULO(translated - lower, nmesh) + lower
                        destination(iimage, imirror, jcell) = 1 + (wrapped(3) - lower(3)) + &
                                                              nmesh(3)*(wrapped(2) - lower(2) + nmesh(2)*(wrapped(1) - lower(1)))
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
      REAL(KIND=dp), PARAMETER                           :: eps_degenerate = 1.0E-10_dp, &
                                                            eps_overlap = 1.0E-10_dp

      COMPLEX(KIND=dp), ALLOCATABLE :: bloch(:, :, :, :), coeff(:, :), g(:, :, :), h_orth(:, :), &
         operators_k(:, :, :), projected_d(:, :), projected_h(:, :), projected_s(:, :), &
         recv_buffer(:), u_orth(:, :), x_orth(:, :)
      INTEGER :: c, d, first_col, first_k, first_rank_col, handle, i, i_dir, i_h, i_k, i_rank, &
         i_s, i_spin, ib, j, j_k, k_k, n_batch, n_col, n_frozen, n_img, n_k, n_kept, n_mat, n_mo, &
         n_rank_col, n_spin, n_time, n_virt, nocc, t
      INTEGER, ALLOCATABLE                               :: recv_counts(:), recv_displs(:), &
                                                            send_counts(:), send_displs(:)
      REAL(KIND=dp)                                      :: energy_diff, f_k, time_weight, xk(3)
      REAL(KIND=dp), ALLOCATABLE :: e_orth(:), eigenvalues(:), phase_angle(:), phase_cos(:, :), &
         phase_sin(:, :), s_values(:), weight_im(:, :), weight_re(:, :)
      TYPE(mp_para_env_type), POINTER                    :: para_env

! number of k points per direction of the mesh of the head

      CALL timeset(routineN, handle)

      para_env => bs_env%para_env
      n_spin = bs_env%n_spin
      n_time = bs_env%num_time_freq_points
      n_frozen = bs_env%n_frozen_core_bands
      n_img = SIZE(index_to_cell, 2)
      n_k = n_mesh**3
      f_k = bs_env%spin_degeneracy/REAL(n_k, dp)
      IF (bs_env%unit_nr > 0) THEN
         WRITE (bs_env%unit_nr, '(T2,A,T71,I3,A,I3,A,I3)') &
            'k mesh of the head of ε for the Γ-point correction of W:', n_mesh, ' x', n_mesh, &
            ' x', n_mesh
      END IF

      CALL rows_of_rank(n_ao, para_env%mepos, para_env%num_pe, first_col, n_rows=n_col)
      ! matrices per k: ∂S/∂k_α, d_α, ∂H/∂k_α per spin, then S and H per spin
      i_s = 3*(2 + n_spin) + 1
      n_mat = i_s + n_spin
      ALLOCATE (head_tau(3, 3, n_time), SOURCE=z_zero)
      ALLOCATE (bloch(n_ao, n_col, n_mat, para_env%num_pe), operators_k(n_ao, n_ao, n_mat), &
                phase_angle(n_img), phase_cos(n_img, para_env%num_pe), phase_sin(n_img, &
                                                                                 para_env%num_pe), &
                weight_re(n_img, para_env%num_pe), weight_im(n_img, para_env%num_pe), &
                recv_buffer(n_ao*n_ao*n_mat), &
                send_counts(0:para_env%num_pe - 1), send_displs(0:para_env%num_pe - 1), &
                recv_counts(0:para_env%num_pe - 1), recv_displs(0:para_env%num_pe - 1))
      ALLOCATE (u_orth(n_ao, n_ao), s_values(n_ao), e_orth(n_ao), eigenvalues(n_ao))
      DO first_k = 1, n_k, para_env%num_pe
         n_batch = MIN(para_env%num_pe, n_k - first_k + 1)
         DO ib = 1, n_batch
            i_k = first_k + ib - 2
            k_k = MODULO(i_k, n_mesh)
            j_k = MODULO(i_k/n_mesh, n_mesh)
            i = i_k/(n_mesh*n_mesh)
            xk(:) = REAL([i, j_k, k_k], dp)/REAL(n_mesh, dp)
            phase_angle(:) = twopi*MATMUL(xk, REAL(index_to_cell, dp))
            phase_cos(:, ib) = COS(phase_angle)
            phase_sin(:, ib) = SIN(phase_angle)
         END DO
         bloch(:, :, :, 1:n_batch) = z_zero
         CALL bloch_sum_columns(s_cols(:, :, :, 1), phase_cos, phase_sin, n_batch, bloch(:, :, &
                                                                                         i_s, :))
         DO i_spin = 1, n_spin
            CALL bloch_sum_columns(h_cols(:, :, :, i_spin), phase_cos, phase_sin, n_batch, &
                                   bloch(:, :, i_s + i_spin, :))
         END DO
         DO i_dir = 1, 3
            ! ∂X(k)/∂k_α = Σ_R i R_α e^{ikR} X(R)
            DO ib = 1, n_batch
               weight_re(:, ib) = -cell_cartesian(i_dir, :)*phase_sin(:, ib)
               weight_im(:, ib) = cell_cartesian(i_dir, :)*phase_cos(:, ib)
            END DO
            CALL bloch_sum_columns(s_cols(:, :, :, 1), weight_re, weight_im, n_batch, &
                                   bloch(:, :, i_dir, :))
            CALL bloch_sum_columns(d_cols(:, :, :, i_dir), phase_cos, phase_sin, n_batch, &
                                   bloch(:, :, 3 + i_dir, :))
            DO i_spin = 1, n_spin
               CALL bloch_sum_columns(h_cols(:, :, :, i_spin), weight_re, weight_im, n_batch, &
                                      bloch(:, :, 3*(1 + i_spin) + i_dir, :))
            END DO
         END DO
         DO i_rank = 0, para_env%num_pe - 1
            send_displs(i_rank) = n_ao*n_col*n_mat*i_rank
            send_counts(i_rank) = MERGE(n_ao*n_col*n_mat, 0, i_rank < n_batch)
            CALL rows_of_rank(n_ao, i_rank, para_env%num_pe, first_rank_col, n_rows=n_rank_col)
            recv_displs(i_rank) = n_ao*(first_rank_col - 1)*n_mat
            recv_counts(i_rank) = MERGE(n_ao*n_rank_col*n_mat, 0, para_env%mepos < n_batch)
         END DO
         CALL para_env%alltoall(RESHAPE(bloch, [SIZE(bloch)]), send_counts, send_displs, &
                                recv_buffer, recv_counts, recv_displs)
         IF (para_env%mepos >= n_batch) CYCLE
         DO i_rank = 0, para_env%num_pe - 1
            CALL rows_of_rank(n_ao, i_rank, para_env%num_pe, first_rank_col, n_rows=n_rank_col)
            operators_k(:, first_rank_col:first_rank_col + n_rank_col - 1, :) = &
               RESHAPE(recv_buffer(recv_displs(i_rank) + 1:recv_displs(i_rank) &
                                   + recv_counts(i_rank)), &
                       [n_ao, n_rank_col, n_mat])
         END DO
         ! canonical orthogonalization X = U s^-1/2 over the overlap eigenvalues above eps_overlap
         CALL diag_complex(0.5_dp*(operators_k(:, :, i_s) + CONJG(TRANSPOSE(operators_k(:, :, &
                                                                                        i_s)))), &
                           u_orth, s_values)
         n_kept = COUNT(s_values > eps_overlap*MAXVAL(s_values))
         ALLOCATE (x_orth(n_ao, n_kept), h_orth(n_kept, n_kept), coeff(n_ao, n_kept))
         j = 0
         DO i = 1, n_ao
            IF (s_values(i) <= eps_overlap*MAXVAL(s_values)) CYCLE
            j = j + 1
            x_orth(:, j) = u_orth(:, i)/SQRT(s_values(i))
         END DO
         DO i_spin = 1, n_spin
            nocc = bs_env%n_occ(i_spin)
            n_mo = MIN(bs_env%n_mo_retained, n_kept)
            n_virt = n_mo - nocc
            IF (nocc <= n_frozen .OR. n_virt <= 0) CYCLE
            i_h = i_s + i_spin
            h_orth(:, :) = MATMUL(CONJG(TRANSPOSE(x_orth)), MATMUL(operators_k(:, :, i_h), x_orth))
            h_orth(:, :) = 0.5_dp*(h_orth + CONJG(TRANSPOSE(h_orth)))
            CALL diag_complex(h_orth, u_orth(1:n_kept, 1:n_kept), e_orth(1:n_kept))
            coeff(:, :) = MATMUL(x_orth, u_orth(1:n_kept, 1:n_kept))
            eigenvalues(1:n_kept) = e_orth(1:n_kept)
            ALLOCATE (projected_h(n_virt, nocc), projected_s(n_virt, nocc), projected_d(n_virt, &
                                                                                        nocc), &
                      g(nocc, n_virt, 3), SOURCE=z_zero)
            DO i_dir = 1, 3
               CALL project_virtual_occupied(operators_k(:, :, 3*(1 + i_spin) + i_dir), &
                                             coeff(:, 1:n_mo), nocc, nocc + 1, projected_h)
               CALL project_virtual_occupied(operators_k(:, :, i_dir), coeff(:, 1:n_mo), nocc, &
                                             nocc + 1, &
                                             projected_s)
               CALL project_virtual_occupied(operators_k(:, :, 3 + i_dir), coeff(:, 1:n_mo), nocc, &
                                             nocc + 1, &
                                             projected_d)
               DO i = n_frozen + 1, nocc
                  DO j = 1, n_virt
                     energy_diff = eigenvalues(nocc + j) - eigenvalues(i)
                     IF (ABS(energy_diff) <= eps_degenerate) CYCLE
                     g(i, j, i_dir) &
                        = -gaussi*((-gaussi*projected_h(j, i) &
                                    + gaussi*eigenvalues(nocc + j)*projected_s(j, i))/energy_diff &
                                   + projected_d(j, i))/SQRT(bs_env%ri_rs%cell%deth)
                  END DO
               END DO
            END DO
            DO t = 1, n_time
               DO j = 1, n_virt
                  DO i = n_frozen + 1, nocc
                     energy_diff = eigenvalues(nocc + j) - eigenvalues(i)
                     time_weight = f_k*EXP(-energy_diff* &
                                           bs_env%time_frequency_grid%imaginary_time(t))
                     DO d = 1, 3
                        DO c = 1, 3
                           head_tau(c, d, t) = head_tau(c, d, t) + &
                                               time_weight*CONJG(g(i, j, c))*g(i, j, d)
                        END DO
                     END DO
                  END DO
               END DO
            END DO
            DEALLOCATE (projected_h, projected_s, projected_d, g)
         END DO
         DEALLOCATE (x_orth, h_orth, coeff)
      END DO
      CALL para_env%sum(head_tau)
      DEALLOCATE (bloch, operators_k, phase_angle, phase_cos, phase_sin, weight_re, weight_im, &
                  recv_buffer, &
                  send_counts, send_displs, recv_counts, recv_displs, u_orth, s_values, e_orth, &
                  eigenvalues)

      CALL timestop(handle)

   END SUBROUTINE dense_k_mesh_chi_head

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
!> \brief Project an AO operator between virtual and occupied MOs, C_virt^H X C_occ, with the
!>        occupied bands 1, ..., nocc and the virtual bands first_virtual, ..., n_mo (they overlap
!>        at finite T).
!> \param operator_ao ...
!> \param coeff MO coefficients in ascending order of energy
!> \param nocc ...
!> \param first_virtual ...
!> \param projected ...
! **************************************************************************************************
   SUBROUTINE project_virtual_occupied(operator_ao, coeff, nocc, first_virtual, projected)
      COMPLEX(dp), INTENT(IN)                            :: operator_ao(:, :), coeff(:, :)
      INTEGER, INTENT(IN)                                :: nocc, first_virtual
      COMPLEX(dp), INTENT(OUT)                           :: projected(:, :)

      COMPLEX(dp), ALLOCATABLE                           :: work(:, :)
      INTEGER                                            :: n_ao, n_virt

      n_ao = SIZE(operator_ao, 1)
      n_virt = SIZE(coeff, 2) - first_virtual + 1
      ALLOCATE (work(n_ao, nocc))
      CALL zgemm('N', 'N', n_ao, nocc, n_ao, z_one, operator_ao, n_ao, coeff, SIZE(coeff, 1), &
                 z_zero, work, n_ao)
      CALL zgemm('C', 'N', n_virt, nocc, n_ao, z_one, coeff(:, first_virtual:), SIZE(coeff, 1), &
                 work, n_ao, z_zero, projected, n_virt)
      DEALLOCATE (work)
   END SUBROUTINE project_virtual_occupied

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
