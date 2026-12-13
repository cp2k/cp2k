!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Hartree-Fock exchange with k-points and the real-space resolution of the identity
!>        (RI-RS). Indices: μ, ν atomic orbitals; l, l' RI-RS grid points r_l; R cells of the
!>        lattice; k points of the SCF mesh (N_k points); σ spin; ϕ_μ(k,r_l) = Σ_R e^{ik·R}
!>        ϕ_μ(r_l - R) the AO Bloch sums on the grid; S(k) the AO overlap. With the density
!>        matrix on the grid points,
!>
!>          D_ll'(k) = Σ_μν ϕ_μ(k,r_l) P_μν(k) ϕ_ν*(k,r_l'),   P(k) = Σ_R e^{ik·R} P(R),
!>
!>        the exchange energy per unit cell is
!>
!>          E_x = -α s/2 Σ_σ Σ_R Σ_ll' V_ll'(R) D^σ_ll'(R)² + α s a Σ_σ (1/N_k) Σ_k Tr[P^σ S P^σ S],
!>
!>        α the fraction of exchange, s = 1/2 (RKS, D and P of both spins) or 1 (UKS, D^σ and
!>        P^σ of each spin), V_ll'(R) the RI-RS Coulomb interaction of the grid
!>        points (coulomb_interaction_of_ll). The second term is the q → 0 limit of the 1/q²
!>        singularity of the Coulomb interaction: a is its energy per unit of (s/N_k) Σ f², with the
!>        occupation numbers f (add_exchange_energy_singular_correction). For the short-range
!>        interaction erfc(ω r)/r (HSE), V_ll'(R) comes from V^SR(q), which is finite at q = 0, and
!>        a = 0. E_x is the exact-exchange energy E^EXX of RI-RS RPA with k-points
!>        (compute_exchange_energy_ri_rs) for a general density matrix instead of occupied orbitals,
!>        derived here.
!>        The exchange matrix K(k) = N_k ∂E_x/∂P(k)ᵀ and its images K(R) are the exact derivative
!>        of E_x with respect to the images P(R) of the SCF, so that E_x = 1/2 Σ_R Tr[K(R) P(R)].
!>        The response forces of a linear-response kernel evaluate the forces twice, for P + D and
!>        P - D (add_exchange_response_forces_stress); a bilinear version would cost one evaluation.
! **************************************************************************************************
MODULE hfx_ri_rs_kp
   USE admm_types,                      ONLY: get_admm_env
   USE atomic_kind_types,               ONLY: atomic_kind_type,&
                                              get_atomic_kind_set
   USE auto_ri_basis_optimization,      ONLY: auto_ri_basis_of_first_geometry,&
                                              create_auto_ri_reference_pool,&
                                              generate_auto_ri_basis
   USE auto_ri_types,                   ONLY: read_auto_ri_input
   USE basis_set_types,                 ONLY: gto_basis_set_p_type
   USE cell_types,                      ONLY: cell_type
   USE cp_blacs_env,                    ONLY: cp_blacs_env_create,&
                                              cp_blacs_env_release,&
                                              cp_blacs_env_type
   USE cp_cfm_types,                    ONLY: cp_cfm_copy_general,&
                                              cp_cfm_create,&
                                              cp_cfm_release,&
                                              cp_cfm_set_submatrix,&
                                              cp_cfm_type
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_add,&
                                              dbcsr_copy,&
                                              dbcsr_get_block_p,&
                                              dbcsr_p_type,&
                                              dbcsr_set
   USE cp_dbcsr_operations,             ONLY: dbcsr_allocate_matrix_set,&
                                              dbcsr_deallocate_matrix_set
   USE cp_fm_pool_types,                ONLY: cp_fm_pool_type,&
                                              fm_pool_create_fm,&
                                              fm_pool_give_back_fm
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_get_info,&
                                              cp_fm_type
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_get_default_io_unit,&
                                              cp_logger_type,&
                                              cp_to_string
   USE hfx_ri_rs_kp_types,              ONLY: hfx_ri_rs_kp_release,&
                                              hfx_ri_rs_kp_type
   USE hfx_types,                       ONLY: hfx_type
   USE input_constants,                 ONLY: do_potential_short
   USE input_section_types,             ONLY: section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: default_path_length,&
                                              dp,&
                                              int_8
   USE kpoint_types,                    ONLY: get_kpoint_info,&
                                              kpoint_type
   USE mathconstants,                   ONLY: twopi,&
                                              z_zero
   USE mathlib,                         ONLY: diag_complex
   USE message_passing,                 ONLY: mp_para_env_release,&
                                              mp_para_env_type
   USE particle_types,                  ONLY: particle_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_force_types,                  ONLY: qs_force_type
   USE qs_integral_utils,               ONLY: basis_set_list_setup
   USE qs_interactions,                 ONLY: init_interaction_radii_orb_basis
   USE qs_kind_types,                   ONLY: qs_kind_type
   USE qs_ks_types,                     ONLY: qs_ks_env_type
   USE qs_matrix_pools,                 ONLY: mpools_get,&
                                              qs_matrix_pools_type
   USE qs_mo_types,                     ONLY: get_mo_set,&
                                              mo_set_type
   USE qs_neighbor_list_types,          ONLY: get_iterator_info,&
                                              neighbor_list_iterate,&
                                              neighbor_list_iterator_create,&
                                              neighbor_list_iterator_p_type,&
                                              neighbor_list_iterator_release,&
                                              neighbor_list_set_p_type
   USE qs_overlap,                      ONLY: build_overlap_force
   USE qs_scf_types,                    ONLY: qs_scf_env_type
   USE ri_rs_api,                       ONLY: &
        G_ll_minus_k_from_conjugate_G_ll_k, X_ll_fft_create, X_ll_fft_release, X_ll_fft_type, &
        X_ll_k_to_cells, Z_lP_times_coulomb_matrix, add_exchange_energy_derivative_Z_lP, &
        add_exchange_energy_singular_correction, add_ll_matrices_times_vectors, &
        ao_bloch_sums_on_grid, complex_bytes, compute_G_ll_k_from_MOs, &
        compute_K_q_from_metric_and_coulomb, exchange_energy_and_derivative_from_Phi_PQ, &
        exchange_operator_times_orbitals, exchange_plan_and_coulomb_of_ll, &
        exchange_singular_correction_virial, forces_stress_from_ao_values, &
        forces_stress_from_fit_coefficients, forces_stress_from_metric_and_coulomb, &
        full_k_mesh_of_scf, grid_and_auto_ri_from_first_geometry, image_weights_of_ll, &
        ll_images_at_k_points, mesh_points_in_exchange_order, metric_and_coulomb_adjoints, &
        min_screening_exponent, read_rirs_grid_opt, read_rirs_input, real_bytes, &
        ri_2c_integrals_of_all_cells, ri_matrix_of_q_type, ri_rs_first_geometry_type, &
        ri_rs_kp_create, ri_rs_set_basis_and_parallel_environment, set_ri_rs_kp_defaults, &
        store_grid_and_auto_ri_of_first_geometry
   USE scf_control_types,               ONLY: scf_control_type
   USE util,                            ONLY: sort
   USE virial_types,                    ONLY: virial_type
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'hfx_ri_rs_kp'

   ! memory per rank of one round or batch of the Bloch sums X(k) = Σ_R e^{ik·R} X(R)
   REAL(KIND=dp), PARAMETER :: bloch_batch_bytes = 128.0_dp*1024.0_dp**2
   ! Eigenvalues λ of P(k) with |λ| below this fraction of max |λ| do not enter D_ll'(k)
   REAL(KIND=dp), PARAMETER :: eps_density_matrix_eigenvalue = 1.0E-12_dp

   PUBLIC :: add_exchange_response_forces_stress, add_exchange_response_matrix, &
             exchange_matrices_at_band_kpoints, hfx_ri_rs_kp_forces_stress, hfx_ri_rs_kp_update_ks

CONTAINS

! **************************************************************************************************
!> \brief Adds the RI-RS exchange matrix K(R) of the density matrix images P(R) to the
!>        Kohn-Sham images and the exchange energy E_x to ehfx
!> \param qs_env cell, atoms, basis sets, k points and the overlap images S(R)
!> \param ri_rs_hfx RI-RS exchange data of the current geometry
!> \param ri_rs_section DFT%XC%HF%RI_RS input section
!> \param first_geometry RI-RS grid and AUTO_RI basis of the first geometry of the run
!> \param ks_matrix Kohn-Sham images, indexed (spin, image); K(R) is added
!> \param rho_ao density matrix images P(R), indexed (spin, image)
!> \param ehfx exchange energy, E_x is added
!> \param geometry_did_change the atoms or the cell have moved since the last call
!> \param hf_fraction fraction α of the exchange
!> \param potential_parameter interaction: COULOMB 1/r or SHORTRANGE erfc(ω r)/r
!> \param calculate_forces the build of the forces after the SCF, which keeps the AUTO_RI basis
! **************************************************************************************************
   SUBROUTINE hfx_ri_rs_kp_update_ks(qs_env, ri_rs_hfx, ri_rs_section, first_geometry, ks_matrix, &
                                     rho_ao, ehfx, geometry_did_change, hf_fraction, &
                                     potential_parameter, calculate_forces)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx
      TYPE(section_vals_type), POINTER                   :: ri_rs_section
      TYPE(ri_rs_first_geometry_type), INTENT(INOUT)     :: first_geometry
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: ks_matrix, rho_ao
      REAL(KIND=dp), INTENT(INOUT)                       :: ehfx
      LOGICAL, INTENT(IN)                                :: geometry_did_change
      REAL(KIND=dp), INTENT(IN)                          :: hf_fraction
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential_parameter
      LOGICAL, INTENT(IN)                                :: calculate_forces

      CHARACTER(LEN=*), PARAMETER :: routineN = 'hfx_ri_rs_kp_update_ks'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: exchange_k(:, :, :), P_k(:, :, :)
      INTEGER                                            :: handle, i_img, ispin, n_ao, n_ks_builds, &
                                                            nimages, nkp_local, nspins
      REAL(KIND=dp)                                      :: e_x
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(qs_scf_env_type), POINTER                     :: scf_env
      TYPE(scf_control_type), POINTER                    :: scf_control

      CALL timeset(routineN, handle)

      ! once per geometry; the first geometry fixes the RI-RS grid and, after its SCF, the
      ! AUTO_RI basis
      IF (geometry_did_change .OR. .NOT. ASSOCIATED(ri_rs_hfx)) THEN
         CALL hfx_ri_rs_kp_release(ri_rs_hfx)
         CALL setup_ri_rs_exchange(qs_env, ri_rs_hfx, ri_rs_section, first_geometry, rho_ao, &
                                   potential_parameter, 0)
      ELSE IF (ri_rs_hfx%rebuild_auto_ri_in_this_scf .AND. .NOT. calculate_forces) THEN
         ! REBUILD_AUTO_RI_EVERY_N_SCF_STEPS: AUTO_RI basis from the current P(R) on the RI-RS grid
         ! of the start, while the SCF error exceeds REBUILD_AUTO_RI_ABOVE_EPS_SCF_TIMES*EPS_SCF; a
         ! rebuild changes E_x by the discrete change of the basis, and the SCF converges only with
         ! a fixed basis
         n_ks_builds = ri_rs_hfx%n_ks_builds
         CALL get_qs_env(qs_env, scf_env=scf_env, scf_control=scf_control)
         IF (MODULO(n_ks_builds, ri_rs_hfx%rebuild_auto_ri_every_n_scf_steps) == 0 .AND. &
             scf_env%iter_delta > &
             ri_rs_hfx%rebuild_auto_ri_above_eps_scf_times*scf_control%eps_scf) THEN
            CALL hfx_ri_rs_kp_release(ri_rs_hfx)
            first_geometry%rebuild_auto_ri = .TRUE.
            CALL setup_ri_rs_exchange(qs_env, ri_rs_hfx, ri_rs_section, first_geometry, rho_ao, &
                                      potential_parameter, n_ks_builds)
         END IF
      END IF
      ri_rs_hfx%n_ks_builds = ri_rs_hfx%n_ks_builds + 1

      CALL get_qs_env(qs_env, dft_control=dft_control)
      nspins = dft_control%nspins
      nimages = dft_control%nimages
      nkp_local = ri_rs_hfx%k_counts(ri_rs_hfx%ri_rs%para_env%mepos)
      n_ao = ri_rs_hfx%ri_rs_kp%n_ao

      ! K(R) and P(R) of this build, kept for a band structure
      IF (.NOT. ASSOCIATED(ri_rs_hfx%exchange_images)) THEN
         CALL dbcsr_allocate_matrix_set(ri_rs_hfx%exchange_images, nspins, nimages)
         CALL dbcsr_allocate_matrix_set(ri_rs_hfx%density_matrix_images, nspins, nimages)
         DO ispin = 1, nspins
            DO i_img = 1, nimages
               ALLOCATE (ri_rs_hfx%exchange_images(ispin, i_img)%matrix, &
                         ri_rs_hfx%density_matrix_images(ispin, i_img)%matrix)
               CALL dbcsr_copy(ri_rs_hfx%exchange_images(ispin, i_img)%matrix, &
                               ks_matrix(ispin, i_img)%matrix)
            END DO
         END DO
      END IF
      DO ispin = 1, nspins
         DO i_img = 1, nimages
            CALL dbcsr_copy(ri_rs_hfx%density_matrix_images(ispin, i_img)%matrix, &
                            rho_ao(ispin, i_img)%matrix)
         END DO
      END DO
      ALLOCATE (P_k(n_ao, n_ao, nkp_local), exchange_k(n_ao, n_ao, nkp_local))
      DO ispin = 1, nspins
         CALL bloch_matrices_of_images(ri_rs_hfx, rho_ao(ispin, :), .TRUE., P_k)
         CALL exchange_matrix_and_energy(ri_rs_hfx, P_k, hf_fraction, exchange_k, e_x)
         DO i_img = 1, nimages
            CALL dbcsr_set(ri_rs_hfx%exchange_images(ispin, i_img)%matrix, 0.0_dp)
         END DO
         CALL add_images_of_bloch_matrices(ri_rs_hfx, exchange_k, &
                                           ri_rs_hfx%exchange_images(ispin, :), .TRUE.)
         DO i_img = 1, nimages
            CALL dbcsr_add(ks_matrix(ispin, i_img)%matrix, &
                           ri_rs_hfx%exchange_images(ispin, i_img)%matrix, &
                           1.0_dp, 1.0_dp)
         END DO
         ehfx = ehfx + e_x
      END DO
      DEALLOCATE (P_k, exchange_k)

      CALL timestop(handle)

   END SUBROUTINE hfx_ri_rs_kp_update_ks

! **************************************************************************************************
!> \brief Adds the change α K(R)[D] of the RI-RS exchange matrix for the change D(R) of the density
!>        matrix images to the images V(R) (the exchange matrix is linear in the density matrix);
!>        nothing without DFT%XC%HF%RI_RS
!> \param qs_env HF data, cell, atoms and k points
!> \param density_matrix_response D(R), indexed (spin, image)
!> \param potential_response V(R), indexed (spin, image); α K(R)[D] is added
! **************************************************************************************************
   SUBROUTINE add_exchange_response_matrix(qs_env, density_matrix_response, potential_response)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:, :), INTENT(IN)    :: density_matrix_response
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: potential_response

      CHARACTER(LEN=*), PARAMETER :: routineN = 'add_exchange_response_matrix'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: D_k(:, :, :), exchange_k(:, :, :)
      INTEGER                                            :: handle, ispin, n_ao, nkp_local, nspins
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(hfx_type), DIMENSION(:, :), POINTER           :: x_data

      CALL get_qs_env(qs_env, x_data=x_data, dft_control=dft_control)
      IF (.NOT. ASSOCIATED(x_data)) RETURN
      IF (.NOT. x_data(1, 1)%do_hfx_ri_rs) RETURN
      CALL timeset(routineN, handle)

      nspins = dft_control%nspins
      nkp_local = x_data(1, 1)%ri_rs_hfx%k_counts(x_data(1, 1)%ri_rs_hfx%ri_rs%para_env%mepos)
      n_ao = x_data(1, 1)%ri_rs_hfx%ri_rs_kp%n_ao
      ALLOCATE (D_k(n_ao, n_ao, nkp_local), exchange_k(n_ao, n_ao, nkp_local))
      DO ispin = 1, nspins
         CALL bloch_matrices_of_images(x_data(1, 1)%ri_rs_hfx, density_matrix_response(ispin, :), &
                                       .TRUE., D_k)
         CALL exchange_matrix_and_energy(x_data(1, 1)%ri_rs_hfx, D_k, &
                                         x_data(1, 1)%general_parameter%fraction, &
                                         exchange_k)
         CALL add_images_of_bloch_matrices(x_data(1, 1)%ri_rs_hfx, exchange_k, &
                                           potential_response(ispin, :), .TRUE.)
      END DO
      DEALLOCATE (D_k, exchange_k)

      CALL timestop(handle)

   END SUBROUTINE add_exchange_response_matrix

! **************************************************************************************************
!> \brief Forces and stress of the RI-RS exchange term Tr[D K[P]] of a Z-vector Lagrangian at fixed
!>        density matrix images P(R) and D(R). E_x[P] is quadratic in P, so
!>
!>          Tr[D K[P]] = 1/2 ( E_x[P + D] - E_x[P - D] ),
!>
!>        and the derivatives are those of hfx_ri_rs_kp_forces_stress at P ± D; nothing without
!>        DFT%XC%HF%RI_RS
!> \param qs_env HF data, forces and virial
!> \param rho_ao P(R) of the SCF, indexed (spin, image)
!> \param density_matrix_response D(R), indexed (spin, image)
! **************************************************************************************************
   SUBROUTINE add_exchange_response_forces_stress(qs_env, rho_ao, density_matrix_response)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:, :), INTENT(IN)    :: rho_ao, density_matrix_response

      INTEGER                                            :: i_img, ispin, nimages, nspins, &
                                                            sign_of_response
      LOGICAL                                            :: use_virial
      REAL(KIND=dp), DIMENSION(3, 3)                     :: pv_fock_4c_scf
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER :: density_matrix_plus_minus_response
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(hfx_type), DIMENSION(:, :), POINTER           :: x_data
      TYPE(virial_type), POINTER                         :: virial

      CALL get_qs_env(qs_env, x_data=x_data, virial=virial, dft_control=dft_control)
      IF (.NOT. ASSOCIATED(x_data)) RETURN
      IF (.NOT. x_data(1, 1)%do_hfx_ri_rs) RETURN
      nspins = dft_control%nspins
      nimages = dft_control%nimages
      use_virial = virial%pv_availability .AND. (.NOT. virial%pv_numer)

      ! hfx_ri_rs_kp_forces_stress adds -virial to pv_fock_4c
      pv_fock_4c_scf(:, :) = virial%pv_fock_4c
      virial%pv_fock_4c(:, :) = 0.0_dp
      NULLIFY (density_matrix_plus_minus_response)
      CALL dbcsr_allocate_matrix_set(density_matrix_plus_minus_response, nspins, nimages)
      DO i_img = 1, nimages
         DO ispin = 1, nspins
            ALLOCATE (density_matrix_plus_minus_response(ispin, i_img)%matrix)
         END DO
      END DO
      DO sign_of_response = 1, -1, -2
         DO i_img = 1, nimages
            DO ispin = 1, nspins
               CALL dbcsr_copy(density_matrix_plus_minus_response(ispin, i_img)%matrix, &
                               rho_ao(ispin, i_img)%matrix)
               CALL dbcsr_add(density_matrix_plus_minus_response(ispin, i_img)%matrix, &
                              density_matrix_response(ispin, i_img)%matrix, &
                              1.0_dp, REAL(sign_of_response, dp))
            END DO
         END DO
         CALL hfx_ri_rs_kp_forces_stress(qs_env, x_data(1, 1)%ri_rs_hfx, &
                                         density_matrix_plus_minus_response, &
                                         0.5_dp*REAL(sign_of_response, dp)* &
                                         x_data(1, 1)%general_parameter%fraction, &
                                         use_virial)
      END DO
      CALL dbcsr_deallocate_matrix_set(density_matrix_plus_minus_response)
      IF (use_virial) THEN
         virial%pv_exx(:, :) = virial%pv_exx - virial%pv_fock_4c
         virial%pv_virial(:, :) = virial%pv_virial - virial%pv_fock_4c
      END IF
      virial%pv_fock_4c(:, :) = pv_fock_4c_scf

   END SUBROUTINE add_exchange_response_forces_stress

! **************************************************************************************************
!> \brief Exchange matrices of a band structure at its k points k′,
!>
!>          K(k′) = α s ϕ(k′)† Y(k′) ϕ(k′) + 2 α s a S(k′) P(k′) S(k′),
!>          Y_ll'(k′) = -Σ_R e^{ik′·R} V_ll'(R) D_ll'(R),
!>
!>        with the exact AO Bloch sums ϕ_μ(k′,r_l), D_ll'(R) of the density matrix P(R) of the last
!>        Kohn-Sham build (the one of K(R) in H(R), not the one after the last diagonalisation) and
!>        the same images R of every (r_l, r_l') as on the SCF k mesh, where K(k′) is the K(k) of
!>        the SCF. Between the mesh points K(k′) replaces the Fourier sum of the images K(R), which
!>        does not know S(k′): its error enters the band energies divided by the smallest eigenvalue
!>        of S(k′). P(k′) is the Fourier sum of the images P(R); a = 0 for erfc(ω r)/r. Nothing
!>        without DFT%XC%HF%RI_RS.
!> \param qs_env HF data and overlap images
!> \param kpoint band-structure k points with their kp groups and matrix pools
!> \param matrix_ks Kohn-Sham images H(R) of the SCF
!> \param matrix_ks_bands H(R) - K(R); matrix_ks without DFT%XC%HF%RI_RS
!> \param exchange_matrix K(k′) of the band k points of this kp group, indexed (local k′, spin);
!>        not allocated without DFT%XC%HF%RI_RS
! **************************************************************************************************
   SUBROUTINE exchange_matrices_at_band_kpoints(qs_env, kpoint, matrix_ks, matrix_ks_bands, &
                                                exchange_matrix)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoint
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_ks, matrix_ks_bands
      TYPE(cp_cfm_type), ALLOCATABLE, INTENT(OUT)        :: exchange_matrix(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'exchange_matrices_at_band_kpoints'
      REAL(KIND=dp), PARAMETER                           :: band_pass_bytes = 1024.0_dp**3

      COMPLEX(KIND=dp), ALLOCATABLE :: D_k(:, :, :), exchange_one_k(:, :), P_band(:, :, :), &
         P_mesh(:, :, :), phi_band(:, :, :), S_band(:, :, :), Y_band(:, :, :), Y_phi(:, :, :)
      INTEGER :: first_band, first_image(3), handle, i_img, ik, ik_band, ik_local, ispin, &
         last_image(3), n_ao, n_band, n_band_kpoints_per_pass, nimages, nspins, owner
      INTEGER, ALLOCATABLE                               :: band_counts(:), band_order(:)
      REAL(KIND=dp)                                      :: alpha_s
      REAL(KIND=dp), ALLOCATABLE                         :: D_R(:, :, :, :), image_weights(:, :, :)
      TYPE(cp_fm_pool_type), POINTER                     :: ao_ao_fm_pool
      TYPE(cp_fm_struct_type), POINTER                   :: matrix_struct
      TYPE(cp_fm_type)                                   :: fm_template
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx
      TYPE(hfx_type), DIMENSION(:, :), POINTER           :: x_data
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(qs_matrix_pools_type), POINTER                :: mpools

      matrix_ks_bands => matrix_ks
      CALL get_qs_env(qs_env, x_data=x_data)
      IF (.NOT. ASSOCIATED(x_data)) RETURN
      IF (.NOT. x_data(1, 1)%do_hfx_ri_rs) RETURN
      CALL timeset(routineN, handle)
      CALL get_qs_env(qs_env, dft_control=dft_control)
      IF (dft_control%do_admm) THEN
         CPABORT("BAND_STRUCTURE with DFT%XC%HF%RI_RS is not implemented with ADMM")
      END IF

      ri_rs_hfx => x_data(1, 1)%ri_rs_hfx
      para_env => ri_rs_hfx%ri_rs%para_env
      nspins = dft_control%nspins
      nimages = dft_control%nimages
      n_ao = ri_rs_hfx%ri_rs_kp%n_ao
      alpha_s = x_data(1, 1)%general_parameter%fraction*ri_rs_hfx%spin_factor
      CALL get_qs_env(qs_env, matrix_s_kp=matrix_s)

      NULLIFY (matrix_ks_bands)
      CALL dbcsr_allocate_matrix_set(matrix_ks_bands, nspins, nimages)
      DO ispin = 1, nspins
         DO i_img = 1, nimages
            ALLOCATE (matrix_ks_bands(ispin, i_img)%matrix)
            CALL dbcsr_copy(matrix_ks_bands(ispin, i_img)%matrix, matrix_ks(ispin, i_img)%matrix)
            CALL dbcsr_add(matrix_ks_bands(ispin, i_img)%matrix, &
                           ri_rs_hfx%exchange_images(ispin, i_img)%matrix, &
                           1.0_dp, -1.0_dp)
         END DO
      END DO

      CALL get_kpoint_info(kpoint, mpools=mpools)
      CALL mpools_get(mpools, ao_ao_fm_pool=ao_ao_fm_pool)
      CALL fm_pool_create_fm(ao_ao_fm_pool, fm_template)
      CALL cp_fm_get_info(fm_template, matrix_struct=matrix_struct)
      ALLOCATE (exchange_matrix(kpoint%kp_range(2) - kpoint%kp_range(1) + 1, nspins))
      DO ispin = 1, nspins
         DO ik_local = 1, SIZE(exchange_matrix, 1)
            CALL cp_cfm_create(exchange_matrix(ik_local, ispin), matrix_struct)
         END DO
      END DO
      CALL fm_pool_give_back_fm(ao_ao_fm_pool, fm_template)

      ! D_ll'(R) V_ll'(R) of each spin
      ALLOCATE (P_mesh(n_ao, n_ao, ri_rs_hfx%k_counts(para_env%mepos)), &
                D_R(ri_rs_hfx%plan%n_ll, 1, SIZE(ri_rs_hfx%V_R, 3), nspins), &
                exchange_one_k(n_ao, n_ao))
      DO ispin = 1, nspins
         CALL bloch_matrices_of_images(ri_rs_hfx, ri_rs_hfx%density_matrix_images(ispin, :), &
                                       .TRUE., P_mesh)
         CALL density_matrix_on_grid_pairs(ri_rs_hfx, ri_rs_hfx%plan, P_mesh, D_k)
         CALL X_ll_k_to_cells(D_k, ri_rs_hfx%plan, values_R=D_R(:, :, :, ispin))
         DEALLOCATE (D_k)
         D_R(:, :, :, ispin) = -ri_rs_hfx%V_R*D_R(:, :, :, ispin)
      END DO
      DEALLOCATE (P_mesh)
      CALL image_weights_of_ll(ri_rs_hfx%ri_rs_kp, para_env, first_image, last_image, image_weights)

      ! passes of band k points whose Y_ll'(k′) take at most band_pass_bytes per rank; in a pass the
      ! band k point i on rank MODULO(i - 1, num_pe), sent in the order of
      ! add_ll_matrices_times_vectors
      n_band_kpoints_per_pass = &
         MAX(1, MIN(kpoint%nkp, INT(band_pass_bytes/(complex_bytes*REAL(ri_rs_hfx%plan%n_ll, dp)))))
      DO first_band = 1, kpoint%nkp, n_band_kpoints_per_pass
         n_band = MIN(n_band_kpoints_per_pass, kpoint%nkp - first_band + 1)
         ASSOCIATE (xkp_pass => kpoint%xkp(:, first_band:first_band + n_band - 1))
            CALL mesh_points_in_exchange_order([(.TRUE., ik=1, n_band)], para_env%num_pe, 1, &
                                               band_order, band_counts)
            CALL ao_bloch_sums_on_grid(ri_rs_hfx%ri_rs_kp, phi_band, &
                                       xkp_pass(:, para_env%mepos + 1:n_band:para_env%num_pe))
            ALLOCATE (S_band(n_ao, n_ao, band_counts(para_env%mepos)), &
                      P_band(n_ao, n_ao, band_counts(para_env%mepos)), &
                      Y_phi(ri_rs_hfx%ri_rs%n_grid_points, n_ao, band_counts(para_env%mepos)), &
                      Y_band(ri_rs_hfx%plan%n_ll, 1, n_band))
            CALL bloch_matrices_of_images(ri_rs_hfx, matrix_s(1, :), .FALSE., S_band, xkp_pass)
            DO ispin = 1, nspins
               CALL ll_images_at_k_points(ri_rs_hfx%plan, D_R(:, :, :, ispin), &
                                          ri_rs_hfx%kpoints%nkp_grid, &
                                          first_image, last_image, image_weights, &
                                          xkp_pass(:, band_order), Y_band(:, 1, :), &
                                          [(ik, ik=1, n_band)])
               Y_phi(:, :, :) = z_zero
               CALL add_ll_matrices_times_vectors(Y_band, para_env, ri_rs_hfx%plan, band_counts, &
                                                  phi_band, Y_phi)
               CALL bloch_matrices_of_images(ri_rs_hfx, ri_rs_hfx%density_matrix_images(ispin, :), &
                                             .TRUE., P_band, xkp_pass)
               DO ik = 1, n_band
                  owner = MODULO(ik - 1, para_env%num_pe)
                  IF (para_env%mepos == owner) THEN
                     ik_local = (ik - 1)/para_env%num_pe + 1
                     exchange_one_k(:, :) = alpha_s* &
                                            (MATMUL(CONJG(TRANSPOSE(phi_band(:, :, ik_local))), &
                                                    Y_phi(:, :, ik_local)) + &
                                             2.0_dp*ri_rs_hfx%singular_energy_per_occupation* &
                                             MATMUL(S_band(:, :, ik_local), &
                                                    MATMUL(P_band(:, :, ik_local), &
                                                           S_band(:, :, ik_local))))
                  END IF
                  CALL para_env%bcast(exchange_one_k, owner)
                  ik_band = first_band + ik - 1
                  IF (ik_band >= kpoint%kp_range(1) .AND. ik_band <= kpoint%kp_range(2)) THEN
                     CALL cp_cfm_set_submatrix(exchange_matrix(ik_band - kpoint%kp_range(1) + 1, &
                                                               ispin), exchange_one_k)
                  END IF
               END DO
            END DO
         END ASSOCIATE
         DEALLOCATE (S_band, P_band, Y_phi, Y_band, phi_band, band_order, band_counts)
      END DO
      DEALLOCATE (D_R, exchange_one_k, image_weights)

      CALL timestop(handle)

   END SUBROUTINE exchange_matrices_at_band_kpoints

! **************************************************************************************************
!> \brief Forces and stress of the RI-RS exchange energy at the fixed density matrix images P(R),
!>
!>          E_x = -α s/2 Σ_σ Σ_R Σ_ll' V_ll'(R) D_ll'(R)² + α s a Σ_σ (1/N_k) Σ_k Tr[P S P S],
!>
!>        with the RI-RS grid points moving with their atoms. Terms: the AO values ϕ_μ(k,r_l) in
!>        D_ll'(k) (Ξ = ∂E_x/∂ϕ), the fit coefficients Z_lP(q), the RI metric M(q) and the Coulomb
!>        matrix V(q) in V_ll'(q) = Σ_PQ Z_lP(q) [M⁺ V M⁺]_PQ(q) Z_l'Q(q)*, the overlap S(k) and the
!>        cell dependence of a. The change of P(R) is in the energy-weighted density matrix of
!>        the SCF.
!> \param qs_env forces, virial, overlap images and neighbour lists
!> \param ri_rs_hfx RI-RS exchange data of the current geometry
!> \param rho_ao density matrix images P(R), indexed (spin, image)
!> \param hf_fraction fraction α of the exchange
!> \param use_virial the stress tensor is computed
! **************************************************************************************************
   SUBROUTINE hfx_ri_rs_kp_forces_stress(qs_env, ri_rs_hfx, rho_ao, &
                                         hf_fraction, use_virial)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rho_ao
      REAL(KIND=dp), INTENT(IN)                          :: hf_fraction
      LOGICAL, INTENT(IN)                                :: use_virial

      CHARACTER(LEN=*), PARAMETER :: routineN = 'hfx_ri_rs_kp_forces_stress'

      CHARACTER(LEN=7)                                   :: ao_basis_type
      COMPLEX(KIND=dp), ALLOCATABLE :: D_k(:, :, :), dE_dZ(:, :, :), gamma_K(:, :, :), &
         gamma_M(:, :, :), gamma_V(:, :, :), overlap_term_k(:, :, :), P_k(:, :, :), &
         Phi_ll_q(:, :, :), PSP(:, :), xi(:, :, :, :), Y_phi(:, :, :), Z_adjoint_zero(:, :), &
         Z_times_V(:, :, :)
      INTEGER                                            :: handle, i_img, iatom, ikp_local, &
                                                            iq_local, ispin, n_ao, n_grid, &
                                                            n_q_solved, n_RI, natom, nimages, nkp, &
                                                            nkp_local, nspins
      INTEGER, ALLOCATABLE                               :: atom_of_kind(:), kind_of(:), &
                                                            q_counts(:), q_in_send_order(:)
      LOGICAL, ALLOCATABLE                               :: q_of_this_rank(:)
      REAL(KIND=dp)                                      :: alpha_s_per_k, spin_factor, &
                                                            squared_occupation_sum, virial(3, 3)
      REAL(KIND=dp), ALLOCATABLE                         :: dE_dR(:, :), overlap_force(:, :)
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: overlap_term
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_ao
      TYPE(qs_force_type), DIMENSION(:), POINTER         :: force
      TYPE(qs_ks_env_type), POINTER                      :: ks_env
      TYPE(ri_matrix_of_q_type), ALLOCATABLE             :: Phi_PQ(:)
      TYPE(virial_type), POINTER                         :: cp2k_virial
      TYPE(X_ll_fft_type)                                :: plan_q

      CALL timeset(routineN, handle)

      IF (.NOT. ri_rs_hfx%ri_rs_kp%keep_derivative_intermediates) THEN
         CALL cp_abort(__LOCATION__, &
                       "DFT%XC%HF%RI_RS: forces requested, but the RI-RS setup of "// &
                       "this geometry was made without the derivative data")
      END IF

      CALL get_qs_env(qs_env, force=force, virial=cp2k_virial, atomic_kind_set=atomic_kind_set, &
                      natom=natom, ks_env=ks_env, dft_control=dft_control)
      CALL ao_basis_overlap_and_neighbor_list(qs_env, ao_basis_type, matrix_s, sab_ao)
      para_env => ri_rs_hfx%ri_rs%para_env
      nspins = dft_control%nspins
      nimages = dft_control%nimages
      spin_factor = ri_rs_hfx%spin_factor
      nkp = ri_rs_hfx%kpoints%nkp
      nkp_local = ri_rs_hfx%k_counts(para_env%mepos)
      n_ao = ri_rs_hfx%ri_rs_kp%n_ao
      n_grid = ri_rs_hfx%ri_rs%n_grid_points
      n_RI = ri_rs_hfx%ri_rs_kp%n_RI
      n_q_solved = SIZE(ri_rs_hfx%ri_rs_kp%Z_lP_q, 3)

      ! FFT plan of the q points of Z_lP(q), owned by MOD(q,P)
      ALLOCATE (q_of_this_rank(nkp))
      q_of_this_rank(:) = ri_rs_hfx%ri_rs_kp%local_index_of_q > 0
      CALL mesh_points_in_exchange_order(q_of_this_rank, para_env%num_pe, 0, q_in_send_order, &
                                         q_counts)
      CALL X_ll_fft_create(ri_rs_hfx%ri_rs_kp, 1, 1, para_env, plan_q, .FALSE., q_in_send_order)
      CALL G_ll_minus_k_from_conjugate_G_ll_k(plan_q)
      DEALLOCATE (q_of_this_rank)

      ALLOCATE (Z_times_V(n_grid, n_RI, n_q_solved), dE_dZ(n_grid, n_RI, n_q_solved), &
                Phi_ll_q(plan_q%n_ll, 1, SIZE(q_in_send_order)), Phi_PQ(n_q_solved))
      dE_dZ(:, :, :) = z_zero
      DO iq_local = 1, n_q_solved
         ALLOCATE (Phi_PQ(iq_local)%values(n_RI, n_RI, 1), SOURCE=0.0_dp)
      END DO
      CALL Z_lP_times_coulomb_matrix(ri_rs_hfx%ri_rs_kp, ri_rs_hfx%coulomb_q, Z_times_V)
      ALLOCATE (P_k(n_ao, n_ao, nkp_local), Y_phi(n_grid, n_ao, nkp_local), PSP(n_ao, n_ao), &
                xi(n_grid, n_ao, nkp_local, 1), overlap_term_k(n_ao, n_ao, nkp_local))
      xi(:, :, :, :) = z_zero
      overlap_term_k(:, :, :) = z_zero
      squared_occupation_sum = 0.0_dp
      alpha_s_per_k = hf_fraction*spin_factor/REAL(nkp, dp)
      DO ispin = 1, nspins
         CALL bloch_matrices_of_images(ri_rs_hfx, rho_ao(ispin, :), .TRUE., P_k)
         ! AO values: dE_x = 2 Re Σ_k Σ_lμ Ξ_lμ(k) dϕ_μ(k,r_l), Ξ(k) = (α s/N_k) [Y(k) ϕ(k) P(k)]*
         CALL density_matrix_on_grid_pairs(ri_rs_hfx, ri_rs_hfx%plan, P_k, D_k)
         CALL exchange_operator_times_orbitals(ri_rs_hfx%plan, ri_rs_hfx%V_R, D_k, para_env, &
                                               ri_rs_hfx%k_counts, ri_rs_hfx%ao_on_grid, Y_phi)
         DO ikp_local = 1, nkp_local
            xi(:, :, ikp_local, 1) = xi(:, :, ikp_local, 1) + alpha_s_per_k* &
                                     CONJG(MATMUL(Y_phi(:, :, ikp_local), P_k(:, :, ikp_local)))
         END DO
         ! fit coefficients and the RI Coulomb matrix: dE_x/dZ_lP(q) and Φ_PQ(q)
         CALL density_matrix_on_grid_pairs(ri_rs_hfx, plan_q, P_k, D_k)
         CALL add_exchange_energy_derivative_Z_lP(ri_rs_hfx%ri_rs_kp, plan_q, D_k, spin_factor, &
                                                  q_counts, &
                                                  Z_times_V, Phi_ll_q, dE_dZ, Phi_PQ)
         ! 1/q² singularity: dE = α s a (1/N_k) Σ_k 2 Tr[P S P dS]
         DO ikp_local = 1, nkp_local
            PSP(:, :) = MATMUL(P_k(:, :, ikp_local), &
                               MATMUL(ri_rs_hfx%overlap_k(:, :, ikp_local), P_k(:, :, ikp_local)))
            squared_occupation_sum = &
               squared_occupation_sum + &
               alpha_s_per_k*REAL(SUM(TRANSPOSE(PSP)*ri_rs_hfx%overlap_k(:, :, ikp_local)), dp)
            overlap_term_k(:, :, ikp_local) = overlap_term_k(:, :, ikp_local) - &
                                              2.0_dp*hf_fraction*spin_factor* &
                                              ri_rs_hfx%singular_energy_per_occupation*PSP
         END DO
      END DO
      CALL para_env%sum(squared_occupation_sum)
      DEALLOCATE (P_k, Y_phi, PSP, D_k, Phi_ll_q, Z_times_V)
      CALL X_ll_fft_release(plan_q)
      dE_dZ(:, :, :) = hf_fraction*dE_dZ
      DO iq_local = 1, n_q_solved
         Phi_PQ(iq_local)%values(:, :, :) = hf_fraction*Phi_PQ(iq_local)%values
      END DO

      ! Γ_K = dE_x/d(M⁺ V M⁺), then Γ^M, Γ^V; on even k meshes q = 0 is the q point N_k + 1 of the
      ! derivative routines, where E_x has no term
      ALLOCATE (gamma_K(n_RI, n_RI, n_q_solved), SOURCE=z_zero)
      CALL exchange_energy_and_derivative_from_Phi_PQ(ri_rs_hfx%ri_rs_kp, ri_rs_hfx%coulomb_q, &
                                                      Phi_PQ, dE_dV_metric_eigenbasis=gamma_K)
      DEALLOCATE (Phi_PQ)
      CALL metric_and_coulomb_adjoints(ri_rs_hfx%ri_rs_kp, gamma_K, gamma_M, gamma_V)
      DEALLOCATE (gamma_K)

      CALL forces_stress_from_ao_values(ri_rs_hfx%ri_rs_kp, xi, dE_dR, virial)
      CALL forces_stress_from_metric_and_coulomb(ri_rs_hfx%ri_rs_kp, qs_env, gamma_M, gamma_V, &
                                                 dE_dR, virial, &
                                                 ri_rs_hfx%omega_short_range)
      IF (ri_rs_hfx%ri_rs_kp%iq_zero == 0) ALLOCATE (Z_adjoint_zero(n_grid, n_RI), SOURCE=z_zero)
      CALL forces_stress_from_fit_coefficients(ri_rs_hfx%ri_rs_kp, ri_rs_hfx%ri_rs_kp%Z_lP_q, &
                                               dE_dZ, &
                                               ri_rs_hfx%ri_rs_kp%Z_lP_zero, Z_adjoint_zero, &
                                               dE_dR, virial)
      IF (ri_rs_hfx%omega_short_range == 0.0_dp) THEN
         CALL exchange_singular_correction_virial(ri_rs_hfx%ri_rs%cell%hmat, &
                                                  ri_rs_hfx%kpoints%xkp(1:3, 1:nkp), &
                                                  squared_occupation_sum, virial)
      END IF

      ! overlap: dE = Σ_R Tr[X(R) dS(R)] with X(k) = 2 α s a P S P; build_overlap_force adds
      ! -Σ_R Tr[W(R) dS(R)]
      ALLOCATE (overlap_term(nimages))
      DO i_img = 1, nimages
         ALLOCATE (overlap_term(i_img)%matrix)
         CALL dbcsr_copy(overlap_term(i_img)%matrix, matrix_s(1, i_img)%matrix)
         CALL dbcsr_set(overlap_term(i_img)%matrix, 0.0_dp)
      END DO
      CALL add_images_of_bloch_matrices(ri_rs_hfx, overlap_term_k, overlap_term, .FALSE.)
      DEALLOCATE (overlap_term_k)
      ALLOCATE (overlap_force(3, natom), SOURCE=0.0_dp)
      CALL build_overlap_force(ks_env, overlap_force, TRIM(ao_basis_type), TRIM(ao_basis_type), &
                               sab_ao, matrixkp_p=overlap_term)
      CALL dbcsr_deallocate_matrix_set(overlap_term)
      CALL para_env%sum(overlap_force)
      dE_dR(:, :) = dE_dR + overlap_force

      ! the force arrays hold dE/dR; the virial of hfx_ks_matrix_kp is -pv_fock_4c
      IF (para_env%mepos == 0) THEN
         CALL get_atomic_kind_set(atomic_kind_set, atom_of_kind=atom_of_kind, kind_of=kind_of)
         DO iatom = 1, natom
            force(kind_of(iatom))%fock_4c(:, atom_of_kind(iatom)) = &
               force(kind_of(iatom))%fock_4c(:, atom_of_kind(iatom)) + dE_dR(:, iatom)
         END DO
         IF (use_virial) cp2k_virial%pv_fock_4c(:, :) = cp2k_virial%pv_fock_4c - virial
      END IF
      DEALLOCATE (dE_dR, overlap_force, q_in_send_order, q_counts)

      CALL timestop(handle)

   END SUBROUTINE hfx_ri_rs_kp_forces_stress

! **************************************************************************************************
!> \brief Exchange matrix K(k) = N_k ∂E_x/∂P(k)ᵀ of the owned k points and the exchange energy
!>        E_x = 1/(2 N_k) Σ_k Tr[K(k) P(k)] of one density matrix P(k) (both spins or one spin)
!> \param ri_rs_hfx RI-RS exchange data of the current geometry
!> \param P_k P(k) of the owned k points, indexed (μ, ν, local k)
!> \param hf_fraction fraction α of the exchange
!> \param exchange_k K(k) of the owned k points, indexed (μ, ν, local k)
!> \param e_x E_x, summed over all ranks, if present
! **************************************************************************************************
   SUBROUTINE exchange_matrix_and_energy(ri_rs_hfx, P_k, hf_fraction, exchange_k, e_x)
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx
      COMPLEX(KIND=dp), INTENT(IN)                       :: P_k(:, :, :)
      REAL(KIND=dp), INTENT(IN)                          :: hf_fraction
      COMPLEX(KIND=dp), INTENT(OUT)                      :: exchange_k(:, :, :)
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: e_x

      CHARACTER(LEN=*), PARAMETER :: routineN = 'exchange_matrix_and_energy'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: D_k(:, :, :), SPS(:, :), Y_phi(:, :, :)
      INTEGER                                            :: handle, ikp_local, n_ao, n_grid, nkp, &
                                                            nkp_local
      REAL(KIND=dp)                                      :: alpha_s
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      para_env => ri_rs_hfx%ri_rs%para_env
      nkp = ri_rs_hfx%ri_rs_kp%nkp
      nkp_local = SIZE(P_k, 3)
      n_ao = ri_rs_hfx%ri_rs_kp%n_ao
      n_grid = ri_rs_hfx%ri_rs%n_grid_points
      alpha_s = hf_fraction*ri_rs_hfx%spin_factor
      ALLOCATE (Y_phi(n_grid, n_ao, nkp_local), SPS(n_ao, n_ao))

      CALL density_matrix_on_grid_pairs(ri_rs_hfx, ri_rs_hfx%plan, P_k, D_k)

      ! [Y ϕ_ν]_l = -Σ_l' [Σ_R e^{ik·R} V_ll'(R) D_ll'(R)] ϕ_ν(k,r_l'),  K(k) = α s ϕ† Y ϕ
      CALL exchange_operator_times_orbitals(ri_rs_hfx%plan, ri_rs_hfx%V_R, D_k, para_env, &
                                            ri_rs_hfx%k_counts, ri_rs_hfx%ao_on_grid, Y_phi)
      DO ikp_local = 1, nkp_local
         exchange_k(:, :, ikp_local) = &
            alpha_s*MATMUL(CONJG(TRANSPOSE(ri_rs_hfx%ao_on_grid(:, :, ikp_local))), &
                           Y_phi(:, :, ikp_local))
         ! 1/q² singularity: ΔE = α s a (1/N_k) Σ_k Tr[P S P S], ΔK(k) = 2 α s a S P S
         SPS(:, :) = MATMUL(ri_rs_hfx%overlap_k(:, :, ikp_local), &
                            MATMUL(P_k(:, :, ikp_local), ri_rs_hfx%overlap_k(:, :, ikp_local)))
         exchange_k(:, :, ikp_local) = exchange_k(:, :, ikp_local) + &
                                       2.0_dp*alpha_s*ri_rs_hfx%singular_energy_per_occupation*SPS
      END DO
      IF (PRESENT(e_x)) THEN
         e_x = 0.0_dp
         DO ikp_local = 1, nkp_local
            e_x = e_x + 0.5_dp/REAL(nkp, dp)* &
                  REAL(SUM(TRANSPOSE(exchange_k(:, :, ikp_local))*P_k(:, :, ikp_local)), dp)
         END DO
         CALL para_env%sum(e_x)
      END IF
      DEALLOCATE (Y_phi, SPS, D_k)

      CALL timestop(handle)

   END SUBROUTINE exchange_matrix_and_energy

! **************************************************************************************************
!> \brief D_ll'(k) = Σ_μν ϕ_μ(k,r_l) P_μν(k) ϕ_ν*(k,r_l') on the (r_l, r_l') of a plan, from
!>        P(k) = U λ U†: D_ll'(k) = Σ_n λ_n ψ_n(k,r_l) ψ_n*(k,r_l') with ψ_n = Σ_μ ϕ_μ U_μn, the
!>        positive and the negative λ_n separately. Only the orbitals of nonzero λ_n enter: for the
!>        SCF density matrix the occupied ones, and no negative part.
!> \param ri_rs_hfx AO values ϕ_μ(k,r_l) of the owned k points
!> \param plan (r_l, r_l') and the order of the k points
!> \param P_k P(k) of the owned k points, indexed (μ, ν, local k)
!> \param D_k D_ll'(k), allocated here, indexed ((l,l') of this rank, 1, k in the order of the plan)
! **************************************************************************************************
   SUBROUTINE density_matrix_on_grid_pairs(ri_rs_hfx, plan, P_k, D_k)
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx
      TYPE(X_ll_fft_type), INTENT(INOUT)                 :: plan
      COMPLEX(KIND=dp), INTENT(IN)                       :: P_k(:, :, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: D_k(:, :, :)

      COMPLEX(KIND=dp), ALLOCATABLE :: D_negative(:, :, :), density_matrix_eigenvectors(:, :, :), &
         orbitals(:, :, :), P_copy(:, :)
      INTEGER                                            :: ikp_local, n_ao, n_negative, n_positive, &
                                                            nkp_local
      REAL(KIND=dp)                                      :: max_abs_eigenvalue
      REAL(KIND=dp), ALLOCATABLE :: density_matrix_eigenvalues(:, :), weights(:, :)

      n_ao = SIZE(P_k, 1)
      nkp_local = SIZE(P_k, 3)
      ALLOCATE (density_matrix_eigenvectors(n_ao, n_ao, nkp_local), P_copy(n_ao, n_ao), &
                density_matrix_eigenvalues(n_ao, nkp_local))
      DO ikp_local = 1, nkp_local
         P_copy(:, :) = P_k(:, :, ikp_local)
         CALL diag_complex(P_copy, density_matrix_eigenvectors(:, :, ikp_local), &
                           density_matrix_eigenvalues(:, ikp_local))
         max_abs_eigenvalue = MAXVAL(ABS(density_matrix_eigenvalues(:, ikp_local)))
         WHERE (ABS(density_matrix_eigenvalues(:, ikp_local)) < &
                eps_density_matrix_eigenvalue*max_abs_eigenvalue) &
            density_matrix_eigenvalues(:, ikp_local) = 0.0_dp
      END DO
      ! ascending λ: the n_positive last and the n_negative first eigenvectors, the same on
      ! all ranks
      n_positive = MAXVAL(COUNT(density_matrix_eigenvalues > 0.0_dp, DIM=1))
      n_negative = MAXVAL(COUNT(density_matrix_eigenvalues < 0.0_dp, DIM=1))
      CALL ri_rs_hfx%ri_rs%para_env%max(n_positive)
      CALL ri_rs_hfx%ri_rs%para_env%max(n_negative)

      ALLOCATE (D_k(plan%n_ll, 1, ri_rs_hfx%kpoints%nkp))
      ALLOCATE (orbitals(ri_rs_hfx%ri_rs%n_grid_points, n_positive, nkp_local), &
                weights(n_positive, nkp_local))
      DO ikp_local = 1, nkp_local
         orbitals(:, :, ikp_local) = &
            MATMUL(ri_rs_hfx%ao_on_grid(:, :, ikp_local), &
                   density_matrix_eigenvectors(:, n_ao - n_positive + 1:n_ao, ikp_local))
         weights(:, ikp_local) = &
            MAX(density_matrix_eigenvalues(n_ao - n_positive + 1:n_ao, ikp_local), 0.0_dp)
      END DO
      CALL compute_G_ll_k_from_MOs(plan, ri_rs_hfx%ri_rs%para_env, orbitals, weights, D_k)
      DEALLOCATE (orbitals, weights)
      IF (n_negative > 0) THEN
         ALLOCATE (orbitals(ri_rs_hfx%ri_rs%n_grid_points, n_negative, nkp_local), &
                   weights(n_negative, nkp_local), &
                   D_negative(plan%n_ll, 1, ri_rs_hfx%kpoints%nkp))
         DO ikp_local = 1, nkp_local
            orbitals(:, :, ikp_local) = &
               MATMUL(ri_rs_hfx%ao_on_grid(:, :, ikp_local), &
                      density_matrix_eigenvectors(:, 1:n_negative, ikp_local))
            weights(:, ikp_local) = &
               MAX(-density_matrix_eigenvalues(1:n_negative, ikp_local), 0.0_dp)
         END DO
         CALL compute_G_ll_k_from_MOs(plan, ri_rs_hfx%ri_rs%para_env, orbitals, weights, D_negative)
         D_k(:, :, :) = D_k - D_negative
         DEALLOCATE (orbitals, weights, D_negative)
      END IF
      DEALLOCATE (density_matrix_eigenvectors, P_copy, density_matrix_eigenvalues)

   END SUBROUTINE density_matrix_on_grid_pairs

! **************************************************************************************************
!> \brief RI-RS data of a geometry: RI metric, AUTO_RI basis, RI-RS grid, Z_lP(q),
!>        V_ll'(R), the AO Bloch sums ϕ_μ(k,r_l) and S(k) on the full k mesh and the energy of
!>        the 1/q² singularity per occupation (zero for erfc(ω r)/r).
!> \param qs_env cell, atoms, basis sets, k points and S(R)
!> \param ri_rs_hfx RI-RS exchange data, allocated here
!> \param ri_rs_section DFT%XC%HF%RI_RS input section
!> \param first_geometry RI-RS grid and AUTO_RI basis of the first geometry: read from
!>        RESTART_FILE_NAME, or stored here at the first geometry and written to
!>        <PROJECT>-HF_RI_RS.restart
!> \param rho_ao density matrix images P(R), indexed (spin, image)
!> \param potential_parameter interaction: COULOMB 1/r or SHORTRANGE erfc(ω r)/r
!> \param n_ks_builds_of_density_matrix number of Kohn-Sham builds of this SCF before rho_ao, 0 for
!>        the density matrix of the SCF guess
! **************************************************************************************************
   SUBROUTINE setup_ri_rs_exchange(qs_env, ri_rs_hfx, ri_rs_section, first_geometry, rho_ao, &
                                   potential_parameter, n_ks_builds_of_density_matrix)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx
      TYPE(section_vals_type), POINTER                   :: ri_rs_section
      TYPE(ri_rs_first_geometry_type), INTENT(INOUT)     :: first_geometry
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rho_ao
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential_parameter
      INTEGER, INTENT(IN)                                :: n_ks_builds_of_density_matrix

      CHARACTER(LEN=*), PARAMETER :: routineN = 'setup_ri_rs_exchange'

      CHARACTER(LEN=7)                                   :: ao_basis_type
      CHARACTER(LEN=default_path_length)                 :: restart_file_name
      INTEGER                                            :: handle, i_rank, ikind, ikp, n_ao, n_RI, &
                                                            nkind, nkp, nspins, unit_nr
      INTEGER, ALLOCATABLE                               :: ao_image_cells(:, :)
      LOGICAL                                            :: auto_ri_from_density_matrix
      REAL(KIND=dp)                                      :: eps_filter, regularization_RI
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(cell_type), POINTER                           :: cell
      TYPE(coulomb_operator_type)                        :: ri_metric
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s, matrix_w
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_type), POINTER                         :: kpoints_scf
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_ao, sab_images
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, atomic_kind_set=atomic_kind_set, cell=cell, &
                      particle_set=particle_set, &
                      qs_kind_set=qs_kind_set, para_env=para_env, blacs_env=blacs_env, &
                      kpoints=kpoints_scf, dft_control=dft_control, nkind=nkind)
      CALL ao_basis_overlap_and_neighbor_list(qs_env, ao_basis_type, matrix_s, sab_ao)
      nspins = dft_control%nspins
      logger => cp_get_default_logger()
      unit_nr = cp_logger_get_default_io_unit(logger)
      IF (kpoints_scf%symmetry) CPABORT("DFT%XC%HF%RI_RS requires KPOINTS%SYMMETRY F")

      ALLOCATE (ri_rs_hfx)
      ri_rs_hfx%spin_factor = MERGE(0.5_dp, 1.0_dp, nspins == 1)
      ! 1. grid, AUTO_RI basis and d_lP computation of the first geometry of this run or of the
      !    restart file of an earlier run, if available; the energy-weighted density matrix exists
      !    if the run computes forces (qs_energies_init)
      CALL section_vals_val_get(ri_rs_section, "RESTART_FILE_NAME", c_val=restart_file_name)
      CALL get_qs_env(qs_env, matrix_w_kp=matrix_w)
      CALL grid_and_auto_ri_from_first_geometry(first_geometry, ri_rs_hfx%ri_rs, &
                                                ri_rs_hfx%auto_ri, restart_file_name, &
                                                ASSOCIATED(matrix_w), particle_set, para_env)
      auto_ri_from_density_matrix = .NOT. ri_rs_hfx%ri_rs%use_auto_ri_of_first_geometry
      ri_rs_hfx%n_ks_builds = n_ks_builds_of_density_matrix
      CALL section_vals_val_get(ri_rs_section, "REBUILD_AUTO_RI_EVERY_N_SCF_STEPS", &
                                i_val=ri_rs_hfx%rebuild_auto_ri_every_n_scf_steps)
      CALL section_vals_val_get(ri_rs_section, "REBUILD_AUTO_RI_ABOVE_EPS_SCF_TIMES", &
                                r_val=ri_rs_hfx%rebuild_auto_ri_above_eps_scf_times)
      ri_rs_hfx%rebuild_auto_ri_in_this_scf = auto_ri_from_density_matrix .AND. &
                                              ri_rs_hfx%rebuild_auto_ri_every_n_scf_steps > 0
      ri_rs_hfx%ri_rs%atomic_kind_set => atomic_kind_set
      ri_rs_hfx%ri_rs%cell => cell
      ri_rs_hfx%ri_rs%particle_set => particle_set
      CALL read_rirs_input(ri_rs_hfx%ri_rs, ri_rs_section)
      CALL read_rirs_grid_opt(ri_rs_hfx%ri_rs, &
                              section_vals_get_subs_vals(ri_rs_section, "GRID_OPTIMIZATION"))
      CALL read_auto_ri_input(ri_rs_hfx%auto_ri, &
                              section_vals_get_subs_vals(ri_rs_section, "AUTO_RI"), .TRUE.)
      CALL section_vals_val_get(ri_rs_section, "EPS_FILTER", r_val=eps_filter)
      CALL section_vals_val_get(ri_rs_section, "REGULARIZATION_RI", r_val=regularization_RI)

      ! 2. RI metric erfc(ω r)/r, TIKHONOV, REGULARIZATION_RI and AO radius as in RI-RS RPA
      CALL section_vals_val_get(ri_rs_section, "RI_CUTOFF_ATTENUATION", r_val=ri_metric%omega)
      CALL set_ri_rs_kp_defaults(ri_rs_hfx%ri_rs, ri_metric, regularization_RI, .FALSE.)

      ! 3. AO basis (AUX_FIT with ADMM) and the reference RI pool of AUTO_RI
      CALL create_auto_ri_reference_pool(qs_env, TRIM(ao_basis_type), ri_rs_hfx%auto_ri, &
                                         ri_metric, para_env, unit_nr)
      ALLOCATE (ri_rs_hfx%basis_set_AO(nkind), ri_rs_hfx%basis_set_RI(nkind))
      CALL basis_set_list_setup(ri_rs_hfx%basis_set_AO, TRIM(ao_basis_type), qs_kind_set)
      CALL basis_set_list_setup(ri_rs_hfx%basis_set_RI, "RI_AUX", qs_kind_set)
      ! radii of the RI pool functions for the screening of the metric and three-center integrals
      DO ikind = 1, nkind
         CALL init_interaction_radii_orb_basis(ri_rs_hfx%basis_set_RI(ikind)%gto_basis_set, &
                                               eps_filter)
      END DO
      CALL ri_rs_set_basis_and_parallel_environment(ri_rs_hfx%ri_rs, para_env, unit_nr, &
                                                    ri_rs_hfx%basis_set_AO, &
                                                    ri_rs_hfx%basis_set_RI, ri_metric, .TRUE.)

      ! 4. full k mesh, its k points on rank MODULO(k-1, ranks), the image blocks of the SCF
      !    and S(k)
      CALL full_k_mesh_of_scf(kpoints_scf, ri_rs_hfx%kpoints)
      nkp = ri_rs_hfx%kpoints%nkp
      ALLOCATE (ri_rs_hfx%k_counts(0:para_env%num_pe - 1), SOURCE=0)
      DO ikp = 1, nkp
         i_rank = MODULO(ikp - 1, para_env%num_pe)
         ri_rs_hfx%k_counts(i_rank) = ri_rs_hfx%k_counts(i_rank) + 1
      END DO
      n_ao = SUM(ri_rs_hfx%ri_rs%sizes_AO)
      ! P(R) and K(R) have the blocks of the neighbour list of the k-point images, which reaches
      ! INTERACTION_POTENTIAL%CUTOFF_RADIUS beyond the AO overlap; with ADMM sab_aux_fit does
      IF (dft_control%do_admm) THEN
         sab_images => sab_ao
      ELSE
         CALL get_kpoint_info(kpoints_scf, sab_nl=sab_images)
      END IF
      CALL image_blocks_and_supercell_weights(kpoints_scf, sab_images, ri_rs_hfx, rho_ao(1, :))
      ALLOCATE (ri_rs_hfx%overlap_k(n_ao, n_ao, ri_rs_hfx%k_counts(para_env%mepos)))
      CALL bloch_matrices_of_images(ri_rs_hfx, matrix_s(1, :), .FALSE., ri_rs_hfx%overlap_k)
      ! 5. AUTO_RI basis from the natural orbitals of P(k) in the SCF of the first geometry, the
      !    contraction of the first geometry at all later ones
      IF (auto_ri_from_density_matrix) THEN
         IF (unit_nr > 0) THEN
            IF (n_ks_builds_of_density_matrix == 0) THEN
               WRITE (unit_nr, '(T2,A,T71,A10)') &
                  "AUTO_RI| RI basis from the density matrix of the", "SCF guess"
            ELSE
               WRITE (unit_nr, '(T2,A,T71,I10)') &
                  "AUTO_RI| RI basis from the density matrix after Kohn-Sham builds", &
                  n_ks_builds_of_density_matrix
            END IF
         END IF
         CALL auto_ri_basis_from_natural_orbitals(qs_env, ri_rs_hfx, rho_ao)
      ELSE
         CALL auto_ri_basis_of_first_geometry(ri_rs_hfx%auto_ri, ri_rs_hfx%ri_rs)
      END IF
      n_RI = SUM(ri_rs_hfx%auto_ri%sizes_opt_RI)
      CALL cp_fm_struct_create(ri_rs_hfx%ri_matrix_struct, context=blacs_env, nrow_global=n_RI, &
                               ncol_global=n_RI, para_env=para_env)

      ! 6. RI-RS grid, Z_lP(q), K(q) = M(q)⁻¹ V(q)^½ and V_ll'(R) on the full k mesh
      CALL cells_of_ao_images(ri_rs_hfx%basis_set_AO, cell%hmat, &
                              ri_rs_hfx%ri_rs%ao_radius_factor*eps_filter, &
                              ao_image_cells)
      CALL ri_rs_kp_create(ri_rs_hfx%ri_rs_kp, ri_rs_hfx%ri_rs, ri_rs_hfx%kpoints, nkp, &
                           ri_rs_hfx%auto_ri, ao_image_cells, ri_rs_hfx%ri_matrix_struct, &
                           eps_filter, regularization_RI, first_geometry%forces_in_run)
      DEALLOCATE (ao_image_cells)
      ! lattice sum M_PQ(R) of the RI metric for M(q) in compute_K_q_from_metric_and_coulomb
      CALL ri_2c_integrals_of_all_cells(ri_rs_hfx%ri_rs_kp%metric_lattice, &
                                        ri_rs_hfx%ri_rs_kp%metric_lattice_cells, &
                                        ri_rs_hfx%ri_rs%ri_metric, 0.0_dp, qs_env, &
                                        ri_rs_hfx%ri_rs%basis_set_RI, &
                                        ri_rs_hfx%ri_matrix_struct, ri_rs_hfx%auto_ri%enabled)
      ri_rs_hfx%omega_short_range = 0.0_dp
      IF (potential_parameter%potential_type == do_potential_short) THEN
         ri_rs_hfx%omega_short_range = potential_parameter%omega
      END IF
      CALL compute_K_q_from_metric_and_coulomb(ri_rs_hfx%ri_rs_kp, qs_env, &
                                               omega_short_range=ri_rs_hfx%omega_short_range)
      ! P(-k) = P(k)* for real images P(R): D_ll'(-k) = D_ll'(k)*
      CALL exchange_plan_and_coulomb_of_ll(ri_rs_hfx%ri_rs_kp, ri_rs_hfx%plan, &
                                           ri_rs_hfx%coulomb_q, ri_rs_hfx%V_R)
      IF (.NOT. first_geometry%forces_in_run) DEALLOCATE (ri_rs_hfx%coulomb_q)
      CALL ao_bloch_sums_on_grid(ri_rs_hfx%ri_rs_kp, ri_rs_hfx%ao_on_grid)

      ! 7. energy of the 1/q² singularity per unit of (s/N_k) Σ_σ,nk f_nk², zero for erfc(ω r)/r
      ri_rs_hfx%singular_energy_per_occupation = 0.0_dp
      IF (ri_rs_hfx%omega_short_range == 0.0_dp) THEN
         CALL add_exchange_energy_singular_correction(cell%hmat, cell%perd, &
                                                      ri_rs_hfx%kpoints%xkp(1:3, 1:nkp), &
                                                      1.0_dp, -1, &
                                                      ri_rs_hfx%singular_energy_per_occupation)
      END IF

      ! the grid and the AUTO_RI basis of the first geometry are kept for all later geometries
      CALL store_grid_and_auto_ri_of_first_geometry(first_geometry, ri_rs_hfx%ri_rs, &
                                                    ri_rs_hfx%auto_ri, &
                                                    particle_set, para_env, "HF_RI_RS")

      CALL timestop(handle)

   END SUBROUTINE setup_ri_rs_exchange

! **************************************************************************************************
!> \brief AUTO_RI basis of the first geometry from the natural orbitals of P(k) on the full k
!>        mesh (natural_orbitals_on_full_mesh): the orbitals of the electrons of every spin are
!>        occupied, the others empty
!> \param qs_env SCF guess, electrons and BLACS environment
!> \param ri_rs_hfx full k mesh, S(k), RI-RS setup and the AUTO_RI basis, set here
!> \param rho_ao density matrix images P(R), indexed (spin, image)
! **************************************************************************************************
   SUBROUTINE auto_ri_basis_from_natural_orbitals(qs_env, ri_rs_hfx, rho_ao)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rho_ao

      COMPLEX(KIND=dp), ALLOCATABLE                      :: P_k(:, :, :, :)
      INTEGER                                            :: ikp, ispin, n_ao, nelectron, nkp, nspins
      INTEGER, ALLOCATABLE                               :: n_occ(:)
      REAL(KIND=dp)                                      :: maxocc
      REAL(KIND=dp), ALLOCATABLE                         :: chemical_potential(:), &
                                                            eigenval_kp(:, :, :)
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_cfm_type), ALLOCATABLE                     :: mo_coeff_kp(:, :)
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL get_qs_env(qs_env, para_env=para_env, blacs_env=blacs_env, mos=mos, &
                      dft_control=dft_control)
      nspins = dft_control%nspins
      nkp = ri_rs_hfx%kpoints%nkp
      n_ao = SUM(ri_rs_hfx%ri_rs%sizes_AO)
      ! occupied: the natural orbitals of the electrons of the spin, the same number on all ranks
      ALLOCATE (n_occ(nspins), chemical_potential(nspins))
      chemical_potential(:) = 0.0_dp
      DO ispin = 1, nspins
         CALL get_mo_set(mos(ispin), nelectron=nelectron, maxocc=maxocc)
         n_occ(ispin) = MIN(NINT(REAL(nelectron, dp)/maxocc), n_ao - 1)
      END DO
      ALLOCATE (P_k(n_ao, n_ao, ri_rs_hfx%k_counts(para_env%mepos), nspins))
      DO ispin = 1, nspins
         CALL bloch_matrices_of_images(ri_rs_hfx, rho_ao(ispin, :), .TRUE., P_k(:, :, :, ispin))
      END DO
      CALL natural_orbitals_on_full_mesh(ri_rs_hfx, P_k, n_occ, blacs_env, mo_coeff_kp, eigenval_kp)
      DEALLOCATE (P_k)
      CALL generate_auto_ri_basis(qs_env, ri_rs_hfx%auto_ri, ri_rs_hfx%ri_rs, .TRUE., n_occ, n_ao, &
                                  mo_coeff_kp=mo_coeff_kp, eigenval_kp=eigenval_kp, &
                                  kpoints=ri_rs_hfx%kpoints, kT=0.0_dp, &
                                  chemical_potential=chemical_potential)
      DO ispin = 1, nspins
         DO ikp = 1, nkp
            CALL cp_cfm_release(mo_coeff_kp(ikp, ispin))
         END DO
      END DO
      DEALLOCATE (mo_coeff_kp, eigenval_kp, n_occ, chemical_potential)

   END SUBROUTINE auto_ri_basis_from_natural_orbitals

! **************************************************************************************************
!> \brief Natural orbitals of the density matrix on the full k mesh as orbitals for AUTO_RI:
!>        S(k)^½ P(k) S(k)^½ = V n V†, C(k) = S(k)^-½ V with the occupations n in descending
!>        order. The n_occ orbitals of largest occupation are occupied, with the energy -1, the
!>        others empty, with the energy +1, so that all energy weights of AUTO_RI are equal.
!> \param ri_rs_hfx full k mesh, owned k points and S(k)
!> \param P_k P(k) of the owned k points, indexed (μ, ν, local k, spin)
!> \param n_occ number of occupied orbitals of every spin
!> \param blacs_env BLACS environment of the orbital matrices
!> \param mo_coeff_kp C(k), indexed (k, spin)
!> \param eigenval_kp energies, indexed (n, k, spin)
! **************************************************************************************************
   SUBROUTINE natural_orbitals_on_full_mesh(ri_rs_hfx, P_k, n_occ, blacs_env, mo_coeff_kp, &
                                            eigenval_kp)
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx
      COMPLEX(KIND=dp), INTENT(IN)                       :: P_k(:, :, :, :)
      INTEGER, DIMENSION(:), INTENT(IN)                  :: n_occ
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_cfm_type), ALLOCATABLE, INTENT(OUT)        :: mo_coeff_kp(:, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: eigenval_kp(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'natural_orbitals_on_full_mesh'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: C_local(:, :, :, :), S_half(:, :), &
                                                            S_minus_half(:, :), U(:, :), work(:, :)
      INTEGER                                            :: handle, i, ikp, ikp_local, ispin, n_ao, &
                                                            nkp, nspins
      REAL(KIND=dp), ALLOCATABLE                         :: occupation(:), s_eigenvalues(:)
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_local
      TYPE(cp_cfm_type)                                  :: cfm_not_on_this_rank, mo_local
      TYPE(cp_fm_struct_type), POINTER                   :: mo_struct, struct_local
      TYPE(mp_para_env_type), POINTER                    :: para_env, para_env_local

      CALL timeset(routineN, handle)

      para_env => ri_rs_hfx%ri_rs%para_env
      n_ao = SIZE(P_k, 1)
      nkp = ri_rs_hfx%kpoints%nkp
      nspins = SIZE(P_k, 4)
      ALLOCATE (S_half(n_ao, n_ao), S_minus_half(n_ao, n_ao), U(n_ao, n_ao), work(n_ao, n_ao), &
                occupation(n_ao), s_eigenvalues(n_ao))
      ALLOCATE (eigenval_kp(n_ao, nkp, nspins))
      DO ispin = 1, nspins
         eigenval_kp(:, :, ispin) = MERGE(-1.0_dp, 1.0_dp, &
                                          SPREAD([(i, i=1, n_ao)], 2, nkp) <= n_occ(ispin))
      END DO

      ! every rank first computes the orbitals of its own k points, all ranks at the same time,
      ! and then sends them to the distributed matrices
      ALLOCATE (C_local(n_ao, n_ao, SIZE(P_k, 3), nspins))
      DO ikp_local = 1, SIZE(P_k, 3)
         work(:, :) = ri_rs_hfx%overlap_k(:, :, ikp_local)
         CALL diag_complex(work, U, s_eigenvalues)
         S_half(:, :) = MATMUL(U*SPREAD(SQRT(s_eigenvalues), 1, n_ao), CONJG(TRANSPOSE(U)))
         S_minus_half(:, :) = MATMUL(U*SPREAD(1.0_dp/SQRT(s_eigenvalues), 1, n_ao), &
                                     CONJG(TRANSPOSE(U)))
         DO ispin = 1, nspins
            work(:, :) = MATMUL(S_half, MATMUL(P_k(:, :, ikp_local, ispin), S_half))
            CALL diag_complex(work, U, occupation)
            ! descending occupations; the reversed columns are copied first because MATMUL of
            ! libgfortran (GCC 13-15) corrupts the heap for complex sections with negative
            ! stride, n > 128 (cf. GCC PR 97063)
            work(:, :) = U(:, n_ao:1:-1)
            C_local(:, :, ikp_local, ispin) = MATMUL(S_minus_half, work)
         END DO
      END DO

      ! every rank alone holds the orbitals of its own k points
      ALLOCATE (para_env_local)
      CALL para_env_local%from_split(para_env, para_env%mepos)
      CALL cp_blacs_env_create(blacs_local, para_env_local)
      CALL cp_fm_struct_create(struct_local, context=blacs_local, nrow_global=n_ao, &
                               ncol_global=n_ao)
      CALL cp_cfm_create(mo_local, struct_local)
      CALL cp_fm_struct_create(mo_struct, context=blacs_env, para_env=para_env, nrow_global=n_ao, &
                               ncol_global=n_ao)
      ALLOCATE (mo_coeff_kp(nkp, nspins))
      DO ikp = 1, nkp
         ikp_local = (ikp - 1)/para_env%num_pe + 1
         DO ispin = 1, nspins
            CALL cp_cfm_create(mo_coeff_kp(ikp, ispin), mo_struct)
            IF (MODULO(ikp - 1, para_env%num_pe) == para_env%mepos) THEN
               mo_local%local_data(:, :) = C_local(:, :, ikp_local, ispin)
               CALL cp_cfm_copy_general(mo_local, mo_coeff_kp(ikp, ispin), para_env)
            ELSE
               CALL cp_cfm_copy_general(cfm_not_on_this_rank, mo_coeff_kp(ikp, ispin), para_env)
            END IF
         END DO
      END DO
      CALL cp_fm_struct_release(mo_struct)
      CALL cp_cfm_release(mo_local)
      CALL cp_fm_struct_release(struct_local)
      CALL cp_blacs_env_release(blacs_local)
      CALL mp_para_env_release(para_env_local)
      DEALLOCATE (C_local, S_half, S_minus_half, U, work, occupation, s_eigenvalues)

      CALL timestop(handle)

   END SUBROUTINE natural_orbitals_on_full_mesh

! **************************************************************************************************
!> \brief Cells R of the AO images ϕ_μ(r - R) that reach the grid points of the cell R = 0: the
!>        cells nearer than the radius at which the most diffuse AO drops below eps
!> \param basis_set_AO AO basis sets of the kinds
!> \param hmat cell vectors a_i as columns
!> \param eps threshold of the AO values
!> \param ao_image_cells cells R, indexed (1:3, image)
! **************************************************************************************************
   SUBROUTINE cells_of_ao_images(basis_set_AO, hmat, eps, ao_image_cells)
      TYPE(gto_basis_set_p_type), DIMENSION(:), POINTER  :: basis_set_AO
      REAL(KIND=dp), INTENT(IN)                          :: hmat(3, 3), eps
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: ao_image_cells(:, :)

      INTEGER                                            :: i1, i2, i3, ikind, n_cells, n_max
      INTEGER, ALLOCATABLE                               :: cells(:, :)
      INTEGER, DIMENSION(3)                              :: cell, cell_adjacent
      REAL(KIND=dp)                                      :: alpha_min, radius

      alpha_min = HUGE(1.0_dp)
      DO ikind = 1, SIZE(basis_set_AO)
         alpha_min = MIN(alpha_min, min_screening_exponent(basis_set_AO(ikind)%gto_basis_set%zet))
      END DO
      radius = SQRT(-LOG(eps)/alpha_min)
      ! the distance of a cell R from the cell R = 0 is measured from the adjacent cell
      n_max = CEILING(radius/MINVAL(NORM2(hmat, DIM=1))) + 1
      ALLOCATE (cells(3, (2*n_max + 1)**3))
      n_cells = 0
      DO i1 = -n_max, n_max
         DO i2 = -n_max, n_max
            DO i3 = -n_max, n_max
               cell(:) = [i1, i2, i3]
               cell_adjacent(:) = cell - MAX(-1, MIN(1, cell))
               IF (NORM2(MATMUL(hmat, REAL(cell_adjacent, dp))) > radius) CYCLE
               n_cells = n_cells + 1
               cells(:, n_cells) = cell
            END DO
         END DO
      END DO
      ALLOCATE (ao_image_cells(3, n_cells), SOURCE=cells(:, 1:n_cells))
      DEALLOCATE (cells)

   END SUBROUTINE cells_of_ao_images

! **************************************************************************************************
!> \brief Bloch matrices X(k) = Σ_R e^{ik·R} X(R) of the owned k points from the images X(R) on the
!>        neighbour list of the SCF, as rskp_transform: an image block of an atom pair (i,j) of the
!>        neighbour list with i > j is stored as the block (j,i) and enters X(k) with e^{-ik·R} at
!>        (j,i). Unlike rskp_transform, images of the k mesh enter with their weight in the Born-von
!>        Karman supercell (image_blocks_and_supercell_weights). Every rank multiplies the blocks
!>        X_ij(R) of each of its atom pairs (i,j) with cos(k·sR) and sin(k·sR) of the k points of a
!>        round (DGEMM), C_ij(k) = Σ_R w_R e^{ik·sR} X_ij(R), and adds C_ij(k) at (i,j) and, for
!>        i ≠ j, C_ij(k)† at (j,i); one sum_scatter per round brings every X(k) to its rank. A round
!>        holds the same local k points of all ranks, at most bloch_batch_bytes per rank.
!>        rskp_transform is not used because it gives one k point as distributed DBCSR matrices,
!>        while the RI-RS exchange needs the dense X(k) of the owned k points on their rank, and
!>        because CP2K has no inverse transform k → R of a general matrix onto the images of the
!>        neighbour list (add_images_of_bloch_matrices), which has to use the same weights.
!> \param ri_rs_hfx image blocks, their cells and weights, the AO offsets of the atoms
!> \param images X(R), indexed (image)
!> \param periodic_images X(R) comes from the k mesh (density matrix), not from integrals (overlap)
!> \param matrix_k X(k), indexed (μ, ν, local k)
!> \param xkp k points instead of the full k mesh, k point i owned by rank MODULO(i - 1, num_pe)
! **************************************************************************************************
   SUBROUTINE bloch_matrices_of_images(ri_rs_hfx, images, periodic_images, matrix_k, xkp)
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx
      TYPE(dbcsr_p_type), DIMENSION(:), INTENT(IN)       :: images
      LOGICAL, INTENT(IN)                                :: periodic_images
      COMPLEX(KIND=dp), INTENT(OUT)                      :: matrix_k(:, :, :)
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: xkp(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'bloch_matrices_of_images'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: received
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         TARGET                                          :: sent
      COMPLEX(KIND=dp), DIMENSION(:, :), POINTER         :: sent_of_rank
      COMPLEX(KIND=dp), DIMENSION(:, :, :, :), POINTER   :: sent_k
      INTEGER :: first_block, first_local, handle, ib, icol, ik, irow, last_block, last_local, &
         n_ao, n_blocks, n_kpoints_of_rank, n_local, n_local_kpoints_per_round, n_rows_cols
      INTEGER, ALLOCATABLE                               :: first_ao_of_atom(:), last_ao_of_atom(:), &
                                                            round_k(:), round_slot(:, :), &
                                                            weighted_blocks(:)
      LOGICAL                                            :: found
      REAL(KIND=dp)                                      :: weight
      REAL(KIND=dp), ALLOCATABLE                         :: blocks_dense(:, :), cos_phase(:, :), &
                                                            imaginary_k(:, :), k_points(:, :), &
                                                            real_k(:, :), sin_phase(:, :)
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block

      CALL timeset(routineN, handle)

      IF (PRESENT(xkp)) THEN
         ALLOCATE (k_points, SOURCE=xkp)
      ELSE
         ALLOCATE (k_points, SOURCE=ri_rs_hfx%kpoints%xkp(:, 1:ri_rs_hfx%kpoints%nkp))
      END IF
      n_ao = SUM(ri_rs_hfx%ri_rs%sizes_AO)
      ALLOCATE (first_ao_of_atom(ri_rs_hfx%ri_rs%n_atom), last_ao_of_atom(ri_rs_hfx%ri_rs%n_atom))
      first_ao_of_atom(:) = first_ao_of_every_atom(ri_rs_hfx%ri_rs%sizes_AO)
      last_ao_of_atom(:) = first_ao_of_atom + ri_rs_hfx%ri_rs%sizes_AO - 1
      ASSOCIATE (para_env => ri_rs_hfx%ri_rs%para_env, &
                 n_local_max => (SIZE(k_points, 2) + ri_rs_hfx%ri_rs%para_env%num_pe - 1)/ &
                 ri_rs_hfx%ri_rs%para_env%num_pe)
         n_kpoints_of_rank = (SIZE(k_points, 2) - para_env%mepos + para_env%num_pe - 1)/ &
                             para_env%num_pe
         CPASSERT(SIZE(matrix_k, 3) == n_kpoints_of_rank)
         n_local_kpoints_per_round = &
            MAX(1, MIN(n_local_max, &
                       INT(bloch_batch_bytes/(complex_bytes*REAL(n_ao, dp)**2*para_env%num_pe))))
         DO first_local = 1, n_local_max, n_local_kpoints_per_round
            last_local = MIN(n_local_max, first_local + n_local_kpoints_per_round - 1)
            n_local = last_local - first_local + 1
            CALL k_points_of_round(SIZE(k_points, 2), para_env%num_pe, first_local, last_local, &
                                   round_k, round_slot)
            ALLOCATE (sent(n_ao*n_ao*n_local*para_env%num_pe), SOURCE=z_zero)
            sent_k(1:n_ao, 1:n_ao, 1:n_local, 0:para_env%num_pe - 1) => sent
            sent_of_rank(1:n_ao*n_ao*n_local, 0:para_env%num_pe - 1) => sent
            ! C_ij(k) of the atom pairs of this rank, the blocks of one pair in batches
            first_block = 1
            DO WHILE (first_block <= SIZE(ri_rs_hfx%image_blocks, 2))
               CALL blocks_of_atom_pair(ri_rs_hfx, periodic_images, first_block, last_block, &
                                        weighted_blocks)
               irow = ri_rs_hfx%image_blocks(2, first_block)
               icol = ri_rs_hfx%image_blocks(3, first_block)
               n_rows_cols = (last_ao_of_atom(irow) - first_ao_of_atom(irow) + 1)* &
                             (last_ao_of_atom(icol) - first_ao_of_atom(icol) + 1)
               n_blocks = MAX(1, INT(bloch_batch_bytes/(real_bytes*REAL(n_rows_cols, dp))))
               ALLOCATE (real_k(n_rows_cols, SIZE(round_k)), &
                         imaginary_k(n_rows_cols, SIZE(round_k)), &
                         SOURCE=0.0_dp)
               DO ib = 1, SIZE(weighted_blocks), n_blocks
                  ASSOCIATE (batch => weighted_blocks(ib:MIN(SIZE(weighted_blocks), &
                                                             ib + n_blocks - 1)))
                     ALLOCATE (blocks_dense(n_rows_cols, SIZE(batch)))
                     DO ik = 1, SIZE(batch)
                        weight = 1.0_dp
                        IF (periodic_images) weight = ri_rs_hfx%supercell_weights(batch(ik))
                        CALL dbcsr_get_block_p( &
                           matrix=images(ri_rs_hfx%image_blocks(1, batch(ik)))%matrix, &
                           row=irow, col=icol, block=block, found=found)
                        IF (found) THEN
                           blocks_dense(:, ik) = weight*RESHAPE(block, [n_rows_cols])
                        ELSE
                           ! S(R) has no block beyond the AO overlap
                           CPASSERT(.NOT. periodic_images)
                           blocks_dense(:, ik) = 0.0_dp
                        END IF
                     END DO
                     CALL phases_of_blocks_and_k_points(ri_rs_hfx%block_cells(:, batch), &
                                                        k_points(:, round_k), cos_phase, sin_phase)
                     CALL dgemm('N', 'N', n_rows_cols, SIZE(round_k), SIZE(batch), 1.0_dp, &
                                blocks_dense, n_rows_cols, cos_phase, SIZE(batch), 1.0_dp, &
                                real_k, n_rows_cols)
                     CALL dgemm('N', 'N', n_rows_cols, SIZE(round_k), SIZE(batch), 1.0_dp, &
                                blocks_dense, n_rows_cols, sin_phase, SIZE(batch), 1.0_dp, &
                                imaginary_k, n_rows_cols)
                     DEALLOCATE (blocks_dense, cos_phase, sin_phase)
                  END ASSOCIATE
               END DO
               DO ik = 1, SIZE(round_k)
                  ASSOCIATE (c_k => sent_k(first_ao_of_atom(irow):last_ao_of_atom(irow), &
                                           first_ao_of_atom(icol):last_ao_of_atom(icol), &
                                           round_slot(1, ik), round_slot(2, ik)), &
                             c_k_transposed => &
                             sent_k(first_ao_of_atom(icol):last_ao_of_atom(icol), &
                                    first_ao_of_atom(irow):last_ao_of_atom(irow), &
                                    round_slot(1, ik), round_slot(2, ik)))
                     c_k = c_k + CMPLX(RESHAPE(real_k(:, ik), SHAPE(c_k)), &
                                       RESHAPE(imaginary_k(:, ik), SHAPE(c_k)), KIND=dp)
                     IF (irow /= icol) THEN
                        c_k_transposed = c_k_transposed + &
                                         CONJG(TRANSPOSE(CMPLX(RESHAPE(real_k(:, ik), SHAPE(c_k)), &
                                                               RESHAPE(imaginary_k(:, ik), &
                                                                       SHAPE(c_k)), KIND=dp)))
                     END IF
                  END ASSOCIATE
               END DO
               DEALLOCATE (real_k, imaginary_k, weighted_blocks)
               first_block = last_block + 1
            END DO
            ALLOCATE (received(n_ao*n_ao*n_local))
            CALL para_env%sum_scatter(sent_of_rank, received, &
                                      [(n_ao*n_ao*n_local, ik=1, para_env%num_pe)])
            DO ik = first_local, MIN(last_local, SIZE(matrix_k, 3))
               matrix_k(:, :, ik) = RESHAPE(received((ik - first_local)*n_ao*n_ao + 1: &
                                                     (ik - first_local + 1)*n_ao*n_ao), &
                                            [n_ao, n_ao])
            END DO
            NULLIFY (sent_k, sent_of_rank)
            DEALLOCATE (sent, received, round_k, round_slot)
         END DO
      END ASSOCIATE
      DEALLOCATE (first_ao_of_atom, last_ao_of_atom)
      DEALLOCATE (k_points)

      CALL timestop(handle)

   END SUBROUTINE bloch_matrices_of_images

! **************************************************************************************************
!> \brief Adds the images X(R) = (1/N_k) Σ_k e^{-ik·R} X(k) of Hermitian Bloch matrices X(k) on the
!>        full k mesh to the images on the neighbour list of the SCF (inverse of
!>        bloch_matrices_of_images for the stored blocks): the X(k) of a round go to all ranks
!>        (allgather), and every rank computes its blocks of each atom pair (i,j) as
!>        X_ij(R) += (w_R/N_k) Σ_k (cos(k·sR) Re X_ij(k) + sin(k·sR) Im X_ij(k)) (DGEMM).
!> \param ri_rs_hfx full k mesh, image blocks, their cells and weights, the AO offsets of the atoms
!> \param matrix_k X(k), indexed (μ, ν, local k)
!> \param images X(R) is added, indexed (image)
!> \param periodic_images X(R) belongs to the k mesh (exchange matrix), not to integrals (overlap)
! **************************************************************************************************
   SUBROUTINE add_images_of_bloch_matrices(ri_rs_hfx, matrix_k, images, periodic_images)
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx
      COMPLEX(KIND=dp), INTENT(IN)                       :: matrix_k(:, :, :)
      TYPE(dbcsr_p_type), DIMENSION(:), INTENT(IN)       :: images
      LOGICAL, INTENT(IN)                                :: periodic_images

      CHARACTER(LEN=*), PARAMETER :: routineN = 'add_images_of_bloch_matrices'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: sent
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         TARGET                                          :: received
      COMPLEX(KIND=dp), DIMENSION(:, :), POINTER         :: received_of_rank
      COMPLEX(KIND=dp), DIMENSION(:, :, :, :), POINTER   :: received_k
      INTEGER :: first_block, first_local, handle, ib, icol, ik, irow, last_block, last_local, &
         n_ao, n_blocks, n_local, n_local_kpoints_per_round, n_rows_cols
      INTEGER, ALLOCATABLE                               :: first_ao_of_atom(:), last_ao_of_atom(:), &
                                                            round_k(:), round_slot(:, :), &
                                                            weighted_blocks(:)
      LOGICAL                                            :: found
      REAL(KIND=dp)                                      :: weight
      REAL(KIND=dp), ALLOCATABLE                         :: blocks_dense(:, :), cos_phase(:, :), &
                                                            imaginary_k(:, :), real_k(:, :), &
                                                            sin_phase(:, :)
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block

      CALL timeset(routineN, handle)

      n_ao = SUM(ri_rs_hfx%ri_rs%sizes_AO)
      ALLOCATE (first_ao_of_atom(ri_rs_hfx%ri_rs%n_atom), last_ao_of_atom(ri_rs_hfx%ri_rs%n_atom))
      first_ao_of_atom(:) = first_ao_of_every_atom(ri_rs_hfx%ri_rs%sizes_AO)
      last_ao_of_atom(:) = first_ao_of_atom + ri_rs_hfx%ri_rs%sizes_AO - 1
      ASSOCIATE (para_env => ri_rs_hfx%ri_rs%para_env, nkp => ri_rs_hfx%kpoints%nkp, &
                 n_local_max => (ri_rs_hfx%kpoints%nkp + ri_rs_hfx%ri_rs%para_env%num_pe - 1)/ &
                 ri_rs_hfx%ri_rs%para_env%num_pe)
         n_local_kpoints_per_round = &
            MAX(1, MIN(n_local_max, &
                       INT(bloch_batch_bytes/(complex_bytes*REAL(n_ao, dp)**2*para_env%num_pe))))
         DO first_local = 1, n_local_max, n_local_kpoints_per_round
            last_local = MIN(n_local_max, first_local + n_local_kpoints_per_round - 1)
            n_local = last_local - first_local + 1
            CALL k_points_of_round(nkp, para_env%num_pe, first_local, last_local, round_k, &
                                   round_slot)
            ALLOCATE (sent(n_ao*n_ao*n_local), SOURCE=z_zero)
            ALLOCATE (received(n_ao*n_ao*n_local*para_env%num_pe))
            DO ik = first_local, MIN(last_local, SIZE(matrix_k, 3))
               sent((ik - first_local)*n_ao*n_ao + 1:(ik - first_local + 1)*n_ao*n_ao) = &
                  RESHAPE(matrix_k(:, :, ik), [n_ao*n_ao])
            END DO
            received_of_rank(1:n_ao*n_ao*n_local, 0:para_env%num_pe - 1) => received
            received_k(1:n_ao, 1:n_ao, 1:n_local, 0:para_env%num_pe - 1) => received
            CALL para_env%allgather(sent, received_of_rank)
            first_block = 1
            DO WHILE (first_block <= SIZE(ri_rs_hfx%image_blocks, 2))
               CALL blocks_of_atom_pair(ri_rs_hfx, periodic_images, first_block, last_block, &
                                        weighted_blocks)
               irow = ri_rs_hfx%image_blocks(2, first_block)
               icol = ri_rs_hfx%image_blocks(3, first_block)
               n_rows_cols = (last_ao_of_atom(irow) - first_ao_of_atom(irow) + 1)* &
                             (last_ao_of_atom(icol) - first_ao_of_atom(icol) + 1)
               n_blocks = MAX(1, INT(bloch_batch_bytes/(real_bytes*REAL(n_rows_cols, dp))))
               ALLOCATE (real_k(n_rows_cols, SIZE(round_k)), &
                         imaginary_k(n_rows_cols, SIZE(round_k)))
               DO ik = 1, SIZE(round_k)
                  ASSOCIATE (x_k => received_k(first_ao_of_atom(irow):last_ao_of_atom(irow), &
                                               first_ao_of_atom(icol):last_ao_of_atom(icol), &
                                               round_slot(1, ik), round_slot(2, ik)))
                     real_k(:, ik) = RESHAPE(REAL(x_k, dp), [n_rows_cols])
                     imaginary_k(:, ik) = RESHAPE(AIMAG(x_k), [n_rows_cols])
                  END ASSOCIATE
               END DO
               DO ib = 1, SIZE(weighted_blocks), n_blocks
                  ASSOCIATE (batch => weighted_blocks(ib:MIN(SIZE(weighted_blocks), &
                                                             ib + n_blocks - 1)))
                     ALLOCATE (blocks_dense(n_rows_cols, SIZE(batch)))
                     CALL phases_of_blocks_and_k_points(ri_rs_hfx%block_cells(:, batch), &
                                                        ri_rs_hfx%kpoints%xkp(:, round_k), &
                                                        cos_phase, sin_phase)
                     CALL dgemm('N', 'T', n_rows_cols, SIZE(batch), SIZE(round_k), &
                                1.0_dp/REAL(nkp, dp), real_k, n_rows_cols, cos_phase, SIZE(batch), &
                                0.0_dp, blocks_dense, n_rows_cols)
                     CALL dgemm('N', 'T', n_rows_cols, SIZE(batch), SIZE(round_k), &
                                1.0_dp/REAL(nkp, dp), imaginary_k, n_rows_cols, sin_phase, &
                                SIZE(batch), 1.0_dp, blocks_dense, n_rows_cols)
                     DO ik = 1, SIZE(batch)
                        weight = 1.0_dp
                        IF (periodic_images) weight = ri_rs_hfx%supercell_weights(batch(ik))
                        CALL dbcsr_get_block_p( &
                           matrix=images(ri_rs_hfx%image_blocks(1, batch(ik)))%matrix, &
                           row=irow, col=icol, block=block, found=found)
                        IF (.NOT. found) THEN
                           ! the overlap term has no block beyond the AO overlap
                           CPASSERT(.NOT. periodic_images)
                           CYCLE
                        END IF
                        block(:, :) = block + weight*RESHAPE(blocks_dense(:, ik), SHAPE(block))
                     END DO
                     DEALLOCATE (blocks_dense, cos_phase, sin_phase)
                  END ASSOCIATE
               END DO
               DEALLOCATE (real_k, imaginary_k, weighted_blocks)
               first_block = last_block + 1
            END DO
            NULLIFY (received_k, received_of_rank)
            DEALLOCATE (sent, received, round_k, round_slot)
         END DO
      END ASSOCIATE
      DEALLOCATE (first_ao_of_atom, last_ao_of_atom)

      CALL timestop(handle)

   END SUBROUTINE add_images_of_bloch_matrices

! **************************************************************************************************
!> \brief The k points of a round of the Bloch sums: the local k points first_local..last_local of
!>        all ranks, k point i on rank MODULO(i - 1, num_pe) as its local k point (i - 1)/num_pe + 1
!> \param n_k number of k points
!> \param num_pe number of ranks
!> \param first_local first local k point of the round
!> \param last_local last local k point of the round
!> \param round_k k points of the round
!> \param round_slot (local k point - first_local + 1, rank) of every k point of the round
! **************************************************************************************************
   SUBROUTINE k_points_of_round(n_k, num_pe, first_local, last_local, round_k, round_slot)
      INTEGER, INTENT(IN)                                :: n_k, num_pe, first_local, last_local
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: round_k(:), round_slot(:, :)

      INTEGER                                            :: ik, n_round_k

      n_round_k = MIN(n_k, last_local*num_pe) - (first_local - 1)*num_pe
      ALLOCATE (round_k(n_round_k), round_slot(2, n_round_k))
      DO ik = 1, n_round_k
         round_k(ik) = (first_local - 1)*num_pe + ik
         round_slot(:, ik) = [(round_k(ik) - 1)/num_pe - first_local + 2, &
                              MODULO(round_k(ik) - 1, num_pe)]
      END DO

   END SUBROUTINE k_points_of_round

! **************************************************************************************************
!> \brief The image blocks of the atom pair of image_blocks(:, first_block) (blocks sorted by atom
!>        pair) that enter with a nonzero weight
!> \param ri_rs_hfx image blocks and their weights
!> \param periodic_images the weights in the Born-von Karman supercell apply
!> \param first_block first block of the atom pair
!> \param last_block last block of the atom pair
!> \param weighted_blocks the blocks of the pair with a nonzero weight
! **************************************************************************************************
   SUBROUTINE blocks_of_atom_pair(ri_rs_hfx, periodic_images, first_block, last_block, &
                                  weighted_blocks)
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx
      LOGICAL, INTENT(IN)                                :: periodic_images
      INTEGER, INTENT(IN)                                :: first_block
      INTEGER, INTENT(OUT)                               :: last_block
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: weighted_blocks(:)

      INTEGER                                            :: ib

      last_block = first_block
      DO WHILE (last_block < SIZE(ri_rs_hfx%image_blocks, 2))
         IF (ANY(ri_rs_hfx%image_blocks(2:3, last_block + 1) /= &
                 ri_rs_hfx%image_blocks(2:3, first_block))) EXIT
         last_block = last_block + 1
      END DO
      IF (periodic_images) THEN
         ALLOCATE (weighted_blocks, &
                   SOURCE=PACK([(ib, ib=first_block, last_block)], &
                               ri_rs_hfx%supercell_weights(first_block:last_block) /= 0.0_dp))
      ELSE
         ALLOCATE (weighted_blocks, SOURCE=[(ib, ib=first_block, last_block)])
      END IF

   END SUBROUTINE blocks_of_atom_pair

! **************************************************************************************************
!> \brief cos(2π k·R') and sin(2π k·R') of the cells R' of image blocks and k points
!> \param cells cells R' in units of the cell vectors, indexed (1:3, block)
!> \param k_points k points in units of the reciprocal cell vectors, indexed (1:3, k)
!> \param cos_phase cos(2π k·R'), indexed (block, k)
!> \param sin_phase sin(2π k·R'), indexed (block, k)
! **************************************************************************************************
   SUBROUTINE phases_of_blocks_and_k_points(cells, k_points, cos_phase, sin_phase)
      REAL(KIND=dp), INTENT(IN)                          :: cells(:, :), k_points(:, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: cos_phase(:, :), sin_phase(:, :)

      REAL(KIND=dp), ALLOCATABLE                         :: angle(:, :)

      ALLOCATE (angle, SOURCE=twopi*MATMUL(TRANSPOSE(cells), k_points))
      ALLOCATE (cos_phase, SOURCE=COS(angle))
      ALLOCATE (sin_phase, SOURCE=SIN(angle))
      DEALLOCATE (angle)

   END SUBROUTINE phases_of_blocks_and_k_points

! **************************************************************************************************
!> \brief AO basis of the exchange, its overlap images S(R) and the neighbour list of S(R): the
!>        orbital basis, or with ADMM the AUX_FIT basis of the auxiliary density matrix, whose
!>        neighbour list includes the range of the interaction potential
!> \param qs_env SCF environment
!> \param ao_basis_type "ORB" or "AUX_FIT"
!> \param matrix_s overlap images S(R), indexed (1, image)
!> \param sab_ao neighbour list of S(R)
! **************************************************************************************************
   SUBROUTINE ao_basis_overlap_and_neighbor_list(qs_env, ao_basis_type, matrix_s, sab_ao)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      CHARACTER(LEN=7), INTENT(OUT)                      :: ao_basis_type
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_ao

      TYPE(dft_control_type), POINTER                    :: dft_control

      CALL get_qs_env(qs_env, dft_control=dft_control)
      IF (dft_control%do_admm) THEN
         ao_basis_type = "AUX_FIT"
         CALL get_admm_env(qs_env%admm_env, matrix_s_aux_fit_kp=matrix_s, sab_aux_fit=sab_ao)
      ELSE
         ao_basis_type = "ORB"
         CALL get_qs_env(qs_env, matrix_s_kp=matrix_s, sab_orb=sab_ao)
      END IF

   END SUBROUTINE ao_basis_overlap_and_neighbor_list

! **************************************************************************************************
!> \brief The image blocks X(R) of this rank and their weights in the Born-von Karman supercell. The
!>        block (irow, icol), irow <= icol, of the image of the cell R enters X(k) at (irow, icol)
!>        with e^{s ik·R}, s = +1 for the atom pair (irow, icol, R) of the neighbour list, -1 for
!>        the pair (icol, irow, R) stored transposed. Images from the k mesh (density matrix,
!>        exchange matrix) are periodic over the Born-von Karman supercell: of the images of one
!>        atom pair that fall onto the same cell R mod N of the supercell, only those at the
!>        shortest distance |r_icol + R - r_irow| enter, each with the weight 1/(number of them).
!>        All images of an atom pair are blocks of the same rank, so every rank finds the weights
!>        of its own blocks.
!> \param kpoints_scf cell index of the SCF images
!> \param sab_ao neighbour list of the AO pairs of the images
!> \param ri_rs_hfx full k mesh and ranks; image_blocks and supercell_weights on exit
!> \param images X(R) with the block structure of the SCF images, indexed (image)
! **************************************************************************************************
   SUBROUTINE image_blocks_and_supercell_weights(kpoints_scf, sab_ao, ri_rs_hfx, images)
      TYPE(kpoint_type), POINTER                         :: kpoints_scf
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_ao
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx
      TYPE(dbcsr_p_type), DIMENSION(:), INTENT(IN)       :: images

      REAL(KIND=dp), PARAMETER                           :: eps_distance = 1.0E-6_dp

      INTEGER                                            :: first, i, iatom, ib, ic, jatom, last, &
                                                            n_atom, n_blocks, &
                                                            n_cells_without_image, &
                                                            n_pairs_with_blocks, n_supercell_cells
      INTEGER(KIND=int_8)                                :: n_atom_8
      INTEGER(KIND=int_8), ALLOCATABLE                   :: sort_key(:)
      INTEGER, ALLOCATABLE                               :: blocks(:, :), image_count(:), order(:), &
                                                            supercell_cell(:)
      INTEGER, DIMENSION(3)                              :: cell, n_mesh
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index
      LOGICAL                                            :: found
      REAL(KIND=dp), ALLOCATABLE                         :: pair_distance(:), shortest_distance(:)
      REAL(KIND=dp), DIMENSION(3)                        :: r_pair
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block
      TYPE(neighbor_list_iterator_p_type), &
         DIMENSION(:), POINTER                           :: nl_iterator

      CALL get_kpoint_info(kpoints_scf, cell_to_index=cell_to_index)
      n_atom = ri_rs_hfx%ri_rs%n_atom
      n_atom_8 = INT(n_atom, int_8)
      n_mesh(:) = ri_rs_hfx%kpoints%nkp_grid
      n_supercell_cells = PRODUCT(n_mesh)

      ! the image blocks of this rank: (image, irow, icol, s) and |r_icol + R - r_irow|
      n_blocks = 0
      CALL neighbor_list_iterator_create(nl_iterator, sab_ao)
      DO WHILE (neighbor_list_iterate(nl_iterator) == 0)
         n_blocks = n_blocks + 1
      END DO
      CALL neighbor_list_iterator_release(nl_iterator)
      ALLOCATE (blocks(4, n_blocks), pair_distance(n_blocks))
      n_blocks = 0
      CALL neighbor_list_iterator_create(nl_iterator, sab_ao)
      DO WHILE (neighbor_list_iterate(nl_iterator) == 0)
         CALL get_iterator_info(nl_iterator, iatom=iatom, jatom=jatom, cell=cell, r=r_pair)
         ic = cell_to_index(cell(1), cell(2), cell(3))
         CPASSERT(ic >= 1 .AND. ic <= SIZE(images))
         CALL dbcsr_get_block_p(matrix=images(ic)%matrix, row=MIN(iatom, jatom), &
                                col=MAX(iatom, jatom), &
                                block=block, found=found)
         IF (.NOT. found) CYCLE
         n_blocks = n_blocks + 1
         blocks(:, n_blocks) = [ic, MIN(iatom, jatom), MAX(iatom, jatom), &
                                MERGE(1, -1, iatom <= jatom)]
         pair_distance(n_blocks) = NORM2(r_pair)
      END DO
      CALL neighbor_list_iterator_release(nl_iterator)

      ! order of the sums: image, then column, then row
      ALLOCATE (sort_key(n_blocks), order(n_blocks))
      DO ib = 1, n_blocks
         sort_key(ib) = blocks(2, ib) + n_atom_8*(blocks(3, ib) - 1 + n_atom_8*(blocks(1, ib) - 1))
      END DO
      CALL sort(sort_key, n_blocks, order)
      ! the neighbour list holds every block once
      IF (n_blocks > 1) THEN
         CPASSERT(ALL(sort_key(2:n_blocks) /= sort_key(1:n_blocks - 1)))
      END IF
      blocks(:, :) = blocks(:, order)
      pair_distance(:) = pair_distance(order)

      ! weights, atom pair by atom pair
      ALLOCATE (ri_rs_hfx%supercell_weights(n_blocks), SOURCE=0.0_dp)
      ALLOCATE (supercell_cell(n_blocks), shortest_distance(n_supercell_cells), &
                image_count(n_supercell_cells))
      DO ib = 1, n_blocks
         sort_key(ib) = blocks(2, ib) + n_atom_8*(blocks(3, ib) - 1)
         cell(:) = MODULO(blocks(4, ib)*kpoints_scf%index_to_cell(:, blocks(1, ib)), n_mesh)
         supercell_cell(ib) = 1 + cell(1) + n_mesh(1)*(cell(2) + n_mesh(2)*cell(3))
      END DO
      CALL sort(sort_key, n_blocks, order)
      n_cells_without_image = 0
      n_pairs_with_blocks = 0
      first = 1
      DO WHILE (first <= n_blocks)
         last = first
         DO WHILE (last < n_blocks)
            IF (sort_key(last + 1) /= sort_key(first)) EXIT
            last = last + 1
         END DO
         shortest_distance(:) = HUGE(1.0_dp)
         DO i = first, last
            ib = order(i)
            shortest_distance(supercell_cell(ib)) = MIN(shortest_distance(supercell_cell(ib)), &
                                                        pair_distance(ib))
         END DO
         ! images of one supercell cell within eps_distance [bohr] of the shortest are
         ! equally distant
         image_count(:) = 0
         DO i = first, last
            ib = order(i)
            IF (pair_distance(ib) < shortest_distance(supercell_cell(ib)) + eps_distance) THEN
               image_count(supercell_cell(ib)) = image_count(supercell_cell(ib)) + 1
            END IF
         END DO
         DO i = first, last
            ib = order(i)
            IF (pair_distance(ib) < shortest_distance(supercell_cell(ib)) + eps_distance) THEN
               ri_rs_hfx%supercell_weights(ib) = 1.0_dp/REAL(image_count(supercell_cell(ib)), dp)
            END IF
         END DO
         n_cells_without_image = n_cells_without_image + COUNT(image_count == 0)
         n_pairs_with_blocks = n_pairs_with_blocks + 1
         first = last + 1
      END DO
      CALL ri_rs_hfx%ri_rs%para_env%sum(n_cells_without_image)
      CALL ri_rs_hfx%ri_rs%para_env%sum(n_pairs_with_blocks)
      n_cells_without_image = n_cells_without_image + &
                              n_supercell_cells*(n_atom*(n_atom + 1)/2 - n_pairs_with_blocks)
      IF (n_cells_without_image > 0) THEN
         CALL cp_warn(__LOCATION__, "RI-RS Hartree-Fock exchange: "// &
                      TRIM(ADJUSTL(cp_to_string(n_cells_without_image)))//" combinations of an "// &
                      "atom pair and a cell of the Born-von Karman supercell have no image in "// &
                      "the SCF neighbour list, so their density matrix and exchange matrix "// &
                      "elements are left out of the exchange energy and the Fock matrix. "// &
                      "Increase DFT%XC%HF%INTERACTION_POTENTIAL%CUTOFF_RADIUS to include them.")
      END IF

      ! sorted by atom pair, then by image, and the cells s·R of the blocks
      DO ib = 1, n_blocks
         sort_key(ib) = blocks(1, ib) + &
                        INT(SIZE(images), int_8)*(blocks(2, ib) - 1 + n_atom_8*(blocks(3, ib) - 1))
      END DO
      CALL sort(sort_key, n_blocks, order)
      blocks(:, :) = blocks(:, order)
      ri_rs_hfx%supercell_weights(:) = ri_rs_hfx%supercell_weights(order)
      ALLOCATE (ri_rs_hfx%block_cells(3, n_blocks))
      DO ib = 1, n_blocks
         ri_rs_hfx%block_cells(:, ib) = REAL(blocks(4, ib)* &
                                             kpoints_scf%index_to_cell(:, blocks(1, ib)), dp)
      END DO
      CALL MOVE_ALLOC(blocks, ri_rs_hfx%image_blocks)
      DEALLOCATE (sort_key, order, pair_distance, supercell_cell, shortest_distance, image_count)

   END SUBROUTINE image_blocks_and_supercell_weights

! **************************************************************************************************
!> \brief First AO of every atom in the AO order of RI-RS
!> \param sizes_AO number of AOs of every atom
!> \return first AO of every atom
! **************************************************************************************************
   PURE FUNCTION first_ao_of_every_atom(sizes_AO) RESULT(first)
      INTEGER, DIMENSION(:), INTENT(IN)                  :: sizes_AO
      INTEGER, DIMENSION(SIZE(sizes_AO))                 :: first

      INTEGER                                            :: iatom

      first(1) = 1
      DO iatom = 2, SIZE(sizes_AO)
         first(iatom) = first(iatom - 1) + sizes_AO(iatom - 1)
      END DO

   END FUNCTION first_ao_of_every_atom

END MODULE hfx_ri_rs_kp
