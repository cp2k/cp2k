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
!>        the HFX energy per unit cell is
!>
!>          E_x = -α s/2 Σ_σ Σ_R Σ_ll' V_ll'(R) D^σ_ll'(R)² + α s a Σ_σ (1/N_k) Σ_k Tr[P^σ S P^σ S],
!>
!>        α the fraction of HFX, s = 1/2 (RKS, D and P of both spins) or 1 (UKS, D^σ and
!>        P^σ of each spin), V_ll'(R) the RI-RS Coulomb interaction of the grid
!>        points (coulomb_interaction_of_ll). The second term is the q → 0 limit of the 1/q²
!>        singularity of the Coulomb interaction: a is its energy per unit of (s/N_k) Σ f², with the
!>        occupation numbers f (add_exchange_energy_singular_correction). For the short-range
!>        interaction erfc(ω r)/r (HSE), V_ll'(R) comes from V^SR(q), which is finite at q = 0, and
!>        a = 0. E_x is the exact-exchange energy E^EXX of RI-RS RPA with k-points
!>        (compute_exchange_energy_ri_rs) for a general density matrix instead of occupied orbitals,
!>        derived here.
!>        The HFX matrix K(k) = N_k ∂E_x/∂P(k)ᵀ and its images K(R) are the exact derivative
!>        of E_x with respect to the images P(R) of the SCF, so that E_x = 1/2 Σ_R Tr[K(R) P(R)].
!>        The response forces of a linear-response kernel evaluate the forces twice, for P + D and
!>        P - D (add_hfx_response_forces_stress); a bilinear version would cost one evaluation.
!>        The three top routines are lists of numbered steps, each step with its formula and one
!>        routine: setup_hfx_ri_rs_kp (once per geometry), hfx_ri_rs_kp_update_ks (every SCF step)
!>        and hfx_ri_rs_kp_forces_stress (also builds the final HFX matrix after SCF).
! **************************************************************************************************
MODULE hfx_ri_rs_kp
   USE admm_methods,                    ONLY: admm_ks_matrices_at_band_kpoints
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
   USE cp_cfm_diag,                     ONLY: cp_cfm_heevd_array,&
                                              cp_cfm_local_diag_layout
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
                                              cp_to_string
   USE hfx_ri_rs_kp_types,              ONLY: band_batch_bytes,&
                                              bloch_batch_bytes,&
                                              eps_density_matrix_eigenvalue,&
                                              hfx_ri_rs_kp_release,&
                                              hfx_ri_rs_kp_type
   USE hfx_types,                       ONLY: hfx_type
   USE input_constants,                 ONLY: do_potential_coulomb,&
                                              do_potential_mix_cl,&
                                              do_potential_short
   USE input_section_types,             ONLY: section_vals_get,&
                                              section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: default_path_length,&
                                              dp,&
                                              int_8
   USE kpoint_types,                    ONLY: get_kpoint_info,&
                                              kpoint_type
   USE mathconstants,                   ONLY: pi,&
                                              twopi,&
                                              z_one,&
                                              z_zero
   USE mathlib,                         ONLY: gemm_square
   USE message_passing,                 ONLY: mp_mem_avail_per_rank_GB,&
                                              mp_para_env_release,&
                                              mp_para_env_type,&
                                              mp_request_type,&
                                              mp_waitall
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
        X_ll_fft_batch_bytes, X_ll_fft_create, X_ll_fft_execute, X_ll_fft_release, X_ll_fft_type, &
        X_ll_k_to_cells, add_exchange_energy_singular_correction, add_hermitian_columns_to_real, &
        add_ll_matrices_times_vectors, ao_bloch_sums_on_grid, budget_after_reserve, &
        columns_per_mpi_batch, complex_bytes, compute_G_ll_k_from_MOs, &
        compute_K_q_from_metric_and_coulomb, discard_auto_ri_basis_of_first_geometry, &
        exchange_energy_and_derivative_from_Phi_PQ, exchange_operator_times_orbitals, &
        exchange_singular_correction_virial, forces_stress_from_ao_values, &
        forces_stress_from_fit_coefficients, forces_stress_from_metric_and_coulomb, &
        full_k_mesh_of_scf, grid_and_auto_ri_from_first_geometry, hermitian_columns_from_real, &
        image_weights_of_ll, library_bytes, ll_fft_and_coulomb_matrices, ll_images_at_k_points, &
        mesh_points_in_exchange_order, metric_and_coulomb_adjoints, min_screening_exponent, &
        read_ri_rs_input, real_bytes, ri_2c_integrals_of_all_cells, ri_matrix_of_q_type, &
        ri_rs_first_geometry_type, ri_rs_kp_create, ri_rs_set_basis_and_parallel_environment, &
        set_ri_rs_kp_defaults, store_grid_and_auto_ri_of_first_geometry
   USE scf_control_types,               ONLY: scf_control_type
   USE util,                            ONLY: sort
   USE virial_types,                    ONLY: virial_type

!$ USE omp_lib, ONLY: omp_get_max_threads, omp_get_thread_num
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'hfx_ri_rs_kp'

   PUBLIC :: add_hfx_response_forces_stress, add_hfx_response_matrix, &
             hfx_matrices_at_band_kpoints, hfx_ri_rs_kp_update_ks

CONTAINS

! **************************************************************************************************
!> \brief Adds the RI-RS HFX matrix K_μν(R) of the density matrix P_μν(R) to the Kohn-Sham matrix
!>        and the HFX energy E_x to ehfx. Every step of the routine carries its formula; the
!>        indices are defined in the module header.
!> \param qs_env cell, atoms, basis sets, k points and the overlap matrix S_μν(R)
!> \param ri_rs_hfx RI-RS HFX data of the current geometry
!> \param ri_rs_section DFT%XC%HF%RI_RS input section
!> \param first_geometry RI-RS grid and AUTO_RI basis of the first geometry of the run
!> \param ks_matrix Kohn-Sham matrix, indexed (spin, image); K_μν(R) is added
!> \param rho_ao density matrix P_μν(R), indexed (spin, image)
!> \param ehfx HFX energy, E_x is added
!> \param geometry_did_change the atoms or the cell have moved since the last call
!> \param hf_fraction fraction α of the HFX
!> \param potential_parameter interaction: COULOMB 1/r or SHORTRANGE erfc(ω r)/r
!> \param calculate_forces keep the AUTO_RI basis and build the final matrix with the derivatives
!> \param use_virial add the analytic stress in the force build
! **************************************************************************************************
   SUBROUTINE hfx_ri_rs_kp_update_ks(qs_env, ri_rs_hfx, ri_rs_section, first_geometry, ks_matrix, &
                                     rho_ao, ehfx, geometry_did_change, hf_fraction, &
                                     potential_parameter, calculate_forces, use_virial)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx
      TYPE(section_vals_type), POINTER                   :: ri_rs_section
      TYPE(ri_rs_first_geometry_type), INTENT(INOUT)     :: first_geometry
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: ks_matrix, rho_ao
      REAL(KIND=dp), INTENT(INOUT)                       :: ehfx
      LOGICAL, INTENT(IN)                                :: geometry_did_change
      REAL(KIND=dp), INTENT(IN)                          :: hf_fraction
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential_parameter
      LOGICAL, INTENT(IN)                                :: calculate_forces, use_virial

      CHARACTER(LEN=*), PARAMETER :: routineN = 'hfx_ri_rs_kp_update_ks'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: K_k(:, :, :, :), P_k(:, :, :, :)
      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      ! 1. Once per geometry: RI-RS grid points r_l, AUTO_RI basis φ_P, AOs and overlap at the
      !    k points and the Coulomb interaction of the grid points,
      !
      !      ϕ_μ(k,r_l) = Σ_R e^{ik·R} ϕ_μ(r_l - R)
      !      S_μν(k)    = Σ_R e^{ik·R} S_μν(R)
      !      V_ll'(R)   = (1/N_q) Σ_q e^{-iq·R} Σ_PQ Z_lP(q) V_PQ(q) Z_l'Q(q)*
      !
      IF (geometry_did_change .OR. .NOT. ASSOCIATED(ri_rs_hfx)) THEN
         CALL setup_hfx_ri_rs_kp(qs_env, ri_rs_hfx, ri_rs_section, first_geometry, rho_ao, &
                                 potential_parameter)
      END IF

      ! 2. AUTO_RI%REBUILD_INTERVAL N > 0: after every N SCF steps, step 1 is repeated
      !    with the AUTO_RI basis φ_P fitted to the current density matrix P_μν(R)
      CALL rebuild_auto_ri_basis_at_interval(qs_env, ri_rs_hfx, ri_rs_section, &
                                             first_geometry, rho_ao, potential_parameter, &
                                             calculate_forces)

      ! The force build already forms Yϕ. Use it for K as well, with the same density and FFTs.
      IF (calculate_forces) THEN
         CALL timestop(handle)
         CALL hfx_ri_rs_kp_forces_stress(qs_env, ri_rs_hfx, rho_ao, hf_fraction, use_virial, ks_matrix, ehfx)
         RETURN
      END IF

      ! 3. Density matrix at the k points,
      !
      !      P_μν(k) = Σ_R e^{ik·R} P_μν(R)
      !
      CALL density_matrix_at_k_points(ri_rs_hfx, rho_ao, P_k)

      ! 4. HFX matrix at the k points: the density matrix on the pairs (r_l, r_l') of grid
      !    points, multiplied in every cell R with the Coulomb interaction of the grid points,
      !
      !      D_ll'(k) = Σ_μν ϕ_μ(k,r_l) P_μν(k) ϕ_ν*(k,r_l')
      !      D_ll'(R) = (1/N_k) Σ_k e^{-ik·R} D_ll'(k)
      !      K_μν(k)  = -α s Σ_ll' ϕ_μ*(k,r_l) [Σ_R e^{ik·R} V_ll'(R) D_ll'(R)] ϕ_ν(k,r_l')
      !                 + 2 α s a Σ_λκ S_μλ(k) P_λκ(k) S_κν(k)
      !
      CALL hfx_matrix_at_k_points(ri_rs_hfx, P_k, hf_fraction, K_k)

      ! 5. Add the exchange energy and the image matrices, as in the final force build.
      CALL add_hfx_to_ks(ri_rs_hfx, P_k, K_k, rho_ao, ks_matrix, ehfx)

      CALL timestop(handle)

   END SUBROUTINE hfx_ri_rs_kp_update_ks

! **************************************************************************************************
!> \brief AUTO_RI%REBUILD_INTERVAL N > 0: after every N SCF steps (builds of the
!>        Kohn-Sham matrix) the AUTO_RI basis φ_P is fitted to the current density matrix P_μν(R)
!>        on the RI-RS grid of the start, and the RI-RS HFX data are set up again with it
!>        (setup_hfx_ri_rs_kp). This happens only in the SCF of the first geometry of a run
!>        without RESTART_FILE_NAME (later geometries keep the basis of the first one), and only
!>        while the SCF error is above REBUILD_EPS_SCF_FACTOR times EPS_SCF: a new
!>        basis changes E_x by a small step, so the SCF converges only once the basis is fixed.
!> \param qs_env SCF error and EPS_SCF
!> \param ri_rs_hfx RI-RS HFX data of the current geometry, set up again in a rebuild
!> \param ri_rs_section DFT%XC%HF%RI_RS input section
!> \param first_geometry RI-RS grid and AUTO_RI basis of the first geometry; a rebuild replaces
!>        its AUTO_RI basis
!> \param rho_ao density matrix P_μν(R), indexed (spin, image)
!> \param potential_parameter interaction: COULOMB 1/r or SHORTRANGE erfc(ω r)/r
!> \param calculate_forces the build of the forces after the SCF, which keeps the AUTO_RI basis
! **************************************************************************************************
   SUBROUTINE rebuild_auto_ri_basis_at_interval(qs_env, ri_rs_hfx, ri_rs_section, &
                                                first_geometry, rho_ao, &
                                                potential_parameter, calculate_forces)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx
      TYPE(section_vals_type), POINTER                   :: ri_rs_section
      TYPE(ri_rs_first_geometry_type), INTENT(INOUT)     :: first_geometry
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rho_ao
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential_parameter
      LOGICAL, INTENT(IN)                                :: calculate_forces

      INTEGER                                            :: n_ks_builds, rebuild_interval, unit_nr
      TYPE(qs_scf_env_type), POINTER                     :: scf_env
      TYPE(scf_control_type), POINTER                    :: scf_control

      n_ks_builds = ri_rs_hfx%n_ks_builds
      ri_rs_hfx%n_ks_builds = n_ks_builds + 1
      rebuild_interval = ri_rs_hfx%auto_ri_rebuild_interval
      IF (rebuild_interval == 0 .OR. n_ks_builds == 0 .OR. calculate_forces) RETURN
      IF (ri_rs_hfx%ri_rs%use_auto_ri_of_first_geometry) RETURN
      IF (MODULO(n_ks_builds, rebuild_interval) /= 0) RETURN
      CALL get_qs_env(qs_env, scf_env=scf_env, scf_control=scf_control)
      IF (scf_env%iter_delta <= &
          ri_rs_hfx%auto_ri_rebuild_eps_scf_factor*scf_control%eps_scf) RETURN

      unit_nr = ri_rs_hfx%ri_rs%unit_nr
      IF (unit_nr > 0) WRITE (unit_nr, '(T2,A,T71,I10)') &
         "AUTO_RI| RI basis built again after Kohn-Sham builds", n_ks_builds
      CALL discard_auto_ri_basis_of_first_geometry(first_geometry)
      CALL setup_hfx_ri_rs_kp(qs_env, ri_rs_hfx, ri_rs_section, first_geometry, rho_ao, &
                              potential_parameter)
      ri_rs_hfx%n_ks_builds = n_ks_builds + 1

   END SUBROUTINE rebuild_auto_ri_basis_at_interval

! **************************************************************************************************
!> \brief Density matrix at the owned k points of the full k mesh, for every spin,
!>
!>          P_μν(k) = Σ_R e^{ik·R} P_μν(R)
!>
!> \param ri_rs_hfx full k mesh and image blocks of the SCF
!> \param rho_ao density matrix P_μν(R), indexed (spin, image)
!> \param P_k P_μν(k), allocated here, indexed (μ, ν, local k, spin)
! **************************************************************************************************
   SUBROUTINE density_matrix_at_k_points(ri_rs_hfx, rho_ao, P_k)
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx
      TYPE(dbcsr_p_type), DIMENSION(:, :), INTENT(IN)    :: rho_ao
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: P_k(:, :, :, :)

      INTEGER                                            :: ispin, n_ao, nkp_local

      n_ao = ri_rs_hfx%n_ao
      nkp_local = ri_rs_hfx%k_counts(ri_rs_hfx%ri_rs%para_env%mepos)
      ALLOCATE (P_k(n_ao, n_ao, nkp_local, ri_rs_hfx%nspins))
      DO ispin = 1, ri_rs_hfx%nspins
         CALL transform_bloch_images(ri_rs_hfx, rho_ao(ispin, :), .TRUE., to_k=P_k(:, :, :, ispin))
      END DO

   END SUBROUTINE density_matrix_at_k_points

! **************************************************************************************************
!> \brief HFX matrix K_μν(k) = N_k ∂E_x/∂P_νμ(k) of the owned k points for the density matrix
!>        P_μν(k) of every spin
!> \param ri_rs_hfx RI-RS HFX data of the current geometry
!> \param P_k P_μν(k) of the owned k points, indexed (μ, ν, local k, spin)
!> \param hf_fraction fraction α of the HFX
!> \param K_k K_μν(k) of the owned k points, allocated here, indexed (μ, ν, local k, spin)
! **************************************************************************************************
   SUBROUTINE hfx_matrix_at_k_points(ri_rs_hfx, P_k, hf_fraction, K_k)
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx
      COMPLEX(KIND=dp), INTENT(IN)                       :: P_k(:, :, :, :)
      REAL(KIND=dp), INTENT(IN)                          :: hf_fraction
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: K_k(:, :, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'hfx_matrix_at_k_points'

      INTEGER                                            :: handle, ispin

      CALL timeset(routineN, handle)
      ALLOCATE (K_k, MOLD=P_k)
      DO ispin = 1, ri_rs_hfx%nspins
         CALL exchange_on_grid(ri_rs_hfx, P_k(:, :, :, ispin), K_k(:, :, :, ispin))
         CALL complete_hfx_matrix(ri_rs_hfx, P_k(:, :, :, ispin), hf_fraction, K_k(:, :, :, ispin))
      END DO
      CALL timestop(handle)

   END SUBROUTINE hfx_matrix_at_k_points

! **************************************************************************************************
!> \brief Complete K = α s (H + H†) and add the singular term for one spin. The SCF
!>        accumulates H = ϕ† U† ϕ for Y = U + U†. The forces already have the full Yϕ,
!>        so use H = ϕ† (Yϕ) / 2 in that case.
!> \param ri_rs_hfx AO values, overlap and singular correction
!> \param P_k density matrix at local k points
!> \param hf_fraction fraction α of the HFX
!> \param K_k H on input unless exchange_times_ao is present, K on output
!> \param exchange_times_ao Yϕ accumulated over all grid batches
! **************************************************************************************************
   SUBROUTINE complete_hfx_matrix(ri_rs_hfx, P_k, hf_fraction, K_k, exchange_times_ao)
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx
      COMPLEX(KIND=dp), INTENT(IN)                       :: P_k(:, :, :)
      REAL(KIND=dp), INTENT(IN)                          :: hf_fraction
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(INOUT)        :: K_k(:, :, :)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(IN), OPTIONAL :: exchange_times_ao(:, :, :)

      COMPLEX(KIND=dp), ALLOCATABLE                      :: work(:, :)
      INTEGER                                            :: ik, n, n_grid
      REAL(KIND=dp)                                      :: alpha_s, singular

      n = ri_rs_hfx%n_ao
      n_grid = ri_rs_hfx%ri_rs%n_grid_points
      alpha_s = hf_fraction*ri_rs_hfx%spin_factor
      singular = 2.0_dp*alpha_s*ri_rs_hfx%singular_energy_per_occupation
      !$OMP PARALLEL DEFAULT(NONE) IF(SIZE(K_k, 3) > 1) &
      !$OMP SHARED(ri_rs_hfx, K_k, P_k, exchange_times_ao, n, n_grid, alpha_s, singular) PRIVATE(work)
      IF (singular /= 0.0_dp) ALLOCATE (work(n, n))
      !$OMP DO SCHEDULE(STATIC)
      DO ik = 1, SIZE(K_k, 3)
         IF (PRESENT(exchange_times_ao)) THEN
            CALL zgemm('C', 'N', n, n, n_grid, 0.5_dp*z_one, ri_rs_hfx%ao_on_grid(:, :, ik), n_grid, &
                       exchange_times_ao(:, :, ik), n_grid, z_zero, K_k(:, :, ik), n)
         END IF
         K_k(:, :, ik) = alpha_s*(K_k(:, :, ik) + CONJG(TRANSPOSE(K_k(:, :, ik))))
         IF (singular /= 0.0_dp) THEN
            CALL zgemm('N', 'N', n, n, n, z_one, P_k(:, :, ik), n, ri_rs_hfx%overlap_k(:, :, ik), n, &
                       z_zero, work, n)
            CALL zgemm('N', 'N', n, n, n, singular*z_one, ri_rs_hfx%overlap_k(:, :, ik), n, work, n, &
                       z_one, K_k(:, :, ik), n)
         END IF
      END DO
      !$OMP END DO
      IF (ALLOCATED(work)) DEALLOCATE (work)
      !$OMP END PARALLEL

   END SUBROUTINE complete_hfx_matrix

! **************************************************************************************************
!> \brief Add the exchange energy and matrix from either the SCF or the final force build.
!>
!>          E_x = 1/(2 N_k) Σ_k Σ_μν K_μν(k) P_νμ(k)
!>          K_μν(R) = (1/N_k) Σ_k e^{-ik·R} K_μν(k)
!>
!>        Keep K_μν(R) and P_μν(R) for the band structure (hfx_matrices_at_band_kpoints).
!> \param ri_rs_hfx full k mesh and image blocks of the SCF
!> \param P_k density matrix at the owned k points, indexed (μ, ν, local k, spin)
!> \param K_k exchange matrix in the same layout as P_k
!> \param rho_ao density matrix P_μν(R), indexed (spin, image)
!> \param ks_matrix Kohn-Sham matrix, indexed (spin, image); K_μν(R) is added
!> \param ehfx HFX energy; E_x, summed over all ranks, is added
! **************************************************************************************************
   SUBROUTINE add_hfx_to_ks(ri_rs_hfx, P_k, K_k, rho_ao, ks_matrix, ehfx)
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx
      COMPLEX(KIND=dp), INTENT(IN)                       :: P_k(:, :, :, :), K_k(:, :, :, :)
      TYPE(dbcsr_p_type), DIMENSION(:, :), INTENT(IN)    :: rho_ao, ks_matrix
      REAL(KIND=dp), INTENT(INOUT)                       :: ehfx

      INTEGER                                            :: i_img, ikp_local, ispin, nimages
      REAL(KIND=dp)                                      :: e_x

      e_x = 0.0_dp
      DO ispin = 1, ri_rs_hfx%nspins
         DO ikp_local = 1, SIZE(K_k, 3)
            e_x = e_x + 0.5_dp/REAL(ri_rs_hfx%kpoints%nkp, dp)* &
                  REAL(SUM(TRANSPOSE(K_k(:, :, ikp_local, ispin))*P_k(:, :, ikp_local, ispin)), dp)
         END DO
      END DO
      CALL ri_rs_hfx%ri_rs%para_env%sum(e_x)
      ehfx = ehfx + e_x

      nimages = ri_rs_hfx%nimages
      IF (.NOT. ASSOCIATED(ri_rs_hfx%hfx_matrix_images)) THEN
         CALL dbcsr_allocate_matrix_set(ri_rs_hfx%hfx_matrix_images, ri_rs_hfx%nspins, nimages)
         CALL dbcsr_allocate_matrix_set(ri_rs_hfx%density_matrix_images, ri_rs_hfx%nspins, &
                                        nimages)
         DO ispin = 1, ri_rs_hfx%nspins
            DO i_img = 1, nimages
               ALLOCATE (ri_rs_hfx%hfx_matrix_images(ispin, i_img)%matrix, &
                         ri_rs_hfx%density_matrix_images(ispin, i_img)%matrix)
               CALL dbcsr_copy(ri_rs_hfx%hfx_matrix_images(ispin, i_img)%matrix, &
                               ks_matrix(ispin, i_img)%matrix)
            END DO
         END DO
      END IF
      DO ispin = 1, ri_rs_hfx%nspins
         DO i_img = 1, nimages
            CALL dbcsr_copy(ri_rs_hfx%density_matrix_images(ispin, i_img)%matrix, &
                            rho_ao(ispin, i_img)%matrix)
            CALL dbcsr_set(ri_rs_hfx%hfx_matrix_images(ispin, i_img)%matrix, 0.0_dp)
         END DO
         CALL transform_bloch_images(ri_rs_hfx, ri_rs_hfx%hfx_matrix_images(ispin, :), .TRUE., &
                                     from_k=K_k(:, :, :, ispin))
         DO i_img = 1, nimages
            CALL dbcsr_add(ks_matrix(ispin, i_img)%matrix, &
                           ri_rs_hfx%hfx_matrix_images(ispin, i_img)%matrix, 1.0_dp, 1.0_dp)
         END DO
      END DO

   END SUBROUTINE add_hfx_to_ks

! **************************************************************************************************
!> \brief Adds the change K_μν(R)[D] of the RI-RS HFX matrix for the change D_μν(R) of the density
!>        matrix to the matrix V_μν(R) (the HFX matrix is linear in the density matrix), with the
!>        formulas of hfx_ri_rs_kp_update_ks; nothing without DFT%XC%HF%RI_RS
!> \param qs_env HF data, cell, atoms and k points
!> \param density_matrix_response D_μν(R), indexed (spin, image)
!> \param potential_response V_μν(R), indexed (spin, image); K_μν(R)[D] is added
! **************************************************************************************************
   SUBROUTINE add_hfx_response_matrix(qs_env, density_matrix_response, potential_response)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:, :), INTENT(IN)    :: density_matrix_response
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: potential_response

      CHARACTER(LEN=*), PARAMETER :: routineN = 'add_hfx_response_matrix'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: D_k(:, :, :, :), K_k(:, :, :, :)
      INTEGER                                            :: handle, ispin
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx
      TYPE(hfx_type), DIMENSION(:, :), POINTER           :: x_data

      CALL get_qs_env(qs_env, x_data=x_data)
      IF (.NOT. ASSOCIATED(x_data)) RETURN
      IF (.NOT. x_data(1, 1)%do_hfx_ri_rs) RETURN
      CALL timeset(routineN, handle)

      ri_rs_hfx => x_data(1, 1)%ri_rs_hfx
      CALL density_matrix_at_k_points(ri_rs_hfx, density_matrix_response, D_k)
      CALL hfx_matrix_at_k_points(ri_rs_hfx, D_k, x_data(1, 1)%general_parameter%fraction, K_k)
      DO ispin = 1, ri_rs_hfx%nspins
         CALL transform_bloch_images(ri_rs_hfx, potential_response(ispin, :), .TRUE., &
                                     from_k=K_k(:, :, :, ispin))
      END DO

      CALL timestop(handle)

   END SUBROUTINE add_hfx_response_matrix

! **************************************************************************************************
!> \brief Forces and stress of the RI-RS HFX term Tr[D K[P]] of a Z-vector Lagrangian at fixed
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
   SUBROUTINE add_hfx_response_forces_stress(qs_env, rho_ao, density_matrix_response)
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

   END SUBROUTINE add_hfx_response_forces_stress

! **************************************************************************************************
!> \brief HFX matrices of a band structure at its k points k′,
!>
!>          K(k′) = α s ϕ(k′)† Y(k′) ϕ(k′) + 2 α s a S(k′) P(k′) S(k′),
!>          Y_ll'(k′) = -Σ_R e^{ik′·R} V_ll'(R) D_ll'(R),
!>
!>        with the exact AO Bloch sums ϕ_μ(k′,r_l), D_ll'(R) of the density matrix P(R) of the last
!>        Kohn-Sham build (the one of K(R) in H(R), not the one after the last diagonalisation) and
!>        the same images R of every (r_l, r_l') as on the SCF k mesh, where K(k′) is the K(k) of
!>        the SCF. Between the mesh points K(k′) replaces the Fourier sum of the images K(R), which
!>        does not know S(k′): its error enters the band energies divided by the smallest eigenvalue
!>        of S(k′). P(k′) is the Fourier sum of the images P(R); a = 0 for erfc(ω r)/r. With ADMM,
!>        K(k′), S(k′) and P(k′) are those of the AUX_FIT basis, and admm_ks_matrices_at_band_kpoints
!>        brings K(k′) together with the rest of the auxiliary Kohn-Sham matrix into the orbital
!>        basis. Nothing without DFT%XC%HF%RI_RS.
!> \param qs_env HF data and overlap images
!> \param kpoint band-structure k points with their kp groups and matrix pools
!> \param matrix_ks Kohn-Sham images H(R) of the SCF
!> \param matrix_ks_bands H(R) - K(R), with ADMM H(R) - M(R) (admm_ks_matrices_at_band_kpoints);
!>        matrix_ks without DFT%XC%HF%RI_RS
!> \param hfx_matrix K(k′) of the band k points of this kp group, with ADMM its orbital matrix
!>        A(k′)† X^'(k′) A(k′), indexed (local k′, spin); not allocated without DFT%XC%HF%RI_RS
! **************************************************************************************************
   SUBROUTINE hfx_matrices_at_band_kpoints(qs_env, kpoint, matrix_ks, matrix_ks_bands, &
                                           hfx_matrix)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoint
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_ks, matrix_ks_bands
      TYPE(cp_cfm_type), ALLOCATABLE, INTENT(OUT)        :: hfx_matrix(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'hfx_matrices_at_band_kpoints'

      COMPLEX(KIND=dp), ALLOCATABLE :: D_k(:, :, :), exchange_times_ao(:, :, :), &
         hfx_matrix_one_k(:, :), orbitals(:, :, :), P_band(:, :, :), P_mesh(:, :, :), &
         phi_band(:, :, :), S_band(:, :, :), Y_band(:, :, :)
      INTEGER :: first_band, first_image(3), handle, i_batch, i_img, ik, ik_band, ik_local, ispin, &
         last_image(3), n_ao, n_band, n_band_kpoints_per_batch, n_ll_max, nimages, nspins, owner
      INTEGER, ALLOCATABLE                               :: band_counts(:), band_order(:)
      LOGICAL                                            :: antiperiodic(3)
      REAL(KIND=dp)                                      :: alpha_s
      REAL(KIND=dp), ALLOCATABLE                         :: D_R(:, :, :), image_weights(:, :, :), &
                                                            weights(:, :)
      TYPE(cp_cfm_type), ALLOCATABLE                     :: hfx_matrix_ao(:, :)
      TYPE(cp_fm_pool_type), POINTER                     :: ao_ao_fm_pool
      TYPE(cp_fm_struct_type), POINTER                   :: ao_struct, matrix_struct
      TYPE(cp_fm_type)                                   :: fm_template
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx
      TYPE(hfx_type), DIMENSION(:, :), POINTER           :: x_data
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(qs_matrix_pools_type), POINTER                :: mpools
      TYPE(X_ll_fft_type), POINTER                       :: plan

      matrix_ks_bands => matrix_ks
      CALL get_qs_env(qs_env, x_data=x_data)
      IF (.NOT. ASSOCIATED(x_data)) RETURN
      IF (.NOT. x_data(1, 1)%do_hfx_ri_rs) RETURN
      CALL timeset(routineN, handle)
      CALL get_qs_env(qs_env, dft_control=dft_control)

      ri_rs_hfx => x_data(1, 1)%ri_rs_hfx
      para_env => ri_rs_hfx%ri_rs%para_env
      nspins = dft_control%nspins
      nimages = dft_control%nimages
      n_ao = ri_rs_hfx%ri_rs_kp%n_ao
      alpha_s = x_data(1, 1)%general_parameter%fraction*ri_rs_hfx%spin_factor
      IF (dft_control%do_admm) THEN
         CALL get_admm_env(qs_env%admm_env, matrix_s_aux_fit_kp=matrix_s)
      ELSE
         CALL get_qs_env(qs_env, matrix_s_kp=matrix_s)
      END IF

      ! K(k′) in the AO basis of the HFX: the orbital basis of H(k′), with ADMM the AUX_FIT basis
      CALL get_kpoint_info(kpoint, mpools=mpools)
      CALL mpools_get(mpools, ao_ao_fm_pool=ao_ao_fm_pool)
      CALL fm_pool_create_fm(ao_ao_fm_pool, fm_template)
      CALL cp_fm_get_info(fm_template, matrix_struct=matrix_struct)
      IF (dft_control%do_admm) THEN
         NULLIFY (ao_struct)
         CALL cp_fm_struct_create(ao_struct, context=kpoint%blacs_env, &
                                  para_env=kpoint%para_env_kp, nrow_global=n_ao, ncol_global=n_ao)
      ELSE
         ao_struct => matrix_struct
      END IF
      ALLOCATE (hfx_matrix_ao(kpoint%kp_range(2) - kpoint%kp_range(1) + 1, nspins))
      DO ispin = 1, nspins
         DO ik_local = 1, kpoint%kp_range(2) - kpoint%kp_range(1) + 1
            CALL cp_cfm_create(hfx_matrix_ao(ik_local, ispin), ao_struct)
         END DO
      END DO
      IF (dft_control%do_admm) CALL cp_fm_struct_release(ao_struct)

      CALL image_weights_of_ll(ri_rs_hfx%ri_rs_kp, para_env, first_image, last_image, image_weights)
      ! D_ll'(R + N_i a_i) = -D_ll'(R) in the directions i where the k mesh is shifted by half a
      ! mesh step against the Γ-centred q mesh, V_ll'(R + N_i a_i) = V_ll'(R)
      antiperiodic(:) = MODULO(NINT(2.0_dp*REAL(ri_rs_hfx%kpoints%nkp_grid, dp)* &
                                    (ri_rs_hfx%kpoints%xkp(:, 1) - &
                                     ri_rs_hfx%qpoints%xkp(:, 1))), 2) == 1

      ALLOCATE (P_mesh(n_ao, n_ao, ri_rs_hfx%k_counts(para_env%mepos)), hfx_matrix_one_k(n_ao, n_ao))
      DO ispin = 1, nspins
         CALL transform_bloch_images(ri_rs_hfx, ri_rs_hfx%density_matrix_images(ispin, :), &
                                     .TRUE., to_k=P_mesh)
         CALL density_orbitals_on_grid(ri_rs_hfx, P_mesh, orbitals, weights)
         DO i_batch = 1, SIZE(ri_rs_hfx%ll)
            ! Keep -D(R) V(R) for the current grid columns through all band k points.
            plan => ri_rs_hfx%ll(i_batch)%plan
            ALLOCATE (D_k(plan%n_ll, 1, ri_rs_hfx%kpoints%nkp))
            ALLOCATE (D_R, MOLD=ri_rs_hfx%ll(i_batch)%V_R)
            CALL compute_G_ll_k_from_MOs(plan, para_env, orbitals, weights, D_k)
            CALL X_ll_k_to_cells(D_k, plan, values_R=D_R, multiply_R=ri_rs_hfx%ll(i_batch)%V_R, product_scale=-1.0_dp)
            DEALLOCATE (D_k)

            ! Bound Y(k′) on the rank with the most pairs so that all ranks make the same passes.
            n_ll_max = MAXVAL(plan%ll_counts)
            n_band_kpoints_per_batch = &
               MAX(1, MIN(kpoint%nkp, INT(band_batch_bytes/(complex_bytes*REAL(n_ll_max, dp)))))
            DO first_band = 1, kpoint%nkp, n_band_kpoints_per_batch
               n_band = MIN(n_band_kpoints_per_batch, kpoint%nkp - first_band + 1)
               ASSOCIATE (xkp_batch => kpoint%xkp(:, first_band:first_band + n_band - 1))
                  CALL mesh_points_in_exchange_order([(.TRUE., ik=1, n_band)], para_env%num_pe, 1, &
                                                     band_order, band_counts)
                  CALL ao_bloch_sums_on_grid(ri_rs_hfx%ri_rs_kp, phi_band, &
                                             xkp_batch(:, para_env%mepos + 1:n_band:para_env%num_pe))
                  ALLOCATE (Y_band(plan%n_ll, 1, n_band))
                  CALL ll_images_at_k_points(plan, D_R, ri_rs_hfx%kpoints%nkp_grid, &
                                             first_image, last_image, image_weights, &
                                             xkp_batch(:, band_order), Y_band(:, 1, :), &
                                             [(ik, ik=1, n_band)], antiperiodic=antiperiodic)
                  ALLOCATE (exchange_times_ao, MOLD=phi_band)
                  exchange_times_ao(:, :, :) = z_zero
                  CALL add_ll_matrices_times_vectors(Y_band, para_env, plan, band_counts, phi_band, exchange_times_ao)
                  IF (i_batch == 1) THEN
                     ALLOCATE (S_band(n_ao, n_ao, band_counts(para_env%mepos)), &
                               P_band(n_ao, n_ao, band_counts(para_env%mepos)))
                     CALL transform_bloch_images(ri_rs_hfx, matrix_s(1, :), .FALSE., to_k=S_band, xkp=xkp_batch)
                     CALL transform_bloch_images(ri_rs_hfx, ri_rs_hfx%density_matrix_images(ispin, :), &
                                                 .TRUE., to_k=P_band, xkp=xkp_batch)
                  END IF
                  DO ik = 1, n_band
                     owner = MODULO(ik - 1, para_env%num_pe)
                     IF (para_env%mepos == owner) THEN
                        ik_local = (ik - 1)/para_env%num_pe + 1
                        hfx_matrix_one_k(:, :) = alpha_s*MATMUL(CONJG(TRANSPOSE(phi_band(:, :, ik_local))), &
                                                                exchange_times_ao(:, :, ik_local))
                        IF (i_batch == 1) THEN
                           hfx_matrix_one_k(:, :) = hfx_matrix_one_k + &
                                                    2.0_dp*alpha_s*ri_rs_hfx%singular_energy_per_occupation* &
                                              MATMUL(S_band(:, :, ik_local), MATMUL(P_band(:, :, ik_local), S_band(:, :, ik_local)))
                        END IF
                     END IF
                     CALL para_env%bcast(hfx_matrix_one_k, owner)
                     ik_band = first_band + ik - 1
                     IF (ik_band >= kpoint%kp_range(1) .AND. ik_band <= kpoint%kp_range(2)) THEN
                        CALL cp_cfm_set_submatrix(hfx_matrix_ao(ik_band - kpoint%kp_range(1) + 1, ispin), &
                                                  hfx_matrix_one_k, beta=MERGE(z_zero, z_one, i_batch == 1))
                     END IF
                  END DO
               END ASSOCIATE
               IF (i_batch == 1) DEALLOCATE (S_band, P_band)
               DEALLOCATE (exchange_times_ao, Y_band, phi_band, band_order, band_counts)
            END DO
            DEALLOCATE (D_R)
         END DO
      END DO

      DEALLOCATE (hfx_matrix_one_k, image_weights, P_mesh, orbitals, weights)

      NULLIFY (matrix_ks_bands)
      IF (dft_control%do_admm) THEN
         ALLOCATE (hfx_matrix(kpoint%kp_range(2) - kpoint%kp_range(1) + 1, nspins))
         DO ispin = 1, nspins
            DO ik_local = 1, kpoint%kp_range(2) - kpoint%kp_range(1) + 1
               CALL cp_cfm_create(hfx_matrix(ik_local, ispin), matrix_struct)
            END DO
         END DO
         CALL admm_ks_matrices_at_band_kpoints(qs_env, kpoint, matrix_ks, hfx_matrix_ao, &
                                               matrix_ks_bands, hfx_matrix)
         DO ispin = 1, nspins
            DO ik_local = 1, kpoint%kp_range(2) - kpoint%kp_range(1) + 1
               CALL cp_cfm_release(hfx_matrix_ao(ik_local, ispin))
            END DO
         END DO
         DEALLOCATE (hfx_matrix_ao)
      ELSE
         CALL dbcsr_allocate_matrix_set(matrix_ks_bands, nspins, nimages)
         DO ispin = 1, nspins
            DO i_img = 1, nimages
               ALLOCATE (matrix_ks_bands(ispin, i_img)%matrix)
               CALL dbcsr_copy(matrix_ks_bands(ispin, i_img)%matrix, matrix_ks(ispin, i_img)%matrix)
               CALL dbcsr_add(matrix_ks_bands(ispin, i_img)%matrix, &
                              ri_rs_hfx%hfx_matrix_images(ispin, i_img)%matrix, &
                              1.0_dp, -1.0_dp)
            END DO
         END DO
         CALL MOVE_ALLOC(hfx_matrix_ao, hfx_matrix)
      END IF
      CALL fm_pool_give_back_fm(ao_ao_fm_pool, fm_template)

      CALL timestop(handle)

   END SUBROUTINE hfx_matrices_at_band_kpoints

! **************************************************************************************************
!> \brief Forces and stress of the RI-RS HFX energy at the fixed density matrix P_μν(R),
!>
!>          E_x = -α s/2 Σ_σ Σ_R Σ_ll' V_ll'(R) D_ll'(R)²
!>                + α s a Σ_σ (1/N_k) Σ_k Σ_μν [P(k) S(k) P(k)]_μν S_νμ(k),
!>
!>        with the RI-RS grid points r_l moving with their atoms. E_x depends on the atom
!>        positions R_A and the cell through the AOs on the grid ϕ_μ(k,r_l) in D_ll'(k), through
!>        the fit coefficients Z_lP(q), the RI metric M_PQ(q) and the Coulomb matrix V_PQ(q) in
!>
!>          V_ll'(q) = Σ_PQ Z_lP(q) [M⁺(q) V(q) M⁺(q)]_PQ Z_l'Q(q)*,
!>
!>        and through the overlap S_μν(k) and a in the term of the 1/q² singularity. Every step of
!>        the routine carries its formula. The change of P_μν(R) is in the energy-weighted density
!>        matrix of the SCF.
!> \param qs_env forces, virial, overlap matrix and neighbour lists
!> \param ri_rs_hfx RI-RS HFX data of the current geometry
!> \param rho_ao density matrix P_μν(R), indexed (spin, image)
!> \param hf_fraction fraction α of the HFX
!> \param use_virial the stress tensor is computed
!> \param ks_matrix Kohn-Sham matrix for the final build, absent for the response densities P ± D
!> \param ehfx exchange energy for the final build
! **************************************************************************************************
   SUBROUTINE hfx_ri_rs_kp_forces_stress(qs_env, ri_rs_hfx, rho_ao, hf_fraction, use_virial, &
                                         ks_matrix, ehfx)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rho_ao
      REAL(KIND=dp), INTENT(IN)                          :: hf_fraction
      LOGICAL, INTENT(IN)                                :: use_virial
      TYPE(dbcsr_p_type), DIMENSION(:, :), INTENT(IN), &
         OPTIONAL                                        :: ks_matrix
      REAL(KIND=dp), INTENT(INOUT), OPTIONAL             :: ehfx

      CHARACTER(LEN=*), PARAMETER :: routineN = 'hfx_ri_rs_kp_forces_stress'

      COMPLEX(KIND=dp), ALLOCATABLE :: dE_dZ(:, :, :), dE_dZ_zero(:, :), gamma_M(:, :, :), &
         gamma_V(:, :, :), K_k(:, :, :, :), P_k(:, :, :, :), xi(:, :, :, :)
      INTEGER                                            :: handle
      LOGICAL                                            :: build_ks
      REAL(KIND=dp)                                      :: virial(3, 3)
      REAL(KIND=dp), ALLOCATABLE                         :: dE_dR(:, :)
      TYPE(dft_control_type), POINTER                    :: dft_control
      REAL(KIND=dp) :: derivative_weight(ri_rs_hfx%nspins)
      TYPE(ri_matrix_of_q_type), ALLOCATABLE             :: Phi_PQ(:)

      CALL timeset(routineN, handle)

      ! the RI-RS setup of this geometry kept what the derivatives of Z_lP(q), M_PQ(q) and
      ! V_PQ(q) need
      CPASSERT(ri_rs_hfx%ri_rs_kp%keep_derivative_intermediates)
      build_ks = PRESENT(ks_matrix)
      CPASSERT(build_ks .EQV. PRESENT(ehfx))

      ! 1. Density matrix at the k points,
      !
      !      P_μν(k) = Σ_R e^{ik·R} P_μν(R)
      !
      CALL density_matrix_at_k_points(ri_rs_hfx, rho_ao, P_k)

      ! 2. The AO derivative and the final HFX matrix share Yϕ on the grid,
      !
      !      K(k) = α s ϕ(k)† [Yϕ](k) + 2 α s a S(k) P(k) S(k)
      !
      !      Ξ_lμ(k) = ∂E_x/∂ϕ_μ(k,r_l) = (α s/N_k) Σ_σ Σ_ν ([Yϕ]_lν(k) P_νμ(k))*
      !
      ! 3. Derivative of E_x with respect to the fit coefficients and the RI Coulomb matrix
      !    [M⁺ V M⁺]_PQ(q), with Φ_ll'(R) = -(s/2) D_ll'(R)² and its Fourier transform Φ_ll'(q),
      !
      !      R_lP(q) = N_q ∂E_x/∂Z_lP(q)* = α Σ_σ Σ_l'Q Φ_ll'(q) Z_l'Q(q) [M⁺ V M⁺]_QP(q)
      !      Φ_PQ(q) = N_q ∂E_x/∂[M⁺ V M⁺]_QP(q) = α Σ_σ Σ_ll' Z_lP(q)* Φ_ll'(q) Z_l'Q(q)
      !
      ! ADMMP scales P by g. Apply g² only to explicit derivatives in the final build.
      ! Leave K, E_x and the response calculations at P ± D unscaled.
      derivative_weight(:) = ri_rs_hfx%spin_factor
      IF (build_ks) THEN
         CALL get_qs_env(qs_env, dft_control=dft_control)
         IF (dft_control%do_admm) THEN
            IF (qs_env%admm_env%do_admmp) THEN
               derivative_weight(:) = derivative_weight*qs_env%admm_env%gsi(1:ri_rs_hfx%nspins)**2
            END IF
         END IF
      END IF
      CALL hfx_energy_derivatives_on_grid(ri_rs_hfx, P_k, hf_fraction, derivative_weight, &
                                          xi, dE_dZ, dE_dZ_zero, Phi_PQ, build_ks, K_k)
      IF (build_ks) THEN
         CALL add_hfx_to_ks(ri_rs_hfx, P_k, K_k, rho_ao, ks_matrix, ehfx)
         DEALLOCATE (K_k)
      END IF

      ! 4. Derivative of E_x with respect to the RI metric and the Coulomb matrix; F is the
      !    derivative of the regularized inverse M⁺ of the RI metric,
      !
      !      Γ^V(q) = N_q ∂E_x/∂V(q) = M⁺ Φ M⁺
      !      Γ^M(q) = N_q ∂E_x/∂M(q) = F[V M⁺ Φ + Φ M⁺ V] + Γ^V
      !
      CALL hfx_energy_derivative_metric_and_coulomb(ri_rs_hfx, Phi_PQ, gamma_M, gamma_V)
      DEALLOCATE (Phi_PQ)

      ! 5. Forces and stress from the AOs on the grid,
      !
      !      dE_x/dR_A = 2 Re Σ_k Σ_lμ Ξ_lμ(k) ∂ϕ_μ(k,r_l)/∂R_A
      !
      CALL forces_stress_from_ao_values(ri_rs_hfx%ri_rs_kp, xi, dE_dR, virial)

      ! 6. Forces and stress from the RI metric and the Coulomb matrix,
      !
      !      dE_x/dR_A += (1/N_q) Σ_q Σ_PQ [Γ^M_PQ(q) ∂M_QP(q)/∂R_A + Γ^V_PQ(q) ∂V_QP(q)/∂R_A]
      !
      CALL forces_stress_from_metric_and_coulomb(ri_rs_hfx%ri_rs_kp, qs_env, gamma_M, gamma_V, &
                                                 dE_dR, virial, ri_rs_hfx%scale_coulomb, &
                                                 ri_rs_hfx%scale_long_range, &
                                                 ri_rs_hfx%omega_long_range)

      ! 7. Forces and stress from the fit coefficients,
      !
      !      dE_x/dR_A += (1/N_q) Σ_q 2 Re Σ_lP R_lP(q)* ∂Z_lP(q)/∂R_A
      !
      CALL forces_stress_from_fit_coefficients(ri_rs_hfx%ri_rs_kp, ri_rs_hfx%ri_rs_kp%Z_lP_q, &
                                               dE_dZ, ri_rs_hfx%ri_rs_kp%Z_lP_zero, &
                                               dE_dZ_zero, dE_dR, virial)

      ! 8. Forces and stress from the term of the 1/q² singularity (zero for erfc(ω r)/r): the
      !    overlap and the cell volume in a,
      !
      !      dE_x/dR_A += 2 α s a Σ_σ (1/N_k) Σ_k Σ_μν [P(k) S(k) P(k)]_μν ∂S_νμ(k)/∂R_A
      !
      CALL add_forces_stress_of_singular_term(qs_env, ri_rs_hfx, P_k, hf_fraction*derivative_weight, dE_dR, virial)

      ! 9. dE_x/dR_A and the virial are added to the forces and the virial of the Fock matrix
      CALL add_hfx_forces_and_virial_to_fock_4c(qs_env, dE_dR, virial, use_virial)

      CALL timestop(handle)

   END SUBROUTINE hfx_ri_rs_kp_forces_stress

! **************************************************************************************************
!> \brief Exchange derivatives on the grid, summed over spins. Each batch of D(k) is transformed
!>        once to D(R). The products -V(R) D(R) and -(s/2) D(R)² transform to Y(k) and Φ(q).
!>
!>          Ξ_lμ(k) = ∂E_x/∂ϕ_μ(k,r_l) = (α s/N_k) Σ_σ Σ_ν ([Yϕ]_lν(k) P_νμ(k))*
!>          R_lP(q) = N_q ∂E_x/∂Z_lP(q)* = α Σ_σ Σ_l'Q Φ_ll'(q) Z_l'Q(q) [M⁺ V M⁺]_QP(q)
!>          Φ_PQ(q) = N_q ∂E_x/∂[M⁺ V M⁺]_QP(q) = α Σ_σ Σ_ll' Z_lP(q)* Φ_ll'(q) Z_l'Q(q)
!>
!>        The q points of Z_lP(q) are owned by the rank MOD(q, ranks).
!> \param ri_rs_hfx RI-RS HFX data of the current geometry
!> \param P_k P_μν(k) of the owned k points, indexed (μ, ν, local k, spin)
!> \param hf_fraction fraction α of the HFX
!> \param derivative_weight spin factor s including g² for ADMMP explicit derivatives
!> \param xi Ξ_lμ(k), allocated here, indexed (l, μ, local k, 1)
!> \param dE_dZ R_lP(q), allocated here, indexed (l, P, owned q)
!> \param dE_dZ_zero R_lP(q=0) when q = 0 is not a point of the q mesh but the
!>        q point N_k + 1 of forces_stress_from_fit_coefficients; allocated here, zero because E_x
!>        does not depend on Z_lP(q=0)
!> \param Phi_PQ Φ_PQ(q), allocated here, indexed (owned q)
!> \param build_ks project Yϕ onto the AOs for the final Kohn-Sham build
!> \param K_k final exchange matrix at local k points, left unallocated for response forces
! **************************************************************************************************
   SUBROUTINE hfx_energy_derivatives_on_grid(ri_rs_hfx, P_k, hf_fraction, derivative_weight, &
                                             xi, dE_dZ, dE_dZ_zero, Phi_PQ, build_ks, K_k)
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx
      COMPLEX(KIND=dp), INTENT(IN)                       :: P_k(:, :, :, :)
      REAL(KIND=dp), INTENT(IN)                          :: hf_fraction, derivative_weight(:)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: xi(:, :, :, :), dE_dZ(:, :, :), &
                                                            dE_dZ_zero(:, :)
      TYPE(ri_matrix_of_q_type), ALLOCATABLE, &
         INTENT(OUT)                                     :: Phi_PQ(:)
      LOGICAL, INTENT(IN)                                :: build_ks
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: K_k(:, :, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'hfx_energy_derivatives_on_grid'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: D_k(:, :, :), &
                                                            exchange_times_ao(:, :, :, :), &
                                                            orbitals(:, :, :), V_q(:, :), &
                                                            work(:, :)
      INTEGER                                            :: handle, i, ikp_local, iq_local, ispin, &
                                                            n_ao, n_batches, n_grid, n_q_solved, &
                                                            n_RI, nkp_local, q_batch
      INTEGER, ALLOCATABLE                               :: q_counts(:), q_in_send_order(:)
      LOGICAL, ALLOCATABLE                               :: cell_active(:)
      REAL(KIND=dp)                                      :: alpha_s_per_k
      REAL(KIND=dp), ALLOCATABLE                         :: weights(:, :)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(X_ll_fft_type)                                :: plan_q

      CALL timeset(routineN, handle)

      para_env => ri_rs_hfx%ri_rs%para_env
      n_grid = ri_rs_hfx%ri_rs%n_grid_points
      n_ao = ri_rs_hfx%n_ao
      n_RI = ri_rs_hfx%ri_rs_kp%n_RI
      n_q_solved = SIZE(ri_rs_hfx%ri_rs_kp%Z_lP_q, 3)

      ! Use the same bounded exchange width for every batch of grid columns.
      n_batches = SIZE(ri_rs_hfx%ll)
      q_batch = MINVAL(ri_rs_hfx%ll%plan%output_batch)
      CALL mesh_points_in_exchange_order(ri_rs_hfx%ri_rs_kp%local_index_of_q > 0, &
                                         para_env%num_pe, 0, q_in_send_order, q_counts, q_batch)
      ALLOCATE (cell_active(ri_rs_hfx%kpoints%nkp), SOURCE=.TRUE.)
      ALLOCATE (dE_dZ(n_grid, n_RI, n_q_solved), SOURCE=z_zero)
      nkp_local = ri_rs_hfx%k_counts(para_env%mepos)
      DO ispin = 1, ri_rs_hfx%nspins
         alpha_s_per_k = hf_fraction*derivative_weight(ispin)/REAL(ri_rs_hfx%kpoints%nkp, dp)
         CALL density_orbitals_on_grid(ri_rs_hfx, P_k(:, :, :, ispin), orbitals, weights)
         DO i = 1, n_batches
            ASSOCIATE (batch => ri_rs_hfx%ll(i))
               ALLOCATE (D_k(batch%plan%n_ll, 1, ri_rs_hfx%kpoints%nkp))
               CALL compute_G_ll_k_from_MOs(batch%plan, para_env, orbitals, weights, D_k)
               ! For a single batch the orbitals and Yϕ need never coexist.
               IF (i == n_batches) DEALLOCATE (orbitals, weights)
               IF (i == 1) ALLOCATE (exchange_times_ao(n_grid, ri_rs_hfx%n_ao, nkp_local, 1), SOURCE=z_zero)
               ! Both forward FFT inputs are live at once, even on an unshifted mesh.
               CALL X_ll_fft_create(ri_rs_hfx%ri_rs_kp, i, n_batches, para_env, plan_q, .FALSE., &
                                    q_in_send_order, forward_on_q_mesh=.TRUE.)
               CALL exchange_operator_times_orbitals(batch%plan, batch%V_R, D_k, para_env, &
                                                     ri_rs_hfx%k_counts, ri_rs_hfx%ao_on_grid, &
                                                     exchange_times_ao(:, :, :, 1), plan_q=plan_q, &
                                                     square_scale=-0.5_dp*derivative_weight(ispin))
               ! Accumulate T = Φ Z across spins and grid batches. Both derivatives use T,
               ! so each packed Φ(q) travels to its owner only once.
               CALL X_ll_fft_execute(plan_q, D_k(:, :, :SIZE(q_in_send_order)), cell_active, &
                                     'E^EXX: product D D of dE^EXX/dZ_lP')
               CALL add_ll_matrices_times_vectors(D_k(:, :, :SIZE(q_in_send_order)), para_env, plan_q, q_counts, &
                                                  ri_rs_hfx%ri_rs_kp%Z_lP_q, dE_dZ, q_batch)
               CALL X_ll_fft_release(plan_q)
               DEALLOCATE (D_k)
            END ASSOCIATE
         END DO
         ! Finish the projection only after all columns have contributed to Yϕ.
         IF (build_ks) THEN
            IF (ispin == 1) ALLOCATE (K_k, MOLD=P_k)
            CALL complete_hfx_matrix(ri_rs_hfx, P_k(:, :, :, ispin), hf_fraction, &
                                     K_k(:, :, :, ispin), exchange_times_ao(:, :, :, 1))
         END IF
         ! Reuse Yϕ for Ξ. Finish each k point before overwriting it.
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) NUM_THREADS(MAX(1, MIN(nkp_local, omp_get_max_threads()))) &
         !$OMP SHARED(nkp_local, xi, P_k, ispin, exchange_times_ao, alpha_s_per_k, n_grid, n_ao) PRIVATE(work)
         DO ikp_local = 1, nkp_local
            ALLOCATE (work(n_grid, n_ao))
            CALL zgemm('N', 'N', n_grid, n_ao, n_ao, alpha_s_per_k*z_one, exchange_times_ao(:, :, ikp_local, 1), &
                       n_grid, P_k(:, :, ikp_local, ispin), n_ao, z_zero, work, n_grid)
            IF (ispin > 1) work(:, :) = work + CONJG(xi(:, :, ikp_local, 1))
            exchange_times_ao(:, :, ikp_local, 1) = CONJG(work)
            DEALLOCATE (work)
         END DO
         !$OMP END PARALLEL DO
         CALL MOVE_ALLOC(exchange_times_ao, xi)
      END DO

      ! Φ_PQ = α Zᴴ T is Hermitian. Reuse its scratch matrix for V before replacing T by α T V.
      ALLOCATE (Phi_PQ(n_q_solved))
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
      !$OMP NUM_THREADS(MAX(1, MIN(n_q_solved, omp_get_max_threads(), &
      !$OMP                        INT(X_ll_fft_batch_bytes/(complex_bytes*n_RI*(n_grid + n_RI)))))) &
      !$OMP SHARED(n_q_solved, ri_rs_hfx, n_grid, n_RI, hf_fraction, dE_dZ, Phi_PQ) PRIVATE(V_q, work)
      DO iq_local = 1, n_q_solved
         ALLOCATE (V_q(n_RI, n_RI), work(n_grid, n_RI))
         ALLOCATE (Phi_PQ(iq_local)%values(n_RI, n_RI, 1), SOURCE=0.0_dp)
         CALL zher2k('U', 'C', n_RI, n_grid, 0.5_dp*hf_fraction*z_one, ri_rs_hfx%ri_rs_kp%Z_lP_q(:, :, iq_local), &
                     n_grid, dE_dZ(:, :, iq_local), n_grid, 0.0_dp, V_q, n_RI)
         CALL add_hermitian_columns_to_real(V_q, 1, n_RI, Phi_PQ(iq_local)%values(:, :, 1))
         CALL hermitian_columns_from_real(ri_rs_hfx%coulomb_q(iq_local)%values(:, :, 1), 1, n_RI, V_q)
         CALL zgemm('N', 'N', n_grid, n_RI, n_RI, hf_fraction*z_one, dE_dZ(:, :, iq_local), n_grid, &
                    V_q, n_RI, z_zero, work, n_grid)
         dE_dZ(:, :, iq_local) = work
         DEALLOCATE (V_q, work)
      END DO
      !$OMP END PARALLEL DO
      IF (ri_rs_hfx%ri_rs_kp%iq_zero == 0) ALLOCATE (dE_dZ_zero(n_grid, n_RI), SOURCE=z_zero)

      CALL timestop(handle)

   END SUBROUTINE hfx_energy_derivatives_on_grid

! **************************************************************************************************
!> \brief Derivative of the HFX energy with respect to the RI metric M_PQ(q) and the Coulomb
!>        matrix V_PQ(q) at the owned q points, from Φ_PQ(q) = N_q ∂E_x/∂[M⁺ V M⁺]_QP(q),
!>
!>          Γ^V(q) = M⁺ Φ M⁺,   Γ^M(q) = F[V M⁺ Φ + Φ M⁺ V] + Γ^V,
!>
!>        where F is the derivative of the regularized inverse M⁺ (metric_and_coulomb_adjoints).
!> \param ri_rs_hfx RI metric and RI Coulomb matrix of the owned q points
!> \param Phi_PQ Φ_PQ(q), indexed (owned q)
!> \param gamma_M Γ^M_PQ(q), allocated here, indexed (P, Q, owned q)
!> \param gamma_V Γ^V_PQ(q), allocated here, indexed (P, Q, owned q)
! **************************************************************************************************
   SUBROUTINE hfx_energy_derivative_metric_and_coulomb(ri_rs_hfx, Phi_PQ, gamma_M, gamma_V)
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx
      TYPE(ri_matrix_of_q_type), INTENT(IN)              :: Phi_PQ(:)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: gamma_M(:, :, :), gamma_V(:, :, :)

      COMPLEX(KIND=dp), ALLOCATABLE :: Phi_PQ_metric_eigenbasis(:, :, :)
      INTEGER                                            :: n_q_solved, n_RI

      n_RI = ri_rs_hfx%ri_rs_kp%n_RI
      n_q_solved = SIZE(ri_rs_hfx%ri_rs_kp%Z_lP_q, 3)
      ALLOCATE (Phi_PQ_metric_eigenbasis(n_RI, n_RI, n_q_solved), SOURCE=z_zero)
      CALL exchange_energy_and_derivative_from_Phi_PQ( &
         ri_rs_hfx%ri_rs_kp, ri_rs_hfx%coulomb_q, Phi_PQ, &
         dE_dV_metric_eigenbasis=Phi_PQ_metric_eigenbasis)
      CALL metric_and_coulomb_adjoints(ri_rs_hfx%ri_rs_kp, Phi_PQ_metric_eigenbasis, gamma_M, &
                                       gamma_V)

   END SUBROUTINE hfx_energy_derivative_metric_and_coulomb

! **************************************************************************************************
!> \brief Adds the forces and the stress of the term of the 1/q² singularity of the Coulomb
!>        interaction in the HFX energy,
!>
!>          E_sing = α s a Σ_σ (1/N_k) Σ_k Σ_μν [P(k) S(k) P(k)]_μν S_νμ(k),
!>
!>        through the overlap, dE_sing = Σ_R Σ_μν X_μν(R) dS_νμ(R) with
!>        X_μν(k) = 2 α s a Σ_σ [P(k) S(k) P(k)]_μν, and through the cell volume in a
!>        (exchange_singular_correction_virial), and of the term E_0 ∝ 1/Ω of b erf(ω r)/r at
!>        q + G = 0 (long_range_energy_at_q_zero_per_occupation). Nothing for erfc(ω r)/r.
!> \param qs_env overlap matrix, its neighbour list and the virial of the overlap
!> \param ri_rs_hfx RI-RS HFX data of the current geometry
!> \param P_k P_μν(k) of the owned k points, indexed (μ, ν, local k, spin)
!> \param alpha_s α s per spin including g² for ADMMP explicit derivatives
!> \param dE_dR dE_x/dR_A, indexed (Cartesian direction, atom); dE_sing/dR_A is added
!> \param virial -dE_x/dε (CP2K convention of pv_virial); the term of the cell volume is added
! **************************************************************************************************
   SUBROUTINE add_forces_stress_of_singular_term(qs_env, ri_rs_hfx, P_k, alpha_s, dE_dR, &
                                                 virial)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx
      COMPLEX(KIND=dp), INTENT(IN)                       :: P_k(:, :, :, :)
      REAL(KIND=dp), INTENT(IN)                          :: alpha_s(:)
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=7)                                   :: ao_basis_type
      COMPLEX(KIND=dp), ALLOCATABLE                      :: minus_X_k(:, :, :), PSP(:, :)
      INTEGER                                            :: i, i_img, ikp_local, ispin, n_ao, natom, &
                                                            nimages, nkp, nkp_local
      REAL(KIND=dp)                                      :: energy_at_q_zero, scale_a_b, &
                                                            squared_occupation_sum
      REAL(KIND=dp), ALLOCATABLE                         :: overlap_force(:, :)
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: minus_X_images
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_ao
      TYPE(qs_ks_env_type), POINTER                      :: ks_env

      IF (ri_rs_hfx%singular_energy_per_occupation == 0.0_dp) RETURN

      CALL get_qs_env(qs_env, natom=natom, ks_env=ks_env, dft_control=dft_control)
      CALL ao_basis_overlap_and_neighbor_list(qs_env, ao_basis_type, matrix_s, sab_ao)
      para_env => ri_rs_hfx%ri_rs%para_env
      nimages = dft_control%nimages
      nkp = ri_rs_hfx%kpoints%nkp
      nkp_local = ri_rs_hfx%k_counts(para_env%mepos)
      n_ao = ri_rs_hfx%n_ao

      ! -X_μν(k), and (s/N_k) Σ_σ,k Tr[P S P S] = (s/N_k) Σ_σ,nk f_nk² times α
      ALLOCATE (minus_X_k(n_ao, n_ao, nkp_local), SOURCE=z_zero)
      ALLOCATE (PSP(n_ao, n_ao))
      squared_occupation_sum = 0.0_dp
      DO ispin = 1, ri_rs_hfx%nspins
         DO ikp_local = 1, nkp_local
            ASSOCIATE (P => P_k(:, :, ikp_local, ispin), S => ri_rs_hfx%overlap_k(:, :, ikp_local))
               PSP(:, :) = MATMUL(P, MATMUL(S, P))
               squared_occupation_sum = squared_occupation_sum + &
                                        alpha_s(ispin)/REAL(nkp, dp)*REAL(SUM(TRANSPOSE(PSP)*S), dp)
            END ASSOCIATE
            minus_X_k(:, :, ikp_local) = &
               minus_X_k(:, :, ikp_local) - &
               2.0_dp*alpha_s(ispin)*ri_rs_hfx%singular_energy_per_occupation*PSP
         END DO
      END DO
      CALL para_env%sum(squared_occupation_sum)

      ! cell volume in a, and in E_0 ∝ 1/Ω: -dE_0/dε_ij = δ_ij E_0
      scale_a_b = ri_rs_hfx%scale_coulomb + ri_rs_hfx%scale_long_range
      IF (scale_a_b /= 0.0_dp) THEN
         CALL exchange_singular_correction_virial(ri_rs_hfx%ri_rs%cell%hmat, &
                                                  ri_rs_hfx%qpoints%xkp(1:3, 1:nkp), &
                                                  scale_a_b*squared_occupation_sum, virial)
      END IF
      energy_at_q_zero = squared_occupation_sum* &
                         long_range_energy_at_q_zero_per_occupation(ri_rs_hfx)
      DO i = 1, 3
         virial(i, i) = virial(i, i) + energy_at_q_zero
      END DO

      ! overlap: build_overlap_force adds -Σ_R Σ_μν W_μν(R) dS_νμ(R) for W = -X
      ALLOCATE (minus_X_images(nimages))
      DO i_img = 1, nimages
         ALLOCATE (minus_X_images(i_img)%matrix)
         CALL dbcsr_copy(minus_X_images(i_img)%matrix, matrix_s(1, i_img)%matrix)
         CALL dbcsr_set(minus_X_images(i_img)%matrix, 0.0_dp)
      END DO
      CALL transform_bloch_images(ri_rs_hfx, minus_X_images, .FALSE., from_k=minus_X_k)
      ALLOCATE (overlap_force(3, natom), SOURCE=0.0_dp)
      CALL build_overlap_force(ks_env, overlap_force, TRIM(ao_basis_type), TRIM(ao_basis_type), &
                               sab_ao, matrixkp_p=minus_X_images)
      CALL dbcsr_deallocate_matrix_set(minus_X_images)
      CALL para_env%sum(overlap_force)
      dE_dR(:, :) = dE_dR + overlap_force

   END SUBROUTINE add_forces_stress_of_singular_term

! **************************************************************************************************
!> \brief Energy per unit of (s/N_k) Σ_σ,nk f_nk² of the finite term v_0 = -π b/(Ω ω²) of
!>        b erf(ω r)/r at q + G = 0, which compute_K_q_from_metric_and_coulomb leaves out of
!>        V(q = 0) (with it, V(q = 0) is indefinite for b > 0). With the pair densities ψ_nk ψ*_mk
!>        of charge δ_nm at q + G = 0,
!>
!>          E_0 = -v_0 Ω/(2 Ω N_q) = π b/(2 Ω ω² N_q),
!>
!>        where q = 0 is a point of the Γ-centred q mesh.
!> \param ri_rs_hfx b, ω, the cell and the q mesh
!> \return E_0
! **************************************************************************************************
   FUNCTION long_range_energy_at_q_zero_per_occupation(ri_rs_hfx) RESULT(energy)
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx
      REAL(KIND=dp)                                      :: energy

      energy = 0.0_dp
      IF (ri_rs_hfx%scale_long_range == 0.0_dp) RETURN
      energy = pi*ri_rs_hfx%scale_long_range/ &
               (2.0_dp*ri_rs_hfx%ri_rs%cell%deth*ri_rs_hfx%omega_long_range**2* &
                REAL(ri_rs_hfx%qpoints%nkp, dp))

   END FUNCTION long_range_energy_at_q_zero_per_occupation

! **************************************************************************************************
!> \brief Adds dE_x/dR_A to the forces of the Fock matrix and the virial of E_x to the virial of
!>        the Fock matrix, as the four-centre HFX with k-points: the force arrays hold dE/dR_A, and
!>        the virial of hfx_ks_matrix_kp is -pv_fock_4c
!> \param qs_env forces, virial and atoms
!> \param dE_dR dE_x/dR_A, indexed (Cartesian direction, atom), summed over all ranks
!> \param virial -dE_x/dε (CP2K convention of pv_virial)
!> \param use_virial the stress tensor is computed
! **************************************************************************************************
   SUBROUTINE add_hfx_forces_and_virial_to_fock_4c(qs_env, dE_dR, virial, use_virial)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      REAL(KIND=dp), INTENT(IN)                          :: dE_dR(:, :), virial(3, 3)
      LOGICAL, INTENT(IN)                                :: use_virial

      INTEGER                                            :: iatom, natom
      INTEGER, ALLOCATABLE                               :: atom_of_kind(:), kind_of(:)
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(qs_force_type), DIMENSION(:), POINTER         :: force
      TYPE(virial_type), POINTER                         :: cp2k_virial

      CALL get_qs_env(qs_env, force=force, virial=cp2k_virial, atomic_kind_set=atomic_kind_set, &
                      natom=natom, para_env=para_env)
      IF (para_env%mepos /= 0) RETURN
      CALL get_atomic_kind_set(atomic_kind_set, atom_of_kind=atom_of_kind, kind_of=kind_of)
      DO iatom = 1, natom
         force(kind_of(iatom))%fock_4c(:, atom_of_kind(iatom)) = &
            force(kind_of(iatom))%fock_4c(:, atom_of_kind(iatom)) + dE_dR(:, iatom)
      END DO
      IF (use_virial) cp2k_virial%pv_fock_4c(:, :) = cp2k_virial%pv_fock_4c - virial

   END SUBROUTINE add_hfx_forces_and_virial_to_fock_4c

! **************************************************************************************************
!> \brief Apply Y_ll'(k) = -Σ_R e^{ik·R} V_ll'(R) D_ll'(R) to the AOs, one batch at a time.
!> \param ri_rs_hfx grid, AOs, FFT plans and cached V_ll'(R)
!> \param P_k density matrix of one spin at the owned k points
!> \param exchange partial AO projection ϕ† U† ϕ for Y = U + U†
! **************************************************************************************************
   SUBROUTINE exchange_on_grid(ri_rs_hfx, P_k, exchange)
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx
      COMPLEX(KIND=dp), INTENT(IN)                       :: P_k(:, :, :)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(OUT)          :: exchange(:, :, :)

      COMPLEX(KIND=dp), ALLOCATABLE                      :: D_k(:, :, :), orbitals(:, :, :)
      INTEGER                                            :: i, ik, n_rank, nk, width
      INTEGER, ALLOCATABLE                               :: counts(:), local_k(:), &
                                                            native_to_input(:), order(:), source(:)
      LOGICAL, ALLOCATABLE                               :: active(:), needed(:)
      REAL(KIND=dp), ALLOCATABLE                         :: weights(:, :)
      TYPE(mp_para_env_type), POINTER                    :: env

      env => ri_rs_hfx%ri_rs%para_env
      n_rank = env%num_pe
      nk = ri_rs_hfx%kpoints%nkp
      ! Use the same representatives as G. The AO Bloch sums and the exchange
      ! operator both conjugate under k -> -k, so project only once per pair.
      ALLOCATE (source(nk), needed(nk), native_to_input(nk), active(nk))
      ASSOCIATE (plan => ri_rs_hfx%ll(1)%plan)
         source(plan%input_to_native) = plan%input_to_native(plan%G_ll_source_k)
      END ASSOCIATE
      needed(:) = source == [(ik, ik=1, nk)]
      width = MINVAL(ri_rs_hfx%ll%plan%output_batch)
      CALL mesh_points_in_exchange_order(needed, n_rank, 1, order, counts, width)
      ALLOCATE (local_k(counts(env%mepos)))
      local_k(:) = PACK([(ik, ik=1, SIZE(P_k, 3))], needed(env%mepos + 1:nk:n_rank))
      CALL density_orbitals_on_grid(ri_rs_hfx, P_k, orbitals, weights, needed(env%mepos + 1:nk:n_rank))
      active(:) = .TRUE.
      exchange(:, :, :) = z_zero
      DO i = 1, SIZE(ri_rs_hfx%ll)
         ASSOCIATE (batch => ri_rs_hfx%ll(i))
            ALLOCATE (D_k(batch%plan%n_ll, 1, nk))
            CALL compute_G_ll_k_from_MOs(batch%plan, env, orbitals, weights, D_k)
            IF (i == SIZE(ri_rs_hfx%ll)) DEALLOCATE (orbitals, weights)
            CALL X_ll_k_to_cells(D_k, batch%plan, multiply_R=batch%V_R, product_scale=-1.0_dp)
            native_to_input(batch%plan%input_to_native) = [(ik, ik=1, nk)]
            CALL X_ll_fft_execute(batch%plan, D_k(:, :, :SIZE(order)), active, &
                                  'E^EXX: product V D of the exchange operator', output_indices=native_to_input(order))
            CALL add_ll_matrices_times_vectors(D_k(:, :, :SIZE(order)), env, batch%plan, counts, &
                                               ri_rs_hfx%ao_on_grid, exchange, width, project=.TRUE., local_indices=local_k)
            DEALLOCATE (D_k)
         END ASSOCIATE
      END DO
      CALL fill_conjugate_exchange(env, source, exchange)

   END SUBROUTINE exchange_on_grid

! **************************************************************************************************
!> \brief Transfer only projected AO matrices. Post matching pairs in native k order.
!> \param env cyclic distribution of k points
!> \param source native index of the representative of each point
!> \param exchange projected exchange on the local k points
! **************************************************************************************************
   SUBROUTINE fill_conjugate_exchange(env, source, exchange)
      TYPE(mp_para_env_type), POINTER                    :: env
      INTEGER, INTENT(IN)                                :: source(:)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(INOUT)        :: exchange(:, :, :)

      INTEGER                                            :: dst, ik, n, np, src
      TYPE(mp_request_type), ALLOCATABLE                 :: requests(:)

      np = env%num_pe
      ! Each local k point is the source or destination of at most one transfer.
      ALLOCATE (requests(SIZE(exchange, 3)))
      n = 0
      DO ik = 1, SIZE(source)
         IF (source(ik) == ik) CYCLE
         src = MODULO(source(ik) - 1, np)
         dst = MODULO(ik - 1, np)
         IF (src == dst) CYCLE
         IF (src == env%mepos) THEN
            n = n + 1
            CALL env%isend(exchange(:, :, (source(ik) - 1)/np + 1), dst, requests(n), tag=0)
         ELSE IF (dst == env%mepos) THEN
            n = n + 1
            CALL env%irecv(exchange(:, :, (ik - 1)/np + 1), src, requests(n), tag=0)
         END IF
      END DO
      IF (n > 0) CALL mp_waitall(requests(:n))
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) SHARED(env, source, exchange, np) PRIVATE(dst, src)
      DO ik = env%mepos + 1, SIZE(source), np
         IF (source(ik) == ik) CYCLE
         dst = (ik - 1)/np + 1
         src = MERGE((source(ik) - 1)/np + 1, dst, MODULO(source(ik) - 1, np) == env%mepos)
         exchange(:, :, dst) = CONJG(exchange(:, :, src))
      END DO
      !$OMP END PARALLEL DO
   END SUBROUTINE fill_conjugate_exchange

! **************************************************************************************************
!> \brief Project the nonzero eigenvectors of P(k) = U λ U† once for all grid-column batches.
!>        D_ll'(k) = Σ_n λ_n ψ_n(k,r_l) ψ_n*(k,r_l'), with ψ_n = Σ_μ ϕ_μ U_μn.
!> \param ri_rs_hfx AO values ϕ_μ(k,r_l) of the owned k points
!> \param P_k P(k) of the owned k points, indexed (μ, ν, local k)
!> \param orbitals ψ_n(k,r_l), indexed (l, n, local k)
!> \param weights signed λ_n, indexed (n, local k)
!> \param needed local points used to construct the grid density
! **************************************************************************************************
   SUBROUTINE density_orbitals_on_grid(ri_rs_hfx, P_k, orbitals, weights, needed)
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx
      COMPLEX(KIND=dp), INTENT(IN)                       :: P_k(:, :, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: orbitals(:, :, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: weights(:, :)
      LOGICAL, INTENT(IN), OPTIONAL                      :: needed(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'density_orbitals_on_grid'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: vectors(:, :, :)
      INTEGER                                            :: handle, i, ik, n, n_ao, n_grid, &
                                                            n_threads, nkp_local, t
      REAL(KIND=dp), ALLOCATABLE                         :: eigenvalues(:, :)
      TYPE(cp_fm_struct_type), POINTER                   :: layout

      CALL timeset(routineN, handle)
      n_ao = ri_rs_hfx%n_ao
      n_grid = ri_rs_hfx%ri_rs%n_grid_points
      nkp_local = SIZE(P_k, 3)
      ALLOCATE (vectors(n_ao, n_ao, nkp_local), eigenvalues(n_ao, nkp_local))
      layout => cp_cfm_local_diag_layout(ri_rs_hfx%ao_local)
      !$OMP PARALLEL DO DEFAULT(NONE) IF(nkp_local > 1 .AND. .NOT. ASSOCIATED(layout)) SCHEDULE(STATIC) &
      !$OMP SHARED(nkp_local, P_k, vectors, eigenvalues, layout, needed)
      DO ik = 1, nkp_local
         IF (PRESENT(needed)) THEN
            IF (.NOT. needed(ik)) THEN
               eigenvalues(:, ik) = 0.0_dp
               CYCLE
            END IF
         END IF
         CALL cp_cfm_heevd_array(P_k(:, :, ik), vectors(:, :, ik), eigenvalues(:, ik), layout)
         WHERE (ABS(eigenvalues(:, ik)) < eps_density_matrix_eigenvalue*MAXVAL(ABS(eigenvalues(:, ik)))) &
            eigenvalues(:, ik) = 0.0_dp
      END DO
      !$OMP END PARALLEL DO
      n = MAX(0, MAXVAL(COUNT(eigenvalues /= 0.0_dp, DIM=1)))
      ALLOCATE (orbitals(n_grid, n, nkp_local), weights(n, nkp_local))
      n_threads = 1
!$    n_threads = omp_get_max_threads()
      CALL ri_rs_hfx%ri_rs_kp%gemm%prepare(n_threads)
      !$OMP PARALLEL DO DEFAULT(NONE) IF(nkp_local > 1) SCHEDULE(STATIC) PRIVATE(i, n, t) &
      !$OMP SHARED(nkp_local, n_ao, n_grid, eigenvalues, weights, vectors, ri_rs_hfx, orbitals)
      DO ik = 1, nkp_local
         ! Compact both signs in eigenvalue order. No column is overwritten before it is read.
         weights(:, ik) = 0.0_dp
         n = 0
         DO i = 1, n_ao
            IF (eigenvalues(i, ik) == 0.0_dp) CYCLE
            n = n + 1
            weights(n, ik) = eigenvalues(i, ik)
            IF (n /= i) vectors(:, n, ik) = vectors(:, i, ik)
         END DO
         t = 1
!$       t = omp_get_thread_num() + 1
         IF (n > 0) CALL ri_rs_hfx%ri_rs_kp%gemm%worker(t)%gemm('N', 'N', n_grid, n, n_ao, z_one, &
                                ri_rs_hfx%ao_on_grid(:, :, ik), n_grid, vectors(:, :, ik), n_ao, z_zero, orbitals(:, :, ik), n_grid)
      END DO
      !$OMP END PARALLEL DO
      CALL timestop(handle)

   END SUBROUTINE density_orbitals_on_grid

! **************************************************************************************************
!> \brief Choose a common batch count for the packed grid columns from the memory per rank.
!> \param ri_rs_hfx grid and full k mesh
!> \return number of batches
! **************************************************************************************************
   FUNCTION hfx_ll_batches(ri_rs_hfx) RESULT(n_batches)
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx
      INTEGER                                            :: n_batches

      INTEGER, PARAMETER                                 :: max_batches = 8

      INTEGER                                            :: k_batch, n_grid, n_rank, unit_nr
      INTEGER(KIND=int_8)                                :: n_batch, n_ll
      REAL(KIND=dp)                                      :: available_GB, budget, cached, nk, work

      n_batches = 1
      CALL mp_mem_avail_per_rank_GB(ri_rs_hfx%ri_rs%para_env, available_GB)
      IF (available_GB <= 0.0_dp) RETURN
      budget = budget_after_reserve(available_GB)
      n_grid = ri_rs_hfx%ri_rs%n_grid_points
      n_rank = ri_rs_hfx%ri_rs%para_env%num_pe
      nk = REAL(ri_rs_hfx%kpoints%nkp, dp)
      n_ll = INT(n_grid, int_8)*(n_grid + 1)/2
      ! Only V(R) stays resident on the untruncated Γ-centred q mesh. D(k) or V(q) and the FFT input
      ! are needed for one batch only, along with the MPI send buffer. The two forward transforms
      ! share the output array and need separate packed inputs for the derivatives.
      cached = real_bytes*nk*REAL((n_ll + n_rank - 1)/n_rank, dp) + REAL(X_ll_fft_batch_bytes, dp)
      work = (complex_bytes + real_bytes)*nk
      IF (ri_rs_hfx%ri_rs%forces_in_run) THEN
         work = work + real_bytes*nk
         ! During the second spin, both Ξ and the final K buffer survive across batches.
         IF (ri_rs_hfx%nspins > 1) cached = cached + complex_bytes*REAL(ri_rs_hfx%n_ao, dp)* &
                                            (n_grid + ri_rs_hfx%nspins*ri_rs_hfx%n_ao)*MAXVAL(ri_rs_hfx%k_counts)
      END IF
      DO WHILE (2*n_batches <= MIN(max_batches, (n_grid + 1)/2))
         ! Rounding the end of a batch to a whole column adds at most n_grid pairs.
         n_batch = MIN(n_ll, n_ll/n_batches + n_grid)
         k_batch = columns_per_mpi_batch(n_batch, ri_rs_hfx%kpoints%nkp, n_rank)
         IF (cached + work*REAL((n_batch + n_rank - 1)/n_rank, dp) + &
             complex_bytes*REAL(n_batch, dp)*k_batch + library_bytes <= budget) EXIT
         n_batches = 2*n_batches
      END DO
      unit_nr = ri_rs_hfx%ri_rs%unit_nr
      IF (unit_nr > 0 .AND. n_batches > 1) WRITE (unit_nr, '(T2,A,T71,I10)') &
         "RI_RS| HFX batches of grid columns", n_batches

   END FUNCTION hfx_ll_batches

! **************************************************************************************************
!> \brief RI-RS HFX data of a geometry: input, RI-RS grid points r_l, AUTO_RI basis φ_P, fit
!>        coefficients Z_lP(q), Coulomb interaction V_ll'(R) of the grid points, AOs ϕ_μ(k,r_l)
!>        on the grid and overlap S_μν(k) at the k points, and the energy a of the 1/q²
!>        singularity. Every step of the routine carries its formula.
!> \param qs_env cell, atoms, basis sets, k points and S_μν(R)
!> \param ri_rs_hfx RI-RS HFX data; released if associated, and allocated here
!> \param ri_rs_section DFT%XC%HF%RI_RS input section
!> \param first_geometry RI-RS grid and AUTO_RI basis of the first geometry: read from
!>        RESTART_FILE_NAME, or stored here at the first geometry and written to
!>        <PROJECT>-HF_RI_RS.restart
!> \param rho_ao density matrix P_μν(R), indexed (spin, image)
!> \param potential_parameter interaction: COULOMB 1/r or SHORTRANGE erfc(ω r)/r
! **************************************************************************************************
   SUBROUTINE setup_hfx_ri_rs_kp(qs_env, ri_rs_hfx, ri_rs_section, first_geometry, rho_ao, &
                                 potential_parameter)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx
      TYPE(section_vals_type), POINTER                   :: ri_rs_section
      TYPE(ri_rs_first_geometry_type), INTENT(INOUT)     :: first_geometry
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rho_ao
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential_parameter

      CHARACTER(LEN=*), PARAMETER :: routineN = 'setup_hfx_ri_rs_kp'

      INTEGER                                            :: handle, i, n_batches
      TYPE(coulomb_operator_type)                        :: ri_metric
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_local
      TYPE(cp_fm_struct_type), POINTER                   :: layout, ri_local
      TYPE(kpoint_type), POINTER                         :: kpoints_scf
      TYPE(mp_para_env_type), POINTER                    :: para_env, para_env_local
      TYPE(X_ll_fft_type), POINTER                       :: previous

      CALL timeset(routineN, handle)

      CALL hfx_ri_rs_kp_release(ri_rs_hfx)
      ALLOCATE (ri_rs_hfx)

      ! 1. Input section DFT%XC%HF%RI_RS. A later geometry of the run, or a run with
      !    RESTART_FILE_NAME, takes the RI-RS grid and the AUTO_RI basis of the first geometry
      CALL read_hfx_ri_rs_section_and_first_geometry(qs_env, ri_rs_section, potential_parameter, &
                                                     first_geometry, ri_rs_hfx, ri_metric)

      ! 2. AO basis ϕ_μ (the AUX_FIT basis with ADMM) and the RI basis functions from which
      !    AUTO_RI contracts the RI basis φ_P
      CALL ao_basis_and_ri_reference_basis(qs_env, ri_metric, ri_rs_hfx)

      ! 3. Full N1 x N2 x N3 k mesh of the SCF, the Γ-centred q mesh and the overlap,
      !
      !      S_μν(k) = Σ_R e^{ik·R} S_μν(R)
      !
      CALL full_k_mesh_and_overlap_at_k_points(qs_env, rho_ao, ri_rs_hfx)

      ! SCF k-point groups have equal size. Reuse their solver context if already local,
      ! otherwise split collectively, including ranks without local points and restarts.
      CALL get_qs_env(qs_env, kpoints=kpoints_scf)
      IF (kpoints_scf%para_env_kp%num_pe == 1) THEN
         blacs_local => kpoints_scf%blacs_env
         CALL blacs_local%retain()
      ELSE
         para_env => ri_rs_hfx%ri_rs%para_env
         ALLOCATE (para_env_local)
         CALL para_env_local%from_split(para_env, para_env%mepos)
         CALL cp_blacs_env_create(blacs_local, para_env_local)
         CALL mp_para_env_release(para_env_local)
      END IF
      CALL cp_fm_struct_create(ri_rs_hfx%ao_local, context=blacs_local, nrow_global=ri_rs_hfx%n_ao, &
                               ncol_global=ri_rs_hfx%n_ao)

      ! 4. AUTO_RI basis φ_P, first geometry: fitted to the products of the natural orbitals
      !    ψ_n(k,r) = Σ_μ C_μn(k) ϕ_μ(k,r) of the density matrix,
      !
      !      Σ_νλκ S^½_μν(k) P_νλ(k) S^½_λκ(k) [S^½(k) C(k)]_κn = n_n(k) [S^½(k) C(k)]_μn ;
      !
      !    later geometries: the RI basis of the first geometry
      CALL auto_ri_basis_from_natural_orbitals_or_first_geometry(qs_env, rho_ao, ri_rs_hfx)

      ! 5. RI-RS grid points r_l and fit coefficients Z_lP(q), which expand the products of
      !    AOs in the RI basis functions φ_P,
      !
      !      ϕ_μ(k,r) ϕ_ν*(k-q,r) ≈ Σ_l ϕ_μ(k,r_l) ϕ_ν*(k-q,r_l) Σ_P Z_lP(q) φ_P(q,r)
      !
      CALL ri_rs_grid_and_fit_coefficients(qs_env, ri_rs_hfx)

      ! 6. RI metric M_PQ(q) of erfc(ω_RI r)/r and Coulomb matrix V_PQ(q) of the interaction
      !    v(r) = 1/r or erfc(ω r)/r in the RI basis,
      !
      !      K_PQ(q) = [M⁻¹(q) V^½(q)]_PQ
      !
      CALL cp_fm_struct_create(ri_local, context=blacs_local, nrow_global=ri_rs_hfx%ri_rs_kp%n_RI, &
                               ncol_global=ri_rs_hfx%ri_rs_kp%n_RI)
      layout => cp_cfm_local_diag_layout(ri_local)
      CALL compute_K_q_from_metric_and_coulomb(ri_rs_hfx%ri_rs_kp, qs_env, layout=layout, &
                                               scale_coulomb=ri_rs_hfx%scale_coulomb, &
                                               scale_long_range=ri_rs_hfx%scale_long_range, &
                                               omega_long_range=ri_rs_hfx%omega_long_range)
      CALL cp_fm_struct_release(ri_local)
      CALL cp_blacs_env_release(blacs_local)

      ! 7. Coulomb interaction of the grid points; D_ll'(-k) = D_ll'(k)* for real P_μν(R),
      !
      !      V_ll'(q) = Σ_PQ Z_lP(q) [K(q) K†(q)]_PQ Z_l'Q(q)*
      !      V_ll'(R) = (1/N_q) Σ_q e^{-iq·R} V_ll'(q)
      !
      n_batches = hfx_ll_batches(ri_rs_hfx)
      ALLOCATE (ri_rs_hfx%ll(n_batches))
      NULLIFY (previous)
      DO i = 1, n_batches
         CALL ll_fft_and_coulomb_matrices(ri_rs_hfx%ri_rs_kp, i, n_batches, ri_rs_hfx%ll(i)%plan, &
                                          ri_rs_hfx%coulomb_q, ri_rs_hfx%ll(i)%V_R, reuse=previous)
         previous => ri_rs_hfx%ll(i)%plan
      END DO
      ! Only the derivatives need the fit coefficients and RI Coulomb matrices after this point.
      IF (.NOT. ri_rs_hfx%ri_rs%forces_in_run) THEN
         DEALLOCATE (ri_rs_hfx%coulomb_q, ri_rs_hfx%ri_rs_kp%Z_lP_q, ri_rs_hfx%ri_rs_kp%Z_lP_zero)
      END IF

      ! 8. AOs on the grid at the k points,
      !
      !      ϕ_μ(k,r_l) = Σ_R e^{ik·R} ϕ_μ(r_l - R)
      !
      CALL ao_bloch_sums_on_grid(ri_rs_hfx%ri_rs_kp, ri_rs_hfx%ao_on_grid)

      ! 9. Energy of the 1/q² singularity of v(q) = 4π (a + b e^{-q²/4ω²})/q² per unit of
      !    (s/N_k) Σ_σ,nk f_nk² (Gygi and Baldereschi), proportional to a + b (0 for erfc(ω r)/r),
      !    and of the finite term of b erf(ω r)/r at q + G = 0
      ri_rs_hfx%singular_energy_per_occupation = &
         long_range_energy_at_q_zero_per_occupation(ri_rs_hfx)
      IF (ri_rs_hfx%scale_coulomb + ri_rs_hfx%scale_long_range /= 0.0_dp) THEN
         CALL add_exchange_energy_singular_correction(ri_rs_hfx%ri_rs%cell%hmat, &
                                                      ri_rs_hfx%ri_rs%cell%perd, &
                                                      ri_rs_hfx%qpoints%xkp, &
                                                      ri_rs_hfx%scale_coulomb + &
                                                      ri_rs_hfx%scale_long_range, -1, &
                                                      ri_rs_hfx%singular_energy_per_occupation)
      END IF

      ! 10. The first geometry keeps its RI-RS grid and AUTO_RI basis for all later geometries
      !     and writes them to <PROJECT>-HF_RI_RS.restart
      CALL store_grid_and_auto_ri_of_first_geometry(first_geometry, ri_rs_hfx%ri_rs, &
                                                    ri_rs_hfx%auto_ri, &
                                                    ri_rs_hfx%ri_rs%particle_set, &
                                                    ri_rs_hfx%ri_rs%para_env, "HF_RI_RS")

      CALL timestop(handle)

   END SUBROUTINE setup_hfx_ri_rs_kp

! **************************************************************************************************
!> \brief Reads the input section DFT%XC%HF%RI_RS with its subsections AUTO_RI and
!>        GRID_OPTIMIZATION into ri_rs_hfx, and takes the RI-RS grid, the AUTO_RI basis and the
!>        way d_lP is computed from the first geometry, if they are available: at a later
!>        geometry of the run, or from the restart file RESTART_FILE_NAME of an earlier run.
!> \param qs_env cell, atoms, spins and k points of the SCF
!> \param ri_rs_section DFT%XC%HF%RI_RS input section
!> \param potential_parameter interaction: COULOMB 1/r or SHORTRANGE erfc(ω r)/r
!> \param first_geometry RI-RS grid and AUTO_RI basis of the first geometry
!> \param ri_rs_hfx RI-RS HFX data; the input values, cell and atoms on exit
!> \param ri_metric RI metric erfc(ω_RI r)/r with ω_RI of RI_CUTOFF_ATTENUATION
! **************************************************************************************************
   SUBROUTINE read_hfx_ri_rs_section_and_first_geometry(qs_env, ri_rs_section, &
                                                        potential_parameter, first_geometry, &
                                                        ri_rs_hfx, ri_metric)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(section_vals_type), POINTER                   :: ri_rs_section
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential_parameter
      TYPE(ri_rs_first_geometry_type), INTENT(INOUT)     :: first_geometry
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx
      TYPE(coulomb_operator_type), INTENT(OUT)           :: ri_metric

      CHARACTER(LEN=default_path_length)                 :: restart_file_name
      LOGICAL                                            :: explicit
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_w
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_type), POINTER                         :: kpoints_scf
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(section_vals_type), POINTER                   :: auto_ri_section

      CALL get_qs_env(qs_env, atomic_kind_set=ri_rs_hfx%ri_rs%atomic_kind_set, &
                      cell=ri_rs_hfx%ri_rs%cell, particle_set=ri_rs_hfx%ri_rs%particle_set, &
                      para_env=para_env, kpoints=kpoints_scf, dft_control=dft_control, &
                      matrix_w_kp=matrix_w)
      auto_ri_section => section_vals_get_subs_vals(ri_rs_section, "AUTO_RI")
      CALL section_vals_get(auto_ri_section, explicit=explicit)
      IF (.NOT. explicit) CPABORT("DFT%XC%HF%RI_RS requires the subsection AUTO_RI")
      CALL section_vals_val_get(ri_rs_section, "CUTOFF_RADIUS_RL_W", explicit=explicit)
      IF (explicit) CALL cp_abort(__LOCATION__, &
                                  "DFT%XC%HF%RI_RS%CUTOFF_RADIUS_RL_W has no effect in RI-RS "// &
                                  "Hartree-Fock exchange; remove it")
      IF (kpoints_scf%symmetry) CPABORT("DFT%XC%HF%RI_RS requires KPOINTS%SYMMETRY F")
      ri_rs_hfx%nspins = dft_control%nspins
      ri_rs_hfx%nimages = dft_control%nimages
      ri_rs_hfx%spin_factor = MERGE(0.5_dp, 1.0_dp, dft_control%nspins == 1)
      SELECT CASE (potential_parameter%potential_type)
      CASE (do_potential_coulomb)
         ri_rs_hfx%scale_coulomb = 1.0_dp
         ri_rs_hfx%scale_long_range = 0.0_dp
      CASE (do_potential_short)
         ri_rs_hfx%scale_coulomb = 1.0_dp
         ri_rs_hfx%scale_long_range = -1.0_dp
      CASE (do_potential_mix_cl)
         ri_rs_hfx%scale_coulomb = potential_parameter%scale_coulomb
         ri_rs_hfx%scale_long_range = potential_parameter%scale_longrange
      CASE DEFAULT
         CPABORT("unknown interaction potential")
      END SELECT
      ri_rs_hfx%omega_long_range = potential_parameter%omega

      CALL section_vals_val_get(ri_rs_section, "EPS_FILTER", r_val=ri_rs_hfx%eps_filter)
      CALL section_vals_val_get(ri_rs_section, "REGULARIZATION_RI", &
                                r_val=ri_rs_hfx%regularization_RI)
      CALL section_vals_val_get(ri_rs_section, "RI_CUTOFF_ATTENUATION", r_val=ri_metric%omega)
      CALL section_vals_val_get(auto_ri_section, "REBUILD_INTERVAL", &
                                i_val=ri_rs_hfx%auto_ri_rebuild_interval)
      CALL section_vals_val_get(auto_ri_section, "REBUILD_EPS_SCF_FACTOR", &
                                r_val=ri_rs_hfx%auto_ri_rebuild_eps_scf_factor)
      CALL section_vals_val_get(ri_rs_section, "RESTART_FILE_NAME", c_val=restart_file_name)
      CALL read_auto_ri_input(ri_rs_hfx%auto_ri, auto_ri_section, .TRUE.)

      ! the keywords of the RI-RS grid and of d_lP are read after the data of the first geometry,
      ! which fix them at later geometries; the energy-weighted density matrix exists if the run
      ! computes forces (qs_energies_init)
      CALL grid_and_auto_ri_from_first_geometry(first_geometry, ri_rs_hfx%ri_rs, &
                                                ri_rs_hfx%auto_ri, restart_file_name, &
                                                ASSOCIATED(matrix_w), &
                                                ri_rs_hfx%ri_rs%particle_set, para_env)
      CALL read_ri_rs_input(ri_rs_hfx%ri_rs, ri_rs_section)

      ! negative input values: RI metric, TIKHONOV, REGULARIZATION_RI and AO radius as in RI-RS RPA
      CALL set_ri_rs_kp_defaults(ri_rs_hfx%ri_rs, ri_metric, ri_rs_hfx%regularization_RI, .FALSE.)

   END SUBROUTINE read_hfx_ri_rs_section_and_first_geometry

! **************************************************************************************************
!> \brief AO basis ϕ_μ of the HFX (the AUX_FIT basis with ADMM) and the RI basis functions
!>        from which AUTO_RI contracts the RI basis φ_P (create_auto_ri_reference_pool), for
!>        every element; ri_rs gets them with the ranks and the output unit
!> \param qs_env basis sets of the elements and ranks
!> \param ri_metric RI metric erfc(ω_RI r)/r
!> \param ri_rs_hfx RI-RS HFX data; basis_set_AO, basis_set_RI and ri_rs on exit
! **************************************************************************************************
   SUBROUTINE ao_basis_and_ri_reference_basis(qs_env, ri_metric, ri_rs_hfx)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(coulomb_operator_type), INTENT(IN)            :: ri_metric
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx

      CHARACTER(LEN=7)                                   :: ao_basis_type
      INTEGER                                            :: ikind, nkind, unit_nr
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_ao
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL get_qs_env(qs_env, qs_kind_set=qs_kind_set, para_env=para_env, nkind=nkind)
      CALL ao_basis_overlap_and_neighbor_list(qs_env, ao_basis_type, matrix_s, sab_ao)
      unit_nr = cp_logger_get_default_io_unit(cp_get_default_logger())
      CALL create_auto_ri_reference_pool(qs_env, TRIM(ao_basis_type), ri_rs_hfx%auto_ri, &
                                         ri_metric, para_env, unit_nr)
      ALLOCATE (ri_rs_hfx%basis_set_AO(nkind), ri_rs_hfx%basis_set_RI(nkind))
      CALL basis_set_list_setup(ri_rs_hfx%basis_set_AO, TRIM(ao_basis_type), qs_kind_set)
      CALL basis_set_list_setup(ri_rs_hfx%basis_set_RI, "RI_AUX", qs_kind_set)
      ! radii of the RI basis functions for the screening of the metric and three-centre integrals
      DO ikind = 1, nkind
         CALL init_interaction_radii_orb_basis(ri_rs_hfx%basis_set_RI(ikind)%gto_basis_set, &
                                               ri_rs_hfx%eps_filter)
      END DO
      CALL ri_rs_set_basis_and_parallel_environment(ri_rs_hfx%ri_rs, para_env, unit_nr, &
                                                    ri_rs_hfx%basis_set_AO, &
                                                    ri_rs_hfx%basis_set_RI, ri_metric, .TRUE.)

   END SUBROUTINE ao_basis_and_ri_reference_basis

! **************************************************************************************************
!> \brief Full N1 x N2 x N3 k mesh of the SCF and the Γ-centred q mesh of the same size, with the
!>        k point k on the rank MODULO(k-1, ranks), the blocks of the matrices X_μν(R) of the SCF
!>        with their weights (image_blocks_and_supercell_weights) and the overlap at the owned k
!>        points,
!>
!>          S_μν(k) = Σ_R e^{ik·R} S_μν(R)
!>
!> \param qs_env k points of the SCF, overlap matrix S_μν(R) and neighbour lists
!> \param rho_ao density matrix P_μν(R), indexed (spin, image), for the blocks of X_μν(R)
!> \param ri_rs_hfx RI-RS HFX data; kpoints, qpoints, k_counts, n_ao, the blocks and overlap_k on
!>        exit
! **************************************************************************************************
   SUBROUTINE full_k_mesh_and_overlap_at_k_points(qs_env, rho_ao, ri_rs_hfx)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:, :), INTENT(IN)    :: rho_ao
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx

      CHARACTER(LEN=7)                                   :: ao_basis_type
      INTEGER                                            :: i_rank, ikp, n_ao
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_type), POINTER                         :: kpoints_scf
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_ao, sab_images

      CALL get_qs_env(qs_env, kpoints=kpoints_scf, dft_control=dft_control)
      CALL ao_basis_overlap_and_neighbor_list(qs_env, ao_basis_type, matrix_s, sab_ao)
      para_env => ri_rs_hfx%ri_rs%para_env
      CALL full_k_mesh_of_scf(kpoints_scf, ri_rs_hfx%kpoints)
      ! q = k - k' runs over the Γ-centred mesh also when the k mesh is shifted
      CALL full_k_mesh_of_scf(kpoints_scf, ri_rs_hfx%qpoints, gamma_centred=.TRUE.)
      ALLOCATE (ri_rs_hfx%k_counts(0:para_env%num_pe - 1), SOURCE=0)
      DO ikp = 1, ri_rs_hfx%kpoints%nkp
         i_rank = MODULO(ikp - 1, para_env%num_pe)
         ri_rs_hfx%k_counts(i_rank) = ri_rs_hfx%k_counts(i_rank) + 1
      END DO
      n_ao = SUM(ri_rs_hfx%ri_rs%sizes_AO)
      ri_rs_hfx%n_ao = n_ao
      ! P_μν(R) and K_μν(R) have the blocks of the neighbour list of the k-point images, which
      ! reaches INTERACTION_POTENTIAL%CUTOFF_RADIUS beyond the AO overlap; with ADMM sab_aux_fit
      ! does
      IF (dft_control%do_admm) THEN
         sab_images => sab_ao
      ELSE
         CALL get_kpoint_info(kpoints_scf, sab_nl=sab_images)
      END IF
      CALL image_blocks_and_supercell_weights(kpoints_scf, sab_images, ri_rs_hfx, rho_ao(1, :))
      ALLOCATE (ri_rs_hfx%overlap_k(n_ao, n_ao, ri_rs_hfx%k_counts(para_env%mepos)))
      CALL transform_bloch_images(ri_rs_hfx, matrix_s(1, :), .FALSE., to_k=ri_rs_hfx%overlap_k)

   END SUBROUTINE full_k_mesh_and_overlap_at_k_points

! **************************************************************************************************
!> \brief AUTO_RI basis φ_P of the geometry. First geometry of a run without RESTART_FILE_NAME:
!>        fitted to the products of the natural orbitals of the density matrix P_μν(k) on the
!>        full k mesh (natural_orbitals_on_full_mesh), where the orbitals of the electrons of
!>        every spin count as occupied and the others as empty. Later geometries: the
!>        contraction of the first geometry, so that all energies belong to one energy surface.
!> \param qs_env electrons of every spin and BLACS environment
!> \param rho_ao density matrix P_μν(R), indexed (spin, image)
!> \param ri_rs_hfx full k mesh, S_μν(k), RI-RS setup and the AUTO_RI basis, set here
! **************************************************************************************************
   SUBROUTINE auto_ri_basis_from_natural_orbitals_or_first_geometry(qs_env, rho_ao, ri_rs_hfx)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:, :), INTENT(IN)    :: rho_ao
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx

      COMPLEX(KIND=dp), ALLOCATABLE                      :: P_k(:, :, :, :)
      INTEGER                                            :: ikp, ispin, n_ao, nelectron, nspins, &
                                                            unit_nr
      INTEGER, ALLOCATABLE                               :: n_occ(:)
      REAL(KIND=dp)                                      :: maxocc
      REAL(KIND=dp), ALLOCATABLE                         :: chemical_potential(:), &
                                                            eigenval_kp(:, :, :)
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_cfm_type), ALLOCATABLE                     :: mo_coeff_kp(:, :)
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos

      IF (ri_rs_hfx%ri_rs%use_auto_ri_of_first_geometry) THEN
         CALL auto_ri_basis_of_first_geometry(ri_rs_hfx%auto_ri, ri_rs_hfx%ri_rs)
         RETURN
      END IF

      unit_nr = ri_rs_hfx%ri_rs%unit_nr
      IF (unit_nr > 0) WRITE (unit_nr, '(T2,A)') &
         "AUTO_RI| RI basis from the natural orbitals of the density matrix"
      CALL get_qs_env(qs_env, blacs_env=blacs_env, mos=mos)
      nspins = ri_rs_hfx%nspins
      n_ao = ri_rs_hfx%n_ao
      ! occupied: the natural orbitals of the electrons of the spin, the same number on all ranks
      ALLOCATE (n_occ(nspins), chemical_potential(nspins))
      chemical_potential(:) = 0.0_dp
      DO ispin = 1, nspins
         CALL get_mo_set(mos(ispin), nelectron=nelectron, maxocc=maxocc)
         n_occ(ispin) = MIN(NINT(REAL(nelectron, dp)/maxocc), n_ao - 1)
      END DO
      CALL density_matrix_at_k_points(ri_rs_hfx, rho_ao, P_k)
      CALL natural_orbitals_on_full_mesh(ri_rs_hfx, P_k, n_occ, blacs_env, mo_coeff_kp, eigenval_kp)
      CALL generate_auto_ri_basis(qs_env, ri_rs_hfx%auto_ri, ri_rs_hfx%ri_rs, .TRUE., n_occ, n_ao, &
                                  mo_coeff_kp=mo_coeff_kp, eigenval_kp=eigenval_kp, &
                                  kpoints=ri_rs_hfx%kpoints, kT=0.0_dp, &
                                  chemical_potential=chemical_potential)
      DO ispin = 1, nspins
         DO ikp = 1, ri_rs_hfx%kpoints%nkp
            CALL cp_cfm_release(mo_coeff_kp(ikp, ispin))
         END DO
      END DO

   END SUBROUTINE auto_ri_basis_from_natural_orbitals_or_first_geometry

! **************************************************************************************************
!> \brief RI-RS grid points r_l and fit coefficients Z_lP(q) of the owned q points
!>        (ri_rs_kp_create), which expand the products of AOs in the RI basis functions φ_P,
!>
!>          ϕ_μ(k,r) ϕ_ν*(k-q,r) ≈ Σ_l ϕ_μ(k,r_l) ϕ_ν*(k-q,r_l) Σ_P Z_lP(q) φ_P(q,r),
!>
!>        and the RI metric M_PQ(R) = (φ_P 0|erfc(ω_RI r)/r|φ_Q R) of all cells R for M_PQ(q)
!> \param qs_env cell, atoms and BLACS environment
!> \param ri_rs_hfx RI-RS HFX data; ri_matrix_struct and ri_rs_kp on exit
! **************************************************************************************************
   SUBROUTINE ri_rs_grid_and_fit_coefficients(qs_env, ri_rs_hfx)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx

      INTEGER                                            :: n_RI
      INTEGER, ALLOCATABLE                               :: ao_image_cells(:, :)
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env

      CALL get_qs_env(qs_env, blacs_env=blacs_env)
      n_RI = SUM(ri_rs_hfx%auto_ri%sizes_opt_RI)
      CALL cp_fm_struct_create(ri_rs_hfx%ri_matrix_struct, context=blacs_env, nrow_global=n_RI, &
                               ncol_global=n_RI, para_env=ri_rs_hfx%ri_rs%para_env)
      CALL cells_of_ao_images(ri_rs_hfx%basis_set_AO, ri_rs_hfx%ri_rs%cell, &
                              ri_rs_hfx%ri_rs%ao_radius_factor*ri_rs_hfx%eps_filter, &
                              ao_image_cells)
      CALL ri_rs_kp_create(ri_rs_hfx%ri_rs_kp, ri_rs_hfx%ri_rs, ri_rs_hfx%kpoints, &
                           ri_rs_hfx%kpoints%nkp, ri_rs_hfx%auto_ri, ao_image_cells, &
                           ri_rs_hfx%ri_matrix_struct, ri_rs_hfx%eps_filter, &
                           ri_rs_hfx%regularization_RI, ri_rs_hfx%ri_rs%forces_in_run, &
                           qpoints=ri_rs_hfx%qpoints)
      CALL ri_2c_integrals_of_all_cells(ri_rs_hfx%ri_rs_kp%metric_lattice, &
                                        ri_rs_hfx%ri_rs_kp%metric_lattice_cells, &
                                        ri_rs_hfx%ri_rs%ri_metric, 0.0_dp, qs_env, &
                                        ri_rs_hfx%ri_rs%basis_set_RI, &
                                        ri_rs_hfx%ri_matrix_struct, ri_rs_hfx%auto_ri)

   END SUBROUTINE ri_rs_grid_and_fit_coefficients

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
                                                            nkp, nkp_local, nspins
      REAL(KIND=dp), ALLOCATABLE                         :: occupation(:), s_eigenvalues(:)
      TYPE(cp_cfm_type)                                  :: cfm_not_on_this_rank, mo_local
      TYPE(cp_fm_struct_type), POINTER                   :: layout, mo_struct
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      para_env => ri_rs_hfx%ri_rs%para_env
      n_ao = ri_rs_hfx%n_ao
      nkp = ri_rs_hfx%kpoints%nkp
      nkp_local = ri_rs_hfx%k_counts(para_env%mepos)
      nspins = ri_rs_hfx%nspins
      ALLOCATE (eigenval_kp(n_ao, nkp, nspins))
      DO ispin = 1, nspins
         eigenval_kp(:, :, ispin) = MERGE(-1.0_dp, 1.0_dp, &
                                          SPREAD([(i, i=1, n_ao)], 2, nkp) <= n_occ(ispin))
      END DO

      ! every rank first computes the orbitals of its own k points, all ranks at the same time,
      ! and then sends them to the distributed matrices
      ALLOCATE (C_local(n_ao, n_ao, nkp_local, nspins))
      layout => cp_cfm_local_diag_layout(ri_rs_hfx%ao_local)
      !$OMP PARALLEL DEFAULT(NONE) IF(nkp_local > 1 .AND. .NOT. ASSOCIATED(layout)) &
      !$OMP NUM_THREADS(MAX(1, MIN(nkp_local, omp_get_max_threads()))) SHARED(layout) &
      !$OMP SHARED(ri_rs_hfx, n_ao, nkp_local, nspins, P_k, C_local) &
      !$OMP PRIVATE(S_half, S_minus_half, U, work, occupation, s_eigenvalues, i, ispin)
      ALLOCATE (S_half(n_ao, n_ao), S_minus_half(n_ao, n_ao), U(n_ao, n_ao), work(n_ao, n_ao), &
                occupation(n_ao), s_eigenvalues(n_ao))
      !$OMP DO SCHEDULE(STATIC)
      DO ikp_local = 1, nkp_local
         work(:, :) = ri_rs_hfx%overlap_k(:, :, ikp_local)
         CALL cp_cfm_heevd_array(work, U, s_eigenvalues, layout)
         s_eigenvalues(:) = SQRT(s_eigenvalues)
         DO i = 1, n_ao
            work(:, i) = U(:, i)*s_eigenvalues(i)
         END DO
         CALL gemm_square(work, 'N', U, 'C', S_half)
         DO i = 1, n_ao
            work(:, i) = U(:, i)*(1.0_dp/s_eigenvalues(i))
         END DO
         CALL gemm_square(work, 'N', U, 'C', S_minus_half)
         DO ispin = 1, nspins
            CALL gemm_square(P_k(:, :, ikp_local, ispin), 'N', S_half, 'N', U)
            CALL gemm_square(S_half, 'N', U, 'N', work)
            CALL cp_cfm_heevd_array(work, U, occupation, layout)
            ! Pack the eigenvectors in descending occupation order for GEMM.
            work(:, :) = U(:, n_ao:1:-1)
            CALL gemm_square(S_minus_half, 'N', work, 'N', C_local(:, :, ikp_local, ispin))
         END DO
      END DO
      !$OMP END DO
      DEALLOCATE (S_half, S_minus_half, U, work, occupation, s_eigenvalues)
      !$OMP END PARALLEL

      ! every rank alone holds the orbitals of its own k points
      CALL cp_cfm_create(mo_local, ri_rs_hfx%ao_local)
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
      DEALLOCATE (C_local)

      CALL timestop(handle)

   END SUBROUTINE natural_orbitals_on_full_mesh

! **************************************************************************************************
!> \brief Cells R of the AO images ϕ_μ(r - R) that reach the grid points of the cell R = 0: the
!>        cells nearer than the radius at which the most diffuse AO drops below eps
!>
!>        The distance between a point h(R + u) of cell R and a point h u' of cell R = 0 (fractional
!>        u, u' in [0,1)³) has two lower bounds that hold for skewed cells:
!>          the spacing of the lattice planes i,  (|R_i| - 1) / |(h⁻¹)_i|,
!>          the triangle inequality,              |h R| - max_{d ∈ {±1}³} |h d|.
!>        A cell is kept when both bounds are below the radius.
!>
!> \param basis_set_AO AO basis sets of the kinds
!> \param cell cell with the vectors a_i as columns of hmat and the reciprocal rows of h_inv
!> \param eps threshold of the AO values
!> \param ao_image_cells cells R, indexed (1:3, image)
! **************************************************************************************************
   SUBROUTINE cells_of_ao_images(basis_set_AO, cell, eps, ao_image_cells)
      TYPE(gto_basis_set_p_type), DIMENSION(:), POINTER  :: basis_set_AO
      TYPE(cell_type), POINTER                           :: cell
      REAL(KIND=dp), INTENT(IN)                          :: eps
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: ao_image_cells(:, :)

      INTEGER                                            :: i1, i2, i3, idir, ikind, n_cells
      INTEGER, ALLOCATABLE                               :: cells(:, :)
      INTEGER, DIMENSION(3)                              :: cell_R, n_max
      REAL(KIND=dp)                                      :: alpha_min, cell_diameter, radius

      alpha_min = HUGE(1.0_dp)
      DO ikind = 1, SIZE(basis_set_AO)
         alpha_min = MIN(alpha_min, min_screening_exponent(basis_set_AO(ikind)%gto_basis_set%zet))
      END DO
      radius = SQRT(-LOG(eps)/alpha_min)
      ! bound of the lattice planes: |R_i| <= radius |(h⁻¹)_i| + 1
      DO idir = 1, 3
         n_max(idir) = 0
         IF (cell%perd(idir) == 1) n_max(idir) = CEILING(radius*NORM2(cell%h_inv(idir, :))) + 1
      END DO
      cell_diameter = 0.0_dp
      DO i1 = -1, 1, 2
         DO i2 = -1, 1, 2
            DO i3 = -1, 1, 2
               cell_diameter = MAX(cell_diameter, NORM2(MATMUL(cell%hmat, REAL([i1, i2, i3], dp))))
            END DO
         END DO
      END DO
      ALLOCATE (cells(3, PRODUCT(2*n_max + 1)))
      n_cells = 0
      DO i1 = -n_max(1), n_max(1)
         DO i2 = -n_max(2), n_max(2)
            DO i3 = -n_max(3), n_max(3)
               cell_R(:) = [i1, i2, i3]
               IF (NORM2(MATMUL(cell%hmat, REAL(cell_R, dp))) - cell_diameter > radius) CYCLE
               n_cells = n_cells + 1
               cells(:, n_cells) = cell_R
            END DO
         END DO
      END DO
      ALLOCATE (ao_image_cells(3, n_cells), SOURCE=cells(:, 1:n_cells))
      DEALLOCATE (cells)

   END SUBROUTINE cells_of_ao_images

! **************************************************************************************************
!> \brief Transform the SCF image blocks to dense Bloch matrices, or add the inverse
!>        transform to the same blocks. Each rank owns complete atom pairs in real
!>        space and every num_pe-th k point in reciprocal space. Process a bounded
!>        round of k points at a time, in the same order in both directions.
!> \param ri_rs_hfx AO sizes, image cells and supercell weights
!> \param images distributed matrices on the SCF neighbour list
!> \param periodic_images use Born-von Karman weights for density and HFX, unit weights for overlap
!> \param to_k receive the Bloch matrices at the owned k points
!> \param from_k add these Bloch matrices to the images by inverse transformation
!> \param xkp optional band k points for the forward transform
! **************************************************************************************************
   SUBROUTINE transform_bloch_images(ri_rs_hfx, images, periodic_images, to_k, from_k, xkp)
      TYPE(hfx_ri_rs_kp_type), POINTER                   :: ri_rs_hfx
      TYPE(dbcsr_p_type), INTENT(IN)                     :: images(:)
      LOGICAL, INTENT(IN)                                :: periodic_images
      COMPLEX(KIND=dp), OPTIONAL, INTENT(OUT)            :: to_k(:, :, :)
      COMPLEX(KIND=dp), OPTIONAL, INTENT(IN)             :: from_k(:, :, :)
      REAL(KIND=dp), OPTIONAL, TARGET, INTENT(IN)        :: xkp(:, :)

      COMPLEX(KIND=dp), ALLOCATABLE, TARGET              :: local(:), by_rank(:, :)
      COMPLEX(KIND=dp), POINTER                          :: local_k(:, :, :), all_k(:, :, :)
      INTEGER :: handle, i, first_k, last_k, first_local, n_local, n_owned, n_local_max, &
                 n_ao, n_rank, n_workers, nk, width, ipair
      INTEGER, ALLOCATABLE                               :: blocks(:), first(:), offset(:), &
                                                            slot(:)
      LOGICAL                                            :: inverse
      REAL(KIND=dp), POINTER                             :: k_points(:, :)
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CPASSERT(PRESENT(to_k) .NEQV. PRESENT(from_k))
      inverse = PRESENT(from_k)
      IF (inverse) THEN
         CALL timeset('add_images_of_bloch_matrices', handle)
      ELSE
         CALL timeset('bloch_matrices_of_images', handle)
      END IF
      para_env => ri_rs_hfx%ri_rs%para_env
      n_rank = para_env%num_pe
      n_ao = ri_rs_hfx%n_ao
      k_points => ri_rs_hfx%kpoints%xkp(:, 1:ri_rs_hfx%kpoints%nkp)
      IF (PRESENT(xkp)) k_points => xkp
      nk = SIZE(k_points, 2)
      n_local_max = (nk + n_rank - 1)/n_rank
      n_owned = (nk + n_rank - 1 - para_env%mepos)/n_rank
      IF (inverse) THEN
         CPASSERT(SIZE(from_k, 3) == n_owned)
      ELSE
         CPASSERT(SIZE(to_k, 3) == n_owned)
      END IF

      ALLOCATE (offset(0:ri_rs_hfx%ri_rs%n_atom))
      offset(0) = 0
      DO i = 1, ri_rs_hfx%ri_rs%n_atom
         offset(i) = offset(i - 1) + ri_rs_hfx%ri_rs%sizes_AO(i)
      END DO
      CALL image_blocks_by_atom_pair(ri_rs_hfx, periodic_images, blocks, first)
      width = MAX(1, INT(bloch_batch_bytes/(complex_bytes*REAL(n_ao, dp)**2*n_rank)))
      DO first_local = 1, n_local_max, width
         n_local = MIN(width, n_local_max - first_local + 1)
         first_k = (first_local - 1)*n_rank + 1
         last_k = MIN(nk, first_k + n_local*n_rank - 1)
         ! MPI stores the cyclic k mesh in contiguous rank blocks, padding the last round.
         ALLOCATE (local(n_ao*n_ao*n_local), by_rank(n_ao*n_ao*n_local, n_rank))
         local_k(1:n_ao, 1:n_ao, first_local:first_local + n_local - 1) => local
         all_k(1:n_ao, 1:n_ao, 1:n_local*n_rank) => by_rank
         ALLOCATE (slot(last_k - first_k + 1))
         DO i = 1, SIZE(slot)
            slot(i) = MODULO(i - 1, n_rank)*n_local + (i - 1)/n_rank + 1
         END DO
         IF (inverse) THEN
            local(:) = z_zero
            DO i = first_local, MIN(first_local + n_local - 1, n_owned)
               local_k(:, :, i) = from_k(:, :, i)
            END DO
            CALL para_env%allgather(local, by_rank)
         ELSE
            by_rank(:, :) = z_zero
         END IF
         n_workers = image_transform_threads(ri_rs_hfx, first, SIZE(slot))
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) IF(n_workers > 1) NUM_THREADS(n_workers) &
         !$OMP SHARED(first, blocks, k_points, first_k, last_k, all_k, slot)
         DO ipair = 1, SIZE(first) - 1
            CALL transform_pair(blocks(first(ipair):first(ipair + 1) - 1), &
                                k_points(:, first_k:last_k), slot, all_k)
         END DO
         !$OMP END PARALLEL DO
         IF (.NOT. inverse) THEN
            CALL para_env%sum_scatter(by_rank, local, [(SIZE(local), i=1, n_rank)])
            DO i = first_local, MIN(first_local + n_local - 1, n_owned)
               to_k(:, :, i) = local_k(:, :, i)
            END DO
         END IF
         DEALLOCATE (local, by_rank, slot)
      END DO
      CALL timestop(handle)

   CONTAINS

! **************************************************************************************************
!> \brief One atom pair owns both its AO block and the conjugate transpose.
!> \param indices nonzero image blocks of this pair in their original order
!> \param points k points of this round in mesh order
!> \param slots position of each point in the MPI buffer
!> \param matrices dense Bloch matrices in rank order
! **************************************************************************************************
      RECURSIVE SUBROUTINE transform_pair(indices, points, slots, matrices)
         INTEGER, INTENT(IN)                                :: indices(:)
         REAL(KIND=dp), INTENT(IN)                          :: points(:, :)
         INTEGER, INTENT(IN)                                :: slots(:)
         COMPLEX(KIND=dp), INTENT(INOUT)                    :: matrices(:, :, :)

         INTEGER                                            :: c1, c2, col, ib, iblock, ik, j, k, n, &
                                                               n_blocks, nb, npts, r1, r2, row
         LOGICAL                                            :: found
         REAL(KIND=dp)                                      :: weight
         REAL(KIND=dp), ALLOCATABLE                         :: cosine(:, :), dense(:, :), &
                                                               imag_k(:, :), real_k(:, :), &
                                                               sine(:, :)
         REAL(KIND=dp), POINTER                             :: block(:, :)

         row = ri_rs_hfx%image_blocks(2, indices(1))
         col = ri_rs_hfx%image_blocks(3, indices(1))
         r1 = offset(row - 1) + 1
         r2 = offset(row)
         c1 = offset(col - 1) + 1
         c2 = offset(col)
         n = (r2 - r1 + 1)*(c2 - c1 + 1)
         npts = SIZE(slots)
         ALLOCATE (real_k(n, npts), imag_k(n, npts))
         IF (inverse) THEN
            DO ik = 1, npts
               k = slots(ik)
               real_k(:, ik) = RESHAPE(REAL(matrices(r1:r2, c1:c2, k), dp), [n])
               imag_k(:, ik) = RESHAPE(AIMAG(matrices(r1:r2, c1:c2, k)), [n])
            END DO
         ELSE
            real_k(:, :) = 0.0_dp
            imag_k(:, :) = 0.0_dp
         END IF
         n_blocks = MAX(1, INT(bloch_batch_bytes/(real_bytes*REAL(n, dp))))
         DO ib = 1, SIZE(indices), n_blocks
            nb = MIN(n_blocks, SIZE(indices) - ib + 1)
            ALLOCATE (dense(n, nb))
            CALL cos_sin_of_k_dot_R(ri_rs_hfx%block_cells(:, indices(ib:ib + nb - 1)), points, cosine, sine)
            IF (inverse) THEN
               ! X(R) += w_R/N_k sum_k [Re X(k) cos(kR) + Im X(k) sin(kR)].
               CALL dgemm('N', 'T', n, nb, npts, 1.0_dp/REAL(nk, dp), real_k, n, cosine, nb, 0.0_dp, dense, n)
               CALL dgemm('N', 'T', n, nb, npts, 1.0_dp/REAL(nk, dp), imag_k, n, sine, nb, 1.0_dp, dense, n)
            END IF
            DO j = 1, nb
               iblock = indices(ib + j - 1)
               weight = 1.0_dp
               IF (periodic_images) weight = ri_rs_hfx%supercell_weights(iblock)
               CALL dbcsr_get_block_p(matrix=images(ri_rs_hfx%image_blocks(1, iblock))%matrix, &
                                      row=row, col=col, block=block, found=found)
               IF (.NOT. found) THEN
                  ! S(R) has no block beyond the AO overlap.
                  CPASSERT(.NOT. periodic_images)
                  IF (.NOT. inverse) dense(:, j) = 0.0_dp
               ELSE IF (inverse) THEN
                  block(:, :) = block + weight*RESHAPE(dense(:, j), SHAPE(block))
               ELSE
                  dense(:, j) = weight*RESHAPE(block, [n])
               END IF
            END DO
            IF (.NOT. inverse) THEN
               ! X(k) = sum_R w_R exp(ikR) X(R).
               CALL dgemm('N', 'N', n, npts, nb, 1.0_dp, dense, n, cosine, nb, 1.0_dp, real_k, n)
               CALL dgemm('N', 'N', n, npts, nb, 1.0_dp, dense, n, sine, nb, 1.0_dp, imag_k, n)
            END IF
            DEALLOCATE (dense, cosine, sine)
         END DO
         IF (inverse) RETURN
         DO ik = 1, npts
            k = slots(ik)
            matrices(r1:r2, c1:c2, k) = RESHAPE(CMPLX(real_k(:, ik), imag_k(:, ik), dp), [r2 - r1 + 1, c2 - c1 + 1])
            IF (row /= col) matrices(c1:c2, r1:r2, k) = CONJG(TRANSPOSE(matrices(r1:r2, c1:c2, k)))
         END DO
      END SUBROUTINE transform_pair

   END SUBROUTINE transform_bloch_images

! **************************************************************************************************
!> \brief Select the image blocks once for all rounds. Blocks are sorted by atom pair.
!> \param ri_rs_hfx image blocks and weights
!> \param periodic_images omit zero-weight images of the Born-von Karman supercell
!> \param blocks selected image indices
!> \param first start of each pair followed by the end plus one
! **************************************************************************************************
   SUBROUTINE image_blocks_by_atom_pair(ri_rs_hfx, periodic_images, blocks, first)
      TYPE(hfx_ri_rs_kp_type), INTENT(IN) :: ri_rs_hfx
      LOGICAL, INTENT(IN) :: periodic_images
      INTEGER, ALLOCATABLE, INTENT(OUT) :: blocks(:), first(:)

      INTEGER :: i, ib, n, n_pairs, previous(2)
      INTEGER, ALLOCATABLE :: start(:)

      n = SIZE(ri_rs_hfx%image_blocks, 2)
      ALLOCATE (blocks(n), start(n + 1))
      n_pairs = 0
      previous = 0
      i = 0
      DO ib = 1, n
         IF (periodic_images .AND. ri_rs_hfx%supercell_weights(ib) == 0.0_dp) CYCLE
         i = i + 1
         blocks(i) = ib
         IF (ALL(ri_rs_hfx%image_blocks(2:3, ib) == previous)) CYCLE
         previous = ri_rs_hfx%image_blocks(2:3, ib)
         n_pairs = n_pairs + 1
         start(n_pairs) = i
      END DO
      start(n_pairs + 1) = i + 1
      ALLOCATE (first, SOURCE=start(:n_pairs + 1))
   END SUBROUTINE image_blocks_by_atom_pair

! **************************************************************************************************
!> \brief Limit concurrent image and phase panels to the Bloch transform budget.
!> \param ri_rs_hfx AO blocks
!> \param first start of each pair in the list of selected blocks
!> \param nk number of k points in this round
!> \return number of independent atom pairs to process at once
! **************************************************************************************************
   FUNCTION image_transform_threads(ri_rs_hfx, first, nk) RESULT(n_threads)
      TYPE(hfx_ri_rs_kp_type), INTENT(IN)                :: ri_rs_hfx
      INTEGER, INTENT(IN)                                :: first(:), nk
      INTEGER                                            :: n_threads

      INTEGER                                            :: n_images, n_pairs
      REAL(KIND=dp)                                      :: bytes

      n_pairs = SIZE(first) - 1
      n_images = MAX(1, MAXVAL(first(2:) - first(:n_pairs)))
      bytes = real_bytes*n_images*(REAL(MAXVAL(ri_rs_hfx%ri_rs%sizes_AO), dp)**2 + 3.0_dp*nk)
      n_threads = MAX(1, MIN(n_pairs, INT(bloch_batch_bytes/bytes)))
!$    n_threads = MIN(n_threads, omp_get_max_threads())
   END FUNCTION image_transform_threads

! **************************************************************************************************
!> \brief cos(2π k·R') and sin(2π k·R') of the cells R' of image blocks and k points
!> \param cells cells R' in units of the cell vectors, indexed (1:3, block)
!> \param k_points k points in units of the reciprocal cell vectors, indexed (1:3, k)
!> \param cos_phase cos(2π k·R'), indexed (block, k)
!> \param sin_phase sin(2π k·R'), indexed (block, k)
! **************************************************************************************************
   SUBROUTINE cos_sin_of_k_dot_R(cells, k_points, cos_phase, sin_phase)
      REAL(KIND=dp), INTENT(IN)                          :: cells(:, :), k_points(:, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: cos_phase(:, :), sin_phase(:, :)

      REAL(KIND=dp), ALLOCATABLE                         :: angle(:, :)

      ALLOCATE (angle, SOURCE=twopi*MATMUL(TRANSPOSE(cells), k_points))
      ALLOCATE (cos_phase, SOURCE=COS(angle))
      ALLOCATE (sin_phase, SOURCE=SIN(angle))
      DEALLOCATE (angle)

   END SUBROUTINE cos_sin_of_k_dot_R

! **************************************************************************************************
!> \brief AO basis of the HFX, its overlap images S(R) and the neighbour list of S(R): the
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
!>        HFX matrix) are periodic over the Born-von Karman supercell: of the images of one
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
                      "the SCF neighbour list, so their density matrix and HFX matrix "// &
                      "elements are left out of the HFX energy and the Fock matrix. "// &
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

END MODULE hfx_ri_rs_kp
