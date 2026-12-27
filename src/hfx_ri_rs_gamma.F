!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Hartree-Fock exchange with the real-space resolution of the identity (RI-RS) without
!>        k-points: molecules and periodic cells at the Γ-point (DFT%XC%HF%RI_RS)
! **************************************************************************************************
MODULE hfx_ri_rs_gamma
   USE auto_ri_basis_optimization,      ONLY: generate_auto_ri_basis
   USE auto_ri_integrals,               ONLY: optimized_M_regularization
   USE cell_types,                      ONLY: cell_type
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_add, dbcsr_complete_redistribute, dbcsr_copy, dbcsr_create, dbcsr_distribution_type, &
        dbcsr_get_info, dbcsr_get_occupation, dbcsr_p_type, dbcsr_release, dbcsr_set, dbcsr_type, &
        dbcsr_type_no_symmetry
   USE cp_dbcsr_contrib,                ONLY: dbcsr_dot
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm
   USE cp_fm_diag,                      ONLY: cp_fm_geeig
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_release,&
                                              cp_fm_type
   USE cp_log_handling,                 ONLY: cp_logger_get_default_io_unit
   USE gw_utils_fm,                     ONLY: fm_regularized_metric_inverse
   USE hfx_ri_rs_common,                ONLY: ao_basis_overlap,&
                                              check_auto_ri_rebuild,&
                                              prepare_auto_ri_fit,&
                                              read_hfx_ri_rs_input,&
                                              setup_hfx_ri_rs_basis
   USE hfx_ri_rs_types,                 ONLY: hfx_ri_rs_gamma_release,&
                                              hfx_ri_rs_gamma_type
   USE hfx_types,                       ONLY: hfx_type
   USE input_section_types,             ONLY: section_vals_type,&
                                              section_vals_val_get
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: default_path_length,&
                                              dp,&
                                              int_8
   USE kpoint_types,                    ONLY: kpoint_type
   USE machine,                         ONLY: m_walltime
   USE message_passing,                 ONLY: mp_para_env_type
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE particle_types,                  ONLY: particle_type
   USE physcon,                         ONLY: angstrom
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE ri_rs_api,                       ONLY: &
        add_exchange_of_steep_products, add_madelung_exchange_term, &
        build_ri_rs_grid_and_Z_lP_gamma, bytes_per_GB, choose_grid_block_batches, &
        create_ao_matrix_in_phi_layout, create_ao_matrix_without_symmetry, &
        density_matrix_of_steep_products, diffuse_parts_of_orbitals, &
        exchange_interaction_in_ri_basis, exchange_matrix_gamma, fit_steep_products, &
        grid_and_auto_ri_from_first_geometry, interaction_of_steep_products, read_ri_rs_input, &
        real_bytes, ri_2c_matrix_gamma, ri_rs_first_geometry_type, set_ri_rs_gamma_ri_metric, &
        split_ao_basis_and_create_auxiliary_functions, store_grid_and_auto_ri_of_first_geometry
   USE ri_rs_types,                     ONLY: interaction_on_grid_release
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'hfx_ri_rs_gamma'

   PUBLIC :: hfx_ri_rs_gamma_update_ks, hfx_ri_rs_gamma_release_interaction

   ! Defaults of TIKHONOV and REGULARIZATION_RI (ε of the smooth inverse of the RI metric)
   REAL(KIND=dp), PARAMETER, PRIVATE :: default_tikhonov = 1.0E-8_dp, &
                                        default_regularization_ri = 1.0E-6_dp

CONTAINS

! **************************************************************************************************
!> \brief Adds the RI-RS HFX matrix K^σ = −α s ϕᵀ [(ϕ P^σ ϕᵀ) ∘ (Z M⁺ V M⁺ Zᵀ)] ϕ + α s m S P^σ S
!>        to the Kohn-Sham matrix and E_x = ½ Σ_σ Tr[P^σ K^σ] to ehfx (Γ-point or molecule).
!>        With SEPARATE_CORE_VALENCE_BASIS, ϕ in the first term is the diffuse part of the atomic
!>        orbitals; ri_rs_steep_products adds the exchange of all products with a steep part.
!> \param qs_env cell, atoms, basis sets and the overlap matrix S_µν
!> \param ri_rs_hfx RI-RS HFX data of the current geometry
!> \param ri_rs_section DFT%XC%HF%RI_RS input section
!> \param first_geometry RI-RS grid and AUTO_RI basis of the first geometry of the run
!> \param ks_matrix Kohn-Sham matrix, indexed (spin, 1); K^σ is added
!> \param rho_ao density matrix P^σ, indexed (spin, 1)
!> \param ehfx HFX energy, E_x is added
!> \param geometry_did_change the atoms or the cell have moved since the last call
!> \param hf_fraction fraction α of the HFX
!> \param potential_parameter interaction v (HF%INTERACTION_POTENTIAL)
!> \param calculate_forces the build of the forces after the SCF, which keeps the AUTO_RI basis
! **************************************************************************************************
   SUBROUTINE hfx_ri_rs_gamma_update_ks(qs_env, ri_rs_hfx, ri_rs_section, first_geometry, ks_matrix, &
                                        rho_ao, ehfx, geometry_did_change, hf_fraction, &
                                        potential_parameter, calculate_forces)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_ri_rs_gamma_type), POINTER                :: ri_rs_hfx
      TYPE(section_vals_type), POINTER                   :: ri_rs_section
      TYPE(ri_rs_first_geometry_type), INTENT(INOUT)     :: first_geometry
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: ks_matrix, rho_ao
      REAL(KIND=dp), INTENT(INOUT)                       :: ehfx
      LOGICAL, INTENT(IN)                                :: geometry_did_change
      REAL(KIND=dp), INTENT(IN)                          :: hf_fraction
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential_parameter
      LOGICAL, INTENT(IN)                                :: calculate_forces

      CHARACTER(LEN=*), PARAMETER :: routineN = 'hfx_ri_rs_gamma_update_ks'

      INTEGER                                            :: handle, ispin, n_ks_builds, nspins, &
                                                            unit_nr
      LOGICAL                                            :: setup, steep_products
      REAL(KIND=dp)                                      :: alpha_s, e_spin, t_start
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s
      TYPE(dbcsr_type)                                   :: K_ks, K_upper, S_phi
      TYPE(dbcsr_type), DIMENSION(SIZE(rho_ao, 1))       :: K_phi, P_ee, P_phi, P_ve
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      ! 1. Once per geometry: RI basis, RI metric M and M⁺, RI-RS grid r_l, ϕ_µ(r_l), Z_lP,
      !    M⁺ and V M⁺, the G = 0 factor m = (a + b) ξ − κ and the panels of the grid
      setup = geometry_did_change .OR. .NOT. ASSOCIATED(ri_rs_hfx)
      ! the matrices for the forces are missing if only the energy was needed before
      IF (.NOT. setup .AND. calculate_forces) setup = .NOT. ri_rs_hfx%ri_rs%forces_in_run
      n_ks_builds = 0
      IF (.NOT. setup .AND. .NOT. calculate_forces) THEN
         n_ks_builds = ri_rs_hfx%n_ks_builds
         CALL check_auto_ri_rebuild(qs_env, ri_rs_hfx, first_geometry, setup)
      END IF
      IF (setup) THEN
         CALL setup_hfx_ri_rs_gamma(qs_env, ri_rs_hfx, ri_rs_section, first_geometry, rho_ao, &
                                    potential_parameter)
         ri_rs_hfx%n_ks_builds = n_ks_builds
      END IF

      ! α = 0: K^σ = 0 and E_x = 0
      IF (hf_fraction == 0.0_dp) THEN
         CALL timestop(handle)
         RETURN
      END IF

      t_start = m_walltime()
      para_env => ri_rs_hfx%ri_rs%para_env
      unit_nr = ri_rs_hfx%ri_rs%unit_nr
      nspins = SIZE(rho_ao, 1)
      ! α s: s = 1/2 for RKS with the density matrix of both spins, 1 for UKS
      alpha_s = hf_fraction*MERGE(0.5_dp, 1.0_dp, nspins == 1)

      ! 2. P^σ_µν without symmetry in the layout of ϕ_µ(r_l). All-electron basis sets: P^σ of the
      !    diffuse parts, and P^σ_νe and P^σ_ee' of the products with a steep part
      steep_products = ALLOCATED(ri_rs_hfx%steep%atoms)
      ! the exchange of the products with a steep part needs a symmetric density matrix
      IF (steep_products .AND. qs_env%run_rtp) THEN
         CPABORT("SEPARATE_CORE_VALENCE_BASIS in HF%RI_RS is not available for real-time propagation")
      END IF
      DO ispin = 1, nspins
         IF (steep_products) THEN
            CALL density_matrix_of_steep_products(ri_rs_hfx%ri_rs, ri_rs_hfx%steep, &
                                                  rho_ao(ispin, 1)%matrix, P_phi(ispin), &
                                                  P_ve(ispin), P_ee(ispin))
         ELSE
            CALL create_ao_matrix_in_phi_layout(ri_rs_hfx%ri_rs, P_phi(ispin), "P_phi", &
                                                rho_ao(ispin, 1)%matrix)
         END IF
      END DO

      ! 3. K^σ = −α s ϕᵀ [(ϕ P^σ ϕᵀ) ∘ (Z M⁺ V M⁺ Zᵀ)] ϕ ; Z M⁺ V M⁺ Zᵀ is kept for the next
      !    SCF steps if it fits into the memory
      CALL exchange_matrix_gamma(ri_rs_hfx%ri_rs, P_phi, ri_rs_hfx%matrix_M_inverse, &
                                 ri_rs_hfx%matrix_VM, K_phi, -alpha_s, &
                                 ri_rs_hfx%ri_rs%eps_filter, para_env, &
                                 interaction=ri_rs_hfx%interaction_on_grid)

      ! All-electron basis sets: K^σ and P^σ of all atomic orbitals, not only of the diffuse parts
      IF (steep_products) THEN
         DO ispin = 1, nspins
            CALL add_exchange_of_steep_products(ri_rs_hfx%ri_rs, ri_rs_hfx%steep, P_ve(ispin), &
                                                P_ee(ispin), -alpha_s, rho_ao(ispin, 1)%matrix, &
                                                K_phi(ispin))
            IF (ri_rs_hfx%madelung_scale /= 0.0_dp) THEN
               CALL dbcsr_release(P_phi(ispin))
               CALL create_ao_matrix_without_symmetry(rho_ao(ispin, 1)%matrix, P_phi(ispin))
            END IF
         END DO
      END IF

      ! 4. K^σ += α s m S P^σ S (G = 0 term, m = (a + b) ξ − κ), K^σ added to the Kohn-Sham
      !    matrix, E_x = ½ Σ_σ Tr[P^σ K^σ]
      IF (ri_rs_hfx%madelung_scale /= 0.0_dp) THEN
         CALL ao_basis_overlap(qs_env, matrix_s)
         IF (steep_products) THEN
            CALL create_ao_matrix_without_symmetry(matrix_s(1, 1)%matrix, S_phi)
         ELSE
            CALL create_ao_matrix_in_phi_layout(ri_rs_hfx%ri_rs, S_phi, "S_phi", matrix_s(1, 1)%matrix)
         END IF
      END IF
      ! K^σ is added only to the blocks (pairs of atoms) that the Kohn-Sham matrix has
      IF (ri_rs_hfx%n_ks_builds == 0) THEN
         IF (dbcsr_get_occupation(ks_matrix(1, 1)%matrix) < 1.0_dp) THEN
            CALL cp_warn(__LOCATION__, &
                         "The Kohn-Sham matrix has no blocks for some distant pairs of "// &
                         "atoms: their Hartree-Fock exchange is left out, the SCF may not "// &
                         "converge and the energy may be wrong. MIN_PAIR_LIST_RADIUS -1 in "// &
                         "the section DFT%QS normally keeps the blocks of all pairs of atoms.")
         END IF
      END IF
      DO ispin = 1, nspins
         IF (ri_rs_hfx%madelung_scale /= 0.0_dp) THEN
            CALL add_madelung_exchange_term(S_phi, P_phi(ispin), K_phi(ispin), &
                                            alpha_s*ri_rs_hfx%madelung_scale, &
                                            ri_rs_hfx%ri_rs%eps_filter)
         END IF
         CALL dbcsr_release(P_phi(ispin))
         ! Return directly to symmetric storage, then restrict K to the blocks of the KS matrix.
         CALL dbcsr_create(K_upper, template=ks_matrix(ispin, 1)%matrix)
         CALL dbcsr_complete_redistribute(K_phi(ispin), K_upper)
         CALL dbcsr_release(K_phi(ispin))
         CALL dbcsr_create(K_ks, template=ks_matrix(ispin, 1)%matrix)
         CALL dbcsr_copy(K_ks, ks_matrix(ispin, 1)%matrix)
         CALL dbcsr_set(K_ks, 0.0_dp)
         CALL dbcsr_copy(K_ks, K_upper, keep_sparsity=.TRUE.)
         CALL dbcsr_add(ks_matrix(ispin, 1)%matrix, K_ks, 1.0_dp, 1.0_dp)
         CALL dbcsr_dot(rho_ao(ispin, 1)%matrix, K_ks, e_spin)
         ehfx = ehfx + 0.5_dp*e_spin
         CALL dbcsr_release(K_ks)
         CALL dbcsr_release(K_upper)
      END DO
      IF (ri_rs_hfx%madelung_scale /= 0.0_dp) CALL dbcsr_release(S_phi)

      ri_rs_hfx%n_ks_builds = ri_rs_hfx%n_ks_builds + 1
      IF (unit_nr > 0 .AND. ri_rs_hfx%n_ks_builds == 1) THEN
         WRITE (unit_nr, '(T2,A,T57,A,F7.1,A)') 'RI-RS HFX: first exchange build,', &
            ' Execution time', m_walltime() - t_start, ' s'
         IF (ALLOCATED(ri_rs_hfx%interaction_on_grid%ao_values)) THEN
            WRITE (unit_nr, '(T2,A,T71,F10.3)') &
               "RI-RS HFX: memory of W_ll' per MPI process (GB)", real_bytes/bytes_per_GB* &
               REAL(SIZE(ri_rs_hfx%interaction_on_grid%W%local_data, KIND=int_8), dp)
         END IF
      END IF

      CALL timestop(handle)

   END SUBROUTINE hfx_ri_rs_gamma_update_ks

! **************************************************************************************************
!> \brief Releases the interaction Z M⁺ V M⁺ Zᵀ kept by the RI-RS HFX without k-points.
!> \param qs_env holds the HFX data x_data
! **************************************************************************************************
   SUBROUTINE hfx_ri_rs_gamma_release_interaction(qs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env

      INTEGER                                            :: irep
      TYPE(hfx_type), DIMENSION(:, :), POINTER           :: x_data

      NULLIFY (x_data)
      CALL get_qs_env(qs_env, x_data=x_data)
      IF (.NOT. ASSOCIATED(x_data)) RETURN
      DO irep = 1, SIZE(x_data, 1)
         IF (ASSOCIATED(x_data(irep, 1)%ri_rs_hfx_gamma)) THEN
            CALL interaction_on_grid_release(x_data(irep, 1)%ri_rs_hfx_gamma%interaction_on_grid)
         END IF
      END DO

   END SUBROUTINE hfx_ri_rs_gamma_release_interaction

! **************************************************************************************************
!> \brief Set-up of the RI-RS HFX without k-points for one geometry: RI basis, M⁺, grid r_l,
!>        Z_lP, M⁺, V M⁺ and the grid panels.
!> \param qs_env cell, atoms, basis sets, overlap and BLACS environment
!> \param ri_rs_hfx RI-RS HFX data; released if associated, and allocated here
!> \param ri_rs_section DFT%XC%HF%RI_RS input section
!> \param first_geometry RI-RS grid and AUTO_RI basis of the first geometry
!> \param rho_ao density matrix P^σ, indexed (spin, 1), for the AUTO_RI basis
!> \param potential_parameter interaction v (HF%INTERACTION_POTENTIAL)
! **************************************************************************************************
   SUBROUTINE setup_hfx_ri_rs_gamma(qs_env, ri_rs_hfx, ri_rs_section, first_geometry, rho_ao, &
                                    potential_parameter)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_ri_rs_gamma_type), POINTER                :: ri_rs_hfx
      TYPE(section_vals_type), POINTER                   :: ri_rs_section
      TYPE(ri_rs_first_geometry_type), INTENT(INOUT)     :: first_geometry
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rho_ao
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential_parameter

      CHARACTER(LEN=*), PARAMETER :: routineN = 'setup_hfx_ri_rs_gamma'

      CHARACTER(LEN=7)                                   :: ao_basis_type
      INTEGER                                            :: handle, n_grid, n_RI, unit_nr
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: sizes_AO
      LOGICAL                                            :: periodic
      REAL(KIND=dp)                                      :: t_start, time_setup
      TYPE(cell_type), POINTER                           :: cell
      TYPE(coulomb_operator_type)                        :: ri_metric
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_struct_type), POINTER                   :: ri_struct
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :), &
         TARGET                                          :: fm_M
      TYPE(cp_fm_type), POINTER                          :: interaction, metric_eigenvectors, &
                                                            metric_inverse
      TYPE(dbcsr_distribution_type)                      :: distribution
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s, matrix_w
      TYPE(dbcsr_type)                                   :: matrix_diffuse_aos
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      CALL timeset(routineN, handle)
      t_start = m_walltime()

      CALL hfx_ri_rs_gamma_release(ri_rs_hfx)
      ALLOCATE (ri_rs_hfx)

      CALL get_qs_env(qs_env, para_env=para_env, blacs_env=blacs_env, cell=cell, &
                      particle_set=particle_set, matrix_w_kp=matrix_w)
      periodic = ANY(cell%perd /= 0)

      ! 1. Input section DFT%XC%HF%RI_RS and the RI metric m: erfc(ω_RI r)/r for periodic cells,
      !    θ(R_c − r)/r for molecules. RI-RS grid and AUTO_RI basis of the first geometry; the
      !    energy-weighted density matrix exists if the run computes forces (qs_energies_init)
      CALL read_hfx_ri_rs_gamma_section(ri_rs_section, periodic, ri_rs_hfx, first_geometry, &
                                        ASSOCIATED(matrix_w), particle_set, para_env, ri_metric)

      ! 2. AO basis ϕ_µ (AUX_FIT with ADMM) and RI basis φ_P (RI_AUX; with AUTO_RI the reference
      !    basis, created here if not given), the ranks and the geometry.
      !    All-electron basis sets: only the diffuse parts of the ϕ_µ go to the RI-RS grid
      IF (.NOT. periodic) ri_rs_hfx%auto_ri%regularization_reference_metric = ri_rs_hfx%regularization_RI
      unit_nr = cp_logger_get_default_io_unit()
      CALL ao_basis_overlap(qs_env, matrix_s, ao_basis_type)
      CALL split_ao_basis_and_create_auxiliary_functions(qs_env, ri_rs_section, TRIM(ao_basis_type), &
                                                         ri_rs_hfx%ri_rs%eps_filter, unit_nr, &
                                                         ri_rs_hfx%steep)
      CALL setup_hfx_ri_rs_basis(qs_env, ri_rs_hfx, ri_metric, .FALSE., matrix_s, &
                                 basis_set_AO_valence=ri_rs_hfx%steep%basis_set_AO_valence)
      ! reproducible tie rule of the grid selection for periodic cells
      ri_rs_hfx%ri_rs%grid_opt%reproducible_ties = periodic

      ! 3. Reuse the first contraction or fit the RI basis to the natural orbitals of P^σ.
      IF (ri_rs_hfx%auto_ri%enabled) THEN
         CALL auto_ri_basis_from_natural_orbitals(qs_env, ri_rs_hfx, matrix_s, rho_ao, periodic)
      END IF

      ! 4. The columns of Z_lP give the dimension of the final RI basis, including AUTO_RI.
      IF (ALLOCATED(ri_rs_hfx%steep%valence_aos)) THEN
         CALL dbcsr_get_info(matrix_s(1, 1)%matrix, distribution=distribution)
         ALLOCATE (sizes_AO, SOURCE=ri_rs_hfx%ri_rs%sizes_AO)
         CALL dbcsr_create(matrix_diffuse_aos, name="diffuse AOs", dist=distribution, &
                           matrix_type=dbcsr_type_no_symmetry, row_blk_size=sizes_AO, &
                           col_blk_size=sizes_AO)
         CALL build_ri_rs_grid_and_Z_lP_gamma(qs_env, ri_rs_hfx%ri_rs, ri_rs_hfx%auto_ri, &
                                              matrix_diffuse_aos)
         CALL dbcsr_release(matrix_diffuse_aos)
         DEALLOCATE (sizes_AO)
      ELSE
         CALL build_ri_rs_grid_and_Z_lP_gamma(qs_env, ri_rs_hfx%ri_rs, ri_rs_hfx%auto_ri, &
                                              matrix_s(1, 1)%matrix)
      END IF
      CALL dbcsr_get_info(ri_rs_hfx%ri_rs%mat_Z_lP, nfullcols_total=n_RI)

      ! the forces need V_PQ and the eigenvectors of M_PQ; NULL: optional argument not present
      NULLIFY (metric_eigenvectors, interaction)
      IF (ri_rs_hfx%ri_rs%forces_in_run) THEN
         metric_eigenvectors => ri_rs_hfx%metric_eigenvectors
         interaction => ri_rs_hfx%interaction
      END IF

      ! 5. Molecular AUTO_RI already owns the inverse metric. Otherwise build it in the RI basis.
      IF (ri_rs_hfx%auto_ri%enabled .AND. .NOT. periodic) THEN
         metric_inverse => ri_rs_hfx%auto_ri%M_pq_inv
         ri_rs_hfx%regularization_RI = optimized_M_regularization
      ELSE
         NULLIFY (ri_struct)
         CALL cp_fm_struct_create(ri_struct, context=blacs_env, nrow_global=n_RI, ncol_global=n_RI)
         CALL ri_2c_matrix_gamma(qs_env, fm_M, ri_struct, ri_metric, ri_rs_hfx%auto_ri)
         CALL cp_fm_struct_release(ri_struct)
         metric_inverse => fm_M(1, 1)
         CALL fm_regularized_metric_inverse(metric_inverse, ri_rs_hfx%regularization_RI, &
                                            eigenvectors=metric_eigenvectors, &
                                            eigenvalues=ri_rs_hfx%metric_eigenvalues)
      END IF

      ! 6. M⁺ and V M⁺ with V_PQ = (P|v|Q) and the G = 0 factor m = (a + b) ξ − κ
      CALL exchange_interaction_in_ri_basis(qs_env, metric_inverse, potential_parameter, &
                                            ri_rs_hfx%auto_ri, ri_rs_hfx%ri_rs%mat_Z_lP, &
                                            ri_rs_hfx%matrix_M_inverse, ri_rs_hfx%matrix_VM, &
                                            ri_rs_hfx%madelung_scale, unit_nr, interaction)
      CALL cp_fm_release(fm_M)
      ! all-electron basis sets: products m_µ h_λ with a steep part, W_ss' = (s|v|s') and U_ls
      IF (ALLOCATED(ri_rs_hfx%steep%steep_aos)) THEN
         CALL fit_steep_products(ri_rs_hfx%ri_rs, blacs_env, ri_rs_hfx%steep)
         CALL interaction_of_steep_products(qs_env, ri_rs_hfx%ri_rs, ri_rs_hfx%basis_set_RI, &
                                            ri_rs_hfx%auto_ri, ri_rs_hfx%matrix_M_inverse, blacs_env, &
                                            potential_parameter, ri_rs_hfx%steep)
      END IF

      ! 7. Panels of grid rows, used if W_ll' does not fit into the memory; RI-RS grid and AUTO_RI
      !    basis stored for later geometries
      CALL choose_grid_block_batches(ri_rs_hfx%ri_rs, para_env, cutoff=0.0_dp)
      CALL store_grid_and_auto_ri_of_first_geometry(first_geometry, ri_rs_hfx%ri_rs, &
                                                    ri_rs_hfx%auto_ri, particle_set, para_env, &
                                                    "HF_RI_RS")

      time_setup = m_walltime() - t_start
      IF (unit_nr > 0) THEN
         CALL dbcsr_get_info(ri_rs_hfx%ri_rs%mat_phi_mu_l, nfullrows_total=n_grid)
         IF (periodic) THEN
            WRITE (unit_nr, '(T2,A,T75,F10.3)') &
               'RI-RS HFX: attenuation ω_RI of the erfc RI metric (bohr⁻¹)', ri_metric%omega
         ELSE
            WRITE (unit_nr, '(T2,A,T72,F10.3)') &
               'RI-RS HFX: radius of the truncated Coulomb RI metric (Å)', &
               ri_metric%cutoff_radius*angstrom
         END IF
         WRITE (unit_nr, '(T2,A,T71,I10)') 'RI-RS HFX: RI-RS grid points', n_grid
         WRITE (unit_nr, '(T2,A,T71,I10)') 'RI-RS HFX: RI basis functions', n_RI
         WRITE (unit_nr, '(T2,A,T71,I10)') 'RI-RS HFX: grid panels', SIZE(ri_rs_hfx%ri_rs%pan_first)
         WRITE (unit_nr, '(T2,A,T57,A,F7.1,A)') 'RI-RS HFX: set-up of the geometry,', &
            ' Execution time', time_setup, ' s'
         WRITE (unit_nr, '(A)') ' '
      END IF

      CALL timestop(handle)

   END SUBROUTINE setup_hfx_ri_rs_gamma

! **************************************************************************************************
!> \brief AUTO_RI basis φ_p = Σ_P U_Pp φ_P fitted to the natural orbitals S P^σ S C^σ = S C^σ diag(n^σ),
!>        occupied ones with energy -1, empty ones +1; later geometries reuse the first contraction.
!> \param qs_env electrons of every spin and BLACS environment
!> \param ri_rs_hfx RI-RS setup of the geometry; the AUTO_RI basis on exit
!> \param matrix_s overlap matrix S of the AO basis ϕ_µ, indexed (1, 1)
!> \param rho_ao density matrix P^σ, indexed (spin, 1)
!> \param periodic the cell has a periodic direction
! **************************************************************************************************
   SUBROUTINE auto_ri_basis_from_natural_orbitals(qs_env, ri_rs_hfx, matrix_s, rho_ao, periodic)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_ri_rs_gamma_type), POINTER                :: ri_rs_hfx
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s, rho_ao
      LOGICAL, INTENT(IN)                                :: periodic

      CHARACTER(LEN=*), PARAMETER :: routineN = 'auto_ri_basis_from_natural_orbitals'

      INTEGER                                            :: handle, i, ispin, n_ao, nspins
      REAL(KIND=dp), ALLOCATABLE                         :: occupation(:)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: eigenval
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_struct_type), POINTER                   :: ao_struct
      TYPE(cp_fm_type)                                   :: fm_P, fm_S, fm_SP
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: mo_coeff
      REAL(KIND=dp) :: chemical_potential(SIZE(rho_ao, 1))
      INTEGER                                            :: n_occ(SIZE(rho_ao, 1))
      TYPE(kpoint_type), POINTER                         :: no_kpoints

      CALL timeset(routineN, handle)

      CALL prepare_auto_ri_fit(qs_env, ri_rs_hfx, n_occ)
      IF (ri_rs_hfx%auto_ri%ready) THEN
         CALL timestop(handle)
         RETURN
      END IF
      CALL get_qs_env(qs_env, blacs_env=blacs_env)
      nspins = SIZE(rho_ao, 1)
      CALL dbcsr_get_info(matrix_s(1, 1)%matrix, nfullrows_total=n_ao)
      ALLOCATE (occupation(n_ao), eigenval(n_ao, nspins), mo_coeff(nspins))
      chemical_potential(:) = 0.0_dp
      NULLIFY (ao_struct, no_kpoints)
      CALL cp_fm_struct_create(ao_struct, context=blacs_env, nrow_global=n_ao, ncol_global=n_ao)
      CALL cp_fm_create(fm_S, ao_struct)
      CALL cp_fm_create(fm_P, ao_struct)
      CALL cp_fm_create(fm_SP, ao_struct)
      DO ispin = 1, nspins
         eigenval(:, ispin) = MERGE(-1.0_dp, 1.0_dp, [(i, i=1, n_ao)] <= n_occ(ispin))
         ! -S P S C = S C diag(-n): ascending -n are descending occupations n
         CALL copy_dbcsr_to_fm(matrix_s(1, 1)%matrix, fm_S)
         CALL copy_dbcsr_to_fm(rho_ao(ispin, 1)%matrix, fm_P)
         CALL parallel_gemm("N", "N", n_ao, n_ao, n_ao, 1.0_dp, fm_S, fm_P, 0.0_dp, fm_SP)
         ! P is no longer needed, and SP can serve as the eigensolver workspace.
         CALL parallel_gemm("N", "N", n_ao, n_ao, n_ao, -1.0_dp, fm_SP, fm_S, 0.0_dp, fm_P)
         CALL cp_fm_create(mo_coeff(ispin), ao_struct)
         CALL cp_fm_geeig(fm_P, fm_S, mo_coeff(ispin), occupation, work=fm_SP)
         IF (ALLOCATED(ri_rs_hfx%steep%valence_aos)) THEN
            CALL diffuse_parts_of_orbitals(ri_rs_hfx%steep%valence_aos, mo_coeff(ispin))
         END IF
      END DO
      CALL cp_fm_release(fm_S)
      CALL cp_fm_release(fm_P)
      CALL cp_fm_release(fm_SP)
      CALL cp_fm_struct_release(ao_struct)

      CALL generate_auto_ri_basis(qs_env, ri_rs_hfx%auto_ri, ri_rs_hfx%ri_rs, periodic, n_occ, n_ao, &
                                  mo_coeff_Gamma=mo_coeff, eigenval_Gamma=eigenval, &
                                  kpoints=no_kpoints, kT=0.0_dp, &
                                  chemical_potential=chemical_potential)
      CALL cp_fm_release(mo_coeff)

      CALL timestop(handle)

   END SUBROUTINE auto_ri_basis_from_natural_orbitals

! **************************************************************************************************
!> \brief Reads DFT%XC%HF%RI_RS and sets the RI metric m: erfc(ω_RI r)/r for periodic cells,
!>        θ(R_c − r)/r for molecules.
!> \param ri_rs_section DFT%XC%HF%RI_RS input section
!> \param periodic the cell has a periodic direction
!> \param ri_rs_hfx RI-RS HFX data; input values on exit
!> \param first_geometry RI-RS grid and AUTO_RI basis of the first geometry: read from
!>        RESTART_FILE_NAME if given, used at the later geometries
!> \param forces_in_this_geometry this geometry computes forces or the stress
!> \param particle_set atoms of the run
!> \param para_env ranks of the run
!> \param ri_metric RI metric m
! **************************************************************************************************
   SUBROUTINE read_hfx_ri_rs_gamma_section(ri_rs_section, periodic, ri_rs_hfx, first_geometry, &
                                           forces_in_this_geometry, particle_set, para_env, &
                                           ri_metric)
      TYPE(section_vals_type), POINTER                   :: ri_rs_section
      LOGICAL, INTENT(IN)                                :: periodic
      TYPE(hfx_ri_rs_gamma_type), POINTER                :: ri_rs_hfx
      TYPE(ri_rs_first_geometry_type), INTENT(INOUT)     :: first_geometry
      LOGICAL, INTENT(IN)                                :: forces_in_this_geometry
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(coulomb_operator_type), INTENT(OUT)           :: ri_metric

      CHARACTER(LEN=default_path_length)                 :: restart_file_name
      LOGICAL                                            :: explicit

      CALL read_hfx_ri_rs_input(ri_rs_section, ri_rs_hfx)
      IF (ri_rs_hfx%regularization_RI < 0.0_dp) ri_rs_hfx%regularization_RI = default_regularization_ri
      CALL section_vals_val_get(ri_rs_section, "RESTART_FILE_NAME", c_val=restart_file_name)
      CALL grid_and_auto_ri_from_first_geometry(first_geometry, ri_rs_hfx%ri_rs, &
                                                ri_rs_hfx%auto_ri, restart_file_name, &
                                                forces_in_this_geometry, particle_set, para_env)
      CALL read_ri_rs_input(ri_rs_hfx%ri_rs, ri_rs_section)
      IF (ri_rs_hfx%ri_rs%tikhonov < 0.0_dp) ri_rs_hfx%ri_rs%tikhonov = default_tikhonov

      IF (periodic) THEN
         CALL section_vals_val_get(ri_rs_section, "CUTOFF_RADIUS_RI", explicit=explicit)
         IF (explicit) CALL cp_abort(__LOCATION__, &
                                     "DFT%XC%HF%RI_RS%CUTOFF_RADIUS_RI has no effect in a "// &
                                     "periodic cell, whose RI metric is set by "// &
                                     "RI_CUTOFF_ATTENUATION; remove it")
         CALL section_vals_val_get(ri_rs_section, "RI_CUTOFF_ATTENUATION", r_val=ri_metric%omega)
      ELSE
         CALL section_vals_val_get(ri_rs_section, "RI_CUTOFF_ATTENUATION", explicit=explicit)
         IF (explicit) CALL cp_abort(__LOCATION__, &
                                     "DFT%XC%HF%RI_RS%RI_CUTOFF_ATTENUATION has no effect for a "// &
                                     "molecule, whose RI metric is set by CUTOFF_RADIUS_RI; "// &
                                     "remove it")
         CALL section_vals_val_get(ri_rs_section, "CUTOFF_RADIUS_RI", r_val=ri_metric%cutoff_radius)
      END IF
      ! m(r) = erfc(ω_RI r)/r (periodic), θ(R_c − r)/r (molecule)
      CALL set_ri_rs_gamma_ri_metric(ri_metric, periodic)

   END SUBROUTINE read_hfx_ri_rs_gamma_section

END MODULE hfx_ri_rs_gamma
