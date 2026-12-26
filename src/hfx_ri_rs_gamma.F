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
   USE admm_types,                      ONLY: get_admm_env
   USE auto_ri_basis_optimization,      ONLY: auto_ri_basis_of_first_geometry,&
                                              create_auto_ri_reference_pool,&
                                              generate_auto_ri_basis
   USE auto_ri_integrals,               ONLY: compute_M_pq_inv_and_V_pq_molecular,&
                                              optimized_M_regularization
   USE auto_ri_types,                   ONLY: read_auto_ri_input
   USE cell_types,                      ONLY: cell_type
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_add, dbcsr_complete_redistribute, dbcsr_copy, dbcsr_create, dbcsr_desymmetrize, &
        dbcsr_filter, dbcsr_get_info, dbcsr_get_occupation, dbcsr_p_type, dbcsr_release, &
        dbcsr_set, dbcsr_type, dbcsr_type_no_symmetry
   USE cp_dbcsr_contrib,                ONLY: dbcsr_dot
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm
   USE cp_fm_diag,                      ONLY: cp_fm_geeig
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_release,&
                                              cp_fm_to_fm,&
                                              cp_fm_type
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_get_default_io_unit,&
                                              cp_logger_type
   USE cp_output_handling,              ONLY: medium_print_level
   USE gw_utils_fm,                     ONLY: fm_regularized_metric_inverse
   USE hfx_ri_rs_common,                ONLY: auto_ri_rebuild_is_due,&
                                              hfx_ri_rs_basis_and_parallel_environment
   USE hfx_ri_rs_gamma_types,           ONLY: hfx_ri_rs_gamma_release,&
                                              hfx_ri_rs_gamma_type
   USE hfx_types,                       ONLY: hfx_type
   USE input_section_types,             ONLY: section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: default_path_length,&
                                              dp
   USE kpoint_types,                    ONLY: kpoint_type
   USE machine,                         ONLY: m_walltime
   USE message_passing,                 ONLY: mp_para_env_type
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE particle_types,                  ONLY: particle_type
   USE physcon,                         ONLY: angstrom
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_mo_types,                     ONLY: get_mo_set,&
                                              mo_set_type
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
   USE ri_rs_api,                       ONLY: &
        add_madelung_exchange_term, build_ri_rs_grid_and_Z_lP_gamma, bytes_per_GB, &
        choose_grid_block_batches, create_ao_matrix_in_phi_layout, &
        exchange_interaction_in_ri_basis, exchange_matrix_gamma, &
        grid_and_auto_ri_from_first_geometry, read_ri_rs_input, ri_2c_matrix_gamma, &
        ri_rs_first_geometry_type, ri_sizes_of_atoms, set_ri_rs_gamma_ri_metric, &
        store_grid_and_auto_ri_of_first_geometry
   USE ri_rs_types,                     ONLY: grid_panel_cache_release
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'hfx_ri_rs_gamma'

   PUBLIC :: ao_basis_overlap, hfx_ri_rs_gamma_update_ks, hfx_ri_rs_gamma_release_kept_panels

   ! Defaults of TIKHONOV and REGULARIZATION_RI (ε of the smooth inverse of the RI metric)
   REAL(KIND=dp), PARAMETER, PRIVATE :: default_tikhonov = 1.0E-8_dp, &
                                        default_regularization_ri = 1.0E-6_dp

CONTAINS

! **************************************************************************************************
!> \brief Adds the RI-RS HFX matrix K^σ = −α s ϕᵀ [(ϕ P^σ ϕᵀ) ∘ (Z M⁺ V M⁺ Zᵀ)] ϕ + α s m S P^σ S
!>        to the Kohn-Sham matrix and E_x = ½ Σ_σ Tr[P^σ K^σ] to ehfx (Γ-point or molecule).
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

      INTEGER                                            :: handle, ipan, ispin, n_kept, &
                                                            n_ks_builds, nspins, unit_nr
      REAL(KIND=dp)                                      :: alpha_s, e_spin, t_start
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dbcsr_p_type), ALLOCATABLE, DIMENSION(:)      :: K_phi_p
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s
      TYPE(dbcsr_type)                                   :: K_ks, K_nosym, K_upper, S_nosym
      TYPE(dbcsr_type), ALLOCATABLE, DIMENSION(:)        :: P_nosym, P_phi
      TYPE(dbcsr_type), ALLOCATABLE, DIMENSION(:), &
         TARGET                                          :: K_phi
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      ! 1. Once per geometry: RI basis, RI metric M and M⁺, RI-RS grid r_l, ϕ_µ(r_l), Z_lP,
      !    M⁺ and V M⁺, the G = 0 factor m = (a + b) ξ − κ and the panels of the grid
      IF (geometry_did_change .OR. .NOT. ASSOCIATED(ri_rs_hfx)) THEN
         CALL setup_hfx_ri_rs_gamma(qs_env, ri_rs_hfx, ri_rs_section, first_geometry, rho_ao, &
                                    potential_parameter)
      END IF

      ! AUTO_RI%REBUILD_INTERVAL N > 0: every N SCF steps, step 1 again with the AUTO_RI basis of
      ! the current P^σ
      n_ks_builds = ri_rs_hfx%n_ks_builds
      IF (auto_ri_rebuild_is_due(qs_env, n_ks_builds, ri_rs_hfx%auto_ri_rebuild_interval, &
                                 ri_rs_hfx%auto_ri_rebuild_eps_scf_factor, &
                                 ri_rs_hfx%ri_rs%use_auto_ri_of_first_geometry, &
                                 calculate_forces)) THEN
         IF (ri_rs_hfx%ri_rs%unit_nr > 0) WRITE (ri_rs_hfx%ri_rs%unit_nr, '(T2,A,T71,I10)') &
            "AUTO_RI| RI basis built again after Kohn-Sham builds", n_ks_builds
         first_geometry = ri_rs_first_geometry_type(forces_in_run=first_geometry%forces_in_run)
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
      CALL get_qs_env(qs_env, para_env=para_env)
      unit_nr = ri_rs_hfx%ri_rs%unit_nr
      nspins = SIZE(rho_ao, 1)
      ! α s: s = 1/2 for RKS with the density matrix of both spins, 1 for UKS
      alpha_s = hf_fraction*MERGE(0.5_dp, 1.0_dp, nspins == 1)

      ! 2. P^σ_µν without symmetry, in the layout of the SCF and in the layout of ϕ_µ(r_l)
      ALLOCATE (P_nosym(nspins), P_phi(nspins), K_phi(nspins), K_phi_p(nspins))
      DO ispin = 1, nspins
         CALL dbcsr_create(P_nosym(ispin), template=rho_ao(ispin, 1)%matrix, &
                           matrix_type=dbcsr_type_no_symmetry)
         CALL dbcsr_desymmetrize(rho_ao(ispin, 1)%matrix, P_nosym(ispin))
         CALL create_ao_matrix_in_phi_layout(ri_rs_hfx%ri_rs, P_phi(ispin), "P_phi")
         CALL dbcsr_complete_redistribute(P_nosym(ispin), P_phi(ispin))
         CALL create_ao_matrix_in_phi_layout(ri_rs_hfx%ri_rs, K_phi(ispin), "K_phi")
         K_phi_p(ispin)%matrix => K_phi(ispin)
      END DO

      ! 3. K^σ = −α s ϕᵀ [(ϕ P^σ ϕᵀ) ∘ (Z M⁺ V M⁺ Zᵀ)] ϕ over the grid panels, all spins in one
      !    pass; the panels Z_p M⁺ V M⁺ Zᵀ that fit the memory are kept for the next SCF steps
      CALL exchange_matrix_gamma(ri_rs_hfx%ri_rs, P_phi, ri_rs_hfx%matrix_M_inverse, &
                                 ri_rs_hfx%matrix_VM, K_phi_p, -alpha_s, &
                                 ri_rs_hfx%ri_rs%eps_filter, para_env, &
                                 panel_cache=ri_rs_hfx%panel_cache)

      ! 4. K^σ += α s m S P^σ S (G = 0 term, m = (a + b) ξ − κ), K^σ added to the Kohn-Sham
      !    matrix, E_x = ½ Σ_σ Tr[P^σ K^σ]
      IF (ri_rs_hfx%madelung_scale /= 0.0_dp) THEN
         CALL ao_basis_overlap(qs_env, matrix_s)
         CALL dbcsr_create(S_nosym, template=P_nosym(1))
         CALL dbcsr_desymmetrize(matrix_s(1, 1)%matrix, S_nosym)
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
         CALL dbcsr_create(K_nosym, template=P_nosym(ispin))
         CALL dbcsr_complete_redistribute(K_phi(ispin), K_nosym)
         IF (ri_rs_hfx%madelung_scale /= 0.0_dp) THEN
            CALL add_madelung_exchange_term(S_nosym, P_nosym(ispin), K_nosym, &
                                            alpha_s*ri_rs_hfx%madelung_scale, &
                                            ri_rs_hfx%ri_rs%eps_filter)
         END IF
         ! upper triangle in the symmetric storage, restricted to the blocks of the KS matrix
         CALL dbcsr_create(K_upper, template=ks_matrix(ispin, 1)%matrix)
         CALL dbcsr_complete_redistribute(K_nosym, K_upper)
         CALL dbcsr_create(K_ks, template=ks_matrix(ispin, 1)%matrix)
         CALL dbcsr_copy(K_ks, ks_matrix(ispin, 1)%matrix)
         CALL dbcsr_set(K_ks, 0.0_dp)
         CALL dbcsr_copy(K_ks, K_upper, keep_sparsity=.TRUE.)
         CALL dbcsr_add(ks_matrix(ispin, 1)%matrix, K_ks, 1.0_dp, 1.0_dp)
         CALL dbcsr_dot(rho_ao(ispin, 1)%matrix, K_ks, e_spin)
         ehfx = ehfx + 0.5_dp*e_spin
         CALL dbcsr_release(K_ks)
         CALL dbcsr_release(K_upper)
         CALL dbcsr_release(K_nosym)
      END DO

      IF (ri_rs_hfx%madelung_scale /= 0.0_dp) CALL dbcsr_release(S_nosym)
      DO ispin = 1, nspins
         CALL dbcsr_release(P_nosym(ispin))
         CALL dbcsr_release(P_phi(ispin))
         CALL dbcsr_release(K_phi(ispin))
      END DO
      DEALLOCATE (P_nosym, P_phi, K_phi, K_phi_p)

      ri_rs_hfx%n_ks_builds = ri_rs_hfx%n_ks_builds + 1
      IF (unit_nr > 0 .AND. ri_rs_hfx%n_ks_builds == 1) THEN
         WRITE (unit_nr, '(T2,A,T57,A,F7.1,A)') 'RI-RS HFX: first exchange build,', &
            ' Execution time', m_walltime() - t_start, ' s'
         logger => cp_get_default_logger()
         IF (logger%iter_info%print_level >= medium_print_level) THEN
            n_kept = 0
            DO ipan = 1, SIZE(ri_rs_hfx%panel_cache%panel)
               IF (ASSOCIATED(ri_rs_hfx%panel_cache%panel(ipan)%matrix)) n_kept = n_kept + 1
            END DO
            WRITE (unit_nr, '(T2,A,T71,I5,A,I6)') 'RI-RS HFX: grid panels kept for the SCF', &
               n_kept, ' of', SIZE(ri_rs_hfx%panel_cache%panel)
            WRITE (unit_nr, '(T2,A,T71,F10.3)') 'RI-RS HFX: memory of the kept panels per MPI process (GB)', &
               ri_rs_hfx%panel_cache%kept_bytes/bytes_per_GB
         END IF
      END IF

      CALL timestop(handle)

   END SUBROUTINE hfx_ri_rs_gamma_update_ks

! **************************************************************************************************
!> \brief Releases the panels Z_p M⁺ V M⁺ Zᵀ kept by the RI-RS HFX without k-points.
!> \param qs_env holds the HFX data x_data
! **************************************************************************************************
   SUBROUTINE hfx_ri_rs_gamma_release_kept_panels(qs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env

      INTEGER                                            :: irep
      TYPE(hfx_type), DIMENSION(:, :), POINTER           :: x_data

      NULLIFY (x_data)
      CALL get_qs_env(qs_env, x_data=x_data)
      IF (.NOT. ASSOCIATED(x_data)) RETURN
      DO irep = 1, SIZE(x_data, 1)
         IF (ASSOCIATED(x_data(irep, 1)%ri_rs_hfx_gamma)) THEN
            CALL grid_panel_cache_release(x_data(irep, 1)%ri_rs_hfx_gamma%panel_cache)
         END IF
      END DO

   END SUBROUTINE hfx_ri_rs_gamma_release_kept_panels

! **************************************************************************************************
!> \brief AO basis ϕ_µ of the RI-RS HFX and its overlap S: AUX_FIT with ADMM, else ORB.
!> \param qs_env ADMM environment and the overlap of the ORB basis
!> \param matrix_s overlap S, indexed (1, 1)
!> \param ao_basis_type "AUX_FIT" or "ORB" (optional)
!> \param sab_ao neighbour list of the overlap (optional)
! **************************************************************************************************
   SUBROUTINE ao_basis_overlap(qs_env, matrix_s, ao_basis_type, sab_ao)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s
      CHARACTER(LEN=7), INTENT(OUT), OPTIONAL            :: ao_basis_type
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         OPTIONAL, POINTER                               :: sab_ao

      TYPE(dft_control_type), POINTER                    :: dft_control

      CALL get_qs_env(qs_env, dft_control=dft_control)
      IF (dft_control%do_admm) THEN
         IF (PRESENT(ao_basis_type)) ao_basis_type = "AUX_FIT"
         CALL get_admm_env(qs_env%admm_env, matrix_s_aux_fit_kp=matrix_s, sab_aux_fit=sab_ao)
      ELSE
         IF (PRESENT(ao_basis_type)) ao_basis_type = "ORB"
         CALL get_qs_env(qs_env, matrix_s_kp=matrix_s, sab_orb=sab_ao)
      END IF

   END SUBROUTINE ao_basis_overlap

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
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: sizes_RI
      LOGICAL                                            :: periodic
      REAL(KIND=dp)                                      :: kept_GB, t_start, time_setup
      TYPE(cell_type), POINTER                           :: cell
      TYPE(coulomb_operator_type)                        :: ri_metric
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_struct_type), POINTER                   :: ri_struct
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: fm_M
      TYPE(cp_fm_type), POINTER                          :: interaction, metric_eigenvectors
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s, matrix_w
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      CALL timeset(routineN, handle)
      t_start = m_walltime()

      CALL hfx_ri_rs_gamma_release(ri_rs_hfx)
      ALLOCATE (ri_rs_hfx)

      CALL get_qs_env(qs_env, para_env=para_env, blacs_env=blacs_env, cell=cell, &
                      particle_set=particle_set, matrix_w_kp=matrix_w)
      unit_nr = cp_logger_get_default_io_unit(cp_get_default_logger())
      periodic = ANY(cell%perd /= 0)

      ! 1. Input section DFT%XC%HF%RI_RS and the RI metric m: erfc(ω_RI r)/r for periodic cells,
      !    θ(R_c − r)/r for molecules. RI-RS grid and AUTO_RI basis of the first geometry; the
      !    energy-weighted density matrix exists if the run computes forces (qs_energies_init)
      CALL read_hfx_ri_rs_gamma_section(ri_rs_section, periodic, ri_rs_hfx, first_geometry, &
                                        ASSOCIATED(matrix_w), particle_set, para_env, ri_metric)

      ! 2. AO basis ϕ_µ (AUX_FIT with ADMM) and RI basis φ_P (RI_AUX; with AUTO_RI the reference
      !    basis, created here if not given), the ranks and the geometry
      CALL ao_basis_overlap(qs_env, matrix_s, ao_basis_type)
      IF (ri_rs_hfx%auto_ri%enabled) THEN
         ! the reference RI metric is regularized for molecules only
         ri_rs_hfx%auto_ri%regularization_reference_metric = &
            MERGE(0.0_dp, ri_rs_hfx%regularization_RI, periodic)
         CALL create_auto_ri_reference_pool(qs_env, TRIM(ao_basis_type), ri_rs_hfx%auto_ri, &
                                            ri_metric, para_env, unit_nr)
      END IF
      CALL hfx_ri_rs_basis_and_parallel_environment(qs_env, TRIM(ao_basis_type), ri_metric, &
                                                    ri_rs_hfx%ri_rs%eps_filter, .FALSE., &
                                                    ri_rs_hfx%basis_set_AO, &
                                                    ri_rs_hfx%basis_set_RI, ri_rs_hfx%ri_rs)
      ! reproducible tie rule of the grid selection for periodic cells
      ri_rs_hfx%ri_rs%grid_opt%reproducible_ties = periodic

      ! 3. AUTO_RI: contraction U_Pp of the first geometry, or fitted to the natural orbitals of
      !    P^σ (natural_orbitals_gamma), φ_p = Σ_P U_Pp φ_P
      IF (ri_rs_hfx%auto_ri%enabled) THEN
         CALL auto_ri_basis_from_natural_orbitals_or_first_geometry(qs_env, ri_rs_hfx, matrix_s, &
                                                                    rho_ao, periodic)
      END IF
      CALL ri_sizes_of_atoms(ri_rs_hfx%ri_rs, ri_rs_hfx%auto_ri, sizes_RI)
      n_RI = SUM(sizes_RI)
      DEALLOCATE (sizes_RI)

      ! the forces need V_PQ and the eigenvectors of M_PQ; NULL: optional argument not present
      NULLIFY (metric_eigenvectors, interaction)
      IF (ri_rs_hfx%ri_rs%forces_in_run) THEN
         metric_eigenvectors => ri_rs_hfx%metric_eigenvectors
         interaction => ri_rs_hfx%interaction
      END IF

      ! 4. RI metric M_PQ = Σ_T (P|m|Q T) and M⁺ = U diag(λ/(λ² + µ²)) Uᵀ, µ = ε Tr M/n;
      !    a molecule with AUTO_RI takes the inverse of its AUTO_RI basis
      NULLIFY (ri_struct)
      CALL cp_fm_struct_create(ri_struct, context=blacs_env, nrow_global=n_RI, ncol_global=n_RI)
      IF (ri_rs_hfx%auto_ri%enabled .AND. .NOT. periodic) THEN
         ALLOCATE (fm_M(1, 1))
         CALL cp_fm_create(fm_M(1, 1), ri_struct)
         CALL cp_fm_to_fm(ri_rs_hfx%auto_ri%M_pq_inv, fm_M(1, 1))
         ri_rs_hfx%regularization_RI = optimized_M_regularization
      ELSE
         CALL ri_2c_matrix_gamma(qs_env, fm_M, ri_struct, ri_metric, ri_rs_hfx%auto_ri)
         CALL fm_regularized_metric_inverse(fm_M(1, 1), ri_rs_hfx%regularization_RI, &
                                            eigenvectors=metric_eigenvectors, &
                                            eigenvalues=ri_rs_hfx%metric_eigenvalues)
      END IF
      CALL cp_fm_struct_release(ri_struct)

      ! 5. RI-RS grid r_l, ϕ_µ(r_l) and Z_lP of (µν|m|P) ≈ Σ_l ϕ_µ(r_l) ϕ_ν(r_l) Z_lP
      CALL build_ri_rs_grid_and_Z_lP_gamma(qs_env, ri_rs_hfx%ri_rs, ri_rs_hfx%auto_ri, &
                                           matrix_s(1, 1)%matrix)

      ! 6. M⁺ and V M⁺ with V_PQ = (P|v|Q) and the G = 0 factor m = (a + b) ξ − κ
      CALL exchange_interaction_in_ri_basis(qs_env, fm_M(1, 1), potential_parameter, &
                                            ri_rs_hfx%auto_ri, ri_rs_hfx%ri_rs%mat_Z_lP, &
                                            ri_rs_hfx%matrix_M_inverse, ri_rs_hfx%matrix_VM, &
                                            ri_rs_hfx%madelung_scale, unit_nr, interaction)
      CALL dbcsr_filter(ri_rs_hfx%matrix_VM, ri_rs_hfx%ri_rs%eps_filter)
      CALL cp_fm_release(fm_M)

      ! 7. Panels of grid rows with the memory budget for keeping them; RI-RS grid and AUTO_RI
      !    basis stored for later geometries
      CALL choose_grid_block_batches(ri_rs_hfx%ri_rs, para_env, cutoff=0.0_dp, &
                                     keep_all_panels=.TRUE., kept_panels_GB=kept_GB)
      ri_rs_hfx%panel_cache%planned_budget_bytes = kept_GB*bytes_per_GB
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
   SUBROUTINE auto_ri_basis_from_natural_orbitals_or_first_geometry(qs_env, ri_rs_hfx, matrix_s, &
                                                                    rho_ao, periodic)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_ri_rs_gamma_type), POINTER                :: ri_rs_hfx
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s, rho_ao
      LOGICAL, INTENT(IN)                                :: periodic

      CHARACTER(LEN=*), PARAMETER :: &
         routineN = 'auto_ri_basis_from_natural_orbitals_or_first_geometry'

      INTEGER                                            :: handle, i, ispin, n_ao, nelectron, nspins
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: n_occ
      REAL(KIND=dp)                                      :: maxocc
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: chemical_potential, occupation
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: eigenval
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_struct_type), POINTER                   :: ao_struct
      TYPE(cp_fm_type)                                   :: fm_P, fm_S, fm_SP, fm_SPS
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: mo_coeff
      TYPE(kpoint_type), POINTER                         :: no_kpoints
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos

      CALL timeset(routineN, handle)

      IF (ri_rs_hfx%ri_rs%use_auto_ri_of_first_geometry) THEN
         CALL auto_ri_basis_of_first_geometry(ri_rs_hfx%auto_ri, ri_rs_hfx%ri_rs)
         IF (.NOT. periodic) THEN
            CALL compute_M_pq_inv_and_V_pq_molecular(qs_env, ri_rs_hfx%auto_ri, ri_rs_hfx%ri_rs)
         END IF
         CALL timestop(handle)
         RETURN
      END IF

      IF (ri_rs_hfx%ri_rs%unit_nr > 0) WRITE (ri_rs_hfx%ri_rs%unit_nr, '(T2,A)') &
         "AUTO_RI| RI basis from the natural orbitals of the density matrix"
      CALL get_qs_env(qs_env, blacs_env=blacs_env, mos=mos)
      nspins = SIZE(rho_ao, 1)
      n_ao = SUM(ri_rs_hfx%ri_rs%sizes_AO)
      ALLOCATE (n_occ(nspins), chemical_potential(nspins), occupation(n_ao), eigenval(n_ao, nspins), &
                mo_coeff(nspins))
      chemical_potential(:) = 0.0_dp
      NULLIFY (ao_struct, no_kpoints)
      CALL cp_fm_struct_create(ao_struct, context=blacs_env, nrow_global=n_ao, ncol_global=n_ao)
      CALL cp_fm_create(fm_S, ao_struct)
      CALL cp_fm_create(fm_P, ao_struct)
      CALL cp_fm_create(fm_SP, ao_struct)
      CALL cp_fm_create(fm_SPS, ao_struct)
      DO ispin = 1, nspins
         ! occupied: the natural orbitals of the electrons of the spin
         CALL get_mo_set(mos(ispin), nelectron=nelectron, maxocc=maxocc)
         n_occ(ispin) = MIN(NINT(REAL(nelectron, dp)/maxocc), n_ao - 1)
         eigenval(:, ispin) = MERGE(-1.0_dp, 1.0_dp, [(i, i=1, n_ao)] <= n_occ(ispin))
         ! -S P S C = S C diag(-n): ascending -n are descending occupations n
         CALL copy_dbcsr_to_fm(matrix_s(1, 1)%matrix, fm_S)
         CALL copy_dbcsr_to_fm(rho_ao(ispin, 1)%matrix, fm_P)
         CALL parallel_gemm("N", "N", n_ao, n_ao, n_ao, 1.0_dp, fm_S, fm_P, 0.0_dp, fm_SP)
         CALL parallel_gemm("N", "N", n_ao, n_ao, n_ao, -1.0_dp, fm_SP, fm_S, 0.0_dp, fm_SPS)
         CALL cp_fm_create(mo_coeff(ispin), ao_struct)
         CALL cp_fm_geeig(fm_SPS, fm_S, mo_coeff(ispin), occupation)
      END DO
      CALL cp_fm_release(fm_S)
      CALL cp_fm_release(fm_P)
      CALL cp_fm_release(fm_SP)
      CALL cp_fm_release(fm_SPS)
      CALL cp_fm_struct_release(ao_struct)

      CALL generate_auto_ri_basis(qs_env, ri_rs_hfx%auto_ri, ri_rs_hfx%ri_rs, periodic, n_occ, n_ao, &
                                  mo_coeff_Gamma=mo_coeff, eigenval_Gamma=eigenval, &
                                  kpoints=no_kpoints, kT=0.0_dp, &
                                  chemical_potential=chemical_potential)
      DO ispin = 1, nspins
         CALL cp_fm_release(mo_coeff(ispin))
      END DO

      CALL timestop(handle)

   END SUBROUTINE auto_ri_basis_from_natural_orbitals_or_first_geometry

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
      TYPE(section_vals_type), POINTER                   :: auto_ri_section

      ! AUTO_RI fits the products of the occupied natural orbitals
      auto_ri_section => section_vals_get_subs_vals(ri_rs_section, "AUTO_RI")
      CALL read_auto_ri_input(ri_rs_hfx%auto_ri, auto_ri_section, .TRUE.)
      IF (ri_rs_hfx%auto_ri%enabled) THEN
         CALL section_vals_val_get(auto_ri_section, "REBUILD_INTERVAL", &
                                   i_val=ri_rs_hfx%auto_ri_rebuild_interval)
         CALL section_vals_val_get(auto_ri_section, "REBUILD_EPS_SCF_FACTOR", &
                                   r_val=ri_rs_hfx%auto_ri_rebuild_eps_scf_factor)
      END IF
      CALL section_vals_val_get(ri_rs_section, "CUTOFF_RADIUS_RL_W", explicit=explicit)
      IF (explicit) CALL cp_abort(__LOCATION__, &
                                  "DFT%XC%HF%RI_RS%CUTOFF_RADIUS_RL_W has no effect in RI-RS "// &
                                  "Hartree-Fock exchange; remove it")
      CALL section_vals_val_get(ri_rs_section, "RESTART_FILE_NAME", c_val=restart_file_name)
      CALL grid_and_auto_ri_from_first_geometry(first_geometry, ri_rs_hfx%ri_rs, &
                                                ri_rs_hfx%auto_ri, restart_file_name, &
                                                forces_in_this_geometry, particle_set, para_env)

      CALL section_vals_val_get(ri_rs_section, "EPS_FILTER", r_val=ri_rs_hfx%ri_rs%eps_filter)
      CALL section_vals_val_get(ri_rs_section, "REGULARIZATION_RI", &
                                r_val=ri_rs_hfx%regularization_RI)
      IF (ri_rs_hfx%regularization_RI < 0.0_dp) THEN
         ri_rs_hfx%regularization_RI = default_regularization_ri
      END IF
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
