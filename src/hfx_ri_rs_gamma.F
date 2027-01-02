!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Hartree-Fock exchange with the real-space resolution of the identity (RI-RS) without
!>        k-points: molecules and periodic cells at the Γ-point (DFT%XC%HF%RI_RS)
! **************************************************************************************************
MODULE hfx_ri_rs_gamma
   USE auto_ri_basis_optimization,      ONLY: generate_auto_ri_basis
   USE auto_ri_density_matrices,        ONLY: density_matrices_of_clusters
   USE auto_ri_types,                   ONLY: create_fm_in_context
   USE cell_types,                      ONLY: cell_type
   USE cp_array_utils,                  ONLY: cp_3d_r_p_type
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_add, dbcsr_complete_redistribute, dbcsr_copy, dbcsr_create, dbcsr_filter, &
        dbcsr_get_info, dbcsr_get_occupation, dbcsr_p_type, dbcsr_release, dbcsr_set, dbcsr_type
   USE cp_dbcsr_contrib,                ONLY: dbcsr_dot
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm
   USE cp_fm_basic_linalg,              ONLY: cp_fm_scale
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_release,&
                                              cp_fm_type
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_type
   USE cp_output_handling,              ONLY: medium_print_level
   USE gw_utils_fm,                     ONLY: fm_regularized_metric_inverse
   USE hfx_ri_rs_common,                ONLY: ao_basis_overlap,&
                                              discard_auto_ri_basis_if_orbitals_changed,&
                                              read_hfx_ri_rs_input,&
                                              setup_hfx_ri_rs_basis
   USE hfx_ri_rs_types,                 ONLY: hfx_ri_rs_gamma_release,&
                                              hfx_ri_rs_gamma_type
   USE hfx_types,                       ONLY: hfx_type
   USE input_section_types,             ONLY: section_vals_type,&
                                              section_vals_val_get
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: dp
   USE machine,                         ONLY: m_walltime
   USE message_passing,                 ONLY: mp_para_env_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE ri_rs_api,                       ONLY: &
        add_madelung_exchange_term, auto_ri_basis_from_first_geometry, &
        build_ri_rs_grid_and_Z_lP_gamma, bytes_per_GB, choose_grid_block_batches, &
        create_ao_matrix_in_phi_layout, exchange_interaction_in_ri_basis, exchange_matrix_gamma, &
        read_ri_rs_input, ri_2c_matrix_gamma, ri_rs_first_geometry_type, &
        set_ri_rs_gamma_ri_metric, store_auto_ri_basis_of_first_geometry
   USE ri_rs_types,                     ONLY: grid_panel_cache_release
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'hfx_ri_rs_gamma'

   PUBLIC :: hfx_ri_rs_gamma_update_ks, hfx_ri_rs_gamma_release_kept_panels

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
!> \param first_geometry AUTO_RI basis of the first geometry of the run
!> \param ks_matrix Kohn-Sham matrix, indexed (spin, 1); K^σ is added
!> \param rho_ao density matrix P^σ, indexed (spin, 1)
!> \param ehfx HFX energy, E_x is added
!> \param geometry_did_change the atoms or the cell have moved since the last call
!> \param hf_fraction fraction α of the HFX
!> \param potential_parameter interaction v (HF%INTERACTION_POTENTIAL)
!> \param full_scf_step neither an energy-only step nor a calculation of forces
! **************************************************************************************************
   SUBROUTINE hfx_ri_rs_gamma_update_ks(qs_env, ri_rs_hfx, ri_rs_section, first_geometry, ks_matrix, &
                                        rho_ao, ehfx, geometry_did_change, hf_fraction, &
                                        potential_parameter, full_scf_step)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_ri_rs_gamma_type), POINTER                :: ri_rs_hfx
      TYPE(section_vals_type), POINTER                   :: ri_rs_section
      TYPE(ri_rs_first_geometry_type), INTENT(INOUT)     :: first_geometry
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: ks_matrix, rho_ao
      REAL(KIND=dp), INTENT(INOUT)                       :: ehfx
      LOGICAL, INTENT(IN)                                :: geometry_did_change
      REAL(KIND=dp), INTENT(IN)                          :: hf_fraction
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential_parameter
      LOGICAL, INTENT(IN)                                :: full_scf_step

      CHARACTER(LEN=*), PARAMETER :: routineN = 'hfx_ri_rs_gamma_update_ks'

      INTEGER                                            :: handle, ipan, ispin, n_kept, nspins, &
                                                            unit_nr
      LOGICAL                                            :: setup
      REAL(KIND=dp)                                      :: alpha_s, e_spin, t_start
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s
      TYPE(dbcsr_type)                                   :: K_ks, K_upper, S_phi
      TYPE(dbcsr_type), DIMENSION(SIZE(rho_ao, 1))       :: K_phi, P_phi
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      ! 1. Once per geometry, and with AUTO_RI once more if the orbitals change strongly: RI basis,
      !    RI metric M and M⁺, RI-RS grid r_l, ϕ_µ(r_l), Z_lP, Ṽ = M⁺ V M⁺, the G = 0 factor
      !    m = (a + b) ξ − κ and the panels of the grid
      setup = geometry_did_change .OR. .NOT. ASSOCIATED(ri_rs_hfx)
      IF (.NOT. setup) THEN
         CALL discard_auto_ri_basis_if_orbitals_changed(qs_env, first_geometry, rho_ao, &
                                                        ri_rs_hfx%density_matrix_of_atoms, &
                                                        ri_rs_hfx%auto_ri%max_change_density_matrix, full_scf_step, setup)
      END IF
      IF (setup) THEN
         CALL setup_hfx_ri_rs_gamma(qs_env, ri_rs_hfx, ri_rs_section, first_geometry, rho_ao, &
                                    potential_parameter)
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

      ! 2. P^σ_µν without symmetry in the layout of ϕ_µ(r_l)
      DO ispin = 1, nspins
         CALL create_ao_matrix_in_phi_layout(ri_rs_hfx%ri_rs, P_phi(ispin), "P_phi", &
                                             rho_ao(ispin, 1)%matrix)
      END DO

      ! 3. K^σ = −α s ϕᵀ [(ϕ P^σ ϕᵀ) ∘ (Z Ṽ Zᵀ)] ϕ over the grid panels, all spins in one pass;
      !    the panels Z_p Ṽ Zᵀ that fit the memory are kept for the next SCF steps
      CALL exchange_matrix_gamma(ri_rs_hfx%ri_rs, P_phi, ri_rs_hfx%matrix_V_aux, K_phi, &
                                 -alpha_s, ri_rs_hfx%ri_rs%eps_filter, para_env, &
                                 panel_cache=ri_rs_hfx%panel_cache)

      ! 4. K^σ += α s m S P^σ S (G = 0 term, m = (a + b) ξ − κ), K^σ added to the Kohn-Sham
      !    matrix, E_x = ½ Σ_σ Tr[P^σ K^σ]
      IF (ri_rs_hfx%madelung_scale /= 0.0_dp) THEN
         CALL ao_basis_overlap(qs_env, matrix_s)
         CALL create_ao_matrix_in_phi_layout(ri_rs_hfx%ri_rs, S_phi, "S_phi", matrix_s(1, 1)%matrix)
      END IF
      ! K^σ is added only to the blocks (pairs of atoms) that the Kohn-Sham matrix has
      IF (setup) THEN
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

      IF (unit_nr > 0 .AND. setup) THEN
         WRITE (unit_nr, '(T2,A,T57,A,F7.1,A)') 'RI-RS HFX: first exchange build,', &
            ' Execution time', m_walltime() - t_start, ' s'
         logger => cp_get_default_logger()
         IF (logger%iter_info%print_level >= medium_print_level) THEN
            n_kept = 0
            DO ipan = 1, SIZE(ri_rs_hfx%panel_cache%panel)
               IF (ASSOCIATED(ri_rs_hfx%panel_cache%panel(ipan)%matrix)) n_kept = n_kept + 1
            END DO
            WRITE (unit_nr, '(T2,A,T71,I5,A,I6)') 'RI-RS HFX: panels Z_p Ṽ Zᵀ kept for the SCF', &
               n_kept, ' of', SIZE(ri_rs_hfx%panel_cache%panel)
            WRITE (unit_nr, '(T2,A,T71,F10.3)') 'RI-RS HFX: memory of the kept panels per MPI process (GB)', &
               ri_rs_hfx%panel_cache%kept_bytes/bytes_per_GB
         END IF
      END IF

      CALL timestop(handle)

   END SUBROUTINE hfx_ri_rs_gamma_update_ks

! **************************************************************************************************
!> \brief Releases the panels Z_p Ṽ Zᵀ kept by the RI-RS HFX without k-points.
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
!> \brief Set-up of the RI-RS HFX without k-points for one geometry: RI basis, M⁺, grid r_l,
!>        Z_lP, Ṽ = M⁺ V M⁺ and the grid panels.
!> \param qs_env cell, atoms, basis sets, overlap and BLACS environment
!> \param ri_rs_hfx RI-RS HFX data; released if associated, and allocated here
!> \param ri_rs_section DFT%XC%HF%RI_RS input section
!> \param first_geometry AUTO_RI basis of the first geometry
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

      INTEGER                                            :: handle, n_grid, n_RI, unit_nr
      LOGICAL                                            :: periodic
      REAL(KIND=dp)                                      :: t_start, time_setup
      TYPE(cell_type), POINTER                           :: cell
      TYPE(coulomb_operator_type)                        :: ri_metric
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_struct_type), POINTER                   :: ri_struct
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :), &
         TARGET                                          :: fm_M
      TYPE(cp_fm_type), POINTER                          :: metric_inverse
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)
      t_start = m_walltime()

      CALL hfx_ri_rs_gamma_release(ri_rs_hfx)
      ALLOCATE (ri_rs_hfx)

      CALL get_qs_env(qs_env, para_env=para_env, blacs_env=blacs_env, cell=cell)
      periodic = ANY(cell%perd /= 0)

      ! 1. Input section DFT%XC%HF%RI_RS and the RI metric m(r) = erfc(ω_RI r)/r
      CALL read_hfx_ri_rs_gamma_section(ri_rs_section, periodic, ri_rs_hfx, ri_metric)

      ! 2. AO basis ϕ_µ (AUX_FIT with ADMM) and RI basis φ_P (RI_AUX; with AUTO_RI the reference
      !    basis, created here if not given), the ranks and the geometry
      IF (.NOT. periodic) ri_rs_hfx%auto_ri%regularization_RI = ri_rs_hfx%regularization_RI
      CALL setup_hfx_ri_rs_basis(qs_env, ri_rs_hfx, ri_metric, .FALSE., rho_ao, matrix_s)
      unit_nr = ri_rs_hfx%ri_rs%unit_nr
      ! reproducible tie rule of the grid selection for periodic cells
      ri_rs_hfx%ri_rs%grid_opt%reproducible_ties = periodic

      ! 3. Reuse the first contraction or optimize the RI basis for the density matrix P^σ.
      IF (ri_rs_hfx%auto_ri%enabled) THEN
         CALL auto_ri_basis_from_first_geometry(first_geometry, ri_rs_hfx%ri_rs, ri_rs_hfx%auto_ri)
         CALL auto_ri_basis_from_density_matrix(qs_env, ri_rs_hfx, rho_ao, periodic)
      END IF

      ! 4. The columns of Z_lP give the dimension of the final RI basis, including AUTO_RI.
      CALL build_ri_rs_grid_and_Z_lP_gamma(qs_env, ri_rs_hfx%ri_rs, ri_rs_hfx%auto_ri, &
                                           matrix_s(1, 1)%matrix)
      CALL dbcsr_get_info(ri_rs_hfx%ri_rs%mat_Z_lP, nfullcols_total=n_RI)

      ! 5. Molecular AUTO_RI already owns the inverse metric. Otherwise build it in the RI basis.
      IF (ri_rs_hfx%auto_ri%enabled .AND. .NOT. periodic) THEN
         metric_inverse => ri_rs_hfx%auto_ri%M_pq_inv
      ELSE
         NULLIFY (ri_struct)
         CALL cp_fm_struct_create(ri_struct, context=blacs_env, nrow_global=n_RI, ncol_global=n_RI)
         CALL ri_2c_matrix_gamma(qs_env, fm_M, ri_struct, ri_metric, ri_rs_hfx%auto_ri)
         CALL cp_fm_struct_release(ri_struct)
         metric_inverse => fm_M(1, 1)
         CALL fm_regularized_metric_inverse(metric_inverse, ri_rs_hfx%regularization_RI)
      END IF

      ! 6. Ṽ = M⁺ V M⁺ with V_PQ = (P|v|Q) and the G = 0 factor m = (a + b) ξ − κ
      CALL exchange_interaction_in_ri_basis(qs_env, metric_inverse, potential_parameter, &
                                            ri_rs_hfx%auto_ri, ri_rs_hfx%ri_rs%mat_Z_lP, &
                                            ri_rs_hfx%matrix_V_aux, ri_rs_hfx%madelung_scale, unit_nr)
      CALL dbcsr_filter(ri_rs_hfx%matrix_V_aux, ri_rs_hfx%ri_rs%eps_filter)
      CALL cp_fm_release(fm_M)

      ! 7. Panels of grid rows with the memory budget for keeping Z_p Ṽ Zᵀ; AUTO_RI basis stored
      !    for later geometries
      CALL choose_grid_block_batches(ri_rs_hfx%ri_rs, para_env, cutoff=0.0_dp, &
                                     keep_all_panels=.TRUE., &
                                     kept_panels_bytes=ri_rs_hfx%panel_cache%planned_budget_bytes)
      CALL store_auto_ri_basis_of_first_geometry(first_geometry, ri_rs_hfx%auto_ri)

      time_setup = m_walltime() - t_start
      IF (unit_nr > 0) THEN
         CALL dbcsr_get_info(ri_rs_hfx%ri_rs%mat_phi_mu_l, nfullrows_total=n_grid)
         WRITE (unit_nr, '(T2,A,T75,F10.3)') &
            'RI-RS HFX: attenuation ω_RI of the erfc RI metric (bohr⁻¹)', ri_metric%omega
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
!> \brief AUTO_RI basis φ_p = Σ_P U_Pp φ_P from the density matrix P^σ. Later geometries reuse the
!>        contraction of the first geometry.
!> \param qs_env BLACS environment
!> \param ri_rs_hfx RI-RS setup of the geometry; the AUTO_RI basis on exit
!> \param rho_ao density matrix P^σ, indexed (spin, 1)
!> \param periodic the cell has a periodic direction
! **************************************************************************************************
   SUBROUTINE auto_ri_basis_from_density_matrix(qs_env, ri_rs_hfx, rho_ao, periodic)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_ri_rs_gamma_type), POINTER                :: ri_rs_hfx
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rho_ao
      LOGICAL, INTENT(IN)                                :: periodic

      INTEGER                                            :: ispin, n_ao
      TYPE(cp_3d_r_p_type), ALLOCATABLE                  :: D_cluster(:)
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_type), ALLOCATABLE                      :: density(:)

      IF (.NOT. ri_rs_hfx%ri_rs%use_auto_ri_of_first_geometry) THEN
         CALL get_qs_env(qs_env, blacs_env=blacs_env)
         CALL dbcsr_get_info(rho_ao(1, 1)%matrix, nfullrows_total=n_ao)
         ALLOCATE (density(SIZE(rho_ao, 1)))
         DO ispin = 1, SIZE(rho_ao, 1)
            CALL create_fm_in_context(density(ispin), blacs_env, n_ao, n_ao)
            CALL copy_dbcsr_to_fm(rho_ao(ispin, 1)%matrix, density(ispin))
            ! occupations between 0 and 1
            IF (SIZE(rho_ao, 1) == 1) CALL cp_fm_scale(0.5_dp, density(ispin))
         END DO
         CALL density_matrices_of_clusters(ri_rs_hfx%ri_rs, ri_rs_hfx%basis_set_AO, &
                                           ri_rs_hfx%auto_ri%max_atoms_optimization, density, D_cluster)
         CALL cp_fm_release(density)
      END IF
      CALL generate_auto_ri_basis(qs_env, ri_rs_hfx%auto_ri, ri_rs_hfx%ri_rs, ri_rs_hfx%basis_set_AO, &
                                  D_cluster, periodic)

   END SUBROUTINE auto_ri_basis_from_density_matrix

! **************************************************************************************************
!> \brief Reads DFT%XC%HF%RI_RS and sets the RI metric m(r) = erfc(ω_RI r)/r.
!> \param ri_rs_section DFT%XC%HF%RI_RS input section
!> \param periodic the cell has a periodic direction
!> \param ri_rs_hfx RI-RS HFX data; input values on exit
!> \param ri_metric RI metric m
! **************************************************************************************************
   SUBROUTINE read_hfx_ri_rs_gamma_section(ri_rs_section, periodic, ri_rs_hfx, ri_metric)
      TYPE(section_vals_type), POINTER                   :: ri_rs_section
      LOGICAL, INTENT(IN)                                :: periodic
      TYPE(hfx_ri_rs_gamma_type), POINTER                :: ri_rs_hfx
      TYPE(coulomb_operator_type), INTENT(OUT)           :: ri_metric

      LOGICAL                                            :: explicit

      CALL read_hfx_ri_rs_input(ri_rs_section, ri_rs_hfx)
      CALL section_vals_val_get(ri_rs_section, "RESTART_FILE_NAME", explicit=explicit)
      IF (explicit) CALL cp_abort(__LOCATION__, &
                                  "DFT%XC%HF%RI_RS%RESTART_FILE_NAME is implemented only with "// &
                                  "DFT%KPOINTS; remove it")

      IF (ri_rs_hfx%regularization_RI < 0.0_dp) ri_rs_hfx%regularization_RI = default_regularization_ri
      CALL read_ri_rs_input(ri_rs_hfx%ri_rs, ri_rs_section)
      IF (ri_rs_hfx%ri_rs%tikhonov < 0.0_dp) ri_rs_hfx%ri_rs%tikhonov = default_tikhonov

      CALL section_vals_val_get(ri_rs_section, "RI_CUTOFF_ATTENUATION", r_val=ri_metric%omega)
      CALL set_ri_rs_gamma_ri_metric(ri_metric, periodic)

   END SUBROUTINE read_hfx_ri_rs_gamma_section

END MODULE hfx_ri_rs_gamma
