!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Hartree-Fock exchange with the real-space resolution of the identity (RI-RS) without
!>        k-points: molecules and periodic cells at the Γ-point (DFT%XC%HF%RI_RS without
!>        DFT%KPOINTS). Indices: µ, ν AOs ϕ_µ (Γ-point: image sums); l, l' RI-RS grid points r_l;
!>        P, Q RI functions φ_P; σ spin. With the RI-RS fit (µν|m|P) ≈ Σ_l ϕ_µ(r_l) ϕ_ν(r_l) Z_lP
!>        of the RI metric m, M⁺ the regularized inverse of M_PQ = (P|m|Q), V_PQ = (P|v|Q) of the
!>        interaction v of HF%INTERACTION_POTENTIAL and the density matrix P^σ of the SCF,
!>
!>          K^σ = −α s ϕᵀ [(ϕ P^σ ϕᵀ) ∘ (Z M⁺ V M⁺ Zᵀ)] ϕ  [+ α s m S P^σ S],
!>          E_x = ½ Σ_σ Tr[P^σ K^σ],
!>
!>        α the fraction of HFX, s = 1/2 (RKS, P of both spins) or 1 (UKS), and the G = 0 term
!>        m = (a + b) ξ − κ of the interaction in 2D and 3D cells (ri_rs_gamma_exchange). K^σ is the
!>        exact derivative ∂E_x/∂P^σ. With AUTO_RI the φ_P are atom-local contractions
!>        φ_p = Σ_P U_Pp φ_P of a reference RI basis, fitted to the natural orbitals of P^σ as in
!>        the RI-RS HFX with k-points (a periodic cell: the k-point case with the k-point Γ only).
!>        The two top routines are lists of numbered steps: setup_hfx_ri_rs_gamma (once per
!>        geometry) and hfx_ri_rs_gamma_update_ks (every SCF step). Forces and stress are not
!>        implemented.
! **************************************************************************************************
MODULE hfx_ri_rs_gamma
   USE admm_types,                      ONLY: get_admm_env
   USE auto_ri_basis_optimization,      ONLY: create_auto_ri_reference_pool,&
                                              generate_auto_ri_basis
   USE auto_ri_types,                   ONLY: read_auto_ri_input
   USE cell_types,                      ONLY: cell_type
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_add, dbcsr_complete_redistribute, dbcsr_copy, dbcsr_create, dbcsr_desymmetrize, &
        dbcsr_filter, dbcsr_get_info, dbcsr_p_type, dbcsr_release, dbcsr_set, dbcsr_type, &
        dbcsr_type_no_symmetry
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
   USE hfx_ri_rs_gamma_types,           ONLY: hfx_ri_rs_gamma_release,&
                                              hfx_ri_rs_gamma_type
   USE hfx_ri_rs_kp,                    ONLY: auto_ri_rebuild_is_due
   USE hfx_types,                       ONLY: hfx_type
   USE input_constants,                 ONLY: do_potential_short,&
                                              do_potential_truncated
   USE input_section_types,             ONLY: section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: dp
   USE kpoint_types,                    ONLY: kpoint_type
   USE machine,                         ONLY: m_walltime
   USE mathlib,                         ONLY: erfc_cutoff
   USE message_passing,                 ONLY: mp_para_env_type
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE particle_methods,                ONLY: get_particle_set
   USE particle_types,                  ONLY: particle_type
   USE physcon,                         ONLY: angstrom
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_integral_utils,               ONLY: basis_set_list_setup
   USE qs_interactions,                 ONLY: init_interaction_radii_orb_basis
   USE qs_kind_types,                   ONLY: qs_kind_type
   USE qs_mo_types,                     ONLY: get_mo_set,&
                                              mo_set_type
   USE ri_rs_api,                       ONLY: &
        add_madelung_exchange_term, auto_ri_basis_from_first_geometry, &
        build_ri_rs_grid_and_Z_lP_gamma, bytes_per_GB, choose_grid_block_batches, &
        create_ao_matrix_in_phi_layout, discard_auto_ri_basis_of_first_geometry, &
        exchange_interaction_in_ri_basis, exchange_matrix_gamma, read_ri_rs_input, &
        ri_2c_matrix_gamma, ri_rs_first_geometry_type, ri_rs_set_basis_and_parallel_environment, &
        store_auto_ri_basis_of_first_geometry
   USE ri_rs_types,                     ONLY: grid_panel_cache_release
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'hfx_ri_rs_gamma'

   PUBLIC :: hfx_ri_rs_gamma_update_ks, hfx_ri_rs_gamma_release_kept_panels

   ! Defaults of the negative input values, those of the Γ-only and molecular RI-RS GW:
   ! TIKHONOV, REGULARIZATION_RI (ε of the smooth inverse of the RI metric) and the attenuation
   ! ω_RI (bohr⁻¹) of the erfc(ω_RI r)/r RI metric of periodic cells
   REAL(KIND=dp), PARAMETER, PRIVATE :: default_tikhonov = 1.0E-8_dp, &
                                        default_regularization_ri = 1.0E-6_dp, &
                                        default_omega_ri_metric = 0.8_dp
   ! range of the erfc(ω_RI r)/r RI metric: images with a value below this are left out
   REAL(KIND=dp), PARAMETER, PRIVATE :: eps_ri_metric_range = 1.0E-10_dp

CONTAINS

! **************************************************************************************************
!> \brief Adds the RI-RS HFX matrix K^σ_µν of the density matrix P^σ_µν to the Kohn-Sham matrix
!>        and the HFX energy E_x to ehfx, at the Γ-point or for a molecule. Every step carries
!>        its formula; the indices are defined in the module header.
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
! **************************************************************************************************
   SUBROUTINE hfx_ri_rs_gamma_update_ks(qs_env, ri_rs_hfx, ri_rs_section, first_geometry, ks_matrix, &
                                        rho_ao, ehfx, geometry_did_change, hf_fraction, &
                                        potential_parameter)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_ri_rs_gamma_type), POINTER                :: ri_rs_hfx
      TYPE(section_vals_type), POINTER                   :: ri_rs_section
      TYPE(ri_rs_first_geometry_type), INTENT(INOUT)     :: first_geometry
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: ks_matrix, rho_ao
      REAL(KIND=dp), INTENT(INOUT)                       :: ehfx
      LOGICAL, INTENT(IN)                                :: geometry_did_change
      REAL(KIND=dp), INTENT(IN)                          :: hf_fraction
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential_parameter

      CHARACTER(LEN=*), PARAMETER :: routineN = 'hfx_ri_rs_gamma_update_ks'

      INTEGER                                            :: handle, ipan, ispin, n_kept, &
                                                            n_ks_builds, nspins, unit_nr
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: pan_first, pan_last
      REAL(KIND=dp)                                      :: alpha_s, e_spin, kept_GB, t_start, &
                                                            time_builds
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
      !    Ṽ = M⁺ V M⁺, the G = 0 factor m = (a + b) ξ − κ and the panels of the grid
      IF (geometry_did_change .OR. .NOT. ASSOCIATED(ri_rs_hfx)) THEN
         CALL setup_hfx_ri_rs_gamma(qs_env, ri_rs_hfx, ri_rs_section, first_geometry, rho_ao, &
                                    potential_parameter)
      END IF

      ! AUTO_RI%REBUILD_INTERVAL N > 0: after every N SCF steps, step 1 is repeated with the
      ! AUTO_RI basis φ_P fitted to the current density matrix P^σ
      n_ks_builds = ri_rs_hfx%n_ks_builds
      IF (ri_rs_hfx%auto_ri%enabled) THEN
         IF (auto_ri_rebuild_is_due(qs_env, n_ks_builds, ri_rs_hfx%auto_ri_rebuild_interval, &
                                    ri_rs_hfx%auto_ri_rebuild_eps_scf_factor, &
                                    ri_rs_hfx%ri_rs%use_auto_ri_of_first_geometry, .FALSE.)) THEN
            IF (ri_rs_hfx%ri_rs%unit_nr > 0) WRITE (ri_rs_hfx%ri_rs%unit_nr, '(T2,A,T71,I10)') &
               "AUTO_RI| RI basis built again after Kohn-Sham builds", n_ks_builds
            time_builds = ri_rs_hfx%time_builds
            CALL discard_auto_ri_basis_of_first_geometry(first_geometry)
            CALL setup_hfx_ri_rs_gamma(qs_env, ri_rs_hfx, ri_rs_section, first_geometry, rho_ao, &
                                       potential_parameter)
            ri_rs_hfx%n_ks_builds = n_ks_builds
            ri_rs_hfx%time_builds = time_builds
         END IF
      END IF

      ! α = 0 (V_xc of a post-SCF GW or RPA step): K^σ = 0 and E_x = 0, nothing to add
      IF (hf_fraction == 0.0_dp) THEN
         CALL timestop(handle)
         RETURN
      END IF

      t_start = m_walltime()
      CALL get_qs_env(qs_env, para_env=para_env)
      unit_nr = ri_rs_hfx%ri_rs%unit_nr
      nspins = SIZE(rho_ao, 1)
      CPASSERT(nspins == ri_rs_hfx%nspins)
      ! α s: s = 1/2 for RKS with the density matrix of both spins, 1 for UKS
      alpha_s = hf_fraction*ri_rs_hfx%spin_factor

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

      ! 3. Exchange matrices on the grid, one pass over the panels for all spins,
      !
      !      K^σ = −α s ϕᵀ [(ϕ P^σ ϕᵀ) ∘ (Z Ṽ Zᵀ)] ϕ
      !
      !    the panels Z_p Ṽ Zᵀ that fit the memory are kept for the next SCF steps; the plan
      !    leaves room for all of them if it can (budget per rank kept_GB)
      CALL choose_grid_block_batches(ri_rs_hfx%ri_rs, para_env, pan_first, pan_last, 0.0_dp, &
                                     keep_all_panels=.TRUE., kept_panels_GB=kept_GB)
      ri_rs_hfx%panel_cache%planned_budget_bytes = kept_GB*bytes_per_GB
      CALL exchange_matrix_gamma(ri_rs_hfx%ri_rs, P_phi, ri_rs_hfx%matrix_V_aux, K_phi_p, &
                                 -alpha_s, ri_rs_hfx%eps_filter, para_env, pan_first, pan_last, &
                                 panel_cache=ri_rs_hfx%panel_cache)

      ! 4. G = 0 term of the interaction, K^σ += α s m S P^σ S, m = (a + b) ξ − κ, then K^σ on
      !    the blocks of the Kohn-Sham matrix, added to it, and the energy
      !
      !      E_x = ½ Σ_σ Tr[P^σ K^σ]
      !
      IF (ri_rs_hfx%madelung_scale /= 0.0_dp) THEN
         IF (ri_rs_hfx%admm) THEN
            CALL get_admm_env(qs_env%admm_env, matrix_s_aux_fit_kp=matrix_s)
         ELSE
            CALL get_qs_env(qs_env, matrix_s_kp=matrix_s)
         END IF
         CALL dbcsr_create(S_nosym, template=P_nosym(1))
         CALL dbcsr_desymmetrize(matrix_s(1, 1)%matrix, S_nosym)
      END IF
      DO ispin = 1, nspins
         CALL dbcsr_create(K_nosym, template=P_nosym(ispin))
         CALL dbcsr_complete_redistribute(K_phi(ispin), K_nosym)
         IF (ri_rs_hfx%madelung_scale /= 0.0_dp) THEN
            CALL add_madelung_exchange_term(S_nosym, P_nosym(ispin), K_nosym, &
                                            alpha_s*ri_rs_hfx%madelung_scale, ri_rs_hfx%eps_filter)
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
      DEALLOCATE (P_nosym, P_phi, K_phi, K_phi_p, pan_first, pan_last)

      ri_rs_hfx%n_ks_builds = ri_rs_hfx%n_ks_builds + 1
      ri_rs_hfx%time_builds = ri_rs_hfx%time_builds + m_walltime() - t_start
      IF (unit_nr > 0 .AND. ri_rs_hfx%n_ks_builds == 1) THEN
         WRITE (unit_nr, '(T2,A,T58,A,F7.1,A)') 'RI-RS HFX: first exchange build,', &
            ' Execution time', m_walltime() - t_start, ' s'
         logger => cp_get_default_logger()
         IF (logger%iter_info%print_level >= medium_print_level) THEN
            n_kept = 0
            DO ipan = 1, SIZE(ri_rs_hfx%panel_cache%panel)
               IF (ASSOCIATED(ri_rs_hfx%panel_cache%panel(ipan)%matrix)) n_kept = n_kept + 1
            END DO
            WRITE (unit_nr, '(T2,A,T66,I5,A,I6)') 'RI-RS HFX: panels Z_p Ṽ Zᵀ kept for the SCF', &
               n_kept, ' of', SIZE(ri_rs_hfx%panel_cache%panel)
            WRITE (unit_nr, '(T2,A,T71,F10.3)') 'RI-RS HFX: memory of the kept panels per MPI process (GB)', &
               ri_rs_hfx%panel_cache%kept_bytes/bytes_per_GB
         END IF
      END IF

      CALL timestop(handle)

   END SUBROUTINE hfx_ri_rs_gamma_update_ks

! **************************************************************************************************
!> \brief Releases the panels Z_p Ṽ Zᵀ that the RI-RS HFX without k-points keeps between its
!>        exchange builds, so that a post-SCF RI-RS step (GW, RPA) plans its grid batches with
!>        that memory. The next exchange build finds the cache empty and fills it again.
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
!> \brief Set-up of the RI-RS HFX without k-points for one geometry. Every step carries its
!>        formula.
!> \param qs_env cell, atoms, basis sets, overlap and BLACS environment
!> \param ri_rs_hfx RI-RS HFX data; released if associated, and allocated here
!> \param ri_rs_section DFT%XC%HF%RI_RS input section
!> \param first_geometry AUTO_RI basis of the first geometry: used at later geometries, stored at
!>        the first one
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
      INTEGER                                            :: handle, ikind, n_grid, n_panels_plain, &
                                                            natom, nkind, unit_nr
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: pan_first, pan_last, sizes_RI
      LOGICAL                                            :: periodic
      REAL(KIND=dp)                                      :: t_start
      TYPE(cell_type), POINTER                           :: cell
      TYPE(coulomb_operator_type)                        :: ri_metric
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_struct_type), POINTER                   :: ri_struct
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: fm_M
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL timeset(routineN, handle)
      t_start = m_walltime()

      CALL hfx_ri_rs_gamma_release(ri_rs_hfx)
      ALLOCATE (ri_rs_hfx)

      CALL get_qs_env(qs_env, para_env=para_env, blacs_env=blacs_env, dft_control=dft_control, &
                      cell=cell, particle_set=particle_set, qs_kind_set=qs_kind_set, &
                      nkind=nkind, natom=natom)
      unit_nr = cp_logger_get_default_io_unit(cp_get_default_logger())
      periodic = ANY(cell%perd /= 0)
      ri_rs_hfx%nspins = dft_control%nspins
      ri_rs_hfx%spin_factor = MERGE(0.5_dp, 1.0_dp, dft_control%nspins == 1)
      ri_rs_hfx%admm = dft_control%do_admm

      ! 1. Input section DFT%XC%HF%RI_RS and the RI metric m: erfc(ω_RI r)/r for periodic cells,
      !    θ(R_c − r)/r for molecules
      CALL read_hfx_ri_rs_gamma_section(ri_rs_section, periodic, ri_rs_hfx, ri_metric)

      ! 2. AO basis ϕ_µ (AUX_FIT with ADMM) and RI basis φ_P (RI_AUX; with AUTO_RI the reference
      !    basis, created here if not given), the ranks and the geometry
      IF (ri_rs_hfx%admm) THEN
         ao_basis_type = "AUX_FIT"
         CALL get_admm_env(qs_env%admm_env, matrix_s_aux_fit_kp=matrix_s)
      ELSE
         ao_basis_type = "ORB"
         CALL get_qs_env(qs_env, matrix_s_kp=matrix_s)
      END IF
      IF (ri_rs_hfx%auto_ri%enabled) THEN
         ! the reference RI metric of a molecule is regularized as in the molecular RI-RS GW, the
         ! one of a periodic cell is not, as with k-points
         ri_rs_hfx%auto_ri%regularization_reference_metric = &
            MERGE(0.0_dp, ri_rs_hfx%regularization_RI, periodic)
         CALL create_auto_ri_reference_pool(qs_env, TRIM(ao_basis_type), ri_rs_hfx%auto_ri, &
                                            ri_metric, para_env, unit_nr)
      END IF
      ALLOCATE (ri_rs_hfx%basis_set_AO(nkind), ri_rs_hfx%basis_set_RI(nkind))
      CALL basis_set_list_setup(ri_rs_hfx%basis_set_AO, TRIM(ao_basis_type), qs_kind_set)
      CALL basis_set_list_setup(ri_rs_hfx%basis_set_RI, "RI_AUX", qs_kind_set)
      DO ikind = 1, nkind
         IF (.NOT. ASSOCIATED(ri_rs_hfx%basis_set_RI(ikind)%gto_basis_set)) THEN
            CALL cp_abort(__LOCATION__, "DFT%XC%HF%RI_RS without k-points needs an RI basis: "// &
                          "BASIS_SET RI_AUX in every KIND")
         END IF
         ! radii of the RI functions for the screening of the two-centre integrals
         CALL init_interaction_radii_orb_basis(ri_rs_hfx%basis_set_RI(ikind)%gto_basis_set, &
                                               ri_rs_hfx%eps_filter)
      END DO
      CALL get_qs_env(qs_env, atomic_kind_set=ri_rs_hfx%ri_rs%atomic_kind_set, &
                      cell=ri_rs_hfx%ri_rs%cell, particle_set=ri_rs_hfx%ri_rs%particle_set)
      CALL ri_rs_set_basis_and_parallel_environment(ri_rs_hfx%ri_rs, para_env, unit_nr, &
                                                    ri_rs_hfx%basis_set_AO, &
                                                    ri_rs_hfx%basis_set_RI, ri_metric, .FALSE.)
      ri_rs_hfx%ri_rs%eps_filter = ri_rs_hfx%eps_filter
      ri_rs_hfx%ri_rs%restart_prefix = ""
      ri_rs_hfx%ri_rs%write_Z_lP_restart = .FALSE.
      ri_rs_hfx%ri_rs%cutoff_radius_w0 = -1.0_dp
      ! tie rule of the grid selection as in the Γ-only RI-RS GW (grids copied to translated images)
      ri_rs_hfx%ri_rs%grid_opt%reproducible_ties = periodic

      ! 3. AUTO_RI: contraction U_Pp of the first geometry, or fitted to the natural orbitals of
      !    P^σ (natural_orbitals_gamma), φ_p = Σ_P U_Pp φ_P
      IF (ri_rs_hfx%auto_ri%enabled) THEN
         CALL auto_ri_basis_from_first_geometry(first_geometry, ri_rs_hfx%ri_rs, ri_rs_hfx%auto_ri)
         CALL auto_ri_basis_from_natural_orbitals(qs_env, ri_rs_hfx, matrix_s, rho_ao, periodic)
         ri_rs_hfx%n_RI = SUM(ri_rs_hfx%auto_ri%sizes_opt_RI)
      ELSE
         ALLOCATE (sizes_RI(natom))
         CALL get_particle_set(particle_set, qs_kind_set, nsgf=sizes_RI, basis=ri_rs_hfx%basis_set_RI)
         ri_rs_hfx%n_RI = SUM(sizes_RI)
         DEALLOCATE (sizes_RI)
      END IF

      ! 4. RI metric M_PQ = Σ_T (P|m|Q T) and its smooth regularized inverse,
      !
      !      M⁺ = U diag(λ/(λ² + µ²)) Uᵀ,   µ = ε Tr M/n
      !
      !    with AUTO_RI M_pq = Σ_PQ U_Pp M_PQ U_Qq; a molecule with AUTO_RI takes the inverse
      !    of the molecular AUTO_RI basis, as the molecular RI-RS GW
      NULLIFY (ri_struct)
      CALL cp_fm_struct_create(ri_struct, context=blacs_env, nrow_global=ri_rs_hfx%n_RI, &
                               ncol_global=ri_rs_hfx%n_RI)
      IF (ri_rs_hfx%auto_ri%enabled .AND. .NOT. periodic) THEN
         ALLOCATE (fm_M(1, 1))
         CALL cp_fm_create(fm_M(1, 1), ri_struct)
         CALL cp_fm_to_fm(ri_rs_hfx%auto_ri%M_pq_inv, fm_M(1, 1))
      ELSE
         CALL ri_2c_matrix_gamma(qs_env, fm_M, ri_struct, ri_metric, ri_rs_hfx%auto_ri)
         CALL fm_regularized_metric_inverse(fm_M(1, 1), ri_rs_hfx%regularization_RI)
      END IF
      CALL cp_fm_struct_release(ri_struct)

      ! 5. RI-RS grid r_l, AO values ϕ_µ(r_l) and fit coefficients Z_lP,
      !
      !      (µν|m|P) ≈ Σ_l ϕ_µ(r_l) ϕ_ν(r_l) Z_lP
      !
      CALL build_ri_rs_grid_and_Z_lP_gamma(qs_env, ri_rs_hfx%ri_rs, ri_rs_hfx%auto_ri, &
                                           matrix_s(1, 1)%matrix)

      ! 6. Interaction in the RI basis and the G = 0 factor m = (a + b) ξ − κ,
      !
      !      Ṽ = M⁺ V M⁺
      !
      CALL exchange_interaction_in_ri_basis(qs_env, fm_M(1, 1), potential_parameter, &
                                            ri_rs_hfx%auto_ri, ri_rs_hfx%ri_rs%mat_Z_lP, &
                                            ri_rs_hfx%matrix_V_aux, ri_rs_hfx%madelung_scale, unit_nr)
      ri_rs_hfx%V_aux_built = .TRUE.
      CALL dbcsr_filter(ri_rs_hfx%matrix_V_aux, ri_rs_hfx%eps_filter)
      CALL cp_fm_release(fm_M)

      ! 7. Panels of grid rows for the exchange builds (kept in ri_rs), with room for keeping all
      !    panels Z_p Ṽ Zᵀ if it fits, and the AUTO_RI basis of the first geometry for the later ones
      CALL choose_grid_block_batches(ri_rs_hfx%ri_rs, para_env, pan_first, pan_last, 0.0_dp, &
                                     keep_all_panels=.TRUE., n_panels_plain=n_panels_plain)
      CALL store_auto_ri_basis_of_first_geometry(first_geometry, ri_rs_hfx%auto_ri)

      ri_rs_hfx%time_setup = m_walltime() - t_start
      IF (unit_nr > 0) THEN
         CALL dbcsr_get_info(ri_rs_hfx%ri_rs%mat_phi_mu_l, nfullrows_total=n_grid)
         IF (periodic) THEN
            WRITE (unit_nr, '(T2,A,T71,F10.3)') &
               'RI-RS HFX: attenuation ω_RI of the erfc RI metric (bohr⁻¹)', ri_metric%omega
         ELSE
            WRITE (unit_nr, '(T2,A,T71,F10.3)') &
               'RI-RS HFX: radius of the truncated Coulomb RI metric (Å)', &
               ri_metric%cutoff_radius*angstrom
         END IF
         WRITE (unit_nr, '(T2,A,T71,I10)') 'RI-RS HFX: RI-RS grid points', n_grid
         WRITE (unit_nr, '(T2,A,T71,I10)') 'RI-RS HFX: RI basis functions', ri_rs_hfx%n_RI
         WRITE (unit_nr, '(T2,A,T71,I10)') 'RI-RS HFX: grid panels', SIZE(pan_first)
         IF (n_panels_plain /= SIZE(pan_first)) WRITE (unit_nr, '(T2,A,T71,I10)') &
            'RI-RS HFX: grid panels without room for keeping them', n_panels_plain
         WRITE (unit_nr, '(T2,A,T58,A,F7.1,A)') 'RI-RS HFX: set-up of the geometry,', &
            ' Execution time', ri_rs_hfx%time_setup, ' s'
         WRITE (unit_nr, '(A)') ' '
      END IF
      DEALLOCATE (pan_first, pan_last)

      CALL timestop(handle)

   END SUBROUTINE setup_hfx_ri_rs_gamma

! **************************************************************************************************
!> \brief AUTO_RI basis φ_p = Σ_P U_Pp φ_P of the geometry. First geometry: fitted to the products
!>        of the natural orbitals of the density matrix as the RI-RS HFX with k-points,
!>
!>          S P^σ S C^σ = S C^σ diag(n^σ),
!>
!>        with the occupations n^σ in descending order; the orbitals of the electrons of the spin
!>        count as occupied, with the energy -1, the others as empty, with the energy +1, so that
!>        all energy weights of AUTO_RI are equal. Later geometries: the contraction of the first
!>        geometry (ri_rs%use_auto_ri_of_first_geometry).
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

      IF (ri_rs_hfx%ri_rs%unit_nr > 0 .AND. .NOT. ri_rs_hfx%ri_rs%use_auto_ri_of_first_geometry) THEN
         WRITE (ri_rs_hfx%ri_rs%unit_nr, '(T2,A)') &
            "AUTO_RI| RI basis from the natural orbitals of the density matrix"
      END IF
      CALL get_qs_env(qs_env, blacs_env=blacs_env, mos=mos)
      nspins = ri_rs_hfx%nspins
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

   END SUBROUTINE auto_ri_basis_from_natural_orbitals

! **************************************************************************************************
!> \brief Reads DFT%XC%HF%RI_RS for the RI-RS HFX without k-points and sets the RI metric:
!>        erfc(ω_RI r)/r (RI_CUTOFF_ATTENUATION, default 0.8 bohr⁻¹) for periodic cells and
!>        θ(R_c − r)/r (CUTOFF_RADIUS_RI, default 3 Å) for molecules, as the Γ-only and molecular
!>        RI-RS GW. Keywords without effect here abort.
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
      TYPE(section_vals_type), POINTER                   :: auto_ri_section

      ! AUTO_RI: the products of all pairs of occupied natural orbitals are fitted (E_x)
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
      CALL section_vals_val_get(ri_rs_section, "RESTART_FILE_NAME", explicit=explicit)
      IF (explicit) CALL cp_abort(__LOCATION__, &
                                  "DFT%XC%HF%RI_RS%RESTART_FILE_NAME is implemented only with "// &
                                  "DFT%KPOINTS; remove it")

      CALL section_vals_val_get(ri_rs_section, "EPS_FILTER", r_val=ri_rs_hfx%eps_filter)
      CALL section_vals_val_get(ri_rs_section, "REGULARIZATION_RI", &
                                r_val=ri_rs_hfx%regularization_RI)
      IF (ri_rs_hfx%regularization_RI < 0.0_dp) ri_rs_hfx%regularization_RI = default_regularization_ri
      CALL read_ri_rs_input(ri_rs_hfx%ri_rs, ri_rs_section)
      IF (ri_rs_hfx%ri_rs%tikhonov < 0.0_dp) ri_rs_hfx%ri_rs%tikhonov = default_tikhonov

      IF (periodic) THEN
         CALL section_vals_val_get(ri_rs_section, "CUTOFF_RADIUS_RI", explicit=explicit)
         IF (explicit) CALL cp_abort(__LOCATION__, &
                                     "DFT%XC%HF%RI_RS%CUTOFF_RADIUS_RI has no effect in a "// &
                                     "periodic cell, whose RI metric is set by "// &
                                     "RI_CUTOFF_ATTENUATION; remove it")
         ! m(r) = erfc(ω_RI r)/r
         CALL section_vals_val_get(ri_rs_section, "RI_CUTOFF_ATTENUATION", r_val=ri_metric%omega)
         IF (.NOT. (ri_metric%omega > 0.0_dp)) ri_metric%omega = default_omega_ri_metric
         ri_metric%potential_type = do_potential_short
         CALL erfc_cutoff(eps_ri_metric_range, ri_metric%omega, ri_metric%cutoff_radius)
         ri_metric%filename = ""
      ELSE
         CALL section_vals_val_get(ri_rs_section, "RI_CUTOFF_ATTENUATION", explicit=explicit)
         IF (explicit) CALL cp_abort(__LOCATION__, &
                                     "DFT%XC%HF%RI_RS%RI_CUTOFF_ATTENUATION has no effect for a "// &
                                     "molecule, whose RI metric is set by CUTOFF_RADIUS_RI; "// &
                                     "remove it")
         ! m(r) = θ(R_c − r)/r
         CALL section_vals_val_get(ri_rs_section, "CUTOFF_RADIUS_RI", r_val=ri_metric%cutoff_radius)
         ri_metric%potential_type = do_potential_truncated
         ri_metric%filename = "t_c_g.dat"
         ri_metric%omega = 0.0_dp
      END IF

   END SUBROUTINE read_hfx_ri_rs_gamma_section

END MODULE hfx_ri_rs_gamma
