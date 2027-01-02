!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Routines shared by the RI-RS Hartree-Fock exchange with k-points (hfx_ri_rs_kp) and
!>        without k-points (hfx_ri_rs_gamma)
! **************************************************************************************************
MODULE hfx_ri_rs_common
   USE admm_types,                      ONLY: get_admm_env
   USE auto_ri_basis_optimization,      ONLY: create_auto_ri_reference_pool
   USE auto_ri_types,                   ONLY: read_auto_ri_input
   USE basis_set_types,                 ONLY: gto_basis_set_p_type
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_get_readonly_block_p,&
                                              dbcsr_iterator_blocks_left,&
                                              dbcsr_iterator_next_block,&
                                              dbcsr_iterator_readonly_start,&
                                              dbcsr_iterator_stop,&
                                              dbcsr_iterator_type,&
                                              dbcsr_p_type,&
                                              dbcsr_type
   USE cp_dbcsr_contrib,                ONLY: dbcsr_get_block_diag
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_get_default_io_unit
   USE hfx_ri_rs_types,                 ONLY: hfx_ri_rs_base_type
   USE input_section_types,             ONLY: section_vals_get,&
                                              section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: dp
   USE message_passing,                 ONLY: mp_para_env_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_integral_utils,               ONLY: basis_set_list_setup
   USE qs_interactions,                 ONLY: init_interaction_radii_orb_basis
   USE qs_kind_types,                   ONLY: qs_kind_type
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
   USE qs_scf_types,                    ONLY: qs_scf_env_type
   USE qs_upf_inverse_scf,              ONLY: qs_upf_inverse_scf_active
   USE ri_rs_api,                       ONLY: ri_rs_first_geometry_type,&
                                              ri_rs_set_basis_and_parallel_environment
   USE scf_control_types,               ONLY: scf_control_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'hfx_ri_rs_common'

   PUBLIC :: read_hfx_ri_rs_input, ao_basis_overlap, setup_hfx_ri_rs_basis, &
             discard_auto_ri_basis_if_orbitals_changed

   ! The density matrix of the SCF is good enough for the final AUTO_RI basis, if the convergence measure of the
   ! SCF (Convergence in the output) is smaller than this value
   REAL(KIND=dp), PARAMETER, PRIVATE :: scf_convergence_for_auto_ri_basis = 0.1_dp

CONTAINS

! **************************************************************************************************
!> \brief HFX options common to the two RI-RS implementations, before applying method defaults
!> \param ri_rs_section DFT%XC%HF%RI_RS
!> \param hfx exchange settings, including the optional AUTO_RI section
! **************************************************************************************************
   SUBROUTINE read_hfx_ri_rs_input(ri_rs_section, hfx)
      TYPE(section_vals_type), POINTER                   :: ri_rs_section
      CLASS(hfx_ri_rs_base_type), INTENT(INOUT)          :: hfx

      LOGICAL                                            :: explicit
      TYPE(section_vals_type), POINTER                   :: auto_ri_section

      CALL section_vals_val_get(ri_rs_section, "CUTOFF_RADIUS_RL_W", explicit=explicit)
      IF (explicit) CALL cp_abort(__LOCATION__, &
                                  "DFT%XC%HF%RI_RS%CUTOFF_RADIUS_RL_W has no effect in RI-RS "// &
                                  "Hartree-Fock exchange; remove it")
      CALL section_vals_val_get(ri_rs_section, "EPS_FILTER", r_val=hfx%ri_rs%eps_filter)
      CALL section_vals_val_get(ri_rs_section, "REGULARIZATION_RI", r_val=hfx%regularization_RI)
      auto_ri_section => section_vals_get_subs_vals(ri_rs_section, "AUTO_RI")
      CALL read_auto_ri_input(hfx%auto_ri, auto_ri_section)
   END SUBROUTINE read_hfx_ri_rs_input

! **************************************************************************************************
!> \brief AO basis and overlap used for exchange, including ADMM
!> \param qs_env SCF environment
!> \param matrix_s overlap images S(R), indexed (1, image)
!> \param ao_basis_type "ORB" or "AUX_FIT"
!> \param sab_ao neighbour list of S(R)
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
         CALL get_qs_env(qs_env, matrix_metric_kp=matrix_s, sab_orb=sab_ao)
      END IF
   END SUBROUTINE ao_basis_overlap

! **************************************************************************************************
!> \brief AUTO_RI is optimized for the orbitals with which the SCF of the first geometry starts, normally
!>        those of a converged PBE calculation. If the orbitals change strongly during this SCF, i.e. if
!>        largest_change_of_atomic_density_matrices is larger than MAX_CHANGE_DENSITY_MATRIX, the RI basis
!>        is optimized once more. All later steps and geometries use this basis. With ultrasoft
!>        pseudopotentials and k-points, P_μν(R) is zero (hfx_ri_upf_state), and the first basis is kept.
!> \param qs_env SCF environment
!> \param first_geometry AUTO_RI basis and RI-RS grid of the first geometry, removed here if they are optimized again
!> \param rho_ao density matrix P_μν(R) of this SCF step, indexed (spin, image)
!> \param density_matrix_of_atoms density matrix for which AUTO_RI was optimized (hfx_ri_rs_base_type)
!> \param max_change largest allowed change of the density matrix of an atom
!> \param full_scf_step no energy-only step (line search) and no calculation of forces
!> \param rebuild whether to repeat the setup of the exchange for this geometry
! **************************************************************************************************
   SUBROUTINE discard_auto_ri_basis_if_orbitals_changed(qs_env, first_geometry, rho_ao, density_matrix_of_atoms, &
                                                        max_change, full_scf_step, rebuild)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(ri_rs_first_geometry_type), INTENT(INOUT)     :: first_geometry
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rho_ao
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: density_matrix_of_atoms
      REAL(KIND=dp), INTENT(IN)                          :: max_change
      LOGICAL, INTENT(IN)                                :: full_scf_step
      LOGICAL, INTENT(OUT)                               :: rebuild

      INTEGER                                            :: unit_nr
      REAL(KIND=dp)                                      :: change
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(qs_scf_env_type), POINTER                     :: scf_env
      TYPE(scf_control_type), POINTER                    :: scf_control

      rebuild = .FALSE.
      ! without AUTO_RI no contraction U_Pp is stored
      IF (first_geometry%auto_ri_basis_is_final .OR. .NOT. ALLOCATED(first_geometry%U_Pp_atom)) RETURN
      ! scf_convergence_available: the SCF of this geometry has ended
      IF (.NOT. full_scf_step .OR. qs_env%run_rtp .OR. qs_env%scf_convergence_available) RETURN
      CALL get_qs_env(qs_env, scf_env=scf_env, scf_control=scf_control, para_env=para_env)
      IF (.NOT. ASSOCIATED(scf_env)) RETURN
      ! below EPS_SCF the SCF has ended: its energy belongs to the present RI basis
      IF (scf_env%iter_delta >= scf_convergence_for_auto_ri_basis .OR. &
          scf_env%iter_delta < scf_control%eps_scf) RETURN

      CALL ao_basis_overlap(qs_env, matrix_s)
      ! image 1 is the cell R = 0
      change = largest_change_of_atomic_density_matrices(rho_ao(:, 1), density_matrix_of_atoms, &
                                                         matrix_s(1, 1)%matrix, para_env)
      rebuild = change > max_change
      IF (.NOT. rebuild) RETURN

      ! the next setup optimizes the AUTO_RI basis and the RI-RS grid for its functions again and stores both
      first_geometry = ri_rs_first_geometry_type(forces_in_run=first_geometry%forces_in_run, &
                                                 auto_ri_basis_is_final=.TRUE.)
      unit_nr = cp_logger_get_default_io_unit(cp_get_default_logger())
      IF (unit_nr > 0) WRITE (unit_nr, '(/,T2,A,T71,F10.3)') &
         "AUTO_RI| RI basis optimized again, change of an atomic density matrix:", change

   END SUBROUTINE discard_auto_ri_basis_if_orbitals_changed

! **************************************************************************************************
!> \brief Largest change of the density matrix of an atom A since an earlier density matrix P⁰,
!>
!>          max_A ½ Σ_σ Σ_μνλκ ΔD^σ_μν S_νλ ΔD^σ_λκ S_κμ ,   ΔD^σ = D^σ - D⁰^σ ,   μ, ν, λ, κ on atom A
!>
!>        with the density matrix D^σ of the occupations 0 <= n_i <= 1: D^σ = P^σ, or P/2 for closed shells.
!>        For all AOs instead of those of one atom, this is the number of electrons that have moved from
!>        occupied to empty orbitals. The blocks of single atoms are enough to see a strong change and need
!>        no matrix product between different atoms.
!> \param density_matrix P_μν(R=0), indexed (spin)
!> \param density_matrix_of_atoms P⁰_μν(R=0), μ and ν on the same atom, indexed (spin)
!> \param overlap S_μν(R=0)
!> \param para_env ...
!> \return the largest change of all atoms
! **************************************************************************************************
   FUNCTION largest_change_of_atomic_density_matrices(density_matrix, density_matrix_of_atoms, overlap, para_env) &
      RESULT(largest_change)
      TYPE(dbcsr_p_type), DIMENSION(:), INTENT(IN)       :: density_matrix, density_matrix_of_atoms
      TYPE(dbcsr_type), INTENT(IN)                       :: overlap
      TYPE(mp_para_env_type), INTENT(IN)                 :: para_env
      REAL(KIND=dp)                                      :: largest_change

      INTEGER                                            :: iatom, ispin, jatom, nspins
      LOGICAL                                            :: found_P, found_P_start, found_S
      REAL(KIND=dp)                                      :: change
      REAL(KIND=dp), ALLOCATABLE                         :: dP_S(:, :)
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: P, P_start, S
      TYPE(dbcsr_iterator_type)                          :: iter

      nspins = SIZE(density_matrix)
      largest_change = 0.0_dp
      CALL dbcsr_iterator_readonly_start(iter, density_matrix_of_atoms(1)%matrix)
      DO WHILE (dbcsr_iterator_blocks_left(iter))
         CALL dbcsr_iterator_next_block(iter, iatom, jatom)
         CALL dbcsr_get_readonly_block_p(overlap, iatom, iatom, S, found_S)
         change = 0.0_dp
         DO ispin = 1, nspins
            CALL dbcsr_get_readonly_block_p(density_matrix_of_atoms(ispin)%matrix, iatom, iatom, P_start, found_P_start)
            CALL dbcsr_get_readonly_block_p(density_matrix(ispin)%matrix, iatom, iatom, P, found_P)
            CPASSERT(iatom == jatom .AND. found_S .AND. found_P_start .AND. found_P)
            ALLOCATE (dP_S, SOURCE=MATMUL(P - P_start, S))
            ! ½ for D = P, and 2 spins with D = P/2 for closed shells
            change = change + 0.25_dp*REAL(nspins, dp)*SUM(dP_S*TRANSPOSE(dP_S))
            DEALLOCATE (dP_S)
         END DO
         largest_change = MAX(largest_change, change)
      END DO
      CALL dbcsr_iterator_stop(iter)
      CALL para_env%max(largest_change)

   END FUNCTION largest_change_of_atomic_density_matrices

! **************************************************************************************************
!> \brief Set up the AO and RI bases, geometry and parallel environment for exchange
!> \param qs_env SCF environment
!> \param hfx exchange data for this geometry
!> \param ri_metric RI metric
!> \param with_kpoints use the basis-specific grid size defaults
!> \param rho_ao density matrix P_μν(R), indexed (spin, image), for which AUTO_RI is optimized
!> \param matrix_s overlap of the AO basis used in exchange
!> \param sab_ao neighbour list of S(R) for k-point calculations
! **************************************************************************************************
   SUBROUTINE setup_hfx_ri_rs_basis(qs_env, hfx, ri_metric, with_kpoints, rho_ao, matrix_s, sab_ao)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      CLASS(hfx_ri_rs_base_type), INTENT(INOUT)          :: hfx
      TYPE(coulomb_operator_type), INTENT(IN)            :: ri_metric
      LOGICAL, INTENT(IN)                                :: with_kpoints
      TYPE(dbcsr_p_type), DIMENSION(:, :), INTENT(IN)    :: rho_ao
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         OPTIONAL, POINTER                               :: sab_ao

      CHARACTER(LEN=7)                                   :: ao_basis_type
      INTEGER                                            :: ikind, ispin, nkind, unit_nr
      LOGICAL                                            :: gw_after_scf, rpa_after_scf
      TYPE(gto_basis_set_p_type), DIMENSION(:), POINTER  :: basis_set_AO_of_pool
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(section_vals_type), POINTER                   :: gw_section, rpa_section

      CALL get_qs_env(qs_env, qs_kind_set=qs_kind_set, para_env=para_env, nkind=nkind, &
                      atomic_kind_set=hfx%ri_rs%atomic_kind_set, cell=hfx%ri_rs%cell, &
                      particle_set=hfx%ri_rs%particle_set)
      unit_nr = cp_logger_get_default_io_unit(cp_get_default_logger())
      CALL ao_basis_overlap(qs_env, matrix_s, ao_basis_type, sab_ao)
      hfx%ri_rs%use_upf_augmentation = qs_upf_inverse_scf_active(qs_env%ks_env)
      ALLOCATE (hfx%basis_set_AO(nkind), hfx%basis_set_RI(nkind))
      CALL basis_set_list_setup(hfx%basis_set_AO, TRIM(ao_basis_type), qs_kind_set)
      IF (hfx%auto_ri%enabled) THEN
         ! A GW or RPA calculation after the SCF uses the same reference RI pool, but the orbital basis also with ADMM
         gw_section => section_vals_get_subs_vals(qs_env%input, "PROPERTIES%BANDSTRUCTURE%GW")
         rpa_section => section_vals_get_subs_vals(qs_env%input, "DFT%XC%WF_CORRELATION%RI_RS_RPA")
         CALL section_vals_get(gw_section, explicit=gw_after_scf)
         CALL section_vals_get(rpa_section, explicit=rpa_after_scf)
         ALLOCATE (basis_set_AO_of_pool(nkind))
         CALL basis_set_list_setup(basis_set_AO_of_pool, &
                                   TRIM(MERGE("ORB    ", ao_basis_type, gw_after_scf .OR. rpa_after_scf)), qs_kind_set)
         CALL create_auto_ri_reference_pool(qs_env, basis_set_AO_of_pool, hfx%auto_ri, ri_metric, unit_nr)
         DEALLOCATE (basis_set_AO_of_pool)
         ALLOCATE (hfx%density_matrix_of_atoms(SIZE(rho_ao, 1)))
         DO ispin = 1, SIZE(rho_ao, 1)
            ALLOCATE (hfx%density_matrix_of_atoms(ispin)%matrix)
            CALL dbcsr_get_block_diag(rho_ao(ispin, 1)%matrix, hfx%density_matrix_of_atoms(ispin)%matrix)
         END DO
      END IF
      CALL basis_set_list_setup(hfx%basis_set_RI, "RI_AUX", qs_kind_set)
      DO ikind = 1, nkind
         IF (.NOT. ASSOCIATED(hfx%basis_set_RI(ikind)%gto_basis_set)) THEN
            CALL cp_abort(__LOCATION__, &
                          "DFT%XC%HF%RI_RS needs an RI basis: BASIS_SET RI_AUX in every KIND")
         END IF
         ! radii of the RI functions for the screening of the RI integrals
         CALL init_interaction_radii_orb_basis(hfx%basis_set_RI(ikind)%gto_basis_set, hfx%ri_rs%eps_filter)
      END DO
      CALL ri_rs_set_basis_and_parallel_environment(hfx%ri_rs, para_env, unit_nr, hfx%basis_set_AO, &
                                                    hfx%basis_set_RI, ri_metric, with_kpoints)

   END SUBROUTINE setup_hfx_ri_rs_basis

END MODULE hfx_ri_rs_common
