!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief
!> \author Jan Wilhelm
!> \date 07.2023
! **************************************************************************************************
MODULE post_scf_bandstructure_types
   USE basis_set_types,                   ONLY: gto_basis_set_p_type
   USE cp_cfm_types,                      ONLY: cp_cfm_release,&
                                                cp_cfm_type
   USE cp_dbcsr_api,                      ONLY: dbcsr_p_type,&
                                                dbcsr_release
   USE cp_dbcsr_operations,               ONLY: dbcsr_deallocate_matrix_set
   USE cp_fm_struct,                      ONLY: cp_fm_struct_release,&
                                                cp_fm_struct_type
   USE cp_fm_types,                       ONLY: cp_fm_release,&
                                                cp_fm_type
   USE cp_log_handling,                   ONLY: cp_to_string
   USE dbt_api,                           ONLY: dbt_destroy,&
                                                dbt_type
   USE gw_auto_ri_types,                  ONLY: auto_ri_release,&
                                                auto_ri_type
   USE gw_ri_rs_small_cell_full_kp_types, ONLY: gwkp_type
   USE gw_utils_nevanlinna,               ONLY: gw_nevanlinna_env_type
   USE hfx_types,                         ONLY: dealloc_containers,&
                                                hfx_compression_type
   USE input_constants,                   ONLY: G0W0,&
                                                cohsex_off,&
                                                gw_ac_nevanlinna,&
                                                tensor_small_cell_full_kp
   USE integral_library_types,            ONLY: coulomb_operator_type
   USE kinds,                             ONLY: default_path_length,&
                                                default_string_length,&
                                                dp,&
                                                int_4,&
                                                int_8
   USE kpoint_types,                      ONLY: kpoint_release,&
                                                kpoint_type
   USE message_passing,                   ONLY: mp_para_env_release,&
                                                mp_para_env_type
   USE physcon,                           ONLY: evolt
   USE qs_tensors_types,                  ONLY: neighbor_list_3c_type
   USE ri_rs_types,                       ONLY: ri_rs_env,&
                                                ri_rs_release
   USE time_frequency_grids,              ONLY: time_frequency_grid_release,&
                                                time_frequency_grid_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'post_scf_bandstructure_types'

   PUBLIC :: post_scf_bandstructure_type, band_edges_type, bs_env_release, store_3c_release, &
             store_3c_type, report_gw_level_marks

   ! valence band maximum (VBM), conduction band minimum (CBM), direct band gap (DBG),
   ! indirect band gap (IDBG)
   TYPE band_edges_type
      REAL(KIND=dp)                                   :: VBM = -1.0_dp, &
                                                         CBM = -1.0_dp, &
                                                         DBG = -1.0_dp, &
                                                         IDBG = -1.0_dp, &
                                                         E_fermi = -1.0_dp
   END TYPE band_edges_type

   ! 3-center integrals of one set of atom ranges (RI, AO_1, AO_2; zero: all atoms), compressed
   ! (blk_indices, compressed) or as a tensor (t_3c)
   TYPE store_3c_set_type
      INTEGER, DIMENSION(2, 3)                        :: atoms = 0
      INTEGER, DIMENSION(:, :), ALLOCATABLE           :: blk_indices
      TYPE(hfx_compression_type)                      :: compressed
      TYPE(dbt_type)                                  :: t_3c
   END TYPE store_3c_set_type

   ! 3-center integrals kept for the time points of a phase (in use if sets is allocated), all
   ! sets uncompressed or all compressed; memory is the size on this process [MiB]
   TYPE store_3c_type
      INTEGER                                         :: nsets = 0
      LOGICAL                                         :: uncompressed = .FALSE.
      REAL(KIND=dp)                                   :: memory = 0.0_dp
      TYPE(store_3c_set_type), DIMENSION(:), ALLOCATABLE :: sets
   END TYPE store_3c_type

   TYPE post_scf_bandstructure_type

      ! decide which calculations will be done
      LOGICAL                                         :: do_gw = .FALSE., &
                                                         do_soc = .FALSE., &
                                                         do_ldos = .FALSE., &
                                                         do_gw_ri_rs = .FALSE., &
                                                         do_dos_pdos = .FALSE., &
                                                         do_floquet = .FALSE., &
                                                         do_static_cohsex = .FALSE., &
                                                         do_spin_texture = .FALSE.

      ! various eigenvalues computed in GW code, some depend on k-points
      ! and have therefore three dimensions (band index, k-point, spin)
      !
      ! eigenval_GW carries the quasiparticle energies of the highest-level GW flavour requested
      !   eigenval_G0W0  - the G0W0 result
      !   eigenval_evGW0 - the evGW0 result
      REAL(KIND=dp), DIMENSION(:, :), ALLOCATABLE     :: eigenval_scf_Gamma
      REAL(KIND=dp), DIMENSION(:, :, :), ALLOCATABLE  :: eigenval_scf, &
                                                         eigenval_GW, &
                                                         eigenval_G0W0, &
                                                         eigenval_evGW0, &
                                                         eigenval_HF
      ! the Nevanlinna marks (band, k-point, spin) of eigenval_GW, printed as * and m beside it;
      ! gw_marks_assessed stays false where no level was assessed (Pade, COHSEX)
      LOGICAL, DIMENSION(:, :, :), ALLOCATABLE        :: gw_multi_solution, &
                                                         gw_unreliable
      LOGICAL                                         :: gw_marks_assessed = .FALSE.
      TYPE(band_edges_type)                         :: band_edges_scf = band_edges_type(), &
                                                       band_edges_GW = band_edges_type(), &
                                                       band_edges_HF = band_edges_type()

      ! parameters that influence the GW flavor
      LOGICAL                                         :: do_hedin_shift = .FALSE.
      ! which GW flavour was requested; constants from input_constants (G0W0, evGW0, ...)
      INTEGER                                         :: gw_flavour = G0W0

      ! parameters for static COHSEX approximation to GW
      ! static COHSEX: OFF, DIAGONAL (ϵ^DG only) or QP_UPDATE (also diagonalization, ϵ^CN, MOs)
      INTEGER                                         :: cohsex_flavor = cohsex_off
      REAL(KIND=dp)                                   :: cohsex_scale_occ = 1.0_dp, &
                                                         cohsex_scale_virt = 1.0_dp

      ! parameters for RI-RS implementation of GW
      TYPE(ri_rs_env)                                 :: ri_rs

      ! Work data of periodic RI-RS GW with full k-point sampling
      TYPE(gwkp_type), ALLOCATABLE                    :: gwkp_env

      ! Eigenvalue self-consistency settings
      INTEGER                                         :: evgw0_n_iter = 1
      REAL(KIND=dp)                                   :: evgw0_eps_iter = 5.0E-5_dp

      ! Parameters for automatic RI basis set optimization.
      TYPE(auto_ri_type)                              :: auto_ri = auto_ri_type()

      ! DBCSR stores each rank's matrix panel in one MPI message whose length is stored in a
      ! 32-bit default INTEGER (dbcsr_mpiwrap.F: msglen = SIZE(buffer)). Exceeding this ceiling
      ! overflows the count to a negative/garbage value and multiply_cannon segfaults. This is
      ! that hard limit in elements (= HUGE(int_4) = 2^31-1), the same bound DBCSR uses
      ! internally as mp_max_memory_size. Panel sizing keeps every per-rank message below it.
      INTEGER(KIND=int_8)                             :: dbcsr_msg_elem_limit = &
                                                         INT(HUGE(0_int_4), int_8)

      ! general parameters on molecular orbitals and basis sets
      ! Number of real states; entries above it are linear-dependency placeholders, not states.
      INTEGER                                      :: n_mo_retained = -1
      INTEGER                                      :: n_ao = -1, &
                                                      n_RI = -1, &
                                                      n_spin = -1, &
                                                      n_atom = -1, &
                                                      max_AO_bf_per_atom = -1
      INTEGER, DIMENSION(:), ALLOCATABLE           :: i_ao_start_from_atom, &
                                                      i_ao_end_from_atom, &
                                                      i_RI_start_from_atom, &
                                                      i_RI_end_from_atom
      INTEGER, DIMENSION(:, :), ALLOCATABLE         :: min_RI_idx_from_AO_AO_atom, &
                                                       max_RI_idx_from_AO_AO_atom, &
                                                       min_AO_idx_from_RI_AO_atom, &
                                                       max_AO_idx_from_RI_AO_atom
      INTEGER, DIMENSION(2)                        :: n_occ = -1, &
                                                      n_vir = -1
      INTEGER, DIMENSION(2)                        :: n_electron = -1
      LOGICAL                                      :: do_smear = .FALSE.
      INTEGER                                      :: smear_method = -1
      REAL(KIND=dp)                                :: smear_width = 0.0_dp
      REAL(KIND=dp)                                :: fixed_mag_mom = -1.0_dp
      REAL(KIND=dp)                                :: spin_degeneracy = -1.0_dp
      REAL(KIND=dp), DIMENSION(2)                  :: e_fermi = -1.0_dp

      ! kpoint mesh for chi, eps, W
      INTEGER, DIMENSION(:), POINTER               :: nkp_grid_DOS_input => NULL(), &
                                                      nkp_grid_chi_eps_W_input => NULL()
      INTEGER, DIMENSION(3)                        :: nkp_grid_chi_eps_W_orig = -1, &
                                                      nkp_grid_chi_eps_W_extra = -1
      INTEGER                                      :: nkp_chi_eps_W_orig = -1, &
                                                      nkp_chi_eps_W_orig_plus_extra = -1, &
                                                      nkp_chi_eps_W_batch = -1, &
                                                      num_chi_eps_W_batches = -1, &
                                                      size_lattice_sum_V = -1
      TYPE(kpoint_type), POINTER                   :: kpoints_chi_eps_W => NULL(), &
                                                      kpoints_DOS => NULL()
      LOGICAL                                      :: approx_kp_extrapol = .FALSE.

      REAL(KIND=dp)                                :: wkp_orig = -1.0_dp
      REAL(KIND=dp), DIMENSION(:), ALLOCATABLE     :: wkp_s_p, &
                                                      wkp_no_extra
      INTEGER, DIMENSION(:), ALLOCATABLE           :: l_RI
      INTEGER                                      :: input_kp_bs_npoints = -1, &
                                                      input_kp_bs_n_sp_pts = -1, &
                                                      nkp_bs_and_DOS = -1, &
                                                      nkp_only_bs = -1, &
                                                      nkp_only_DOS = -1
      REAL(KIND=dp), DIMENSION(:, :), ALLOCATABLE  :: xkp_special

      ! parameters for GW band structure calculation with k-points
      INTEGER                                      :: gw_implementation = -1, &
                                                      nimages_scf = -1
      INTEGER, DIMENSION(3)                        :: periodic = -1
      LOGICAL                                      :: do_periodic = .FALSE.
      REAL(KIND=dp), DIMENSION(3, 3)               :: hmat = -1.0_dp

      ! imaginary time and frequency grids
      INTEGER                                      :: num_time_freq_points = -1, &
                                                      num_freq_points_fit = -1, &
                                                      num_freq_points_pade = -1
      TYPE(time_frequency_grid_type)               :: time_frequency_grid
      ! same grid points; weights of the transform Σ^c(iτ) -> Σ^c(iω), which for NEVANLINNA are
      ! fitted by a truncated SVD; χ and W always use time_frequency_grid
      TYPE(time_frequency_grid_type)               :: time_frequency_grid_sigma
      REAL(KIND=dp), DIMENSION(:), ALLOCATABLE     :: imag_freq_points_fit
      INTEGER                                      :: nparam_pade = -1, &
                                                      num_points_per_magnitude = -1
      REAL(KIND=dp)                                :: freq_max_fit = -1.0_dp, &
                                                      input_regularization_minimax = -1.0_dp, &
                                                      regularization_minimax = -1.0_dp, &
                                                      stabilize_exp = -1.0_dp

      ! analytic continuation of Σ^c(iω): Padé or Nevanlinna, with the parameters of the latter
      INTEGER                                      :: ac_method = gw_ac_nevanlinna
      TYPE(gw_nevanlinna_env_type)                 :: nevanlinna

      ! filter threshold for matrix-tensor operations
      REAL(KIND=dp)                                :: eps_filter = -1.0_dp, &
                                                      eps_atom_grid_2d_mat = -1.0_dp

      ! threshold for inverting ao overlap matrix, RI cfm_1d
      REAL(KIND=dp)                                :: eps_eigval_mat_s = -1.0_dp, &
                                                      eps_eigval_mat_RI = -1.0_dp, &
                                                      input_regularization_RI = -1.0_dp, &
                                                      regularization_RI = -1.0_dp
      ! metric_pinv: periodic Gamma-only RI-RS GW inverts the RI metric M(0) as a pseudo-inverse
      ! with relative eigenvalue cut regularization_RI (no Tikhonov shift); see compute_Minv_Gamma
      LOGICAL                                      :: metric_pinv = .FALSE.

      ! global full cfm_1d used in GW
      TYPE(cp_fm_type)                             :: fm_s_Gamma = cp_fm_type(), &
                                                      fm_Gocc = cp_fm_type(), &
                                                      fm_Gvir = cp_fm_type()
      TYPE(cp_fm_type), DIMENSION(2)               :: fm_ks_Gamma = cp_fm_type(), &
                                                      fm_V_xc_Gamma = cp_fm_type(), &
                                                      fm_mo_coeff_Gamma = cp_fm_type()
      TYPE(cp_fm_type), DIMENSION(4)               :: fm_work_mo = cp_fm_type()
      TYPE(cp_fm_type)                             :: fm_RI_RI = cp_fm_type(), &
                                                      fm_Minv_Gamma = cp_fm_type(), &
                                                      fm_chi_Gamma_freq = cp_fm_type(), &
                                                      fm_W_MIC_freq = cp_fm_type(), &
                                                      fm_W_MIC_freq_1_extra = cp_fm_type(), &
                                                      fm_W_MIC_freq_1_no_extra = cp_fm_type(), &
                                                      fm_W_MIC_freq_zero = cp_fm_type()
      TYPE(cp_cfm_type)                            :: cfm_work_mo = cp_cfm_type(), &
                                                      cfm_work_mo_2 = cp_cfm_type()
      ! layout of the dense n_RI x n_RI matrices, kept for use after fm_RI_RI is released
      TYPE(cp_fm_struct_type), POINTER             :: fm_struct_RI_RI => NULL()

      ! global dbcsr cfm_1d used in GW
      TYPE(dbcsr_p_type)                           :: mat_ao_ao = dbcsr_p_type(), &
                                                      mat_RI_RI = dbcsr_p_type()
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER    :: mat_chi_Gamma_tau => NULL()

      ! local dbcsr cfm_1d used in GW (local in tensor group)
      TYPE(dbcsr_p_type)                           :: mat_ao_ao_tensor = dbcsr_p_type(), &
                                                      mat_RI_RI_tensor = dbcsr_p_type()

      ! tensors for sparse matrix-tensor operations
#if defined(FTN_NO_DEFAULT_INIT)
      TYPE(dbt_type)                               :: t_G, &
                                                      t_chi, &
                                                      t_W, &
                                                      t_RI_AO__AO, &
                                                      t_RI__AO_AO
#else
      TYPE(dbt_type)                               :: t_G = dbt_type(), &
                                                      t_chi = dbt_type(), &
                                                      t_W = dbt_type(), &
                                                      t_RI_AO__AO = dbt_type(), &
                                                      t_RI__AO_AO = dbt_type()
#endif

      ! parameters and data for parallelization
      INTEGER                                      :: group_size_tensor = -1, &
                                                      tensor_group_color = -1, &
                                                      num_tensor_groups = -1
      REAL(KIND=dp)                                :: input_memory_per_proc_GB = -1.0_dp
      LOGICAL                                      :: auto_memory_per_proc = .FALSE.
      TYPE(mp_para_env_type), POINTER              :: para_env => NULL(), &
                                                      para_env_tensor => NULL()
      REAL(KIND=dp)                                :: occupation_3c_int = -1.0_dp, &
                                                      max_dist_AO_atoms = -1.0_dp, &
                                                      safety_factor_memory = -1.0_dp

      ! parallelization: atom range i and atom range j for tensor group
      INTEGER, DIMENSION(2)                        :: atoms_i = -1, &
                                                      atoms_j = -1
      INTEGER                                      :: n_atom_i = -1, &
                                                      n_intervals_i = -1, &
                                                      n_atom_j = -1, &
                                                      n_intervals_j = -1, &
                                                      n_intervals_inner_loop_atoms = -1, &
                                                      n_skip_sigma = -1, &
                                                      n_skip_chi = -1
      INTEGER, DIMENSION(:, :), ALLOCATABLE        :: i_atom_intervals, &
                                                      j_atom_intervals, &
                                                      inner_loop_atom_intervals, &
                                                      atoms_i_t_group, &
                                                      atoms_j_t_group
      LOGICAL, DIMENSION(:, :), ALLOCATABLE        :: skip_Sigma_occ, &
                                                      skip_Sigma_vir, &
                                                      skip_chi
      ! 3-center integrals kept for χ, and for Σ^x and Σ^c (W and G side)
      TYPE(store_3c_type)                          :: store_3c_chi, &
                                                      store_3c_W, &
                                                      store_3c_Sigma
      ! rtbse_method (Stepan Marek)
      INTEGER                                      :: rtp_method = -1
      ! what PROPERTIES%BSE needs the GW to keep for it; set at init, read at the W(0) and de-init
      ! sites; the consumer frees both itself once read
      LOGICAL                                      :: keep_W_freq_zero = .FALSE., &
                                                      keep_3c_nl = .FALSE.

      ! check-arrays and names for restarting
      LOGICAL, DIMENSION(:), ALLOCATABLE           :: read_chi, &
                                                      calc_chi
      LOGICAL, DIMENSION(:, :), ALLOCATABLE        :: Sigma_c_exists
      LOGICAL                                      :: all_W_exist = .FALSE., &
                                                      Sigma_x_exists = .FALSE., &
                                                      Sigma_c_freq_zero_exists = .FALSE.
      CHARACTER(LEN=3)                             :: chi_name = "chi"
      CHARACTER(LEN=6)                             :: W_time_name = "W_time"
      CHARACTER(LEN=7)                             :: Sigma_x_name = "Sigma_x"
      CHARACTER(LEN=17)                            :: Sigma_c_freq_zero_name = "Sigma_c_freq_zero"
      CHARACTER(LEN=13)                            :: Sigma_p_name = "Sigma_pos_tau", &
                                                      Sigma_n_name = "Sigma_neg_tau"
      CHARACTER(LEN=default_path_length)           :: prefix = ""
      INTEGER                                      :: unit_nr = -1

      ! parameters and data for basis sets
      TYPE(gto_basis_set_p_type), &
         DIMENSION(:), ALLOCATABLE                 :: basis_set_AO, &
                                                      basis_set_RI
      INTEGER, DIMENSION(:), ALLOCATABLE           :: sizes_AO, &
                                                      sizes_RI
      TYPE(neighbor_list_3c_type)                  :: nl_3c = neighbor_list_3c_type()
      TYPE(coulomb_operator_type)                  :: ri_metric = coulomb_operator_type(), &
                                                      trunc_coulomb = coulomb_operator_type()

      ! parameters for SOC calculation
      REAL(KIND=dp)                                :: soc_window_occ = -1.0_dp
      REAL(KIND=dp)                                :: soc_window_virt = -1.0_dp
      REAL(KIND=dp)                                :: soc_window_smearing = 1.0_dp/evolt
      REAL(KIND=dp)                                :: soc_diag_occ = -1.0_dp
      REAL(KIND=dp)                                :: soc_diag_virt = -1.0_dp
      ! spin texture: atoms for the layer-projected spin (SPIN_TEXTURE_ATOMS) and, after each
      ! call of SOC_ev, the spinor-state index (in eigenval_spinor) of every column of the
      ! spinor wavefunction matrix that holds a valid eigenvector (all 2*n_ao columns for the
      ! untruncated SOC, the window columns for SOC_DIAG_OCC/VIRT)
      INTEGER, DIMENSION(:), ALLOCATABLE           :: spin_texture_atoms, &
                                                      soc_wf_state_index

      ! sizes: mat_V_SOC_xyz: xyz, img
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER :: mat_V_SOC_xyz => NULL()
      ! small-cell GW: dimension = number of kpoints; large-cell GW: Gamma-point, dimension = 1
      TYPE(cp_cfm_type), DIMENSION(:), ALLOCATABLE :: cfm_SOC_spinor_ao

      ! parameters for DOS and PDOS calculation
      REAL(KIND=dp)                                :: energy_window_DOS = -1.0_dp, &
                                                      energy_step_DOS = -1.0_dp, &
                                                      broadening_DOS = -1.0_dp

      ! parameters for LDOS calculation (LDOS: local density of states)
      INTEGER                                      :: int_ldos_xyz = -1
      INTEGER, DIMENSION(:), POINTER               :: bin_mesh => NULL()
      INTEGER                                      :: n_bins_max_for_printing = -1
      REAL(KIND=dp)                                :: unit_ldos_int_z_inv_Ang2_eV = -1.0_dp

      ! parameters for Floquet band structure calculations
      INTEGER                                      :: max_floquet_index = -1
      INTEGER                                      :: max_nmo_floquet = -1
      REAL(KIND=dp), DIMENSION(:), POINTER         :: floquet_polarisation => NULL(), &
                                                      floquet_phi => NULL()
      REAL(KIND=dp)                                :: floquet_omega = -1.0_dp, &
                                                      floquet_amplitude = -1.0_dp, &
                                                      eps_floquet = -1.0_dp, &
                                                      broadening_floquet = -1.0_dp, &
                                                      energy_step_floquet = -1.0_dp, &
                                                      energy_window_floquet = -1.0_dp, &
                                                      floquet_mem_fill_fraction = -1.0_dp, &
                                                      floquet_temperature = -1.0_dp
      CHARACTER(LEN=default_string_length)         :: floquet_dos_file = "", &
                                                      floquet_qe_file = "", &
                                                      floquet_bs_file = ""

      ! quantities only needed for small cells and k-point sampling in DFT (tensor_small_cell_full_kp)
      INTEGER                                      :: nkp_scf_desymm = -1, &
                                                      nimages_3c = -1, &
                                                      nimages_scf_desymm = -1, &
                                                      nimages_Delta_R = -1
      TYPE(kpoint_type), POINTER                   :: kpoints_scf_desymm => NULL()
      INTEGER, DIMENSION(3)                        :: cell_grid_scf_desymm = -1
      INTEGER, DIMENSION(:, :), ALLOCATABLE        :: index_to_cell_3c, &
                                                      index_to_cell_Delta_R
      INTEGER, DIMENSION(:, :, :), POINTER         :: cell_to_index_3c => NULL(), &
                                                      cell_to_index_Delta_R => NULL()
      REAL(KIND=dp)                                :: heuristic_filter_factor = -1.0_dp

      ! tensor_small_cell_full_kp parallelization
      INTEGER                                      :: n_tasks_Delta_R_local = -1
      INTEGER, DIMENSION(:), ALLOCATABLE           :: task_Delta_R
      INTEGER, DIMENSION(:, :), ALLOCATABLE        :: nblocks_3c
      LOGICAL, DIMENSION(:), ALLOCATABLE           :: skip_DR_chi, &
                                                      skip_DR_Sigma
      LOGICAL, DIMENSION(:, :, :), ALLOCATABLE     :: skip_DR_R_R2_MxM_chi, &
                                                      skip_DR_R1_R_MxM_Sigma, &
                                                      skip_DR_R12_S_Goccx3c_chi, &
                                                      skip_DR_R12_S_Gvirx3c_chi, &
                                                      skip_DR_R1_S2_Gx3c_Sigma

      ! cfm for k-dep overl mat S_µν(k), KS mat h_µν(k,spin) and mo coeff C_μn(k,spin) from SCF
      TYPE(cp_cfm_type), DIMENSION(:), ALLOCATABLE      :: cfm_s_kp
      TYPE(cp_cfm_type), DIMENSION(:, :), ALLOCATABLE   :: cfm_mo_coeff_kp, &
                                                           cfm_ks_kp
      TYPE(cp_fm_type), DIMENSION(:), ALLOCATABLE       :: fm_G_S, &
                                                           fm_Sigma_x_R
      TYPE(cp_fm_type), DIMENSION(:, :), ALLOCATABLE    :: fm_V_xc_R, &
                                                           fm_chi_R_t, &
                                                           fm_MWM_R_t
      TYPE(cp_fm_type), DIMENSION(:, :, :), ALLOCATABLE :: fm_Sigma_c_R_neg_tau, &
                                                           fm_Sigma_c_R_pos_tau
      REAL(KIND=dp), DIMENSION(:, :, :), ALLOCATABLE    :: v_xc_n
      TYPE(dbt_type), ALLOCATABLE, DIMENSION(:, :)      :: t_3c_int

   END TYPE post_scf_bandstructure_type

   ! Sanity bounds on a quasiparticle gap (Hartree): inverted below -eps_qp_gap, diverged above max_qp_gap
   REAL(KIND=dp), PARAMETER, PUBLIC                   :: eps_qp_gap = 0.01_dp/evolt, &
                                                         max_qp_gap = 200.0_dp/evolt

CONTAINS

! **************************************************************************************************
!> \brief ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE bs_env_release(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'bs_env_release'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      CPASSERT(ASSOCIATED(bs_env))

      CALL safe_kpoints_release(bs_env%kpoints_chi_eps_W)
      CALL safe_kpoints_release(bs_env%kpoints_DOS)
      CALL safe_kpoints_release(bs_env%kpoints_scf_desymm)

      IF (ALLOCATED(bs_env%wkp_s_p)) DEALLOCATE (bs_env%wkp_s_p)
      IF (ALLOCATED(bs_env%wkp_no_extra)) DEALLOCATE (bs_env%wkp_no_extra)
      IF (ALLOCATED(bs_env%l_RI)) DEALLOCATE (bs_env%l_RI)
      IF (ALLOCATED(bs_env%xkp_special)) DEALLOCATE (bs_env%xkp_special)
      CALL time_frequency_grid_release(bs_env%time_frequency_grid)
      CALL time_frequency_grid_release(bs_env%time_frequency_grid_sigma)
      IF (ALLOCATED(bs_env%eigenval_scf_Gamma)) DEALLOCATE (bs_env%eigenval_scf_Gamma)
      IF (ALLOCATED(bs_env%eigenval_scf)) DEALLOCATE (bs_env%eigenval_scf)
      IF (ALLOCATED(bs_env%eigenval_GW)) DEALLOCATE (bs_env%eigenval_GW)
      IF (ALLOCATED(bs_env%eigenval_G0W0)) DEALLOCATE (bs_env%eigenval_G0W0)
      IF (ALLOCATED(bs_env%eigenval_HF)) DEALLOCATE (bs_env%eigenval_HF)
      IF (ALLOCATED(bs_env%gw_unreliable)) DEALLOCATE (bs_env%gw_unreliable)
      IF (ALLOCATED(bs_env%gw_multi_solution)) DEALLOCATE (bs_env%gw_multi_solution)
      IF (ALLOCATED(bs_env%eigenval_evGW0)) DEALLOCATE (bs_env%eigenval_evGW0)
      IF (ALLOCATED(bs_env%i_ao_start_from_atom)) DEALLOCATE (bs_env%i_ao_start_from_atom)
      IF (ALLOCATED(bs_env%i_ao_end_from_atom)) DEALLOCATE (bs_env%i_ao_end_from_atom)
      IF (ALLOCATED(bs_env%i_RI_start_from_atom)) DEALLOCATE (bs_env%i_RI_start_from_atom)
      IF (ALLOCATED(bs_env%i_RI_end_from_atom)) DEALLOCATE (bs_env%i_RI_end_from_atom)
      IF (ALLOCATED(bs_env%min_RI_idx_from_AO_AO_atom)) DEALLOCATE (bs_env%min_RI_idx_from_AO_AO_atom)
      IF (ALLOCATED(bs_env%max_RI_idx_from_AO_AO_atom)) DEALLOCATE (bs_env%max_RI_idx_from_AO_AO_atom)
      IF (ALLOCATED(bs_env%min_AO_idx_from_RI_AO_atom)) DEALLOCATE (bs_env%min_AO_idx_from_RI_AO_atom)
      IF (ALLOCATED(bs_env%max_AO_idx_from_RI_AO_atom)) DEALLOCATE (bs_env%max_AO_idx_from_RI_AO_atom)
      IF (ALLOCATED(bs_env%i_atom_intervals)) DEALLOCATE (bs_env%i_atom_intervals)
      IF (ALLOCATED(bs_env%j_atom_intervals)) DEALLOCATE (bs_env%j_atom_intervals)
      IF (ALLOCATED(bs_env%atoms_i_t_group)) DEALLOCATE (bs_env%atoms_i_t_group)
      IF (ALLOCATED(bs_env%atoms_j_t_group)) DEALLOCATE (bs_env%atoms_j_t_group)
      IF (ALLOCATED(bs_env%skip_Sigma_occ)) DEALLOCATE (bs_env%skip_Sigma_occ)
      IF (ALLOCATED(bs_env%skip_Sigma_vir)) DEALLOCATE (bs_env%skip_Sigma_vir)
      IF (ALLOCATED(bs_env%skip_chi)) DEALLOCATE (bs_env%skip_chi)
      IF (ALLOCATED(bs_env%read_chi)) DEALLOCATE (bs_env%read_chi)
      IF (ALLOCATED(bs_env%calc_chi)) DEALLOCATE (bs_env%calc_chi)
      IF (ALLOCATED(bs_env%Sigma_c_exists)) DEALLOCATE (bs_env%Sigma_c_exists)
      IF (ALLOCATED(bs_env%sizes_AO)) DEALLOCATE (bs_env%sizes_AO)
      IF (ALLOCATED(bs_env%sizes_RI)) DEALLOCATE (bs_env%sizes_RI)
      IF (ALLOCATED(bs_env%index_to_cell_3c)) DEALLOCATE (bs_env%index_to_cell_3c)
      IF (ALLOCATED(bs_env%index_to_cell_Delta_R)) DEALLOCATE (bs_env%index_to_cell_Delta_R)
      IF (ASSOCIATED(bs_env%cell_to_index_3c)) DEALLOCATE (bs_env%cell_to_index_3c)
      IF (ASSOCIATED(bs_env%cell_to_index_Delta_R)) DEALLOCATE (bs_env%cell_to_index_Delta_R)
      IF (ALLOCATED(bs_env%task_Delta_R)) DEALLOCATE (bs_env%task_Delta_R)
      IF (ALLOCATED(bs_env%nblocks_3c)) DEALLOCATE (bs_env%nblocks_3c)
      IF (ALLOCATED(bs_env%skip_DR_chi)) DEALLOCATE (bs_env%skip_DR_chi)
      IF (ALLOCATED(bs_env%skip_DR_Sigma)) DEALLOCATE (bs_env%skip_DR_Sigma)
      IF (ALLOCATED(bs_env%skip_DR_R_R2_MxM_chi)) DEALLOCATE (bs_env%skip_DR_R_R2_MxM_chi)
      IF (ALLOCATED(bs_env%skip_DR_R1_R_MxM_Sigma)) DEALLOCATE (bs_env%skip_DR_R1_R_MxM_Sigma)
      IF (ALLOCATED(bs_env%skip_DR_R12_S_Goccx3c_chi)) DEALLOCATE (bs_env%skip_DR_R12_S_Goccx3c_chi)
      IF (ALLOCATED(bs_env%skip_DR_R12_S_Gvirx3c_chi)) DEALLOCATE (bs_env%skip_DR_R12_S_Gvirx3c_chi)
      IF (ALLOCATED(bs_env%skip_DR_R1_S2_Gx3c_Sigma)) DEALLOCATE (bs_env%skip_DR_R1_S2_Gx3c_Sigma)

      CALL cp_fm_release(bs_env%fm_s_Gamma)
      CALL cp_fm_release(bs_env%fm_ks_Gamma(1))
      CALL cp_fm_release(bs_env%fm_ks_Gamma(2))
      CALL cp_fm_release(bs_env%fm_V_xc_Gamma(1))
      CALL cp_fm_release(bs_env%fm_V_xc_Gamma(2))
      CALL cp_fm_release(bs_env%fm_mo_coeff_Gamma(1))
      CALL cp_fm_release(bs_env%fm_mo_coeff_Gamma(2))
      CALL cp_fm_release(bs_env%fm_Gocc)
      CALL cp_fm_release(bs_env%fm_Gvir)
      CALL cp_fm_release(bs_env%fm_work_mo(1))
      CALL cp_fm_release(bs_env%fm_work_mo(2))
      CALL cp_fm_release(bs_env%fm_work_mo(3))
      CALL cp_fm_release(bs_env%fm_work_mo(4))
      CALL cp_fm_release(bs_env%fm_RI_RI)
      CALL cp_fm_struct_release(bs_env%fm_struct_RI_RI)
      CALL cp_fm_release(bs_env%fm_Minv_Gamma)
      CALL cp_fm_release(bs_env%fm_chi_Gamma_freq)
      CALL cp_fm_release(bs_env%fm_W_MIC_freq)
      CALL cp_fm_release(bs_env%fm_W_MIC_freq_zero)
      CALL cp_fm_release(bs_env%fm_W_MIC_freq_1_extra)
      CALL cp_fm_release(bs_env%fm_W_MIC_freq_1_no_extra)
      CALL cp_cfm_release(bs_env%cfm_work_mo)
      CALL cp_cfm_release(bs_env%cfm_work_mo_2)

      CALL safe_fm_destroy_1d(bs_env%fm_G_S)
      CALL safe_fm_destroy_1d(bs_env%fm_Sigma_x_R)
      CALL safe_fm_destroy_2d(bs_env%fm_V_xc_R)
      CALL safe_fm_destroy_2d(bs_env%fm_chi_R_t)
      CALL safe_fm_destroy_2d(bs_env%fm_MWM_R_t)
      CALL safe_fm_destroy_3d(bs_env%fm_Sigma_c_R_neg_tau)
      CALL safe_fm_destroy_3d(bs_env%fm_Sigma_c_R_pos_tau)

      CALL t_destroy_2d(bs_env%t_3c_int)

      CALL release_dbcsr_p_type(bs_env%mat_ao_ao)
      CALL release_dbcsr_p_type(bs_env%mat_RI_RI)
      CALL safe_dbcsr_deallocate_matrix_set_1d(bs_env%mat_chi_Gamma_tau)

      CALL release_dbcsr_p_type(bs_env%mat_ao_ao_tensor)
      CALL release_dbcsr_p_type(bs_env%mat_RI_RI_tensor)

      CALL safe_cfm_destroy_1d(bs_env%cfm_s_kp)
      CALL safe_cfm_destroy_2d(bs_env%cfm_ks_kp)
      CALL safe_cfm_destroy_2d(bs_env%cfm_mo_coeff_kp)

      CALL ri_rs_release(bs_env%ri_rs)
      CALL mp_para_env_release(bs_env%para_env)
      IF (ASSOCIATED(bs_env%para_env_tensor)) CALL mp_para_env_release(bs_env%para_env_tensor)

      CALL safe_dbt_destroy(bs_env%t_G)
      CALL safe_dbt_destroy(bs_env%t_chi)
      CALL safe_dbt_destroy(bs_env%t_W)
      CALL safe_dbt_destroy(bs_env%t_RI_AO__AO)
      CALL safe_dbt_destroy(bs_env%t_RI__AO_AO)

      CALL store_3c_release(bs_env%store_3c_chi)
      CALL store_3c_release(bs_env%store_3c_W)
      CALL store_3c_release(bs_env%store_3c_Sigma)

      IF (ALLOCATED(bs_env%basis_set_AO)) DEALLOCATE (bs_env%basis_set_AO)
      IF (ALLOCATED(bs_env%basis_set_RI)) DEALLOCATE (bs_env%basis_set_RI)

      ! SOC cfm_1d and arrays
      CALL safe_dbcsr_deallocate_matrix_set_2d(bs_env%mat_V_SOC_xyz)
      CALL safe_cfm_destroy_1d(bs_env%cfm_SOC_spinor_ao)

      CALL auto_ri_release(bs_env%auto_ri)

      IF (ALLOCATED(bs_env%spin_texture_atoms)) DEALLOCATE (bs_env%spin_texture_atoms)
      IF (ALLOCATED(bs_env%soc_wf_state_index)) DEALLOCATE (bs_env%soc_wf_state_index)

      DEALLOCATE (bs_env)

      CALL timestop(handle)

   END SUBROUTINE bs_env_release

! **************************************************************************************************
!> \brief ...
!> \param kpoints ...
! **************************************************************************************************
   SUBROUTINE safe_kpoints_release(kpoints)
      TYPE(kpoint_type), POINTER                         :: kpoints

      IF (ASSOCIATED(kpoints)) CALL kpoint_release(kpoints)

   END SUBROUTINE safe_kpoints_release

! **************************************************************************************************
!> \brief ...
!> \param dbcsr_p_type_matrix ...
! **************************************************************************************************
   SUBROUTINE release_dbcsr_p_type(dbcsr_p_type_matrix)
      TYPE(dbcsr_p_type)                                 :: dbcsr_p_type_matrix

      IF (ASSOCIATED(dbcsr_p_type_matrix%matrix)) THEN
         CALL dbcsr_release(dbcsr_p_type_matrix%matrix)
         DEALLOCATE (dbcsr_p_type_matrix%matrix)
      END IF

   END SUBROUTINE release_dbcsr_p_type

! **************************************************************************************************
!> \brief Releases the kept 3-center integrals (the store is no longer in use).
!> \param store ...
! **************************************************************************************************
   SUBROUTINE store_3c_release(store)
      TYPE(store_3c_type), INTENT(INOUT)                 :: store

      INTEGER                                            :: i, unused

      IF (ALLOCATED(store%sets)) THEN
         DO i = 1, store%nsets
            IF (store%uncompressed) THEN
               CALL safe_dbt_destroy(store%sets(i)%t_3c)
            ELSE
               CALL dealloc_containers(store%sets(i)%compressed, unused)
            END IF
         END DO
         DEALLOCATE (store%sets)
      END IF
      store%nsets = 0
      store%uncompressed = .FALSE.
      store%memory = 0.0_dp

   END SUBROUTINE store_3c_release

! **************************************************************************************************
!> \brief ...
!> \param t ...
! **************************************************************************************************
   SUBROUTINE safe_dbt_destroy(t)
      TYPE(dbt_type)                                     :: t

      IF (ASSOCIATED(t%matrix_rep)) CALL dbt_destroy(t)

   END SUBROUTINE safe_dbt_destroy

! **************************************************************************************************
!> \brief ...
!> \param dbcsr_array ...
! **************************************************************************************************
   SUBROUTINE safe_dbcsr_deallocate_matrix_set_1d(dbcsr_array)
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: dbcsr_array

      IF (ASSOCIATED(dbcsr_array)) CALL dbcsr_deallocate_matrix_set(dbcsr_array)

   END SUBROUTINE safe_dbcsr_deallocate_matrix_set_1d

! **************************************************************************************************
!> \brief ...
!> \param dbcsr_array ...
! **************************************************************************************************
   SUBROUTINE safe_dbcsr_deallocate_matrix_set_2d(dbcsr_array)
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: dbcsr_array

      IF (ASSOCIATED(dbcsr_array)) CALL dbcsr_deallocate_matrix_set(dbcsr_array)

   END SUBROUTINE safe_dbcsr_deallocate_matrix_set_2d

! **************************************************************************************************
!> \brief ...
!> \param fm_1d ...
! **************************************************************************************************
   SUBROUTINE safe_fm_destroy_1d(fm_1d)
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fm_1d

      INTEGER                                            :: i

      IF (ALLOCATED(fm_1d)) THEN
         DO i = 1, SIZE(fm_1d, 1)
            CALL cp_fm_release(fm_1d(i))
         END DO
         DEALLOCATE (fm_1d)
      END IF

   END SUBROUTINE safe_fm_destroy_1d

! **************************************************************************************************
!> \brief ...
!> \param fm_2d ...
! **************************************************************************************************
   SUBROUTINE safe_fm_destroy_2d(fm_2d)
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: fm_2d

      INTEGER                                            :: i, j

      IF (ALLOCATED(fm_2d)) THEN
         DO i = 1, SIZE(fm_2d, 1)
         DO j = 1, SIZE(fm_2d, 2)
            CALL cp_fm_release(fm_2d(i, j))
         END DO
         END DO
         DEALLOCATE (fm_2d)
      END IF

   END SUBROUTINE safe_fm_destroy_2d

! **************************************************************************************************
!> \brief ...
!> \param fm_3d ...
! **************************************************************************************************
   SUBROUTINE safe_fm_destroy_3d(fm_3d)
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :, :)  :: fm_3d

      INTEGER                                            :: i, j, k

      IF (ALLOCATED(fm_3d)) THEN
         DO i = 1, SIZE(fm_3d, 1)
         DO j = 1, SIZE(fm_3d, 2)
         DO k = 1, SIZE(fm_3d, 3)
            CALL cp_fm_release(fm_3d(i, j, k))
         END DO
         END DO
         END DO
         DEALLOCATE (fm_3d)
      END IF

   END SUBROUTINE safe_fm_destroy_3d

! **************************************************************************************************
!> \brief ...
!> \param cfm_1d ...
! **************************************************************************************************
   SUBROUTINE safe_cfm_destroy_1d(cfm_1d)
      TYPE(cp_cfm_type), ALLOCATABLE, DIMENSION(:)       :: cfm_1d

      INTEGER                                            :: i

      IF (ALLOCATED(cfm_1d)) THEN
         DO i = 1, SIZE(cfm_1d, 1)
            CALL cp_cfm_release(cfm_1d(i))
         END DO
         DEALLOCATE (cfm_1d)
      END IF

   END SUBROUTINE safe_cfm_destroy_1d

! **************************************************************************************************
!> \brief ...
!> \param cfm_2d ...
! **************************************************************************************************
   SUBROUTINE safe_cfm_destroy_2d(cfm_2d)
      TYPE(cp_cfm_type), ALLOCATABLE, DIMENSION(:, :)    :: cfm_2d

      INTEGER                                            :: i, j

      IF (ALLOCATED(cfm_2d)) THEN
         DO i = 1, SIZE(cfm_2d, 1)
         DO j = 1, SIZE(cfm_2d, 2)
            CALL cp_cfm_release(cfm_2d(i, j))
         END DO
         END DO
         DEALLOCATE (cfm_2d)
      END IF

   END SUBROUTINE safe_cfm_destroy_2d

! **************************************************************************************************
!> \brief ...
!> \param t_2d ...
! **************************************************************************************************
   SUBROUTINE t_destroy_2d(t_2d)
      TYPE(dbt_type), ALLOCATABLE, DIMENSION(:, :)       :: t_2d

      INTEGER                                            :: i, j

      IF (ALLOCATED(t_2d)) THEN
         DO i = 1, SIZE(t_2d, 1)
            DO j = 1, SIZE(t_2d, 2)
               CALL dbt_destroy(t_2d(i, j))
            END DO
         END DO
         DEALLOCATE (t_2d)
      END IF

   END SUBROUTINE t_destroy_2d

! **************************************************************************************************
!> \brief Reports the Nevanlinna marks of the GW levels first_mo..last_mo at the first k-point for
!>        the BSE that builds on them, and warns when the quasiparticle HOMO or LUMO of a spin is marked.
!>
!> A level is marked when gw_unreliable (*) or gw_multi_solution (m) is set, as the GW table of
!> PROPERTIES%BANDSTRUCTURE%GW prints it. The frontier is taken by quasiparticle energy, as the RT-BSE
!> takes the gap: the occupied level of largest and the virtual level of smallest eigenval_GW. A spin
!> without occupied or virtual levels is skipped. Without Nevanlinna continuation no level is
!> assessed, and a hint says so; a Pade continuation and the static COHSEX set no marks.
!> \param bs_env bandstructure environment with the GW energies and their marks
!> \param first_mo first level counted, absolute
!> \param last_mo last level counted, absolute
!> \param tag output tag, "BSE|" or "RTBSE|"
!> \param window_name name of first_mo..last_mo in the output line, "active window" or "active MOs"
!> \param consumer input section of the BSE that builds on the GW energies, named in the warning
!> \param unit_nr output unit, positive on the I/O rank
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE report_gw_level_marks(bs_env, first_mo, last_mo, tag, window_name, consumer, unit_nr)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: first_mo, last_mo
      CHARACTER(LEN=*), INTENT(IN)                       :: tag, window_name, consumer
      INTEGER, INTENT(IN)                                :: unit_nr

      CHARACTER(LEN=13), DIMENSION(2)                    :: marked_frontier
      INTEGER                                            :: homo, ispin, lumo, n_levels, n_marked, &
                                                            n_occ
      LOGICAL                                            :: homo_marked, lumo_marked

      ! Steps:
      !   1. Without Nevanlinna continuation, hint that no level is assessed
      !   2. Count the marked levels and name the marked frontier of each spin
      !   3. Print the count and warn for each spin with a marked frontier

      ! 1. Without Nevanlinna continuation, hint that no level is assessed
      ! only the Nevanlinna branch of analyt_conti_and_print sets the marks
      IF (.NOT. bs_env%gw_marks_assessed) THEN
         CALL cp_hint(__LOCATION__, &
                      "The GW energies that "//consumer//" builds on are not assessed for reliability: only "// &
                      "PROPERTIES%BANDSTRUCTURE%GW%ANALYTIC_CONTINUATION NEVANLINNA marks unreliable or "// &
                      "multi-solution levels (* or m in its table)")
         RETURN
      END IF

      ! 2. Count the marked levels and name the marked frontier of each spin
      n_marked = 0
      n_levels = 0
      marked_frontier(:) = ""
      DO ispin = 1, bs_env%n_spin
         n_occ = bs_env%n_occ(ispin)
         IF (n_occ < 1 .OR. n_occ >= bs_env%n_ao) CYCLE
         n_levels = n_levels + last_mo - first_mo + 1
         n_marked = n_marked + COUNT(bs_env%gw_unreliable(first_mo:last_mo, 1, ispin) .OR. &
                                     bs_env%gw_multi_solution(first_mo:last_mo, 1, ispin))
         homo = MAXLOC(bs_env%eigenval_GW(1:n_occ, 1, ispin), 1)
         lumo = n_occ + MINLOC(bs_env%eigenval_GW(n_occ + 1:bs_env%n_ao, 1, ispin), 1)
         homo_marked = bs_env%gw_unreliable(homo, 1, ispin) .OR. bs_env%gw_multi_solution(homo, 1, ispin)
         lumo_marked = bs_env%gw_unreliable(lumo, 1, ispin) .OR. bs_env%gw_multi_solution(lumo, 1, ispin)
         IF (homo_marked .AND. lumo_marked) THEN
            marked_frontier(ispin) = "HOMO and LUMO"
         ELSE IF (homo_marked) THEN
            marked_frontier(ispin) = "HOMO"
         ELSE IF (lumo_marked) THEN
            marked_frontier(ispin) = "LUMO"
         END IF
      END DO

      ! 3. Print the count and warn for each spin with a marked frontier
      IF (unit_nr > 0) WRITE (unit_nr, '(T2,A,T61,2I10)') &
         tag//' GW levels of the '//window_name//' (marked * or m, total)', n_marked, n_levels
      DO ispin = 1, bs_env%n_spin
         IF (LEN_TRIM(marked_frontier(ispin)) == 0) CYCLE
         CALL cp_warn(__LOCATION__, &
                      "PROPERTIES%BANDSTRUCTURE%GW marks the quasiparticle "//TRIM(marked_frontier(ispin))// &
                      " of spin "//TRIM(ADJUSTL(cp_to_string(ispin)))//" as not reliable or multi-solution "// &
                      "(* or m in its table). "//consumer//" builds on these energies, so its lowest "// &
                      "excitations are uncertain as well: check the convergence of the GW, for example in "// &
                      "PROPERTIES%BANDSTRUCTURE%GW%NUM_TIME_FREQ_POINTS, before relying on them")
      END DO

   END SUBROUTINE report_gw_level_marks

END MODULE post_scf_bandstructure_types
