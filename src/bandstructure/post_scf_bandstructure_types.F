!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief
!> \author Jan Wilhelm
!> \date 07.2023
! **************************************************************************************************
MODULE post_scf_bandstructure_types
   USE auto_ri_types,                   ONLY: auto_ri_release,&
                                              auto_ri_type
   USE basis_set_types,                 ONLY: deallocate_gto_basis_set,&
                                              gto_basis_set_p_type
   USE cp_blacs_env,                    ONLY: cp_blacs_env_release,&
                                              cp_blacs_env_type
   USE cp_cfm_types,                    ONLY: cp_cfm_release,&
                                              cp_cfm_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_p_type,&
                                              dbcsr_release
   USE cp_dbcsr_operations,             ONLY: dbcsr_deallocate_matrix_set
   USE cp_fm_struct,                    ONLY: cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_release,&
                                              cp_fm_type
   USE dbt_api,                         ONLY: dbt_destroy,&
                                              dbt_type
   USE gw_gamma_q0_corr_types,          ONLY: q0_corr_release,&
                                              q0_corr_type
   USE gw_ri_rs_kp_types,               ONLY: gwkp_type
   USE hfx_types,                       ONLY: dealloc_containers,&
                                              hfx_compression_type
   USE input_constants,                 ONLY: G0W0,&
                                              cohsex_off,&
                                              gw_ac_nevanlinna
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: default_path_length,&
                                              default_string_length,&
                                              dp
   USE kpoint_transform,                ONLY: rskp_prepared_transform_type,&
                                              rskp_transform_release
   USE kpoint_types,                    ONLY: kpoint_release,&
                                              kpoint_type
   USE message_passing,                 ONLY: mp_para_env_release,&
                                              mp_para_env_type
   USE physcon,                         ONLY: evolt
   USE pw_env_types,                    ONLY: pw_env_release,&
                                              pw_env_type
   USE qs_tensors_types,                ONLY: neighbor_list_3c_type
   USE ri_rs_kp_types,                  ONLY: ri_rs_kp_release,&
                                              ri_rs_kp_type,&
                                              steep_exchange_type
   USE ri_rs_types,                     ONLY: ri_rs_env,&
                                              ri_rs_release
   USE task_list_types,                 ONLY: deallocate_task_list,&
                                              task_list_type
   USE time_frequency_grids,            ONLY: time_frequency_grid_release,&
                                              time_frequency_grid_type
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'post_scf_bandstructure_types'

   PUBLIC :: post_scf_bandstructure_type, band_edges_type, soc_window_type, bs_env_release, &
             store_3c_release, store_3c_type, t_destroy_1d, t_destroy_2d

   ! valence band maximum (VBM), conduction band minimum (CBM), direct band gap (DBG),
   ! indirect band gap (IDBG)
   TYPE band_edges_type
      REAL(KIND=dp)                                   :: VBM = -1.0_dp, &
                                                         CBM = -1.0_dp, &
                                                         DBG = -1.0_dp, &
                                                         IDBG = -1.0_dp, &
                                                         E_fermi = -1.0_dp
   END TYPE band_edges_type

   TYPE :: soc_window_type
      INTEGER :: first(2) = 1  ! First MO for each spin
      INTEGER :: n_mo = 0      ! Number of MOs per spin
      INTEGER :: offset = 0    ! Columns before this window in each projected spin block
   END TYPE soc_window_type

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
                                                         do_spin_texture = .FALSE., &
                                                         do_ri_rs_rpa = .FALSE.

      ! grid tasks of the full orbitals for the LDOS
      TYPE(task_list_type), POINTER                   :: task_list_LDOS => NULL()
      ! plane-wave grids of the SCF for the MO cubes of static COHSEX
      TYPE(pw_env_type), POINTER                      :: pw_env_MO_cubes => NULL()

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
      ! sanity bounds of a quasiparticle gap, for the GW check and for methods that build on the GW energies
      REAL(KIND=dp)                                   :: eps_qp_gap = 0.01_dp/evolt, &
                                                         max_qp_gap = 200.0_dp/evolt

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

      ! Γ-point (q→0) head-and-wing correction of W (Γ-only GW, RI-RS and tensor-based)
      TYPE(q0_corr_type)                              :: q0_corr

      ! Work data of periodic RI-RS GW with full k-point sampling
      TYPE(gwkp_type), ALLOCATABLE                    :: gwkp_env

      ! Fit coefficients and RI matrices of RI-RS with k-points
      TYPE(ri_rs_kp_type), POINTER                    :: ri_rs_kp => NULL()

      ! All-electron GW and RPA with k-points: references for the exchange of the steep functions
      TYPE(steep_exchange_type)                       :: steep_exchange

      ! Eigenvalue self-consistency settings
      INTEGER                                         :: evgw0_n_iter = 1
      REAL(KIND=dp)                                   :: evgw0_eps_iter = 5.0E-5_dp

      ! Parameters for automatic RI basis set optimization.
      TYPE(auto_ri_type)                              :: auto_ri = auto_ri_type()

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
      ! all-electron GW (GW%FROZEN_CORE_BELOW_VBM): occupied bands more than frozen_core_below_vbm
      ! below the VBM are core bands 1, ..., n_frozen_core_bands; they are left out of G in χ and Σᶜ
      REAL(KIND=dp)                                :: frozen_core_below_vbm = -1.0_dp
      INTEGER                                      :: n_frozen_core_bands = 0
      ! exponent (bohr^-2) separating core and valence functions per angular momentum l = 0, 1, ...
      REAL(KIND=dp), DIMENSION(0:19)               :: core_valence_exponent_threshold = 10.0_dp
      ! electronic temperature k_B T (Hartree) of G, χ and the RPA energy: 0 for T = 0 (states below
      ! or above the Fermi level), else the temperature of the Fermi-Dirac smearing of the SCF
      REAL(KIND=dp)                                :: temperature = 0.0_dp
      REAL(KIND=dp)                                :: spin_degeneracy = -1.0_dp
      REAL(KIND=dp), DIMENSION(2)                  :: e_fermi = -1.0_dp

      ! kpoint mesh for chi, eps, W
      INTEGER, DIMENSION(:), POINTER               :: nkp_grid_DOS_input => NULL(), &
                                                      nkp_grid_chi_eps_W_input => NULL()
      INTEGER, DIMENSION(3)                        :: nkp_grid_chi_eps_W_orig = -1, &
                                                      nkp_grid_chi_eps_W_extra = -1
      INTEGER                                      :: nkp_chi_eps_W_orig = -1, &
                                                      nkp_chi_eps_W_orig_plus_extra = -1, &
                                                      size_lattice_sum_V = -1
      TYPE(kpoint_type), POINTER                   :: kpoints_chi_eps_W => NULL(), &
                                                      kpoints_DOS => NULL()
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
      ! periodic cell whose W is W(q = 0) plus the Γ-point head-and-wing correction: periodic
      ! large-cell Γ-point GW and static COHSEX (RI-RS and tensor-based)
      LOGICAL                                      :: gamma_point_W = .FALSE.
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
      INTEGER                                      :: nparam_pade = -1
      REAL(KIND=dp)                                :: freq_max_fit = -1.0_dp, &
                                                      input_regularization_minimax = -1.0_dp, &
                                                      regularization_minimax = -1.0_dp

      ! RPA: energy range of the minimax grids stored in the input as WF_CORRELATION%E_GAP and E_RANGE
      LOGICAL                                      :: minimax_energy_range_kept_in_input = .FALSE.

      ! analytic continuation of Σ^c(iω): Padé or Nevanlinna (parameters in gw_utils_nevanlinna)
      INTEGER                                      :: ac_method = gw_ac_nevanlinna

      ! filter threshold for matrix-tensor operations
      REAL(KIND=dp)                                :: eps_filter = -1.0_dp, &
                                                      eps_atom_grid_2d_mat = -1.0_dp

      ! threshold for inverting ao overlap matrix, RI cfm_1d
      REAL(KIND=dp)                                :: eps_eigval_mat_s = -1.0_dp, &
                                                      eps_eigval_mat_RI = -1.0_dp, &
                                                      input_regularization_RI = -1.0_dp, &
                                                      regularization_RI = -1.0_dp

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
      TYPE(cp_blacs_env_type), POINTER             :: blacs_env_tensor => NULL()
      REAL(KIND=dp)                                :: occupation_3c_int = -1.0_dp, &
                                                      max_dist_AO_atoms = -1.0_dp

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

      ! check-arrays for restarting
      LOGICAL, DIMENSION(:), ALLOCATABLE           :: read_chi, &
                                                      calc_chi
      LOGICAL, DIMENSION(:, :), ALLOCATABLE        :: Sigma_c_exists
      LOGICAL                                      :: all_W_exist = .FALSE., &
                                                      Sigma_x_exists = .FALSE., &
                                                      Sigma_c_freq_zero_exists = .FALSE.
      CHARACTER(LEN=default_path_length)           :: prefix = ""
      INTEGER                                      :: unit_nr = -1

      ! parameters and data for basis sets
      TYPE(gto_basis_set_p_type), &
         DIMENSION(:), ALLOCATABLE                 :: basis_set_AO, &
                                                      basis_set_RI
      INTEGER, DIMENSION(:), ALLOCATABLE           :: sizes_AO, &
                                                      sizes_RI
      ! all-electron GW and RPA with frozen core: every contracted function is split exactly,
      ! ϕ_μ = v_μ + h_μ, into its diffuse part v_μ (weighted least-squares fit of ϕ_μ by all diffuse
      ! primitives, exponents <= GW%SEPARATE_CORE_VALENCE_BASIS, of its set and l) and its steep
      ! part h_μ = ϕ_μ - v_μ.
      ! basis_set_AO_valence holds the v_μ
      ! (RI-RS grid, χ, W, Σᶜ and the RI-RS part of Σˣ and E^EXX), basis_set_AO_steep the h_μ (exchange
      ! terms on atom-centred grids), basis_set_AO_mean v_μ + ½ h_μ (products h_μ h_ν of two atoms);
      ! valence_aos(i) and steep_aos(i) are the indices μ in
      ! basis_set_AO of the i-th diffuse and steep part
      TYPE(gto_basis_set_p_type), &
         DIMENSION(:), ALLOCATABLE                 :: basis_set_AO_valence, &
                                                      basis_set_AO_steep, &
                                                      basis_set_AO_mean
      INTEGER, DIMENSION(:), ALLOCATABLE           :: valence_aos, &
                                                      steep_aos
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

      ! Cartesian SOC coefficients before multiplication by the imaginary unit.
      TYPE(cp_fm_type), ALLOCATABLE :: fm_soc_Gamma(:)
      TYPE(rskp_prepared_transform_type), ALLOCATABLE :: soc_transform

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

      ! quantities only needed for small cells and k-point sampling in DFT (tensor_kp)
      INTEGER                                      :: nkp_scf_desymm = -1, &
                                                      nimages_3c = -1, &
                                                      nimages_scf_desymm = -1, &
                                                      nimages_Delta_R = -1
      TYPE(kpoint_type), POINTER                   :: kpoints_scf_desymm => NULL()
      INTEGER, DIMENSION(3)                        :: cell_grid_scf_desymm = -1
      INTEGER, DIMENSION(:, :), ALLOCATABLE        :: index_to_cell_3c, &
                                                      index_to_cell_Delta_R
      INTEGER, DIMENSION(:, :, :), POINTER         :: cell_to_index_3c => NULL()

      ! tensor_kp parallelization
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
      ! all-electron GW with frozen core: C̃_μn(k) of the orbitals projected onto the valence basis
      ! by
      ! least squares (zero rows for the core functions), used by χ, W and Σᶜ
      TYPE(cp_cfm_type), DIMENSION(:, :), ALLOCATABLE   :: cfm_mo_coeff_kp_valence
      ! forces of RPA with steep AO functions, k mesh of the SCF: overlap Sᵛᵛ_μν(k) of the diffuse
      ! parts v_μ and Sᵛᵠ(k) C(k), the overlap ⟨v_μ|ψ_n(k)⟩ with the orbitals (k, spin)
      TYPE(cp_cfm_type), DIMENSION(:), ALLOCATABLE      :: cfm_s_valence_kp
      TYPE(cp_cfm_type), DIMENSION(:, :), ALLOCATABLE   :: cfm_mo_overlap_valence_kp
      TYPE(cp_fm_type), DIMENSION(:), ALLOCATABLE       :: fm_G_S, &
                                                           fm_Sigma_x_R
      TYPE(cp_fm_type), DIMENSION(:, :), ALLOCATABLE    :: fm_chi_R_t, &
                                                           fm_MWM_R_t
      TYPE(cp_fm_type), DIMENSION(:, :, :), ALLOCATABLE :: fm_Sigma_c_R_neg_tau, &
                                                           fm_Sigma_c_R_pos_tau
      REAL(KIND=dp), DIMENSION(:, :, :), ALLOCATABLE    :: v_xc_n
      TYPE(dbt_type), ALLOCATABLE, DIMENSION(:, :)      :: t_3c_int

   END TYPE post_scf_bandstructure_type

   ! e^(-x) is evaluated only for x < stabilize_exp (numerical stability of G(iτ))
   REAL(KIND=dp), PARAMETER, PUBLIC                   :: stabilize_exp = 70.0_dp

   ! matrix names in the GW restart file names
   CHARACTER(LEN=3), PARAMETER, PUBLIC                :: chi_name = "chi"
   CHARACTER(LEN=6), PARAMETER, PUBLIC                :: W_time_name = "W_time"
   CHARACTER(LEN=7), PARAMETER, PUBLIC                :: Sigma_x_name = "Sigma_x"
   CHARACTER(LEN=17), PARAMETER, PUBLIC               :: Sigma_c_freq_zero_name = "Sigma_c_freq_zero"
   CHARACTER(LEN=13), PARAMETER, PUBLIC               :: Sigma_p_name = "Sigma_pos_tau", &
                                                         Sigma_n_name = "Sigma_neg_tau"

CONTAINS

! **************************************************************************************************
!> \brief ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE bs_env_release(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'bs_env_release'

      INTEGER                                            :: handle, ikind

      CALL timeset(routineN, handle)

      CPASSERT(ASSOCIATED(bs_env))

      IF (ALLOCATED(bs_env%soc_transform)) CALL rskp_transform_release(bs_env%soc_transform)
      CALL cp_fm_release(bs_env%fm_soc_Gamma)

      CALL safe_kpoints_release(bs_env%kpoints_chi_eps_W)
      CALL safe_kpoints_release(bs_env%kpoints_DOS)
      CALL safe_kpoints_release(bs_env%kpoints_scf_desymm)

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
      CALL cp_cfm_release(bs_env%cfm_work_mo)
      CALL cp_cfm_release(bs_env%cfm_work_mo_2)

      CALL cp_fm_release(bs_env%fm_G_S)
      CALL cp_fm_release(bs_env%fm_Sigma_x_R)
      CALL cp_fm_release(bs_env%fm_chi_R_t)
      CALL cp_fm_release(bs_env%fm_MWM_R_t)
      CALL cp_fm_release(bs_env%fm_Sigma_c_R_neg_tau)
      CALL cp_fm_release(bs_env%fm_Sigma_c_R_pos_tau)

      CALL t_destroy_2d(bs_env%t_3c_int)

      CALL release_dbcsr_p_type(bs_env%mat_ao_ao)
      CALL release_dbcsr_p_type(bs_env%mat_RI_RI)
      CALL safe_dbcsr_deallocate_matrix_set_1d(bs_env%mat_chi_Gamma_tau)

      CALL release_dbcsr_p_type(bs_env%mat_ao_ao_tensor)
      CALL release_dbcsr_p_type(bs_env%mat_RI_RI_tensor)
      IF (ASSOCIATED(bs_env%blacs_env_tensor)) CALL cp_blacs_env_release(bs_env%blacs_env_tensor)

      CALL safe_cfm_destroy_1d(bs_env%cfm_s_kp)
      CALL safe_cfm_destroy_2d(bs_env%cfm_ks_kp)
      CALL safe_cfm_destroy_2d(bs_env%cfm_mo_coeff_kp)
      CALL safe_cfm_destroy_2d(bs_env%cfm_mo_coeff_kp_valence)
      CALL safe_cfm_destroy_1d(bs_env%cfm_s_valence_kp)
      CALL safe_cfm_destroy_2d(bs_env%cfm_mo_overlap_valence_kp)

      CALL ri_rs_release(bs_env%ri_rs)
      CALL ri_rs_kp_release(bs_env%ri_rs_kp)
      CALL q0_corr_release(bs_env%q0_corr)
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
      IF (ALLOCATED(bs_env%basis_set_AO_valence)) THEN
         DO ikind = 1, SIZE(bs_env%basis_set_AO_valence)
            CALL deallocate_gto_basis_set(bs_env%basis_set_AO_valence(ikind)%gto_basis_set)
         END DO
         DEALLOCATE (bs_env%basis_set_AO_valence)
      END IF
      IF (ALLOCATED(bs_env%basis_set_AO_steep)) THEN
         DO ikind = 1, SIZE(bs_env%basis_set_AO_steep)
            CALL deallocate_gto_basis_set(bs_env%basis_set_AO_steep(ikind)%gto_basis_set)
         END DO
         DEALLOCATE (bs_env%basis_set_AO_steep)
      END IF
      IF (ALLOCATED(bs_env%basis_set_AO_mean)) THEN
         DO ikind = 1, SIZE(bs_env%basis_set_AO_mean)
            CALL deallocate_gto_basis_set(bs_env%basis_set_AO_mean(ikind)%gto_basis_set)
         END DO
         DEALLOCATE (bs_env%basis_set_AO_mean)
      END IF
      IF (ALLOCATED(bs_env%basis_set_RI)) DEALLOCATE (bs_env%basis_set_RI)

      CALL auto_ri_release(bs_env%auto_ri)

      IF (ASSOCIATED(bs_env%task_list_LDOS)) CALL deallocate_task_list(bs_env%task_list_LDOS)
      CALL pw_env_release(bs_env%pw_env_MO_cubes)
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
!> \brief Destroys the tensors of a 1D array and deallocates it.
!> \param t_1d ...
! **************************************************************************************************
   SUBROUTINE t_destroy_1d(t_1d)
      TYPE(dbt_type), ALLOCATABLE, DIMENSION(:)          :: t_1d

      INTEGER                                            :: i

      IF (ALLOCATED(t_1d)) THEN
         DO i = 1, SIZE(t_1d)
            CALL dbt_destroy(t_1d(i))
         END DO
         DEALLOCATE (t_1d)
      END IF

   END SUBROUTINE t_destroy_1d

! **************************************************************************************************
!> \brief Destroys the tensors of a 2D array and deallocates it.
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

END MODULE post_scf_bandstructure_types
