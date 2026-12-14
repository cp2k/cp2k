!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Data storage and other types for propagation via RT-BSE method.
!> \author Stepan Marek (01.24)
! **************************************************************************************************

MODULE rt_bse_types

   USE bandstructure_api,               ONLY: compute_3c_integrals,&
                                              post_scf_bandstructure_type
   USE basis_set_types,                 ONLY: gto_basis_set_p_type
   USE bse_bs_env_link,                 ONLY: report_gw_level_marks
   USE cp_cfm_types,                    ONLY: cp_cfm_create,&
                                              cp_cfm_release,&
                                              cp_cfm_set_all,&
                                              cp_cfm_to_fm,&
                                              cp_cfm_type,&
                                              cp_fm_to_cfm
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_create,&
                                              dbcsr_get_info,&
                                              dbcsr_release,&
                                              dbcsr_type
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_release,&
                                              cp_fm_set_all,&
                                              cp_fm_type
   USE cp_log_handling,                 ONLY: cp_to_string
   USE dbt_api,                         ONLY: dbt_create,&
                                              dbt_destroy,&
                                              dbt_type
   USE force_env_types,                 ONLY: force_env_type
   USE input_constants,                 ONLY: &
        do_bch, do_exact, rtp_bse_ham_gw, rtp_bse_ham_ks, rtp_bse_header_ipa, &
        rtp_bse_kernel_ri_ao, rtp_bse_kernel_ri_rs, rtp_bse_screening_bare, &
        rtp_bse_screening_none, rtp_bse_screening_screened, rtp_method_bse_linearized, &
        use_mom_ref_coac, xc_funct_no_shortcut, xc_none
   USE input_section_types,             ONLY: section_vals_get,&
                                              section_vals_get_subs_vals,&
                                              section_vals_get_subs_vals2,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: default_string_length,&
                                              dp,&
                                              int_8
   USE mathconstants,                   ONLY: z_zero
   USE mo_window,                       ONLY: combine_mo_windows,&
                                              determine_mo_window,&
                                              mo_window_type
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE physcon,                         ONLY: evolt
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_tensors,                      ONLY: neighbor_list_3c_destroy
   USE ri_rs_api,                       ONLY: build_3c_integral_block
   USE rt_propagation_utils,            ONLY: warn_section_unused
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'rt_bse_types'

   #:include "rt_bse_macros.fypp"

   PUBLIC :: rtbse_env_type, &
             rtbse_restart_marker_type, &
             create_rtbse_env, &
             release_rtbse_env, &
             multiply_cfm_fm, &
             multiply_fm_cfm, &
             get_ov_layout, &
             reference_eigenvalues

! **************************************************************************************************
!> \brief One run's share of the work behind a linearized RT-BSE restart set: its steps, its MPI ranks
!>        and OpenMP threads, and its wall times
! **************************************************************************************************
   TYPE rtbse_restart_run_type
      ! the step the run started from, the step of the set as of its commit, ranks and threads
      INTEGER                                                   :: first_step = 0, &
                                                                   last_step = 0, &
                                                                   n_ranks = 0, &
                                                                   n_threads = 0
      ! wall times [s]: the linearized driver up to its time loop, the time loop without the restart
      ! writes, and the restart writes
      REAL(KIND=dp)                                             :: setup_time = 0.0_dp, &
                                                                   propagation_time = 0.0_dp, &
                                                                   write_time = 0.0_dp
   END TYPE rtbse_restart_run_type

! **************************************************************************************************
!> \brief The marker <base>.info of the linearized RT-BSE restart: the committed restart set and
!>        the older sets kept, newest first
! **************************************************************************************************
   TYPE rtbse_restart_marker_type
      ! spin count of the sets, number of sets
      INTEGER                                                   :: n_spin = 0, &
                                                                   n_sets = 0
      ! per set: its step, and the step stamp of the C files it uses
      INTEGER, DIMENSION(:), ALLOCATABLE                        :: step, &
                                                                   c_stamp
      ! per set and spin: the byte sizes of the RE, IM and C files, index (part, spin, set)
      INTEGER(KIND=int_8), DIMENSION(:, :, :), ALLOCATABLE      :: file_size
      ! per set: the runs behind it, oldest first, runs(1:n_runs(set), set)
      INTEGER, DIMENSION(:), ALLOCATABLE                        :: n_runs
      TYPE(rtbse_restart_run_type), DIMENSION(:, :), ALLOCATABLE :: runs
   END TYPE rtbse_restart_marker_type

! **************************************************************************************************
!> \brief State of an RT-BSE run, full or linearized: the input, the propagated densities, the
!>        reference Hamiltonian, the kernel workspaces and the traces for the Fourier transform.
!>        The fields of the linearized propagation are documented where they are declared.
!> \param n_spin Number of spin channels that are present
!> \param n_ao Number of atomic orbitals
!> \param n_RI Number of RI orbitals
!> \param n_occ Number of occupied orbitals, spin dependent
!> \param spin_degeneracy Number of electrons per orbital
!> \param field Electric field calculated at the given timestep
!> \param moments Dipole operators (2nd index = spin) along the Cartesian directions about the PRINT%MOMENTS reference point;
!>                they give the moments trace and drive the linearized kick and field
!> \param moments_field Moment operators (2nd index = spin) along cartesian directions - used to coupling to the field -
!>                origin bound to unit cell; full RT-BSE only
!> \param sim_step Current step of the simulation
!> \param sim_start Starting step of the simulation
!> \param sim_nsteps Number of steps of the simulation
!> \param sim_time Current time of the simulation
!> \param sim_dt Timestep of the simulation
!> \param sim_dt_restart Original-run timestep read from the trace on restart (< 0 when not a restart)
!> \param etrs_threshold Self-consistency threshold for enforced time reversal symmetry propagation
!> \param exp_accuracy Threshold for matrix exponential calculation
!> \param dft_control DFT control parameters
!> \param ham_effective Real and imaginary part of the effective Hamiltonian used to propagate
!>                      the density matrix
!> \param ham_reference Reference Hamiltonian, which does not change in the
!>                      propagation = DFT+G0W0 - initial Hartree - initial COHSEX
!> \param ham_workspace Workspace matrices for use with the Hamiltonian propagation - storage of
!>                      exponential propagators etc.
!> \param rho Density matrix at the current time step
!> \param rho_new Density matrix - workspace in ETRS
!> \param rho_new_last Density matrix - workspace in ETRS; the phase-restored copy of
!>                     build_rho_phase_restored in the linearized propagation
!> \param rho_M Density matrix - workspace in ETRS
!> \param S_inv_fm Inverse overlap matrix, full matrix
!> \param S_fm Overlap matrix, full matrix
!> \param rho_dbcsr Density matrix, sparse matrix
!> \param rho_workspace Matrices for storage of density matrix at different timesteps for
!>                      interpolation and self-consistency checks etc.
!> \param v_dbcsr Sparse matrix with bare Coulomb in RI basis
!> \param w_dbcsr Sparse matrix with correlation part of dressed Coulomb in RI basis (without bare Coulomb)
!> \param screened_dbt Tensor for screened Coulomb interaction
!> \param greens_dbt Tensor for greens function/density matrix
!> \param t_3c_w Tensor containing 3c integrals
!> \param t_3c_work_RI_AO__AO Tensor sigma contraction
!> \param t_3c_work2_RI_AO__AO Tensor sigma contraction
!> \param sigma_SEX Screened exchange self-energy
!> \param sigma_COH Coulomb hole self-energy
!> \param hartree_curr Current Hartree matrix
!> \param etrs_max_iter Maximum number of ETRS iterations
!> \param ham_reference_type Which Hamiltonian to use as single particle basis
!> \param mat_exp_method Which method to use for matrix exponentiation
!> \param unit_nr Number of output unit
!> \param int_3c_array Array containing the local 3c integrals
!> \author Stepan Marek (01.24)
! **************************************************************************************************
   TYPE rtbse_env_type
      INTEGER                                                   :: n_spin = 1, &
                                                                   n_ao = -1, &
                                                                   n_RI = -1
      INTEGER, DIMENSION(2)                                     :: n_occ = -1
      ! Active MO window for linearized RT-BSE truncation. When no truncation is requested,
      ! first_active_mo=1, last_active_mo=n_ao, and mo_active=n_ao. The window is the
      ! combined inclusive bound that covers both spin channels.
      INTEGER                                                   :: first_active_mo = 1, &
                                                                   last_active_mo = -1, &
                                                                   mo_active = -1
      REAL(KIND=dp)                                             :: rtbse_energy_cutoff_occ = -1.0_dp, &
                                                                   rtbse_energy_cutoff_empty = -1.0_dp
      LOGICAL                                                   :: active_mo_truncation = .FALSE.
      LOGICAL                                                   :: linearized = .FALSE.
      ! Tamm-Dancoff approximation switch (linearized RT-BSE only).
      LOGICAL                                                   :: tda_active = .FALSE.
      ! First-peak shift for the TDA path (linearized RT-BSE only).
      ! Shifts active-MO single-particle diagonals by +Omega_0/2 (occ) / -Omega_0/2 (virt)
      ! with Omega_0 = eps_min_ai so the lowest active OV mode oscillates at zero in the
      ! rotating frame (RK4-exact for peak 1). omega_max becomes the full active OV width
      ! Delta = eps_max_ai - eps_min_ai. The resulting rotating-frame density is undone
      ! at I/O so observables stay lab-frame. Without an active OV pair of positive lowest
      ! gap no shift is applied and the full window is kept, with a warning.
      LOGICAL                                                   :: tda_shift_to_first_peak = .FALSE.
      REAL(KIND=dp)                                             :: omega_shift = 0.0_dp
      ! Kernel switches shared by initialization and propagation: the linearized RT-BSE sets them
      ! from the KERNEL header, SCREENING and DEBUG_DISABLE_HARTREE; the full one keeps both on.
      LOGICAL                                                   :: kernel_hartree = .TRUE., &
                                                                   kernel_exchange = .TRUE.
      ! Interaction of the exchange kernel, from KERNEL%SCREENING on the linearized path, and the
      ! factor of the bare V under SCREENING ALPHA; the full RT-BSE neither sets nor reads them, its
      ! exchange follows RTBSE_HAMILTONIAN.
      INTEGER                                                   :: screening = rtp_bse_screening_screened
      REAL(KIND=dp)                                             :: alpha_screening = 1.0_dp
      ! RI framework for the linRTBSE Hartree + screened-exchange kernels, set by the KERNEL_RI
      ! input keyword (DEFAULT inherits bs_env%do_gw_ri_rs; RS/AO force; full RT-BSE forced AO).
      ! .TRUE. = RI-RS grid kernels, .FALSE. = AO-RI. The required grid and the V^aux and W^0
      ! kernels are built on demand and reused across steps.
      LOGICAL                                                   :: rirs_kernel = .FALSE.
      ! RI-RS Hartree kernel V^aux_PQ = [M^-1 V^tr M^-1]_PQ, applied as Z V^aux Z^T, never formed
      TYPE(dbcsr_type)                                          :: mat_V_aux = dbcsr_type()
      ! RI-RS SEX kernel on the grid, W^0_ll' = sum_PQ Z_lP W^aux_PQ Z_l'Q, W^aux = V + W^c(ω=0) or V
      TYPE(dbcsr_type)                                          :: mat_W0_grid = dbcsr_type()
      ! .TRUE. once the matrix of the same name is built; release_rtbse_env releases only those
      LOGICAL                                                   :: V_aux_built = .FALSE., &
                                                                   W0_grid_built = .FALSE.
      ! EPS_FILTER_RHO: filters Δρ_AO before the RI-RS grid projection of SEX, which the Hartree reuses while SEX runs
      REAL(KIND=dp)                                             :: eps_filter_rho = -1.0_dp
      ! CUTOFF_RADIUS_W0 (bohr): W^0 grid block pairs whose centroids lie further apart are dropped
      REAL(KIND=dp)                                             :: cutoff_radius_w0 = -1.0_dp
      ! Liouvillian eigenvalue diagnostic, once at init without propagation: assemble_abba_blocks probes
      ! apply_liouvillian for A (TDA) or A+B and A-B (ABBA), diagonalized directly or by Cholesky reduction
      LOGICAL                                                   :: diagnose_liouvillian_eig = .FALSE.
      ! AUTO_TIMESTEP: rewrite TIMESTEP and STEPS to fit t*, the smaller of the RK4 stability bound and the EFIELD's
      ! time scales
      LOGICAL                                                   :: auto_timestep = .FALSE.
      ! the bound that sets t*: the RK4 stability, an EFIELD's carrier frequency plus Ω_0 or a GAUSSIAN's SIGMA
      CHARACTER(LEN=24)                                         :: maximum_timestep_set_by = "RK4 stability"
      ! Owned fm structures sized to the active MO window. Equal to the full n_ao x n_ao
      ! when no truncation is active.
      TYPE(cp_fm_struct_type), POINTER                          :: fm_struct_mo_active => NULL()
      ! n_ao x mo_active fm struct used for C_active and AO<->MO rectangular intermediates.
      TYPE(cp_fm_struct_type), POINTER                          :: fm_struct_ao_mo_active => NULL()
      ! Liouvillian-diagnostic struct: (N_OV_joint x N_OV_joint), spin blocks stacked, on the
      ! same BLACS context as fm_struct_mo_active. Allocated only when diagnose_liouvillian_eig=.TRUE..
      TYPE(cp_fm_struct_type), POINTER                          :: fm_struct_ov_pairs => NULL()
      ! Truncated MO coefficient slabs C_active(:,:) of size n_ao x mo_active for each spin
      ! (only allocated for the linearized path).
      TYPE(cp_fm_type), DIMENSION(:), POINTER                   :: C_active => NULL()
      ! Rectangular n_ao x mo_active scratch used by linearized AO<->MO transforms.
      TYPE(cp_fm_type), DIMENSION(:), POINTER                   :: ao_mo_workspace => NULL()
      REAL(KIND=dp)                                             :: spin_degeneracy = 2
      REAL(KIND=dp), DIMENSION(3)                               :: field = 0.0_dp
      TYPE(cp_fm_type), DIMENSION(:, :), POINTER                :: moments => NULL(), &
                                                                   moments_field => NULL()
      INTEGER                                                   :: sim_step = 0, &
                                                                   sim_start = 0, &
                                                                   ! Needed to continue runs by loading previous moments trace
                                                                   sim_start_orig = 0, &
                                                                   sim_nsteps = -1, &
                                                                   ! Reference point of the moments, PRINT%MOMENTS%REFERENCE:
                                                                   ! the moments trace and the linearized kick and field;
                                                                   ! full RT-BSE's field moments use the origin
                                                                   moment_ref_type = use_mom_ref_coac
      ! Restart output bookkeeping: RESTART.trace is rewritten (header + prefix) at the first step with
      ! the restart key on, then appended
      LOGICAL                                                   :: restart_trace_written = .FALSE.
      ! the step stamp of this run's C files, 0 until the run's first restart write writes them; the
      ! set continued from, an index into restart_marker valid until that write, 0 for a fresh run
      INTEGER                                                   :: restart_c_stamp = 0, &
                                                                   restart_set = 0
      ! the sizes of this run's C files per spin as written, on the source rank, which every marker records
      INTEGER(KIND=int_8), DIMENSION(2)                         :: restart_c_size = 0_int_8
      ! the restart sets the committed marker names
      TYPE(rtbse_restart_marker_type)                           :: restart_marker
      ! the runs behind the set continued from, this run's row with its write time so far, and the start
      ! of its time loop [s], from which each new set's history is built
      TYPE(rtbse_restart_run_type), DIMENSION(:), ALLOCATABLE   :: restart_history
      TYPE(rtbse_restart_run_type)                              :: restart_run
      REAL(KIND=dp)                                             :: restart_loop_start = 0.0_dp
      ! the RK4 wall time since the last restart write [s], and whether the slow-write warning was printed
      REAL(KIND=dp)                                             :: restart_rk4_walltime = 0.0_dp
      LOGICAL                                                   :: restart_io_warned = .FALSE.
      ! a linearized continuation: the trace's t = 0 dipole minus this run's ground-state dipole, added to each
      ! moment so that its moments keep the first run's ground-state dipole. Index 1 : spin, Index 2 : direction
      REAL(KIND=dp), DIMENSION(2, 3)                            :: restart_moments_shift = 0.0_dp
      REAL(KIND=dp), DIMENSION(:), POINTER                      :: user_moment_ref_point => NULL()
      REAL(KIND=dp)                                             :: sim_time = 0.0_dp, &
                                                                   sim_dt = 0.1_dp, &
                                                                   ! Original-run dt from the trace header on restart (< 0 when not
                                                                   ! a restart); AUTO_TIMESTEP reuses it instead of recomputing dt
                                                                   sim_dt_restart = -1.0_dp, &
                                                                   maximum_timestep = -1.0_dp, &
                                                                   ! MOTION%MD%TIMESTEP as input, before AUTO_TIMESTEP resets it
                                                                   sim_dt_input = -1.0_dp, &
                                                                   ! the smallest GAUSSIAN SIGMA (< 0 without one) and the
                                                                   ! fastest EFIELD frequency ω_L + Ω_0 (0 without an EFIELD,
                                                                   ! or when no field has a carrier and Ω_0 is 0)
                                                                   field_sigma_min = -1.0_dp, &
                                                                   field_omega_src = 0.0_dp, &
                                                                   omega_max = -1.0_dp, &
                                                                   etrs_threshold = 1.0e-7_dp, &
                                                                   exp_accuracy = 1.0e-10_dp
      TYPE(dft_control_type), POINTER                           :: dft_control => NULL()
      ! The SCF and GW environments the run starts from
      TYPE(qs_environment_type), POINTER                        :: qs_env => NULL()
      TYPE(post_scf_bandstructure_type), POINTER                :: bs_env => NULL()
      ! Stores data needed for reading/writing to the restart files
      TYPE(section_vals_type), POINTER                          :: restart_section => NULL(), &
                                                                   field_section => NULL(), &
                                                                   rho_section => NULL(), &
                                                                   eig_section => NULL(), &
                                                                   moments_section => NULL(), &
                                                                   rtp_section => NULL()
      LOGICAL                                                   :: restart_extracted = .FALSE.

      ! Different indices signify different spins
      TYPE(cp_cfm_type), DIMENSION(:), POINTER                  :: ham_effective => NULL()
      TYPE(cp_cfm_type), DIMENSION(:), POINTER                  :: ham_reference => NULL()
      ! Linearized RT-BSE: the active single-particle energies, the diagonal of H^0, replicated over
      ! all ranks. Drives the [H^0,rho]_mn = (eps_m - eps_n) rho_mn element-wise commutator (mo_active x n_spin).
      REAL(KIND=dp), DIMENSION(:, :), POINTER                  :: eps_active => NULL()
      ! Original run's unshifted active reference eigenvalues stashed from RESTART.trace at read time;
      ! compared against this run's once the Hamiltonian is built (consistency heads-up), then freed.
      REAL(KIND=dp), DIMENSION(:, :), POINTER                  :: eps_active_restart => NULL()
      TYPE(cp_cfm_type), DIMENSION(:), POINTER                  :: ham_workspace => NULL()
      TYPE(cp_cfm_type), DIMENSION(:), POINTER                  :: sigma_SEX => NULL()
      TYPE(cp_fm_type), DIMENSION(:), POINTER                   :: sigma_COH => NULL(), &
                                                                   hartree_curr => NULL()
      ! AO-sized SEX and Hartree buffers of the linearized RT-BSE kernels; the MO-sized sigma_SEX and
      ! hartree_curr above serve full RT-BSE only. Only allocated when linearized=.TRUE..
      TYPE(cp_cfm_type), DIMENSION(:), POINTER                  :: sigma_SEX_ao => NULL()
      TYPE(cp_fm_type)                                          :: hartree_curr_ao = cp_fm_type()
      ! Summed AO kernel Σ^SEX + g V^H of one spin (fm_s struct, as sigma_SEX_ao), rewritten by
      ! apply_liouvillian before its one AO-to-MO transform.
      TYPE(cp_cfm_type)                                         :: kernel_ao = cp_cfm_type()
      ! Shared AO Hartree buffers for every shell and kernel, on the fm_s struct of rho_ao_scratch
      ! and sigma_SEX_ao: rho_total_ao_scratch, the spin sum; hartree_total_ao = V_H[sum].
      TYPE(cp_cfm_type)                                         :: rho_total_ao_scratch = cp_cfm_type(), &
                                                                   hartree_total_ao = cp_cfm_type()
      ! Spin-summed grid density n_l = diag(φρφ^T) of the exchange kernel, before its Hadamard and spin
      ! degeneracy, reused by the RI-RS Hartree; Re/Im of size n_grid from initialize_hartree_potential,
      ! Im only in TDA; passed as accumulators beside rtbse_env, never read through it.
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)                 :: hartree_diag_re, hartree_diag_im
      ! mo_active x mo_active real workspace pair used in MO-side transforms (linearized only).
      TYPE(cp_fm_type), DIMENSION(:), POINTER                   :: real_workspace_mo => NULL()
      ! Liouvillian-diagnostic matrices on the joint OV-pair struct (N_OV_joint, spin blocks stacked),
      ! only while diagnose_liouvillian_eigenvalues runs: A in L_pairs (TDA), or A-B and A+B in
      ! AmB_scratch and ApB_scratch (ABBA), overwritten by the Cholesky reduction; the energies go to
      ! eigenvalues_liouvillian
      TYPE(cp_cfm_type)                                         :: L_pairs = cp_cfm_type(), &
                                                                   eigvecs_pairs = cp_cfm_type(), &
                                                                   AmB_scratch = cp_cfm_type(), &
                                                                   ApB_scratch = cp_cfm_type()
      REAL(KIND=dp), DIMENSION(:), POINTER                      :: eigenvalues_liouvillian => NULL()

      TYPE(cp_cfm_type), DIMENSION(:), POINTER                  :: rho => NULL(), &
                                                                   rho_new => NULL(), &
                                                                   rho_new_last => NULL(), &
                                                                   rho_M => NULL(), &
                                                                   rho_orig => NULL(), &
                                                                   rho_ao_scratch => NULL(), &
                                                                   drho_probe => NULL(), &
                                                                   L_drho => NULL()
      ! MO-side masking and conjugate-transpose scratch, reused by every spin in turn (linearized)
      TYPE(cp_cfm_type)                                         :: rho_delta_mo = cp_cfm_type()
      ! Workspace for rk4 in linearized RTBSE
      TYPE(cp_cfm_type), DIMENSION(:), POINTER                  :: rk4_coefficients => NULL()
      ! the EFIELD's dipole source (f_n - f_m) sum_j E_j(t) D^j_mn of one spin at one RK4 stage
      ! (linearized, with an EFIELD); its own buffer, since the Liouvillian owns its scratch
      TYPE(cp_cfm_type)                                         :: field_source = cp_cfm_type()

      TYPE(cp_fm_type)                                          :: S_inv_fm = cp_fm_type(), &
                                                                   S_fm = cp_fm_type()
      ! Many routines require overlap in the complex format
      TYPE(cp_cfm_type)                                         :: S_cfm = cp_cfm_type()
      TYPE(dbcsr_type)                                          :: rho_dbcsr = dbcsr_type(), &
                                                                   v_ao_dbcsr = dbcsr_type()
      ! Indices only correspond to different workspaces
      TYPE(cp_cfm_type), DIMENSION(:), POINTER                  :: rho_workspace => NULL()
      ! Many methods use real and imaginary parts separately - prevent unnecessary reallocation
      TYPE(cp_fm_type), DIMENSION(:), POINTER                   :: real_workspace => NULL()
      ! AO-sized complex scratch used to stage the real part in get_sigma_complex.
      TYPE(cp_cfm_type), DIMENSION(:), POINTER                  :: sigma_complex_workspace => NULL()
      ! Workspace for saving the values for FT
      ! Index 1 : spin, Index 2 : direction, Index 3 : time point
      COMPLEX(KIND=dp), DIMENSION(:, :, :), POINTER               :: moments_trace => NULL()
      REAL(KIND=dp), DIMENSION(:), POINTER                      :: time_trace => NULL()
      ! Index 1 : direction, Index 2 : time point
      COMPLEX(KIND=dp), DIMENSION(:, :), POINTER                 :: field_trace => NULL()
      ! RI-basis Coulomb matrices of the AO-RI kernels: v_dbcsr = V, w_dbcsr = the W of KERNEL%SCREENING
      TYPE(dbcsr_type)                                          :: v_dbcsr = dbcsr_type(), &
                                                                   w_dbcsr = dbcsr_type()
#if defined(FTN_NO_DEFAULT_INIT)
      TYPE(dbt_type)                                            :: screened_dbt, &
                                                                   greens_dbt, &
                                                                   t_3c_w, &
                                                                   t_3c_work_RI_AO__AO, &
                                                                   t_3c_work2_RI_AO__AO
#else
      TYPE(dbt_type)                                            :: screened_dbt = dbt_type(), &
                                                                   greens_dbt = dbt_type(), &
                                                                   t_3c_w = dbt_type(), &
                                                                   t_3c_work_RI_AO__AO = dbt_type(), &
                                                                   t_3c_work2_RI_AO__AO = dbt_type()
#endif
      INTEGER                                                   :: etrs_max_iter = 10
      INTEGER                                                   :: ham_reference_type = rtp_bse_ham_gw
      INTEGER                                                   :: mat_exp_method = do_bch
      INTEGER                                                   :: unit_nr = -1
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER                :: int_3c_array => NULL()

   END TYPE rtbse_env_type

CONTAINS

! **************************************************************************************************
!> \brief Allocates structures and prepares rtbse_env for run
!> \param rtbse_env rtbse_env_type that is initialised
!> \param force_env Force environment - entry point of the calculation
!> \param linearized Optional; when present and .TRUE., configure the environment for the linearized RT-BSE path
!> \date 02.2024
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE create_rtbse_env(rtbse_env, force_env, linearized)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      TYPE(force_env_type), POINTER                      :: force_env
      LOGICAL, OPTIONAL                                  :: linearized

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'create_rtbse_env'

      INTEGER                                            :: handle, i, i_spin, k
      LOGICAL                                            :: debug_disable_hartree
      TYPE(cp_fm_struct_type), POINTER                   :: mo_struct
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(section_vals_type), POINTER                   :: input, md_sec

      CALL timeset(routineN, handle)

      ! Steps:
      !   1. Allocate rtbse_env and copy the sizes from bs_env
      !   2. Read the time step and the RTBSE keywords
      !   3. Reset the linearized-only keywords for full RT-BSE, and the shift outside TDA
      !   4. Check the QP gap, fix the active MO window, report the GW marks, build the matrix structs
      !   5. Read the step range and print sections, warn on unused ones, point to qs_env and bs_env, check HF
      !   6. Allocate the moments, densities and Hamiltonian workspaces
      !   7. Allocate the matrices of the full propagator
      !   8. Allocate the linearized MO and kernel workspaces and the AO workspaces

      ! 1. Allocate rtbse_env and copy the sizes from bs_env
      NULLIFY (rtbse_env, mo_struct)
      ALLOCATE (rtbse_env)
      IF (PRESENT(linearized)) rtbse_env%linearized = linearized
      ! Extract the other types first
      CALL get_qs_env(force_env%qs_env, &
                      bs_env=bs_env, &
                      dft_control=rtbse_env%dft_control, &
                      input=input)
      IF (.NOT. ASSOCIATED(bs_env)) THEN
         CPABORT("Cannot run RT-BSE without running GW calculation (PROPERTIES) before")
      END IF
      ! Number of spins
      rtbse_env%n_spin = bs_env%n_spin
      ! Number of atomic orbitals
      rtbse_env%n_ao = bs_env%n_ao
      ! Number of auxiliary basis orbitals
      rtbse_env%n_RI = bs_env%n_RI
      ! Number of occupied orbitals - for closed shell equals to half the number of electrons
      rtbse_env%n_occ(:) = bs_env%n_occ(:)
      ! Spin degeneracy - number of spins per orbital
      rtbse_env%spin_degeneracy = bs_env%spin_degeneracy
      ! Default field is zero
      rtbse_env%field(:) = 0.0_dp
      ! Default time is zero
      rtbse_env%sim_step = 0
      rtbse_env%sim_time = 0
      ! 2. Read the time step and the RTBSE keywords
      ! Time step is taken from MOTION%MD
      md_sec => section_vals_get_subs_vals(force_env%root_section, "MOTION%MD")
      CALL section_vals_val_get(md_sec, "TIMESTEP", r_val=rtbse_env%sim_dt)
      ! Threshold for etrs is taken from the eps_energy from RT propagation
      rtbse_env%etrs_threshold = rtbse_env%dft_control%rtp_control%eps_ener
      rtbse_env%exp_accuracy = rtbse_env%dft_control%rtp_control%eps_exp
      ! Recover custom options
      ! the linearized RT-BSE takes its energies from KERNEL%ENERGIES, the full one from RTBSE_HAMILTONIAN
      IF (rtbse_env%linearized) THEN
         rtbse_env%ham_reference_type = rtbse_env%dft_control%rtp_control%rtbse_energies
      ELSE
         rtbse_env%ham_reference_type = rtbse_env%dft_control%rtp_control%rtbse_ham
      END IF
      rtbse_env%etrs_max_iter = rtbse_env%dft_control%rtp_control%max_iter
      rtbse_env%mat_exp_method = rtbse_env%dft_control%rtp_control%mat_exp
      CALL section_vals_val_get(input, "DFT%REAL_TIME_PROPAGATION%RTBSE%ENERGY_CUTOFF_OCC", &
                                r_val=rtbse_env%rtbse_energy_cutoff_occ)
      CALL section_vals_val_get(input, "DFT%REAL_TIME_PROPAGATION%RTBSE%ENERGY_CUTOFF_EMPTY", &
                                r_val=rtbse_env%rtbse_energy_cutoff_empty)
      CALL section_vals_val_get(input, "DFT%REAL_TIME_PROPAGATION%RTBSE%TDA", &
                                l_val=rtbse_env%tda_active)
      CALL section_vals_val_get(input, "DFT%REAL_TIME_PROPAGATION%RTBSE%TDA_SHIFT_TO_FIRST_PEAK", &
                                l_val=rtbse_env%tda_shift_to_first_peak)
      CALL section_vals_val_get(input, "DFT%REAL_TIME_PROPAGATION%RTBSE%AUTO_TIMESTEP", &
                                l_val=rtbse_env%auto_timestep)
      ! the kernels of the KERNEL header and SCREENING; DEBUG_DISABLE_HARTREE acts as given beside any header
      IF (rtbse_env%linearized) THEN
         CALL section_vals_val_get(input, "DFT%REAL_TIME_PROPAGATION%RTBSE%DEBUG_DISABLE_HARTREE", &
                                   l_val=debug_disable_hartree)
         rtbse_env%kernel_hartree = rtbse_env%dft_control%rtp_control%rtbse_kernel_header /= rtp_bse_header_ipa &
                                    .AND. .NOT. debug_disable_hartree
         rtbse_env%screening = rtbse_env%dft_control%rtp_control%rtbse_screening
         rtbse_env%alpha_screening = rtbse_env%dft_control%rtp_control%rtbse_alpha
         rtbse_env%kernel_exchange = rtbse_env%dft_control%rtp_control%rtbse_kernel_header /= rtp_bse_header_ipa &
                                     .AND. rtbse_env%screening /= rtp_bse_screening_none
      END IF
      ! RI-RS kernel switch (KERNEL_RI: DEFAULT=do_gw_ri_rs, RS/AO force, full-RTBSE force-off)
      CALL rtbse_resolve_rirs_flag(force_env%qs_env, bs_env, rirs_kernel=rtbse_env%rirs_kernel)
      ! the GW keeps its 3c neighbour list for the RT-BSE; the RI-RS kernels do not read it
      IF (rtbse_env%rirs_kernel .AND. ASSOCIATED(bs_env%nl_3c%ij_list) .AND. .NOT. bs_env%keep_3c_nl) THEN
         CALL neighbor_list_3c_destroy(bs_env%nl_3c)
      END IF
      CALL section_vals_val_get(input, "DFT%REAL_TIME_PROPAGATION%RTBSE%DIAGNOSE_LIOUVILLIAN_EIG", &
                                l_val=rtbse_env%diagnose_liouvillian_eig)
      CALL section_vals_val_get(input, "DFT%REAL_TIME_PROPAGATION%RTBSE%EPS_FILTER_RHO", &
                                r_val=rtbse_env%eps_filter_rho)
      CALL section_vals_val_get(input, "DFT%REAL_TIME_PROPAGATION%RTBSE%CUTOFF_RADIUS_W0", &
                                r_val=rtbse_env%cutoff_radius_w0)

      ! 3. Reset the linearized-only keywords for full RT-BSE, and the shift outside TDA
      IF (.NOT. rtbse_env%linearized) THEN
         rtbse_env%rtbse_energy_cutoff_occ = -1.0_dp
         rtbse_env%rtbse_energy_cutoff_empty = -1.0_dp
         rtbse_env%auto_timestep = .FALSE.
         rtbse_env%tda_shift_to_first_peak = .FALSE.
         ! rirs_kernel is already forced .FALSE. here by rtbse_resolve_rirs_flag.
         rtbse_env%diagnose_liouvillian_eig = .FALSE.
         rtbse_env%eps_filter_rho = -1.0_dp
         rtbse_env%cutoff_radius_w0 = -1.0_dp
      END IF
      ! First-peak shift only makes sense within TDA; force-disable otherwise.
      IF (.NOT. rtbse_env%tda_active) rtbse_env%tda_shift_to_first_peak = .FALSE.
      rtbse_env%omega_shift = 0.0_dp

      ! 4. Check the QP gap, fix the active MO window, report the GW marks, build the matrix structs
      CALL check_qp_gap_sanity(rtbse_env, bs_env)
      CALL determine_active_mo_window(rtbse_env, bs_env)
      ! the GW levels enter only on GW energies; the full RT-BSE's active MOs are all levels
      IF (rtbse_env%ham_reference_type == rtp_bse_ham_gw) THEN
         CALL report_gw_level_marks(bs_env, rtbse_env%first_active_mo, rtbse_env%last_active_mo, "RTBSE|", &
                                    "active MOs", "DFT%REAL_TIME_PROPAGATION%RTBSE", bs_env%unit_nr)
      END IF
      ! Choose the matrix struct used for MO-side persistent matrices.
      ! Linearized RT-BSE: mo_active x mo_active. Full RT-BSE: full AO struct (unchanged).
      IF (rtbse_env%linearized) THEN
         ! Owned active-MO matrix structure (identical to the full n_ao x n_ao struct when no
         ! truncation is active)
         NULLIFY (rtbse_env%fm_struct_mo_active)
         CALL cp_fm_struct_create(rtbse_env%fm_struct_mo_active, &
                                  bs_env%fm_ks_Gamma(1)%matrix_struct%para_env, &
                                  bs_env%fm_ks_Gamma(1)%matrix_struct%context, &
                                  rtbse_env%mo_active, rtbse_env%mo_active)
         ! Rectangular n_ao x mo_active struct used for C_active and AO<->MO intermediates
         NULLIFY (rtbse_env%fm_struct_ao_mo_active)
         CALL cp_fm_struct_create(rtbse_env%fm_struct_ao_mo_active, &
                                  bs_env%fm_ks_Gamma(1)%matrix_struct%para_env, &
                                  bs_env%fm_ks_Gamma(1)%matrix_struct%context, &
                                  rtbse_env%n_ao, rtbse_env%mo_active)
         mo_struct => rtbse_env%fm_struct_mo_active
      ELSE
         mo_struct => bs_env%fm_s_Gamma%matrix_struct
      END IF
      ! 5. Read the step range and print sections, warn on unused ones, point to qs_env and bs_env, check HF
      ! Output unit number, recovered from the post_scf_bandstructure_type
      rtbse_env%unit_nr = bs_env%unit_nr
      ! Sim start index and total number of steps as well
      CALL section_vals_val_get(md_sec, "STEP_START_VAL", i_val=rtbse_env%sim_start)
      ! Copy this value to sim_start_orig for continuation runs
      rtbse_env%sim_start_orig = rtbse_env%sim_start
      CALL section_vals_val_get(md_sec, "STEPS", i_val=rtbse_env%sim_nsteps)

      rtbse_env%rtp_section => section_vals_get_subs_vals(input, "DFT%REAL_TIME_PROPAGATION")
      ! Get the restart section
      rtbse_env%restart_section => section_vals_get_subs_vals(rtbse_env%rtp_section, "PRINT%RESTART")
      rtbse_env%restart_extracted = .FALSE.
      rtbse_env%field_section => section_vals_get_subs_vals(rtbse_env%rtp_section, "PRINT%FIELD")
      rtbse_env%moments_section => section_vals_get_subs_vals(rtbse_env%rtp_section, "PRINT%MOMENTS")
      ! Moment specification
      CALL section_vals_val_get(rtbse_env%rtp_section, "PRINT%MOMENTS%REFERENCE", &
                                i_val=rtbse_env%moment_ref_type)
      CALL section_vals_val_get(rtbse_env%rtp_section, "PRINT%MOMENTS%REFERENCE_POINT", &
                                r_vals=rtbse_env%user_moment_ref_point)
      rtbse_env%rho_section => section_vals_get_subs_vals(rtbse_env%rtp_section, "PRINT%DENSITY_MATRIX")
      rtbse_env%eig_section => section_vals_get_subs_vals(rtbse_env%rtp_section, "PRINT%LIOUVILLIAN_EIG")
      ! Warn the user about print sections which are not yet implemented in the RTBSE run
      CALL warn_section_unused(rtbse_env%rtp_section, "PRINT%CURRENT", &
                               "CURRENT print section not yet implemented for RTBSE.")
      CALL warn_section_unused(rtbse_env%rtp_section, "PRINT%E_CONSTITUENTS", &
                               "E_CONSTITUENTS print section not yet implemented for RTBSE.")
      CALL warn_section_unused(rtbse_env%rtp_section, "PRINT%PROGRAM_RUN_INFO", &
                               "PROGRAM_RUN_INFO print section not yet implemented for RTBSE.")
      CALL warn_section_unused(rtbse_env%rtp_section, "PRINT%PROJECTION_MO", &
                               "PROJECTION_MO print section not yet implemented for RTBSE.")
      CALL warn_section_unused(rtbse_env%rtp_section, "PRINT%RESTART_HISTORY", &
                               "RESTART_HISTORY print section not yet implemented for RTBSE.")
      ! References to the parent qs_env / bs_env
      rtbse_env%qs_env => force_env%qs_env
      rtbse_env%bs_env => bs_env
      IF (rtbse_env%linearized) CALL check_hf_consistency(rtbse_env, bs_env)

      ! 6. Allocate the moments, densities and Hamiltonian workspaces
      ! In linearized RT-BSE these store the MO-active transformed dipole moments;
      ! in full RT-BSE they remain AO-sized (initialized from overlap template).
      NULLIFY (rtbse_env%moments)
      ALLOCATE (rtbse_env%moments(3, rtbse_env%n_spin))
      DO i_spin = 1, rtbse_env%n_spin
         DO k = 1, 3
            CALL cp_fm_create(rtbse_env%moments(k, i_spin), mo_struct)
         END DO
      END DO

      ! Allocate space for density propagation and other operations.
      ! In linearized RT-BSE these workspaces are MO-active sized; in full RT-BSE
      ! they remain at the full AO size.
      NULLIFY (rtbse_env%rho_workspace)
      ALLOCATE (rtbse_env%rho_workspace(4))
      DO i = 1, SIZE(rtbse_env%rho_workspace)
         CALL cp_cfm_create(rtbse_env%rho_workspace(i), mo_struct)
         CALL cp_cfm_set_all(rtbse_env%rho_workspace(i), CMPLX(0.0, 0.0, KIND=dp))
      END DO

      ! Allocate density matrix (MO-active sized when linearized; AO-sized otherwise)
      NULLIFY (rtbse_env%rho)
      ALLOCATE (rtbse_env%rho(rtbse_env%n_spin))
      DO i = 1, rtbse_env%n_spin
         CALL cp_cfm_create(rtbse_env%rho(i), matrix_struct=mo_struct)
      END DO

      ! Create the single particle hamiltonian
      ! Allocate workspace (MO-active sized in linearized RT-BSE; AO sized otherwise)
      NULLIFY (rtbse_env%ham_workspace)
      ALLOCATE (rtbse_env%ham_workspace(rtbse_env%n_spin))
      DO i = 1, rtbse_env%n_spin
         CALL cp_cfm_create(rtbse_env%ham_workspace(i), mo_struct)
         CALL cp_cfm_set_all(rtbse_env%ham_workspace(i), CMPLX(0.0, 0.0, KIND=dp))
      END DO

      ! Create the matrices and workspaces for ETRS propagation
      NULLIFY (rtbse_env%rho_new)
      NULLIFY (rtbse_env%rho_new_last)
      ALLOCATE (rtbse_env%rho_new(rtbse_env%n_spin))
      ALLOCATE (rtbse_env%rho_new_last(rtbse_env%n_spin))
      DO i = 1, rtbse_env%n_spin
         CALL cp_cfm_create(rtbse_env%rho_new(i), mo_struct)
         CALL cp_cfm_set_all(rtbse_env%rho_new(i), CMPLX(0.0, 0.0, KIND=dp))
         CALL cp_cfm_create(rtbse_env%rho_new_last(i), mo_struct)
         CALL cp_cfm_set_all(rtbse_env%rho_new_last(i), CMPLX(0.0, 0.0, KIND=dp))
      END DO

      ! 7. Allocate the matrices of the full propagator
      ! The inverse and complex overlap, the dipole matrices about the origin, the reference density and
      ! Hamiltonian, the effective Hamiltonian, the ETRS midpoint density, the SEX, Coulomb-hole and Hartree
      ! matrices and the FT traces serve only the full propagator
      IF (.NOT. rtbse_env%linearized) THEN
         CALL cp_fm_create(rtbse_env%S_inv_fm, bs_env%fm_s_Gamma%matrix_struct)
         CALL cp_cfm_create(rtbse_env%S_cfm, bs_env%fm_s_Gamma%matrix_struct)
         ! the linearized propagator drives its kick and field with moments, see build_dipole_source
         NULLIFY (rtbse_env%moments_field)
         ALLOCATE (rtbse_env%moments_field(3, rtbse_env%n_spin))
         DO i_spin = 1, rtbse_env%n_spin
            DO k = 1, 3
               CALL cp_fm_create(rtbse_env%moments_field(k, i_spin), mo_struct)
            END DO
         END DO
         NULLIFY (rtbse_env%ham_reference)
         NULLIFY (rtbse_env%rho_orig)
         ALLOCATE (rtbse_env%ham_reference(rtbse_env%n_spin))
         ALLOCATE (rtbse_env%rho_orig(rtbse_env%n_spin))
         DO i = 1, rtbse_env%n_spin
            CALL cp_cfm_create(rtbse_env%ham_reference(i), mo_struct)
            CALL cp_cfm_create(rtbse_env%rho_orig(i), mo_struct)
         END DO
         NULLIFY (rtbse_env%ham_effective)
         NULLIFY (rtbse_env%rho_M)
         ALLOCATE (rtbse_env%ham_effective(rtbse_env%n_spin))
         ALLOCATE (rtbse_env%rho_M(rtbse_env%n_spin))
         DO i = 1, rtbse_env%n_spin
            CALL cp_cfm_create(rtbse_env%ham_effective(i), mo_struct)
            CALL cp_cfm_set_all(rtbse_env%ham_effective(i), CMPLX(0.0, 0.0, KIND=dp))
            CALL cp_cfm_create(rtbse_env%rho_M(i), mo_struct)
            CALL cp_cfm_set_all(rtbse_env%rho_M(i), CMPLX(0.0, 0.0, KIND=dp))
         END DO
         NULLIFY (rtbse_env%sigma_COH)
         NULLIFY (rtbse_env%sigma_SEX)
         NULLIFY (rtbse_env%hartree_curr)
         ALLOCATE (rtbse_env%sigma_COH(rtbse_env%n_spin))
         ALLOCATE (rtbse_env%sigma_SEX(rtbse_env%n_spin))
         ALLOCATE (rtbse_env%hartree_curr(rtbse_env%n_spin))
         DO i = 1, rtbse_env%n_spin
            CALL cp_fm_create(rtbse_env%sigma_COH(i), mo_struct)
            CALL cp_fm_set_all(rtbse_env%sigma_COH(i), 0.0_dp)
            CALL cp_cfm_create(rtbse_env%sigma_SEX(i), mo_struct)
            CALL cp_cfm_set_all(rtbse_env%sigma_SEX(i), CMPLX(0.0, 0.0, KIND=dp))
            CALL cp_fm_create(rtbse_env%hartree_curr(i), mo_struct)
            CALL cp_fm_set_all(rtbse_env%hartree_curr(i), 0.0_dp)
         END DO
         ! Workspace for FT - includes (in principle) the zeroth step and the extra last step; the
         ! linearized driver allocates it once AUTO_TIMESTEP has fixed the step count
         NULLIFY (rtbse_env%moments_trace)
         ! TODO : Unite the number of steps with TD-DFT
         ALLOCATE (rtbse_env%moments_trace(rtbse_env%n_spin, 3, rtbse_env%sim_nsteps + 1), source=z_zero)
         NULLIFY (rtbse_env%field_trace)
         ALLOCATE (rtbse_env%field_trace(3, rtbse_env%sim_nsteps + 1), source=z_zero)
         NULLIFY (rtbse_env%time_trace)
         ALLOCATE (rtbse_env%time_trace(rtbse_env%sim_nsteps + 1), source=0.0_dp)
      END IF

      ! 8. Allocate the linearized MO and kernel workspaces and the AO workspaces
      IF (rtbse_env%linearized) CALL create_mo_workspaces(rtbse_env)
      IF (rtbse_env%linearized .AND. rtbse_env%kernel_hartree) THEN
         CALL create_kernel_workspaces(rtbse_env)
      END IF
      CALL create_ao_workspaces(rtbse_env)

      CALL timestop(handle)
   END SUBROUTINE create_rtbse_env

! **************************************************************************************************
!> \brief Allocates the AO-sized workspaces of every RT-BSE run: the real and complex AO scratch,
!>        the overlap and, unless the kernels are RI-RS, the AO-RI self-energy and Hartree
!>        workspaces; released by release_ao_workspaces
!> \param rtbse_env RT-BSE environment, with qs_env and bs_env attached
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE create_ao_workspaces(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'create_ao_workspaces'

      INTEGER                                            :: handle, i

      CALL timeset(routineN, handle)

      ! Allocate real workspace
      NULLIFY (rtbse_env%real_workspace)
      IF (rtbse_env%linearized) THEN
         ALLOCATE (rtbse_env%real_workspace(2))
      ELSE
         SELECT CASE (rtbse_env%mat_exp_method)
         CASE (do_exact)
            ALLOCATE (rtbse_env%real_workspace(4))
         CASE (do_bch)
            ALLOCATE (rtbse_env%real_workspace(2))
         CASE DEFAULT
            CPABORT("Only exact and BCH matrix propagation implemented in RT-BSE")
         END SELECT
      END IF
      DO i = 1, SIZE(rtbse_env%real_workspace)
         CALL cp_fm_create(rtbse_env%real_workspace(i), rtbse_env%bs_env%fm_s_Gamma%matrix_struct)
         CALL cp_fm_set_all(rtbse_env%real_workspace(i), 0.0_dp)
      END DO
      NULLIFY (rtbse_env%sigma_complex_workspace)
      ALLOCATE (rtbse_env%sigma_complex_workspace(1))
      CALL cp_cfm_create(rtbse_env%sigma_complex_workspace(1), rtbse_env%bs_env%fm_s_Gamma%matrix_struct)
      CALL cp_cfm_set_all(rtbse_env%sigma_complex_workspace(1), CMPLX(0.0_dp, 0.0_dp, KIND=dp))
      ! The overlap matrix
      CALL cp_fm_create(rtbse_env%S_fm, rtbse_env%bs_env%fm_s_Gamma%matrix_struct)

      ! Allocate workspaces for get_sigma
      CALL create_sigma_workspace(rtbse_env)

      ! Depending on the chosen methods, allocate extra workspace
      CALL create_hartree_ri_workspace(rtbse_env)

      CALL timestop(handle)
   END SUBROUTINE create_ao_workspaces

! **************************************************************************************************
!> \brief Allocates the workspaces only the linearized propagation reads: the AO staging and kernel
!>        buffers, the MO-side scratch, the active-MO coefficients, the RK4 coefficients and, with
!>        DIAGNOSE_LIOUVILLIAN_EIG, the diagnostic's probe scratch; released by release_mo_workspaces
!> \param rtbse_env RT-BSE environment of a linearized run, with the active-MO structs and bs_env
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE create_mo_workspaces(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'create_mo_workspaces'

      INTEGER                                            :: handle, i, n_ov_joint
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: n_act_occ, n_act_virt, n_ov, off

      CALL timeset(routineN, handle)

      ! Steps:
      !   1. AO density scratch, active energies, RK4 coefficients and the field source
      !   2. AO kernel buffers: SEX, Hartree and their sum
      !   3. MO and AO-MO workspaces, C_active and the masked-copy scratch
      !   4. Liouvillian diagnostic: the OV-pair struct, the probes and the eigenvalues

      ! 1. AO density scratch, active energies, RK4 coefficients and the field source
      ! Allocate additional space for AO density matrix
      ! in linearized RT-BSE, where the density is MO-active
      NULLIFY (rtbse_env%rho_ao_scratch)
      ALLOCATE (rtbse_env%rho_ao_scratch(rtbse_env%n_spin))
      DO i = 1, rtbse_env%n_spin
         CALL cp_cfm_create(rtbse_env%rho_ao_scratch(i), matrix_struct=rtbse_env%bs_env%fm_s_Gamma%matrix_struct)
      END DO
      ! Single-particle energies (Δε * Δρ(t)) for updates during timesteps in linearized RT-BSE
      NULLIFY (rtbse_env%eps_active)
      ALLOCATE (rtbse_env%eps_active(rtbse_env%mo_active, rtbse_env%n_spin))
      rtbse_env%eps_active(:, :) = 0.0_dp
      ! Indexed by SPIN, not by RK4 stage: the spin loop is inner to each stage (do_rk4_stage), so every
      ! spin's current-stage k must be live at once, but only one stage's k per spin - each is folded
      ! into rho_end and the next stage density before the next stage overwrites it. Hence size n_spin.
      NULLIFY (rtbse_env%rk4_coefficients)
      ALLOCATE (rtbse_env%rk4_coefficients(rtbse_env%n_spin))
      DO i = 1, rtbse_env%n_spin
         CALL cp_cfm_create(rtbse_env%rk4_coefficients(i), rtbse_env%fm_struct_mo_active)
         CALL cp_cfm_set_all(rtbse_env%rk4_coefficients(i), CMPLX(0.0, 0.0, KIND=dp))
      END DO
      IF (rtbse_env%dft_control%apply_efield_field) THEN
         CALL cp_cfm_create(rtbse_env%field_source, rtbse_env%fm_struct_mo_active)
      END IF
      ! 2. AO kernel buffers: SEX, Hartree and their sum
      NULLIFY (rtbse_env%sigma_SEX_ao)
      ALLOCATE (rtbse_env%sigma_SEX_ao(rtbse_env%n_spin))
      DO i = 1, rtbse_env%n_spin
         CALL cp_cfm_create(rtbse_env%sigma_SEX_ao(i), rtbse_env%bs_env%fm_s_Gamma%matrix_struct)
         CALL cp_cfm_set_all(rtbse_env%sigma_SEX_ao(i), CMPLX(0.0, 0.0, KIND=dp))
      END DO
      ! one real AO Hartree buffer, for the shared Hermitian Hartree
      CALL cp_fm_create(rtbse_env%hartree_curr_ao, rtbse_env%bs_env%fm_s_Gamma%matrix_struct)
      CALL cp_fm_set_all(rtbse_env%hartree_curr_ao, 0.0_dp)
      CALL cp_cfm_create(rtbse_env%kernel_ao, rtbse_env%bs_env%fm_s_Gamma%matrix_struct)
      CALL cp_cfm_set_all(rtbse_env%kernel_ao, CMPLX(0.0_dp, 0.0_dp, KIND=dp))
      ! 3. MO and AO-MO workspaces, C_active and the masked-copy scratch
      ! mo_active x mo_active real workspace pair for MO-side intermediates
      NULLIFY (rtbse_env%real_workspace_mo)
      ALLOCATE (rtbse_env%real_workspace_mo(2))
      DO i = 1, SIZE(rtbse_env%real_workspace_mo)
         CALL cp_fm_create(rtbse_env%real_workspace_mo(i), rtbse_env%fm_struct_mo_active)
         CALL cp_fm_set_all(rtbse_env%real_workspace_mo(i), 0.0_dp)
      END DO
      NULLIFY (rtbse_env%ao_mo_workspace)
      ALLOCATE (rtbse_env%ao_mo_workspace(1))
      CALL cp_fm_create(rtbse_env%ao_mo_workspace(1), rtbse_env%fm_struct_ao_mo_active)
      CALL cp_fm_set_all(rtbse_env%ao_mo_workspace(1), 0.0_dp)
      ! Truncated MO coefficient slabs C_active (n_ao x mo_active) for each spin.
      ! Filled by populate_C_active from bs_env%fm_mo_coeff_Gamma via submatrix copy.
      NULLIFY (rtbse_env%C_active)
      ALLOCATE (rtbse_env%C_active(rtbse_env%n_spin))
      DO i = 1, rtbse_env%n_spin
         CALL cp_fm_create(rtbse_env%C_active(i), rtbse_env%fm_struct_ao_mo_active)
         CALL cp_fm_set_all(rtbse_env%C_active(i), 0.0_dp)
      END DO
      ! Masked-copy staging scratch for the builder (all propagation paths).
      ! Also used as conjugate-transpose scratch in the TDA consumer.
      CALL cp_cfm_create(rtbse_env%rho_delta_mo, rtbse_env%fm_struct_mo_active)
      CALL cp_cfm_set_all(rtbse_env%rho_delta_mo, CMPLX(0.0_dp, 0.0_dp, KIND=dp))
      ! 4. Liouvillian diagnostic: the OV-pair struct, the probes and the eigenvalues
      ! Liouvillian-eigenvalue diagnostic state, for any n_spin; its N_OV_joint x N_OV_joint
      ! matrices are created by diagnose_liouvillian_eigenvalues itself.
      IF (rtbse_env%diagnose_liouvillian_eig) THEN
         ! Joint OV dimension: the spin blocks are stacked (n_spin=1: one block).
         ! drho_probe/L_drho stay mo_active-sized per spin; L_pairs is N_OV_joint.
         CALL get_ov_layout(rtbse_env, n_act_occ, n_act_virt, n_ov, off, n_ov_joint)
         DEALLOCATE (n_act_occ, n_act_virt, n_ov, off)
         NULLIFY (rtbse_env%fm_struct_ov_pairs)
         CALL cp_fm_struct_create(rtbse_env%fm_struct_ov_pairs, &
                                  rtbse_env%bs_env%fm_ks_Gamma(1)%matrix_struct%para_env, &
                                  rtbse_env%bs_env%fm_ks_Gamma(1)%matrix_struct%context, &
                                  n_ov_joint, n_ov_joint)
         ALLOCATE (rtbse_env%drho_probe(rtbse_env%n_spin))
         ALLOCATE (rtbse_env%L_drho(rtbse_env%n_spin))
         DO i = 1, rtbse_env%n_spin
            CALL cp_cfm_create(rtbse_env%drho_probe(i), rtbse_env%fm_struct_mo_active)
            CALL cp_cfm_create(rtbse_env%L_drho(i), rtbse_env%fm_struct_mo_active)
            CALL cp_cfm_set_all(rtbse_env%drho_probe(i), CMPLX(0.0_dp, 0.0_dp, KIND=dp))
            CALL cp_cfm_set_all(rtbse_env%L_drho(i), CMPLX(0.0_dp, 0.0_dp, KIND=dp))
         END DO
         NULLIFY (rtbse_env%eigenvalues_liouvillian)
         ALLOCATE (rtbse_env%eigenvalues_liouvillian(n_ov_joint))
         rtbse_env%eigenvalues_liouvillian = 0.0_dp
      END IF

      CALL timestop(handle)
   END SUBROUTINE create_mo_workspaces

! **************************************************************************************************
!> \brief Allocates the shared Hartree buffers of a linearized run with the Hartree kernel on: the
!>        spin-summed AO density and its bare Hartree potential; released, with the RI-RS grid
!>        accumulators of initialize_hartree_potential, by release_kernel_workspaces
!> \param rtbse_env RT-BSE environment of a linearized run with the Hartree kernel on
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE create_kernel_workspaces(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'create_kernel_workspaces'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      ! Shared AO Hartree buffers of every shell and mode, apart from sigma_SEX_ao
      CALL cp_cfm_create(rtbse_env%rho_total_ao_scratch, rtbse_env%bs_env%fm_s_Gamma%matrix_struct)
      CALL cp_cfm_create(rtbse_env%hartree_total_ao, rtbse_env%bs_env%fm_s_Gamma%matrix_struct)
      CALL cp_cfm_set_all(rtbse_env%rho_total_ao_scratch, CMPLX(0.0_dp, 0.0_dp, KIND=dp))
      CALL cp_cfm_set_all(rtbse_env%hartree_total_ao, CMPLX(0.0_dp, 0.0_dp, KIND=dp))

      CALL timestop(handle)
   END SUBROUTINE create_kernel_workspaces

! **************************************************************************************************
!> \brief Simple reimplementation of cp_fm_release_pp1 for complex matrices
!> \param matrices cp_cfm_type(:)
!> \date 02.2024
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE cp_cfm_release_pa1(matrices)
      TYPE(cp_cfm_type), DIMENSION(:), POINTER           :: matrices

      INTEGER                                            :: i

      IF (.NOT. ASSOCIATED(matrices)) RETURN
      DO i = 1, SIZE(matrices)
         CALL cp_cfm_release(matrices(i))
      END DO
      DEALLOCATE (matrices)
      NULLIFY (matrices)
   END SUBROUTINE cp_cfm_release_pa1

! **************************************************************************************************
!> \brief Releases the environment allocated structures
!> \param rtbse_env RT-BSE environment, deallocated and nullified on return
!> \date 02.2024
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE release_rtbse_env(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'release_rtbse_env'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      ! Steps:
      !   1. Release the sibling workspaces and the matrices of the full propagator
      !   2. Release the traces, the shared matrices, the densities and the moments
      !   3. Release rtp_control's print array, the GW's 3c list and the RI-RS kernels
      !   4. Release the matrix structs and rtbse_env itself

      ! 1. Release the sibling workspaces and the matrices of the full propagator
      ! each sibling under the gate create_rtbse_env created it under
      IF (rtbse_env%linearized .AND. rtbse_env%kernel_hartree) THEN
         CALL release_kernel_workspaces(rtbse_env)
      END IF
      IF (rtbse_env%linearized) CALL release_mo_workspaces(rtbse_env)
      CALL release_ao_workspaces(rtbse_env)

      IF (.NOT. rtbse_env%linearized) THEN
         CALL cp_fm_release(rtbse_env%S_inv_fm)
         CALL cp_cfm_release(rtbse_env%S_cfm)
         CALL cp_cfm_release_pa1(rtbse_env%ham_effective)
         CALL cp_cfm_release_pa1(rtbse_env%rho_M)
         CALL cp_fm_release(rtbse_env%sigma_COH)
         CALL cp_fm_release(rtbse_env%moments_field)
      END IF
      ! 2. Release the traces, the shared matrices, the densities and the moments
      ! allocated by create_rtbse_env on the full path, by the linearized driver otherwise
      DEALLOCATE (rtbse_env%moments_trace)
      DEALLOCATE (rtbse_env%field_trace)
      DEALLOCATE (rtbse_env%time_trace)

      CALL cp_cfm_release_pa1(rtbse_env%ham_workspace)
      CALL cp_cfm_release_pa1(rtbse_env%sigma_SEX)
      CALL cp_fm_release(rtbse_env%hartree_curr)
      CALL cp_cfm_release_pa1(rtbse_env%ham_reference)
      IF (ASSOCIATED(rtbse_env%eps_active_restart)) DEALLOCATE (rtbse_env%eps_active_restart)
      CALL cp_cfm_release_pa1(rtbse_env%rho)
      CALL cp_cfm_release_pa1(rtbse_env%rho_workspace)
      CALL cp_cfm_release_pa1(rtbse_env%rho_new)
      CALL cp_cfm_release_pa1(rtbse_env%rho_new_last)
      CALL cp_cfm_release_pa1(rtbse_env%rho_orig)

      CALL cp_fm_release(rtbse_env%moments)

      ! 3. Release rtp_control's print array, the GW's 3c list and the RI-RS kernels
      ! rtp_control owns the array, released here as on the TDDFT path
      IF (ASSOCIATED(rtbse_env%dft_control%rtp_control%print_pol_elements)) THEN
         DEALLOCATE (rtbse_env%dft_control%rtp_control%print_pol_elements)
      END IF

      ! The GW step leaves its 3c neighbour list allocated; release it here
      IF (ASSOCIATED(rtbse_env%bs_env%nl_3c%ij_list)) CALL neighbor_list_3c_destroy(rtbse_env%bs_env%nl_3c)
      ! Release the RI-RS kernel matrices mat_V_aux and mat_W0_grid where they were built
      IF (rtbse_env%V_aux_built) CALL dbcsr_release(rtbse_env%mat_V_aux)
      IF (rtbse_env%W0_grid_built) CALL dbcsr_release(rtbse_env%mat_W0_grid)
      ! 4. Release the matrix structs and rtbse_env itself
      ! Release owned active-MO matrix structures, after every matrix built on them
      IF (rtbse_env%linearized) THEN
         CALL cp_fm_struct_release(rtbse_env%fm_struct_mo_active)
         CALL cp_fm_struct_release(rtbse_env%fm_struct_ao_mo_active)
      END IF
      ! Deallocate the storage for the environment itself
      DEALLOCATE (rtbse_env)
      ! Nullify to make sure it is not used again
      NULLIFY (rtbse_env)

      CALL timestop(handle)
   END SUBROUTINE release_rtbse_env

! **************************************************************************************************
!> \brief Releases what create_ao_workspaces allocated
!> \param rtbse_env RT-BSE environment
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE release_ao_workspaces(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'release_ao_workspaces'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      CALL cp_fm_release(rtbse_env%real_workspace)
      CALL cp_cfm_release_pa1(rtbse_env%sigma_complex_workspace)
      CALL cp_fm_release(rtbse_env%S_fm)
      CALL release_sigma_workspace(rtbse_env)
      CALL release_hartree_ri_workspace(rtbse_env)

      CALL timestop(handle)
   END SUBROUTINE release_ao_workspaces

! **************************************************************************************************
!> \brief Releases what create_mo_workspaces allocated
!> \param rtbse_env RT-BSE environment of a linearized run
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE release_mo_workspaces(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'release_mo_workspaces'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      CALL cp_cfm_release_pa1(rtbse_env%rho_ao_scratch)
      DEALLOCATE (rtbse_env%eps_active)
      CALL cp_cfm_release_pa1(rtbse_env%rk4_coefficients)
      ! created only with an EFIELD, in create_mo_workspaces
      IF (rtbse_env%dft_control%apply_efield_field) CALL cp_cfm_release(rtbse_env%field_source)
      CALL cp_cfm_release_pa1(rtbse_env%sigma_SEX_ao)
      CALL cp_fm_release(rtbse_env%hartree_curr_ao)
      CALL cp_cfm_release(rtbse_env%kernel_ao)
      CALL cp_fm_release(rtbse_env%real_workspace_mo)
      CALL cp_fm_release(rtbse_env%ao_mo_workspace)
      CALL cp_fm_release(rtbse_env%C_active)
      CALL cp_cfm_release(rtbse_env%rho_delta_mo)
      IF (rtbse_env%diagnose_liouvillian_eig) THEN
         CALL cp_cfm_release_pa1(rtbse_env%drho_probe)
         CALL cp_cfm_release_pa1(rtbse_env%L_drho)
         DEALLOCATE (rtbse_env%eigenvalues_liouvillian)
         CALL cp_fm_struct_release(rtbse_env%fm_struct_ov_pairs)
      END IF

      CALL timestop(handle)
   END SUBROUTINE release_mo_workspaces

! **************************************************************************************************
!> \brief Releases what create_kernel_workspaces allocated and the RI-RS grid-density accumulators
!>        initialize_hartree_potential allocates on the RI-RS kernel
!> \param rtbse_env RT-BSE environment of a linearized run with the Hartree kernel on
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE release_kernel_workspaces(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'release_kernel_workspaces'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      CALL cp_cfm_release(rtbse_env%rho_total_ao_scratch)
      CALL cp_cfm_release(rtbse_env%hartree_total_ao)
      ! allocated only on the RI-RS kernel, the imaginary one only for TDA
      IF (ALLOCATED(rtbse_env%hartree_diag_re)) DEALLOCATE (rtbse_env%hartree_diag_re)
      IF (ALLOCATED(rtbse_env%hartree_diag_im)) DEALLOCATE (rtbse_env%hartree_diag_im)

      CALL timestop(handle)
   END SUBROUTINE release_kernel_workspaces

! **************************************************************************************************
!> \brief Resolve the linRTBSE RI-RS kernel switch from the KERNEL_RI input and the GW default.
!> \param qs_env ...
!> \param bs_env ...
!> \param rirs_kernel (optional) .TRUE. if the Hartree + SEX kernels use the RI-RS grid backend
!> \author Maximilian Graml
!> \note KERNEL_RI=DEFAULT follows bs_env%do_gw_ri_rs; RS/AO force; forced .FALSE. for
!>       non-linearized (full) RT-BSE (warn on explicit RS).
! **************************************************************************************************
   SUBROUTINE rtbse_resolve_rirs_flag(qs_env, bs_env, rirs_kernel)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      LOGICAL, INTENT(OUT), OPTIONAL                     :: rirs_kernel

      INTEGER                                            :: kernel_ri
      LOGICAL                                            :: my_rirs_kernel
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(section_vals_type), POINTER                   :: input

      NULLIFY (dft_control, input)
      CALL get_qs_env(qs_env, dft_control=dft_control, input=input)

      CALL section_vals_val_get(input, "DFT%REAL_TIME_PROPAGATION%RTBSE%KERNEL_RI", &
                                i_val=kernel_ri)
      SELECT CASE (kernel_ri)
      CASE (rtp_bse_kernel_ri_rs)
         my_rirs_kernel = .TRUE.
      CASE (rtp_bse_kernel_ri_ao)
         my_rirs_kernel = .FALSE.
      CASE DEFAULT  ! rtp_bse_kernel_ri_default
         my_rirs_kernel = bs_env%do_gw_ri_rs
      END SELECT

      ! RI-RS kernels are implemented for linearized RT-BSE only; full RT-BSE always uses AO-RI.
      IF (dft_control%rtp_control%rtp_method /= rtp_method_bse_linearized) THEN
         IF (kernel_ri == rtp_bse_kernel_ri_rs) THEN
            CPWARN("RI-RS kernels are implemented for linearized RT-BSE only; forcing AO")
         END IF
         my_rirs_kernel = .FALSE.
      END IF

      IF (PRESENT(rirs_kernel)) rirs_kernel = my_rirs_kernel

   END SUBROUTINE rtbse_resolve_rirs_flag

! **************************************************************************************************
!> \brief Abort if the quasiparticle spectrum handed to the propagator is inverted or has diverged.
!>
!> Tests the fundamental gap per spin channel - not E(HOMO+1) - E(HOMO), since GW reorders levels -
!> on the very array the propagator consumes. Under SCF energies (KERNEL%ENERGIES SCF, or
!> RTBSE_HAMILTONIAN KS in the full RT-BSE) the quasiparticle energies never enter the propagator,
!> so a broken GW spectrum is irrelevant there and does not abort.
!> \param rtbse_env RT-BSE environment with n_ao, n_occ, n_spin, ham_reference_type populated.
!> \param bs_env Bandstructure environment providing the eigenvalues.
! **************************************************************************************************
   SUBROUTINE check_qp_gap_sanity(rtbse_env, bs_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=160)                                 :: remedy
      INTEGER                                            :: homo, ispin
      REAL(KIND=dp)                                      :: gap, gap_scf
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eps_s

      IF (rtbse_env%ham_reference_type /= rtp_bse_ham_gw) RETURN

      ! the input that runs without the GW quantities: the KERNEL section linearized, RTBSE_HAMILTONIAN in full
      IF (rtbse_env%linearized) THEN
         remedy = "DFT%REAL_TIME_PROPAGATION%RTBSE%KERNEL TDHF, which runs on the SCF energies with the "// &
                  "bare exchange in place of the quasiparticle energies and the screened W"
      ELSE
         remedy = "DFT%REAL_TIME_PROPAGATION%RTBSE%RTBSE_HAMILTONIAN KS"
      END IF

      DO ispin = 1, rtbse_env%n_spin
         homo = rtbse_env%n_occ(ispin)
         IF (homo < 1 .OR. homo >= rtbse_env%n_ao) CYCLE

         eps_s => reference_eigenvalues(bs_env, rtbse_env%ham_reference_type, ispin)
         gap = MINVAL(eps_s(homo + 1:rtbse_env%n_ao)) - MAXVAL(eps_s(1:homo))
         gap_scf = MINVAL(bs_env%eigenval_scf_Gamma(homo + 1:rtbse_env%n_ao, ispin)) - &
                   MAXVAL(bs_env%eigenval_scf_Gamma(1:homo, ispin))

         ! requiring a healthy SCF gap keeps the inversion test from firing on a genuine metal
         IF (gap < -bs_env%eps_qp_gap .AND. gap_scf > bs_env%eps_qp_gap) THEN
            CALL cp_abort(__LOCATION__, &
                          "RTBSE: the quasiparticle gap of PROPERTIES%BANDSTRUCTURE%GW for spin "// &
                          TRIM(ADJUSTL(cp_to_string(ispin)))//" is negative ("// &
                          TRIM(ADJUSTL(cp_to_string(gap*evolt, '(F12.3)')))// &
                          " eV): propagating an inverted spectrum is meaningless. Check the GW "// &
                          "numerical parameters, or set "//TRIM(remedy))
         ELSE IF (ABS(gap) > bs_env%max_qp_gap) THEN
            CALL cp_abort(__LOCATION__, &
                          "RTBSE: the quasiparticle gap of PROPERTIES%BANDSTRUCTURE%GW for spin "// &
                          TRIM(ADJUSTL(cp_to_string(ispin)))//" is implausibly large ("// &
                          TRIM(ADJUSTL(cp_to_string(gap*evolt, '(F12.3)')))// &
                          " eV): the GW step has likely diverged. Check the GW numerical parameters, "// &
                          "or set "//TRIM(remedy))
         END IF
      END DO

   END SUBROUTINE check_qp_gap_sanity

! **************************************************************************************************
!> \brief Prints how far the SCF energies are from Hartree-Fock where the linearized RT-BSE runs the
!>        bare or no exchange on SCF energies, and warns when the SCF input is not Hartree-Fock.
!>
!> δ = max_s,n |ε^HF@SCF_n,s - ε^SCF_n,s| = max_s,n |Σ^x_nn,s - V^xc_nn,s| over
!> the active MOs n = first_active_mo .. last_active_mo and the spins s with occupied and virtual
!> levels, at the first k-point; ε^HF@SCF_n,s is the Hartree-Fock energy of SCF orbital n,
!> eigenval_HF of PROPERTIES%BANDSTRUCTURE%GW, built from eigenval_scf. The input is Hartree-Fock when
!> DFT%XC%HF is explicit with FRACTION 1 and DFT%XC%XC_FUNCTIONAL contributes nothing: NONE, or no
!> shortcut and every active subsection has SCALE keywords, all at 0 (one without any contributes).
!> ADMM, the HF potential, repeated HF sections, nonlocal vdW, DFT+U and SIC are not checked.
!> \param rtbse_env RT-BSE environment, with its active MO window, kernel and qs_env set
!> \param bs_env Bandstructure environment providing eigenval_HF and eigenval_scf
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE check_hf_consistency(rtbse_env, bs_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=4)                                   :: screening_name
      CHARACTER(LEN=default_string_length)               :: keyword_name
      INTEGER                                            :: i_functional, i_keyword, ispin, n_scale, &
                                                            shortcut
      LOGICAL                                            :: functional_active, &
                                                            functional_contributes, hf_explicit
      REAL(KIND=dp)                                      :: delta, hf_fraction
      REAL(KIND=dp), DIMENSION(:), POINTER               :: scales
      TYPE(section_vals_type), POINTER                   :: functional, functional_section, &
                                                            hf_section, input

      ! Steps:
      !   1. Return unless SCF energies run with the bare or no exchange under a header other than IPA
      !   2. δ over the active MOs of every spin with occupied and virtual levels
      !   3. Whether DFT%XC%XC_FUNCTIONAL contributes to the SCF
      !   4. Warn unless the SCF input is Hartree-Fock

      ! 1. Return unless SCF energies run with the bare or no exchange under a header other than IPA
      IF (rtbse_env%ham_reference_type /= rtp_bse_ham_ks) RETURN
      ! keyed on the header, since DEBUG_DISABLE_HARTREE can switch the Hartree kernel off too
      IF (rtbse_env%dft_control%rtp_control%rtbse_kernel_header == rtp_bse_header_ipa) RETURN
      IF (rtbse_env%screening /= rtp_bse_screening_bare .AND. &
          rtbse_env%screening /= rtp_bse_screening_none) RETURN

      ! 2. δ over the active MOs of every spin with occupied and virtual levels
      delta = 0.0_dp
      DO ispin = 1, rtbse_env%n_spin
         ! a spin without occupied or virtual levels, skipped as in check_qp_gap_sanity
         IF (rtbse_env%n_occ(ispin) < 1 .OR. rtbse_env%n_occ(ispin) >= rtbse_env%n_ao) CYCLE
         ! eigenval_scf at the k-point of eigenval_HF, whose difference is Σ^x - V^xc
         delta = MAX(delta, MAXVAL(ABS( &
                                   bs_env%eigenval_HF(rtbse_env%first_active_mo:rtbse_env%last_active_mo, 1, ispin) - &
                                   bs_env%eigenval_scf(rtbse_env%first_active_mo:rtbse_env%last_active_mo, 1, ispin))))
      END DO
      ! in meV, 1000 meV per eV
      IF (rtbse_env%unit_nr > 0) WRITE (rtbse_env%unit_nr, '(A,T71,F10.3)') &
         ' RTBSE| max |eps^HF@SCF - eps^SCF| over the active MOs [meV]', delta*evolt*1000.0_dp

      ! 3. Whether DFT%XC%XC_FUNCTIONAL contributes to the SCF
      NULLIFY (input)
      CALL get_qs_env(rtbse_env%qs_env, input=input)
      functional_section => section_vals_get_subs_vals(input, "DFT%XC%XC_FUNCTIONAL")
      CALL section_vals_val_get(functional_section, "_SECTION_PARAMETERS_", i_val=shortcut)
      IF (shortcut == xc_none) THEN
         functional_contributes = .FALSE.
      ELSE IF (shortcut /= xc_funct_no_shortcut) THEN
         functional_contributes = .TRUE.
      ELSE
         ! without a shortcut the subsections are the functional; one without a SCALE keyword cannot be off
         functional_contributes = .FALSE.
         i_functional = 0
         DO
            i_functional = i_functional + 1
            functional => section_vals_get_subs_vals2(functional_section, i_section=i_functional)
            IF (.NOT. ASSOCIATED(functional)) EXIT
            ! the XC evaluation skips a functional whose section parameter is F (xc_derivatives.F)
            CALL section_vals_val_get(functional, "_SECTION_PARAMETERS_", l_val=functional_active)
            IF (.NOT. functional_active) CYCLE
            n_scale = 0
            DO i_keyword = 1, functional%section%n_keywords
               keyword_name = functional%section%keywords(i_keyword)%keyword%names(1)
               IF (keyword_name(1:5) /= "SCALE") CYCLE
               n_scale = n_scale + 1
               CALL section_vals_val_get(functional, TRIM(keyword_name), r_vals=scales)
               IF (ANY(scales /= 0.0_dp)) functional_contributes = .TRUE.
            END DO
            IF (n_scale == 0) functional_contributes = .TRUE.
         END DO
      END IF

      ! 4. Warn unless the SCF input is Hartree-Fock
      hf_section => section_vals_get_subs_vals(input, "DFT%XC%HF")
      CALL section_vals_get(hf_section, explicit=hf_explicit)
      IF (hf_explicit) THEN
         CALL section_vals_val_get(hf_section, "FRACTION", r_val=hf_fraction)
      ELSE
         hf_fraction = 0.0_dp
      END IF
      IF (rtbse_env%screening == rtp_bse_screening_bare) THEN
         screening_name = "BARE"
      ELSE
         screening_name = "NONE"
      END IF
      ! a FRACTION within 1e-12 of 1, as casino_utils.F labels a pure Hartree-Fock reference
      IF (functional_contributes .OR. ABS(hf_fraction - 1.0_dp) > 1.0E-12_dp) THEN
         CALL cp_warn(__LOCATION__, &
                      "DFT%REAL_TIME_PROPAGATION%RTBSE%KERNEL runs SCREENING "//TRIM(screening_name)// &
                      " on ENERGIES SCF, but the SCF is not Hartree-Fock (no DFT%XC%HF with FRACTION 1, "// &
                      "or DFT%XC%XC_FUNCTIONAL contributes), so the kernel does not match the "// &
                      "exchange-correlation of that SCF; the RTBSE| line on eps^HF@SCF gives how far its "// &
                      "energies are from Hartree-Fock")
      END IF

   END SUBROUTINE check_hf_consistency

! **************************************************************************************************
!> \brief The reference Hamiltonian's eigenvalues of one spin at k = 1: the GW quasiparticle energies
!>        for GW, the SCF energies for KS or SCF; never shifted by TDA_SHIFT_TO_FIRST_PEAK.
!> \param bs_env bandstructure environment holding both sets of eigenvalues
!> \param ham_reference_type rtp_bse_ham_gw or rtp_bse_ham_ks, from RTBSE%KERNEL%ENERGIES in the
!>        linearized RT-BSE and from RTBSE_HAMILTONIAN in the full one
!> \param ispin spin channel
!> \return pointer to the eigenvalues of that spin, indexed by MO
!> \author Maximilian Graml
! **************************************************************************************************
   FUNCTION reference_eigenvalues(bs_env, ham_reference_type, ispin) RESULT(eps)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: ham_reference_type, ispin
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eps

      IF (ham_reference_type == rtp_bse_ham_gw) THEN
         eps => bs_env%eigenval_GW(:, 1, ispin)
      ELSE
         eps => bs_env%eigenval_scf_Gamma(:, ispin)
      END IF
   END FUNCTION reference_eigenvalues

! **************************************************************************************************
!> \brief Layout of the joint OV space of the Liouvillian diagnostic: per spin σ the active
!>        occupied and virtual MO counts, n_ov(σ) = n_act_occ(σ)*n_act_virt(σ), and the offset
!>        off(σ) = sum_{τ<σ} n_ov(τ) of its block in the stacked joint OV index of size
!>        n_ov_joint = sum_σ n_ov(σ).
!> \param rtbse_env RT-BSE environment
!> \param n_act_occ Active occupied MOs per spin, allocated here to size n_spin
!> \param n_act_virt Active virtual MOs per spin, allocated here to size n_spin
!> \param n_ov OV pairs per spin, allocated here to size n_spin
!> \param off Offset of each spin's block in the joint OV index, allocated here to size n_spin
!> \param n_ov_joint Size of the joint OV space
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE get_ov_layout(rtbse_env, n_act_occ, n_act_virt, n_ov, off, n_ov_joint)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(OUT)    :: n_act_occ, n_act_virt, n_ov, off
      INTEGER, INTENT(OUT)                               :: n_ov_joint

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'get_ov_layout'

      INTEGER                                            :: handle, ispin

      CALL timeset(routineN, handle)
      ALLOCATE (n_act_occ(rtbse_env%n_spin), n_act_virt(rtbse_env%n_spin), &
                n_ov(rtbse_env%n_spin), off(rtbse_env%n_spin))
      n_ov_joint = 0
      DO ispin = 1, rtbse_env%n_spin
         n_act_occ(ispin) = rtbse_env%n_occ(ispin) - rtbse_env%first_active_mo + 1
         n_act_virt(ispin) = rtbse_env%last_active_mo - rtbse_env%n_occ(ispin)
         n_ov(ispin) = n_act_occ(ispin)*n_act_virt(ispin)
         off(ispin) = n_ov_joint
         n_ov_joint = n_ov_joint + n_ov(ispin)
      END DO
      CALL timestop(handle)
   END SUBROUTINE get_ov_layout

! **************************************************************************************************
!> \brief Determine the combined active MO window for linearized RT-BSE truncation.
!>
!> Evaluates BSE-like cutoff indices per spin on the KS Gamma-point eigenvalues, whatever
!> KERNEL%ENERGIES selects, and collapses them into a single combined window
!> covering both spin channels by choosing the most inclusive bounds. Issues a CPWARN if the
!> spin-resolved cutoff candidates differ. When cutoffs are disabled (or the run is not
!> linearized RT-BSE), the window is set to the full MO range.
!> \param rtbse_env RT-BSE environment with cutoff values, n_ao, n_occ, n_spin already populated.
!> \param bs_env Bandstructure environment providing the eigenvalues.
! **************************************************************************************************
   SUBROUTINE determine_active_mo_window(rtbse_env, bs_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'determine_active_mo_window'

      INTEGER                                            :: handle, ispin, n_ao_full
      LOGICAL                                            :: do_truncation, spins_differ
      REAL(KIND=dp)                                      :: cutoff_empty, cutoff_occ
      TYPE(mo_window_type)                               :: combined_window
      TYPE(mo_window_type), ALLOCATABLE, DIMENSION(:)    :: spin_windows

      CALL timeset(routineN, handle)

      n_ao_full = rtbse_env%n_ao
      cutoff_occ = rtbse_env%rtbse_energy_cutoff_occ
      cutoff_empty = rtbse_env%rtbse_energy_cutoff_empty
      do_truncation = rtbse_env%linearized .AND. (cutoff_occ > 0.0_dp .OR. cutoff_empty > 0.0_dp)

      ! Default: full MO window
      rtbse_env%first_active_mo = 1
      rtbse_env%last_active_mo = n_ao_full
      rtbse_env%mo_active = n_ao_full
      rtbse_env%active_mo_truncation = .FALSE.

      IF (.NOT. do_truncation) THEN
         CALL timestop(handle)
         RETURN
      END IF

      ALLOCATE (spin_windows(rtbse_env%n_spin))
      DO ispin = 1, rtbse_env%n_spin
         ! Cut on the DFT axis, as LRBSE does: it is ascending by construction, so the window is a
         ! well-defined contiguous MO range, which is all C_active can extract. The G0W0 axis is
         ! not ordered.
         CALL determine_mo_window(bs_env%eigenval_scf_Gamma(:, ispin), n_ao_full, &
                                  rtbse_env%n_occ(ispin), cutoff_occ, cutoff_empty, &
                                  spin_windows(ispin))
      END DO

      CALL combine_mo_windows(spin_windows, combined_window, spins_differ)
      IF (spins_differ) THEN
         CPWARN("RTBSE: spin-resolved active MO cutoff candidates differ; using combined window.")
      END IF

      rtbse_env%first_active_mo = combined_window%first_mo
      rtbse_env%last_active_mo = combined_window%last_mo
      rtbse_env%mo_active = combined_window%last_mo - combined_window%first_mo + 1
      rtbse_env%active_mo_truncation = (rtbse_env%mo_active < n_ao_full)

      DEALLOCATE (spin_windows)
      CALL timestop(handle)
   END SUBROUTINE determine_active_mo_window

! **************************************************************************************************
!> \brief Allocates the workspaces for Hartree RI method
!> \param rtbse_env RT-BSE environment that receives the AO-RI Hartree scratch
!> \date 05.2024
!> \author Stepan Marek
!> \note RI method calculates the Hartree contraction without the use of DBT, as it cannot emulate vectors
! **************************************************************************************************
   SUBROUTINE create_hartree_ri_workspace(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      ! rho_dbcsr, v_ao_dbcsr and int_3c_array serve only the AO-RI Hartree, so RI-RS skips them
      IF (rtbse_env%rirs_kernel) RETURN

      CALL dbcsr_create(rtbse_env%rho_dbcsr, name="Sparse density", template=rtbse_env%bs_env%mat_ao_ao%matrix)
      CALL dbcsr_create(rtbse_env%v_ao_dbcsr, name="Sparse Hartree", template=rtbse_env%bs_env%mat_ao_ao%matrix)

      CALL create_hartree_ri_3c(rtbse_env%rho_dbcsr, rtbse_env%int_3c_array, rtbse_env%n_ao, rtbse_env%n_RI, &
                                rtbse_env%bs_env%basis_set_AO, rtbse_env%bs_env%basis_set_RI, &
                                rtbse_env%bs_env%i_RI_start_from_atom, rtbse_env%bs_env%ri_metric, &
                                rtbse_env%qs_env, rtbse_env%unit_nr)
   END SUBROUTINE create_hartree_ri_workspace
! **************************************************************************************************
!> \brief Separated method for allocating the 3c integrals for RI Hartree
!> \param rho_dbcsr matrix used for the description of shape of 3c array
!> \param int_3c 3-center integral array to be allocated and filled
!> \param n_ao Number of atomic orbitals
!> \param n_RI Number of auxiliary RI orbitals
!> \param basis_set_AO AO basis set
!> \param basis_set_RI RI auxiliary basis set
!> \param i_RI_start_from_atom Array of indices where functions of a given atom in RI basis start
!> \param ri_metric Operator of the RI metric the 3c integrals are computed with
!> \param qs_env Quickstep environment, for the integral routine
!> \param unit_nr Unit number used for printing information about the size of int_3c
!> \date 01.2025
!> \author Stepan Marek
!> \note RI method calculates the Hartree contraction without the use of DBT, as it cannot emulate vectors
! **************************************************************************************************
   SUBROUTINE create_hartree_ri_3c(rho_dbcsr, int_3c, n_ao, n_RI, basis_set_AO, basis_set_RI, &
                                   i_RI_start_from_atom, ri_metric, qs_env, unit_nr)
      TYPE(dbcsr_type)                                   :: rho_dbcsr
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: int_3c
      INTEGER                                            :: n_ao, n_RI
      TYPE(gto_basis_set_p_type), DIMENSION(:)           :: basis_set_AO, basis_set_RI
      INTEGER, DIMENSION(:)                              :: i_RI_start_from_atom
      TYPE(coulomb_operator_type)                        :: ri_metric
      TYPE(qs_environment_type), POINTER                 :: qs_env
      INTEGER                                            :: unit_nr

      CHARACTER(LEN=*), PARAMETER :: routineN = 'create_hartree_ri_3c'

      INTEGER :: col_local_offset, end_col_index, end_row_index, handle, i_blk_local, j_blk_local, &
                 nblkcols_local, nblkrows_local, ncols_local, nrows_local, row_local_offset, &
                 start_col_index, start_row_index
      INTEGER, DIMENSION(:), POINTER                     :: col_blk_size, local_blk_cols, &
                                                            local_blk_rows, row_blk_size
      REAL(KIND=dp)                                      :: size_mb

      CALL timeset(routineN, handle)
      ! TODO : Implement option/decision to not precompute all the 3c integrals
      size_mb = REAL(n_ao, KIND=dp)*REAL(n_ao, KIND=dp)*REAL(n_RI, KIND=dp)* &
                REAL(STORAGE_SIZE(size_mb), KIND=dp)/8.0_dp/1024.0_dp/1024.0_dp
      IF (unit_nr > 0) WRITE (unit_nr, '(A44,E32.2E3,A4)') &
         " RTBSE| Approximate size of the 3c integrals", size_mb, " MiB"

      ! Get the number of block rows and columns
      CALL dbcsr_get_info(rho_dbcsr, nblkrows_local=nblkrows_local, nblkcols_local=nblkcols_local)
      ! Get the global indices of local rows and columns
      CALL dbcsr_get_info(rho_dbcsr, local_rows=local_blk_rows, local_cols=local_blk_cols)
      ! Get the sizes of all blocks
      CALL dbcsr_get_info(rho_dbcsr, row_blk_size=row_blk_size, col_blk_size=col_blk_size)

      ! Get the total required local rows and cols
      nrows_local = 0
      DO i_blk_local = 1, nblkrows_local
         nrows_local = nrows_local + row_blk_size(local_blk_rows(i_blk_local))
      END DO
      ncols_local = 0
      DO j_blk_local = 1, nblkcols_local
         ncols_local = ncols_local + col_blk_size(local_blk_cols(j_blk_local))
      END DO

      ! Allocate the appropriate storage
      ALLOCATE (int_3c(nrows_local, ncols_local, n_RI))

      ! Fill the storage with appropriate values, block by block
      row_local_offset = 1
      DO i_blk_local = 1, nblkrows_local
         col_local_offset = 1
         DO j_blk_local = 1, nblkcols_local
            start_row_index = row_local_offset
            end_row_index = start_row_index + row_blk_size(local_blk_rows(i_blk_local)) - 1
            start_col_index = col_local_offset
            end_col_index = start_col_index + col_blk_size(local_blk_cols(j_blk_local)) - 1
            CALL build_3c_integral_block(int_3c(start_row_index:end_row_index, &
                                                start_col_index:end_col_index, &
                                                1:n_RI), &
                                         qs_env, potential_parameter=ri_metric, &
                                         basis_j=basis_set_AO, basis_k=basis_set_AO, &
                                         basis_i=basis_set_RI, &
                                         atom_j=local_blk_rows(i_blk_local), &
                                         atom_k=local_blk_cols(j_blk_local), &
                                         i_bf_start_from_atom=i_RI_start_from_atom)
            col_local_offset = col_local_offset + col_blk_size(local_blk_cols(j_blk_local))
         END DO
         row_local_offset = row_local_offset + row_blk_size(local_blk_rows(i_blk_local))
      END DO

      CALL timestop(handle)
   END SUBROUTINE create_hartree_ri_3c
! **************************************************************************************************
!> \brief Releases the workspace for the Hartree RI method
!> \param rtbse_env RT-BSE Environment, containing specific RI Hartree storage
!> \date 09.2024
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE release_hartree_ri_workspace(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      ! Mirror the gate in create_hartree_ri_workspace and the v_dbcsr gate in
      ! initialize_hartree_potential. With one KERNEL_RI switch the AO-RI Hartree
      ! scratch (3c integrals + dbcsr work + v_dbcsr) is created iff `.NOT. rirs_kernel`.
      IF (.NOT. rtbse_env%rirs_kernel) THEN
         DEALLOCATE (rtbse_env%int_3c_array)
         CALL dbcsr_release(rtbse_env%rho_dbcsr)
         CALL dbcsr_release(rtbse_env%v_ao_dbcsr)
         CALL dbcsr_release(rtbse_env%v_dbcsr)
      END IF
   END SUBROUTINE release_hartree_ri_workspace
! **************************************************************************************************
!> \brief Allocates the workspaces for self-energy determination routine
!> \param rtbse_env Structure for holding information and workspace structures
!> \date 02.2024
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE create_sigma_workspace(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      ! Skip the AO-RI sigma scratch (W matrix + 3c integrals + work tensors)
      ! when the RT-BSE SEX path is fully RI-RS — these workspaces are read
      ! only by get_sigma in the `.NOT. rirs_kernel` branches.
      IF (rtbse_env%rirs_kernel) RETURN

      CALL create_sigma_workspace_qs_only(rtbse_env%qs_env, rtbse_env%screened_dbt, rtbse_env%w_dbcsr, &
                                          rtbse_env%t_3c_w, rtbse_env%t_3c_work_RI_AO__AO, &
                                          rtbse_env%t_3c_work2_RI_AO__AO, rtbse_env%greens_dbt)
   END SUBROUTINE create_sigma_workspace
! **************************************************************************************************
!> \brief Allocates the workspaces for self-energy determination routine
!> \param qs_env Quickstep environment - entry point of calculation
!> \param screened_dbt Tensor of the screened interaction W in the RI basis, created here
!> \param screened_dbcsr Matrix of W in the RI basis, created here as the template of screened_dbt
!> \param int_3c_dbt 3c integral tensor (RI | AO AO), created and computed here
!> \param work_dbt_3c_1 First 3c work tensor of the self-energy contraction, created here
!> \param work_dbt_3c_2 Second 3c work tensor of the self-energy contraction, created here
!> \param work_dbt_2c AO x AO work tensor for the density (Green's function), created here
!> \date 02.2024
!> \author Stepan Marek
!> \note Does so without referencing the rtbse_env
!> \note References bs_env
! **************************************************************************************************
   SUBROUTINE create_sigma_workspace_qs_only(qs_env, screened_dbt, screened_dbcsr, int_3c_dbt, &
                                             work_dbt_3c_1, work_dbt_3c_2, work_dbt_2c)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbt_type)                                     :: screened_dbt
      TYPE(dbcsr_type)                                   :: screened_dbcsr
      TYPE(dbt_type)                                     :: int_3c_dbt, work_dbt_3c_1, &
                                                            work_dbt_3c_2, work_dbt_2c

      CHARACTER(LEN=*), PARAMETER :: routineN = 'create_sigma_workspace_qs_only'

      INTEGER                                            :: handle
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CALL timeset(routineN, handle)
      CALL get_qs_env(qs_env, bs_env=bs_env)

      ! t_3c_w
      CALL dbt_create(bs_env%t_RI__AO_AO, int_3c_dbt)
      ! TODO : Provide option/decision whether to store the 3c integrals precomputed
      CALL compute_3c_integrals(qs_env, bs_env, int_3c_dbt)
      ! t_3c_work_RI_AO__AO
      CALL dbt_create(bs_env%t_RI_AO__AO, work_dbt_3c_1)
      ! t_3c_work2_RI_AO__AO
      CALL dbt_create(bs_env%t_RI_AO__AO, work_dbt_3c_2)
      ! t_W
      ! Populate screened_dbt from gw run
      CALL dbcsr_create(screened_dbcsr, name="W", template=bs_env%mat_RI_RI%matrix)
      CALL dbt_create(screened_dbcsr, screened_dbt)
      ! greens_dbt
      CALL dbt_create(bs_env%mat_ao_ao%matrix, work_dbt_2c)

      CALL timestop(handle)
   END SUBROUTINE create_sigma_workspace_qs_only
! **************************************************************************************************
!> \brief Releases the workspaces for self-energy determination
!> \param rtbse_env RT-BSE environment holding the AO-RI self-energy workspaces
!> \date 02.2024
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE release_sigma_workspace(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      ! Mirror the gate in create_sigma_workspace.
      IF (rtbse_env%rirs_kernel) RETURN

      CALL dbt_destroy(rtbse_env%t_3c_w)
      CALL dbt_destroy(rtbse_env%t_3c_work_RI_AO__AO)
      CALL dbt_destroy(rtbse_env%t_3c_work2_RI_AO__AO)
      CALL dbt_destroy(rtbse_env%screened_dbt)
      CALL dbt_destroy(rtbse_env%greens_dbt)
      CALL dbcsr_release(rtbse_env%w_dbcsr)
   END SUBROUTINE release_sigma_workspace
! **************************************************************************************************
!> \brief Multiplies real matrix by a complex matrix from the right
!> \param trans_r op of matrix_r, as in parallel_gemm
!> \param trans_c op of matrix_c: N, T or C
!> \param na rows of the result
!> \param nb columns of the result
!> \param nc inner dimension of the product
!> \param alpha factor of the product
!> \param matrix_r real left factor
!> \param matrix_c complex right factor
!> \param beta parallel_gemm's beta, applied to the real and imaginary result scratch created here
!> \param res complex result, overwritten
!> \date 09.2024
!> \author Stepan Marek
!> \note Splits the complex matrix into real and imaginary parts and runs one real gemm on each
! **************************************************************************************************
   SUBROUTINE multiply_fm_cfm(trans_r, trans_c, na, nb, nc, &
                              alpha, matrix_r, matrix_c, beta, res)
      ! Transposition
      CHARACTER(LEN=1)                                   :: trans_r, trans_c
      INTEGER                                            :: na, nb, nc
      REAL(KIND=dp)                                      :: alpha
      TYPE(cp_fm_type)                                   :: matrix_r
      TYPE(cp_cfm_type)                                  :: matrix_c
      REAL(KIND=dp)                                      :: beta
      TYPE(cp_cfm_type)                                  :: res

      CHARACTER(LEN=1)                                   :: trans_cr
      REAL(KIND=dp)                                      :: i_unit
      TYPE(cp_fm_type)                                   :: res_im, res_re, work_im, work_re

! accept real numbers
! TODO : Just use complex numbers and import z_one, z_zero etc.

      CALL cp_fm_create(work_re, matrix_c%matrix_struct)
      CALL cp_fm_create(work_im, matrix_c%matrix_struct)
      CALL cp_fm_create(res_re, res%matrix_struct)
      CALL cp_fm_create(res_im, res%matrix_struct)
      CALL cp_cfm_to_fm(matrix_c, work_re, work_im)
      SELECT CASE (trans_c)
      CASE ("C")
         i_unit = -1.0_dp
         trans_cr = "T"
      CASE ("T")
         i_unit = 1.0_dp
         trans_cr = "T"
      CASE default
         i_unit = 1.0_dp
         trans_cr = "N"
      END SELECT
      ! Actual multiplication
      CALL parallel_gemm(trans_r, trans_cr, na, nb, nc, &
                         alpha, matrix_r, work_re, beta, res_re)
      CALL parallel_gemm(trans_r, trans_cr, na, nb, nc, &
                         i_unit*alpha, matrix_r, work_im, beta, res_im)
      CALL cp_fm_to_cfm(res_re, res_im, res)
      CALL cp_fm_release(work_re)
      CALL cp_fm_release(work_im)
      CALL cp_fm_release(res_re)
      CALL cp_fm_release(res_im)

   END SUBROUTINE multiply_fm_cfm
! **************************************************************************************************
!> \brief Multiplies complex matrix by a real matrix from the right
!> \param trans_c op of matrix_c: N, T or C
!> \param trans_r op of matrix_r, as in parallel_gemm
!> \param na rows of the result
!> \param nb columns of the result
!> \param nc inner dimension of the product
!> \param alpha factor of the product
!> \param matrix_c complex left factor
!> \param matrix_r real right factor
!> \param beta parallel_gemm's beta, applied to the real and imaginary result scratch created here
!> \param res complex result, overwritten
!> \date 09.2024
!> \author Stepan Marek
!> \note Splits the complex matrix into real and imaginary parts and runs one real gemm on each
! **************************************************************************************************
   SUBROUTINE multiply_cfm_fm(trans_c, trans_r, na, nb, nc, &
                              alpha, matrix_c, matrix_r, beta, res)
      ! Transposition
      CHARACTER(LEN=1)                                   :: trans_c, trans_r
      INTEGER                                            :: na, nb, nc
      REAL(KIND=dp)                                      :: alpha
      TYPE(cp_cfm_type)                                  :: matrix_c
      TYPE(cp_fm_type)                                   :: matrix_r
      REAL(KIND=dp)                                      :: beta
      TYPE(cp_cfm_type)                                  :: res

      CHARACTER(LEN=1)                                   :: trans_cr
      REAL(KIND=dp)                                      :: i_unit
      TYPE(cp_fm_type)                                   :: res_im, res_re, work_im, work_re

! accept real numbers
! TODO : complex number support via interface?

      CALL cp_fm_create(work_re, matrix_c%matrix_struct)
      CALL cp_fm_create(work_im, matrix_c%matrix_struct)
      CALL cp_fm_create(res_re, res%matrix_struct)
      CALL cp_fm_create(res_im, res%matrix_struct)
      CALL cp_cfm_to_fm(matrix_c, work_re, work_im)
      SELECT CASE (trans_c)
      CASE ("C")
         i_unit = -1.0_dp
         trans_cr = "T"
      CASE ("T")
         i_unit = 1.0_dp
         trans_cr = "T"
      CASE default
         i_unit = 1.0_dp
         trans_cr = "N"
      END SELECT
      ! Actual multiplication
      CALL parallel_gemm(trans_cr, trans_r, na, nb, nc, &
                         alpha, work_re, matrix_r, beta, res_re)
      CALL parallel_gemm(trans_cr, trans_r, na, nb, nc, &
                         i_unit*alpha, work_im, matrix_r, beta, res_im)
      CALL cp_fm_to_cfm(res_re, res_im, res)
      CALL cp_fm_release(work_re)
      CALL cp_fm_release(work_im)
      CALL cp_fm_release(res_re)
      CALL cp_fm_release(res_im)

   END SUBROUTINE multiply_cfm_fm
END MODULE rt_bse_types
