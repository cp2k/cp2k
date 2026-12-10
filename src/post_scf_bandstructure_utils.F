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
MODULE post_scf_bandstructure_utils
   USE atomic_kind_types,               ONLY: atomic_kind_type,&
                                              get_atomic_kind,&
                                              get_atomic_kind_set
   USE bse_input,                       ONLY: read_bse_section
   USE bse_main,                        ONLY: bse_fulldiag_memory_check
   USE bse_types,                       ONLY: bse_env_type
   USE bse_util,                        ONLY: bse_window_from_dft
   USE cell_types,                      ONLY: cell_type,&
                                              get_cell
   USE cp_blacs_env,                    ONLY: cp_blacs_env_create,&
                                              cp_blacs_env_release,&
                                              cp_blacs_env_type
   USE cp_cfm_basic_linalg,             ONLY: cp_cfm_scale
   USE cp_cfm_cholesky,                 ONLY: cp_cfm_cholesky_decompose
   USE cp_cfm_diag,                     ONLY: cp_cfm_diag_workspace_type,&
                                              cp_cfm_geeig,&
                                              cp_cfm_geeig_canon_local,&
                                              cp_cfm_heevd
   USE cp_cfm_types,                    ONLY: &
        cp_cfm_copy_general, cp_cfm_create, cp_cfm_get_info, cp_cfm_release, cp_cfm_set_all, &
        cp_cfm_to_cfm, cp_cfm_to_fm, cp_cfm_type, cp_fm_to_cfm
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_create,&
                                              dbcsr_deallocate_matrix,&
                                              dbcsr_p_type,&
                                              dbcsr_set,&
                                              dbcsr_type,&
                                              dbcsr_type_antisymmetric,&
                                              dbcsr_type_no_symmetry,&
                                              dbcsr_type_symmetric
   USE cp_dbcsr_cp2k_link,              ONLY: cp_dbcsr_alloc_block_from_nbl
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm,&
                                              copy_fm_to_dbcsr,&
                                              dbcsr_allocate_matrix_set,&
                                              dbcsr_deallocate_matrix_set,&
                                              dbcsr_fm_copy_plan_type
   USE cp_files,                        ONLY: close_file,&
                                              open_file
   USE cp_fm_diag,                      ONLY: cp_fm_geeig_canon,&
                                              set_removed_eigval_to
   USE cp_fm_pool_types,                ONLY: cp_fm_pool_type,&
                                              fm_pool_get_el_struct
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_diag,&
                                              cp_fm_get_info,&
                                              cp_fm_release,&
                                              cp_fm_set_all,&
                                              cp_fm_to_fm,&
                                              cp_fm_to_fm_submat,&
                                              cp_fm_type
   USE cp_log_handling,                 ONLY: cp_logger_get_default_io_unit,&
                                              cp_to_string
   USE cp_parser_methods,               ONLY: read_float_object
   USE dft_plus_u,                      ONLY: plus_u_kp_apply,&
                                              plus_u_kp_prepare
   USE input_constants,                 ONLY: &
        G0W0, bse_fulldiag, cohsex_off, evGW0, int_ldos_z, ri_rs_Gamma, ri_rs_Gamma_static_cohsex, &
        ri_rs_kp, ri_rs_non_periodic, ri_rs_non_periodic_static_cohsex, smear_fermi_dirac, &
        smear_gaussian, smear_mp, smear_mv, tensor_Gamma, tensor_Gamma_static_cohsex, tensor_kp
   USE input_section_types,             ONLY: section_vals_get,&
                                              section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: default_string_length,&
                                              dp,&
                                              max_line_length
   USE kpoint_k_r_trafo_simple,         ONLY: fm_gamma_to_kp
   USE kpoint_methods,                  ONLY: kpoint_env_initialize,&
                                              kpoint_init_cell_index,&
                                              kpoint_initialize_mos,&
                                              rskp_transform
   USE kpoint_types,                    ONLY: get_kpoint_info,&
                                              kpoint_create,&
                                              kpoint_env_type,&
                                              kpoint_release,&
                                              kpoint_type
   USE machine,                         ONLY: m_walltime
   USE mathconstants,                   ONLY: gaussi,&
                                              twopi,&
                                              z_one,&
                                              z_zero
   USE mathlib,                         ONLY: diag_complex
   USE message_passing,                 ONLY: mp_para_env_release,&
                                              mp_para_env_type
   USE mo_window,                       ONLY: mo_window_type
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE particle_types,                  ONLY: particle_type
   USE physcon,                         ONLY: angstrom,&
                                              evolt
   USE post_scf_bandstructure_types,    ONLY: band_edges_type,&
                                              eps_qp_gap,&
                                              finite_temperature,&
                                              max_qp_gap,&
                                              post_scf_bandstructure_type,&
                                              zero_temperature
   USE pw_env_types,                    ONLY: pw_env_get,&
                                              pw_env_type
   USE pw_pool_types,                   ONLY: pw_pool_type
   USE pw_types,                        ONLY: pw_c1d_gs_type,&
                                              pw_r3d_rs_type
   USE qs_band_structure,               ONLY: calculate_kpoints_for_bs
   USE qs_collocate_density,            ONLY: calculate_rho_elec
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_kpoint_operators,             ONLY: kpoint_operator_context_create,&
                                              kpoint_operator_context_release,&
                                              kpoint_operator_context_type,&
                                              kpoint_operator_get,&
                                              kpoint_operator_prepare,&
                                              kpoint_slot_ks,&
                                              kpoint_slot_s
   USE qs_ks_types,                     ONLY: qs_ks_env_type
   USE qs_matrix_pools,                 ONLY: mpools_get
   USE qs_mo_types,                     ONLY: get_mo_set,&
                                              mo_set_type
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
   USE rpa_gw_im_time_util,             ONLY: compute_weight_re_im,&
                                              get_atom_index_from_basis_function_index
   USE scf_control_types,               ONLY: scf_control_type
   USE smearing_utils,                  ONLY: Smearkp,&
                                              Smearkp2
   USE soc_pseudopotential_methods,     ONLY: V_SOC_xyz_from_pseudopotential,&
                                              remove_soc_from_high_empty_levels
   USE soc_pseudopotential_utils,       ONLY: add_cfm_submat,&
                                              add_dbcsr_submat,&
                                              cfm_add_on_diag,&
                                              create_cfm_double,&
                                              get_cfm_submat
   USE string_utilities,                ONLY: uppercase
#include "base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   PUBLIC :: create_and_init_bs_env, &
             eval_bandstructure_properties, cfm_ikp_from_fm_Gamma, &
             MIC_contribution_from_ikp, compute_xkp, kpoint_init_cell_index_simple, &
             rsmat_to_kp, create_operator_kpoints, soc, get_VBM_CBM_bandgaps, &
             get_all_VBM_CBM_bandgaps, diagonalize_ks_matrix, gw_flavour_label, write_band_edges, &
             orbital_occupation, occupied_and_empty_band_range, states_below_chemical_potential, &
             green_function_half_exponent

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'post_scf_bandstructure_utils'

CONTAINS

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param bs_env ...
!> \param post_scf_bandstructure_section ...
!> \param rpa_sec WF_CORRELATION%RI_RS_RPA section; when present, the setup is for RI-RS RPA
! **************************************************************************************************
   SUBROUTINE create_and_init_bs_env(qs_env, bs_env, post_scf_bandstructure_section, rpa_sec)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(section_vals_type), POINTER                   :: post_scf_bandstructure_section
      TYPE(section_vals_type), OPTIONAL, POINTER         :: rpa_sec

      CHARACTER(LEN=*), PARAMETER :: routineN = 'create_and_init_bs_env'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      ALLOCATE (bs_env)

      CALL print_header(bs_env)

      CALL read_bandstructure_input_parameters(bs_env, post_scf_bandstructure_section, qs_env, &
                                               PRESENT(rpa_sec))

      CALL get_parameters_from_qs_env(qs_env, bs_env)

      CALL set_heuristic_parameters(bs_env, PRESENT(rpa_sec))

      SELECT CASE (bs_env%gw_implementation)
      CASE (tensor_Gamma, tensor_Gamma_static_cohsex, ri_rs_Gamma, &
            ri_rs_Gamma_static_cohsex, ri_rs_non_periodic, ri_rs_non_periodic_static_cohsex)

         CALL setup_kpoints_DOS_Gamma(qs_env, bs_env, bs_env%kpoints_DOS)

         CALL allocate_and_fill_fm_ks_fm_s(qs_env, bs_env)

         CALL diagonalize_ks_matrix(bs_env)

         CALL check_positive_definite_overlap_mat(bs_env, qs_env)

      CASE (tensor_kp, ri_rs_kp)

         CALL setup_kpoints_scf_desymm(qs_env, bs_env, bs_env%kpoints_scf_desymm, .TRUE.)

         CALL setup_kpoints_DOS_kp(bs_env, bs_env%kpoints_DOS)

         CALL allocate_and_fill_fm_ks_fm_s(qs_env, bs_env)

         CALL compute_cfm_mo_coeff_kp_and_eigenval_scf_kp(qs_env, bs_env)

      END SELECT

      CALL read_bse_input(qs_env, bs_env)

      CALL timestop(handle)

   END SUBROUTINE create_and_init_bs_env

! **************************************************************************************************
!> \brief What PROPERTIES%BSE needs the GW to keep and, with FULLDIAG, the early memory check of the
!>        full diagonalization; check_cp2k_input refused the input combinations the BSE cannot run
!> \param qs_env source of the input
!> \param bs_env SCF eigenvalues and occupations of the memory check; keep_W_freq_zero and keep_3c_nl are set
! **************************************************************************************************
   SUBROUTINE read_bse_input(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'read_bse_input'

      INTEGER                                            :: handle, n_spin
      INTEGER, DIMENSION(2)                              :: n_mo
      LOGICAL                                            :: do_bse_props
      TYPE(bse_env_type)                                 :: bse_env
      TYPE(mo_window_type)                               :: window
      TYPE(section_vals_type), POINTER                   :: bse_sec, input

      CALL timeset(routineN, handle)

      NULLIFY (bse_sec, input)
      CALL get_qs_env(qs_env, input=input)
      bse_sec => section_vals_get_subs_vals(input, "PROPERTIES%BSE")
      CALL section_vals_get(bse_sec, explicit=do_bse_props)

      IF (do_bse_props) THEN
         ! the full diagonalization's footprint is known here, before any GW work
         CALL read_bse_section(bse_sec, bse_env)
         IF (bse_env%bse_diag_method == bse_fulldiag) THEN
            n_spin = bs_env%n_spin
            ! the canonical orthogonalisation parks the linearly dependent directions above n_mo_retained
            n_mo(:) = MIN(bs_env%n_mo_retained, bs_env%n_ao)
            ! the BSE warns about a combined window when it starts; the estimate stays silent
            CALL bse_window_from_dft(bs_env%eigenval_scf_Gamma(1:n_mo(1), 1:n_spin), n_mo(1:n_spin), &
                                     bs_env%n_occ(1:n_spin), bse_env%bse_cutoff_occ, &
                                     bse_env%bse_cutoff_empty, window, warn=.FALSE.)
            CALL bse_fulldiag_memory_check(bse_env, window, bs_env%n_occ(1:n_spin), bs_env%para_env, &
                                           bs_env%unit_nr)
         END IF
      END IF
      bs_env%keep_W_freq_zero = do_bse_props
      bs_env%keep_3c_nl = do_bse_props

      CALL timestop(handle)

   END SUBROUTINE read_bse_input

! **************************************************************************************************
!> \brief ...
!> \param bs_env ...
!> \param bs_sec ...
!> \param qs_env ...
!> \param do_ri_rs_rpa RI-RS RPA from WF_CORRELATION instead of GW from BANDSTRUCTURE%GW
! **************************************************************************************************
   SUBROUTINE read_bandstructure_input_parameters(bs_env, bs_sec, qs_env, do_ri_rs_rpa)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(section_vals_type), POINTER                   :: bs_sec
      TYPE(qs_environment_type), POINTER                 :: qs_env
      LOGICAL, INTENT(IN)                                :: do_ri_rs_rpa

      CHARACTER(LEN=*), PARAMETER :: routineN = 'read_bandstructure_input_parameters'

      CHARACTER(LEN=default_string_length)               :: ustr
      CHARACTER(LEN=default_string_length), &
         DIMENSION(:), POINTER                           :: string_ptr
      CHARACTER(LEN=max_line_length)                     :: error_msg
      INTEGER                                            :: handle, i, ikp, natom
      INTEGER, DIMENSION(:), POINTER                     :: st_atoms_ptr
      LOGICAL                                            :: do_evgw0, st_atoms_explicit
      REAL(KIND=dp), DIMENSION(3)                        :: kpptr
      REAL(KIND=dp), DIMENSION(3, 3)                     :: cart_hmat
      TYPE(cell_type), POINTER                           :: cell
      TYPE(section_vals_type), POINTER                   :: dos_pdos_sec, floquet_sec, gw_sec, &
                                                            kp_bs_sec, ldos_sec, soc_sec

      CALL timeset(routineN, handle)
      NULLIFY (cell)
      CALL get_qs_env(qs_env=qs_env, cell=cell)
      cart_hmat(:, :) = cell%hmat(:, :)
      IF (cell%input_cell_canonicalized) cart_hmat(:, :) = cell%input_hmat(:, :)

      NULLIFY (gw_sec)
      gw_sec => section_vals_get_subs_vals(bs_sec, "GW")
      CALL section_vals_get(gw_sec, explicit=bs_env%do_gw)
      CALL section_vals_val_get(gw_sec, "COHSEX%_SECTION_PARAMETERS_", i_val=bs_env%cohsex_flavor)
      CALL section_vals_val_get(gw_sec, "RI_RS%_SECTION_PARAMETERS_", l_val=bs_env%do_gw_ri_rs)
      CALL section_vals_val_get(gw_sec, "EVGW0%_SECTION_PARAMETERS_", l_val=do_evgw0)
      IF (do_evgw0) bs_env%gw_flavour = evGW0
      IF (do_ri_rs_rpa) bs_env%do_gw_ri_rs = .TRUE.

      NULLIFY (soc_sec)
      soc_sec => section_vals_get_subs_vals(bs_sec, "SOC")
      CALL section_vals_get(soc_sec, explicit=bs_env%do_soc)

      CALL section_vals_val_get(soc_sec, "SOC_WINDOW_OCC", r_val=bs_env%soc_window_occ)
      CALL section_vals_val_get(soc_sec, "SOC_WINDOW_VIRT", r_val=bs_env%soc_window_virt)
      CALL section_vals_val_get(soc_sec, "SOC_WINDOW_SMEARING", r_val=bs_env%soc_window_smearing)

      CALL section_vals_val_get(soc_sec, "SOC_DIAG_OCC", r_val=bs_env%soc_diag_occ)
      CALL section_vals_val_get(soc_sec, "SOC_DIAG_VIRT", r_val=bs_env%soc_diag_virt)

      CALL section_vals_val_get(soc_sec, "PRINT_SPIN_TEXTURE", l_val=bs_env%do_spin_texture)
      bs_env%do_spin_texture = bs_env%do_spin_texture .AND. bs_env%do_soc
      CALL section_vals_val_get(soc_sec, "SPIN_TEXTURE_ATOMS", explicit=st_atoms_explicit)
      IF (st_atoms_explicit) THEN
         CALL section_vals_val_get(soc_sec, "SPIN_TEXTURE_ATOMS", i_vals=st_atoms_ptr)
         CALL get_qs_env(qs_env, natom=natom)
         IF (ANY(st_atoms_ptr(:) < 1) .OR. ANY(st_atoms_ptr(:) > natom)) THEN
            CPABORT("SPIN_TEXTURE_ATOMS: atom index out of range")
         END IF
         ALLOCATE (bs_env%spin_texture_atoms(SIZE(st_atoms_ptr)))
         bs_env%spin_texture_atoms(:) = st_atoms_ptr(:)
      END IF

      NULLIFY (dos_pdos_sec)
      dos_pdos_sec => section_vals_get_subs_vals(bs_sec, "DOS")
      CALL section_vals_get(dos_pdos_sec, explicit=bs_env%do_dos_pdos)

      CALL section_vals_val_get(bs_sec, "DOS%KPOINTS", i_vals=bs_env%nkp_grid_DOS_input)
      CALL section_vals_val_get(bs_sec, "DOS%ENERGY_WINDOW", r_val=bs_env%energy_window_DOS)
      CALL section_vals_val_get(bs_sec, "DOS%ENERGY_STEP", r_val=bs_env%energy_step_DOS)
      CALL section_vals_val_get(bs_sec, "DOS%BROADENING", r_val=bs_env%broadening_DOS)

      NULLIFY (ldos_sec)
      ldos_sec => section_vals_get_subs_vals(bs_sec, "DOS%LDOS")
      CALL section_vals_get(ldos_sec, explicit=bs_env%do_ldos)

      CALL section_vals_val_get(ldos_sec, "INTEGRATION", i_val=bs_env%int_ldos_xyz)
      CALL section_vals_val_get(ldos_sec, "BIN_MESH", i_vals=bs_env%bin_mesh)

      ! SOC_DIAG_OCC/VIRT input checks, done here (on all ranks, before the SCF) instead of
      ! failing hours later inside SOC_ev_truncate_mos
      IF (bs_env%do_soc .AND. (bs_env%soc_diag_occ > 0.0_dp .OR. bs_env%soc_diag_virt > 0.0_dp)) THEN
         IF (bs_env%do_dos_pdos .OR. bs_env%do_ldos) THEN
            CPABORT("SOC_DIAG_OCC/VIRT: DOS/LDOS unsupported")
         END IF
      END IF

      NULLIFY (kp_bs_sec)
      kp_bs_sec => section_vals_get_subs_vals(bs_sec, "BANDSTRUCTURE_PATH")
      CALL section_vals_val_get(kp_bs_sec, "NPOINTS", i_val=bs_env%input_kp_bs_npoints)
      CALL section_vals_val_get(kp_bs_sec, "UNITS", c_val=ustr)
      CALL uppercase(ustr)
      CALL section_vals_val_get(kp_bs_sec, "SPECIAL_POINT", n_rep_val=bs_env%input_kp_bs_n_sp_pts)

      NULLIFY (floquet_sec)
      floquet_sec => section_vals_get_subs_vals(bs_sec, "FLOQUET")
      CALL section_vals_get(floquet_sec, explicit=bs_env%do_floquet)
      CALL section_vals_val_get(floquet_sec, "AMPLITUDE", r_val=bs_env%floquet_amplitude)
      CALL section_vals_val_get(floquet_sec, "FREQUENCY", r_val=bs_env%floquet_omega)
      CALL section_vals_val_get(floquet_sec, "POLARISATION", r_vals=bs_env%floquet_polarisation)
      CALL section_vals_val_get(floquet_sec, "PHASE_OFFSETS", r_vals=bs_env%floquet_phi)
      CALL section_vals_val_get(floquet_sec, "MAX_FLOQUET_INDEX", i_val=bs_env%max_floquet_index)
      CALL section_vals_val_get(floquet_sec, "MAX_NMO", i_val=bs_env%max_nmo_floquet)
      CALL section_vals_val_get(floquet_sec, "EPS_FLOQUET", r_val=bs_env%eps_floquet)
      CALL section_vals_val_get(floquet_sec, "ENERGY_WINDOW", r_val=bs_env%energy_window_floquet)
      CALL section_vals_val_get(floquet_sec, "ENERGY_STEP", r_val=bs_env%energy_step_floquet)
      CALL section_vals_val_get(floquet_sec, "BROADENING", r_val=bs_env%broadening_floquet)
      CALL section_vals_val_get(floquet_sec, "MEM_FILL_FRACTION", r_val=bs_env%floquet_mem_fill_fraction)
      CALL section_vals_val_get(floquet_sec, "TEMPERATURE", r_val=bs_env%floquet_temperature)
      CALL section_vals_val_get(floquet_sec, "FLOQUET_DOS_FILE_NAME", c_val=bs_env%floquet_dos_file)
      CALL section_vals_val_get(floquet_sec, "QUASI_ENERGIES_FILE_NAME", c_val=bs_env%floquet_qe_file)
      CALL section_vals_val_get(floquet_sec, "FLOQUET_BS_FILE_NAME", c_val=bs_env%floquet_bs_file)

      ! read special points for band structure
      ALLOCATE (bs_env%xkp_special(3, bs_env%input_kp_bs_n_sp_pts))
      DO ikp = 1, bs_env%input_kp_bs_n_sp_pts
         CALL section_vals_val_get(kp_bs_sec, "SPECIAL_POINT", i_rep_val=ikp, c_vals=string_ptr)
         CPASSERT(SIZE(string_ptr(:), 1) == 4)
         DO i = 1, 3
            CALL read_float_object(string_ptr(i + 1), kpptr(i), error_msg)
            IF (LEN_TRIM(error_msg) > 0) CPABORT(TRIM(error_msg))
         END DO
         SELECT CASE (ustr)
         CASE ("B_VECTOR")
            bs_env%xkp_special(1:3, ikp) = kpptr(1:3)
         CASE ("CART_ANGSTROM")
            bs_env%xkp_special(1:3, ikp) = (kpptr(1)*cart_hmat(1, 1:3) + &
                                            kpptr(2)*cart_hmat(2, 1:3) + &
                                            kpptr(3)*cart_hmat(3, 1:3))/twopi*angstrom
         CASE ("CART_BOHR")
            bs_env%xkp_special(1:3, ikp) = (kpptr(1)*cart_hmat(1, 1:3) + &
                                            kpptr(2)*cart_hmat(2, 1:3) + &
                                            kpptr(3)*cart_hmat(3, 1:3))/twopi
         CASE DEFAULT
            CPABORT("Unknown unit <"//TRIM(ustr)//"> specified for k-point definition")
         END SELECT
      END DO

      CALL timestop(handle)

   END SUBROUTINE read_bandstructure_input_parameters

! **************************************************************************************************
!> \brief ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE print_header(bs_env)

      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'print_header'

      INTEGER                                            :: handle, u

      CALL timeset(routineN, handle)

      bs_env%unit_nr = cp_logger_get_default_io_unit()

      u = bs_env%unit_nr

      IF (u > 0) THEN
         WRITE (u, '(T2,A)') ' '
         WRITE (u, '(T2,A)') REPEAT('-', 79)
         WRITE (u, '(T2,A,A78)') '-', '-'
         WRITE (u, '(T2,A,A51,A27)') '-', 'BANDSTRUCTURE CALCULATION', '-'
         WRITE (u, '(T2,A,A78)') '-', '-'
         WRITE (u, '(T2,A)') REPEAT('-', 79)
         WRITE (u, '(T2,A)') ' '
      END IF

      CALL timestop(handle)

   END SUBROUTINE print_header

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param bs_env ...
!> \param kpoints ...
! **************************************************************************************************
   SUBROUTINE setup_kpoints_DOS_Gamma(qs_env, bs_env, kpoints)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(kpoint_type), POINTER                         :: kpoints

      CHARACTER(LEN=*), PARAMETER :: routineN = 'setup_kpoints_DOS_Gamma'
      REAL(KIND=dp), PARAMETER                           :: eps_kp_is_gamma = 1.0E-8_dp

      INTEGER                                            :: handle, i_dim, i_kp_in_line, &
                                                            i_special_kp, ikk, n_kp_in_line, &
                                                            n_special_kp, nkp, nkp_only_bs, &
                                                            nkp_only_DOS, u
      INTEGER, DIMENSION(3)                              :: nkp_grid, periodic
      LOGICAL                                            :: static_cohsex

      CALL timeset(routineN, handle)

      ! routine adapted from mp2_integrals.F
      NULLIFY (kpoints)
      CALL kpoint_create(kpoints)

      kpoints%kp_scheme = "GENERAL"

      n_special_kp = bs_env%input_kp_bs_n_sp_pts
      n_kp_in_line = bs_env%input_kp_bs_npoints

      periodic(1:3) = bs_env%periodic(1:3)

      ! static COHSEX: H^QP is evaluated at the Γ-point only
      SELECT CASE (bs_env%gw_implementation)
      CASE (tensor_Gamma_static_cohsex, ri_rs_Gamma_static_cohsex, &
            ri_rs_non_periodic_static_cohsex)
         static_cohsex = .TRUE.
         IF (ANY(bs_env%nkp_grid_DOS_input > 1)) THEN
            CALL cp_abort(__LOCATION__, "Static COHSEX (GW%COHSEX) is only implemented at the "// &
                          "Gamma-point: please remove DOS%KPOINTS or set it to 1 1 1.")
         END IF
         IF (n_special_kp > 0) THEN
            IF (ANY(ABS(bs_env%xkp_special(1:3, :)) > eps_kp_is_gamma)) THEN
               CALL cp_abort(__LOCATION__, "Static COHSEX (GW%COHSEX) is only implemented at "// &
                             "the Gamma-point: please remove BANDSTRUCTURE_PATH.")
            END IF
         END IF
      CASE DEFAULT
         static_cohsex = .FALSE.
      END SELECT

      DO i_dim = 1, 3

         CPASSERT(periodic(i_dim) == 0 .OR. periodic(i_dim) == 1)

         IF (bs_env%nkp_grid_DOS_input(i_dim) < 0) THEN
            IF (periodic(i_dim) == 1) nkp_grid(i_dim) = 2
            IF (periodic(i_dim) == 1 .AND. static_cohsex) nkp_grid(i_dim) = 1
            IF (periodic(i_dim) == 0) nkp_grid(i_dim) = 1
         ELSE
            nkp_grid(i_dim) = bs_env%nkp_grid_DOS_input(i_dim)
         END IF

      END DO

      ! use the k <-> -k symmetry to reduce the number of kpoints
      IF (nkp_grid(1) > 1) THEN
         nkp_only_DOS = (nkp_grid(1) + 1)/2*nkp_grid(2)*nkp_grid(3)
      ELSE IF (nkp_grid(2) > 1) THEN
         nkp_only_DOS = nkp_grid(1)*(nkp_grid(2) + 1)/2*nkp_grid(3)
      ELSE IF (nkp_grid(3) > 1) THEN
         nkp_only_DOS = nkp_grid(1)*nkp_grid(2)*(nkp_grid(3) + 1)/2
      ELSE
         nkp_only_DOS = 1
      END IF

      ! we will compute the GW QP levels for all k's in the bandstructure path but also
      ! for all k-points from the SCF (e.g. for DOS or for self-consistent GW)
      IF (n_special_kp > 0) THEN
         nkp_only_bs = n_kp_in_line*(n_special_kp - 1) + 1
      ELSE
         nkp_only_bs = 0
      END IF

      nkp = nkp_only_DOS + nkp_only_bs

      kpoints%nkp_grid(1:3) = nkp_grid(1:3)
      kpoints%nkp = nkp

      bs_env%nkp_bs_and_DOS = nkp
      bs_env%nkp_only_bs = nkp_only_bs
      bs_env%nkp_only_DOS = nkp_only_DOS

      ALLOCATE (kpoints%xkp(3, nkp), kpoints%wkp(nkp))
      kpoints%wkp(:) = 0.0_dp
      kpoints%wkp(1:nkp_only_DOS) = 1.0_dp/REAL(nkp_only_DOS, KIND=dp)

      CALL compute_xkp(kpoints%xkp, 1, nkp_only_DOS, nkp_grid)

      IF (n_special_kp > 0) THEN
         kpoints%xkp(1:3, nkp_only_DOS + 1) = bs_env%xkp_special(1:3, 1)
         ikk = nkp_only_DOS + 1
         DO i_special_kp = 2, n_special_kp
            DO i_kp_in_line = 1, n_kp_in_line
               ikk = ikk + 1
               kpoints%xkp(1:3, ikk) = bs_env%xkp_special(1:3, i_special_kp - 1) + &
                                       REAL(i_kp_in_line, KIND=dp)/REAL(n_kp_in_line, KIND=dp)* &
                                       (bs_env%xkp_special(1:3, i_special_kp) - &
                                        bs_env%xkp_special(1:3, i_special_kp - 1))
               kpoints%wkp(ikk) = 0.0_dp
            END DO
         END DO
      END IF

      CALL kpoint_init_cell_index_simple(kpoints, qs_env)

      u = bs_env%unit_nr

      IF (u > 0 .AND. bs_env%do_periodic) THEN
         IF (nkp_only_bs > 0) THEN
            WRITE (u, FMT="(T2,1A,T77,I4)") &
               "Number of special k-points for the bandstructure", n_special_kp
            WRITE (u, FMT="(T2,1A,T77,I4)") "Number of k-points for the bandstructure", nkp
            WRITE (u, FMT="(T2,1A,T69,3I4)") &
               "K-point mesh for the density of states (DOS)", nkp_grid(1:3)
         ELSE
            WRITE (u, FMT="(T2,1A,T69,3I4)") &
               "K-point mesh for the density of states (DOS) and the self-energy", nkp_grid(1:3)
         END IF
      END IF

      CALL timestop(handle)

   END SUBROUTINE setup_kpoints_DOS_Gamma

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param bs_env ...
!> \param kpoints ...
!> \param do_print ...
! **************************************************************************************************
   SUBROUTINE setup_kpoints_scf_desymm(qs_env, bs_env, kpoints, do_print)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(kpoint_type), POINTER                         :: kpoints

      CHARACTER(LEN=*), PARAMETER :: routineN = 'setup_kpoints_scf_desymm'

      INTEGER                                            :: handle, i_cell_x, i_dim, img, j_cell_y, &
                                                            k_cell_z, nimages, nkp, u
      INTEGER, DIMENSION(3)                              :: cell_grid, cixd, nkp_grid
      TYPE(kpoint_type), POINTER                         :: kpoints_scf

      LOGICAL:: do_print

      CALL timeset(routineN, handle)

      NULLIFY (kpoints)
      CALL kpoint_create(kpoints)

      CALL get_qs_env(qs_env=qs_env, kpoints=kpoints_scf)
      kpoints%rskp_transform = kpoints_scf%rskp_transform

      nkp_grid(1:3) = kpoints_scf%nkp_grid(1:3)
      nkp = nkp_grid(1)*nkp_grid(2)*nkp_grid(3)

      DO i_dim = 1, 3
         IF (bs_env%periodic(i_dim) == 1) THEN
            IF (bs_env%gw_implementation == ri_rs_kp) THEN
               CPASSERT(nkp_grid(i_dim) >= 1)
            ELSE
               CPASSERT(nkp_grid(i_dim) >= 4)
            END IF
         END IF
      END DO

      kpoints%kp_scheme = "GENERAL"
      kpoints%nkp_grid(1:3) = nkp_grid(1:3)
      kpoints%nkp = nkp
      bs_env%nkp_scf_desymm = nkp

      ALLOCATE (kpoints%xkp(1:3, nkp))
      CALL compute_xkp(kpoints%xkp, 1, nkp, nkp_grid)
      IF (bs_env%gw_implementation == ri_rs_kp) THEN
         ! Preserve the actual SCF mesh, including MacDonald shifts on odd grids.
         kpoints%kp_shift = kpoints_scf%kp_shift
         DO i_dim = 1, 3
            IF (kpoints_scf%gamma_centered .AND. MODULO(nkp_grid(i_dim), 2) == 0) THEN
               kpoints%kp_shift(i_dim) = kpoints%kp_shift(i_dim) + 0.5_dp/REAL(nkp_grid(i_dim), dp)
            END IF
            kpoints%xkp(i_dim, :) = kpoints%xkp(i_dim, :) + kpoints%kp_shift(i_dim)
         END DO
      END IF

      ALLOCATE (kpoints%wkp(nkp))
      kpoints%wkp(:) = 1.0_dp/REAL(nkp, KIND=dp)

      ! for example 4x3x6 kpoint grid -> 3x3x5 cell grid because we need the same number of
      ! neighbor cells on both sides of the unit cell
      cell_grid(1:3) = nkp_grid(1:3) - MODULO(nkp_grid(1:3) + 1, 2)

      ! cell index: for example for x: from -n_x/2 to +n_x/2, n_x: number of cells in x direction
      cixd(1:3) = cell_grid(1:3)/2

      nimages = cell_grid(1)*cell_grid(2)*cell_grid(3)

      bs_env%nimages_scf_desymm = nimages
      bs_env%cell_grid_scf_desymm(1:3) = cell_grid(1:3)

      IF (ASSOCIATED(kpoints%index_to_cell)) DEALLOCATE (kpoints%index_to_cell)
      IF (ASSOCIATED(kpoints%cell_to_index)) DEALLOCATE (kpoints%cell_to_index)

      ALLOCATE (kpoints%cell_to_index(-cixd(1):cixd(1), -cixd(2):cixd(2), -cixd(3):cixd(3)))
      ALLOCATE (kpoints%index_to_cell(3, nimages))

      img = 0
      DO i_cell_x = -cixd(1), cixd(1)
         DO j_cell_y = -cixd(2), cixd(2)
            DO k_cell_z = -cixd(3), cixd(3)
               img = img + 1
               kpoints%cell_to_index(i_cell_x, j_cell_y, k_cell_z) = img
               kpoints%index_to_cell(1:3, img) = [i_cell_x, j_cell_y, k_cell_z]
            END DO
         END DO
      END DO

      u = bs_env%unit_nr
      IF (u > 0 .AND. do_print) THEN
         WRITE (u, FMT="(T2,A,I49)") "Number of cells for G, χ, W, Σ", nimages
      END IF

      CALL timestop(handle)

   END SUBROUTINE setup_kpoints_scf_desymm

! **************************************************************************************************
!> \brief ...
!> \param bs_env ...
!> \param kpoints ...
! **************************************************************************************************
   SUBROUTINE setup_kpoints_DOS_kp(bs_env, kpoints)

      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(kpoint_type), POINTER                         :: kpoints

      CHARACTER(LEN=*), PARAMETER :: routineN = 'setup_kpoints_DOS_kp'

      INTEGER                                            :: handle, i_kp_in_line, i_special_kp, ikk, &
                                                            n_kp_in_line, n_special_kp, nkp, &
                                                            nkp_only_bs, nkp_scf_desymm, u

      CALL timeset(routineN, handle)

      ! routine adapted from mp2_integrals.F
      NULLIFY (kpoints)
      CALL kpoint_create(kpoints)

      n_special_kp = bs_env%input_kp_bs_n_sp_pts
      n_kp_in_line = bs_env%input_kp_bs_npoints
      nkp_scf_desymm = bs_env%nkp_scf_desymm

      IF (n_special_kp > 0) THEN
         nkp_only_bs = n_kp_in_line*(n_special_kp - 1) + 1
      ELSE
         nkp_only_bs = 0
      END IF
      bs_env%nkp_only_DOS = nkp_scf_desymm
      nkp = nkp_only_bs + bs_env%nkp_only_DOS

      ALLOCATE (kpoints%xkp(3, nkp))
      ALLOCATE (kpoints%wkp(nkp))

      kpoints%nkp = nkp

      bs_env%nkp_bs_and_DOS = nkp
      bs_env%nkp_only_bs = nkp_only_bs

      kpoints%xkp(1:3, 1:nkp_scf_desymm) = bs_env%kpoints_scf_desymm%xkp(1:3, 1:nkp_scf_desymm)
      kpoints%wkp(1:nkp_scf_desymm) = 1.0_dp/REAL(nkp_scf_desymm, KIND=dp)

      IF (n_special_kp > 0) THEN
         kpoints%xkp(1:3, bs_env%nkp_only_DOS + 1) = bs_env%xkp_special(1:3, 1)
         kpoints%wkp(bs_env%nkp_only_DOS + 1) = 0.0_dp
         ikk = bs_env%nkp_only_DOS + 1
         DO i_special_kp = 2, n_special_kp
            DO i_kp_in_line = 1, n_kp_in_line
               ikk = ikk + 1
               kpoints%xkp(1:3, ikk) = bs_env%xkp_special(1:3, i_special_kp - 1) + &
                                       REAL(i_kp_in_line, KIND=dp)/REAL(n_kp_in_line, KIND=dp)* &
                                       (bs_env%xkp_special(1:3, i_special_kp) - &
                                        bs_env%xkp_special(1:3, i_special_kp - 1))
               kpoints%wkp(ikk) = 0.0_dp
            END DO
         END DO
      END IF

      IF (ASSOCIATED(kpoints%index_to_cell)) DEALLOCATE (kpoints%index_to_cell)

      ALLOCATE (kpoints%index_to_cell(3, bs_env%nimages_scf_desymm))
      kpoints%index_to_cell(:, :) = bs_env%kpoints_scf_desymm%index_to_cell(:, :)

      u = bs_env%unit_nr

      IF (u > 0) THEN
         WRITE (u, FMT="(T2,1A,T72,I9)") "Number of special k-points for the bandstructure", &
            n_special_kp
         WRITE (u, FMT="(T2,1A,T72,I9)") "Number of k-points on the bandstructure path", nkp_only_bs
         WRITE (u, FMT="(T2,1A,T72,I9)") &
            "SCF-mesh k-points included as additional targets", bs_env%nkp_only_DOS
      END IF

      CALL timestop(handle)

   END SUBROUTINE setup_kpoints_DOS_kp

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE compute_cfm_mo_coeff_kp_and_eigenval_scf_kp(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_cfm_mo_coeff_kp_and_eigenval_scf_kp'

      INTEGER                                            :: handle, ikp, ikp_first, ikp_last, ispin, &
                                                            my_ikp, nkp_bs_and_DOS, nmo_retained
      REAL(KIND=dp)                                      :: CBM, VBM
      REAL(KIND=dp), ALLOCATABLE                         :: eigenval_local(:, :)
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_local
      TYPE(cp_cfm_diag_workspace_type)                   :: solver
      TYPE(cp_cfm_type)                                  :: cfm_kp_group, cfm_ks, cfm_none, cfm_s, &
                                                            cfm_s_local, cfm_s_work, cfm_u_work
      TYPE(cp_cfm_type), ALLOCATABLE                     :: cfm_ks_local(:), cfm_mos_local(:)
      TYPE(cp_fm_struct_type), POINTER                   :: struct_local
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_ks, matrix_s
      TYPE(kpoint_env_type), POINTER                     :: hubbard_kp
      TYPE(kpoint_operator_context_type)                 :: operators
      TYPE(kpoint_type), POINTER                         :: kpoints_bs, kpoints_scf
      TYPE(mp_para_env_type), POINTER                    :: para_env, para_env_local

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, &
                      para_env=para_env, &
                      matrix_ks_kp=matrix_ks, &
                      matrix_s_kp=matrix_s, &
                      kpoints=kpoints_scf)

      NULLIFY (hubbard_kp)
      IF (ALLOCATED(kpoints_scf%hubbard_v)) THEN
         IF (ANY(kpoints_scf%hubbard_v /= 0.0_dp)) ALLOCATE (hubbard_kp)
      END IF

      CALL create_operator_kpoints(qs_env, bs_env, kpoints_bs, cfm_kp_group)
      CALL kpoint_operator_context_create(operators, kpoints_bs, bs_env%fm_work_mo(1), bs_env%n_spin)
      CALL kpoint_operator_prepare(operators, matrix_s, kpoint_slot_s, matrix_row=1)
      CALL kpoint_operator_prepare(operators, matrix_ks, kpoint_slot_ks)

      CALL cp_cfm_create(cfm_ks, bs_env%cfm_work_mo%matrix_struct)
      CALL cp_cfm_create(cfm_s, bs_env%cfm_work_mo%matrix_struct)

      ! nkp_bs_and_DOS contains desymmetrized k-point mesh from SCF and k-points from GW bandstructure
      nkp_bs_and_DOS = bs_env%nkp_bs_and_DOS

      ALLOCATE (bs_env%cfm_mo_coeff_kp(nkp_bs_and_DOS, bs_env%n_spin))
      ALLOCATE (bs_env%cfm_ks_kp(nkp_bs_and_DOS, bs_env%n_spin))
      ALLOCATE (bs_env%cfm_s_kp(nkp_bs_and_DOS))
      DO ikp = 1, nkp_bs_and_DOS
      DO ispin = 1, bs_env%n_spin
         CALL cp_cfm_create(bs_env%cfm_mo_coeff_kp(ikp, ispin), bs_env%cfm_work_mo%matrix_struct)
         CALL cp_cfm_create(bs_env%cfm_ks_kp(ikp, ispin), bs_env%cfm_work_mo%matrix_struct)
      END DO
      CALL cp_cfm_create(bs_env%cfm_s_kp(ikp), bs_env%cfm_work_mo%matrix_struct)
      END DO

      ! H(k) and S(k) have only n_ao rows, far too few for ScaLAPACK across all ranks. In each
      ! batch of num_pe k points, rank MODULO(ikp - 1, num_pe) solves k with LAPACK.
      ALLOCATE (para_env_local)
      CALL para_env_local%from_split(para_env, para_env%mepos)
      CALL cp_blacs_env_create(blacs_local, para_env_local)
      CALL cp_fm_struct_create(struct_local, context=blacs_local, nrow_global=bs_env%n_ao, &
                               ncol_global=bs_env%n_ao)
      CALL cp_cfm_create(cfm_s_local, struct_local)
      CALL cp_cfm_create(cfm_s_work, struct_local)
      CALL cp_cfm_create(cfm_u_work, struct_local)
      ALLOCATE (cfm_ks_local(bs_env%n_spin), cfm_mos_local(bs_env%n_spin))
      ALLOCATE (eigenval_local(bs_env%n_ao, bs_env%n_spin))
      DO ispin = 1, bs_env%n_spin
         CALL cp_cfm_create(cfm_ks_local(ispin), struct_local)
         CALL cp_cfm_create(cfm_mos_local(ispin), struct_local)
      END DO
      bs_env%eigenval_scf(:, :, :) = 0.0_dp
      nmo_retained = bs_env%n_ao

      DO ikp_first = 1, nkp_bs_and_DOS, para_env%num_pe
         ikp_last = MIN(nkp_bs_and_DOS, ikp_first + para_env%num_pe - 1)
         my_ikp = ikp_first + para_env%mepos
         DO ikp = ikp_first, ikp_last

            ! S(k) and its Lowdin projectors are shared by both spin channels.
            CALL kpoint_operator_get(operators, ikp, 1, matrix_s, cmat=cfm_kp_group, matrix_row=1, slot=kpoint_slot_s)
            CALL cp_cfm_copy_general(cfm_kp_group, cfm_s, para_env)
            CALL cp_cfm_to_cfm(cfm_s, bs_env%cfm_s_kp(ikp))
            CALL copy_to_k_owner(cfm_s, cfm_s_local, ikp == my_ikp, para_env)
            IF (ASSOCIATED(hubbard_kp)) THEN
               CALL plus_u_kp_prepare(hubbard_kp, kpoints_scf, .FALSE., cfm_s)
            END IF
            DO ispin = 1, bs_env%n_spin
               ! h^KS^R -> h^KS(k)
               CALL kpoint_operator_get(operators, ikp, ispin, matrix_ks, cmat=cfm_kp_group, &
                                        matrix_row=ispin, slot=kpoint_slot_ks)
               CALL cp_cfm_copy_general(cfm_kp_group, cfm_ks, para_env)
               IF (ASSOCIATED(hubbard_kp)) THEN
                  CALL plus_u_kp_apply(hubbard_kp, kpoints_scf%hubbard_v(:, ispin), cmat=cfm_ks)
               END IF
               CALL cp_cfm_to_cfm(cfm_ks, bs_env%cfm_ks_kp(ikp, ispin))
               CALL copy_to_k_owner(cfm_ks, cfm_ks_local(ispin), ikp == my_ikp, para_env)
            END DO
         END DO

         IF (my_ikp <= ikp_last) THEN
            DO ispin = 1, bs_env%n_spin
               ! Diagonalize KS-matrix via Rothaan-Hall equation:
               ! H^KS(k) C(k) = S(k) C(k) ε(k); the solver overwrites S(k).
               CALL cp_cfm_to_cfm(cfm_s_local, cfm_s_work)
               CALL cp_cfm_geeig_canon_local(cfm_ks_local(ispin), cfm_s_work, cfm_mos_local(ispin), &
                                             eigenval_local(:, ispin), cfm_u_work, &
                                             bs_env%eps_eigval_mat_s, solver)
               bs_env%eigenval_scf(:, my_ikp, ispin) = eigenval_local(:, ispin)
               ! Canonical orthogonalisation parks the removed overlap modes at a placeholder energy.
               nmo_retained = MIN(nmo_retained, COUNT(eigenval_local(:, ispin) < set_removed_eigval_to))
            END DO
         END IF

         DO ikp = ikp_first, ikp_last
            DO ispin = 1, bs_env%n_spin
               IF (ikp == my_ikp) THEN
                  CALL cp_cfm_copy_general(cfm_mos_local(ispin), bs_env%cfm_mo_coeff_kp(ikp, ispin), para_env)
               ELSE
                  CALL cp_cfm_copy_general(cfm_none, bs_env%cfm_mo_coeff_kp(ikp, ispin), para_env)
               END IF
            END DO
         END DO
      END DO
      CALL para_env%sum(bs_env%eigenval_scf)
      CALL para_env%min(nmo_retained)
      bs_env%n_mo_retained = MIN(bs_env%n_mo_retained, nmo_retained)

      DO ispin = 1, bs_env%n_spin
         CALL cp_cfm_release(cfm_ks_local(ispin))
         CALL cp_cfm_release(cfm_mos_local(ispin))
      END DO
      CALL cp_cfm_release(cfm_s_local)
      CALL cp_cfm_release(cfm_s_work)
      CALL cp_cfm_release(cfm_u_work)
      CALL cp_fm_struct_release(struct_local)
      CALL cp_blacs_env_release(blacs_local)
      CALL mp_para_env_release(para_env_local)

      DO ispin = 1, bs_env%n_spin
         VBM = MAXVAL(bs_env%eigenval_scf(bs_env%n_occ(ispin), :, ispin))
         CBM = MINVAL(bs_env%eigenval_scf(bs_env%n_occ(ispin) + 1, :, ispin))

         bs_env%e_fermi(ispin) = 0.5_dp*(VBM + CBM)

      END DO

      CALL get_VBM_CBM_bandgaps(bs_env%band_edges_scf, bs_env%eigenval_scf, bs_env)

      CALL kpoint_operator_context_release(operators)
      CALL cp_cfm_release(cfm_kp_group)
      CALL kpoint_release(kpoints_bs)
      CALL cp_cfm_release(cfm_ks)
      CALL cp_cfm_release(cfm_s)
      IF (ASSOCIATED(hubbard_kp)) THEN
         CALL cp_cfm_release(hubbard_kp%hubbard_cb)
         CALL cp_cfm_release(hubbard_kp%hubbard_cwork)
         CALL hubbard_kp%hubbard_gemm%destroy()
         DEALLOCATE (hubbard_kp)
      END IF

      CALL timestop(handle)

   END SUBROUTINE compute_cfm_mo_coeff_kp_and_eigenval_scf_kp

! **************************************************************************************************
!> \brief Copy a distributed matrix of one k point into the one-rank matrix of the rank solving it.
!> \param cfm_global matrix distributed over all ranks
!> \param cfm_local one-rank matrix of this rank
!> \param is_owner whether this rank solves the k point
!> \param para_env ...
! **************************************************************************************************
   SUBROUTINE copy_to_k_owner(cfm_global, cfm_local, is_owner, para_env)
      TYPE(cp_cfm_type), INTENT(IN)                      :: cfm_global, cfm_local
      LOGICAL, INTENT(IN)                                :: is_owner
      TYPE(mp_para_env_type), POINTER                    :: para_env

      TYPE(cp_cfm_type)                                  :: cfm_none

      IF (is_owner) THEN
         CALL cp_cfm_copy_general(cfm_global, cfm_local, para_env)
      ELSE
         CALL cp_cfm_copy_general(cfm_global, cfm_none, para_env)
      END IF
   END SUBROUTINE copy_to_k_owner

! **************************************************************************************************
!> \brief Set up the bandstructure and DOS k-points as one k-point group spanning all ranks, as
!>        calculate_kp_orbitals does, so that the k-point operators evaluate H(k) and S(k) there
!> \param qs_env ...
!> \param bs_env ...
!> \param kpoints k-points of bs_env%kpoints_DOS, to be released by the caller
!> \param cfm_kp_group work matrix on the layout of the k-point group
! **************************************************************************************************
   SUBROUTINE create_operator_kpoints(qs_env, bs_env, kpoints, cfm_kp_group)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(cp_cfm_type), INTENT(OUT)                     :: cfm_kp_group

      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_pool_type), POINTER                     :: ao_ao_fm_pool
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_kp

      CALL get_qs_env(qs_env, para_env=para_env, blacs_env=blacs_env, mos=mos, &
                      sab_kp=sab_kp, dft_control=dft_control)

      NULLIFY (kpoints)
      CALL calculate_kpoints_for_bs(kpoints, "GENERAL", group_size_ext=0, kpgeneral=bs_env%kpoints_DOS%xkp)
      CALL kpoint_env_initialize(kpoints, para_env, blacs_env)
      CALL kpoint_initialize_mos(kpoints, mos)
      CALL kpoint_init_cell_index(kpoints, sab_kp, para_env, dft_control%nimages)

      CALL mpools_get(kpoints%mpools, ao_ao_fm_pool=ao_ao_fm_pool)
      CALL cp_cfm_create(cfm_kp_group, fm_pool_get_el_struct(ao_ao_fm_pool))

   END SUBROUTINE create_operator_kpoints

! **************************************************************************************************
!> \brief Bloch sum M_μν(k) of the real-space image matrices M_μν(R) at one k point
!>        (rskp_transform), as a complex full matrix
!> \param mat_rs image matrices M_μν(R), indexed (spin, image)
!> \param ispin spin of M
!> \param xkp k point in reciprocal fractional coordinates
!> \param cell_to_index_scf image index of every cell R
!> \param sab_nl neighbour list of the sparsity pattern of M
!> \param bs_env band-structure environment (work matrices fm_work_mo)
!> \param cfm_kp M_μν(k)
!> \param imag_rs_mat M_μν(R) is the imaginary part of a Hermitian matrix (default .FALSE.)
!> \param copy_plans DBCSR -> fm routing of the real and imaginary part, reused by a caller that
!>        loops over k points
! **************************************************************************************************
   SUBROUTINE rsmat_to_kp(mat_rs, ispin, xkp, cell_to_index_scf, sab_nl, bs_env, cfm_kp, &
                          imag_rs_mat, copy_plans)
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: mat_rs
      INTEGER                                            :: ispin
      REAL(KIND=dp), DIMENSION(3)                        :: xkp
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index_scf
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(cp_cfm_type)                                  :: cfm_kp
      LOGICAL, OPTIONAL                                  :: imag_rs_mat
      TYPE(dbcsr_fm_copy_plan_type), INTENT(INOUT), &
         OPTIONAL                                        :: copy_plans(2)

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'rsmat_to_kp'

      INTEGER                                            :: handle
      LOGICAL                                            :: imag_rs_mat_private
      TYPE(dbcsr_type), POINTER                          :: cmat, rmat

      CALL timeset(routineN, handle)

      ALLOCATE (rmat, cmat)

      imag_rs_mat_private = .FALSE.
      IF (PRESENT(imag_rs_mat)) imag_rs_mat_private = imag_rs_mat

      IF (imag_rs_mat_private) THEN
         CALL dbcsr_create(rmat, template=mat_rs(1, 1)%matrix, matrix_type=dbcsr_type_antisymmetric)
         CALL dbcsr_create(cmat, template=mat_rs(1, 1)%matrix, matrix_type=dbcsr_type_symmetric)
      ELSE
         CALL dbcsr_create(rmat, template=mat_rs(1, 1)%matrix, matrix_type=dbcsr_type_symmetric)
         CALL dbcsr_create(cmat, template=mat_rs(1, 1)%matrix, matrix_type=dbcsr_type_antisymmetric)
      END IF
      CALL cp_dbcsr_alloc_block_from_nbl(rmat, sab_nl)
      CALL cp_dbcsr_alloc_block_from_nbl(cmat, sab_nl)

      CALL dbcsr_set(rmat, 0.0_dp)
      CALL dbcsr_set(cmat, 0.0_dp)
      CALL rskp_transform(rmatrix=rmat, cmatrix=cmat, rsmat=mat_rs, ispin=ispin, &
                          xkp=xkp, cell_to_index=cell_to_index_scf, sab_nl=sab_nl)

      IF (PRESENT(copy_plans)) THEN
         CALL copy_dbcsr_to_fm(rmat, bs_env%fm_work_mo(1), copy_plans(1), check_plan=.TRUE.)
         CALL copy_dbcsr_to_fm(cmat, bs_env%fm_work_mo(2), copy_plans(2), check_plan=.TRUE.)
      ELSE
         CALL copy_dbcsr_to_fm(rmat, bs_env%fm_work_mo(1))
         CALL copy_dbcsr_to_fm(cmat, bs_env%fm_work_mo(2))
      END IF
      CALL cp_fm_to_cfm(bs_env%fm_work_mo(1), bs_env%fm_work_mo(2), cfm_kp)

      CALL dbcsr_deallocate_matrix(rmat)
      CALL dbcsr_deallocate_matrix(cmat)

      CALL timestop(handle)

   END SUBROUTINE rsmat_to_kp

! **************************************************************************************************
!> \brief ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE diagonalize_ks_matrix(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'diagonalize_ks_matrix'

      INTEGER                                            :: handle, ikp, ispin, nmo_retained
      REAL(KIND=dp)                                      :: CBM, VBM

      CALL timeset(routineN, handle)

      ALLOCATE (bs_env%eigenval_scf_Gamma(bs_env%n_ao, bs_env%n_spin))

      DO ispin = 1, bs_env%n_spin

         ! use work matrices because the matrices are overwritten in cp_fm_geeig_canon
         CALL cp_fm_to_fm(bs_env%fm_ks_Gamma(ispin), bs_env%fm_work_mo(1))
         CALL cp_fm_to_fm(bs_env%fm_s_Gamma, bs_env%fm_work_mo(2))

         ! diagonalize the Kohn-Sham matrix to obtain MO coefficients and SCF eigenvalues
         ! (at the Gamma-point)
         CALL cp_fm_geeig_canon(bs_env%fm_work_mo(1), &
                                bs_env%fm_work_mo(2), &
                                bs_env%fm_mo_coeff_Gamma(ispin), &
                                bs_env%eigenval_scf_Gamma(:, ispin), &
                                bs_env%fm_work_mo(3), &
                                bs_env%eps_eigval_mat_s, &
                                nmo_retained=nmo_retained)
         bs_env%n_mo_retained = MIN(bs_env%n_mo_retained, nmo_retained)

         VBM = bs_env%eigenval_scf_Gamma(bs_env%n_occ(ispin), ispin)
         CBM = bs_env%eigenval_scf_Gamma(bs_env%n_occ(ispin) + 1, ispin)

         bs_env%e_fermi(ispin) = 0.5_dp*(VBM + CBM)

      END DO

      CALL timestop(handle)

      ! Gamma-only path for molecules: eigenval_scf is filled here from the Gamma eigenvalues
      DO ispin = 1, bs_env%n_spin
         DO ikp = 1, bs_env%nkp_bs_and_DOS
            bs_env%eigenval_scf(:, ikp, ispin) = bs_env%eigenval_scf_Gamma(:, ispin)
         END DO
      END DO

   END SUBROUTINE diagonalize_ks_matrix

! **************************************************************************************************
!> \brief ...
!> \param bs_env ...
!> \param qs_env ...
! **************************************************************************************************
   SUBROUTINE check_positive_definite_overlap_mat(bs_env, qs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'check_positive_definite_overlap_mat'

      INTEGER                                            :: handle, ikp, info, u
      TYPE(cp_cfm_type)                                  :: cfm_s_ikp

      CALL timeset(routineN, handle)

      DO ikp = 1, bs_env%kpoints_DOS%nkp

         ! get S_µν(k_i) from S_µν(k=0)
         CALL cfm_ikp_from_fm_Gamma(cfm_s_ikp, bs_env%fm_s_Gamma, &
                                    ikp, qs_env, bs_env%kpoints_DOS, "ORB")

         ! check whether S_µν(k_i) is positive definite
         CALL cp_cfm_cholesky_decompose(matrix=cfm_s_ikp, n=bs_env%n_ao, info_out=info)

         ! check if Cholesky decomposition failed (Cholesky decomposition only works for
         ! positive definite matrices
         IF (info /= 0) THEN
            u = bs_env%unit_nr

            IF (u > 0) THEN
               WRITE (u, FMT="(T2,A)") ""
               WRITE (u, FMT="(T2,A)") "ERROR: The Cholesky decomposition "// &
                  "of the k-point overlap matrix failed. This is"
               WRITE (u, FMT="(T2,A)") "because the algorithm is "// &
                  "only correct in the limit of large cells. The cell of "
               WRITE (u, FMT="(T2,A)") "the calculation is too small. "// &
                  "Use MULTIPLE_UNIT_CELL to create a larger cell "
               WRITE (u, FMT="(T2,A)") "and to prevent this error."
            END IF

            CALL bs_env%para_env%sync()
            CPABORT("Please see information on the error above.")

         END IF ! Cholesky decomposition failed

      END DO ! ikp

      CALL cp_cfm_release(cfm_s_ikp)

      CALL timestop(handle)

   END SUBROUTINE check_positive_definite_overlap_mat

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE get_parameters_from_qs_env(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'get_parameters_from_qs_env'

      INTEGER                                            :: color_sub, handle, n_ao, n_atom, &
                                                            nelectron, u
      INTEGER, DIMENSION(3)                              :: periodic
      LOGICAL                                            :: static_cohsex
      REAL(KIND=dp)                                      :: maxocc
      REAL(KIND=dp), DIMENSION(3, 3)                     :: hmat
      TYPE(cell_type), POINTER                           :: cell
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(scf_control_type), POINTER                    :: scf_control
      TYPE(section_vals_type), POINTER                   :: input

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, &
                      dft_control=dft_control, &
                      scf_control=scf_control, &
                      mos=mos)

      bs_env%n_spin = dft_control%nspins
      IF (bs_env%n_spin == 1) bs_env%spin_degeneracy = 2.0_dp
      IF (bs_env%n_spin == 2) bs_env%spin_degeneracy = 1.0_dp

      ! GW, BSE and the band edges use integer occupations: the number of occupied levels is
      ! the electron count and not the HOMO index of the SCF, which under smearing is the
      ! highest level with a non-zero fractional occupation
      CALL get_mo_set(mo_set=mos(1), nao=n_ao, nelectron=nelectron, maxocc=maxocc)
      bs_env%n_ao = n_ao
      bs_env%n_electron(1:2) = nelectron
      ! lowered by the diagonalization below if the canonical orthogonalization removes modes
      bs_env%n_mo_retained = n_ao
      bs_env%n_occ(1:2) = NINT(nelectron/maxocc)
      IF (bs_env%n_spin == 2) THEN
         CALL get_mo_set(mo_set=mos(2), nelectron=nelectron, maxocc=maxocc)
         bs_env%n_occ(2) = NINT(nelectron/maxocc)
         bs_env%n_electron(2) = nelectron
      END IF
      IF (bs_env%n_spin == 2) CALL n_electron_per_spin_from_scf(qs_env, bs_env)
      bs_env%n_vir(1:2) = n_ao - bs_env%n_occ(1:2)
      IF (bs_env%do_gw .AND. ANY(bs_env%n_occ(1:bs_env%n_spin) == 0)) THEN
         CALL cp_abort(__LOCATION__, &
                       "GW needs occupied levels in each spin channel; one spin channel of this system "// &
                       "has no electrons (e.g. the H atom).")
      END IF
      bs_env%eps_eigval_mat_s = scf_control%eps_eigval
      ! reuse the ground-state SCF's &SMEAR settings (if any) for the metal-capable Fermi
      ! level search (get_fermi_level_1c/2c); SMEAR_ENERGY_WINDOW and SMEAR_LIST are not
      ! supported by Smearkp/Smearkp2, so fall back to the T=0 bisection for those
      bs_env%do_smear = .FALSE.
      bs_env%smear_method = smear_fermi_dirac
      bs_env%smear_width = 0.0_dp
      IF (scf_control%smear%do_smear) THEN
         SELECT CASE (scf_control%smear%method)
         CASE (smear_fermi_dirac)
            bs_env%do_smear = .TRUE.
            bs_env%smear_method = smear_fermi_dirac
            bs_env%smear_width = scf_control%smear%electronic_temperature
         CASE (smear_gaussian, smear_mp, smear_mv)
            bs_env%do_smear = .TRUE.
            bs_env%smear_method = scf_control%smear%method
            bs_env%smear_width = scf_control%smear%smearing_width
         CASE DEFAULT
            IF (bs_env%unit_nr > 0) THEN
               WRITE (bs_env%unit_nr, '(T2,A)') &
                  'SMEAR method not supported for the post-SCF Fermi level search, '// &
                  'falling back to a T=0 bisection.'
            END IF
         END SELECT
      END IF
      ! get para_env from qs_env (bs_env%para_env is identical to para_env in qs_env)
      CALL get_qs_env(qs_env, para_env=para_env)
      color_sub = 0
      ALLOCATE (bs_env%para_env)
      CALL bs_env%para_env%from_split(para_env, color_sub)

      CALL get_qs_env(qs_env, particle_set=particle_set)

      n_atom = SIZE(particle_set)
      bs_env%n_atom = n_atom

      CALL get_qs_env(qs_env=qs_env, cell=cell)
      CALL get_cell(cell=cell, periodic=periodic, h=hmat)
      bs_env%periodic(1:3) = periodic(1:3)
      bs_env%do_periodic = ANY(bs_env%periodic /= 0)
      bs_env%hmat(1:3, 1:3) = hmat
      bs_env%nimages_scf = dft_control%nimages
      ! static COHSEX (GW%COHSEX): its own implementation, tensor-based or RI-RS (&RI_RS), Γ-only
      static_cohsex = bs_env%cohsex_flavor /= cohsex_off
      IF (dft_control%nimages == 1) THEN
         IF (bs_env%do_gw_ri_rs .AND. bs_env%do_periodic) THEN
            bs_env%gw_implementation = MERGE(ri_rs_Gamma_static_cohsex, &
                                             ri_rs_Gamma, static_cohsex)
         ELSE IF (bs_env%do_gw_ri_rs) THEN
            bs_env%gw_implementation = MERGE(ri_rs_non_periodic_static_cohsex, &
                                             ri_rs_non_periodic, static_cohsex)
         ELSE
            bs_env%gw_implementation = MERGE(tensor_Gamma_static_cohsex, &
                                             tensor_Gamma, static_cohsex)
         END IF
      ELSE IF (dft_control%nimages > 1) THEN
         ! add_to_LDOS_2d collocates a single-cell density matrix with the task list of the SCF, which has
         ! the cell images of the k-point calculation
         IF (bs_env%do_ldos) THEN
            CALL cp_abort(__LOCATION__, &
                          "LDOS is not implemented for k-point calculations; use a Gamma-only supercell or "// &
                          "remove the section LDOS.")
         END IF
         IF (bs_env%do_gw_ri_rs .AND. static_cohsex) THEN
            CALL cp_abort(__LOCATION__, "Static COHSEX (GW%COHSEX) with GW%RI_RS is "// &
                          "implemented for molecules and for Gamma-only periodic cells "// &
                          "(no k-points in the SCF)")
         ELSE IF (bs_env%do_gw_ri_rs) THEN
            bs_env%gw_implementation = ri_rs_kp
         ELSE IF (static_cohsex) THEN
            CPABORT("COHSEX Not Implemented for K-point Calculations")
         ELSE
            bs_env%gw_implementation = tensor_kp
         END IF
      ELSE
         CPABORT("Wrong number of cells from DFT calculation.")
      END IF

      u = bs_env%unit_nr

      ! Marek : Get and save the rtp method
      CALL get_qs_env(qs_env=qs_env, input=input)
      CALL section_vals_val_get(input, "DFT%REAL_TIME_PROPAGATION%RTBSE%_SECTION_PARAMETERS_", i_val=bs_env%rtp_method)

      IF (u > 0) THEN
         IF (bs_env%n_spin == 1) THEN
            WRITE (u, FMT="(T2,2A,T73,I8)") "Number of occupied molecular orbitals (MOs) ", &
               "= Number of occupied bands", bs_env%n_occ(1)
            WRITE (u, FMT="(T2,2A,T73,I8)") "Number of unoccupied (= virtual) MOs ", &
               "= Number of unoccupied bands", bs_env%n_vir(1)
         ELSE
            WRITE (u, FMT="(T2,A,T65,2I8)") "Number of occupied bands, alpha and beta", bs_env%n_occ(1:2)
            WRITE (u, FMT="(T2,A,T65,2I8)") "Number of unoccupied bands, alpha and beta", bs_env%n_vir(1:2)
         END IF
         WRITE (u, FMT="(T2,A,T73,I8)") "Number of Gaussian basis functions for MOs", n_ao
         IF (bs_env%gw_implementation == tensor_kp .OR. &
             bs_env%gw_implementation == ri_rs_kp) THEN
            WRITE (u, FMT="(T2,2A,T73,I8)") "Number of cells considered in the DFT ", &
               "calculation", bs_env%nimages_scf
         END IF
      END IF

      CALL timestop(handle)

   END SUBROUTINE get_parameters_from_qs_env

! **************************************************************************************************
!> \brief Electrons and occupied levels of each spin channel from the occupations of the converged
!>        SCF. With SMEAR and a free magnetic moment, the SCF moves electrons between the two spin
!>        channels, so the numbers set by MULTIPLICITY are not the ones of the SCF. A magnetic metal
!>        with a non-integer moment keeps the numbers of MULTIPLICITY.
!> \param qs_env ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE n_electron_per_spin_from_scf(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'n_electron_per_spin_from_scf'

      INTEGER                                            :: handle, ikp, ispin
      INTEGER, DIMENSION(2)                              :: kp_range
      REAL(KIND=dp), DIMENSION(2)                        :: n_electron_scf
      REAL(KIND=dp), DIMENSION(:), POINTER               :: occupation, wkp
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(mp_para_env_type), POINTER                    :: para_env_inter_kp

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, dft_control=dft_control, mos=mos, kpoints=kpoints)

      IF (dft_control%nimages == 1) THEN
         DO ispin = 1, 2
            CALL get_mo_set(mo_set=mos(ispin), n_el_f=n_electron_scf(ispin))
         END DO
      ELSE
         ! sum of the occupations over the k-points, weighted with the k-point weights
         CALL get_kpoint_info(kpoints, kp_range=kp_range, wkp=wkp, para_env_inter_kp=para_env_inter_kp)
         n_electron_scf(:) = 0.0_dp
         DO ikp = kp_range(1), kp_range(2)
            DO ispin = 1, 2
               CALL get_mo_set(mo_set=kpoints%kp_env(ikp - kp_range(1) + 1)%kpoint_env%mos(ispin), &
                               occupation_numbers=occupation)
               n_electron_scf(ispin) = n_electron_scf(ispin) + wkp(ikp)*SUM(occupation)
            END DO
         END DO
         CALL para_env_inter_kp%sum(n_electron_scf)
      END IF

      IF (ALL(ABS(n_electron_scf(:) - NINT(n_electron_scf(:))) < 1.0E-2_dp)) THEN
         bs_env%n_electron(1:2) = NINT(n_electron_scf(:))
         bs_env%n_occ(1:2) = bs_env%n_electron(1:2)
      END IF

      CALL timestop(handle)

   END SUBROUTINE n_electron_per_spin_from_scf

! **************************************************************************************************
!> \brief Sets numerical parameters of the band-structure environment that are not in the input
!> \param bs_env band-structure environment
!> \param do_ri_rs_rpa the setup is for RI-RS RPA
! **************************************************************************************************
   SUBROUTINE set_heuristic_parameters(bs_env, do_ri_rs_rpa)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      LOGICAL, INTENT(IN)                                :: do_ri_rs_rpa

      CHARACTER(LEN=*), PARAMETER :: routineN = 'set_heuristic_parameters'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      bs_env%n_bins_max_for_printing = 5000

      ! RPA sums over all virtual MOs: an AO combination removed by the SCF threshold EPS_EIGVAL
      ! (e.g. 1E-7) appears or vanishes when an overlap eigenvalue crosses the threshold as the
      ! cell changes, which makes E_c jump; 1E-12 removes only numerically singular combinations
      IF (do_ri_rs_rpa) bs_env%eps_eigval_mat_s = 1.0E-12_dp

      ! RPA: with the AO radius of EPS_FILTER, grid points that cross it when the cell changes give
      ! steps of 1E-7 Ha in E_c (Si cc-pVTZ: stress 100 bar off the finite difference, 5 bar now)
      IF (do_ri_rs_rpa) bs_env%ri_rs%ao_radius_factor = 1.0E-2_dp

      CALL timestop(handle)

   END SUBROUTINE set_heuristic_parameters

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE allocate_and_fill_fm_ks_fm_s(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'allocate_and_fill_fm_ks_fm_s'

      INTEGER                                            :: handle, i_work, ispin
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_ks, matrix_s
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, &
                      para_env=para_env, &
                      blacs_env=blacs_env, &
                      matrix_ks_kp=matrix_ks, &
                      matrix_s_kp=matrix_s)

      NULLIFY (fm_struct)
      CALL cp_fm_struct_create(fm_struct, context=blacs_env, nrow_global=bs_env%n_ao, &
                               ncol_global=bs_env%n_ao, para_env=para_env)

      DO i_work = 1, SIZE(bs_env%fm_work_mo)
         CALL cp_fm_create(bs_env%fm_work_mo(i_work), fm_struct)
      END DO

      CALL cp_cfm_create(bs_env%cfm_work_mo, fm_struct)
      CALL cp_cfm_create(bs_env%cfm_work_mo_2, fm_struct)

      CALL cp_fm_create(bs_env%fm_s_Gamma, fm_struct)
      CALL copy_dbcsr_to_fm(matrix_s(1, 1)%matrix, bs_env%fm_s_Gamma)

      DO ispin = 1, bs_env%n_spin
         CALL cp_fm_create(bs_env%fm_ks_Gamma(ispin), fm_struct)
         CALL copy_dbcsr_to_fm(matrix_ks(ispin, 1)%matrix, bs_env%fm_ks_Gamma(ispin))
         CALL cp_fm_create(bs_env%fm_mo_coeff_Gamma(ispin), fm_struct)
      END DO

      CALL cp_fm_struct_release(fm_struct)

      NULLIFY (bs_env%mat_ao_ao%matrix)
      ALLOCATE (bs_env%mat_ao_ao%matrix)
      CALL dbcsr_create(bs_env%mat_ao_ao%matrix, template=matrix_s(1, 1)%matrix, &
                        matrix_type=dbcsr_type_no_symmetry)

      ALLOCATE (bs_env%eigenval_scf(bs_env%n_ao, bs_env%nkp_bs_and_DOS, bs_env%n_spin))

      CALL timestop(handle)

   END SUBROUTINE allocate_and_fill_fm_ks_fm_s

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE eval_bandstructure_properties(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'eval_bandstructure_properties'

      CHARACTER(LEN=default_string_length)               :: gw_label, gw_soc_label
      INTEGER                                            :: handle, homo, homo_1, homo_2, &
                                                            homo_spinor, ikp, ikp_for_file, ispin, &
                                                            n_ao, n_E, nkind, nkp
      LOGICAL                                            :: is_bandstruc_kpoint, print_DOS_kpoints, &
                                                            print_ikp
      REAL(KIND=dp) :: broadening, E_CBM_at_ikp, E_max, E_max_GW, E_min, E_min_GW, E_total_window, &
         E_VBM_at_ikp, energy_step_DOS, energy_window_DOS, n_el_spinor, t1
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:) :: DOS_G0W0_SOC, DOS_GW, DOS_GW_SOC, DOS_scf, &
         DOS_scf_SOC, eigenval, eigenval_spinor, eigenval_spinor_G0W0, eigenval_spinor_GW, &
         eigenval_spinor_no_SOC
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :) :: eigenval_spinor_all_G0W0, &
         eigenval_spinor_all_gw, eigenval_spinor_all_scf, PDOS_G0W0_SOC, PDOS_GW, PDOS_GW_SOC, &
         PDOS_scf, PDOS_scf_SOC, proj_mo_on_kind
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: LDOS_GW_2d, LDOS_scf_2d, LDOS_scf_2d_SOC
      TYPE(band_edges_type) :: band_edges_G0W0, band_edges_G0W0_SOC, band_edges_GW, &
         band_edges_GW_SOC, band_edges_scf, band_edges_scf_guess, band_edges_scf_SOC
      TYPE(cp_cfm_type) :: cfm_ks_ikp, cfm_ks_ikp_spinor, cfm_mos_ikp_spinor, cfm_s_ikp, &
         cfm_s_ikp_copy, cfm_s_ikp_spinor, cfm_s_ikp_spinor_copy, cfm_SOC_ikp_spinor, &
         cfm_spinor_wf_ikp, cfm_work_ikp, cfm_work_ikp_spinor
      TYPE(cp_cfm_type), DIMENSION(2)                    :: cfm_mos_ikp

      CALL timeset(routineN, handle)

      gw_label = gw_flavour_label(bs_env)

      ! GW denotes the final result of the requested flavour.
      ! G0W0 denotes the first cycle, also retained separately during evGW0.

      n_ao = bs_env%n_ao

      energy_window_DOS = bs_env%energy_window_DOS
      energy_step_DOS = bs_env%energy_step_DOS
      broadening = bs_env%broadening_DOS

      ! if we have done GW or a full kpoint SCF, we already have the band edges
      IF (bs_env%do_gw .OR. &
          bs_env%gw_implementation == tensor_kp .OR. &
          bs_env%gw_implementation == ri_rs_kp) THEN
         band_edges_scf = bs_env%band_edges_scf
         band_edges_scf_guess = band_edges_scf
      ELSE

         IF (bs_env%n_spin == 1) THEN
            homo = bs_env%n_occ(1)
            band_edges_scf_guess%VBM = bs_env%eigenval_scf_Gamma(homo, 1)
            band_edges_scf_guess%CBM = bs_env%eigenval_scf_Gamma(homo + 1, 1)
         ELSE
            homo_1 = bs_env%n_occ(1)
            homo_2 = bs_env%n_occ(2)
            band_edges_scf_guess%VBM = MAX(bs_env%eigenval_scf_Gamma(homo_1, 1), &
                                           bs_env%eigenval_scf_Gamma(homo_2, 2))
            band_edges_scf_guess%CBM = MIN(bs_env%eigenval_scf_Gamma(homo_1 + 1, 1), &
                                           bs_env%eigenval_scf_Gamma(homo_2 + 1, 2))
         END IF

         ! initialization
         band_edges_scf%VBM = -1000.0_dp
         band_edges_scf%CBM = 1000.0_dp
         band_edges_scf%DBG = 1000.0_dp
      END IF

      ! centre of the SOC energy window: mid-gap of the alpha and beta levels together
      bs_env%e_mid_gap_alpha_beta = 0.5_dp*(band_edges_scf_guess%VBM + band_edges_scf_guess%CBM)

      E_min = band_edges_scf_guess%VBM - 0.5_dp*energy_window_DOS
      E_max = band_edges_scf_guess%CBM + 0.5_dp*energy_window_DOS

      IF (bs_env%do_gw) THEN
         band_edges_GW = bs_env%band_edges_GW
         E_min_GW = band_edges_GW%VBM - 0.5_dp*energy_window_DOS
         E_max_GW = band_edges_GW%CBM + 0.5_dp*energy_window_DOS
         E_min = MIN(E_min, E_min_GW)
         E_max = MAX(E_max, E_max_GW)
         IF (bs_env%gw_flavour == evGW0 .AND. bs_env%do_soc) THEN
            CALL get_VBM_CBM_bandgaps(band_edges_G0W0, bs_env%eigenval_G0W0, bs_env)
            E_min = MIN(E_min, band_edges_G0W0%VBM - 0.5_dp*energy_window_DOS)
            E_max = MAX(E_max, band_edges_G0W0%CBM + 0.5_dp*energy_window_DOS)
         END IF
      END IF

      E_total_window = E_max - E_min

      n_E = INT(E_total_window/energy_step_DOS)

      CALL get_qs_env(qs_env, nkind=nkind)

      ALLOCATE (proj_mo_on_kind(n_ao, nkind))
      proj_mo_on_kind(:, :) = 0.0_dp

      ALLOCATE (eigenval(n_ao))
      ALLOCATE (eigenval_spinor(2*n_ao))
      ALLOCATE (eigenval_spinor_no_SOC(2*n_ao))
      ALLOCATE (eigenval_spinor_GW(2*n_ao))
      IF (bs_env%do_soc .AND. bs_env%do_gw .AND. bs_env%gw_flavour == evGW0) THEN
         ALLOCATE (eigenval_spinor_G0W0(2*n_ao))
      END IF

      ! collect the SOC spinor eigenvalues of every DOS k-point (band-structure-path
      ! k-points are included but carry wkp=0, see get_fermi_level_1c) to later obtain
      ! the SCF+SOC (and, if requested, GW+SOC) Fermi level from get_fermi_level_1c
      IF (bs_env%do_soc) THEN
         ALLOCATE (eigenval_spinor_all_scf(2*n_ao, bs_env%nkp_bs_and_DOS))
         IF (bs_env%do_gw) THEN
            ALLOCATE (eigenval_spinor_all_gw(2*n_ao, bs_env%nkp_bs_and_DOS))
            IF (bs_env%gw_flavour == evGW0) THEN
               ALLOCATE (eigenval_spinor_all_G0W0(2*n_ao, bs_env%nkp_bs_and_DOS))
            END IF
         END IF
      END IF

      IF (bs_env%do_dos_pdos) THEN

         ALLOCATE (DOS_scf(n_E))
         DOS_scf(:) = 0.0_dp
         ALLOCATE (PDOS_scf(n_E, nkind))
         PDOS_scf(:, :) = 0.0_dp

         IF (bs_env%do_soc) THEN

            ALLOCATE (DOS_scf_SOC(n_E))
            DOS_scf_SOC(:) = 0.0_dp
            ALLOCATE (PDOS_scf_SOC(n_E, nkind))
            PDOS_scf_SOC(:, :) = 0.0_dp

         END IF

         IF (bs_env%do_gw) THEN

            ALLOCATE (DOS_GW(n_E))
            DOS_GW(:) = 0.0_dp
            ALLOCATE (PDOS_GW(n_E, nkind))
            PDOS_GW(:, :) = 0.0_dp

            IF (bs_env%do_soc) THEN

               ALLOCATE (DOS_GW_SOC(n_E))
               DOS_GW_SOC(:) = 0.0_dp
               ALLOCATE (PDOS_GW_SOC(n_E, nkind))
               PDOS_GW_SOC(:, :) = 0.0_dp
               IF (bs_env%gw_flavour == evGW0) THEN
                  ALLOCATE (DOS_G0W0_SOC(n_E), PDOS_G0W0_SOC(n_E, nkind))
                  DOS_G0W0_SOC = 0.0_dp
                  PDOS_G0W0_SOC = 0.0_dp
               END IF

            END IF
         END IF
      END IF

      CALL cp_cfm_create(cfm_mos_ikp(1), bs_env%fm_ks_Gamma(1)%matrix_struct)
      CALL cp_cfm_create(cfm_mos_ikp(2), bs_env%fm_ks_Gamma(1)%matrix_struct)
      CALL cp_cfm_create(cfm_work_ikp, bs_env%fm_ks_Gamma(1)%matrix_struct)
      CALL cp_cfm_create(cfm_s_ikp_copy, bs_env%fm_ks_Gamma(1)%matrix_struct)

      IF (bs_env%do_soc) THEN

         CALL cp_cfm_create(cfm_mos_ikp_spinor, bs_env%cfm_SOC_spinor_ao(1)%matrix_struct)
         CALL cp_cfm_create(cfm_work_ikp_spinor, bs_env%cfm_SOC_spinor_ao(1)%matrix_struct)
         CALL cp_cfm_create(cfm_s_ikp_spinor_copy, bs_env%cfm_SOC_spinor_ao(1)%matrix_struct)
         CALL cp_cfm_create(cfm_ks_ikp_spinor, bs_env%cfm_SOC_spinor_ao(1)%matrix_struct)
         CALL cp_cfm_create(cfm_SOC_ikp_spinor, bs_env%cfm_SOC_spinor_ao(1)%matrix_struct)
         CALL cp_cfm_create(cfm_s_ikp_spinor, bs_env%cfm_SOC_spinor_ao(1)%matrix_struct)
         CALL cp_cfm_create(cfm_spinor_wf_ikp, bs_env%cfm_SOC_spinor_ao(1)%matrix_struct)

         homo_spinor = bs_env%n_occ(1) + bs_env%n_occ(bs_env%n_spin)

         SELECT CASE (bs_env%n_spin)
         CASE (1)
            n_el_spinor = REAL(bs_env%n_electron(1), KIND=dp)
         CASE (2)
            n_el_spinor = REAL(bs_env%n_electron(1) + bs_env%n_electron(2), KIND=dp)
         END SELECT

         ! The SOC band edges are pure accumulators (running MAX/MIN over k-points), so
         ! they must start from sentinels. Seeding them from bs_env%band_edges_scf was
         ! wrong: for DFT-only large-cell runs that field is never set and keeps its
         ! default -1 Ha, so MIN(CBM, ...) stayed at -27.211 eV for the whole run.
         ! SOC_ev_truncate_mos no longer reads these values to place its window (it uses
         ! the k-local non-SOC HOMO/LUMO), so no seed is needed.
         band_edges_scf_SOC%VBM = -1000.0_dp
         band_edges_scf_SOC%CBM = 1000.0_dp
         band_edges_scf_SOC%DBG = 1000.0_dp

         IF (bs_env%do_gw) THEN
            band_edges_GW_SOC%VBM = -1000.0_dp
            band_edges_GW_SOC%CBM = 1000.0_dp
            band_edges_GW_SOC%DBG = 1000.0_dp
            IF (bs_env%gw_flavour == evGW0) THEN
               band_edges_G0W0_SOC%VBM = -1000.0_dp
               band_edges_G0W0_SOC%CBM = 1000.0_dp
               band_edges_G0W0_SOC%DBG = 1000.0_dp
            END IF
         END IF

         IF (bs_env%unit_nr > 0) THEN
            WRITE (bs_env%unit_nr, '(A)') ''
            IF (bs_env%soc_window_occ > 0.0_dp) THEN
               WRITE (bs_env%unit_nr, '(T2,A,T71,F10.2)') 'SOC requested, SOC energy window occ (eV):', &
                  bs_env%soc_window_occ*evolt
            ELSE
               WRITE (bs_env%unit_nr, '(T2,A,T71,A10)') 'SOC requested, SOC energy window occ (eV):', &
                  ' no window'
            END IF
            IF (bs_env%soc_window_virt > 0.0_dp) THEN
               WRITE (bs_env%unit_nr, '(T2,A,T71,F10.2)') 'SOC requested, SOC energy window virt (eV):', &
                  bs_env%soc_window_virt*evolt
            ELSE
               WRITE (bs_env%unit_nr, '(T2,A,T71,A10)') 'SOC requested, SOC energy window virt (eV):', &
                  ' no window'
            END IF
            IF (bs_env%soc_window_occ > 0.0_dp .OR. bs_env%soc_window_virt > 0.0_dp) THEN
               WRITE (bs_env%unit_nr, '(T2,A,T71,F10.2)') 'SOC requested, SOC window smearing (eV):', &
                  bs_env%soc_window_smearing*evolt
            END IF
            IF (bs_env%soc_diag_occ > 0.0_dp .OR. bs_env%soc_diag_virt > 0.0_dp) THEN
               IF (bs_env%soc_diag_occ > 0.0_dp) THEN
                  WRITE (bs_env%unit_nr, '(T2,A,T71,F10.3)') &
                     'SOC diagonalization truncated, SOC_DIAG_OCC below E_HOMO(k) (eV):', &
                     bs_env%soc_diag_occ*evolt
               ELSE
                  WRITE (bs_env%unit_nr, '(T2,A,T71,A10)') &
                     'SOC diagonalization truncated, SOC_DIAG_OCC below E_HOMO(k) (eV):', '       all'
               END IF
               IF (bs_env%soc_diag_virt > 0.0_dp) THEN
                  WRITE (bs_env%unit_nr, '(T2,A,T71,F10.3)') &
                     'SOC diagonalization truncated, SOC_DIAG_VIRT above E_LUMO(k) (eV):', &
                     bs_env%soc_diag_virt*evolt
               ELSE
                  WRITE (bs_env%unit_nr, '(T2,A,T71,A10)') &
                     'SOC diagonalization truncated, SOC_DIAG_VIRT above E_LUMO(k) (eV):', '       all'
               END IF
            ELSE
               WRITE (bs_env%unit_nr, '(T2,A,T71,A10)') &
                  'SOC diagonalization truncated (SOC_DIAG_OCC/VIRT):', '        no'
            END IF
         END IF
      END IF

      IF (bs_env%do_ldos) THEN
         CPASSERT(bs_env%int_ldos_xyz == int_ldos_z)
      END IF

      IF (bs_env%gw_implementation == tensor_kp .OR. &
          bs_env%gw_implementation == ri_rs_kp) THEN
         CALL cp_cfm_create(cfm_ks_ikp, bs_env%cfm_ks_kp(1, 1)%matrix_struct)
         CALL cp_cfm_create(cfm_s_ikp, bs_env%cfm_ks_kp(1, 1)%matrix_struct)
      END IF

      DO ikp = 1, bs_env%nkp_bs_and_DOS

         t1 = m_walltime()

         E_VBM_at_ikp = -1000.0_dp
         E_CBM_at_ikp = 1000.0_dp

         DO ispin = 1, bs_env%n_spin

            SELECT CASE (bs_env%gw_implementation)
            CASE (tensor_Gamma, tensor_Gamma_static_cohsex, ri_rs_Gamma, &
                  ri_rs_Gamma_static_cohsex, ri_rs_non_periodic, ri_rs_non_periodic_static_cohsex)

               ! 1. get H^KS_µν(k_i) from H^KS_µν(k=0)
               CALL cfm_ikp_from_fm_Gamma(cfm_ks_ikp, bs_env%fm_ks_Gamma(ispin), &
                                          ikp, qs_env, bs_env%kpoints_DOS, "ORB")

               ! 2. get S_µν(k_i) from S_µν(k=0)
               CALL cfm_ikp_from_fm_Gamma(cfm_s_ikp, bs_env%fm_s_Gamma, &
                                          ikp, qs_env, bs_env%kpoints_DOS, "ORB")
               CALL cp_cfm_to_cfm(cfm_s_ikp, cfm_s_ikp_copy)

               ! 3. Diagonalize (Roothaan-Hall): H_KS(k_i)*C(k_i) = S(k_i)*C(k_i)*ϵ(k_i)
               CALL cp_cfm_geeig(cfm_ks_ikp, cfm_s_ikp_copy, cfm_mos_ikp(ispin), &
                                 eigenval, cfm_work_ikp)

               bs_env%eigenval_scf(:, ikp, ispin) = eigenval(:)

            CASE (tensor_kp, ri_rs_kp)

               ! 1. get H^KS_µν(k_i)
               CALL cp_cfm_to_cfm(bs_env%cfm_ks_kp(ikp, ispin), cfm_ks_ikp)

               ! 2. get S_µν(k_i)
               CALL cp_cfm_to_cfm(bs_env%cfm_s_kp(ikp), cfm_s_ikp)

               ! 3. get C_µn(k_i) and ϵ_n(k_i)
               CALL cp_cfm_to_cfm(bs_env%cfm_mo_coeff_kp(ikp, ispin), cfm_mos_ikp(ispin))
               eigenval(:) = bs_env%eigenval_scf(:, ikp, ispin)

            END SELECT

            IF (bs_env%do_gw) CALL write_DFT_eigenvalues(eigenval, ikp, ispin, bs_env)

            ! 4. Projection p_nk^A of MO ψ_nk(r) on atom type A (inspired by Mulliken charge)
            !    p_nk^A = sum_µ^A,ν C*_µ^A,n(k) S_µ^A,ν(k) C_ν,n(k)
            CALL compute_proj_mo_on_kind(proj_mo_on_kind, qs_env, cfm_mos_ikp(ispin), cfm_s_ikp)

            ! 5. DOS and PDOS
            IF (bs_env%do_dos_pdos) THEN
               CALL add_to_DOS_PDOS(DOS_scf, PDOS_scf, eigenval, ikp, bs_env, n_E, E_min, &
                                    proj_mo_on_kind)

               IF (bs_env%do_gw) THEN
                  CALL add_to_DOS_PDOS(DOS_GW, PDOS_GW, bs_env%eigenval_GW(:, ikp, ispin), &
                                       ikp, bs_env, n_E, E_min, proj_mo_on_kind)
               END IF
            END IF

            IF (bs_env%do_ldos) THEN
               CALL add_to_LDOS_2d(LDOS_scf_2d, qs_env, ikp, bs_env, cfm_mos_ikp(ispin), &
                                   eigenval(:), band_edges_scf_guess)

               IF (bs_env%do_gw) THEN
                  CALL add_to_LDOS_2d(LDOS_GW_2d, qs_env, ikp, bs_env, cfm_mos_ikp(ispin), &
                                      bs_env%eigenval_GW(:, ikp, ispin), band_edges_GW)
               END IF

            END IF

            homo = bs_env%n_occ(ispin)

            E_VBM_at_ikp = MAX(E_VBM_at_ikp, eigenval(homo))
            E_CBM_at_ikp = MIN(E_CBM_at_ikp, eigenval(homo + 1))

         END DO ! spin

         ! direct gap: lowest empty minus highest occupied level of both spin channels at the same k
         band_edges_scf%VBM = MAX(band_edges_scf%VBM, E_VBM_at_ikp)
         band_edges_scf%CBM = MIN(band_edges_scf%CBM, E_CBM_at_ikp)
         band_edges_scf%DBG = MIN(band_edges_scf%DBG, E_CBM_at_ikp - E_VBM_at_ikp)

         ! now the same with spin-orbit coupling
         IF (bs_env%do_soc) THEN

            ! only print eigenvalues of DOS k-points in case no bandstructure path has been given
            print_DOS_kpoints = (bs_env%nkp_only_bs <= 0)
            ! in kpoints_DOS, the last nkp_only_bs are bandstructure k-points
            is_bandstruc_kpoint = (ikp > bs_env%nkp_only_DOS)
            print_ikp = print_DOS_kpoints .OR. is_bandstruc_kpoint

            IF (print_DOS_kpoints) THEN
               nkp = bs_env%nkp_only_DOS
               ikp_for_file = ikp
            ELSE
               nkp = bs_env%nkp_only_bs
               ikp_for_file = ikp - bs_env%nkp_only_DOS
            END IF

            ! compute DFT+SOC eigenvalues; based on these, compute band edges, DOS and LDOS
            CALL SOC_ev(bs_env, qs_env, ikp, bs_env%eigenval_scf, &
                        E_min, cfm_mos_ikp, DOS_scf_SOC, PDOS_scf_SOC, &
                        band_edges_scf_SOC, eigenval_spinor, cfm_spinor_wf_ikp)
            eigenval_spinor_all_scf(:, ikp) = eigenval_spinor
            IF (.NOT. bs_env%do_gw .AND. print_ikp) THEN
               CALL write_SOC_eigenvalues(eigenval_spinor, ikp_for_file, ikp, bs_env)
            ELSE IF (bs_env%do_gw .AND. print_ikp) THEN
               CALL write_SOC_eigenvalues(eigenval_spinor, ikp_for_file, ikp, bs_env, &
                                          file_name='bandstructure_DFT_plus_SOC')
            END IF

            ! spin texture of the DFT+SOC states (before cfm_spinor_wf_ikp is overwritten by GW+SOC)
            IF (bs_env%do_spin_texture .AND. print_ikp) THEN
               CALL compute_and_write_spin_texture(qs_env, bs_env, cfm_spinor_wf_ikp, cfm_s_ikp, &
                                                   eigenval_spinor, ikp_for_file, ikp)
            END IF

            IF (bs_env%do_ldos) THEN
               CALL add_to_LDOS_2d(LDOS_scf_2d_SOC, qs_env, ikp, bs_env, cfm_spinor_wf_ikp, &
                                   eigenval_spinor, band_edges_scf_guess, .TRUE., cfm_work_ikp)
            END IF

            IF (bs_env%do_gw) THEN

               IF (bs_env%gw_flavour == evGW0) THEN
                  CALL SOC_ev(bs_env, qs_env, ikp, bs_env%eigenval_G0W0, &
                              E_min, cfm_mos_ikp, DOS_G0W0_SOC, PDOS_G0W0_SOC, &
                              band_edges_G0W0_SOC, eigenval_spinor_G0W0, cfm_spinor_wf_ikp)
                  eigenval_spinor_all_G0W0(:, ikp) = eigenval_spinor_G0W0
                  IF (print_ikp) THEN
                     CALL write_SOC_eigenvalues(eigenval_spinor, ikp_for_file, ikp, bs_env, &
                                                eigenval_spinor_G0W0, &
                                                file_name='bandstructure_G0W0_first_cycle_plus_SOC')
                  END IF
               END IF

               ! Compute final GW+SOC eigenvalues, band edges, DOS and LDOS.
               CALL SOC_ev(bs_env, qs_env, ikp, bs_env%eigenval_GW, &
                           E_min, cfm_mos_ikp, DOS_GW_SOC, PDOS_GW_SOC, &
                           band_edges_GW_SOC, eigenval_spinor_GW, cfm_spinor_wf_ikp)
               eigenval_spinor_all_gw(:, ikp) = eigenval_spinor_GW
               IF (print_ikp) THEN
                  ! Write SCF+SOC and final GW+SOC eigenvalues.
                  CALL write_SOC_eigenvalues(eigenval_spinor, ikp_for_file, ikp, bs_env, &
                                             eigenval_spinor_GW)
               END IF

            END IF ! do_gw

         END IF ! do_soc

         IF (bs_env%unit_nr > 0) THEN
            IF (m_walltime() - t1 > 20.0_dp) THEN
               WRITE (bs_env%unit_nr, '(T2,A,T43,I5,A,I3,A,F7.1,A)') &
                  'Compute DOS, LDOS for k-point ', ikp, ' /', bs_env%nkp_bs_and_DOS, &
                  ',    Execution time', m_walltime() - t1, ' s'
            END IF
         END IF

      END DO ! ikp_DOS

      band_edges_scf%IDBG = band_edges_scf%CBM - band_edges_scf%VBM

      SELECT CASE (bs_env%n_spin)
      CASE (1)
         CALL get_fermi_level_1c(bs_env, bs_env%eigenval_scf(:, :, 1), &
                                 REAL(bs_env%n_electron(1), KIND=dp), &
                                 bs_env%spin_degeneracy, band_edges_scf%VBM, &
                                 band_edges_scf%CBM, band_edges_scf%E_fermi)
      CASE (2)
         CALL get_fermi_level_2c(bs_env, bs_env%eigenval_scf(:, :, 1:2), &
                                 REAL(bs_env%n_electron(1) + bs_env%n_electron(2), KIND=dp), &
                                 band_edges_scf%VBM, band_edges_scf%CBM, band_edges_scf%E_fermi)
      END SELECT

      IF (bs_env%do_soc) THEN
         band_edges_scf_SOC%IDBG = band_edges_scf_SOC%CBM - band_edges_scf_SOC%VBM
         ! SOC merges both spins into 2*n_ao spinor states, each holding at most one
         ! electron (maxocc=1); homo_spinor = n_occ(1)+n_occ(n_spin) is the total spinor
         ! electron count, same quantity SOC_ev uses to locate the occupied/unoccupied edge
         CALL get_fermi_level_1c(bs_env, eigenval_spinor_all_scf, &
                                 n_el_spinor, 1.0_dp, &
                                 band_edges_scf_SOC%VBM, band_edges_scf_SOC%CBM, band_edges_scf_SOC%E_fermi)

         IF (bs_env%do_gw) THEN
            band_edges_GW_SOC%IDBG = band_edges_GW_SOC%CBM - band_edges_GW_SOC%VBM
            CALL get_fermi_level_1c(bs_env, eigenval_spinor_all_gw, &
                                    n_el_spinor, 1.0_dp, &
                                    band_edges_GW_SOC%VBM, band_edges_GW_SOC%CBM, band_edges_GW_SOC%E_fermi)
            IF (bs_env%gw_flavour == evGW0) THEN
               band_edges_G0W0_SOC%IDBG = band_edges_G0W0_SOC%CBM - band_edges_G0W0_SOC%VBM
               CALL get_fermi_level_1c(bs_env, eigenval_spinor_all_G0W0, &
                                       n_el_spinor, 1.0_dp, band_edges_G0W0_SOC%VBM, &
                                       band_edges_G0W0_SOC%CBM, band_edges_G0W0_SOC%E_fermi)
            END IF

         END IF
      END IF

      CALL write_band_edges(band_edges_scf, "SCF", bs_env, bs_env%eigenval_scf)
      IF (bs_env%do_dos_pdos) THEN
         CALL write_dos_pdos(DOS_scf, PDOS_scf, bs_env, qs_env, "SCF", E_min, band_edges_scf%VBM)
      END IF
      IF (bs_env%do_ldos) THEN
         CALL print_LDOS_main(LDOS_scf_2d, bs_env, band_edges_scf, "SCF")
      END IF

      IF (bs_env%do_soc) THEN
         CALL write_band_edges(band_edges_scf_SOC, "SCF+SOC", bs_env)
         IF (bs_env%do_dos_pdos) THEN
            CALL write_dos_pdos(DOS_scf_SOC, PDOS_scf_SOC, bs_env, qs_env, "SCF_SOC", &
                                E_min, band_edges_scf_SOC%VBM)
         END IF
         IF (bs_env%do_ldos) THEN
            ! argument band_edges_scf is actually correct because the non-SOC band edges
            ! have been used as reference in add_to_LDOS_2d
            CALL print_LDOS_main(LDOS_scf_2d_SOC, bs_env, band_edges_scf, &
                                 "SCF_SOC")
         END IF
      END IF

      ! the printed band edges carry the GW flavour that was actually run; the labels handed to
      ! write_dos_pdos / print_LDOS_main below become file names and stay as they are
      gw_soc_label = TRIM(gw_label)//"+SOC"

      IF (bs_env%do_gw) THEN
         CALL write_band_edges(band_edges_GW, TRIM(gw_label), bs_env, bs_env%eigenval_GW)
         CALL write_band_edges(bs_env%band_edges_HF, "Hartree-Fock with SCF orbitals", bs_env, &
                               bs_env%eigenval_HF)
         IF (bs_env%do_dos_pdos) THEN
            CALL write_dos_pdos(DOS_GW, PDOS_GW, bs_env, qs_env, "G0W0", E_min, &
                                band_edges_GW%VBM)
         END IF
         IF (bs_env%do_ldos) THEN
            CALL print_LDOS_main(LDOS_GW_2d, bs_env, band_edges_GW, "G0W0")
         END IF
      END IF

      IF (bs_env%do_soc .AND. bs_env%do_gw) THEN
         IF (bs_env%gw_flavour == evGW0) THEN
            CALL write_band_edges(band_edges_G0W0_SOC, 'G0W0+SOC', bs_env)
            IF (bs_env%do_dos_pdos) THEN
               CALL write_dos_pdos(DOS_G0W0_SOC, PDOS_G0W0_SOC, bs_env, qs_env, &
                                   'G0W0_SOC', E_min, band_edges_G0W0_SOC%VBM)
            END IF
         END IF
         CALL write_band_edges(band_edges_GW_SOC, TRIM(gw_soc_label), bs_env)
         IF (bs_env%do_dos_pdos) THEN
            CALL write_dos_pdos(DOS_GW_SOC, PDOS_GW_SOC, bs_env, qs_env, &
                                TRIM(gw_label)//"_SOC", E_min, &
                                band_edges_GW_SOC%VBM)
         END IF
      END IF

      CALL cp_cfm_release(cfm_s_ikp)
      CALL cp_cfm_release(cfm_ks_ikp)
      CALL cp_cfm_release(cfm_mos_ikp(1))
      CALL cp_cfm_release(cfm_mos_ikp(2))
      CALL cp_cfm_release(cfm_work_ikp)
      CALL cp_cfm_release(cfm_s_ikp_copy)

      CALL cp_cfm_release(cfm_s_ikp_spinor)
      CALL cp_cfm_release(cfm_ks_ikp_spinor)
      CALL cp_cfm_release(cfm_SOC_ikp_spinor)
      CALL cp_cfm_release(cfm_mos_ikp_spinor)
      CALL cp_cfm_release(cfm_work_ikp_spinor)
      CALL cp_cfm_release(cfm_s_ikp_spinor_copy)
      CALL cp_cfm_release(cfm_spinor_wf_ikp)

      CALL timestop(handle)

   END SUBROUTINE eval_bandstructure_properties

! **************************************************************************************************
!> \brief ...
!> \param LDOS_2d ...
!> \param bs_env ...
!> \param band_edges ...
!> \param scf_gw_soc ...
! **************************************************************************************************
   SUBROUTINE print_LDOS_main(LDOS_2d, bs_env, band_edges, scf_gw_soc)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: LDOS_2d
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(band_edges_type)                              :: band_edges
      CHARACTER(LEN=*)                                   :: scf_gw_soc

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'print_LDOS_main'

      INTEGER :: handle, i_x, i_x_bin, i_x_end, i_x_end_bin, i_x_end_glob, i_x_start, &
         i_x_start_bin, i_x_start_glob, i_y, i_y_bin, i_y_end, i_y_end_bin, i_y_end_glob, &
         i_y_start, i_y_start_bin, i_y_start_glob, n_E
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: n_sum_for_bins
      INTEGER, DIMENSION(2)                              :: bin_mesh
      LOGICAL                                            :: do_xy_bins
      REAL(KIND=dp)                                      :: E_min, energy_step, energy_window
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: LDOS_2d_bins

      CALL timeset(routineN, handle)

      n_E = SIZE(LDOS_2d, 3)

      energy_window = bs_env%energy_window_DOS
      energy_step = bs_env%energy_step_DOS
      E_min = band_edges%VBM - 0.5_dp*energy_window

      bin_mesh(1:2) = bs_env%bin_mesh(1:2)
      do_xy_bins = (bin_mesh(1) > 0 .AND. bin_mesh(2) > 0)

      i_x_start = LBOUND(LDOS_2d, 1)
      i_x_end = UBOUND(LDOS_2d, 1)
      i_y_start = LBOUND(LDOS_2d, 2)
      i_y_end = UBOUND(LDOS_2d, 2)

      IF (do_xy_bins) THEN
         i_x_start_bin = 1
         i_x_end_bin = bin_mesh(1)
         i_y_start_bin = 1
         i_y_end_bin = bin_mesh(2)
      ELSE
         i_x_start_bin = i_x_start
         i_x_end_bin = i_x_end
         i_y_start_bin = i_y_start
         i_y_end_bin = i_y_end
      END IF

      ALLOCATE (LDOS_2d_bins(i_x_start_bin:i_x_end_bin, i_y_start_bin:i_y_end_bin, n_E))
      LDOS_2d_bins(:, :, :) = 0.0_dp

      IF (do_xy_bins) THEN

         i_x_start_glob = i_x_start
         i_x_end_glob = i_x_end
         i_y_start_glob = i_y_start
         i_y_end_glob = i_y_end

         CALL bs_env%para_env%min(i_x_start_glob)
         CALL bs_env%para_env%max(i_x_end_glob)
         CALL bs_env%para_env%min(i_y_start_glob)
         CALL bs_env%para_env%max(i_y_end_glob)

         ALLOCATE (n_sum_for_bins(bin_mesh(1), bin_mesh(2)), SOURCE=0)

         ! transform interval [i_x_start, i_x_end] to [1, bin_mesh(1)] (and same for y)
         DO i_y = i_y_start, i_y_end
            DO i_x = i_x_start, i_x_end
               i_x_bin = bin_mesh(1)*(i_x - i_x_start_glob)/(i_x_end_glob - i_x_start_glob + 1) + 1
               i_y_bin = bin_mesh(2)*(i_y - i_y_start_glob)/(i_y_end_glob - i_y_start_glob + 1) + 1
               LDOS_2d_bins(i_x_bin, i_y_bin, :) = LDOS_2d_bins(i_x_bin, i_y_bin, :) + &
                                                   LDOS_2d(i_x, i_y, :)
               n_sum_for_bins(i_x_bin, i_y_bin) = n_sum_for_bins(i_x_bin, i_y_bin) + 1
            END DO
         END DO

         CALL bs_env%para_env%sum(LDOS_2d_bins)
         CALL bs_env%para_env%sum(n_sum_for_bins)

         ! divide by number of terms in the sum so we have the average LDOS(x,y,E)
         DO i_y_bin = 1, bin_mesh(2)
            DO i_x_bin = 1, bin_mesh(1)
               LDOS_2d_bins(i_x_bin, i_y_bin, :) = LDOS_2d_bins(i_x_bin, i_y_bin, :)/ &
                                                   REAL(n_sum_for_bins(i_x_bin, i_y_bin), KIND=dp)
            END DO
         END DO

      ELSE

         LDOS_2d_bins(:, :, :) = LDOS_2d(:, :, :)

      END IF

      IF (bin_mesh(1)*bin_mesh(2) < bs_env%n_bins_max_for_printing) THEN
         CALL print_LDOS_2d_bins(LDOS_2d_bins, bs_env, E_min, scf_gw_soc)
      ELSE
         CPWARN("The number of bins for the LDOS is too large. Decrease BIN_MESH.")
      END IF

      CALL timestop(handle)

   END SUBROUTINE print_LDOS_main

! **************************************************************************************************
!> \brief ...
!> \param LDOS_2d_bins ...
!> \param bs_env ...
!> \param E_min ...
!> \param scf_gw_soc ...
! **************************************************************************************************
   SUBROUTINE print_LDOS_2d_bins(LDOS_2d_bins, bs_env, E_min, scf_gw_soc)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: LDOS_2d_bins
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp)                                      :: E_min
      CHARACTER(LEN=*)                                   :: scf_gw_soc

      CHARACTER(LEN=*), PARAMETER :: routineN = 'print_LDOS_2d_bins'

      CHARACTER(LEN=18)                                  :: print_format
      CHARACTER(LEN=4)                                   :: print_format_1, print_format_2
      CHARACTER(LEN=default_string_length)               :: fname
      INTEGER                                            :: handle, i_E, i_x, i_x_end, i_x_start, &
                                                            i_y, i_y_end, i_y_start, iunit, n_E, &
                                                            n_x, n_y
      REAL(KIND=dp)                                      :: energy
      REAL(KIND=dp), DIMENSION(3)                        :: coord, idx

      CALL timeset(routineN, handle)

      i_x_start = LBOUND(LDOS_2d_bins, 1)
      i_x_end = UBOUND(LDOS_2d_bins, 1)
      i_y_start = LBOUND(LDOS_2d_bins, 2)
      i_y_end = UBOUND(LDOS_2d_bins, 2)
      n_E = SIZE(LDOS_2d_bins, 3)

      n_x = i_x_end - i_x_start + 1
      n_y = i_y_end - i_y_start + 1

      IF (bs_env%para_env%is_source()) THEN

         DO i_y = i_y_start, i_y_end
            DO i_x = i_x_start, i_x_end

               idx(1) = (REAL(i_x, KIND=dp) - 0.5_dp)/REAL(n_x, KIND=dp)
               idx(2) = (REAL(i_y, KIND=dp) - 0.5_dp)/REAL(n_y, KIND=dp)
               idx(3) = 0.0_dp
               coord(1:3) = MATMUL(bs_env%hmat, idx)

               CALL get_print_format(coord(1), print_format_1)
               CALL get_print_format(coord(2), print_format_2)

               print_format = "(3A,"//print_format_1//",A,"//print_format_2//",A)"

               WRITE (fname, print_format) "LDOS_", scf_gw_soc, &
                  "_at_x_", coord(1)*angstrom, '_A_and_y_', coord(2)*angstrom, '_A'

               CALL open_file(TRIM(fname), unit_number=iunit, file_status="REPLACE", &
                              file_action="WRITE")

               WRITE (iunit, "(2A)") "        Energy E (eV)    average LDOS(x,y,E) (1/(eV*Å^2), ", &
                  "integrated over z, averaged inside bin)"

               DO i_E = 1, n_E
                  energy = E_min + i_E*bs_env%energy_step_DOS
                  WRITE (iunit, "(2F17.3)") energy*evolt, &
                     LDOS_2d_bins(i_x, i_y, i_E)* &
                     bs_env%unit_ldos_int_z_inv_Ang2_eV
               END DO

               CALL close_file(iunit)

            END DO
         END DO

      END IF

      CALL timestop(handle)

   END SUBROUTINE print_LDOS_2d_bins

! **************************************************************************************************
!> \brief ...
!> \param coord ...
!> \param print_format ...
! **************************************************************************************************
   SUBROUTINE get_print_format(coord, print_format)
      REAL(KIND=dp)                                      :: coord
      CHARACTER(LEN=4)                                   :: print_format

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'get_print_format'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      IF (coord < -10000/angstrom) THEN
         print_format = "F9.2"
      ELSE IF (coord < -1000/angstrom) THEN
         print_format = "F8.2"
      ELSE IF (coord < -100/angstrom) THEN
         print_format = "F7.2"
      ELSE IF (coord < -10/angstrom) THEN
         print_format = "F6.2"
      ELSE IF (coord < -1/angstrom) THEN
         print_format = "F5.2"
      ELSE IF (coord < 10/angstrom) THEN
         print_format = "F4.2"
      ELSE IF (coord < 100/angstrom) THEN
         print_format = "F5.2"
      ELSE IF (coord < 1000/angstrom) THEN
         print_format = "F6.2"
      ELSE IF (coord < 10000/angstrom) THEN
         print_format = "F7.2"
      ELSE
         print_format = "F8.2"
      END IF

      CALL timestop(handle)

   END SUBROUTINE get_print_format

! **************************************************************************************************
!> \brief ...
!> \param bs_env ...
!> \param qs_env ...
!> \param ikp ...
!> \param eigenval_no_SOC non-SOC band energies (n_ao, n_kpoints, n_spin)
!> \param E_min ...
!> \param cfm_mos_ikp ...
!> \param DOS ...
!> \param PDOS ...
!> \param band_edges ...
!> \param eigenval_spinor ...
!> \param cfm_spinor_wf_ikp ...
! **************************************************************************************************
   SUBROUTINE SOC_ev(bs_env, qs_env, ikp, eigenval_no_SOC, E_min, cfm_mos_ikp, &
                     DOS, PDOS, band_edges, eigenval_spinor, cfm_spinor_wf_ikp)

      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      INTEGER                                            :: ikp
      REAL(KIND=dp), DIMENSION(:, :, :)                  :: eigenval_no_SOC
      REAL(KIND=dp)                                      :: E_min
      TYPE(cp_cfm_type), DIMENSION(2)                    :: cfm_mos_ikp
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: DOS
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: PDOS
      TYPE(band_edges_type)                              :: band_edges
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eigenval_spinor
      TYPE(cp_cfm_type)                                  :: cfm_spinor_wf_ikp

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'SOC_ev'

      INTEGER                                            :: handle
      LOGICAL                                            :: do_truncate

      CALL timeset(routineN, handle)

      !for the window truncation part
      do_truncate = (bs_env%soc_diag_occ > 0.0_dp .OR. bs_env%soc_diag_virt > 0.0_dp)

      IF (do_truncate) THEN
         CALL SOC_ev_truncate_mos(bs_env, qs_env, ikp, eigenval_no_SOC, cfm_mos_ikp, &
                                  band_edges, eigenval_spinor, cfm_spinor_wf_ikp)
      ELSE
         CALL SOC_ev_all_mos(bs_env, qs_env, ikp, eigenval_no_SOC, E_min, cfm_mos_ikp, &
                             DOS, PDOS, band_edges, eigenval_spinor, cfm_spinor_wf_ikp)
      END IF

      CALL timestop(handle)

   END SUBROUTINE SOC_ev

! **************************************************************************************************
!> \brief SOC second-variational diagonalization over the full 2*n_ao spinor space (no truncation
!>        window) -- the SOC_DIAG_OCC/VIRT-truncated path lives in SOC_ev_truncate_mos.
!> \param bs_env ...
!> \param qs_env ...
!> \param ikp ...
!> \param eigenval_no_SOC non-SOC band energies (n_ao, n_kpoints, n_spin)
!> \param E_min ...
!> \param cfm_mos_ikp ...
!> \param DOS ...
!> \param PDOS ...
!> \param band_edges ...
!> \param eigenval_spinor ...
!> \param cfm_spinor_wf_ikp ...
! **************************************************************************************************
   SUBROUTINE SOC_ev_all_mos(bs_env, qs_env, ikp, eigenval_no_SOC, E_min, cfm_mos_ikp, &
                             DOS, PDOS, band_edges, eigenval_spinor, cfm_spinor_wf_ikp)

      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      INTEGER                                            :: ikp
      REAL(KIND=dp), DIMENSION(:, :, :)                  :: eigenval_no_SOC
      REAL(KIND=dp)                                      :: E_min
      TYPE(cp_cfm_type), DIMENSION(2)                    :: cfm_mos_ikp
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: DOS
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: PDOS
      TYPE(band_edges_type)                              :: band_edges
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eigenval_spinor
      TYPE(cp_cfm_type)                                  :: cfm_spinor_wf_ikp

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'SOC_ev_all_mos'

      INTEGER                                            :: handle, homo_spinor, i_state, n_ao, n_E, &
                                                            nkind
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eigenval_spinor_no_SOC
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: proj_mo_on_kind_spinor
      TYPE(cp_cfm_type)                                  :: cfm_eigenvec_ikp_spinor, &
                                                            cfm_ks_ikp_spinor, cfm_mos_ikp_spinor, &
                                                            cfm_SOC_ikp_spinor, cfm_work_ikp_spinor

      CALL timeset(routineN, handle)

      n_ao = bs_env%n_ao
      homo_spinor = bs_env%n_occ(1) + bs_env%n_occ(bs_env%n_spin)
      CALL get_qs_env(qs_env, nkind=nkind)

      CALL cp_cfm_create(cfm_ks_ikp_spinor, bs_env%cfm_SOC_spinor_ao(1)%matrix_struct)
      CALL cp_cfm_create(cfm_SOC_ikp_spinor, bs_env%cfm_SOC_spinor_ao(1)%matrix_struct)
      CALL cp_cfm_create(cfm_mos_ikp_spinor, bs_env%cfm_SOC_spinor_ao(1)%matrix_struct)
      CALL cp_cfm_create(cfm_work_ikp_spinor, bs_env%cfm_SOC_spinor_ao(1)%matrix_struct)
      CALL cp_cfm_create(cfm_eigenvec_ikp_spinor, bs_env%cfm_SOC_spinor_ao(1)%matrix_struct)

      ALLOCATE (eigenval_spinor_no_SOC(2*n_ao))
      ALLOCATE (proj_mo_on_kind_spinor(2*n_ao, nkind))
      ! PDOS not yet implemented -> projection is just zero -> PDOS is zero
      proj_mo_on_kind_spinor(:, :) = 0.0_dp

      ! 1. get V^SOC_µν,σσ'(k_i)
      SELECT CASE (bs_env%gw_implementation)
      CASE (tensor_Gamma, tensor_Gamma_static_cohsex, ri_rs_Gamma, &
            ri_rs_Gamma_static_cohsex, ri_rs_non_periodic, ri_rs_non_periodic_static_cohsex)

         ! 1. get V^SOC_µν,σσ'(k_i) from V^SOC_µν,σσ'(k=0)
         CALL cfm_ikp_from_cfm_spinor_Gamma(cfm_SOC_ikp_spinor, &
                                            bs_env%cfm_SOC_spinor_ao(1), &
                                            bs_env%fm_s_Gamma%matrix_struct, &
                                            ikp, qs_env, bs_env%kpoints_DOS, "ORB")

      CASE (tensor_kp, ri_rs_kp)

         ! 1. V^SOC_µν,σσ'(k_i) already there
         CALL cp_cfm_to_cfm(bs_env%cfm_SOC_spinor_ao(ikp), cfm_SOC_ikp_spinor)

      END SELECT

      ! 2. V^SOC_nn',σσ'(k_i) = sum_µν C^*_µn,σ(k_i) V^SOC_µν,σσ'(k_i) C_νn'(k_i),
      !    C_µn,σ(k_i): MO coefficiencts from diagonalizing KS-matrix h^KS_nn',σσ'(k_i)

      ! 2.1 build matrix C_µn,σ(k_i)
      CALL cp_cfm_set_all(cfm_mos_ikp_spinor, z_zero)
      CALL add_cfm_submat(cfm_mos_ikp_spinor, cfm_mos_ikp(1), 1, 1)
      CALL add_cfm_submat(cfm_mos_ikp_spinor, cfm_mos_ikp(bs_env%n_spin), n_ao + 1, n_ao + 1)

      ! 2.2 work_nν,σσ' = sum_µ C^*_µn,σ(k_i) V^SOC_µν,σσ'(k_i)
      CALL parallel_gemm('C', 'N', 2*n_ao, 2*n_ao, 2*n_ao, z_one, &
                         cfm_mos_ikp_spinor, cfm_SOC_ikp_spinor, &
                         z_zero, cfm_work_ikp_spinor)

      ! 2.3 V^SOC_nn',σσ'(k_i) = sum_ν work_nν,σσ' C_νn'(k_i)
      CALL parallel_gemm('N', 'N', 2*n_ao, 2*n_ao, 2*n_ao, z_one, &
                         cfm_work_ikp_spinor, cfm_mos_ikp_spinor, &
                         z_zero, cfm_ks_ikp_spinor)

      ! 3. remove SOC from empty levels high above the Fermi level (otherwise, numerical
      !    problems arise because energetically very high unbound states couple to the
      !    states around the Fermi level)
      eigenval_spinor_no_SOC(1:n_ao) = eigenval_no_SOC(1:n_ao, ikp, 1)
      eigenval_spinor_no_SOC(n_ao + 1:) = eigenval_no_SOC(1:n_ao, ikp, bs_env%n_spin)
      IF (bs_env%soc_window_occ > 0.0_dp .OR. bs_env%soc_window_virt > 0.0_dp) THEN
         CALL remove_soc_from_high_empty_levels(cfm_ks_ikp_spinor, &
                                                bs_env%soc_window_virt, &
                                                bs_env%soc_window_smearing, &
                                                eigenval_spinor_no_SOC, &
                                                bs_env%e_mid_gap_alpha_beta)

      END IF

      ! 4. h^G0W0+SOC_nn',σσ'(k_i) = ε_nσ^G0W0(k_i) δ_nn' δ_σσ' + V^SOC_nn',σσ'(k_i)
      CALL cfm_add_on_diag(cfm_ks_ikp_spinor, eigenval_spinor_no_SOC)

      ! 5. diagonalize h^G0W0+SOC_nn',σσ'(k_i) to get eigenvalues
      CALL cp_cfm_heevd(cfm_ks_ikp_spinor, cfm_eigenvec_ikp_spinor, eigenval_spinor)

      ! 6. DOS from spinors, no PDOS
      IF (bs_env%do_dos_pdos) THEN
         n_E = SIZE(DOS)
         CALL add_to_DOS_PDOS(DOS, PDOS, eigenval_spinor, &
                              ikp, bs_env, n_E, E_min, proj_mo_on_kind_spinor)
      END IF

      ! 7. valence band max. (VBM), conduction band min. (CBM) and direct bandgap (DBG)
      band_edges%VBM = MAX(band_edges%VBM, eigenval_spinor(homo_spinor))
      band_edges%CBM = MIN(band_edges%CBM, eigenval_spinor(homo_spinor + 1))
      band_edges%DBG = MIN(band_edges%DBG, eigenval_spinor(homo_spinor + 1) &
                           - eigenval_spinor(homo_spinor))

      ! Only LDOS and the spin texture consume the AO spinor wavefunctions.
      CALL cp_cfm_set_all(cfm_spinor_wf_ikp, z_zero)
      IF (bs_env%do_ldos .OR. bs_env%do_spin_texture) THEN
         CALL parallel_gemm('N', 'N', 2*n_ao, 2*n_ao, 2*n_ao, z_one, &
                            cfm_mos_ikp_spinor, cfm_eigenvec_ikp_spinor, &
                            z_zero, cfm_spinor_wf_ikp)
      END IF
      IF (bs_env%do_spin_texture) THEN
         IF (ALLOCATED(bs_env%soc_wf_state_index)) DEALLOCATE (bs_env%soc_wf_state_index)
         ALLOCATE (bs_env%soc_wf_state_index(2*n_ao))
         DO i_state = 1, 2*n_ao
            bs_env%soc_wf_state_index(i_state) = i_state
         END DO
      END IF

      CALL cp_cfm_release(cfm_ks_ikp_spinor)
      CALL cp_cfm_release(cfm_SOC_ikp_spinor)
      CALL cp_cfm_release(cfm_work_ikp_spinor)
      CALL cp_cfm_release(cfm_eigenvec_ikp_spinor)
      CALL cp_cfm_release(cfm_mos_ikp_spinor)

      CALL timestop(handle)

   END SUBROUTINE SOC_ev_all_mos

! **************************************************************************************************
!> \brief SOC second-variational diagonalization truncated to an energy window of SOC_DIAG_OCC
!>        occupied and SOC_DIAG_VIRT virtual states around the Fermi level -- the untruncated, full
!>        2*n_ao spinor-space path lives in SOC_ev_all_mos.
!> \param bs_env ...
!> \param qs_env ...
!> \param ikp ...
!> \param eigenval_no_SOC non-SOC band energies (n_ao, n_kpoints, n_spin)
!> \param cfm_mos_ikp ...
!> \param band_edges ...
!> \param eigenval_spinor ...
!> \param cfm_spinor_wf_ikp ...
! **************************************************************************************************
   SUBROUTINE SOC_ev_truncate_mos(bs_env, qs_env, ikp, eigenval_no_SOC, cfm_mos_ikp, &
                                  band_edges, eigenval_spinor, cfm_spinor_wf_ikp)

      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      INTEGER                                            :: ikp
      REAL(KIND=dp), DIMENSION(:, :, :)                  :: eigenval_no_SOC
      TYPE(cp_cfm_type), DIMENSION(2)                    :: cfm_mos_ikp
      TYPE(band_edges_type)                              :: band_edges
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eigenval_spinor
      TYPE(cp_cfm_type)                                  :: cfm_spinor_wf_ikp

      CHARACTER(LEN=*), PARAMETER :: routineN = 'SOC_ev_truncate_mos'

      INTEGER :: handle, homo_used, mo_index_start_1, mo_index_start_2, n_ao, n_window, &
         n_window2tot, nocc, nocc_sp1, nocc_sp2, nvirt, nvirt_sp1, nvirt_sp2
      REAL(KIND=dp)                                      :: e_homo_k, e_lumo_k, e_occ_min, e_virt_max
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eig_win_sorted
      TYPE(cp_cfm_type)                                  :: cfm_eigenvec_ikp_spinor, &
                                                            cfm_ks_ikp_spinor, cfm_mos_ikp_spinor, &
                                                            cfm_SOC_ikp_spinor, cfm_work_ikp_spinor
      TYPE(cp_fm_struct_type), POINTER                   :: fst_mos, fst_wa, fst_ww
      TYPE(cp_fm_type)                                   :: fm_src_im, fm_src_re, fm_tgt_im, &
                                                            fm_tgt_re

      CALL timeset(routineN, handle)

      n_ao = bs_env%n_ao

      ! Energy window per k-point: keep the non-SOC states in [E_HOMO(k) - SOC_DIAG_OCC, E_HOMO(k)]
      ! and [E_LUMO(k), E_LUMO(k) + SOC_DIAG_VIRT], where E_HOMO(k)/E_LUMO(k) are the k-local
      ! non-SOC edges at the smearing-independent electron count n_occ. Eigenvalues are
      ! ascending, so the counts give contiguous index ranges; both spins share one window size
      ! (the larger of the two counts). An unset (<= 0) SOC_DIAG_OCC or SOC_DIAG_VIRT keeps all
      ! occupied or all virtual states, respectively.
      CPASSERT(bs_env%n_occ(1) >= 1 .AND. bs_env%n_occ(1) < n_ao)
      CPASSERT(bs_env%n_occ(2) >= 1 .AND. bs_env%n_occ(2) < n_ao)
      e_homo_k = MAX(eigenval_no_SOC(bs_env%n_occ(1), ikp, 1), &
                     eigenval_no_SOC(bs_env%n_occ(bs_env%n_spin), ikp, bs_env%n_spin))
      e_lumo_k = MIN(eigenval_no_SOC(bs_env%n_occ(1) + 1, ikp, 1), &
                     eigenval_no_SOC(bs_env%n_occ(bs_env%n_spin) + 1, ikp, bs_env%n_spin))
      e_occ_min = -HUGE(1.0_dp)
      IF (bs_env%soc_diag_occ > 0.0_dp) e_occ_min = e_homo_k - bs_env%soc_diag_occ
      e_virt_max = HUGE(1.0_dp)
      IF (bs_env%soc_diag_virt > 0.0_dp) e_virt_max = e_lumo_k + bs_env%soc_diag_virt
      nocc_sp1 = COUNT(eigenval_no_SOC(1:bs_env%n_occ(1), ikp, 1) >= e_occ_min)
      nocc_sp2 = COUNT(eigenval_no_SOC(1:bs_env%n_occ(bs_env%n_spin), ikp, bs_env%n_spin) >= &
                       e_occ_min)
      nvirt_sp1 = COUNT(eigenval_no_SOC(bs_env%n_occ(1) + 1:n_ao, ikp, 1) <= e_virt_max)
      nvirt_sp2 = COUNT(eigenval_no_SOC(bs_env%n_occ(bs_env%n_spin) + 1:n_ao, ikp, bs_env%n_spin) <= &
                        e_virt_max)
      ! safety net only: with the k-local reference both counts are >= 1 by construction
      nocc = MAX(nocc_sp1, nocc_sp2, 1)
      nvirt = MAX(nvirt_sp1, nvirt_sp2, 1)

      IF (bs_env%unit_nr > 0) THEN
         WRITE (bs_env%unit_nr, '(T2,A,I6,A,I6,A,I6,A,F10.3,A,F10.3,A)') &
            'SOC_DIAG window, k-point', ikp, ':', nocc, ' occ +', nvirt, &
            ' virt states per spin  (E_HOMO(k), E_LUMO(k) =', e_homo_k*evolt, ',', &
            e_lumo_k*evolt, ' eV)'
      END IF
      CPASSERT(nocc <= bs_env%n_occ(1))
      CPASSERT(nocc <= bs_env%n_occ(bs_env%n_spin))
      CPASSERT(nvirt <= n_ao - bs_env%n_occ(1))
      CPASSERT(nvirt <= n_ao - bs_env%n_occ(bs_env%n_spin))
      CPASSERT(.NOT. bs_env%do_dos_pdos)

      mo_index_start_1 = bs_env%n_occ(1) - nocc + 1
      mo_index_start_2 = bs_env%n_occ(bs_env%n_spin) - nocc + 1
      n_window = nocc + nvirt
      n_window2tot = 2*n_window

      NULLIFY (fst_ww, fst_wa, fst_mos)
      CALL cp_fm_struct_create(fst_ww, nrow_global=n_window2tot, ncol_global=n_window2tot, &
                               template_fmstruct=bs_env%cfm_SOC_spinor_ao(1)%matrix_struct)
      CALL cp_fm_struct_create(fst_wa, nrow_global=n_window2tot, ncol_global=2*n_ao, &
                               template_fmstruct=bs_env%cfm_SOC_spinor_ao(1)%matrix_struct)
      CALL cp_fm_struct_create(fst_mos, nrow_global=2*n_ao, ncol_global=n_window2tot, &
                               template_fmstruct=bs_env%cfm_SOC_spinor_ao(1)%matrix_struct)
      CALL cp_cfm_create(cfm_ks_ikp_spinor, fst_ww)
      CALL cp_cfm_create(cfm_eigenvec_ikp_spinor, fst_ww)
      CALL cp_cfm_create(cfm_work_ikp_spinor, fst_wa)
      CALL cp_cfm_create(cfm_SOC_ikp_spinor, bs_env%cfm_SOC_spinor_ao(1)%matrix_struct)
      CALL cp_cfm_create(cfm_mos_ikp_spinor, fst_mos)

      ! 1. get V^SOC_µν,σσ'(k_i)
      SELECT CASE (bs_env%gw_implementation)
      CASE (tensor_Gamma, tensor_Gamma_static_cohsex, ri_rs_Gamma, &
            ri_rs_Gamma_static_cohsex, ri_rs_non_periodic, ri_rs_non_periodic_static_cohsex)

         ! 1. get V^SOC_µν,σσ'(k_i) from V^SOC_µν,σσ'(k=0)
         CALL cfm_ikp_from_cfm_spinor_Gamma(cfm_SOC_ikp_spinor, &
                                            bs_env%cfm_SOC_spinor_ao(1), &
                                            bs_env%fm_s_Gamma%matrix_struct, &
                                            ikp, qs_env, bs_env%kpoints_DOS, "ORB")

      CASE (tensor_kp, ri_rs_kp)

         ! 1. V^SOC_µν,σσ'(k_i) already there
         CALL cp_cfm_to_cfm(bs_env%cfm_SOC_spinor_ao(ikp), cfm_SOC_ikp_spinor)

      END SELECT

      ! 2. V^SOC_nn',σσ'(k_i) = sum_µν C^*_µn,σ(k_i) V^SOC_µν,σσ'(k_i) C_νn'(k_i),
      !    C_µn,σ(k_i): MO coefficiencts from diagonalizing KS-matrix h^KS_nn',σσ'(k_i)

      ! 2.1 build matrix C_µn,σ(k_i)
      CALL cp_cfm_set_all(cfm_mos_ikp_spinor, z_zero)
      ! get_cfm_submat/add_cfm_submat only copy SQUARE blocks, so the rectangular
      ! (n_ao x n_window) column windows are copied with cp_fm_to_fm_submat (separate
      ! nrow/ncol) on the real and imaginary parts separately, then recombined.
      CALL cp_fm_create(fm_src_re, cfm_mos_ikp(1)%matrix_struct)
      CALL cp_fm_create(fm_src_im, cfm_mos_ikp(1)%matrix_struct)
      CALL cp_fm_create(fm_tgt_re, fst_mos)
      CALL cp_fm_create(fm_tgt_im, fst_mos)
      CALL cp_fm_set_all(fm_tgt_re, 0.0_dp)
      CALL cp_fm_set_all(fm_tgt_im, 0.0_dp)
      ! spin 1: MO columns mo_index_start_1..mo_index_start_1+n_window-1 -> rows 1..n_ao, cols 1..n_window
      CALL cp_cfm_to_fm(cfm_mos_ikp(1), fm_src_re, fm_src_im)
      CALL cp_fm_to_fm_submat(msource=fm_src_re, mtarget=fm_tgt_re, nrow=n_ao, ncol=n_window, &
                              s_firstrow=1, s_firstcol=mo_index_start_1, t_firstrow=1, t_firstcol=1)
      CALL cp_fm_to_fm_submat(msource=fm_src_im, mtarget=fm_tgt_im, nrow=n_ao, ncol=n_window, &
                              s_firstrow=1, s_firstcol=mo_index_start_1, t_firstrow=1, t_firstcol=1)

      ! spin 2: MO columns mo_index_start_2..mo_index_start_2+n_window-1 -> rows n_ao+1..2*n_ao, cols n_window+1..2*n_window
      CALL cp_cfm_to_fm(cfm_mos_ikp(bs_env%n_spin), fm_src_re, fm_src_im)
      CALL cp_fm_to_fm_submat(msource=fm_src_re, mtarget=fm_tgt_re, nrow=n_ao, ncol=n_window, &
                              s_firstrow=1, s_firstcol=mo_index_start_2, t_firstrow=n_ao + 1, t_firstcol=n_window + 1)
      CALL cp_fm_to_fm_submat(msource=fm_src_im, mtarget=fm_tgt_im, nrow=n_ao, ncol=n_window, &
                              s_firstrow=1, s_firstcol=mo_index_start_2, t_firstrow=n_ao + 1, t_firstcol=n_window + 1)

      CALL cp_fm_to_cfm(fm_tgt_re, fm_tgt_im, cfm_mos_ikp_spinor)

      CALL cp_fm_release(fm_src_re)
      CALL cp_fm_release(fm_src_im)
      CALL cp_fm_release(fm_tgt_re)
      CALL cp_fm_release(fm_tgt_im)

      ! 2.2 work_nν,σσ' = sum_µ C^*_µn,σ(k_i) V^SOC_µν,σσ'(k_i)
      CALL parallel_gemm('C', 'N', n_window2tot, 2*n_ao, 2*n_ao, z_one, &
                         cfm_mos_ikp_spinor, cfm_SOC_ikp_spinor, &
                         z_zero, cfm_work_ikp_spinor)
      ! 2.3 V^SOC_nn',σσ'(k_i) = sum_ν work_nν,σσ' C_νn'(k_i)
      CALL parallel_gemm('N', 'N', n_window2tot, n_window2tot, 2*n_ao, z_one, &
                         cfm_work_ikp_spinor, cfm_mos_ikp_spinor, &
                         z_zero, cfm_ks_ikp_spinor)

      ! 3. SOC_WINDOW_OCC/VIRT is not applied here: the SOC_DIAG window already restricts SOC

      ! 4. h^G0W0+SOC_nn',σσ'(k_i) = ε_nσ^G0W0(k_i) δ_nn' δ_σσ' + V^SOC_nn',σσ'(k_i)
      CALL cfm_add_on_diag(cfm_ks_ikp_spinor, &
                           [eigenval_no_SOC(mo_index_start_1:mo_index_start_1 + n_window - 1, ikp, 1), &
                            eigenval_no_SOC(mo_index_start_2:mo_index_start_2 + n_window - 1, ikp, bs_env%n_spin)])

      ! 5. diagonalize h^G0W0+SOC_nn',σσ'(k_i) to get eigenvalues
      ALLOCATE (eig_win_sorted(n_window2tot))

      CALL cp_cfm_heevd(cfm_ks_ikp_spinor, cfm_eigenvec_ikp_spinor, eig_win_sorted)

      ! 6. merge window eigenvalues with the unchanged non-SOC eigenvalues outside the window
      IF (ALLOCATED(bs_env%soc_wf_state_index)) DEALLOCATE (bs_env%soc_wf_state_index)
      ALLOCATE (bs_env%soc_wf_state_index(n_window2tot))
      CALL fill_truncated_eigenval_spinor(eigenval_no_SOC, eig_win_sorted, ikp, bs_env%n_spin, &
                                          n_ao, mo_index_start_1, mo_index_start_2, n_window, &
                                          n_window2tot, eigenval_spinor, bs_env%soc_wf_state_index)

      ! 7. valence band max. (VBM), conduction band min. (CBM) and direct bandgap (DBG),
      !    taken from the merged spectrum at the smearing-independent spinor electron count
      !    (not a window-local index): SOC can move states across the occupied/virtual boundary.
      homo_used = bs_env%n_occ(1) + bs_env%n_occ(bs_env%n_spin)
      band_edges%VBM = MAX(band_edges%VBM, eigenval_spinor(homo_used))
      band_edges%CBM = MIN(band_edges%CBM, eigenval_spinor(homo_used + 1))
      band_edges%DBG = MIN(band_edges%DBG, eigenval_spinor(homo_used + 1) - eigenval_spinor(homo_used))

      ! 8. spinor wavefunctions of the window states (columns 1..n_window2tot, ordered as
      !    eig_win_sorted); only needed for the spin texture. LDOS is unsupported here.
      CALL cp_cfm_set_all(cfm_spinor_wf_ikp, z_zero)
      CPASSERT(.NOT. bs_env%do_ldos)
      IF (bs_env%do_spin_texture) THEN
         CALL parallel_gemm('N', 'N', 2*n_ao, n_window2tot, n_window2tot, z_one, &
                            cfm_mos_ikp_spinor, cfm_eigenvec_ikp_spinor, &
                            z_zero, cfm_spinor_wf_ikp)
      END IF

      CALL cp_cfm_release(cfm_ks_ikp_spinor)
      CALL cp_cfm_release(cfm_SOC_ikp_spinor)
      CALL cp_cfm_release(cfm_work_ikp_spinor)
      CALL cp_cfm_release(cfm_eigenvec_ikp_spinor)
      CALL cp_cfm_release(cfm_mos_ikp_spinor)

      CALL cp_fm_struct_release(fst_ww)
      CALL cp_fm_struct_release(fst_wa)
      CALL cp_fm_struct_release(fst_mos)

      CALL timestop(handle)

   END SUBROUTINE SOC_ev_truncate_mos
! **************************************************************************************************
!> \brief ...
!> \param eigenval_no_SOC non-SOC band energies (n_ao, n_kpoints, n_spin)
!> \param eig_win_sorted SOC-corrected eigenvalues of the window, ascending
!> \param ikp k-point index into eigenval_no_SOC
!> \param n_spin number of spin channels
!> \param n_ao number of AO basis functions (per spin)
!> \param mo_index_start_1 first retained state index for spin 1
!> \param mo_index_start_2 first retained state index for spin n_spin
!> \param n_window per-spin window size
!> \param n_window2tot total window size
!> \param eigenval_spinor output: full repacked spinor spectrum (2*n_ao)
!> \param win_state_index output: position in eigenval_spinor of each window eigenvalue
! **************************************************************************************************
   SUBROUTINE fill_truncated_eigenval_spinor(eigenval_no_SOC, eig_win_sorted, ikp, n_spin, n_ao, &
                                             mo_index_start_1, mo_index_start_2, n_window, &
                                             n_window2tot, eigenval_spinor, win_state_index)
      REAL(KIND=dp), DIMENSION(:, :, :)                  :: eigenval_no_SOC
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eig_win_sorted
      INTEGER                                            :: ikp, n_spin, n_ao, mo_index_start_1, &
                                                            mo_index_start_2, n_window, &
                                                            n_window2tot
      REAL(KIND=dp), DIMENSION(:)                        :: eigenval_spinor
      INTEGER, DIMENSION(:)                              :: win_state_index

      CHARACTER(LEN=*), PARAMETER :: routineN = 'fill_truncated_eigenval_spinor'

      INTEGER                                            :: handle, i, ia, ib, ic, n_above1, &
                                                            n_above2, n_below1, n_below2, &
                                                            n_total_above, n_total_below
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: above_merged, below_merged

      CALL timeset(routineN, handle)

      ! --- below-window block: merge the two already-sorted excluded-below sequences ---
      n_below1 = mo_index_start_1 - 1
      n_below2 = mo_index_start_2 - 1
      n_total_below = n_below1 + n_below2

      ALLOCATE (below_merged(n_total_below))
      ia = 1; ib = 1
      DO i = 1, n_total_below
         IF (ia <= n_below1 .AND. ib <= n_below2) THEN
            IF (eigenval_no_SOC(ia, ikp, 1) <= eigenval_no_SOC(ib, ikp, n_spin)) THEN
               below_merged(i) = eigenval_no_SOC(ia, ikp, 1); ia = ia + 1
            ELSE
               below_merged(i) = eigenval_no_SOC(ib, ikp, n_spin); ib = ib + 1
            END IF
         ELSE IF (ia <= n_below1) THEN
            below_merged(i) = eigenval_no_SOC(ia, ikp, 1); ia = ia + 1
         ELSE
            below_merged(i) = eigenval_no_SOC(ib, ikp, n_spin); ib = ib + 1
         END IF
      END DO

      ! --- above-window block: merge the two already-sorted excluded-above sequences ---
      n_above1 = n_ao - (mo_index_start_1 + n_window - 1)
      n_above2 = n_ao - (mo_index_start_2 + n_window - 1)
      n_total_above = n_above1 + n_above2

      ALLOCATE (above_merged(n_total_above))
      ia = mo_index_start_1 + n_window
      ib = mo_index_start_2 + n_window
      DO i = 1, n_total_above
         IF (ia <= n_ao .AND. ib <= n_ao) THEN
            IF (eigenval_no_SOC(ia, ikp, 1) <= eigenval_no_SOC(ib, ikp, n_spin)) THEN
               above_merged(i) = eigenval_no_SOC(ia, ikp, 1); ia = ia + 1
            ELSE
               above_merged(i) = eigenval_no_SOC(ib, ikp, n_spin); ib = ib + 1
            END IF
         ELSE IF (ia <= n_ao) THEN
            above_merged(i) = eigenval_no_SOC(ia, ikp, 1); ia = ia + 1
         ELSE
            above_merged(i) = eigenval_no_SOC(ib, ikp, n_spin); ib = ib + 1
         END IF
      END DO

      ! --- true three-way merge of below_merged, eig_win_sorted, above_merged ---
      ! Each of the three is individually ascending, but SOC can shift a window state
      ! past the nominal below/above boundary -- this does NOT assume
      ! below < window < above the way a plain concatenation would; it always picks
      ! whichever of the three current heads is smallest, so the result is correctly
      ! ascending regardless of how far SOC pushes any state. No boundary check needed.
      ia = 1; ib = 1; ic = 1
      DO i = 1, 2*n_ao
         IF (ia <= n_total_below .AND. ib <= n_window2tot .AND. ic <= n_total_above) THEN
            IF (below_merged(ia) <= eig_win_sorted(ib) .AND. below_merged(ia) <= above_merged(ic)) THEN
               eigenval_spinor(i) = below_merged(ia); ia = ia + 1
            ELSE IF (eig_win_sorted(ib) <= above_merged(ic)) THEN
               eigenval_spinor(i) = eig_win_sorted(ib); win_state_index(ib) = i; ib = ib + 1
            ELSE
               eigenval_spinor(i) = above_merged(ic); ic = ic + 1
            END IF
         ELSE IF (ia <= n_total_below .AND. ib <= n_window2tot) THEN
            IF (below_merged(ia) <= eig_win_sorted(ib)) THEN
               eigenval_spinor(i) = below_merged(ia); ia = ia + 1
            ELSE
               eigenval_spinor(i) = eig_win_sorted(ib); win_state_index(ib) = i; ib = ib + 1
            END IF
         ELSE IF (ia <= n_total_below .AND. ic <= n_total_above) THEN
            IF (below_merged(ia) <= above_merged(ic)) THEN
               eigenval_spinor(i) = below_merged(ia); ia = ia + 1
            ELSE
               eigenval_spinor(i) = above_merged(ic); ic = ic + 1
            END IF
         ELSE IF (ib <= n_window2tot .AND. ic <= n_total_above) THEN
            IF (eig_win_sorted(ib) <= above_merged(ic)) THEN
               eigenval_spinor(i) = eig_win_sorted(ib); win_state_index(ib) = i; ib = ib + 1
            ELSE
               eigenval_spinor(i) = above_merged(ic); ic = ic + 1
            END IF
         ELSE IF (ia <= n_total_below) THEN
            eigenval_spinor(i) = below_merged(ia); ia = ia + 1
         ELSE IF (ib <= n_window2tot) THEN
            eigenval_spinor(i) = eig_win_sorted(ib); win_state_index(ib) = i; ib = ib + 1
         ELSE
            eigenval_spinor(i) = above_merged(ic); ic = ic + 1
         END IF
      END DO

      DEALLOCATE (below_merged, above_merged, eig_win_sorted)

      CALL timestop(handle)

   END SUBROUTINE fill_truncated_eigenval_spinor

! **************************************************************************************************
!> \brief ...
!> \param DOS ...
!> \param PDOS ...
!> \param eigenval ...
!> \param ikp ...
!> \param bs_env ...
!> \param n_E ...
!> \param E_min ...
!> \param proj_mo_on_kind ...
! **************************************************************************************************
   SUBROUTINE add_to_DOS_PDOS(DOS, PDOS, eigenval, ikp, bs_env, n_E, E_min, proj_mo_on_kind)

      REAL(KIND=dp), DIMENSION(:)                        :: DOS
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: PDOS
      REAL(KIND=dp), DIMENSION(:)                        :: eigenval
      INTEGER                                            :: ikp
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER                                            :: n_E
      REAL(KIND=dp)                                      :: E_min
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: proj_mo_on_kind

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'add_to_DOS_PDOS'

      INTEGER                                            :: handle, i_E, i_kind, i_mo, n_mo, nkind
      REAL(KIND=dp)                                      :: broadening, energy, energy_step_DOS, wkp

      CALL timeset(routineN, handle)

      energy_step_DOS = bs_env%energy_step_DOS
      broadening = bs_env%broadening_DOS

      n_mo = SIZE(eigenval)
      nkind = SIZE(proj_mo_on_kind, 2)

      ! normalize to closed-shell / open-shell
      wkp = bs_env%kpoints_DOS%wkp(ikp)*bs_env%spin_degeneracy
      DO i_E = 1, n_E
         energy = E_min + i_E*energy_step_DOS
         DO i_mo = 1, n_mo
            ! DOS
            DOS(i_E) = DOS(i_E) + wkp*Gaussian(energy - eigenval(i_mo), broadening)

            ! PDOS
            DO i_kind = 1, nkind
               IF (proj_mo_on_kind(i_mo, i_kind) > 0.0_dp) THEN
                  PDOS(i_E, i_kind) = PDOS(i_E, i_kind) + &
                                      proj_mo_on_kind(i_mo, i_kind)*wkp* &
                                      Gaussian(energy - eigenval(i_mo), broadening)
               END IF
            END DO
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE add_to_DOS_PDOS

! **************************************************************************************************
!> \brief ...
!> \param LDOS_2d ...
!> \param qs_env ...
!> \param ikp ...
!> \param bs_env ...
!> \param cfm_mos_ikp ...
!> \param eigenval ...
!> \param band_edges ...
!> \param do_spinor ...
!> \param cfm_non_spinor ...
! **************************************************************************************************
   SUBROUTINE add_to_LDOS_2d(LDOS_2d, qs_env, ikp, bs_env, cfm_mos_ikp, eigenval, &
                             band_edges, do_spinor, cfm_non_spinor)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: LDOS_2d
      TYPE(qs_environment_type), POINTER                 :: qs_env
      INTEGER                                            :: ikp
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(cp_cfm_type)                                  :: cfm_mos_ikp
      REAL(KIND=dp), DIMENSION(:)                        :: eigenval
      TYPE(band_edges_type)                              :: band_edges
      LOGICAL, OPTIONAL                                  :: do_spinor
      TYPE(cp_cfm_type), OPTIONAL                        :: cfm_non_spinor

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'add_to_LDOS_2d'

      INTEGER :: handle, i_E, i_x_end, i_x_start, i_y_end, i_y_start, i_z, i_z_end, i_z_start, &
         j_col, j_mo, n_E, n_mo, n_z, ncol_local, nimages, z_end_global, z_start_global
      INTEGER, DIMENSION(:), POINTER                     :: col_indices
      LOGICAL                                            :: is_any_weight_non_zero, my_do_spinor
      REAL(KIND=dp)                                      :: broadening, E_max, E_min, &
                                                            E_total_window, energy, energy_step, &
                                                            energy_window, spin_degeneracy, weight
      TYPE(cp_cfm_type)                                  :: cfm_weighted_dm_ikp, cfm_work
      TYPE(cp_fm_type)                                   :: fm_non_spinor, fm_weighted_dm_MIC
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: weighted_dm_MIC
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(pw_c1d_gs_type)                               :: rho_g
      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(pw_pool_type), POINTER                        :: auxbas_pw_pool
      TYPE(pw_r3d_rs_type)                               :: LDOS_3d
      TYPE(qs_ks_env_type), POINTER                      :: ks_env

      CALL timeset(routineN, handle)

      my_do_spinor = .FALSE.
      IF (PRESENT(do_spinor)) my_do_spinor = do_spinor

      CALL get_qs_env(qs_env, ks_env=ks_env, pw_env=pw_env, dft_control=dft_control)

      ! previously, dft_control%nimages set to # neighbor cells, revert for Γ-only KS matrix
      nimages = dft_control%nimages
      dft_control%nimages = bs_env%nimages_scf

      energy_window = bs_env%energy_window_DOS
      energy_step = bs_env%energy_step_DOS
      broadening = bs_env%broadening_DOS

      E_min = band_edges%VBM - 0.5_dp*energy_window
      E_max = band_edges%CBM + 0.5_dp*energy_window
      E_total_window = E_max - E_min

      n_E = INT(E_total_window/energy_step)

      CALL pw_env_get(pw_env, auxbas_pw_pool=auxbas_pw_pool)

      CALL auxbas_pw_pool%create_pw(LDOS_3d)
      CALL auxbas_pw_pool%create_pw(rho_g)

      i_x_start = LBOUND(LDOS_3d%array, 1)
      i_x_end = UBOUND(LDOS_3d%array, 1)
      i_y_start = LBOUND(LDOS_3d%array, 2)
      i_y_end = UBOUND(LDOS_3d%array, 2)
      i_z_start = LBOUND(LDOS_3d%array, 3)
      i_z_end = UBOUND(LDOS_3d%array, 3)

      z_start_global = i_z_start
      z_end_global = i_z_end

      CALL bs_env%para_env%min(z_start_global)
      CALL bs_env%para_env%max(z_end_global)
      n_z = z_end_global - z_start_global + 1

      IF (ANY(ABS(bs_env%hmat(1:2, 3)) > 1.0E-6_dp) .OR. ANY(ABS(bs_env%hmat(3, 1:2)) > 1.0E-6_dp)) THEN
         CPABORT("Please choose a cell that has 90° angles to the z-direction.")
      END IF
      ! for integration, we need the dz and the conversion from H -> eV and a_Bohr -> Å
      bs_env%unit_ldos_int_z_inv_Ang2_eV = bs_env%hmat(3, 3)/REAL(n_z, KIND=dp)/evolt/angstrom**2

      ! one LDOS summed over all k points and both spin channels
      IF (.NOT. ALLOCATED(LDOS_2d)) THEN
         ALLOCATE (LDOS_2d(i_x_start:i_x_end, i_y_start:i_y_end, n_E))
         LDOS_2d(:, :, :) = 0.0_dp
      END IF

      CALL cp_cfm_create(cfm_work, cfm_mos_ikp%matrix_struct)
      CALL cp_cfm_create(cfm_weighted_dm_ikp, cfm_mos_ikp%matrix_struct)
      CALL cp_fm_create(fm_weighted_dm_MIC, cfm_mos_ikp%matrix_struct)
      IF (my_do_spinor) THEN
         CALL cp_fm_create(fm_non_spinor, cfm_non_spinor%matrix_struct)
      END IF

      CALL cp_cfm_get_info(matrix=cfm_mos_ikp, &
                           ncol_global=n_mo, &
                           ncol_local=ncol_local, &
                           col_indices=col_indices)

      NULLIFY (weighted_dm_MIC)
      CALL dbcsr_allocate_matrix_set(weighted_dm_MIC, 1)
      ALLOCATE (weighted_dm_MIC(1)%matrix)
      CALL dbcsr_create(weighted_dm_MIC(1)%matrix, template=bs_env%mat_ao_ao%matrix, &
                        matrix_type=dbcsr_type_symmetric)

      DO i_E = 1, n_E

         energy = E_min + i_E*energy_step

         is_any_weight_non_zero = .FALSE.

         DO j_col = 1, ncol_local

            j_mo = col_indices(j_col)

            IF (my_do_spinor) THEN
               spin_degeneracy = 1.0_dp
            ELSE
               spin_degeneracy = bs_env%spin_degeneracy
            END IF

            weight = Gaussian(energy - eigenval(j_mo), broadening)*spin_degeneracy

            cfm_work%local_data(:, j_col) = cfm_mos_ikp%local_data(:, j_col)*weight

            IF (weight > 1.0E-5_dp) is_any_weight_non_zero = .TRUE.

         END DO

         CALL bs_env%para_env%sync()
         CALL bs_env%para_env%sum(is_any_weight_non_zero)
         CALL bs_env%para_env%sync()

         ! cycle if there are no states at the energy i_E
         IF (is_any_weight_non_zero) THEN

            CALL parallel_gemm('N', 'C', n_mo, n_mo, n_mo, z_one, &
                               cfm_mos_ikp, cfm_work, z_zero, cfm_weighted_dm_ikp)

            IF (my_do_spinor) THEN

               ! contribution from up,up to fm_non_spinor
               CALL get_cfm_submat(cfm_non_spinor, cfm_weighted_dm_ikp, 1, 1)
               CALL cp_fm_set_all(fm_non_spinor, 0.0_dp)
               CALL MIC_contribution_from_ikp(qs_env, fm_non_spinor, &
                                              cfm_non_spinor, ikp, bs_env%kpoints_DOS, &
                                              "ORB", bs_env%kpoints_DOS%wkp(ikp))

               ! add contribution from down,down to fm_non_spinor
               CALL get_cfm_submat(cfm_non_spinor, cfm_weighted_dm_ikp, n_mo/2, n_mo/2)
               CALL MIC_contribution_from_ikp(qs_env, fm_non_spinor, &
                                              cfm_non_spinor, ikp, bs_env%kpoints_DOS, &
                                              "ORB", bs_env%kpoints_DOS%wkp(ikp))
               CALL copy_fm_to_dbcsr(fm_non_spinor, weighted_dm_MIC(1)%matrix, &
                                     keep_sparsity=.FALSE.)
            ELSE
               CALL cp_fm_set_all(fm_weighted_dm_MIC, 0.0_dp)
               CALL MIC_contribution_from_ikp(qs_env, fm_weighted_dm_MIC, &
                                              cfm_weighted_dm_ikp, ikp, bs_env%kpoints_DOS, &
                                              "ORB", bs_env%kpoints_DOS%wkp(ikp))
               CALL copy_fm_to_dbcsr(fm_weighted_dm_MIC, weighted_dm_MIC(1)%matrix, &
                                     keep_sparsity=.FALSE.)
            END IF

            LDOS_3d%array(:, :, :) = 0.0_dp

            CALL calculate_rho_elec(matrix_p_kp=weighted_dm_MIC, &
                                    rho=LDOS_3d, &
                                    rho_gspace=rho_g, &
                                    ks_env=ks_env)

            DO i_z = i_z_start, i_z_end
               LDOS_2d(:, :, i_E) = LDOS_2d(:, :, i_E) + LDOS_3d%array(:, :, i_z)
            END DO

         END IF

      END DO

      ! set back nimages
      dft_control%nimages = nimages

      CALL auxbas_pw_pool%give_back_pw(LDOS_3d)
      CALL auxbas_pw_pool%give_back_pw(rho_g)

      CALL cp_cfm_release(cfm_work)
      CALL cp_cfm_release(cfm_weighted_dm_ikp)

      CALL cp_fm_release(fm_weighted_dm_MIC)

      CALL dbcsr_deallocate_matrix_set(weighted_dm_MIC)

      IF (my_do_spinor) THEN
         CALL cp_fm_release(fm_non_spinor)
      END IF

      CALL timestop(handle)

   END SUBROUTINE add_to_LDOS_2d

! **************************************************************************************************
!> \brief Write the scalar DFT spectrum for a GW calculation.
!> \param eigenval ...
!> \param ikp ...
!> \param ispin ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE write_DFT_eigenvalues(eigenval, ikp, ispin, bs_env)
      REAL(KIND=dp), INTENT(IN)                          :: eigenval(:)
      INTEGER, INTENT(IN)                                :: ikp, ispin
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=3)                                   :: occ_vir
      INTEGER                                            :: i_mo, ikp_for_file, iunit

      IF (.NOT. bs_env%para_env%is_source()) RETURN
      IF (bs_env%nkp_only_bs > 0 .AND. ikp <= bs_env%nkp_only_DOS) RETURN

      ikp_for_file = ikp
      IF (bs_env%nkp_only_bs > 0) ikp_for_file = ikp - bs_env%nkp_only_DOS
      IF (ikp_for_file == 1 .AND. ispin == 1) THEN
         CALL open_file('bandstructure_DFT', unit_number=iunit, file_status='REPLACE', &
                        file_action='WRITE')
      ELSE
         CALL open_file('bandstructure_DFT', unit_number=iunit, file_status='OLD', &
                        file_action='WRITE', file_position='APPEND')
      END IF

      WRITE (iunit, '(A)') ' '
      WRITE (iunit, '(A10,I7,A25,3F10.4)') 'kpoint: ', ikp_for_file, 'coordinate: ', &
         bs_env%kpoints_DOS%xkp(:, ikp)
      WRITE (iunit, '(A5,I2)') 'spin:', ispin
      WRITE (iunit, '(A)') ' '
      WRITE (iunit, '(A8,A12,A22)') 'n', 'k', 'ϵ_nk^DFT (eV)'
      WRITE (iunit, '(A)') ' '
      DO i_mo = 1, bs_env%n_mo_retained
         IF (i_mo <= bs_env%n_occ(ispin)) occ_vir = 'occ'
         IF (i_mo > bs_env%n_occ(ispin)) occ_vir = 'vir'
         WRITE (iunit, '(I8,3A,I5,F17.3)') i_mo, ' (', occ_vir, ') ', ikp_for_file, &
            eigenval(i_mo)*evolt
      END DO
      CALL close_file(iunit)
   END SUBROUTINE write_DFT_eigenvalues

! **************************************************************************************************
!> \brief Write the DFT+SOC and optionally GW+SOC spectra.
!> \param eigenval_spinor ...
!> \param ikp_for_file ...
!> \param ikp ...
!> \param bs_env ...
!> \param eigenval_spinor_GW ...
!> \param file_name Optional destination for a separate spectrum.
! **************************************************************************************************
   SUBROUTINE write_SOC_eigenvalues(eigenval_spinor, ikp_for_file, ikp, bs_env, &
                                    eigenval_spinor_GW, file_name)

      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eigenval_spinor
      INTEGER                                            :: ikp_for_file, ikp
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), OPTIONAL :: eigenval_spinor_GW
      CHARACTER(LEN=*), INTENT(IN), OPTIONAL             :: file_name

      CHARACTER(LEN=*), PARAMETER :: routineN = 'write_SOC_eigenvalues'

      CHARACTER(LEN=3)                                   :: occ_vir
      CHARACTER(LEN=40)                                  :: gw_soc_column
      CHARACTER(LEN=default_string_length)               :: fname, gw_label
      INTEGER                                            :: handle, i_mo, iunit, n_occ_spinor

      CALL timeset(routineN, handle)

      gw_label = gw_flavour_label(bs_env)

      fname = "bandstructure_SCF_and_G0W0_plus_SOC"
      IF (PRESENT(file_name)) fname = file_name

      IF (bs_env%para_env%is_source()) THEN

         IF (ikp_for_file == 1) THEN
            CALL open_file(TRIM(fname), unit_number=iunit, file_status="REPLACE", &
                           file_action="WRITE")
         ELSE
            CALL open_file(TRIM(fname), unit_number=iunit, file_status="OLD", &
                           file_action="WRITE", file_position="APPEND")
         END IF

         WRITE (iunit, "(A)") " "
         WRITE (iunit, "(A10,I7,A25,3F10.4)") "kpoint: ", ikp_for_file, "coordinate: ", &
            bs_env%kpoints_DOS%xkp(:, ikp)
         WRITE (iunit, "(A)") " "

         IF (PRESENT(eigenval_spinor_GW)) THEN
            gw_soc_column = "ϵ_nk^"//TRIM(gw_label)//"+SOC (eV)"
            IF (PRESENT(file_name)) gw_soc_column = "ϵ_nk^G0W0+SOC (eV)"
            WRITE (iunit, "(A8,A12,2A22)") "n", "k", "ϵ_nk^DFT+SOC (eV)", TRIM(gw_soc_column)
         ELSE
            ! SCF+SOC eigenvalues only
            WRITE (iunit, "(A8,A12,A22)") "n", "k", "ϵ_nk^DFT+SOC (eV)"
         END IF

         n_occ_spinor = bs_env%n_occ(1) + bs_env%n_occ(bs_env%n_spin)

         DO i_mo = 1, SIZE(eigenval_spinor)
            IF (i_mo <= n_occ_spinor) occ_vir = 'occ'
            IF (i_mo > n_occ_spinor) occ_vir = 'vir'
            IF (PRESENT(eigenval_spinor_GW)) THEN
               ! SCF+SOC and G0W0+SOC eigenvalues
               WRITE (iunit, "(I8,3A,I5,4F16.3,2F17.3)") i_mo, ' (', occ_vir, ') ', &
                  ikp_for_file, eigenval_spinor(i_mo)*evolt, eigenval_spinor_GW(i_mo)*evolt
            ELSE
               ! SCF+SOC eigenvalues only
               WRITE (iunit, "(I8,3A,I5,4F16.3,F17.3)") i_mo, ' (', occ_vir, ') ', &
                  ikp_for_file, eigenval_spinor(i_mo)*evolt
            END IF
         END DO

         CALL close_file(iunit)

      END IF

      CALL timestop(handle)

   END SUBROUTINE write_SOC_eigenvalues

! **************************************************************************************************
!> \brief ...
!> \param int_number ...
!> \return ...
! **************************************************************************************************
   PURE FUNCTION count_digits(int_number)

      INTEGER, INTENT(IN)                                :: int_number
      INTEGER                                            :: count_digits

      INTEGER                                            :: digitCount, tempInt

      digitCount = 0

      tempInt = int_number

      DO WHILE (tempInt /= 0)
         tempInt = tempInt/10
         digitCount = digitCount + 1
      END DO

      count_digits = digitCount

   END FUNCTION count_digits

! **************************************************************************************************
!> \brief Print the band edges (molecules: HOMO, LUMO and HOMO-LUMO gap). An open-shell system
!>        without spin-orbit coupling gets the edges of the alpha channel, of the beta channel
!>        and of both spin channels together; the lines of one spin channel carry its name.
!> \param band_edges edges of both spin channels together
!> \param scf_gw_soc ...
!> \param bs_env ...
!> \param eigenval_no_soc eigenvalues (band, k-point, spin) without spin-orbit coupling
! **************************************************************************************************
   SUBROUTINE write_band_edges(band_edges, scf_gw_soc, bs_env, eigenval_no_soc)

      TYPE(band_edges_type)                              :: band_edges
      CHARACTER(LEN=*)                                   :: scf_gw_soc
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), DIMENSION(:, :, :), OPTIONAL        :: eigenval_no_soc

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'write_band_edges'
      CHARACTER(LEN=6), DIMENSION(2), PARAMETER :: spin_name = [" alpha", " beta "]
      CHARACTER(LEN=14)                                  :: per_unit_cell
      CHARACTER(LEN=17)                                  :: print_format
      CHARACTER(LEN=6)                                   :: spin
      CHARACTER(LEN=18), DIMENSION(3), PARAMETER :: &
         channel_name = ["Alpha channel     ", "Beta channel      ", "Both spin channels"]

      INTEGER                                            :: handle, homo, i_channel, i_mo, i_spin, &
                                                            n_channel, n_electron, n_mo, u
      LOGICAL                                            :: is_metal
      REAL(KIND=dp)                                      :: metallic_band_minimum
      TYPE(band_edges_type)                              :: edges

      CALL timeset(routineN, handle)

      ! print format
      print_format = "(T2,3A,T68,F13.3)"

      n_channel = 0
      IF (PRESENT(eigenval_no_soc) .AND. bs_env%n_spin == 2) n_channel = 2

      per_unit_cell = ''
      IF (bs_env%do_periodic) per_unit_cell = ' per unit cell'

      n_mo = bs_env%n_ao

      u = bs_env%unit_nr

      DO i_channel = 1, n_channel + 1

         spin = ''
         IF (i_channel <= n_channel) THEN
            spin = spin_name(i_channel)
            homo = bs_env%n_occ(i_channel)
            n_electron = bs_env%n_electron(i_channel)
            edges%VBM = MAXVAL(eigenval_no_soc(1:homo, :, i_channel))
            edges%CBM = MINVAL(eigenval_no_soc(homo + 1:n_mo, :, i_channel))
            edges%IDBG = edges%CBM - edges%VBM
            edges%DBG = MINVAL(MINVAL(eigenval_no_soc(homo + 1:n_mo, :, i_channel), DIM=1) - &
                               MAXVAL(eigenval_no_soc(1:homo, :, i_channel), DIM=1))
         ELSE
            n_electron = SUM(bs_env%n_electron(1:2))
            edges = band_edges
         END IF

         ! at the electronic temperature of SMEAR, a band whose SCF energies lie on both sides of
         ! the chemical potential μ makes the system a metal: it has no band edges and no band gap;
         ! printed instead is the lowest energy of the bands that cross μ (Γ point of the lowest
         ! band for the alkali metals)
         is_metal = .FALSE.
         metallic_band_minimum = HUGE(1.0_dp)
         IF (bs_env%temperature == finite_temperature) THEN
            DO i_spin = 1, bs_env%n_spin
               IF (i_channel <= n_channel .AND. i_spin /= i_channel) CYCLE
               DO i_mo = 1, n_mo
                  IF (MINVAL(bs_env%eigenval_scf(i_mo, :, i_spin)) < bs_env%e_fermi(i_spin) .AND. &
                      MAXVAL(bs_env%eigenval_scf(i_mo, :, i_spin)) > bs_env%e_fermi(i_spin)) THEN
                     is_metal = .TRUE.
                     IF (PRESENT(eigenval_no_soc)) metallic_band_minimum = &
                        MIN(metallic_band_minimum, MINVAL(eigenval_no_soc(i_mo, :, i_spin)))
                  END IF
               END DO
            END DO
         END IF

         IF (u > 0) THEN
            WRITE (u, '(T2,A)') ''
            IF (n_channel == 2) THEN
               WRITE (u, '(T2,2A,I0,3A)') TRIM(channel_name(i_channel)), ' (', &
                  n_electron, ' electrons', TRIM(per_unit_cell), '):'
            END IF
            IF (is_metal) THEN
               ! the calls with SOC pass no band energies: no line for a metal
               IF (PRESENT(eigenval_no_soc)) WRITE (u, print_format) scf_gw_soc, TRIM(spin), &
                  ' metallic band minimum (eV):', metallic_band_minimum*evolt
            ELSE IF (bs_env%do_periodic) THEN
               WRITE (u, print_format) scf_gw_soc, TRIM(spin), ' valence band maximum (eV):', edges%VBM*evolt
               WRITE (u, print_format) scf_gw_soc, TRIM(spin), ' conduction band minimum (eV):', edges%CBM*evolt
               WRITE (u, print_format) scf_gw_soc, TRIM(spin), ' indirect band gap (eV):', edges%IDBG*evolt
               WRITE (u, print_format) scf_gw_soc, TRIM(spin), ' direct band gap (eV):', edges%DBG*evolt
            ELSE
               ! a molecule has no k-points and hence no direct or indirect gap
               WRITE (u, print_format) scf_gw_soc, TRIM(spin), ' HOMO (eV):', edges%VBM*evolt
               WRITE (u, print_format) scf_gw_soc, TRIM(spin), ' LUMO (eV):', edges%CBM*evolt
               WRITE (u, print_format) scf_gw_soc, TRIM(spin), ' HOMO-LUMO gap (eV):', edges%IDBG*evolt
            END IF
         END IF

      END DO

      CALL timestop(handle)

   END SUBROUTINE write_band_edges

! **************************************************************************************************
!> \brief ...
!> \param DOS ...
!> \param PDOS ...
!> \param bs_env ...
!> \param qs_env ...
!> \param scf_gw_soc ...
!> \param E_min ...
!> \param E_VBM ...
! **************************************************************************************************
   SUBROUTINE write_dos_pdos(DOS, PDOS, bs_env, qs_env, scf_gw_soc, E_min, E_VBM)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: DOS
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: PDOS
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      CHARACTER(LEN=*)                                   :: scf_gw_soc
      REAL(KIND=dp)                                      :: E_min, E_VBM

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'write_dos_pdos'

      CHARACTER(LEN=3), DIMENSION(100)                   :: elements
      CHARACTER(LEN=default_string_length)               :: atom_name, fname, output_string
      INTEGER                                            :: handle, i_E, i_kind, iatom, iunit, n_A, &
                                                            n_E, nkind
      REAL(KIND=dp)                                      :: energy
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      CALL timeset(routineN, handle)

      WRITE (fname, "(3A)") "DOS_PDOS_", scf_gw_soc, ".out"

      n_E = SIZE(PDOS, 1)
      nkind = SIZE(PDOS, 2)
      CALL get_qs_env(qs_env, particle_set=particle_set)

      IF (bs_env%para_env%is_source()) THEN

         CALL open_file(TRIM(fname), unit_number=iunit, file_status="REPLACE", file_action="WRITE")

         n_A = 2 + nkind

         DO iatom = 1, bs_env%n_atom
            CALL get_atomic_kind(atomic_kind=particle_set(iatom)%atomic_kind, &
                                 kind_number=i_kind, name=atom_name)
            elements(i_kind) = atom_name(1:3)
         END DO

         WRITE (output_string, "(A,I1,A)") "(", n_A, "A)"

         WRITE (iunit, TRIM(output_string)) "Energy-E_F (eV)    DOS (1/eV)    PDOS (1/eV) ", &
            " of atom type ", elements(1:nkind)

         WRITE (output_string, "(A,I1,A)") "(", n_A, "F13.5)"

         DO i_E = 1, n_E
            ! energy is relative to valence band maximum => - E_VBM
            energy = E_min + i_E*bs_env%energy_step_DOS - E_VBM
            WRITE (iunit, TRIM(output_string)) energy*evolt, DOS(i_E)/evolt, PDOS(i_E, :)/evolt
         END DO

         CALL close_file(iunit)

      END IF

      CALL timestop(handle)

   END SUBROUTINE write_dos_pdos

! **************************************************************************************************
!> \brief ...
!> \param energy ...
!> \param broadening ...
!> \return ...
! **************************************************************************************************
   PURE FUNCTION Gaussian(energy, broadening)

      REAL(KIND=dp), INTENT(IN)                          :: energy, broadening
      REAL(KIND=dp)                                      :: Gaussian

      IF (ABS(energy) < 5*broadening) THEN
         Gaussian = 1.0_dp/broadening/SQRT(twopi)*EXP(-0.5_dp*energy**2/broadening**2)
      ELSE
         Gaussian = 0.0_dp
      END IF

   END FUNCTION Gaussian

! **************************************************************************************************
!> \brief ...
!> \param proj_mo_on_kind ...
!> \param qs_env ...
!> \param cfm_mos ...
!> \param cfm_s ...
! **************************************************************************************************
   SUBROUTINE compute_proj_mo_on_kind(proj_mo_on_kind, qs_env, cfm_mos, cfm_s)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: proj_mo_on_kind
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_cfm_type)                                  :: cfm_mos, cfm_s

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_proj_mo_on_kind'

      INTEGER                                            :: handle, i_atom, i_global, i_kind, i_row, &
                                                            j_col, n_ao, n_mo, ncol_local, nkind, &
                                                            nrow_local
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atom_from_bf, kind_of
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(cp_cfm_type)                                  :: cfm_proj, cfm_s_i_kind, cfm_work
      TYPE(cp_fm_type)                                   :: fm_proj_im, fm_proj_re

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, atomic_kind_set=atomic_kind_set, nkind=nkind)
      CALL get_atomic_kind_set(atomic_kind_set, kind_of=kind_of)

      CALL cp_cfm_get_info(matrix=cfm_mos, &
                           nrow_global=n_mo, &
                           nrow_local=nrow_local, &
                           ncol_local=ncol_local, &
                           row_indices=row_indices, &
                           col_indices=col_indices)

      n_ao = qs_env%bs_env%n_ao

      ALLOCATE (atom_from_bf(n_ao))
      CALL get_atom_index_from_basis_function_index(qs_env, atom_from_bf, n_ao, "ORB")

      proj_mo_on_kind(:, :) = 0.0_dp

      CALL cp_cfm_create(cfm_s_i_kind, cfm_s%matrix_struct)
      CALL cp_cfm_create(cfm_work, cfm_s%matrix_struct)
      CALL cp_cfm_create(cfm_proj, cfm_s%matrix_struct)
      CALL cp_fm_create(fm_proj_re, cfm_s%matrix_struct)
      CALL cp_fm_create(fm_proj_im, cfm_s%matrix_struct)

      DO i_kind = 1, nkind

         CALL cp_cfm_to_cfm(cfm_s, cfm_s_i_kind)

         ! set entries in overlap matrix to zero which do not belong to atoms of i_kind
         DO j_col = 1, ncol_local
            DO i_row = 1, nrow_local

               i_global = row_indices(i_row)

               IF (i_global <= n_ao) THEN
                  i_atom = atom_from_bf(i_global)
               ELSE IF (i_global <= 2*n_ao) THEN
                  i_atom = atom_from_bf(i_global - n_ao)
               ELSE
                  CPABORT("Wrong indices.")
               END IF

               IF (i_kind /= kind_of(i_atom)) THEN
                  cfm_s_i_kind%local_data(i_row, j_col) = z_zero
               END IF

            END DO
         END DO

         CALL parallel_gemm('N', 'N', n_mo, n_mo, n_mo, z_one, &
                            cfm_s_i_kind, cfm_mos, z_zero, cfm_work)
         CALL parallel_gemm('C', 'N', n_mo, n_mo, n_mo, z_one, &
                            cfm_mos, cfm_work, z_zero, cfm_proj)

         CALL cp_cfm_to_fm(cfm_proj, fm_proj_re, fm_proj_im)

         CALL cp_fm_get_diag(fm_proj_im, proj_mo_on_kind(:, i_kind))
         CALL cp_fm_get_diag(fm_proj_re, proj_mo_on_kind(:, i_kind))

      END DO ! i_kind

      CALL cp_cfm_release(cfm_s_i_kind)
      CALL cp_cfm_release(cfm_work)
      CALL cp_cfm_release(cfm_proj)
      CALL cp_fm_release(fm_proj_re)
      CALL cp_fm_release(fm_proj_im)

      CALL timestop(handle)

   END SUBROUTINE compute_proj_mo_on_kind

! **************************************************************************************************
!> \brief ...
!> \param cfm_spinor_ikp ...
!> \param cfm_spinor_Gamma ...
!> \param fm_struct_non_spinor ...
!> \param ikp ...
!> \param qs_env ...
!> \param kpoints ...
!> \param basis_type ...
! **************************************************************************************************
   SUBROUTINE cfm_ikp_from_cfm_spinor_Gamma(cfm_spinor_ikp, cfm_spinor_Gamma, fm_struct_non_spinor, &
                                            ikp, qs_env, kpoints, basis_type)
      TYPE(cp_cfm_type)                                  :: cfm_spinor_ikp, cfm_spinor_Gamma
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct_non_spinor
      INTEGER                                            :: ikp
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      CHARACTER(LEN=*)                                   :: basis_type

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cfm_ikp_from_cfm_spinor_Gamma'

      INTEGER                                            :: handle, i_block, i_offset, j_block, &
                                                            j_offset, n_ao
      TYPE(cp_cfm_type)                                  :: cfm_non_spinor_Gamma, cfm_non_spinor_ikp
      TYPE(cp_fm_type)                                   :: fm_non_spinor_Gamma_im, &
                                                            fm_non_spinor_Gamma_re

      CALL timeset(routineN, handle)

      CALL cp_cfm_create(cfm_non_spinor_Gamma, fm_struct_non_spinor)
      CALL cp_cfm_create(cfm_non_spinor_ikp, fm_struct_non_spinor)
      CALL cp_fm_create(fm_non_spinor_Gamma_re, fm_struct_non_spinor)
      CALL cp_fm_create(fm_non_spinor_Gamma_im, fm_struct_non_spinor)

      CALL cp_cfm_get_info(cfm_non_spinor_Gamma, nrow_global=n_ao)

      CALL cp_cfm_set_all(cfm_spinor_ikp, z_zero)

      DO i_block = 0, 1
         DO j_block = 0, 1
            i_offset = i_block*n_ao + 1
            j_offset = j_block*n_ao + 1
            CALL get_cfm_submat(cfm_non_spinor_Gamma, cfm_spinor_Gamma, i_offset, j_offset)
            CALL cp_cfm_to_fm(cfm_non_spinor_Gamma, fm_non_spinor_Gamma_re, fm_non_spinor_Gamma_im)

            ! transform real part of Gamma-point matrix to ikp
            CALL cfm_ikp_from_fm_Gamma(cfm_non_spinor_ikp, fm_non_spinor_Gamma_re, &
                                       ikp, qs_env, kpoints, basis_type)
            CALL add_cfm_submat(cfm_spinor_ikp, cfm_non_spinor_ikp, i_offset, j_offset)

            ! transform imag part of Gamma-point matrix to ikp
            CALL cfm_ikp_from_fm_Gamma(cfm_non_spinor_ikp, fm_non_spinor_Gamma_im, &
                                       ikp, qs_env, kpoints, basis_type)
            CALL add_cfm_submat(cfm_spinor_ikp, cfm_non_spinor_ikp, i_offset, j_offset, gaussi)

         END DO
      END DO

      CALL cp_cfm_release(cfm_non_spinor_Gamma)
      CALL cp_cfm_release(cfm_non_spinor_ikp)
      CALL cp_fm_release(fm_non_spinor_Gamma_re)
      CALL cp_fm_release(fm_non_spinor_Gamma_im)

      CALL timestop(handle)

   END SUBROUTINE cfm_ikp_from_cfm_spinor_Gamma

! **************************************************************************************************
!> \brief Reconstruct a k-point operator from a real Gamma matrix using one MIC phase.
!> \param cfm_ikp ...
!> \param fm_Gamma ...
!> \param ikp ...
!> \param qs_env ...
!> \param kpoints ...
!> \param basis_type ...
! **************************************************************************************************
   SUBROUTINE cfm_ikp_from_fm_Gamma(cfm_ikp, fm_Gamma, ikp, qs_env, kpoints, basis_type)
      TYPE(cp_cfm_type)                                  :: cfm_ikp
      TYPE(cp_fm_type)                                   :: fm_Gamma
      INTEGER                                            :: ikp
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      CHARACTER(LEN=*)                                   :: basis_type

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cfm_ikp_from_fm_Gamma'

      INTEGER                                            :: handle
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atom_from_bf
      TYPE(cell_type), POINTER                           :: cell
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      CALL timeset(routineN, handle)

      CPASSERT(basis_type == "ORB" .OR. basis_type == "RI_AUX")
      ALLOCATE (atom_from_bf(fm_Gamma%matrix_struct%nrow_global))
      CALL get_atom_index_from_basis_function_index(qs_env, atom_from_bf, SIZE(atom_from_bf), basis_type)
      NULLIFY (cell, particle_set)
      CALL get_qs_env(qs_env, cell=cell, particle_set=particle_set)
      CALL fm_gamma_to_kp(cfm_ikp, fm_Gamma, cell, particle_set, atom_from_bf, &
                          kpoints%index_to_cell, kpoints%xkp(:, ikp))

      CALL timestop(handle)

   END SUBROUTINE cfm_ikp_from_fm_Gamma

! **************************************************************************************************
!> \brief Minimum-image contribution of one k point to a real-space matrix,
!>          A^MIC_µν += w_k Σ_R^MIC Re[e^(ik·R) A_µν(k)]
!> \param qs_env ...
!> \param fm_W_MIC_freq_j A^MIC, accumulated
!> \param cfm_W_ikp_freq_j A(k)
!> \param ikp index of k in kpoints
!> \param kpoints ...
!> \param basis_type ...
!> \param wkp_ext k-point weight w_k
! **************************************************************************************************
   SUBROUTINE MIC_contribution_from_ikp(qs_env, fm_W_MIC_freq_j, &
                                        cfm_W_ikp_freq_j, ikp, kpoints, basis_type, wkp_ext)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_fm_type)                                   :: fm_W_MIC_freq_j
      TYPE(cp_cfm_type)                                  :: cfm_W_ikp_freq_j
      INTEGER, INTENT(IN)                                :: ikp
      TYPE(kpoint_type), POINTER                         :: kpoints
      CHARACTER(LEN=*)                                   :: basis_type
      REAL(KIND=dp), INTENT(IN)                          :: wkp_ext

      CHARACTER(LEN=*), PARAMETER :: routineN = 'MIC_contribution_from_ikp'

      INTEGER                                            :: handle, i_bf, iatom, iatom_old, irow, &
                                                            j_bf, jatom, jatom_old, jcol, n_bf, &
                                                            ncol_local, nrow_local, num_cells
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atom_from_bf_index
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      INTEGER, DIMENSION(:, :), POINTER                  :: index_to_cell
      REAL(KIND=dp)                                      :: contribution, phase_im, phase_re
      REAL(KIND=dp), DIMENSION(3, 3)                     :: hmat
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: xkp
      TYPE(cell_type), POINTER                           :: cell
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      CALL timeset(routineN, handle)

      ! get number of basis functions (bf) for different basis sets
      IF (basis_type == "ORB") THEN
         n_bf = qs_env%bs_env%n_ao
      ELSE IF (basis_type == "RI_AUX") THEN
         n_bf = qs_env%bs_env%n_RI
      ELSE
         CPABORT("Only ORB and RI_AUX basis implemented.")
      END IF

      ALLOCATE (atom_from_bf_index(n_bf))
      CALL get_atom_index_from_basis_function_index(qs_env, atom_from_bf_index, n_bf, basis_type)

      NULLIFY (cell, particle_set)
      CALL get_qs_env(qs_env, cell=cell, particle_set=particle_set)
      CALL get_cell(cell=cell, h=hmat)

      CALL cp_cfm_get_info(matrix=cfm_W_ikp_freq_j, &
                           nrow_local=nrow_local, &
                           ncol_local=ncol_local, &
                           row_indices=row_indices, &
                           col_indices=col_indices)

      CALL get_kpoint_info(kpoints, xkp=xkp)
      index_to_cell => kpoints%index_to_cell
      num_cells = SIZE(index_to_cell, 2)

      iatom_old = 0
      jatom_old = 0

      DO jcol = 1, ncol_local
         DO irow = 1, nrow_local

            i_bf = row_indices(irow)
            j_bf = col_indices(jcol)

            iatom = atom_from_bf_index(i_bf)
            jatom = atom_from_bf_index(j_bf)

            ! Minimum-image phase of the atom pair for unit weight, cached per atom pair:
            !   phase_re + i phase_im = (1/n) sum_{R equidistant} exp(2 pi i k.R) ,
            !   A^MIC_µν += w_k * [phase_re Re A_µν(k) + phase_im Im A_µν(k)] .
            IF (iatom /= iatom_old .OR. jatom /= jatom_old) THEN

               CALL compute_weight_re_im(phase_re, phase_im, &
                                         num_cells, iatom, jatom, xkp(1:3, ikp), 1.0_dp, &
                                         cell, index_to_cell, hmat, particle_set)

               iatom_old = iatom
               jatom_old = jatom

            END IF

            contribution = wkp_ext*(phase_re*REAL(cfm_W_ikp_freq_j%local_data(irow, jcol)) + &
                                    phase_im*AIMAG(cfm_W_ikp_freq_j%local_data(irow, jcol)))

            fm_W_MIC_freq_j%local_data(irow, jcol) = fm_W_MIC_freq_j%local_data(irow, jcol) &
                                                     + contribution

         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE MIC_contribution_from_ikp

! **************************************************************************************************
!> \brief ...
!> \param xkp ...
!> \param ikp_start ...
!> \param ikp_end ...
!> \param grid ...
! **************************************************************************************************
   SUBROUTINE compute_xkp(xkp, ikp_start, ikp_end, grid)

      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: xkp
      INTEGER                                            :: ikp_start, ikp_end
      INTEGER, DIMENSION(3)                              :: grid

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'compute_xkp'

      INTEGER                                            :: handle, i, ix, iy, iz

      CALL timeset(routineN, handle)

      i = ikp_start
      DO ix = 1, grid(1)
         DO iy = 1, grid(2)
            DO iz = 1, grid(3)

               IF (i > ikp_end) CYCLE

               xkp(1, i) = REAL(2*ix - grid(1) - 1, KIND=dp)/(2._dp*REAL(grid(1), KIND=dp))
               xkp(2, i) = REAL(2*iy - grid(2) - 1, KIND=dp)/(2._dp*REAL(grid(2), KIND=dp))
               xkp(3, i) = REAL(2*iz - grid(3) - 1, KIND=dp)/(2._dp*REAL(grid(3), KIND=dp))
               i = i + 1

            END DO
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE compute_xkp

! **************************************************************************************************
!> \brief ...
!> \param kpoints ...
!> \param qs_env ...
! **************************************************************************************************
   SUBROUTINE kpoint_init_cell_index_simple(kpoints, qs_env)

      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(qs_environment_type), POINTER                 :: qs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'kpoint_init_cell_index_simple'

      INTEGER                                            :: handle, nimages
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_orb

      CALL timeset(routineN, handle)

      NULLIFY (para_env, sab_orb)
      CALL get_qs_env(qs_env=qs_env, para_env=para_env, sab_orb=sab_orb)
      CALL kpoint_init_cell_index(kpoints, sab_orb, para_env, nimages)

      CALL timestop(handle)

   END SUBROUTINE kpoint_init_cell_index_simple

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE soc(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'soc'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      ! V^SOC_µν^(α),R = ħ/2 < ϕ_µ cell O | sum_ℓ ΔV_ℓ^SO(r,r') L^(α) | ϕ_ν cell R>, α = x,y,z
      ! see Hartwigsen, Goedecker, Hutter, Eq.(18), (19) (doi.org/10.1103/PhysRevB.58.3641)
      CALL V_SOC_xyz_from_pseudopotential(qs_env, bs_env%mat_V_SOC_xyz)

      ! Calculate H^SOC_µν,σσ'(k) = sum_α V^SOC_µν^(α)(k)*Pauli-matrix^(α)_σσ'
      ! see Hartwigsen, Goedecker, Hutter, Eq.(18) (doi.org/10.1103/PhysRevB.58.3641)
      SELECT CASE (bs_env%gw_implementation)
      CASE (tensor_Gamma, tensor_Gamma_static_cohsex, ri_rs_Gamma, &
            ri_rs_Gamma_static_cohsex, ri_rs_non_periodic, ri_rs_non_periodic_static_cohsex)

         ! H^SOC_µν,σσ' = sum_α V^SOC_µν^(α)*Pauli-matrix^(α)_σσ'
         CALL H_KS_spinor_Gamma(bs_env)

      CASE (tensor_kp, ri_rs_kp)

         ! V^SOC_µν^(α),R -> V^SOC_µν^(α)(k); then calculate spinor H^SOC_µν,σσ'(k) (see above)
         CALL H_KS_spinor_kp(qs_env, bs_env)

      END SELECT

      CALL timestop(handle)

   END SUBROUTINE soc

! **************************************************************************************************
!> \brief ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE H_KS_spinor_Gamma(bs_env)

      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'H_KS_spinor_Gamma'

      INTEGER                                            :: handle, nao, s
      TYPE(cp_fm_struct_type), POINTER                   :: str

      CALL timeset(routineN, handle)

      CALL cp_fm_get_info(bs_env%fm_ks_Gamma(1), nrow_global=nao)

      ALLOCATE (bs_env%cfm_SOC_spinor_ao(1))
      CALL create_cfm_double(bs_env%cfm_SOC_spinor_ao(1), fm_orig=bs_env%fm_ks_Gamma(1))
      CALL cp_cfm_set_all(bs_env%cfm_SOC_spinor_ao(1), z_zero)

      str => bs_env%fm_ks_Gamma(1)%matrix_struct

      s = nao + 1

      ! careful: inside add_dbcsr_submat, mat_V_SOC_xyz is multiplied by i because the real matrix
      !          mat_V_SOC_xyz is antisymmetric as V_SOC matrix is purely imaginary and Hermitian
      ! V_x * sigma_x: sigma_x = ((0,1),(1,0))
      ! ud block (1,s): +i*V_x
      CALL add_dbcsr_submat(bs_env%cfm_SOC_spinor_ao(1), bs_env%mat_V_SOC_xyz(1, 1)%matrix, &
                            str, 1, s, z_one, .FALSE.)
      ! du block (s,1): +i*V_x
      CALL add_dbcsr_submat(bs_env%cfm_SOC_spinor_ao(1), bs_env%mat_V_SOC_xyz(1, 1)%matrix, &
                            str, s, 1, z_one, .FALSE.)

      ! V_y * sigma_y: sigma_y = ((0,-i),(i,0))
      ! ud block (1,s): i*(i*V_y) = -V_y  (extra gaussi factor)
      CALL add_dbcsr_submat(bs_env%cfm_SOC_spinor_ao(1), bs_env%mat_V_SOC_xyz(2, 1)%matrix, &
                            str, 1, s, gaussi, .FALSE.)
      ! du block (s,1): -i*(i*V_y) = +V_y  (extra -gaussi factor)
      CALL add_dbcsr_submat(bs_env%cfm_SOC_spinor_ao(1), bs_env%mat_V_SOC_xyz(2, 1)%matrix, &
                            str, s, 1, -gaussi, .FALSE.)

      ! V_z * sigma_z: sigma_z = ((1,0),(0,-1))
      ! uu block (1,1): +i*V_z
      CALL add_dbcsr_submat(bs_env%cfm_SOC_spinor_ao(1), bs_env%mat_V_SOC_xyz(3, 1)%matrix, &
                            str, 1, 1, z_one, .FALSE.)
      ! dd block (s,s): -i*V_z
      CALL add_dbcsr_submat(bs_env%cfm_SOC_spinor_ao(1), bs_env%mat_V_SOC_xyz(3, 1)%matrix, &
                            str, s, s, -z_one, .FALSE.)

      CALL timestop(handle)

   END SUBROUTINE H_KS_spinor_Gamma

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE H_KS_spinor_kp(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'H_KS_spinor_kp'

      INTEGER                                            :: handle, i_dim, ikp, n_spin, &
                                                            nkp_bs_and_DOS, s
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index_scf
      REAL(KIND=dp), DIMENSION(3)                        :: xkp
      TYPE(cp_cfm_type)                                  :: cfm_V_SOC_xyz_ikp
      TYPE(cp_fm_struct_type), POINTER                   :: str
      TYPE(kpoint_type), POINTER                         :: kpoints_scf
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl

      CALL timeset(routineN, handle)

      nkp_bs_and_DOS = bs_env%nkp_bs_and_DOS
      n_spin = bs_env%n_spin
      s = bs_env%n_ao + 1
      str => bs_env%cfm_ks_kp(1, 1)%matrix_struct

      CALL cp_cfm_create(cfm_V_SOC_xyz_ikp, bs_env%cfm_work_mo%matrix_struct)

      CALL alloc_cfm_double_array_1d(bs_env%cfm_SOC_spinor_ao, bs_env%cfm_ks_kp(1, 1), nkp_bs_and_DOS)

      CALL get_qs_env(qs_env, kpoints=kpoints_scf)

      NULLIFY (sab_nl)
      CALL get_kpoint_info(kpoints_scf, sab_nl=sab_nl, cell_to_index=cell_to_index_scf)

      DO i_dim = 1, 3

         DO ikp = 1, nkp_bs_and_DOS

            xkp(1:3) = bs_env%kpoints_DOS%xkp(1:3, ikp)

            CALL cp_cfm_set_all(cfm_V_SOC_xyz_ikp, z_zero)

            CALL rsmat_to_kp(bs_env%mat_V_SOC_xyz, i_dim, xkp, cell_to_index_scf, &
                             sab_nl, bs_env, cfm_V_SOC_xyz_ikp, imag_rs_mat=.TRUE.)

            ! multiply V_SOC with i because bs_env%mat_V_SOC_xyz stores imag. part (real part = 0)
            CALL cp_cfm_scale(gaussi, cfm_V_SOC_xyz_ikp)

            SELECT CASE (i_dim)
            CASE (1)
               ! add V^SOC_x * σ_x for σ_x = ( (0,1) (1,0) )
               CALL add_cfm_submat(bs_env%cfm_SOC_spinor_ao(ikp), cfm_V_SOC_xyz_ikp, 1, s)
               CALL add_cfm_submat(bs_env%cfm_SOC_spinor_ao(ikp), cfm_V_SOC_xyz_ikp, s, 1)
            CASE (2)
               ! add V^SOC_y * σ_y for σ_y = ( (0,-i) (i,0) )
               CALL cp_cfm_scale(gaussi, cfm_V_SOC_xyz_ikp)
               CALL add_cfm_submat(bs_env%cfm_SOC_spinor_ao(ikp), cfm_V_SOC_xyz_ikp, 1, s)
               CALL cp_cfm_scale(-z_one, cfm_V_SOC_xyz_ikp)
               CALL add_cfm_submat(bs_env%cfm_SOC_spinor_ao(ikp), cfm_V_SOC_xyz_ikp, s, 1)
            CASE (3)
               ! add V^SOC_z * σ_z for σ_z = ( (1,0) (0,1) )
               CALL add_cfm_submat(bs_env%cfm_SOC_spinor_ao(ikp), cfm_V_SOC_xyz_ikp, 1, 1)
               CALL cp_cfm_scale(-z_one, cfm_V_SOC_xyz_ikp)
               CALL add_cfm_submat(bs_env%cfm_SOC_spinor_ao(ikp), cfm_V_SOC_xyz_ikp, s, s)
            END SELECT

         END DO

      END DO ! ikp

      CALL cp_cfm_release(cfm_V_SOC_xyz_ikp)

      CALL timestop(handle)

   END SUBROUTINE H_KS_spinor_kp

! **************************************************************************************************
!> \brief ...
!> \param cfm_array ...
!> \param cfm_template ...
!> \param n ...
! **************************************************************************************************
   SUBROUTINE alloc_cfm_double_array_1d(cfm_array, cfm_template, n)
      TYPE(cp_cfm_type), ALLOCATABLE, DIMENSION(:)       :: cfm_array
      TYPE(cp_cfm_type)                                  :: cfm_template
      INTEGER                                            :: n

      CHARACTER(LEN=*), PARAMETER :: routineN = 'alloc_cfm_double_array_1d'

      INTEGER                                            :: handle, i

      CALL timeset(routineN, handle)

      ALLOCATE (cfm_array(n))
      DO i = 1, n
         CALL create_cfm_double(cfm_array(i), cfm_orig=cfm_template)
         CALL cp_cfm_set_all(cfm_array(i), z_zero)
      END DO

      CALL timestop(handle)

   END SUBROUTINE alloc_cfm_double_array_1d

! **************************************************************************************************
!> \brief ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE get_all_VBM_CBM_bandgaps(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'get_all_VBM_CBM_bandgaps'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      CALL get_VBM_CBM_bandgaps(bs_env%band_edges_scf, bs_env%eigenval_scf, bs_env)
      CALL get_VBM_CBM_bandgaps(bs_env%band_edges_GW, bs_env%eigenval_GW, bs_env)
      CALL get_VBM_CBM_bandgaps(bs_env%band_edges_HF, bs_env%eigenval_HF, bs_env)

      CALL check_qp_gap_sanity(bs_env)

      CALL check_scf_gw_level_ordering(bs_env)

      CALL timestop(handle)

   END SUBROUTINE get_all_VBM_CBM_bandgaps

! **************************************************************************************************
!> \brief Warn if the GW fundamental band gap is inverted or implausibly large, i.e. if the
!>        quasiparticle solve has produced a spectrum that cannot be physical.
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE check_qp_gap_sanity(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=default_string_length)               :: gw_label
      REAL(KIND=dp)                                      :: gap, gap_scf

      gw_label = gw_flavour_label(bs_env)

      gap = bs_env%band_edges_GW%IDBG
      gap_scf = bs_env%band_edges_scf%IDBG

      ! requiring a healthy SCF gap keeps the inversion test from firing on a genuine metal
      IF (gap < -eps_qp_gap .AND. gap_scf > eps_qp_gap) THEN
         CALL cp_warn(__LOCATION__, &
                      TRIM(gw_label)//" band gap is negative ("// &
                      TRIM(ADJUSTL(cp_to_string(gap*evolt, '(F12.3)')))//" eV): the quasiparticle "// &
                      "spectrum is inverted. Check numerical parameters.")
      ELSE IF (ABS(gap) > max_qp_gap) THEN
         CALL cp_warn(__LOCATION__, &
                      TRIM(gw_label)//" band gap is implausibly large ("// &
                      TRIM(ADJUSTL(cp_to_string(gap*evolt, '(F12.3)')))//" eV): the quasiparticle "// &
                      "solve has likely diverged. Check numerical parameters.")
      END IF

   END SUBROUTINE check_qp_gap_sanity

! **************************************************************************************************
!> \brief Check whether the GW correction reorders the frontier levels with respect to the SCF
!>        eigenvalues, i.e. whether the SCF HOMO (LUMO) is a different level than the GW HOMO
!>        (LUMO). If so, the SCF and GW band edges printed afterwards belong to different
!>        orbitals, which is easily overlooked => warn.
!>        Levels closer than eps_degeneracy in the SCF spectrum count as degenerate, i.e. their
!>        reordering by GW is not reported.
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE check_scf_gw_level_ordering(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'check_scf_gw_level_ordering'
      REAL(KIND=dp), PARAMETER                           :: eps_degeneracy = 1.0E-05_dp

      CHARACTER(LEN=default_string_length)               :: gw_label, level_gw, level_scf, &
                                                            spin_string
      CHARACTER(LEN=max_line_length)                     :: msg
      INTEGER                                            :: handle, homo, ispin, n_mo
      INTEGER, DIMENSION(2)                              :: loc_gw, loc_scf

      CALL timeset(routineN, handle)

      gw_label = gw_flavour_label(bs_env)

      n_mo = bs_env%n_ao

      DO ispin = 1, bs_env%n_spin

         homo = bs_env%n_occ(ispin)

         IF (bs_env%n_spin == 2) THEN
            WRITE (spin_string, '(A,I0,A)') " (spin ", ispin, ")"
         ELSE
            spin_string = ""
         END IF

         ! occupied levels: level carrying the SCF VBM versus level carrying the GW VBM
         loc_scf(:) = MAXLOC(bs_env%eigenval_scf(1:homo, :, ispin))
         loc_gw(:) = MAXLOC(bs_env%eigenval_GW(1:homo, :, ispin))

         ! only report a genuine reordering, not a permutation within a degenerate SCF shell
         IF (bs_env%eigenval_scf(loc_scf(1), loc_scf(2), ispin) - &
             bs_env%eigenval_scf(loc_gw(1), loc_gw(2), ispin) > eps_degeneracy) THEN

            CALL level_string(level_scf, loc_scf, bs_env)
            CALL level_string(level_gw, loc_gw, bs_env)

            msg = TRIM(gw_label)//" reorders the occupied levels"//TRIM(spin_string)// &
                  ": the SCF valence band maximum (SCF HOMO) is "//TRIM(level_scf)// &
                  ", whereas the "//TRIM(gw_label)//" valence band maximum ("// &
                  TRIM(gw_label)//" HOMO) is "//TRIM(level_gw)//". The SCF and "// &
                  TRIM(gw_label)//" band edges printed below therefore belong to different "// &
                  "orbitals; see the eigenvalues in the file bandstructure_SCF_and_G0W0."
            CPWARN(TRIM(msg))

         END IF

         ! empty levels: level carrying the SCF CBM versus level carrying the GW CBM
         loc_scf(:) = MINLOC(bs_env%eigenval_scf(homo + 1:n_mo, :, ispin))
         loc_gw(:) = MINLOC(bs_env%eigenval_GW(homo + 1:n_mo, :, ispin))
         loc_scf(1) = loc_scf(1) + homo
         loc_gw(1) = loc_gw(1) + homo

         IF (bs_env%eigenval_scf(loc_gw(1), loc_gw(2), ispin) - &
             bs_env%eigenval_scf(loc_scf(1), loc_scf(2), ispin) > eps_degeneracy) THEN

            CALL level_string(level_scf, loc_scf, bs_env)
            CALL level_string(level_gw, loc_gw, bs_env)

            msg = TRIM(gw_label)//" reorders the empty levels"//TRIM(spin_string)// &
                  ": the SCF conduction band minimum (SCF LUMO) is "//TRIM(level_scf)// &
                  ", whereas the "//TRIM(gw_label)//" conduction band minimum ("// &
                  TRIM(gw_label)//" LUMO) is "//TRIM(level_gw)//". The SCF and "// &
                  TRIM(gw_label)//" band edges printed below therefore belong to different "// &
                  "orbitals; see the eigenvalues in the file bandstructure_SCF_and_G0W0."
            CPWARN(TRIM(msg))

         END IF

      END DO

      CALL timestop(handle)

   END SUBROUTINE check_scf_gw_level_ordering

! **************************************************************************************************
!> \brief Human readable name of the level (i_mo, ikp) given as loc = [i_mo, ikp]
!> \param string ...
!> \param loc ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE level_string(string, loc, bs_env)

      CHARACTER(LEN=*), INTENT(OUT)                      :: string
      INTEGER, DIMENSION(2), INTENT(IN)                  :: loc
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      IF (bs_env%nkp_bs_and_DOS > 1) THEN
         WRITE (string, '(A,I0,A,I0)') "level ", loc(1), " at k-point ", loc(2)
      ELSE
         WRITE (string, '(A,I0)') "level ", loc(1)
      END IF

   END SUBROUTINE level_string

! **************************************************************************************************
!> \brief ...
!> \param band_edges ...
!> \param ev ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE get_VBM_CBM_bandgaps(band_edges, ev, bs_env)
      TYPE(band_edges_type)                              :: band_edges
      REAL(KIND=dp), DIMENSION(:, :, :)                  :: ev
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'get_VBM_CBM_bandgaps'

      INTEGER                                            :: handle, homo, homo_1, homo_2, ikp, &
                                                            ispin, lumo, lumo_1, lumo_2, n_mo
      REAL(KIND=dp)                                      :: E_CBM_at_ikp, E_VBM_at_ikp

      CALL timeset(routineN, handle)

      n_mo = bs_env%n_ao

      band_edges%DBG = 1000.0_dp

      SELECT CASE (bs_env%n_spin)
      CASE (1)
         homo = bs_env%n_occ(1)
         lumo = homo + 1
         band_edges%VBM = MAXVAL(ev(1:homo, :, 1))
         band_edges%CBM = MINVAL(ev(homo + 1:n_mo, :, 1))
      CASE (2)
         homo_1 = bs_env%n_occ(1)
         lumo_1 = homo_1 + 1
         homo_2 = bs_env%n_occ(2)
         lumo_2 = homo_2 + 1
         band_edges%VBM = MAX(MAXVAL(ev(1:homo_1, :, 1)), MAXVAL(ev(1:homo_2, :, 2)))
         band_edges%CBM = MIN(MINVAL(ev(homo_1 + 1:n_mo, :, 1)), MINVAL(ev(homo_2 + 1:n_mo, :, 2)))
      CASE DEFAULT
         CPABORT("Error with number of spins.")
      END SELECT

      band_edges%IDBG = band_edges%CBM - band_edges%VBM

      ! direct gap: lowest empty minus highest occupied level of both spin channels at the same k
      DO ikp = 1, bs_env%nkp_bs_and_DOS

         E_VBM_at_ikp = -1000.0_dp
         E_CBM_at_ikp = 1000.0_dp

         DO ispin = 1, bs_env%n_spin
            homo = bs_env%n_occ(ispin)
            E_VBM_at_ikp = MAX(E_VBM_at_ikp, MAXVAL(ev(1:homo, ikp, ispin)))
            E_CBM_at_ikp = MIN(E_CBM_at_ikp, MINVAL(ev(homo + 1:n_mo, ikp, ispin)))
         END DO

         band_edges%DBG = MIN(band_edges%DBG, E_CBM_at_ikp - E_VBM_at_ikp)

      END DO
      SELECT CASE (bs_env%n_spin)
      CASE (1)
         CALL get_fermi_level_1c(bs_env, ev(:, :, 1), &
                                 REAL(bs_env%n_electron(1), KIND=dp), &
                                 bs_env%spin_degeneracy, band_edges%VBM, band_edges%CBM, band_edges%E_fermi)
      CASE (2)
         CALL get_fermi_level_2c(bs_env, ev(:, :, 1:2), &
                                 REAL(bs_env%n_electron(1) + bs_env%n_electron(2), KIND=dp), &
                                 band_edges%VBM, band_edges%CBM, band_edges%E_fermi)
      END SELECT

      CALL timestop(handle)

   END SUBROUTINE get_VBM_CBM_bandgaps

! **************************************************************************************************
!> \brief Fermi level (chemical potential) for one set of band energies on the (weighted)
!>        DOS k-point mesh bs_env%kpoints_DOS (band-structure-path k-points carry wkp=0 and
!>        therefore do not contribute). Used both for a single spin-degenerate channel
!>        (n_spin=1, maxocc=bs_env%spin_degeneracy=2) and for the spin-orbit-coupled spinor
!>        space, where the two spins are already merged into one set of 2*n_ao states, each
!>        holding at most one electron (maxocc=1).
!>        IMPORTANT: Smearkp's T=0 bisection does *not* converge to the gap midpoint for a
!>        real (flat) gap: N(mu) is exactly n_el for every mu in [VBM,CBM), so the bisection
!>        exits on its very first probe, wherever that lands inside the gap, not at the
!>        midpoint. Therefore Smearkp is only invoked when bs_env%do_smear is active (a
!>        genuine metal, smeared with the ground-state SCF's &SMEAR settings); otherwise
!>        E_fermi = VBM (highest occupied eigenvalue), matching the convention ABINIT uses
!>        for its fixed-occupation-number case (occopt<3), rather than the gap midpoint.
!> \param bs_env ...
!> \param eigenval band energies (n_states, n_kpoints)
!> \param n_el target (weighted) number of occupied states
!> \param maxocc maximum occupation per state
!> \param VBM valence band maximum, used as E_fermi when bs_env%do_smear = .FALSE.
!> \param CBM conduction band minimum, used only to detect a wide gap
!> \param e_fermi ...
! **************************************************************************************************
   SUBROUTINE get_fermi_level_1c(bs_env, eigenval, n_el, maxocc, VBM, CBM, e_fermi)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), DIMENSION(:, :)                     :: eigenval
      REAL(KIND=dp)                                      :: n_el, maxocc, VBM, CBM, e_fermi

      REAL(KIND=dp), PARAMETER                           :: gap_smear_ratio = 20.0_dp

      REAL(KIND=dp)                                      :: kTS
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: f_occ

      IF (bs_env%do_smear .AND. .NOT. (CBM > VBM .AND. &
                                       CBM - VBM > gap_smear_ratio*bs_env%smear_width)) THEN
         ALLOCATE (f_occ(SIZE(eigenval, 1), SIZE(eigenval, 2)))
         CALL Smearkp(f_occ, e_fermi, kTS, eigenval, n_el, &
                      bs_env%kpoints_DOS%wkp(1:SIZE(eigenval, 2)), &
                      bs_env%smear_width, maxocc, bs_env%smear_method)
         DEALLOCATE (f_occ)
      ELSE
         e_fermi = VBM
      END IF

   END SUBROUTINE get_fermi_level_1c

! **************************************************************************************************
!> \brief Fermi level (chemical potential) shared across two spin channels with independent
!>        band energies but the same chemical potential (standard spin-polarized DFT); see
!>        get_fermi_level_1c for the k-point weighting and for why Smearkp2 is only used
!>        when bs_env%do_smear is active (E_fermi = VBM otherwise).
!> \param bs_env ...
!> \param eigenval band energies (n_states, n_kpoints, 2)
!> \param n_el target (weighted) total number of occupied states, summed over both spins
!> \param VBM valence band maximum, used as E_fermi when bs_env%do_smear = .FALSE.
!> \param CBM conduction band minimum, used only to detect a wide gap
!> \param e_fermi ...
! **************************************************************************************************
   SUBROUTINE get_fermi_level_2c(bs_env, eigenval, n_el, VBM, CBM, e_fermi)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), DIMENSION(:, :, :)                  :: eigenval
      REAL(KIND=dp)                                      :: n_el, VBM, CBM, e_fermi

      REAL(KIND=dp), PARAMETER                           :: gap_smear_ratio = 20.0_dp

      REAL(KIND=dp)                                      :: kTS
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: f_occ

      IF (bs_env%do_smear .AND. .NOT. (CBM > VBM .AND. &
                                       CBM - VBM > gap_smear_ratio*bs_env%smear_width)) THEN
         ALLOCATE (f_occ(SIZE(eigenval, 1), SIZE(eigenval, 2), 2))
         CALL Smearkp2(f_occ, e_fermi, kTS, eigenval, n_el, &
                       bs_env%kpoints_DOS%wkp(1:SIZE(eigenval, 2)), &
                       bs_env%smear_width, bs_env%smear_method)
         DEALLOCATE (f_occ)
      ELSE
         e_fermi = VBM
      END IF

   END SUBROUTINE get_fermi_level_2c

! **************************************************************************************************
!> \brief Name of the GW flavour that was requested, for printing
!> \param bs_env ...
!> \return ...
! **************************************************************************************************
   FUNCTION gw_flavour_label(bs_env) RESULT(label)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      CHARACTER(LEN=default_string_length)               :: label

      SELECT CASE (bs_env%gw_flavour)
      CASE (evGW0)
         label = "evGW0"
      CASE DEFAULT
         label = "G0W0"
      END SELECT
      SELECT CASE (bs_env%gw_implementation)
      CASE (tensor_Gamma_static_cohsex, ri_rs_Gamma_static_cohsex, &
            ri_rs_non_periodic_static_cohsex)
         label = "static COHSEX"
      END SELECT

   END FUNCTION gw_flavour_label

! **************************************************************************************************
!> \brief Spin texture of the SOC spinor states at one k-point, appended to file spin_texture_SOC.
!>        W = spinor eigenvectors in the AO basis (rows 1..n_ao: spin up), S = AO overlap,
!>        O_1 = 1 x S, O_2 = sigma_x x S, O_3 = sigma_y x S, O_4 = sigma_z x S.
!>        full spin   <S_a>_n   = <n|O_a|n> / <n|O_1|n>                    (units of hbar/2)
!>        weight      w_n       = Mulliken weight of state n on SPIN_TEXTURE_ATOMS
!>        proj. spin  <S_a>_n^A = Mulliken-projected <n|O_a|n> on SPIN_TEXTURE_ATOMS
!>        Two-fold degenerate states (e.g. Kramers pairs of inversion-symmetric slabs) are an
!>        arbitrary unitary mixture; with SPIN_TEXTURE_ATOMS they are rotated to the basis that
!>        diagonalizes w: first state = most localized on the atoms, second = least localized.
!>        Only <n|O|n> and <n|O|n+1> are needed: row sums of conj(W)*(O W) and conj(W)*(O W_shift),
!>        W_shift(:,j) = W(:,j+1). Groups of more than two degenerate states are printed unrotated
!>        (column deg = group size).
!>        Only the columns of W listed in bs_env%soc_wf_state_index hold eigenvectors: all 2*n_ao
!>        states for the untruncated SOC, the window states for SOC_DIAG_OCC/VIRT.
!> \param qs_env ...
!> \param bs_env ...
!> \param cfm_spinor_wf spinor eigenvectors in the AO basis (2*n_ao rows)
!> \param cfm_s_ao AO overlap matrix S(k) (n_ao x n_ao)
!> \param eigenval_spinor all 2*n_ao spinor eigenvalues, ascending
!> \param ikp_for_file ...
!> \param ikp ...
! **************************************************************************************************
   SUBROUTINE compute_and_write_spin_texture(qs_env, bs_env, cfm_spinor_wf, cfm_s_ao, &
                                             eigenval_spinor, ikp_for_file, ikp)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(cp_cfm_type)                                  :: cfm_spinor_wf, cfm_s_ao
      REAL(KIND=dp), DIMENSION(:)                        :: eigenval_spinor
      INTEGER                                            :: ikp_for_file, ikp

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_and_write_spin_texture'
      REAL(KIND=dp), PARAMETER                           :: degen_tol = 1.0E-5_dp

      CHARACTER(LEN=3)                                   :: occ_vir
      COMPLEX(KIND=dp)                                   :: w_conj, wx, wx_shift
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: c_full, c_t1, c_t2, d_full, d_proj
      COMPLEX(KIND=dp), DIMENSION(2, 2)                  :: M, U, V
      INTEGER                                            :: g, handle, i_global, i_row, iop, iunit, &
                                                            j, j_col, mu, n_ao, n_occ_spinor, &
                                                            ncol_local, nrow_local, nspinor, nwf
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atom_from_bf, deg
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      LOGICAL                                            :: do_proj
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eig_wf, mask
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: S_full, S_proj
      REAL(KIND=dp), DIMENSION(2)                        :: w_eig
      TYPE(cp_cfm_type)                                  :: cfm_op, cfm_w_shift, cfm_x, cfm_x_shift

      CALL timeset(routineN, handle)

      CPASSERT(ALLOCATED(bs_env%soc_wf_state_index))
      n_ao = bs_env%n_ao
      nspinor = 2*n_ao
      ! number of valid eigenvector columns of W and their eigenvalues (ascending)
      nwf = SIZE(bs_env%soc_wf_state_index)
      ALLOCATE (eig_wf(nwf))
      eig_wf(:) = eigenval_spinor(bs_env%soc_wf_state_index(:))
      do_proj = ALLOCATED(bs_env%spin_texture_atoms)

      ! 1. mask(mu) = 1 if AO mu sits on one of SPIN_TEXTURE_ATOMS
      ALLOCATE (mask(n_ao))
      mask(:) = 0.0_dp
      IF (do_proj) THEN
         ALLOCATE (atom_from_bf(n_ao))
         CALL get_atom_index_from_basis_function_index(qs_env, atom_from_bf, n_ao, "ORB")
         DO mu = 1, n_ao
            IF (ANY(bs_env%spin_texture_atoms(:) == atom_from_bf(mu))) mask(mu) = 1.0_dp
         END DO
         DEALLOCATE (atom_from_bf)
      END IF

      ! 2. W_shift(:, j) = W(:, j+1) for j < nwf, all other columns zero
      CALL cp_cfm_create(cfm_op, cfm_spinor_wf%matrix_struct)
      CALL cp_cfm_create(cfm_x, cfm_spinor_wf%matrix_struct)
      CALL cp_cfm_create(cfm_x_shift, cfm_spinor_wf%matrix_struct)
      CALL cp_cfm_create(cfm_w_shift, cfm_spinor_wf%matrix_struct)
      CALL cp_cfm_set_all(cfm_w_shift, z_zero)
      IF (nwf > 1) CALL cp_cfm_to_cfm(cfm_spinor_wf, cfm_w_shift, nwf - 1, source_start=2, target_start=1)

      CALL cp_cfm_get_info(matrix=cfm_spinor_wf, nrow_local=nrow_local, ncol_local=ncol_local, &
                           row_indices=row_indices, col_indices=col_indices)

      ! d_full(j,op) = <j|O|j>,  c_full(j,op) = <j|O|j+1>                      (all AOs)
      ! d_proj(j,op) = sum_{mu in A} conj(W_mu,j)   (O W)_mu,j
      ! c_t1(j,op)   = sum_{mu in A} conj(W_mu,j)   (O W)_mu,j+1
      ! c_t2(j,op)   = sum_{mu in A} conj(W_mu,j+1) (O W)_mu,j
      ALLOCATE (d_full(nwf, 4), c_full(nwf, 4), d_proj(nwf, 4), c_t1(nwf, 4), c_t2(nwf, 4))
      d_full(:, :) = z_zero
      c_full(:, :) = z_zero
      d_proj(:, :) = z_zero
      c_t1(:, :) = z_zero
      c_t2(:, :) = z_zero

      DO iop = 1, 4
         ! 3. operator O_iop in the spinor AO basis
         CALL cp_cfm_set_all(cfm_op, z_zero)
         SELECT CASE (iop)
         CASE (1) ! 1 x S
            CALL add_cfm_submat(cfm_op, cfm_s_ao, 1, 1, z_one)
            CALL add_cfm_submat(cfm_op, cfm_s_ao, n_ao + 1, n_ao + 1, z_one)
         CASE (2) ! sigma_x x S = [[0, S], [S, 0]]
            CALL add_cfm_submat(cfm_op, cfm_s_ao, 1, n_ao + 1, z_one)
            CALL add_cfm_submat(cfm_op, cfm_s_ao, n_ao + 1, 1, z_one)
         CASE (3) ! sigma_y x S = [[0, -iS], [iS, 0]]
            CALL add_cfm_submat(cfm_op, cfm_s_ao, 1, n_ao + 1, -gaussi)
            CALL add_cfm_submat(cfm_op, cfm_s_ao, n_ao + 1, 1, gaussi)
         CASE (4) ! sigma_z x S = [[S, 0], [0, -S]]
            CALL add_cfm_submat(cfm_op, cfm_s_ao, 1, 1, z_one)
            CALL add_cfm_submat(cfm_op, cfm_s_ao, n_ao + 1, n_ao + 1, -z_one)
         END SELECT

         ! 4. X = O W,  X_shift = O W_shift  (X_shift(:, j) = X(:, j+1)), valid columns only
         CALL parallel_gemm('N', 'N', nspinor, nwf, nspinor, z_one, cfm_op, cfm_spinor_wf, &
                            z_zero, cfm_x)
         CALL parallel_gemm('N', 'N', nspinor, nwf, nspinor, z_one, cfm_op, cfm_w_shift, &
                            z_zero, cfm_x_shift)

         ! 5. local row sums (same distribution for W, W_shift, X, X_shift)
         DO j_col = 1, ncol_local
            j = col_indices(j_col)
            IF (j > nwf) CYCLE
            DO i_row = 1, nrow_local
               i_global = row_indices(i_row)
               mu = i_global
               IF (mu > n_ao) mu = mu - n_ao
               w_conj = CONJG(cfm_spinor_wf%local_data(i_row, j_col))
               wx = w_conj*cfm_x%local_data(i_row, j_col)
               wx_shift = w_conj*cfm_x_shift%local_data(i_row, j_col)
               d_full(j, iop) = d_full(j, iop) + wx
               c_full(j, iop) = c_full(j, iop) + wx_shift
               IF (mask(mu) > 0.5_dp) THEN
                  d_proj(j, iop) = d_proj(j, iop) + wx
                  c_t1(j, iop) = c_t1(j, iop) + wx_shift
                  c_t2(j, iop) = c_t2(j, iop) + &
                                 CONJG(cfm_w_shift%local_data(i_row, j_col))*cfm_x%local_data(i_row, j_col)
               END IF
            END DO
         END DO
      END DO

      CALL cfm_spinor_wf%matrix_struct%para_env%sum(d_full)
      CALL cfm_spinor_wf%matrix_struct%para_env%sum(c_full)
      CALL cfm_spinor_wf%matrix_struct%para_env%sum(d_proj)
      CALL cfm_spinor_wf%matrix_struct%para_env%sum(c_t1)
      CALL cfm_spinor_wf%matrix_struct%para_env%sum(c_t2)

      ! The spinor SOC Hamiltonian (H_KS_spinor_Gamma/_kp) equals sigma_y H^SOC sigma_y, i.e. its
      ! spinor basis is rotated by 180 deg about y. In that basis the physical spin is
      ! sigma_y (sigma_x, sigma_y, sigma_z) sigma_y = (-sigma_x, sigma_y, -sigma_z).
      d_full(:, 2) = -d_full(:, 2)
      d_full(:, 4) = -d_full(:, 4)
      c_full(:, 2) = -c_full(:, 2)
      c_full(:, 4) = -c_full(:, 4)
      d_proj(:, 2) = -d_proj(:, 2)
      d_proj(:, 4) = -d_proj(:, 4)
      c_t1(:, 2) = -c_t1(:, 2)
      c_t1(:, 4) = -c_t1(:, 4)
      c_t2(:, 2) = -c_t2(:, 2)
      c_t2(:, 4) = -c_t2(:, 4)

      CALL cp_cfm_release(cfm_op)
      CALL cp_cfm_release(cfm_x)
      CALL cp_cfm_release(cfm_x_shift)
      CALL cp_cfm_release(cfm_w_shift)

      IF (bs_env%para_env%is_source()) THEN

         ! 6. degenerate groups; rotate pairs to the eigenbasis of the weight on the atoms
         ALLOCATE (S_full(nwf, 4), S_proj(nwf, 4), deg(nwf))
         j = 1
         DO WHILE (j <= nwf)
            g = 1
            DO WHILE (j + g <= nwf)
               IF (ABS(eig_wf(j + g) - eig_wf(j)) > degen_tol) EXIT
               g = g + 1
            END DO
            deg(j:j + g - 1) = g

            IF (g == 2 .AND. do_proj) THEN
               ! 2x2 weight matrix on the atoms (Hermitian part of the Mulliken block)
               M(1, 1) = REAL(d_proj(j, 1), KIND=dp)
               M(2, 2) = REAL(d_proj(j + 1, 1), KIND=dp)
               M(1, 2) = 0.5_dp*(c_t1(j, 1) + CONJG(c_t2(j, 1)))
               M(2, 1) = CONJG(M(1, 2))
               CALL diag_complex(M, V, w_eig)   ! ascending weight
               U(:, 1) = V(:, 2)                ! most localized on the atoms first
               U(:, 2) = V(:, 1)
               DO iop = 1, 4
                  M(1, 1) = REAL(d_full(j, iop), KIND=dp)
                  M(2, 2) = REAL(d_full(j + 1, iop), KIND=dp)
                  M(1, 2) = c_full(j, iop)
                  M(2, 1) = CONJG(M(1, 2))
                  M = MATMUL(CONJG(TRANSPOSE(U)), MATMUL(M, U))
                  S_full(j, iop) = REAL(M(1, 1), KIND=dp)
                  S_full(j + 1, iop) = REAL(M(2, 2), KIND=dp)

                  M(1, 1) = REAL(d_proj(j, iop), KIND=dp)
                  M(2, 2) = REAL(d_proj(j + 1, iop), KIND=dp)
                  M(1, 2) = 0.5_dp*(c_t1(j, iop) + CONJG(c_t2(j, iop)))
                  M(2, 1) = CONJG(M(1, 2))
                  M = MATMUL(CONJG(TRANSPOSE(U)), MATMUL(M, U))
                  S_proj(j, iop) = REAL(M(1, 1), KIND=dp)
                  S_proj(j + 1, iop) = REAL(M(2, 2), KIND=dp)
               END DO
            ELSE
               S_full(j:j + g - 1, :) = REAL(d_full(j:j + g - 1, :), KIND=dp)
               S_proj(j:j + g - 1, :) = REAL(d_proj(j:j + g - 1, :), KIND=dp)
            END IF
            j = j + g
         END DO

         ! 7. write
         IF (ikp_for_file == 1) THEN
            CALL open_file("spin_texture_SOC", unit_number=iunit, file_status="REPLACE", &
                           file_action="WRITE")
         ELSE
            CALL open_file("spin_texture_SOC", unit_number=iunit, file_status="OLD", &
                           file_action="WRITE", file_position="APPEND")
         END IF
         WRITE (iunit, "(A)") " "
         WRITE (iunit, "(A10,I7,A25,3F12.7)") "kpoint: ", ikp_for_file, "coordinate: ", &
            bs_env%kpoints_DOS%xkp(:, ikp)
         WRITE (iunit, "(A)") " "
         WRITE (iunit, "(A5,A8,A4,A16,7A10)") "n", "", "deg", "E (eV)", "<S_x>", "<S_y>", "<S_z>", &
            "w_A", "<S_x>_A", "<S_y>_A", "<S_z>_A"
         n_occ_spinor = bs_env%n_occ(1) + bs_env%n_occ(bs_env%n_spin)
         DO j = 1, nwf
            occ_vir = 'vir'
            IF (bs_env%soc_wf_state_index(j) <= n_occ_spinor) occ_vir = 'occ'
            WRITE (iunit, "(I8,3A,I4,F16.6,7F10.5)") bs_env%soc_wf_state_index(j), ' (', occ_vir, &
               ') ', deg(j), eig_wf(j)*evolt, S_full(j, 2:4)/S_full(j, 1), S_proj(j, 1), S_proj(j, 2:4)
         END DO
         CALL close_file(iunit)
         DEALLOCATE (S_full, S_proj, deg)
      END IF

      DEALLOCATE (mask, eig_wf, d_full, c_full, d_proj, c_t1, c_t2)
      CALL timestop(handle)

   END SUBROUTINE compute_and_write_spin_texture

! **************************************************************************************************
!> \brief Occupation f of a state with energy ε - μ: at T = 0 f = 1 below and f = 0 above the Fermi level,
!>        at the electronic temperature k_B T the Fermi-Dirac occupation f = 1/(e^{(ε-μ)/k_BT} + 1).
!>        The empty part is 1 - f(ε-μ) = f(μ-ε).
!> \param energy ε - μ
!> \param kT k_B T
!> \param temperature zero_temperature or finite_temperature
!> \return f
! **************************************************************************************************
   ELEMENTAL FUNCTION orbital_occupation(energy, kT, temperature) RESULT(occupation)
      REAL(KIND=dp), INTENT(IN)                          :: energy, kT
      INTEGER, INTENT(IN)                                :: temperature
      REAL(KIND=dp)                                      :: occupation

      SELECT CASE (temperature)
      CASE (zero_temperature)
         occupation = MERGE(1.0_dp, 0.0_dp, energy < 0.0_dp)
      CASE (finite_temperature)
         ! no overflow of e^{(ε-μ)/k_BT} for either sign of ε - μ
         IF (energy <= 0.0_dp) THEN
            occupation = 1.0_dp/(1.0_dp + EXP(energy/kT))
         ELSE
            occupation = EXP(-energy/kT)/(1.0_dp + EXP(-energy/kT))
         END IF
      END SELECT

   END FUNCTION orbital_occupation

! **************************************************************************************************
!> \brief Bands of G: G(-iτ) is a sum over the bands 1, ..., last_occupied and G(+iτ) over
!>        first_empty, ..., n_ao. At T = 0: last_occupied = n_occ, first_empty = n_occ + 1. At the
!>        electronic temperature, last_occupied is the last band whose weight f e^{τ(ε-μ)} in
!>        G(-iτ) is above e^{-2 stabilize_exp} at any k point and time point (below this weight a
!>        band is left out of G), first_empty the first band with such a weight
!>        (1-f) e^{-τ(ε-μ)} in G(+iτ). The weights are monotonic in τ and are checked at the
!>        smallest and the largest time point.
!> \param bs_env ...
!> \param eigenvalues ε_nk of spin ispin
!> \param ispin ...
!> \param last_occupied ...
!> \param first_empty ...
! **************************************************************************************************
   SUBROUTINE occupied_and_empty_band_range(bs_env, eigenvalues, ispin, last_occupied, first_empty)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: eigenvalues(:, :)
      INTEGER, INTENT(IN)                                :: ispin
      INTEGER, INTENT(OUT)                               :: last_occupied, first_empty

      INTEGER                                            :: i_tau, n
      REAL(KIND=dp)                                      :: tau(2), xi(SIZE(eigenvalues, 2))

      SELECT CASE (bs_env%temperature)
      CASE (zero_temperature)
         last_occupied = bs_env%n_occ(ispin)
         first_empty = bs_env%n_occ(ispin) + 1
      CASE (finite_temperature)
         tau(:) = [MINVAL(bs_env%time_frequency_grid%imaginary_time), &
                   MAXVAL(bs_env%time_frequency_grid%imaginary_time)]
         last_occupied = 0
         first_empty = bs_env%n_ao + 1
         DO n = 1, bs_env%n_ao
            xi(:) = eigenvalues(n, :) - bs_env%e_fermi(ispin)
            DO i_tau = 1, 2
               IF (ANY(green_function_half_exponent(bs_env, xi, tau(i_tau)) < &
                       bs_env%stabilize_exp)) last_occupied = n
               IF (ANY(green_function_half_exponent(bs_env, -xi, tau(i_tau)) < &
                       bs_env%stabilize_exp)) first_empty = MIN(first_empty, n)
            END DO
         END DO
      END SELECT

   END SUBROUTINE occupied_and_empty_band_range

! **************************************************************************************************
!> \brief Number of states below the chemical potential at one k point: n_occ at T = 0, the number
!>        of ε_nk < μ at the electronic temperature k_B T. These states are continued analytically
!>        from the lower, the others from the upper half of the complex frequency plane.
!> \param bs_env ...
!> \param eigenvalues ε_nk of one k point and spin, in ascending order
!> \param ispin ...
!> \return ...
! **************************************************************************************************
   FUNCTION states_below_chemical_potential(bs_env, eigenvalues, ispin) RESULT(n_below)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: eigenvalues(:)
      INTEGER, INTENT(IN)                                :: ispin
      INTEGER                                            :: n_below

      SELECT CASE (bs_env%temperature)
      CASE (zero_temperature)
         n_below = bs_env%n_occ(ispin)
      CASE (finite_temperature)
         n_below = COUNT(eigenvalues < bs_env%e_fermi(ispin))
      END SELECT

   END FUNCTION states_below_chemical_potential

! **************************************************************************************************
!> \brief Half exponent h of the weight of a band in G at the electronic temperature of bs_env:
!>        e^{-2h} = f(y) e^{τy} with y = ε - μ for G(-iτ) (occupied part) and y = μ - ε for G(+iτ)
!>        (empty part, 1 - f(ε-μ) = f(μ-ε)); at T = 0 h = |τ(ε-μ)|/2 for the states with y < 0.
!>        Written as -[τy + ln f(y)]/2 without overflow, and HUGE/4 for f = 0.
!> \param bs_env ...
!> \param energy y
!> \param tau ...
!> \return h
! **************************************************************************************************
   ELEMENTAL FUNCTION green_function_half_exponent(bs_env, energy, tau) RESULT(half_exponent)
      TYPE(post_scf_bandstructure_type), INTENT(IN)      :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: energy, tau
      REAL(KIND=dp)                                      :: half_exponent

      REAL(KIND=dp)                                      :: occupation

      occupation = orbital_occupation(energy, bs_env%kT, bs_env%temperature)
      IF (occupation > 0.0_dp) THEN
         half_exponent = -0.5_dp*(tau*energy + LOG(occupation))
      ELSE
         half_exponent = 0.25_dp*HUGE(1.0_dp)
      END IF

   END FUNCTION green_function_half_exponent

END MODULE post_scf_bandstructure_utils
