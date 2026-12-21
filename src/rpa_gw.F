!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Routines for GW, continuous development [Jan Wilhelm]
!> \par History
!>      03.2019 created [Frederick Stein]
!>      12.2022 added periodic GW routines [Jan Wilhelm]
! **************************************************************************************************
MODULE rpa_gw
   USE atomic_kind_types,               ONLY: atomic_kind_type
   USE basis_set_types,                 ONLY: gto_basis_set_p_type,&
                                              gto_basis_set_type
   USE bse_full_diag,                   ONLY: create_B,&
                                              create_hermitian_form_rpa
   USE bse_types,                       ONLY: bse_env_type
   USE cell_types,                      ONLY: cell_type,&
                                              get_cell
   USE core_ppnl,                       ONLY: build_core_ppnl
   USE cp_cfm_basic_linalg,             ONLY: cp_cfm_scale,&
                                              cp_cfm_scale_and_add,&
                                              cp_cfm_scale_and_add_fm,&
                                              cp_cfm_transpose
   USE cp_cfm_diag,                     ONLY: cp_cfm_geeig_canon
   USE cp_cfm_types,                    ONLY: &
        cp_cfm_copy_general, cp_cfm_create, cp_cfm_get_info, cp_cfm_release, cp_cfm_set_all, &
        cp_cfm_to_cfm, cp_cfm_to_fm, cp_cfm_type, cp_fm_to_cfm
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_copy, dbcsr_create, dbcsr_desymmetrize, dbcsr_filter, dbcsr_get_info, dbcsr_init_p, &
        dbcsr_iterator_blocks_left, dbcsr_iterator_next_block, dbcsr_iterator_start, &
        dbcsr_iterator_stop, dbcsr_iterator_type, dbcsr_multiply, dbcsr_p_type, dbcsr_release, &
        dbcsr_release_p, dbcsr_scale, dbcsr_set, dbcsr_type, dbcsr_type_antisymmetric, &
        dbcsr_type_no_symmetry
   USE cp_dbcsr_contrib,                ONLY: dbcsr_add_on_diag,&
                                              dbcsr_scale_by_vector
   USE cp_dbcsr_cp2k_link,              ONLY: cp_dbcsr_alloc_block_from_nbl,&
                                              cp_dbcsr_create_set_from_nbl
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm,&
                                              copy_fm_to_dbcsr,&
                                              dbcsr_allocate_matrix_set,&
                                              dbcsr_deallocate_matrix_set
   USE cp_files,                        ONLY: close_file,&
                                              open_file
   USE cp_fm_basic_linalg,              ONLY: cp_fm_add_on_diag,&
                                              cp_fm_column_scale,&
                                              cp_fm_scale_and_add,&
                                              cp_fm_uplo_to_full
   USE cp_fm_cholesky,                  ONLY: cp_fm_cholesky_decompose,&
                                              cp_fm_cholesky_invert
   USE cp_fm_diag,                      ONLY: choose_eigv_solver,&
                                              cp_fm_syevd
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: &
        cp_fm_copy_general, cp_fm_create, cp_fm_get_info, cp_fm_release, cp_fm_set_all, &
        cp_fm_to_fm, cp_fm_to_fm_submat, cp_fm_to_fm_submat_general, cp_fm_type
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_get_default_unit_nr,&
                                              cp_logger_type
   USE cp_output_handling,              ONLY: cp_print_key_finished_output,&
                                              cp_print_key_unit_nr
   USE cp_realspace_grid_cube,          ONLY: cp_pw_to_cube
   USE dbt_api,                         ONLY: &
        dbt_batched_contract_finalize, dbt_batched_contract_init, dbt_clear, dbt_contract, &
        dbt_copy, dbt_copy_matrix_to_tensor, dbt_copy_tensor_to_matrix, dbt_create, dbt_destroy, &
        dbt_get_block, dbt_get_info, dbt_iterator_blocks_left, dbt_iterator_next_block, &
        dbt_iterator_start, dbt_iterator_stop, dbt_iterator_type, dbt_nblks_total, &
        dbt_pgrid_create, dbt_pgrid_destroy, dbt_pgrid_type, dbt_type
   USE gw_peak_weighted,                ONLY: peak_weighted_grid,&
                                              peak_weighted_grid_size,&
                                              peak_weighted_mean
   USE gw_utils_nevanlinna,             ONLY: nevanlinna_create,&
                                              nevanlinna_evaluate,&
                                              nevanlinna_evaluate_real_grid,&
                                              nevanlinna_release,&
                                              nevanlinna_type
   ! not via bandstructure_api: it depends on rpa_gw, a module cycle
   USE hfx_types,                       ONLY: block_ind_type,&
                                              dealloc_containers,&
                                              hfx_compression_type
   USE input_constants,                 ONLY: &
        bse_screening_rpa, bse_singlet, gw_ac_nevanlinna, gw_ac_pade, gw_pade_approx, &
        gw_two_pole_model, ri_rpa_g0w0_crossing_bisection, ri_rpa_g0w0_crossing_newton, &
        ri_rpa_g0w0_crossing_z_shot, soc_none
   USE input_section_types,             ONLY: section_vals_get_subs_vals,&
                                              section_vals_type
   USE kinds,                           ONLY: dp
   USE kpoint_k_r_trafo_simple,         ONLY: fm_gamma_to_kp
   USE kpoint_methods,                  ONLY: kpoint_density_matrices,&
                                              kpoint_density_transform,&
                                              kpoint_init_cell_index
   USE kpoint_types,                    ONLY: get_kpoint_info,&
                                              kpoint_create,&
                                              kpoint_release,&
                                              kpoint_sym_create,&
                                              kpoint_type
   USE machine,                         ONLY: m_walltime
   USE mathconstants,                   ONLY: fourpi,&
                                              gaussi,&
                                              pi,&
                                              twopi,&
                                              z_one,&
                                              z_zero
   USE message_passing,                 ONLY: mp_para_env_type
   USE mp2_types,                       ONLY: mp2_type,&
                                              one_dim_real_array,&
                                              ri_g0w0_type,&
                                              two_dim_int_array
   USE parallel_gemm_api,               ONLY: contract_ABA_diag,&
                                              parallel_gemm
   USE particle_list_types,             ONLY: particle_list_type
   USE particle_types,                  ONLY: particle_type
   USE physcon,                         ONLY: evolt
   USE pw_env_types,                    ONLY: pw_env_get,&
                                              pw_env_type
   USE pw_methods,                      ONLY: pw_axpy,&
                                              pw_scale,&
                                              pw_zero
   USE pw_pool_types,                   ONLY: pw_pool_type
   USE pw_types,                        ONLY: pw_c1d_gs_type,&
                                              pw_r3d_rs_type
   USE qs_band_structure,               ONLY: calculate_kp_orbitals
   USE qs_collocate_density,            ONLY: calculate_rho_elec
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_env_release,&
                                              qs_environment_type
   USE qs_force_types,                  ONLY: qs_force_type
   USE qs_gamma2kp,                     ONLY: create_kp_from_gamma
   USE qs_integral_utils,               ONLY: basis_set_list_setup
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              qs_kind_type
   USE qs_ks_types,                     ONLY: qs_ks_env_type
   USE qs_mo_types,                     ONLY: get_mo_set
   USE qs_moments,                      ONLY: build_berry_moment_matrix
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type,&
                                              release_neighbor_list_sets
   USE qs_neighbor_lists,               ONLY: setup_neighbor_list
   USE qs_overlap,                      ONLY: build_overlap_matrix_simple
   USE qs_scf_types,                    ONLY: qs_scf_env_type
   USE qs_subsys_types,                 ONLY: qs_subsys_get,&
                                              qs_subsys_type
   USE qs_tensors,                      ONLY: decompress_tensor
   USE qs_tensors_types,                ONLY: create_2c_tensor
   USE rpa_gw_ic,                       ONLY: apply_ic_corr
   USE rpa_gw_im_time_util,             ONLY: get_atom_index_from_basis_function_index,&
                                              get_tensor_3c_overl_int_gw
   USE rpa_gw_kpoints_util,             ONLY: mat_kp_from_mat_gamma
   USE rpa_im_time,                     ONLY: compute_gamma_propagator,&
                                              compute_periodic_dm,&
                                              create_propagator_matrix_set,&
                                              propagator_sector_occupied,&
                                              propagator_sector_virtual
   USE scf_control_types,               ONLY: scf_control_type
   USE time_frequency_grids,            ONLY: negative_time,&
                                              positive_time,&
                                              time_frequency_grid_type,&
                                              transform_time_to_frequency
   USE util,                            ONLY: sort
   USE virial_types,                    ONLY: virial_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'rpa_gw'

   PUBLIC :: allocate_matrices_gw_im_time, allocate_matrices_gw, compute_GW_self_energy, &
             compute_QP_energies, deallocate_matrices_gw_im_time, deallocate_matrices_gw, &
             compute_minus_vxc_kpoints, trafo_to_mo_and_kpoints, get_fermi_level_offset, &
             compute_W_cubic_GW, continuation_pade

   TYPE exact_rpa_modes_type
      TYPE(cp_fm_type)                                   :: fm_T, fm_U, fm_nm, fm_G, fm_H
      REAL(KIND=dp), ALLOCATABLE                         :: excitation_sq(:)
   END TYPE exact_rpa_modes_type

CONTAINS

! **************************************************************************************************
!> \brief ...
!> \param gw_corr_lev_occ ...
!> \param gw_corr_lev_virt ...
!> \param homo ...
!> \param nmo ...
!> \param num_integ_points ...
!> \param unit_nr ...
!> \param RI_blk_sizes ...
!> \param do_ic_model ...
!> \param para_env ...
!> \param fm_mat_W ...
!> \param fm_mat_Q ...
!> \param mo_coeff ...
!> \param t_3c_overl_int_ao_mo ...
!> \param t_3c_O_mo_compressed ...
!> \param t_3c_O_mo_ind ...
!> \param t_3c_overl_int_gw_RI ...
!> \param t_3c_overl_int_gw_AO ...
!> \param starts_array_mc ...
!> \param ends_array_mc ...
!> \param t_3c_overl_nnP_ic ...
!> \param t_3c_overl_nnP_ic_reflected ...
!> \param matrix_s ...
!> \param mat_W ...
!> \param t_3c_overl_int ...
!> \param t_3c_O_compressed ...
!> \param t_3c_O_ind ...
!> \param qs_env ...
! **************************************************************************************************
   SUBROUTINE allocate_matrices_gw_im_time(gw_corr_lev_occ, gw_corr_lev_virt, homo, nmo, &
                                           num_integ_points, unit_nr, &
                                           RI_blk_sizes, do_ic_model, &
                                           para_env, fm_mat_W, fm_mat_Q, &
                                           mo_coeff, &
                                           t_3c_overl_int_ao_mo, t_3c_O_mo_compressed, t_3c_O_mo_ind, &
                                           t_3c_overl_int_gw_RI, t_3c_overl_int_gw_AO, &
                                           starts_array_mc, ends_array_mc, &
                                           t_3c_overl_nnP_ic, t_3c_overl_nnP_ic_reflected, &
                                           matrix_s, mat_W, t_3c_overl_int, &
                                           t_3c_O_compressed, t_3c_O_ind, &
                                           qs_env)

      INTEGER, DIMENSION(:), INTENT(IN)                  :: gw_corr_lev_occ, gw_corr_lev_virt, homo
      INTEGER, INTENT(IN)                                :: nmo, num_integ_points, unit_nr
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: RI_blk_sizes
      LOGICAL, INTENT(IN)                                :: do_ic_model
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: fm_mat_W
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_mat_Q
      TYPE(cp_fm_type), DIMENSION(:), INTENT(IN)         :: mo_coeff
      TYPE(dbt_type)                                     :: t_3c_overl_int_ao_mo
      TYPE(hfx_compression_type), ALLOCATABLE, &
         DIMENSION(:)                                    :: t_3c_O_mo_compressed
      TYPE(two_dim_int_array), ALLOCATABLE, &
         DIMENSION(:), INTENT(OUT)                       :: t_3c_O_mo_ind
      TYPE(dbt_type), ALLOCATABLE, DIMENSION(:), &
         INTENT(INOUT)                                   :: t_3c_overl_int_gw_RI, &
                                                            t_3c_overl_int_gw_AO
      INTEGER, DIMENSION(:), INTENT(IN)                  :: starts_array_mc, ends_array_mc
      TYPE(dbt_type), ALLOCATABLE, DIMENSION(:), &
         INTENT(INOUT)                                   :: t_3c_overl_nnP_ic, &
                                                            t_3c_overl_nnP_ic_reflected
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s
      TYPE(dbcsr_type), POINTER                          :: mat_W
      TYPE(dbt_type), DIMENSION(:, :)                    :: t_3c_overl_int
      TYPE(hfx_compression_type), DIMENSION(:, :, :)     :: t_3c_O_compressed
      TYPE(block_ind_type), DIMENSION(:, :, :)           :: t_3c_O_ind
      TYPE(qs_environment_type), POINTER                 :: qs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'allocate_matrices_gw_im_time'

      INTEGER                                            :: handle, jquad, nspins
      LOGICAL                                            :: my_open_shell
      TYPE(dbt_type)                                     :: t_3c_overl_int_ao_mo_beta

      CALL timeset(routineN, handle)

      nspins = SIZE(homo)
      my_open_shell = (nspins == 2)

      ALLOCATE (t_3c_O_mo_ind(nspins), t_3c_overl_int_gw_AO(nspins), t_3c_overl_int_gw_RI(nspins), &
                t_3c_overl_nnP_ic(nspins), t_3c_overl_nnP_ic_reflected(nspins), t_3c_O_mo_compressed(nspins))
      CALL get_tensor_3c_overl_int_gw(t_3c_overl_int, &
                                      t_3c_O_compressed, t_3c_O_ind, &
                                      t_3c_overl_int_ao_mo, t_3c_O_mo_compressed(1), t_3c_O_mo_ind(1)%array, &
                                      t_3c_overl_int_gw_RI(1), t_3c_overl_int_gw_AO(1), &
                                      starts_array_mc, ends_array_mc, &
                                      mo_coeff(1), matrix_s, &
                                      gw_corr_lev_occ(1), gw_corr_lev_virt(1), homo(1), nmo, &
                                      para_env, &
                                      do_ic_model, &
                                      t_3c_overl_nnP_ic(1), t_3c_overl_nnP_ic_reflected(1), &
                                      qs_env, unit_nr, do_alpha=.TRUE.)

      IF (my_open_shell) THEN

         CALL get_tensor_3c_overl_int_gw(t_3c_overl_int, &
                                         t_3c_O_compressed, t_3c_O_ind, &
                                         t_3c_overl_int_ao_mo_beta, t_3c_O_mo_compressed(2), t_3c_O_mo_ind(2)%array, &
                                         t_3c_overl_int_gw_RI(2), t_3c_overl_int_gw_AO(2), &
                                         starts_array_mc, ends_array_mc, &
                                         mo_coeff(2), matrix_s, &
                                         gw_corr_lev_occ(2), gw_corr_lev_virt(2), homo(2), nmo, &
                                         para_env, &
                                         do_ic_model, &
                                         t_3c_overl_nnP_ic(2), t_3c_overl_nnP_ic_reflected(2), &
                                         qs_env, unit_nr, do_alpha=.FALSE.)

         IF (.NOT. qs_env%mp2_env%ri_g0w0%do_kpoints_Sigma) THEN
            CALL dbt_destroy(t_3c_overl_int_ao_mo_beta)
         END IF

      END IF

      ALLOCATE (fm_mat_W(num_integ_points))

      DO jquad = 1, num_integ_points

         CALL cp_fm_create(fm_mat_W(jquad), fm_mat_Q%matrix_struct, set_zero=.TRUE.)

      END DO

      NULLIFY (mat_W)
      CALL dbcsr_init_p(mat_W)
      CALL dbcsr_create(matrix=mat_W, &
                        template=matrix_s(1)%matrix, &
                        matrix_type=dbcsr_type_no_symmetry, &
                        row_blk_size=RI_blk_sizes, &
                        col_blk_size=RI_blk_sizes)

      CALL timestop(handle)

   END SUBROUTINE allocate_matrices_gw_im_time

! **************************************************************************************************
!> \brief ...
!> \param vec_Sigma_c_gw ...
!> \param color_rpa_group ...
!> \param dimen_nm_gw ...
!> \param gw_corr_lev_occ ...
!> \param gw_corr_lev_virt ...
!> \param homo ...
!> \param nmo ...
!> \param num_integ_group ...
!> \param unit_nr ...
!> \param gw_corr_lev_tot ...
!> \param num_fit_points ...
!> \param omega_max_fit ...
!> \param do_minimax_quad ...
!> \param do_periodic ...
!> \param do_ri_Sigma_x ...
!> \param my_do_gw ...
!> \param first_cycle_periodic_correction ...
!> \param grid ...
!> \param Eigenval ...
!> \param vec_omega_fit_gw ...
!> \param vec_Sigma_x_gw ...
!> \param delta_corr ...
!> \param Eigenval_last ...
!> \param Eigenval_scf ...
!> \param vec_W_gw ...
!> \param fm_mat_S_gw ...
!> \param fm_mat_S_gw_work ...
!> \param para_env ...
!> \param mp2_env ...
!> \param kpoints ...
!> \param nkp ...
!> \param nkp_self_energy ...
!> \param do_kpoints_cubic_RPA ...
!> \param do_kpoints_from_Gamma ...
! **************************************************************************************************
   SUBROUTINE allocate_matrices_gw(vec_Sigma_c_gw, color_rpa_group, dimen_nm_gw, &
                                   gw_corr_lev_occ, gw_corr_lev_virt, homo, &
                                   nmo, num_integ_group, unit_nr, &
                                   gw_corr_lev_tot, num_fit_points, omega_max_fit, &
                                   do_minimax_quad, do_periodic, do_ri_Sigma_x, my_do_gw, &
                                   first_cycle_periodic_correction, &
                                   grid, Eigenval, vec_omega_fit_gw, vec_Sigma_x_gw, &
                                   delta_corr, Eigenval_last, Eigenval_scf, vec_W_gw, &
                                   fm_mat_S_gw, fm_mat_S_gw_work, &
                                   para_env, mp2_env, kpoints, nkp, nkp_self_energy, &
                                   do_kpoints_cubic_RPA, do_kpoints_from_Gamma)

      COMPLEX(KIND=dp), ALLOCATABLE, &
         DIMENSION(:, :, :, :), INTENT(OUT)              :: vec_Sigma_c_gw
      INTEGER, INTENT(IN)                                :: color_rpa_group, dimen_nm_gw
      INTEGER, DIMENSION(:), INTENT(IN)                  :: gw_corr_lev_occ, gw_corr_lev_virt, homo
      INTEGER, INTENT(IN)                                :: nmo, num_integ_group, unit_nr
      INTEGER, INTENT(INOUT)                             :: gw_corr_lev_tot, num_fit_points
      REAL(KIND=dp)                                      :: omega_max_fit
      LOGICAL, INTENT(IN)                                :: do_minimax_quad, do_periodic, &
                                                            do_ri_Sigma_x, my_do_gw
      LOGICAL, INTENT(OUT) :: first_cycle_periodic_correction
      TYPE(time_frequency_grid_type), INTENT(IN)         :: grid
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :), &
         INTENT(INOUT)                                   :: Eigenval
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: vec_omega_fit_gw
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :), &
         INTENT(OUT)                                     :: vec_Sigma_x_gw
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(INOUT)                                   :: delta_corr
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :), &
         INTENT(OUT)                                     :: Eigenval_last, Eigenval_scf
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: vec_W_gw
      TYPE(cp_fm_type), DIMENSION(:), INTENT(IN)         :: fm_mat_S_gw
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:), &
         INTENT(INOUT)                                   :: fm_mat_S_gw_work
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(mp2_type)                                     :: mp2_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      INTEGER, INTENT(OUT)                               :: nkp, nkp_self_energy
      LOGICAL, INTENT(IN)                                :: do_kpoints_cubic_RPA, &
                                                            do_kpoints_from_Gamma

      CHARACTER(LEN=*), PARAMETER :: routineN = 'allocate_matrices_gw'

      INTEGER                                            :: handle, ispin, nspins
      LOGICAL                                            :: my_open_shell

      CALL timeset(routineN, handle)

      nspins = SIZE(Eigenval, 3)
      my_open_shell = (nspins == 2)

      gw_corr_lev_tot = gw_corr_lev_occ(1) + gw_corr_lev_virt(1)

      ! determine number of fit points in the interval [0,w_max] for virt, or [-w_max,0] for occ
      num_fit_points = COUNT(grid%frequency < omega_max_fit)

      IF (mp2_env%ri_g0w0%analytic_continuation == gw_pade_approx .AND. &
          .NOT. mp2_env%ri_g0w0%exact_rpa_diag%enabled) THEN
         IF (mp2_env%ri_g0w0%nparam_pade > num_fit_points) THEN
            IF (unit_nr > 0) WRITE (UNIT=unit_nr, FMT="(T3,A)") &
               "Pade approximation: more parameters than data points. Reset # of parameters."
            mp2_env%ri_g0w0%nparam_pade = num_fit_points
            IF (unit_nr > 0) WRITE (UNIT=unit_nr, FMT="(T3,A,T74,I7)") &
               "Number of pade parameters:", mp2_env%ri_g0w0%nparam_pade
         END IF
      END IF

      ! create new arrays containing omega values at which we calculate vec_Sigma_c_gw
      ALLOCATE (vec_omega_fit_gw(num_fit_points))
      vec_omega_fit_gw(:) = PACK(grid%frequency, grid%frequency < omega_max_fit)

      IF (do_kpoints_cubic_RPA) THEN
         CALL get_kpoint_info(kpoints, nkp=nkp)
         IF (mp2_env%ri_g0w0%do_gamma_only_sigma) THEN
            nkp_self_energy = 1
         ELSE
            nkp_self_energy = nkp
         END IF
      ELSE IF (do_kpoints_from_Gamma) THEN
         CALL get_kpoint_info(kpoints, nkp=nkp)
         IF (mp2_env%ri_g0w0%do_kpoints_Sigma) THEN
            nkp_self_energy = mp2_env%ri_g0w0%nkp_self_energy
         ELSE
            nkp_self_energy = 1
         END IF
      ELSE
         nkp = 1
         nkp_self_energy = 1
      END IF
      ALLOCATE (vec_Sigma_c_gw(gw_corr_lev_tot, num_fit_points, nkp_self_energy, nspins))
      vec_Sigma_c_gw = z_zero

      ALLOCATE (Eigenval_scf(nmo, nkp_self_energy, nspins))
      Eigenval_scf(:, :, :) = Eigenval(:, :, :)

      ALLOCATE (Eigenval_last(nmo, nkp_self_energy, nspins))
      Eigenval_last(:, :, :) = Eigenval(:, :, :)

      IF (do_periodic) THEN

         ALLOCATE (delta_corr(1 + homo(1) - gw_corr_lev_occ(1):homo(1) + gw_corr_lev_virt(1)))
         delta_corr(:) = 0.0_dp

         first_cycle_periodic_correction = .TRUE.

      END IF

      ALLOCATE (vec_Sigma_x_gw(nmo, nkp_self_energy, nspins))
      vec_Sigma_x_gw = 0.0_dp

      IF (my_do_gw) THEN

         ! Minimax is unsupported for imaginary-frequency GW self-energy integration.
         CPASSERT(.NOT. do_minimax_quad .OR. mp2_env%ri_g0w0%exact_rpa_diag%enabled)

         ! create temporary matrix to store B*([1+Q(iw')]^-1-1), has the same size as B
         ALLOCATE (fm_mat_S_gw_work(nspins))
         DO ispin = 1, nspins
            CALL cp_fm_create(fm_mat_S_gw_work(ispin), fm_mat_S_gw(ispin)%matrix_struct)
            CALL cp_fm_set_all(matrix=fm_mat_S_gw_work(ispin), alpha=0.0_dp)
         END DO

         ALLOCATE (vec_W_gw(dimen_nm_gw, nspins))
         vec_W_gw = 0.0_dp

         ! in case we do RI for Sigma_x, we calculate Sigma_x right here
         IF (do_ri_Sigma_x) THEN

            CALL get_vec_sigma_x(vec_Sigma_x_gw(:, :, 1), nmo, fm_mat_S_gw(1), para_env, num_integ_group, color_rpa_group, &
                                 homo(1), gw_corr_lev_occ(1), mp2_env%ri_g0w0%vec_Sigma_x_minus_vxc_gw(:, 1, 1))

            IF (my_open_shell) THEN
               CALL get_vec_sigma_x(vec_Sigma_x_gw(:, :, 2), nmo, fm_mat_S_gw(2), para_env, num_integ_group, &
                                    color_rpa_group, homo(2), gw_corr_lev_occ(2), &
                                    mp2_env%ri_g0w0%vec_Sigma_x_minus_vxc_gw(:, 2, 1))
            END IF

         END IF

      END IF

      CALL timestop(handle)

   END SUBROUTINE allocate_matrices_gw

! **************************************************************************************************
!> \brief ...
!> \param vec_Sigma_x_gw ...
!> \param nmo ...
!> \param fm_mat_S_gw ...
!> \param para_env ...
!> \param num_integ_group ...
!> \param color_rpa_group ...
!> \param homo ...
!> \param gw_corr_lev_occ ...
!> \param vec_Sigma_x_minus_vxc_gw11 ...
! **************************************************************************************************
   SUBROUTINE get_vec_sigma_x(vec_Sigma_x_gw, nmo, fm_mat_S_gw, para_env, num_integ_group, color_rpa_group, homo, &
                              gw_corr_lev_occ, vec_Sigma_x_minus_vxc_gw11)

      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: vec_Sigma_x_gw
      INTEGER, INTENT(IN)                                :: nmo
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_mat_S_gw
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(IN)                                :: num_integ_group, color_rpa_group, homo, &
                                                            gw_corr_lev_occ
      REAL(KIND=dp), DIMENSION(:), INTENT(INOUT)         :: vec_Sigma_x_minus_vxc_gw11

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'get_vec_sigma_x'

      INTEGER                                            :: handle, iiB, m_global, n_global, &
                                                            ncol_local, nm_global, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices

      CALL timeset(routineN, handle)

      CALL cp_fm_get_info(matrix=fm_mat_S_gw, &
                          nrow_local=nrow_local, &
                          ncol_local=ncol_local, &
                          col_indices=col_indices)

      CALL para_env%sync()

      ! loop over (nm) index
      DO iiB = 1, ncol_local

         ! this is needed for correct values within parallelization
         IF (MODULO(1, num_integ_group) /= color_rpa_group) CYCLE

         nm_global = col_indices(iiB)

         ! transform the index nm to n and m, formulae copied from Mauro's code
         n_global = MAX(1, nm_global - 1)/nmo + 1
         m_global = nm_global - (n_global - 1)*nmo
         n_global = n_global + homo - gw_corr_lev_occ

         IF (m_global <= homo) THEN

            ! Sigma_x_n = -sum_m^occ sum_P (B_(nm)^P)^2
            vec_Sigma_x_gw(n_global, 1) = &
               vec_Sigma_x_gw(n_global, 1) - &
               DOT_PRODUCT(fm_mat_S_gw%local_data(:, iiB), fm_mat_S_gw%local_data(:, iiB))

         END IF

      END DO

      CALL para_env%sync()

      CALL para_env%sum(vec_Sigma_x_gw)

      vec_Sigma_x_minus_vxc_gw11(:) = &
         vec_Sigma_x_minus_vxc_gw11(:) + &
         vec_Sigma_x_gw(:, 1)

      CALL timestop(handle)

   END SUBROUTINE get_vec_sigma_x

! **************************************************************************************************
!> \brief ...
!> \param fm_mat_S_gw_work ...
!> \param vec_W_gw ...
!> \param vec_Sigma_c_gw ...
!> \param vec_omega_fit_gw ...
!> \param vec_Sigma_x_minus_vxc_gw ...
!> \param Eigenval_last ...
!> \param Eigenval_scf ...
!> \param do_periodic ...
!> \param matrix_berry_re_mo_mo ...
!> \param matrix_berry_im_mo_mo ...
!> \param kpoints ...
!> \param vec_Sigma_x_gw ...
!> \param my_do_gw ...
! **************************************************************************************************
   SUBROUTINE deallocate_matrices_gw(fm_mat_S_gw_work, vec_W_gw, vec_Sigma_c_gw, vec_omega_fit_gw, &
                                     vec_Sigma_x_minus_vxc_gw, Eigenval_last, &
                                     Eigenval_scf, do_periodic, matrix_berry_re_mo_mo, matrix_berry_im_mo_mo, kpoints, &
                                     vec_Sigma_x_gw, my_do_gw)

      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:), &
         INTENT(INOUT)                                   :: fm_mat_S_gw_work
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(INOUT)                                   :: vec_W_gw
      COMPLEX(KIND=dp), ALLOCATABLE, &
         DIMENSION(:, :, :, :), INTENT(INOUT)            :: vec_Sigma_c_gw
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(INOUT)                                   :: vec_omega_fit_gw
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :), &
         INTENT(INOUT)                                   :: vec_Sigma_x_minus_vxc_gw, Eigenval_last, &
                                                            Eigenval_scf
      LOGICAL, INTENT(IN)                                :: do_periodic
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_berry_re_mo_mo, &
                                                            matrix_berry_im_mo_mo
      TYPE(kpoint_type), POINTER                         :: kpoints
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :), &
         INTENT(INOUT)                                   :: vec_Sigma_x_gw
      LOGICAL, INTENT(IN)                                :: my_do_gw

      CHARACTER(LEN=*), PARAMETER :: routineN = 'deallocate_matrices_gw'

      INTEGER                                            :: handle, nspins
      LOGICAL                                            :: my_open_shell

      CALL timeset(routineN, handle)

      nspins = SIZE(Eigenval_last, 3)
      my_open_shell = (nspins == 2)

      IF (my_do_gw) THEN
         CALL cp_fm_release(fm_mat_S_gw_work)
         DEALLOCATE (vec_Sigma_x_minus_vxc_gw)
         DEALLOCATE (vec_W_gw)
      END IF

      DEALLOCATE (vec_Sigma_c_gw)
      DEALLOCATE (vec_Sigma_x_gw)
      DEALLOCATE (vec_omega_fit_gw)
      DEALLOCATE (Eigenval_last)
      DEALLOCATE (Eigenval_scf)

      IF (do_periodic) THEN
         CALL dbcsr_deallocate_matrix_set(matrix_berry_re_mo_mo)
         CALL dbcsr_deallocate_matrix_set(matrix_berry_im_mo_mo)
         CALL kpoint_release(kpoints)
      END IF

      CALL timestop(handle)

   END SUBROUTINE deallocate_matrices_gw

! **************************************************************************************************
!> \brief ...
!> \param do_ic_model ...
!> \param do_kpoints_cubic_RPA ...
!> \param fm_mat_W ...
!> \param t_3c_overl_int_ao_mo ...
!> \param t_3c_O_mo_compressed ...
!> \param t_3c_O_mo_ind ...
!> \param t_3c_overl_int_gw_RI ...
!> \param t_3c_overl_int_gw_AO ...
!> \param t_3c_overl_nnP_ic ...
!> \param t_3c_overl_nnP_ic_reflected ...
!> \param mat_W ...
!> \param qs_env ...
! **************************************************************************************************
   SUBROUTINE deallocate_matrices_gw_im_time(do_ic_model, do_kpoints_cubic_RPA, fm_mat_W, &
                                             t_3c_overl_int_ao_mo, t_3c_O_mo_compressed, t_3c_O_mo_ind, &
                                             t_3c_overl_int_gw_RI, t_3c_overl_int_gw_AO, &
                                             t_3c_overl_nnP_ic, t_3c_overl_nnP_ic_reflected, mat_W, &
                                             qs_env)

      LOGICAL, INTENT(IN)                                :: do_ic_model, do_kpoints_cubic_RPA
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:), &
         INTENT(INOUT)                                   :: fm_mat_W
      TYPE(dbt_type), INTENT(INOUT)                      :: t_3c_overl_int_ao_mo
      TYPE(hfx_compression_type), ALLOCATABLE, &
         DIMENSION(:)                                    :: t_3c_O_mo_compressed
      TYPE(two_dim_int_array), ALLOCATABLE, DIMENSION(:) :: t_3c_O_mo_ind
      TYPE(dbt_type), ALLOCATABLE, DIMENSION(:), &
         INTENT(INOUT)                                   :: t_3c_overl_int_gw_RI, &
                                                            t_3c_overl_int_gw_AO, &
                                                            t_3c_overl_nnP_ic, &
                                                            t_3c_overl_nnP_ic_reflected
      TYPE(dbcsr_type), POINTER                          :: mat_W
      TYPE(qs_environment_type), POINTER                 :: qs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'deallocate_matrices_gw_im_time'

      INTEGER                                            :: handle, ispin, nspins, unused
      LOGICAL                                            :: my_open_shell

      CALL timeset(routineN, handle)

      nspins = SIZE(t_3c_overl_int_gw_RI)
      my_open_shell = (nspins == 2)

      IF (.NOT. do_kpoints_cubic_RPA) THEN
         CALL cp_fm_release(fm_mat_W)
         CALL dbcsr_release_P(mat_W)
      END IF

      DO ispin = 1, nspins
         CALL dbt_destroy(t_3c_overl_int_gw_RI(ispin))
         CALL dbt_destroy(t_3c_overl_int_gw_AO(ispin))
      END DO
      DEALLOCATE (t_3c_overl_int_gw_AO, t_3c_overl_int_gw_RI)
      IF (do_ic_model) THEN
         DO ispin = 1, nspins
            CALL dbt_destroy(t_3c_overl_nnP_ic(ispin))
            CALL dbt_destroy(t_3c_overl_nnP_ic_reflected(ispin))
         END DO
         DEALLOCATE (t_3c_overl_nnP_ic, t_3c_overl_nnP_ic_reflected)
      END IF

      IF (.NOT. qs_env%mp2_env%ri_g0w0%do_kpoints_Sigma) THEN
         DO ispin = 1, nspins
            DEALLOCATE (t_3c_O_mo_ind(ispin)%array)
            CALL dealloc_containers(t_3c_O_mo_compressed(ispin), unused)
         END DO
         DEALLOCATE (t_3c_O_mo_ind, t_3c_O_mo_compressed)

         CALL dbt_destroy(t_3c_overl_int_ao_mo)
      END IF

      IF (qs_env%mp2_env%ri_g0w0%do_kpoints_Sigma) THEN
         DO ispin = 1, nspins
            CALL dbcsr_release(qs_env%mp2_env%ri_g0w0%matrix_sigma_x_minus_vxc(ispin)%matrix)
            DEALLOCATE (qs_env%mp2_env%ri_g0w0%matrix_sigma_x_minus_vxc(ispin)%matrix)

            CALL dbcsr_release(qs_env%mp2_env%ri_g0w0%matrix_ks(ispin)%matrix)
            DEALLOCATE (qs_env%mp2_env%ri_g0w0%matrix_ks(ispin)%matrix)
         END DO
         DEALLOCATE (qs_env%mp2_env%ri_g0w0%matrix_sigma_x_minus_vxc)
         DEALLOCATE (qs_env%mp2_env%ri_g0w0%matrix_ks)
      END IF

      CALL timestop(handle)

   END SUBROUTINE deallocate_matrices_gw_im_time

! **************************************************************************************************
!> \brief ...
!> \param vec_Sigma_c_gw ...
!> \param dimen_nm_gw ...
!> \param dimen_RI ...
!> \param gw_corr_lev_occ ...
!> \param gw_corr_lev_virt ...
!> \param homo ...
!> \param jquad ...
!> \param nmo ...
!> \param num_fit_points ...
!> \param do_im_time ...
!> \param do_periodic ...
!> \param first_cycle_periodic_correction ...
!> \param fermi_level_offset ...
!> \param omega ...
!> \param Eigenval ...
!> \param delta_corr ...
!> \param vec_omega_fit_gw ...
!> \param vec_W_gw ...
!> \param grid ...
!> \param fm_mat_Q ...
!> \param fm_mat_R_gw ...
!> \param fm_mat_S_gw ...
!> \param fm_mat_S_gw_work ...
!> \param mo_coeff ...
!> \param para_env ...
!> \param para_env_RPA ...
!> \param matrix_berry_im_mo_mo ...
!> \param matrix_berry_re_mo_mo ...
!> \param kpoints ...
!> \param qs_env ...
!> \param mp2_env ...
! **************************************************************************************************
   SUBROUTINE compute_GW_self_energy(vec_Sigma_c_gw, dimen_nm_gw, dimen_RI, gw_corr_lev_occ, &
                                     gw_corr_lev_virt, homo, jquad, nmo, num_fit_points, &
                                     do_im_time, do_periodic, &
                                     first_cycle_periodic_correction, fermi_level_offset, &
                                     omega, Eigenval, delta_corr, vec_omega_fit_gw, vec_W_gw, grid, &
                                     fm_mat_Q, fm_mat_R_gw, fm_mat_S_gw, &
                                     fm_mat_S_gw_work, mo_coeff, para_env, &
                                     para_env_RPA, matrix_berry_im_mo_mo, matrix_berry_re_mo_mo, &
                                     kpoints, qs_env, mp2_env)

      COMPLEX(KIND=dp), ALLOCATABLE, &
         DIMENSION(:, :, :, :), INTENT(INOUT)            :: vec_Sigma_c_gw
      INTEGER, INTENT(IN)                                :: dimen_nm_gw, dimen_RI
      INTEGER, DIMENSION(:), INTENT(IN)                  :: gw_corr_lev_occ, gw_corr_lev_virt, homo
      INTEGER, INTENT(IN)                                :: jquad, nmo, num_fit_points
      LOGICAL, INTENT(IN)                                :: do_im_time, do_periodic
      LOGICAL, INTENT(INOUT) :: first_cycle_periodic_correction
      REAL(KIND=dp), INTENT(INOUT)                       :: fermi_level_offset, omega
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: Eigenval
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(INOUT)                                   :: delta_corr
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(IN)                                      :: vec_omega_fit_gw
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(INOUT)                                   :: vec_W_gw
      TYPE(time_frequency_grid_type), INTENT(IN)         :: grid
      TYPE(cp_fm_type), INTENT(INOUT)                    :: fm_mat_Q
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_mat_R_gw
      TYPE(cp_fm_type), DIMENSION(:), INTENT(IN)         :: fm_mat_S_gw, fm_mat_S_gw_work
      TYPE(cp_fm_type), INTENT(IN)                       :: mo_coeff
      TYPE(mp_para_env_type), POINTER                    :: para_env, para_env_RPA
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_berry_im_mo_mo, &
                                                            matrix_berry_re_mo_mo
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(mp2_type)                                     :: mp2_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_GW_self_energy'

      INTEGER                                            :: handle, ispin, nspins

      CALL timeset(routineN, handle)

      nspins = SIZE(fm_mat_S_gw)

      IF (.NOT. do_im_time) THEN
         ! Invert [1+Q(iw')], using fm_mat_R_gw as temporary workspace.
         CALL cp_fm_cholesky_invert(fm_mat_Q, n=dimen_RI, work=fm_mat_R_gw)

         ! periodic correction for GW (paper Phys. Rev. B 95, 235123 (2017))
         IF (do_periodic) THEN
            CALL calc_periodic_correction(delta_corr, qs_env, para_env, para_env_RPA, &
                                          mp2_env%ri_g0w0%kp_grid, homo(1), nmo, gw_corr_lev_occ(1), &
                                          gw_corr_lev_virt(1), omega, mo_coeff, Eigenval(:, 1), &
                                          matrix_berry_re_mo_mo, matrix_berry_im_mo_mo, &
                                          first_cycle_periodic_correction, kpoints, &
                                          mp2_env%ri_g0w0%do_mo_coeff_gamma, &
                                          mp2_env%ri_g0w0%num_kp_grids, mp2_env%ri_g0w0%eps_kpoint, &
                                          mp2_env%ri_g0w0%do_extra_kpoints, &
                                          mp2_env%ri_g0w0%do_aux_bas_gw, mp2_env%ri_g0w0%frac_aux_mos)
         END IF

         CALL para_env_RPA%sync()

         ! subtract 1 from the diagonal to get rid of exchange self-energy
         CALL cp_fm_add_on_diag(fm_mat_Q, -1.0_dp, n_active=dimen_RI)

         CALL para_env_RPA%sync()

         DO ispin = 1, nspins
            CALL compute_GW_self_energy_deep(vec_Sigma_c_gw(:, :, :, ispin), dimen_nm_gw, dimen_RI, &
                                             gw_corr_lev_occ(ispin), gw_corr_lev_virt(ispin), &
                                             homo(ispin), jquad, nmo, &
                                             num_fit_points, do_periodic, fermi_level_offset, omega, &
                                             Eigenval(:, ispin), delta_corr, &
                                             vec_omega_fit_gw, vec_W_gw(:, ispin), grid, fm_mat_Q, &
                                             fm_mat_S_gw(ispin), fm_mat_S_gw_work(ispin))
         END DO

      END IF ! GW

      CALL timestop(handle)

   END SUBROUTINE compute_GW_self_energy

! **************************************************************************************************
!> \brief ...
!> \param fermi_level_offset ...
!> \param fermi_level_offset_input ...
!> \param Eigenval ...
!> \param homo ...
! **************************************************************************************************
   SUBROUTINE get_fermi_level_offset(fermi_level_offset, fermi_level_offset_input, Eigenval, homo)

      REAL(KIND=dp), INTENT(INOUT)                       :: fermi_level_offset
      REAL(KIND=dp), INTENT(IN)                          :: fermi_level_offset_input
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: Eigenval
      INTEGER, DIMENSION(:), INTENT(IN)                  :: homo

      CHARACTER(LEN=*), PARAMETER :: routineN = 'get_fermi_level_offset'

      INTEGER                                            :: handle, ispin, nspins

      CALL timeset(routineN, handle)

      nspins = SIZE(Eigenval, 2)

      ! Fermi level offset should have a maximum such that the Fermi level of occupied orbitals
      ! is always closer to occupied orbitals than to virtual orbitals and vice versa
      ! that means, the Fermi level offset is at most as big as half the bandgap
      fermi_level_offset = fermi_level_offset_input
      DO ispin = 1, nspins
         fermi_level_offset = MIN(fermi_level_offset, (Eigenval(homo(ispin) + 1, ispin) - Eigenval(homo(ispin), ispin))*0.5_dp)
      END DO

      CALL timestop(handle)

   END SUBROUTINE get_fermi_level_offset

! **************************************************************************************************
!> \brief ...
!> \param fm_mat_W ...
!> \param fm_mat_Q upper Cholesky factor of epsilon from RPA, overwritten by the screened interaction
!> \param fm_mat_work ...
!> \param dimen_RI ...
!> \param fm_mat_L ...
!> \param grid ...
!> \param jquad ...
!> \param omega ...
! **************************************************************************************************
   SUBROUTINE compute_W_cubic_GW(fm_mat_W, fm_mat_Q, fm_mat_work, dimen_RI, fm_mat_L, &
                                 grid, jquad, omega)
      TYPE(cp_fm_type), DIMENSION(:), INTENT(IN)         :: fm_mat_W
      TYPE(cp_fm_type), INTENT(INOUT)                    :: fm_mat_Q
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_mat_work
      INTEGER, INTENT(IN)                                :: dimen_RI
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_mat_L
      TYPE(time_frequency_grid_type), INTENT(IN)         :: grid
      INTEGER, INTENT(IN)                                :: jquad
      REAL(KIND=dp), INTENT(INOUT)                       :: omega

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_W_cubic_GW'

      INTEGER                                            :: handle, iquad, num_integ_points
      REAL(KIND=dp)                                      :: weight

      CALL timeset(routineN, handle)

      num_integ_points = SIZE(grid%imaginary_time)

      ! calculate [1+Q(iw')]^-1
      CALL cp_fm_cholesky_invert(fm_mat_Q, n=dimen_RI, work=fm_mat_work)

      ! subtract 1 from the diagonal to get rid of exchange self-energy
      CALL cp_fm_add_on_diag(fm_mat_Q, -1.0_dp, n_active=dimen_RI)

      ! multiply with L from the left and the right to get the screened Coulomb interaction
      CALL parallel_gemm('T', 'N', dimen_RI, dimen_RI, dimen_RI, 1.0_dp, fm_mat_L, fm_mat_Q, &
                         0.0_dp, fm_mat_work)

      CALL parallel_gemm('N', 'N', dimen_RI, dimen_RI, dimen_RI, 1.0_dp, fm_mat_work, fm_mat_L, &
                         0.0_dp, fm_mat_Q)

      ! Fourier transform from w to t
      omega = grid%frequency(jquad)
      DO iquad = 1, num_integ_points

         weight = grid%cosine_frequency_to_time(iquad, jquad)

         IF (jquad == 1) THEN

            CALL cp_fm_set_all(matrix=fm_mat_W(iquad), alpha=0.0_dp)

         END IF

         CALL cp_fm_scale_and_add(alpha=1.0_dp, matrix_a=fm_mat_W(iquad), beta=weight, matrix_b=fm_mat_Q)

      END DO

      CALL timestop(handle)
   END SUBROUTINE compute_W_cubic_GW

! **************************************************************************************************
!> \brief ...
!> \param vec_Sigma_c_gw ...
!> \param dimen_nm_gw ...
!> \param dimen_RI ...
!> \param gw_corr_lev_occ ...
!> \param gw_corr_lev_virt ...
!> \param homo ...
!> \param jquad ...
!> \param nmo ...
!> \param num_fit_points ...
!> \param do_periodic ...
!> \param fermi_level_offset ...
!> \param omega ...
!> \param Eigenval ...
!> \param delta_corr ...
!> \param vec_omega_fit_gw ...
!> \param vec_W_gw ...
!> \param grid ...
!> \param fm_mat_Q ...
!> \param fm_mat_S_gw ...
!> \param fm_mat_S_gw_work ...
! **************************************************************************************************
   SUBROUTINE compute_GW_self_energy_deep(vec_Sigma_c_gw, dimen_nm_gw, dimen_RI, &
                                          gw_corr_lev_occ, gw_corr_lev_virt, &
                                          homo, jquad, nmo, num_fit_points, &
                                          do_periodic, fermi_level_offset, omega, Eigenval, &
                                          delta_corr, vec_omega_fit_gw, vec_W_gw, &
                                          grid, fm_mat_Q, fm_mat_S_gw, fm_mat_S_gw_work)

      COMPLEX(KIND=dp), DIMENSION(:, :, :), &
         INTENT(INOUT)                                   :: vec_Sigma_c_gw
      INTEGER, INTENT(IN)                                :: dimen_nm_gw, dimen_RI, gw_corr_lev_occ, &
                                                            gw_corr_lev_virt, homo, jquad, nmo, &
                                                            num_fit_points
      LOGICAL, INTENT(IN)                                :: do_periodic
      REAL(KIND=dp), INTENT(IN)                          :: fermi_level_offset
      REAL(KIND=dp), INTENT(INOUT)                       :: omega
      REAL(KIND=dp), DIMENSION(:), INTENT(INOUT)         :: Eigenval
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: delta_corr, vec_omega_fit_gw
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: vec_W_gw
      TYPE(time_frequency_grid_type), INTENT(IN)         :: grid
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_mat_Q, fm_mat_S_gw, fm_mat_S_gw_work

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_GW_self_energy_deep'

      INTEGER                                            :: handle, iiB, iquad, m_global, n_global, &
                                                            ncol_local, nm_global
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: delta_corr_nn, e_fermi, omega_i, &
                                                            sign_occ_virt

      CALL timeset(routineN, handle)

      ! S_work_(nm)Q = B_(nm)P * ([1+Q]^-1-1)_PQ
      CALL parallel_gemm(transa="N", transb="N", m=dimen_RI, n=dimen_nm_gw, k=dimen_RI, alpha=1.0_dp, &
                         matrix_a=fm_mat_Q, matrix_b=fm_mat_S_gw, beta=0.0_dp, &
                         matrix_c=fm_mat_S_gw_work)

      CALL cp_fm_get_info(matrix=fm_mat_S_gw, &
                          ncol_local=ncol_local, &
                          row_indices=row_indices, &
                          col_indices=col_indices)

      ! vector W_(nm) = S_work_(nm)Q * [B_(nm)Q]^T

      vec_W_gw = 0.0_dp

      DO iiB = 1, ncol_local
         nm_global = col_indices(iiB)
         vec_W_gw(nm_global) = vec_W_gw(nm_global) + &
                               DOT_PRODUCT(fm_mat_S_gw_work%local_data(:, iiB), fm_mat_S_gw%local_data(:, iiB))

         ! transform the index nm of vec_W_gw back to n and m, formulae copied from Mauro's code
         n_global = MAX(1, nm_global - 1)/nmo + 1
         m_global = nm_global - (n_global - 1)*nmo
         n_global = n_global + homo - gw_corr_lev_occ

         ! compute self-energy for imaginary frequencies
         DO iquad = 1, num_fit_points

            ! for occ orbitals, we compute the self-energy for negative frequencies
            IF (n_global <= homo) THEN
               sign_occ_virt = -1.0_dp
            ELSE
               sign_occ_virt = 1.0_dp
            END IF

            omega_i = vec_omega_fit_gw(iquad)*sign_occ_virt

            ! set the Fermi energy for occ orbitals slightly above the HOMO and
            ! for virt orbitals slightly below the LUMO
            IF (n_global <= homo) THEN
               e_fermi = MAXVAL(Eigenval(homo - gw_corr_lev_occ + 1:homo)) + fermi_level_offset
            ELSE
               e_fermi = MINVAL(Eigenval(homo + 1:homo + gw_corr_lev_virt)) - fermi_level_offset
            END IF

            ! add here the periodic correction
            IF (do_periodic .AND. row_indices(1) == 1 .AND. n_global == m_global) THEN
               delta_corr_nn = delta_corr(n_global)
            ELSE
               delta_corr_nn = 0.0_dp
            END IF

            ! update the self-energy (use that vec_W_gw(iw) is symmetric), divide the integration
            ! weight by 2, because the integration is from -infty to +infty and not just 0 to +infty
            ! as for RPA, also we need for virtual orbitals a complex conjugate
            vec_Sigma_c_gw(n_global - homo + gw_corr_lev_occ, iquad, 1) = &
               vec_Sigma_c_gw(n_global - homo + gw_corr_lev_occ, iquad, 1) - &
               0.5_dp/pi*grid%frequency_weights(jquad)/2.0_dp*(vec_W_gw(nm_global) + delta_corr_nn)* &
               (1.0_dp/(gaussi*(omega + omega_i) + e_fermi - Eigenval(m_global)) + &
                1.0_dp/(gaussi*(-omega + omega_i) + e_fermi - Eigenval(m_global)))
         END DO

      END DO

      CALL timestop(handle)

   END SUBROUTINE compute_GW_self_energy_deep

! **************************************************************************************************
!> \brief ...
!> \param vec_Sigma_c_gw ...
!> \param count_ev_sc_GW ...
!> \param gw_corr_lev_occ ...
!> \param gw_corr_lev_tot ...
!> \param gw_corr_lev_virt ...
!> \param homo ...
!> \param nmo ...
!> \param num_fit_points ...
!> \param unit_nr ...
!> \param do_apply_ic_corr_to_gw ...
!> \param do_im_time ...
!> \param do_periodic ...
!> \param do_ri_Sigma_x ...
!> \param first_cycle_periodic_correction ...
!> \param e_fermi ...
!> \param eps_filter ...
!> \param fermi_level_offset ...
!> \param delta_corr ...
!> \param Eigenval ...
!> \param Eigenval_last ...
!> \param Eigenval_scf ...
!> \param iter_sc_GW0 ...
!> \param exit_ev_gw ...
!> \param grid ...
!> \param vec_omega_fit_gw ...
!> \param vec_Sigma_x_gw ...
!> \param ic_corr_list ...
!> \param mo_coeff ...
!> \param fm_mat_W ...
!> \param para_env ...
!> \param para_env_RPA ...
!> \param mat_dm ...
!> \param mat_MinvVMinv ...
!> \param t_3c_O ...
!> \param t_3c_M ...
!> \param t_3c_overl_int_ao_mo ...
!> \param t_3c_O_compressed ...
!> \param t_3c_O_mo_compressed ...
!> \param t_3c_O_ind ...
!> \param t_3c_O_mo_ind ...
!> \param t_3c_overl_int_gw_RI ...
!> \param t_3c_overl_int_gw_AO ...
!> \param matrix_berry_im_mo_mo ...
!> \param matrix_berry_re_mo_mo ...
!> \param mat_W ...
!> \param matrix_s ...
!> \param kpoints ...
!> \param mp2_env ...
!> \param qs_env ...
!> \param nkp_self_energy ...
!> \param do_kpoints_cubic_RPA ...
!> \param starts_array_mc ...
!> \param ends_array_mc ...
!> \param fm_S RI factors B_P,ia for occupied-virtual transitions.
!> \param fm_S_gw RI factors B_P,nm for GW orbital pairs.
! **************************************************************************************************
   SUBROUTINE compute_QP_energies(vec_Sigma_c_gw, count_ev_sc_GW, gw_corr_lev_occ, &
                                  gw_corr_lev_tot, gw_corr_lev_virt, homo, &
                                  nmo, num_fit_points, &
                                  unit_nr, do_apply_ic_corr_to_gw, do_im_time, &
                                  do_periodic, do_ri_Sigma_x, &
                                  first_cycle_periodic_correction, e_fermi, eps_filter, &
                                  fermi_level_offset, delta_corr, Eigenval, &
                                  Eigenval_last, Eigenval_scf, iter_sc_GW0, exit_ev_gw, grid, &
                                  vec_omega_fit_gw, vec_Sigma_x_gw, ic_corr_list, &
                                  mo_coeff, fm_mat_W, &
                                  para_env, para_env_RPA, mat_dm, mat_MinvVMinv, &
                                  t_3c_O, t_3c_M, t_3c_overl_int_ao_mo, &
                                  t_3c_O_compressed, t_3c_O_mo_compressed, &
                                  t_3c_O_ind, t_3c_O_mo_ind, &
                                  t_3c_overl_int_gw_RI, t_3c_overl_int_gw_AO, matrix_berry_im_mo_mo, &
                                  matrix_berry_re_mo_mo, mat_W, matrix_s, &
                                  kpoints, mp2_env, qs_env, nkp_self_energy, do_kpoints_cubic_RPA, &
                                  starts_array_mc, ends_array_mc, fm_S, fm_S_gw)

      COMPLEX(KIND=dp), DIMENSION(:, :, :, :), &
         INTENT(OUT)                                     :: vec_Sigma_c_gw
      INTEGER, INTENT(IN)                                :: count_ev_sc_GW
      INTEGER, DIMENSION(:), INTENT(IN)                  :: gw_corr_lev_occ
      INTEGER, INTENT(IN)                                :: gw_corr_lev_tot
      INTEGER, DIMENSION(:), INTENT(IN)                  :: gw_corr_lev_virt, homo
      INTEGER, INTENT(IN)                                :: nmo, num_fit_points, unit_nr
      LOGICAL, INTENT(IN)                                :: do_apply_ic_corr_to_gw, do_im_time, &
                                                            do_periodic, do_ri_Sigma_x
      LOGICAL, INTENT(INOUT) :: first_cycle_periodic_correction
      REAL(KIND=dp), DIMENSION(:), INTENT(INOUT)         :: e_fermi
      REAL(KIND=dp), INTENT(IN)                          :: eps_filter, fermi_level_offset
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(INOUT)                                   :: delta_corr
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(INOUT)   :: Eigenval
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :), &
         INTENT(INOUT)                                   :: Eigenval_last, Eigenval_scf
      INTEGER, INTENT(IN)                                :: iter_sc_GW0
      LOGICAL, INTENT(INOUT)                             :: exit_ev_gw
      TYPE(time_frequency_grid_type), INTENT(IN)         :: grid
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(INOUT)                                   :: vec_omega_fit_gw
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :), &
         INTENT(INOUT)                                   :: vec_Sigma_x_gw
      TYPE(one_dim_real_array), DIMENSION(2), INTENT(IN) :: ic_corr_list
      TYPE(cp_fm_type), DIMENSION(:), INTENT(IN)         :: mo_coeff
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:), &
         INTENT(IN)                                      :: fm_mat_W
      TYPE(mp_para_env_type), POINTER                    :: para_env, para_env_RPA
      TYPE(dbcsr_p_type), INTENT(IN)                     :: mat_dm, mat_MinvVMinv
      TYPE(dbt_type), ALLOCATABLE, DIMENSION(:, :)       :: t_3c_O
      TYPE(dbt_type)                                     :: t_3c_M, t_3c_overl_int_ao_mo
      TYPE(hfx_compression_type), ALLOCATABLE, &
         DIMENSION(:, :, :), INTENT(INOUT)               :: t_3c_O_compressed
      TYPE(hfx_compression_type), DIMENSION(:)           :: t_3c_O_mo_compressed
      TYPE(block_ind_type), ALLOCATABLE, &
         DIMENSION(:, :, :), INTENT(INOUT)               :: t_3c_O_ind
      TYPE(two_dim_int_array), DIMENSION(:)              :: t_3c_O_mo_ind
      TYPE(dbt_type), DIMENSION(:)                       :: t_3c_overl_int_gw_RI, &
                                                            t_3c_overl_int_gw_AO
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_berry_im_mo_mo, &
                                                            matrix_berry_re_mo_mo
      TYPE(dbcsr_type), POINTER                          :: mat_W
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(mp2_type)                                     :: mp2_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      INTEGER, INTENT(IN)                                :: nkp_self_energy
      LOGICAL, INTENT(IN)                                :: do_kpoints_cubic_RPA
      INTEGER, DIMENSION(:), INTENT(IN)                  :: starts_array_mc, ends_array_mc
      TYPE(cp_fm_type), DIMENSION(:), INTENT(IN)         :: fm_S, fm_S_gw

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_QP_energies'

      INTEGER :: count_ev_sc_GW_print, count_sc_GW0, count_sc_GW0_print, crossing_search, handle, &
         idos, ikp, ispin, iunit, n_level_gw, ndos, nspins, num_points_corr, num_poles
      LOGICAL                                            :: do_kpoints_Sigma, do_peak_weighted, &
                                                            my_open_shell, peak_weighted_converged
      REAL(KIND=dp) :: dos_lower_bound, dos_precision, dos_upper_bound, E_CBM_GW, E_CBM_GW_beta, &
         E_CBM_SCF, E_CBM_SCF_beta, E_VBM_GW, E_VBM_GW_beta, E_VBM_SCF, E_VBM_SCF_beta, &
         peak_weighted_max_update, stop_crit
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: peak_weighted_energies, &
                                                            peak_weighted_one_shot, vec_gw_dos
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: m_value, vec_gw_energ, z_value
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(exact_rpa_modes_type)                         :: peak_weighted_modes
      TYPE(kpoint_type), POINTER                         :: kpoints_Sigma

      CALL timeset(routineN, handle)

      nspins = SIZE(homo)
      my_open_shell = (nspins == 2)

      do_kpoints_Sigma = mp2_env%ri_g0w0%do_kpoints_Sigma

      ! evGW0 with peak-weighted energies in G: the cycles run in the scGW0 loop below with fixed RPA modes
      do_peak_weighted = mp2_env%ri_g0w0%exact_rpa_diag%enabled .AND. mp2_env%ri_g0w0%peak_weighted%enabled
      peak_weighted_converged = .FALSE.
      peak_weighted_max_update = 0.0_dp
      IF (do_peak_weighted) THEN
         ! read_mp2_section stops for fewer cycles; the cleanup after the loop needs the first cycle
         CPASSERT(iter_sc_GW0 >= 1)
      END IF

      DO count_sc_GW0 = 1, iter_sc_GW0

         ! postprocessing for cubic scaling GW calculation
         IF (do_im_time .AND. .NOT. do_kpoints_cubic_RPA .AND. .NOT. do_kpoints_Sigma) THEN
            num_points_corr = mp2_env%ri_g0w0%num_omega_points

            DO ispin = 1, nspins
               CALL compute_self_energy_cubic_gw(nmo, grid, &
                                                 matrix_s, Eigenval(:, 1, ispin), eps_filter, &
                                                 e_fermi(ispin), fm_mat_W, &
                                                 gw_corr_lev_tot, gw_corr_lev_occ(ispin), gw_corr_lev_virt(ispin), homo(ispin), &
                                                 count_ev_sc_GW, count_sc_GW0, &
                                                 t_3c_overl_int_ao_mo, t_3c_O_mo_compressed(ispin), &
                                                 t_3c_O_mo_ind(ispin)%array, &
                                                 t_3c_overl_int_gw_RI(ispin), t_3c_overl_int_gw_AO(ispin), &
                                                 mat_W, mat_MinvVMinv, mat_dm, &
                                                 vec_Sigma_c_gw(:, :, :, ispin), &
                                                 do_periodic, num_points_corr, delta_corr, qs_env, para_env, para_env_RPA, &
                                                 mp2_env, matrix_berry_re_mo_mo, matrix_berry_im_mo_mo, &
                                                 first_cycle_periodic_correction, kpoints, num_fit_points, mo_coeff(ispin), &
                                                 do_ri_Sigma_x, vec_Sigma_x_gw(:, :, ispin), unit_nr, ispin)
            END DO

         END IF

         IF (do_kpoints_Sigma) THEN
            CALL compute_self_energy_cubic_gw_kpoints(grid, &
                                                      matrix_s, Eigenval(:, :, :), e_fermi, fm_mat_W, &
                                                      gw_corr_lev_tot, gw_corr_lev_occ, gw_corr_lev_virt, homo, &
                                                      count_ev_sc_GW, count_sc_GW0, &
                                                      t_3c_O, t_3c_M, t_3c_O_compressed, t_3c_O_ind, &
                                                      mat_W, mat_MinvVMinv, &
                                                      vec_Sigma_c_gw(:, :, :, :), &
                                                      qs_env, para_env, &
                                                      mp2_env, mo_coeff(1), &
                                                      do_ri_Sigma_x, vec_Sigma_x_gw(:, :, :), unit_nr, nspins, &
                                                      starts_array_mc, ends_array_mc, eps_filter)

         END IF

         IF (do_periodic .AND. mp2_env%ri_g0w0%do_average_deg_levels) THEN

            DO ispin = 1, nspins
               CALL average_degenerate_levels(vec_Sigma_c_gw(:, :, :, ispin), &
                                              Eigenval(1 + homo(ispin) - gw_corr_lev_occ(ispin): &
                                                       homo(ispin) + gw_corr_lev_virt(ispin), 1, ispin), &
                                              mp2_env%ri_g0w0%eps_eigenval)
            END DO
         END IF

         ! peak-weighted evGW0 repeats this loop without recomputing vec_Sigma_c_gw: sum it only once
         IF (.NOT. do_im_time .AND. (.NOT. do_peak_weighted .OR. count_sc_GW0 == 1)) THEN
            CALL para_env%sum(vec_Sigma_c_gw)
         END IF

         CALL para_env%sync()

         stop_crit = 1.0e-7_dp
         num_poles = mp2_env%ri_g0w0%num_poles
         crossing_search = mp2_env%ri_g0w0%crossing_search

         ! arrays storing the correlation self-energy, stat. error and z-shot value
         ALLOCATE (vec_gw_energ(gw_corr_lev_tot, nkp_self_energy, nspins))
         vec_gw_energ = 0.0_dp
         ALLOCATE (z_value(gw_corr_lev_tot, nkp_self_energy, nspins))
         z_value = 0.0_dp
         ALLOCATE (m_value(gw_corr_lev_tot, nkp_self_energy, nspins))
         m_value = 0.0_dp
         E_VBM_GW = -1.0E3_dp
         E_CBM_GW = 1.0E3_dp
         E_VBM_SCF = -1.0E3_dp
         E_CBM_SCF = 1.0E3_dp
         E_VBM_GW_beta = -1.0E3_dp
         E_CBM_GW_beta = 1.0E3_dp
         E_VBM_SCF_beta = -1.0E3_dp
         E_CBM_SCF_beta = 1.0E3_dp

         ndos = 0
         dos_precision = mp2_env%ri_g0w0%dos_prec
         dos_upper_bound = mp2_env%ri_g0w0%dos_upper
         dos_lower_bound = mp2_env%ri_g0w0%dos_lower

         IF (dos_lower_bound >= dos_upper_bound) THEN
            CALL cp_abort(__LOCATION__, "Invalid settings for GW_DOS calculation!")
         END IF

         IF (dos_precision < 0.0_dp .OR. mp2_env%ri_g0w0%dos_eta < 0.0_dp) THEN
            CPABORT("GW_DOS STEP and BROADENING must be nonnegative")
         END IF
         IF (dos_precision /= 0) THEN
            ndos = INT(((dos_upper_bound - dos_lower_bound)/dos_precision)*(1.0_dp + 10.0_dp*EPSILON(1.0_dp)))
            IF (ndos < 1) CPABORT("GW_DOS STEP must be smaller than the frequency interval")
            ALLOCATE (vec_gw_dos(ndos))
            vec_gw_dos = 0.0_dp
         END IF

         ! for the normal code for molecules or Gamma only: nkp = 1
         DO ikp = 1, nkp_self_energy

            kpoints_Sigma => qs_env%mp2_env%ri_rpa_im_time%kpoints_Sigma

            ! fit the self-energy on imaginary frequency axis and evaluate the fit on the MO energy of the SCF
            IF (mp2_env%ri_g0w0%exact_rpa_diag%enabled) THEN
               IF (gw_corr_lev_occ(1) /= homo(1)) CPABORT("EXACT_RPA_DIAG requires all occupied CORR_MOS_OCC")
               IF (do_peak_weighted) THEN
                  ! W0: the RPA modes are built once from the SCF energies and reused in every cycle
                  IF (count_sc_GW0 == 1) THEN
                     CALL prepare_exact_rpa_modes(fm_S(1), Eigenval_scf(:, 1, 1), homo(1), &
                                                  mp2_env%ri_g0w0, para_env_RPA, peak_weighted_modes)
                     ALLOCATE (peak_weighted_one_shot(gw_corr_lev_tot))
                  END IF
                  ! all means of this cycle are evaluated with the incoming energies in G, Eigenval, which
                  ! are also the centers of the frequency grids; Eigenval is only updated afterwards in
                  ! print_and_update_peak_weighted
                  ALLOCATE (peak_weighted_energies(gw_corr_lev_tot))
                  CALL compute_exact_rpa_peak_weighted(fm_S_gw(1), peak_weighted_modes, &
                                                       Eigenval_scf(:, 1, 1), Eigenval(:, 1, 1), homo(1), &
                                                       mp2_env%ri_g0w0, para_env_RPA, unit_nr, count_sc_GW0, &
                                                       peak_weighted_energies, vec_gw_dos)
               ELSE
                  CALL compute_exact_rpa_diag(fm_S(1), fm_S_gw(1), Eigenval_scf(:, 1, 1), homo(1), &
                                              mp2_env%ri_g0w0, para_env_RPA, unit_nr, &
                                              vec_gw_energ(:, 1, 1), z_value(:, 1, 1), m_value(:, 1, 1), vec_gw_dos)
               END IF
            ELSE
               DO n_level_gw = 1, gw_corr_lev_tot
                  ! processes perform different fits
                  IF (MODULO(n_level_gw, para_env%num_pe) /= para_env%mepos) CYCLE

                  SELECT CASE (mp2_env%ri_g0w0%analytic_continuation)
                  CASE (gw_two_pole_model)
                     CALL fit_and_continuation_2pole(vec_gw_energ(:, ikp, 1), vec_omega_fit_gw, &
                                                     z_value(:, ikp, 1), m_value(:, ikp, 1), vec_Sigma_c_gw(:, :, ikp, 1), &
                                                     mp2_env%ri_g0w0%vec_Sigma_x_minus_vxc_gw(:, 1, ikp), &
                                                     Eigenval(:, ikp, 1), Eigenval_scf(:, ikp, 1), n_level_gw, &
                                                     gw_corr_lev_occ(1), gw_corr_lev_virt(1), num_poles, &
                                                     num_fit_points, crossing_search, homo(1), stop_crit, &
                                                     fermi_level_offset, do_im_time)

                  CASE (gw_pade_approx)
                     CALL continuation_pade(vec_gw_energ(:, ikp, 1), vec_omega_fit_gw, &
                                            z_value(:, ikp, 1), m_value(:, ikp, 1), vec_Sigma_c_gw(:, :, ikp, 1), &
                                            mp2_env%ri_g0w0%vec_Sigma_x_minus_vxc_gw(:, 1, ikp), &
                                            Eigenval(:, ikp, 1), Eigenval_scf(:, ikp, 1), &
                                            mp2_env%ri_g0w0%do_hedin_shift, n_level_gw, &
                                            gw_corr_lev_occ(1), gw_corr_lev_virt(1), mp2_env%ri_g0w0%nparam_pade, &
                                            num_fit_points, crossing_search, homo(1), fermi_level_offset, &
                                            do_im_time, mp2_env%ri_g0w0%print_self_energy, count_ev_sc_GW, &
                                            vec_gw_dos, dos_lower_bound, dos_precision, ndos, &
                                            mp2_env%ri_g0w0%min_level_self_energy, &
                                            mp2_env%ri_g0w0%max_level_self_energy, mp2_env%ri_g0w0%dos_eta, &
                                            mp2_env%ri_g0w0%dos_min, mp2_env%ri_g0w0%dos_max, &
                                            output_spin=MERGE(1, 0, my_open_shell), &
                                            output_kpoint=MERGE(ikp, 0, nkp_self_energy > 1))
                  CASE DEFAULT
                     CPABORT("Only two-model and Pade approximation are implemented.")
                  END SELECT

                  IF (my_open_shell) THEN
                     SELECT CASE (mp2_env%ri_g0w0%analytic_continuation)
                     CASE (gw_two_pole_model)
                        CALL fit_and_continuation_2pole( &
                           vec_gw_energ(:, ikp, 2), vec_omega_fit_gw, &
                           z_value(:, ikp, 2), m_value(:, ikp, 2), vec_Sigma_c_gw(:, :, ikp, 2), &
                           mp2_env%ri_g0w0%vec_Sigma_x_minus_vxc_gw(:, 2, ikp), &
                           Eigenval(:, ikp, 2), Eigenval_scf(:, ikp, 2), n_level_gw, &
                           gw_corr_lev_occ(2), gw_corr_lev_virt(2), num_poles, &
                           num_fit_points, crossing_search, homo(2), stop_crit, &
                           fermi_level_offset, do_im_time)
                     CASE (gw_pade_approx)
                        CALL continuation_pade(vec_gw_energ(:, ikp, 2), vec_omega_fit_gw, &
                                               z_value(:, ikp, 2), m_value(:, ikp, 2), vec_Sigma_c_gw(:, :, ikp, 2), &
                                               mp2_env%ri_g0w0%vec_Sigma_x_minus_vxc_gw(:, 2, ikp), &
                                               Eigenval(:, ikp, 2), Eigenval_scf(:, ikp, 2), &
                                               mp2_env%ri_g0w0%do_hedin_shift, n_level_gw, &
                                               gw_corr_lev_occ(2), gw_corr_lev_virt(2), mp2_env%ri_g0w0%nparam_pade, &
                                               num_fit_points, crossing_search, homo(2), &
                                               fermi_level_offset, do_im_time, &
                                               mp2_env%ri_g0w0%print_self_energy, count_ev_sc_GW, &
                                               vec_gw_dos, dos_lower_bound, dos_precision, ndos, &
                                               mp2_env%ri_g0w0%min_level_self_energy, &
                                               mp2_env%ri_g0w0%max_level_self_energy, mp2_env%ri_g0w0%dos_eta, &
                                               mp2_env%ri_g0w0%dos_min, mp2_env%ri_g0w0%dos_max, &
                                               output_spin=2, output_kpoint=MERGE(ikp, 0, nkp_self_energy > 1))
                     CASE DEFAULT
                        CPABORT("Only two-pole model and Pade approximation are implemented.")
                     END SELECT

                  END IF

               END DO ! n_level_gw

               CALL para_env%sum(vec_gw_energ)
               CALL para_env%sum(z_value)
               CALL para_env%sum(m_value)

               IF (dos_precision /= 0.0_dp) THEN
                  CALL para_env%sum(vec_gw_dos)
               END IF

            END IF

            CALL check_NaN(vec_gw_energ, 0.0_dp)
            CALL check_NaN(z_value, 1.0_dp)
            CALL check_NaN(m_value, 0.0_dp)

            IF (do_im_time .OR. mp2_env%ri_g0w0%iter_sc_GW0 == 1) THEN
               count_ev_sc_GW_print = count_ev_sc_GW
               count_sc_GW0_print = count_sc_GW0
            ELSE
               count_ev_sc_GW_print = count_sc_GW0
               count_sc_GW0_print = count_ev_sc_GW
            END IF

            ! print the quasiparticle energies and update Eigenval in case you do eigenvalue self-consistent GW
            IF (my_open_shell) THEN

               CALL print_and_update_for_ev_sc( &
                  vec_gw_energ(:, ikp, 1), &
                  z_value(:, ikp, 1), m_value(:, ikp, 1), mp2_env%ri_g0w0%vec_Sigma_x_minus_vxc_gw(:, 1, ikp), &
                  Eigenval(:, ikp, 1), Eigenval_last(:, ikp, 1), Eigenval_scf(:, ikp, 1), &
                  gw_corr_lev_occ(1), gw_corr_lev_virt(1), gw_corr_lev_tot, &
                  crossing_search, homo(1), unit_nr, count_ev_sc_GW_print, count_sc_GW0_print, &
                  ikp, nkp_self_energy, kpoints_Sigma, 1, E_VBM_GW, E_CBM_GW, E_VBM_SCF, E_CBM_SCF)

               CALL print_and_update_for_ev_sc( &
                  vec_gw_energ(:, ikp, 2), &
                  z_value(:, ikp, 2), m_value(:, ikp, 2), mp2_env%ri_g0w0%vec_Sigma_x_minus_vxc_gw(:, 2, ikp), &
                  Eigenval(:, ikp, 2), Eigenval_last(:, ikp, 2), Eigenval_scf(:, ikp, 2), &
                  gw_corr_lev_occ(2), gw_corr_lev_virt(2), gw_corr_lev_tot, &
                  crossing_search, homo(2), unit_nr, count_ev_sc_GW_print, count_sc_GW0_print, &
                  ikp, nkp_self_energy, kpoints_Sigma, 2, E_VBM_GW_beta, E_CBM_GW_beta, E_VBM_SCF_beta, E_CBM_SCF_beta)

               IF (do_apply_ic_corr_to_gw .AND. count_ev_sc_GW == 1) THEN

                  CALL apply_ic_corr(Eigenval(:, ikp, 1), Eigenval_scf(:, ikp, 1), ic_corr_list(1)%array, &
                                     gw_corr_lev_occ(1), gw_corr_lev_virt(1), gw_corr_lev_tot, &
                                     homo(1), nmo, unit_nr, do_alpha=.TRUE.)

                  CALL apply_ic_corr(Eigenval(:, ikp, 2), Eigenval_scf(:, ikp, 2), ic_corr_list(2)%array, &
                                     gw_corr_lev_occ(2), gw_corr_lev_virt(2), gw_corr_lev_tot, &
                                     homo(2), nmo, unit_nr, do_beta=.TRUE.)

               END IF

            ELSE IF (do_peak_weighted) THEN

               ! the means replace the energies of the corrected MOs in G; no quasiparticle equation is solved
               CALL print_and_update_peak_weighted(peak_weighted_energies, peak_weighted_one_shot, &
                                                   Eigenval(:, ikp, 1), Eigenval_last(:, ikp, 1), &
                                                   Eigenval_scf(:, ikp, 1), gw_corr_lev_virt(1), homo(1), &
                                                   mp2_env%ri_g0w0, unit_nr, count_sc_GW0, &
                                                   peak_weighted_converged, peak_weighted_max_update)
               DEALLOCATE (peak_weighted_energies)

            ELSE

               CALL print_and_update_for_ev_sc( &
                  vec_gw_energ(:, ikp, 1), &
                  z_value(:, ikp, 1), m_value(:, ikp, 1), mp2_env%ri_g0w0%vec_Sigma_x_minus_vxc_gw(:, 1, ikp), &
                  Eigenval(:, ikp, 1), Eigenval_last(:, ikp, 1), Eigenval_scf(:, ikp, 1), &
                  gw_corr_lev_occ(1), gw_corr_lev_virt(1), gw_corr_lev_tot, &
                  crossing_search, homo(1), unit_nr, count_ev_sc_GW_print, count_sc_GW0_print, &
                  ikp, nkp_self_energy, kpoints_Sigma, 0, E_VBM_GW, E_CBM_GW, E_VBM_SCF, E_CBM_SCF)

               IF (do_apply_ic_corr_to_gw .AND. count_ev_sc_GW == 1) THEN

                  CALL apply_ic_corr(Eigenval(:, ikp, 1), Eigenval_scf(:, ikp, 1), ic_corr_list(1)%array, &
                                     gw_corr_lev_occ(1), gw_corr_lev_virt(1), gw_corr_lev_tot, &
                                     homo(1), nmo, unit_nr)

               END IF

            END IF

         END DO ! ikp

         IF (nkp_self_energy > 1 .AND. unit_nr > 0) THEN

            CALL print_gaps(E_VBM_SCF, E_CBM_SCF, E_VBM_SCF_beta, E_CBM_SCF_beta, &
                            E_VBM_GW, E_CBM_GW, E_VBM_GW_beta, E_CBM_GW_beta, my_open_shell, unit_nr)

         END IF

         ! Decide whether to add spin-orbit splitting of bands, spin-orbit coupling strength comes from
         ! Hartwigsen parametrization (1999) of GTH pseudopotentials
         IF (mp2_env%ri_g0w0%soc_type /= soc_none) THEN
            CALL calculate_and_print_soc(qs_env, Eigenval_scf, Eigenval_scf, gw_corr_lev_occ, gw_corr_lev_virt, &
                                         homo, unit_nr, do_soc_gw=.FALSE., do_soc_scf=.TRUE.)
            CALL calculate_and_print_soc(qs_env, Eigenval, Eigenval_scf, gw_corr_lev_occ, gw_corr_lev_virt, &
                                         homo, unit_nr, do_soc_gw=.TRUE., do_soc_scf=.FALSE.)
         END IF

         logger => cp_get_default_logger()
         IF (logger%para_env%is_source()) THEN
            iunit = cp_logger_get_default_unit_nr()
         ELSE
            iunit = -1
         END IF

         IF (dos_precision /= 0.0_dp) THEN
            IF (iunit > 0) THEN
               CALL open_file('spectral.dat', unit_number=iunit, file_status="UNKNOWN", file_action="WRITE")
               DO idos = 1, ndos
                  ! 1/pi
                  ! [1/Hartree] -> [1/evolt]
                  WRITE (iunit, '(E17.10, E17.10)') (dos_lower_bound + REAL(idos - 1, KIND=dp)*dos_precision)*evolt, &
                     vec_gw_dos(idos)/evolt/pi
               END DO
               CALL close_file(iunit)
            END IF
            DEALLOCATE (vec_gw_dos)
         END IF

         DEALLOCATE (z_value)
         DEALLOCATE (m_value)
         DEALLOCATE (vec_gw_energ)

         exit_ev_gw = .FALSE.

         ! peak-weighted evGW0: converged if the largest update of a corrected MO is < eps_iter;
         ! MOs without correction keep their SCF energies, so shift_unshifted_levels must not be called
         IF (do_peak_weighted) THEN
            IF (peak_weighted_converged) EXIT
            CYCLE
         END IF

         ! if HOMO-LUMO gap differs by less than mp2_env%ri_g0w0%eps_sc_iter, exit ev sc GW loop
         IF (ABS(Eigenval(homo(1), 1, 1) - Eigenval_last(homo(1), 1, 1) - &
                 Eigenval(homo(1) + 1, 1, 1) + Eigenval_last(homo(1) + 1, 1, 1)) &
             < mp2_env%ri_g0w0%eps_iter) THEN
            IF (count_sc_GW0 == 1) exit_ev_gw = .TRUE.
            EXIT
         END IF

         DO ispin = 1, nspins
            CALL shift_unshifted_levels(Eigenval(:, 1, ispin), Eigenval_last(:, 1, ispin), gw_corr_lev_occ(ispin), &
                                        gw_corr_lev_virt(ispin), homo(ispin), nmo)
         END DO

         IF (do_im_time .AND. do_kpoints_Sigma .AND. mp2_env%ri_g0w0%print_local_bandgap) THEN
            CALL print_local_bandgap(qs_env, Eigenval, gw_corr_lev_occ(1), gw_corr_lev_virt(1), homo(1), "GW")
            CALL print_local_bandgap(qs_env, Eigenval_scf, gw_corr_lev_occ(1), gw_corr_lev_virt(1), homo(1), "DFT")
         END IF

         ! in case of N^4 scaling GW, the scGW0 cycle is the eigenvalue sc cycle
         IF (.NOT. do_im_time) EXIT

      END DO ! scGW0

      IF (do_peak_weighted) THEN
         ! a single cycle is the one-shot calculation: there is nothing to converge
         IF (.NOT. peak_weighted_converged .AND. iter_sc_GW0 > 1) THEN
            IF (unit_nr > 0) THEN
               WRITE (unit_nr, '(T3,A,I4,A)') 'Peak-weighted evGW0 NOT converged after', iter_sc_GW0, ' cycles'
               WRITE (unit_nr, '(T3,A,T69,ES12.5)') 'Largest absolute update in the last cycle (eV):', &
                  peak_weighted_max_update*evolt
               WRITE (unit_nr, '(T3,A,T69,ES12.5)') 'It is not below EPS_ITER (eV):', &
                  mp2_env%ri_g0w0%eps_iter*evolt
            END IF
            CPWARN("Peak-weighted evGW0 not converged: the last update is not below EPS_ITER")
         END IF
         CALL release_exact_rpa_modes(peak_weighted_modes)
         DEALLOCATE (peak_weighted_one_shot)
      END IF

      CALL timestop(handle)

   END SUBROUTINE compute_QP_energies

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param Eigenval ...
!> \param Eigenval_scf ...
!> \param gw_corr_lev_occ ...
!> \param gw_corr_lev_virt ...
!> \param homo ...
!> \param unit_nr ...
!> \param do_soc_gw ...
!> \param do_soc_scf ...
! **************************************************************************************************
   SUBROUTINE calculate_and_print_soc(qs_env, Eigenval, Eigenval_scf, gw_corr_lev_occ, gw_corr_lev_virt, &
                                      homo, unit_nr, do_soc_gw, do_soc_scf)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      REAL(KIND=dp), DIMENSION(:, :, :)                  :: Eigenval, Eigenval_scf
      INTEGER, DIMENSION(:), INTENT(IN)                  :: gw_corr_lev_occ, gw_corr_lev_virt, homo
      INTEGER                                            :: unit_nr
      LOGICAL                                            :: do_soc_gw, do_soc_scf

      CHARACTER(LEN=*), PARAMETER :: routineN = 'calculate_and_print_soc'

      INTEGER                                            :: handle, i_dim, i_glob, i_row, ikp, &
                                                            j_col, j_glob, n_level_gw, nao, &
                                                            ncol_local, nkp_self_energy, nrow_local
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: index0
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp) :: avg_occ_QP_shift, avg_virt_QP_shift, E_CBM_GW_SOC, E_GAP_GW_SOC, E_HOMO, &
         E_HOMO_GW_SOC, E_i, E_j, E_LUMO, E_LUMO_GW_SOC, E_VBM_GW_SOC, E_window
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eigenvalues_without_soc_sorted
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eigenvalues
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(cp_cfm_type)                                  :: cfm_mat_h_double, cfm_mat_h_ks, &
                                                            cfm_mat_s_double, cfm_mat_work_double, &
                                                            cfm_mo_coeff, cfm_mo_coeff_double
      TYPE(cp_cfm_type), POINTER                         :: cmos
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s, matrix_s_desymm
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: mat_VSOC_lx_kp, mat_VSOC_ly_kp, &
                                                            mat_VSOC_lz_kp, matrix_dummy, &
                                                            matrix_l, matrix_pot_dummy
      TYPE(dbcsr_type), DIMENSION(3)                     :: mat_l_gamma
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_type), POINTER                         :: kpoints_Sigma
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_orb, sap_ppnl
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_force_type), DIMENSION(:), POINTER         :: force
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(scf_control_type), POINTER                    :: scf_control
      TYPE(virial_type), POINTER                         :: virial

      CALL timeset(routineN, handle)

      CPASSERT(do_soc_gw .NEQV. do_soc_scf)

      CALL get_qs_env(qs_env=qs_env, &
                      matrix_s=matrix_s, &
                      para_env=para_env, &
                      qs_kind_set=qs_kind_set, &
                      sab_orb=sab_orb, &
                      atomic_kind_set=atomic_kind_set, &
                      particle_set=particle_set, &
                      sap_ppnl=sap_ppnl, &
                      dft_control=dft_control, &
                      scf_control=scf_control)

      NULLIFY (matrix_l, matrix_pot_dummy, matrix_dummy, force, virial)
      CALL cp_dbcsr_create_set_from_nbl(matrix_l, 3, 1, matrix_s(1)%matrix, sab_orb, dbcsr_type_antisymmetric)
      CALL cp_dbcsr_create_set_from_nbl(matrix_pot_dummy, 1, 1, matrix_s(1)%matrix, sab_orb)

      CALL build_core_ppnl(matrix_pot_dummy, matrix_dummy, force, virial, .FALSE., .FALSE., 0, &
                           qs_kind_set, atomic_kind_set, particle_set, sab_orb, sap_ppnl, &
                           dft_control%qs_control%eps_ppnl, nimages=1, basis_type="ORB", matrix_l=matrix_l)
      CALL dbcsr_deallocate_matrix_set(matrix_pot_dummy)

      DO i_dim = 1, 3
         CALL dbcsr_desymmetrize(matrix_l(i_dim, 1)%matrix, mat_l_gamma(i_dim))
      END DO
      CALL dbcsr_deallocate_matrix_set(matrix_l)

      kpoints_Sigma => qs_env%mp2_env%ri_rpa_im_time%kpoints_Sigma

      CALL mat_kp_from_mat_gamma(qs_env, mat_VSOC_lx_kp, mat_l_gamma(1), kpoints_Sigma, 1, .FALSE.)
      CALL mat_kp_from_mat_gamma(qs_env, mat_VSOC_ly_kp, mat_l_gamma(2), kpoints_Sigma, 1, .FALSE.)
      CALL mat_kp_from_mat_gamma(qs_env, mat_VSOC_lz_kp, mat_l_gamma(3), kpoints_Sigma, 1, .FALSE.)
      DO i_dim = 1, 3
         CALL dbcsr_release(mat_l_gamma(i_dim))
      END DO

      nkp_self_energy = kpoints_Sigma%nkp

      CALL get_mo_set(kpoints_Sigma%kp_env(1)%mos(1), cmo_coeff=cmos)

      CALL create_cfm_double_row_col_size(cmos, cfm_mat_h_double)
      CALL create_cfm_double_row_col_size(cmos, cfm_mat_s_double)
      CALL create_cfm_double_row_col_size(cmos, cfm_mo_coeff_double)
      CALL create_cfm_double_row_col_size(cmos, cfm_mat_work_double)

      CALL cp_cfm_set_all(cfm_mo_coeff_double, z_zero)

      CALL cp_cfm_create(cfm_mo_coeff, cmos%matrix_struct)
      CALL cp_cfm_create(cfm_mat_h_ks, cmos%matrix_struct)

      CALL cp_cfm_get_info(matrix=cmos, nrow_global=nao)

      NULLIFY (matrix_s_desymm)
      CALL dbcsr_allocate_matrix_set(matrix_s_desymm, 1)
      ALLOCATE (matrix_s_desymm(1)%matrix)
      CALL dbcsr_create(matrix=matrix_s_desymm(1)%matrix, template=matrix_s(1)%matrix, &
                        matrix_type=dbcsr_type_no_symmetry)
      CALL dbcsr_desymmetrize(matrix_s(1)%matrix, matrix_s_desymm(1)%matrix)

      ALLOCATE (eigenvalues(2*nao))
      eigenvalues = 0.0_dp
      ALLOCATE (eigenvalues_without_soc_sorted(2*nao))

      E_window = qs_env%mp2_env%ri_g0w0%soc_energy_window
      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T3,A)') ' '
         WRITE (unit_nr, '(T3,A)') '------------------------------------------------------------------------------'
         WRITE (unit_nr, '(T3,A)') ' '
         WRITE (unit_nr, '(T3,A,F42.1)') 'GW_SOC_INFO | SOC energy window (eV)', E_window*evolt
      END IF

      E_VBM_GW_SOC = -1000.0_dp
      E_CBM_GW_SOC = 1000.0_dp

      DO ikp = 1, nkp_self_energy

         CALL get_mo_set(kpoints_Sigma%kp_env(ikp)%mos(1), cmo_coeff=cmos)
         CALL cp_cfm_to_cfm(cmos, cfm_mo_coeff)

         ! ispin = 1
         avg_occ_QP_shift = SUM(Eigenval(homo(1) - gw_corr_lev_occ(1) + 1:homo(1), ikp, 1) - &
                                Eigenval_scf(homo(1) - gw_corr_lev_occ(1) + 1:homo(1), ikp, 1))/gw_corr_lev_occ(1)
         avg_virt_QP_shift = SUM(Eigenval(homo(1):homo(1) + gw_corr_lev_virt(1), ikp, 1) - &
                                 Eigenval_scf(homo(1):homo(1) + gw_corr_lev_virt(1), ikp, 1))/gw_corr_lev_virt(1)

         IF (gw_corr_lev_occ(1) < homo(1)) THEN
            Eigenval(1:homo(1) - gw_corr_lev_occ(1), ikp, 1) = Eigenval_scf(1:homo(1) - gw_corr_lev_occ(1), ikp, 1) &
                                                               + avg_occ_QP_shift
         END IF
         IF (gw_corr_lev_virt(1) < nao - homo(1) + 1) THEN
            Eigenval(homo(1) + gw_corr_lev_virt(1) + 1:nao, ikp, 1) = Eigenval_scf(homo(1) + gw_corr_lev_virt(1) + 1:nao, ikp, 1) &
                                                                      + avg_virt_QP_shift
         END IF

         CALL cp_cfm_set_all(cfm_mat_h_double, z_zero)
         CALL add_dbcsr_submatrix(cfm_mat_h_double, mat_VSOC_lx_kp(ikp, 1:2), cfm_mat_h_ks, nao + 1, 1, z_one, .TRUE.)
         CALL add_dbcsr_submatrix(cfm_mat_h_double, mat_VSOC_ly_kp(ikp, 1:2), cfm_mat_h_ks, nao + 1, 1, gaussi, .TRUE.)
         CALL add_dbcsr_submatrix(cfm_mat_h_double, mat_VSOC_lz_kp(ikp, 1:2), cfm_mat_h_ks, 1, 1, z_one, .FALSE.)
         CALL add_dbcsr_submatrix(cfm_mat_h_double, mat_VSOC_lz_kp(ikp, 1:2), cfm_mat_h_ks, nao + 1, nao + 1, -z_one, .FALSE.)

         ! trafo to MO basis
         cfm_mo_coeff_double%local_data = z_zero
         CALL add_cfm_submatrix(cfm_mo_coeff_double, cfm_mo_coeff, 1, 1)
         CALL add_cfm_submatrix(cfm_mo_coeff_double, cfm_mo_coeff, nao + 1, nao + 1)

         CALL cp_cfm_get_info(matrix=cfm_mat_h_double, &
                              nrow_local=nrow_local, &
                              ncol_local=ncol_local, &
                              row_indices=row_indices, &
                              col_indices=col_indices)

         CALL parallel_gemm(transa="N", transb="N", m=2*nao, n=2*nao, k=2*nao, alpha=z_one, &
                            matrix_a=cfm_mat_h_double, matrix_b=cfm_mo_coeff_double, beta=z_zero, &
                            matrix_c=cfm_mat_work_double)

         CALL parallel_gemm(transa="C", transb="N", m=2*nao, n=2*nao, k=2*nao, alpha=z_one, &
                            matrix_a=cfm_mo_coeff_double, matrix_b=cfm_mat_work_double, beta=z_zero, &
                            matrix_c=cfm_mat_h_double)

         CALL cp_cfm_get_info(matrix=cfm_mat_h_double, &
                              nrow_local=nrow_local, &
                              ncol_local=ncol_local, &
                              row_indices=row_indices, &
                              col_indices=col_indices)

         CALL cp_cfm_set_all(cfm_mat_s_double, z_zero)

         E_HOMO = Eigenval(homo(1), ikp, 1)
         E_LUMO = Eigenval(homo(1) + 1, ikp, 1)

         CALL para_env%sync()

         DO i_row = 1, nrow_local
         DO j_col = 1, ncol_local
            i_glob = row_indices(i_row)
            j_glob = col_indices(j_col)
            IF (i_glob <= nao) THEN
               E_i = Eigenval(i_glob, ikp, 1)
            ELSE
               E_i = Eigenval(i_glob - nao, ikp, 1)
            END IF
            IF (j_glob <= nao) THEN
               E_j = Eigenval(j_glob, ikp, 1)
            ELSE
               E_j = Eigenval(j_glob - nao, ikp, 1)
            END IF

            ! add eigenvalues to diagonal entries
            IF (i_glob == j_glob) THEN
               cfm_mat_h_double%local_data(i_row, j_col) = cfm_mat_h_double%local_data(i_row, j_col) + E_i*z_one
               cfm_mat_s_double%local_data(i_row, j_col) = z_one
            ELSE
               IF (E_i < E_HOMO - 0.5_dp*E_window .OR. E_i > E_LUMO + 0.5_dp*E_window .OR. &
                   E_j < E_HOMO - 0.5_dp*E_window .OR. E_j > E_LUMO + 0.5_dp*E_window) THEN
                  cfm_mat_h_double%local_data(i_row, j_col) = z_zero
               END IF
            END IF

         END DO
         END DO

         CALL para_env%sync()

         eigenvalues = 0.0_dp
         CALL cp_cfm_geeig_canon(cfm_mat_h_double, cfm_mat_s_double, cfm_mo_coeff_double, eigenvalues, &
                                 cfm_mat_work_double, scf_control%eps_eigval)

         eigenvalues_without_soc_sorted(1:nao) = Eigenval(:, ikp, 1)
         eigenvalues_without_soc_sorted(nao + 1:2*nao) = Eigenval(:, ikp, 1)
         ALLOCATE (index0(2*nao))
         CALL sort(eigenvalues_without_soc_sorted, 2*nao, index0)
         DEALLOCATE (index0)

         E_HOMO_GW_SOC = MAXVAL(eigenvalues(2*homo(1) - 2*gw_corr_lev_occ(1) + 1:2*homo(1)))
         E_LUMO_GW_SOC = MINVAL(eigenvalues(2*homo(1) + 1:2*homo(1) + 2*gw_corr_lev_virt(1)))
         E_GAP_GW_SOC = E_LUMO_GW_SOC - E_HOMO_GW_SOC
         IF (E_HOMO_GW_SOC > E_VBM_GW_SOC) E_VBM_GW_SOC = E_HOMO_GW_SOC
         IF (E_LUMO_GW_SOC < E_CBM_GW_SOC) E_CBM_GW_SOC = E_LUMO_GW_SOC

         IF (unit_nr > 0) THEN
            WRITE (unit_nr, '(T3,A)') ' '
            WRITE (unit_nr, '(T3,A7,I3,A3,I3,A8,3F7.3,A12,3F7.3)') 'Kpoint ', ikp, '  /', nkp_self_energy, &
               '   xkp =', kpoints_Sigma%xkp(1, ikp), kpoints_Sigma%xkp(2, ikp), kpoints_Sigma%xkp(3, ikp), &
               '  and  xkp =', -kpoints_Sigma%xkp(1, ikp), -kpoints_Sigma%xkp(2, ikp), -kpoints_Sigma%xkp(3, ikp)
            WRITE (unit_nr, '(T3,A)') ' '
            IF (do_soc_gw) THEN
               WRITE (unit_nr, '(T3,A)') ' '
               WRITE (unit_nr, '(T3,A,F13.4)') 'GW_SOC_INFO | Average GW shift of occupied levels compared to SCF', &
                  avg_occ_QP_shift*evolt
               WRITE (unit_nr, '(T3,A,F11.4)') 'GW_SOC_INFO | Average GW shift of unoccupied levels compared to SCF', &
                  avg_virt_QP_shift*evolt
               WRITE (unit_nr, '(T3,A)') ' '
               WRITE (unit_nr, '(T3,2A)') 'Molecular orbital   E_GW with SOC (eV)   E_GW without SOC (eV)  SOC shift (eV)'
            ELSE
               WRITE (unit_nr, '(T3,2A)') 'Molecular orbital  E_SCF with SOC (eV)  E_SCF without SOC (eV)  SOC shift (eV)'
            END IF

            DO n_level_gw = 2*(homo(1) - gw_corr_lev_occ(1)) + 1, 2*homo(1)
               WRITE (unit_nr, '(T3,I4,A,3F21.4)') n_level_gw, ' ( occ )   ', eigenvalues(n_level_gw)*evolt, &
                  eigenvalues_without_soc_sorted(n_level_gw)*evolt, &
                  (eigenvalues(n_level_gw) - eigenvalues_without_soc_sorted(n_level_gw))*evolt
            END DO
            DO n_level_gw = 2*homo(1) + 1, 2*(homo(1) + gw_corr_lev_virt(1))
               WRITE (unit_nr, '(T3,I4,A,3F21.4)') n_level_gw, ' ( vir )   ', eigenvalues(n_level_gw)*evolt, &
                  eigenvalues_without_soc_sorted(n_level_gw)*evolt, &
                  (eigenvalues(n_level_gw) - eigenvalues_without_soc_sorted(n_level_gw))*evolt
            END DO
            WRITE (unit_nr, '(T3,A)') ' '
            IF (do_soc_gw) THEN
               WRITE (unit_nr, '(T3,A,F38.4)') 'GW+SOC direct gap at current kpoint (eV)', E_GAP_GW_SOC*evolt
            ELSE
               WRITE (unit_nr, '(T3,A,F37.4)') 'SCF+SOC direct gap at current kpoint (eV)', E_GAP_GW_SOC*evolt
            END IF
            WRITE (unit_nr, '(T3,A)') ' '
            WRITE (unit_nr, '(T3,A)') '------------------------------------------------------------------------------'
         END IF

      END DO

      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T3,A)') ' '
         IF (do_soc_gw) THEN
            WRITE (unit_nr, '(T3,A,F46.4)') 'GW+SOC valence band maximum (eV)', E_VBM_GW_SOC*evolt
            WRITE (unit_nr, '(T3,A,F43.4)') 'GW+SOC conduction band minimum (eV)', E_CBM_GW_SOC*evolt
            WRITE (unit_nr, '(T3,A,F59.4)') 'GW+SOC bandgap (eV)', (E_CBM_GW_SOC - E_VBM_GW_SOC)*evolt
         ELSE
            WRITE (unit_nr, '(T3,A,F45.4)') 'SCF+SOC valence band maximum (eV)', E_VBM_GW_SOC*evolt
            WRITE (unit_nr, '(T3,A,F42.4)') 'SCF+SOC conduction band minimum (eV)', E_CBM_GW_SOC*evolt
            WRITE (unit_nr, '(T3,A,F58.4)') 'SCF+SOC bandgap (eV)', (E_CBM_GW_SOC - E_VBM_GW_SOC)*evolt
         END IF
      END IF

      CALL dbcsr_deallocate_matrix_set(mat_VSOC_lx_kp)
      CALL dbcsr_deallocate_matrix_set(mat_VSOC_ly_kp)
      CALL dbcsr_deallocate_matrix_set(mat_VSOC_lz_kp)
      CALL dbcsr_deallocate_matrix_set(matrix_s_desymm)

      CALL cp_cfm_release(cfm_mat_h_double)
      CALL cp_cfm_release(cfm_mat_s_double)
      CALL cp_cfm_release(cfm_mo_coeff_double)
      CALL cp_cfm_release(cfm_mo_coeff)
      CALL cp_cfm_release(cfm_mat_h_ks)
      CALL cp_cfm_release(cfm_mat_work_double)
      DEALLOCATE (eigenvalues)

      CALL timestop(handle)

   END SUBROUTINE calculate_and_print_soc

! **************************************************************************************************
!> \brief ...
!> \param cfm_mat_target ...
!> \param mat_source ...
!> \param cfm_source_template ...
!> \param nstart_row ...
!> \param nstart_col ...
!> \param factor ...
!> \param add_also_herm_conj ...
! **************************************************************************************************
   SUBROUTINE add_dbcsr_submatrix(cfm_mat_target, mat_source, cfm_source_template, &
                                  nstart_row, nstart_col, factor, add_also_herm_conj)
      TYPE(cp_cfm_type)                                  :: cfm_mat_target
      TYPE(dbcsr_p_type), DIMENSION(:)                   :: mat_source
      TYPE(cp_cfm_type)                                  :: cfm_source_template
      INTEGER                                            :: nstart_row, nstart_col
      COMPLEX(KIND=dp)                                   :: factor
      LOGICAL                                            :: add_also_herm_conj

      CHARACTER(LEN=*), PARAMETER :: routineN = 'add_dbcsr_submatrix'

      INTEGER                                            :: handle, nao
      TYPE(cp_cfm_type)                                  :: cfm_mat_work_double, &
                                                            cfm_mat_work_double_2
      TYPE(cp_fm_type)                                   :: fm_mat_work_double_im, &
                                                            fm_mat_work_double_re, fm_mat_work_im, &
                                                            fm_mat_work_re

      CALL timeset(routineN, handle)

      CALL cp_fm_create(fm_mat_work_double_re, cfm_mat_target%matrix_struct)
      CALL cp_fm_create(fm_mat_work_double_im, cfm_mat_target%matrix_struct)
      CALL cp_fm_set_all(fm_mat_work_double_re, 0.0_dp)
      CALL cp_fm_set_all(fm_mat_work_double_im, 0.0_dp)

      CALL cp_cfm_create(cfm_mat_work_double, cfm_mat_target%matrix_struct)
      CALL cp_cfm_create(cfm_mat_work_double_2, cfm_mat_target%matrix_struct)
      CALL cp_cfm_set_all(cfm_mat_work_double, z_zero)
      CALL cp_cfm_set_all(cfm_mat_work_double_2, z_zero)

      CALL cp_fm_create(fm_mat_work_re, cfm_source_template%matrix_struct)
      CALL cp_fm_create(fm_mat_work_im, cfm_source_template%matrix_struct)

      CALL copy_dbcsr_to_fm(mat_source(1)%matrix, fm_mat_work_re)
      CALL copy_dbcsr_to_fm(mat_source(2)%matrix, fm_mat_work_im)

      CALL cp_cfm_get_info(cfm_source_template, nrow_global=nao)

      CALL cp_fm_to_fm_submat(msource=fm_mat_work_re, mtarget=fm_mat_work_double_re, &
                              nrow=nao, ncol=nao, &
                              s_firstrow=1, s_firstcol=1, &
                              t_firstrow=nstart_row, t_firstcol=nstart_col)

      CALL cp_fm_to_fm_submat(msource=fm_mat_work_im, mtarget=fm_mat_work_double_im, &
                              nrow=nao, ncol=nao, &
                              s_firstrow=1, s_firstcol=1, &
                              t_firstrow=nstart_row, t_firstcol=nstart_col)

      CALL cp_cfm_scale_and_add_fm(z_one, cfm_mat_work_double, z_one, fm_mat_work_double_re)
      CALL cp_cfm_scale_and_add_fm(z_one, cfm_mat_work_double, gaussi, fm_mat_work_double_im)

      CALL cp_cfm_scale(factor, cfm_mat_work_double)

      CALL cp_cfm_scale_and_add(z_one, cfm_mat_target, z_one, cfm_mat_work_double)

      IF (add_also_herm_conj) THEN
         CALL cp_cfm_transpose(cfm_mat_work_double, 'C', cfm_mat_work_double_2)
         CALL cp_cfm_scale_and_add(z_one, cfm_mat_target, z_one, cfm_mat_work_double_2)
      END IF

      CALL cp_fm_release(fm_mat_work_double_re)
      CALL cp_fm_release(fm_mat_work_double_im)
      CALL cp_cfm_release(cfm_mat_work_double)
      CALL cp_cfm_release(cfm_mat_work_double_2)
      CALL cp_fm_release(fm_mat_work_re)
      CALL cp_fm_release(fm_mat_work_im)

      CALL timestop(handle)

   END SUBROUTINE add_dbcsr_submatrix

! **************************************************************************************************
!> \brief ...
!> \param cfm_mat_target ...
!> \param cfm_mat_source ...
!> \param nstart_row ...
!> \param nstart_col ...
! **************************************************************************************************
   SUBROUTINE add_cfm_submatrix(cfm_mat_target, cfm_mat_source, nstart_row, nstart_col)

      TYPE(cp_cfm_type)                                  :: cfm_mat_target, cfm_mat_source
      INTEGER                                            :: nstart_row, nstart_col

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'add_cfm_submatrix'

      INTEGER                                            :: handle, nao
      TYPE(cp_fm_type)                                   :: fm_mat_work_double_im, &
                                                            fm_mat_work_double_re, fm_mat_work_im, &
                                                            fm_mat_work_re

      CALL timeset(routineN, handle)

      CALL cp_fm_create(fm_mat_work_double_re, cfm_mat_target%matrix_struct)
      CALL cp_fm_create(fm_mat_work_double_im, cfm_mat_target%matrix_struct)
      CALL cp_fm_set_all(fm_mat_work_double_re, 0.0_dp)
      CALL cp_fm_set_all(fm_mat_work_double_im, 0.0_dp)

      CALL cp_fm_create(fm_mat_work_re, cfm_mat_source%matrix_struct)
      CALL cp_fm_create(fm_mat_work_im, cfm_mat_source%matrix_struct)
      CALL cp_cfm_to_fm(cfm_mat_source, fm_mat_work_re, fm_mat_work_im)

      CALL cp_cfm_get_info(cfm_mat_source, nrow_global=nao)

      CALL cp_fm_to_fm_submat(msource=fm_mat_work_re, mtarget=fm_mat_work_double_re, &
                              nrow=nao, ncol=nao, &
                              s_firstrow=1, s_firstcol=1, &
                              t_firstrow=nstart_row, t_firstcol=nstart_col)

      CALL cp_fm_to_fm_submat(msource=fm_mat_work_im, mtarget=fm_mat_work_double_im, &
                              nrow=nao, ncol=nao, &
                              s_firstrow=1, s_firstcol=1, &
                              t_firstrow=nstart_row, t_firstcol=nstart_col)

      CALL cp_cfm_scale_and_add_fm(z_one, cfm_mat_target, z_one, fm_mat_work_double_re)
      CALL cp_cfm_scale_and_add_fm(z_one, cfm_mat_target, gaussi, fm_mat_work_double_im)

      CALL cp_fm_release(fm_mat_work_double_re)
      CALL cp_fm_release(fm_mat_work_double_im)
      CALL cp_fm_release(fm_mat_work_re)
      CALL cp_fm_release(fm_mat_work_im)

      CALL timestop(handle)

   END SUBROUTINE add_cfm_submatrix

! **************************************************************************************************
!> \brief ...
!> \param cfm_orig ...
!> \param cfm_double ...
! **************************************************************************************************
   SUBROUTINE create_cfm_double_row_col_size(cfm_orig, cfm_double)
      TYPE(cp_cfm_type)                                  :: cfm_orig, cfm_double

      CHARACTER(LEN=*), PARAMETER :: routineN = 'create_cfm_double_row_col_size'

      INTEGER                                            :: handle, ncol_global_orig, &
                                                            nrow_global_orig
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct_double

      CALL timeset(routineN, handle)

      CALL cp_cfm_get_info(matrix=cfm_orig, nrow_global=nrow_global_orig, ncol_global=ncol_global_orig)

      CALL cp_fm_struct_create(fm_struct_double, &
                               nrow_global=2*nrow_global_orig, &
                               ncol_global=2*ncol_global_orig, &
                               template_fmstruct=cfm_orig%matrix_struct)

      CALL cp_cfm_create(cfm_double, fm_struct_double)

      CALL cp_fm_struct_release(fm_struct_double)

      CALL timestop(handle)

   END SUBROUTINE create_cfm_double_row_col_size

! **************************************************************************************************
!> \brief ...
!> \param E_VBM_SCF ...
!> \param E_CBM_SCF ...
!> \param E_VBM_SCF_beta ...
!> \param E_CBM_SCF_beta ...
!> \param E_VBM_GW ...
!> \param E_CBM_GW ...
!> \param E_VBM_GW_beta ...
!> \param E_CBM_GW_beta ...
!> \param my_open_shell ...
!> \param unit_nr ...
! **************************************************************************************************
   SUBROUTINE print_gaps(E_VBM_SCF, E_CBM_SCF, E_VBM_SCF_beta, E_CBM_SCF_beta, &
                         E_VBM_GW, E_CBM_GW, E_VBM_GW_beta, E_CBM_GW_beta, my_open_shell, unit_nr)

      REAL(KIND=dp)                                      :: E_VBM_SCF, E_CBM_SCF, E_VBM_SCF_beta, &
                                                            E_CBM_SCF_beta, E_VBM_GW, E_CBM_GW, &
                                                            E_VBM_GW_beta, E_CBM_GW_beta
      LOGICAL                                            :: my_open_shell
      INTEGER                                            :: unit_nr

      IF (my_open_shell) THEN
         WRITE (unit_nr, '(T3,A)') ' '
         WRITE (unit_nr, '(T3,A,F43.4)') 'Alpha SCF valence band maximum (eV)', E_VBM_SCF*evolt
         WRITE (unit_nr, '(T3,A,F40.4)') 'Alpha SCF conduction band minimum (eV)', E_CBM_SCF*evolt
         WRITE (unit_nr, '(T3,A,F56.4)') 'Alpha SCF bandgap (eV)', (E_CBM_SCF - E_VBM_SCF)*evolt
         WRITE (unit_nr, '(T3,A)') ' '
         WRITE (unit_nr, '(T3,A,F44.4)') 'Beta SCF valence band maximum (eV)', E_VBM_SCF_beta*evolt
         WRITE (unit_nr, '(T3,A,F41.4)') 'Beta SCF conduction band minimum (eV)', E_CBM_SCF_beta*evolt
         WRITE (unit_nr, '(T3,A,F57.4)') 'Beta SCF bandgap (eV)', (E_CBM_SCF_beta - E_VBM_SCF_beta)*evolt
         WRITE (unit_nr, '(T3,A)') ' '
         WRITE (unit_nr, '(T3,A,F44.4)') 'Alpha GW valence band maximum (eV)', E_VBM_GW*evolt
         WRITE (unit_nr, '(T3,A,F41.4)') 'Alpha GW conduction band minimum (eV)', E_CBM_GW*evolt
         WRITE (unit_nr, '(T3,A,F57.4)') 'Alpha GW bandgap (eV)', (E_CBM_GW - E_VBM_GW)*evolt
         WRITE (unit_nr, '(T3,A)') ' '
         WRITE (unit_nr, '(T3,A,F45.4)') 'Beta GW valence band maximum (eV)', E_VBM_GW_beta*evolt
         WRITE (unit_nr, '(T3,A,F42.4)') 'Beta GW conduction band minimum (eV)', E_CBM_GW_beta*evolt
         WRITE (unit_nr, '(T3,A,F58.4)') 'Beta GW bandgap (eV)', (E_CBM_GW_beta - E_VBM_GW_beta)*evolt
      ELSE
         WRITE (unit_nr, '(T3,A)') ' '
         WRITE (unit_nr, '(T3,A,F49.4)') 'SCF valence band maximum (eV)', E_VBM_SCF*evolt
         WRITE (unit_nr, '(T3,A,F46.4)') 'SCF conduction band minimum (eV)', E_CBM_SCF*evolt
         WRITE (unit_nr, '(T3,A,F62.4)') 'SCF bandgap (eV)', (E_CBM_SCF - E_VBM_SCF)*evolt
         WRITE (unit_nr, '(T3,A)') ' '
         WRITE (unit_nr, '(T3,A,F50.4)') 'GW valence band maximum (eV)', E_VBM_GW*evolt
         WRITE (unit_nr, '(T3,A,F47.4)') 'GW conduction band minimum (eV)', E_CBM_GW*evolt
         WRITE (unit_nr, '(T3,A,F63.4)') 'GW bandgap (eV)', (E_CBM_GW - E_VBM_GW)*evolt
      END IF

   END SUBROUTINE print_gaps

! **************************************************************************************************
!> \brief ...
!> \param array ...
!> \param real_value ...
! **************************************************************************************************
   SUBROUTINE check_NaN(array, real_value)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :), &
         INTENT(INOUT)                                   :: array
      REAL(KIND=dp), INTENT(IN)                          :: real_value

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'check_NaN'

      INTEGER                                            :: handle, i, j, k

      CALL timeset(routineN, handle)

      DO i = 1, SIZE(array, 1)
      DO j = 1, SIZE(array, 2)
      DO k = 1, SIZE(array, 3)

         ! check for NaN
         IF (array(i, j, k) /= array(i, j, k)) array(i, j, k) = real_value

      END DO
      END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE check_NaN

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param Eigenval ...
!> \param gw_corr_lev_occ ...
!> \param gw_corr_lev_virt ...
!> \param homo ...
!> \param dft_gw_char ...
! **************************************************************************************************
   SUBROUTINE print_local_bandgap(qs_env, Eigenval, gw_corr_lev_occ, gw_corr_lev_virt, homo, dft_gw_char)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: Eigenval
      INTEGER                                            :: gw_corr_lev_occ, gw_corr_lev_virt, homo
      CHARACTER(LEN=*)                                   :: dft_gw_char

      CHARACTER(LEN=*), PARAMETER :: routineN = 'print_local_bandgap'

      INTEGER                                            :: handle, i_E
      TYPE(pw_c1d_gs_type)                               :: rho_g_dummy
      TYPE(pw_pool_type), POINTER                        :: auxbas_pw_pool
      TYPE(pw_r3d_rs_type)                               :: E_CBM_rspace, E_gap_rspace, E_VBM_rspace
      TYPE(pw_r3d_rs_type), ALLOCATABLE, DIMENSION(:)    :: LDOS

      CALL timeset(routineN, handle)

      CALL create_real_space_grids(E_gap_rspace, E_VBM_rspace, E_CBM_rspace, rho_g_dummy, LDOS, auxbas_pw_pool, qs_env)

      CALL calculate_E_gap_rspace(E_gap_rspace, E_VBM_rspace, E_CBM_rspace, rho_g_dummy, &
                                  LDOS, qs_env, Eigenval, gw_corr_lev_occ, gw_corr_lev_virt, homo, dft_gw_char)

      CALL auxbas_pw_pool%give_back_pw(E_gap_rspace)
      CALL auxbas_pw_pool%give_back_pw(E_VBM_rspace)
      CALL auxbas_pw_pool%give_back_pw(E_CBM_rspace)
      CALL auxbas_pw_pool%give_back_pw(rho_g_dummy)
      DO i_E = 1, SIZE(LDOS)
         CALL auxbas_pw_pool%give_back_pw(LDOS(i_E))
      END DO
      DEALLOCATE (LDOS)

      CALL timestop(handle)

   END SUBROUTINE print_local_bandgap

! **************************************************************************************************
!> \brief ...
!> \param E_gap_rspace ...
!> \param E_VBM_rspace ...
!> \param E_CBM_rspace ...
!> \param rho_g_dummy ...
!> \param LDOS ...
!> \param qs_env ...
!> \param Eigenval ...
!> \param gw_corr_lev_occ ...
!> \param gw_corr_lev_virt ...
!> \param homo ...
!> \param dft_gw_char ...
! **************************************************************************************************
   SUBROUTINE calculate_E_gap_rspace(E_gap_rspace, E_VBM_rspace, E_CBM_rspace, rho_g_dummy, &
                                     LDOS, qs_env, Eigenval, gw_corr_lev_occ, gw_corr_lev_virt, homo, dft_gw_char)
      TYPE(pw_r3d_rs_type)                               :: E_gap_rspace, E_VBM_rspace, E_CBM_rspace
      TYPE(pw_c1d_gs_type)                               :: rho_g_dummy
      TYPE(pw_r3d_rs_type), ALLOCATABLE, DIMENSION(:)    :: LDOS
      TYPE(qs_environment_type), POINTER                 :: qs_env
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: Eigenval
      INTEGER                                            :: gw_corr_lev_occ, gw_corr_lev_virt, homo
      CHARACTER(LEN=*)                                   :: dft_gw_char

      CHARACTER(LEN=*), PARAMETER :: routineN = 'calculate_E_gap_rspace'

      INTEGER :: handle, i_E, i_img, i_spin, i_x, i_y, i_z, ikp, imo, n_E, n_E_occ, n_x_end, &
         n_x_start, n_y_end, n_y_start, n_z_end, n_z_start, nimg, nkp, nkp_self_energy
      REAL(KIND=dp)                                      :: avg_LDOS_occ, avg_LDOS_virt, d_E, E_CBM, &
                                                            E_CBM_at_k, E_diff, E_VBM, E_VBM_at_k
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: E_array
      REAL(KIND=dp), DIMENSION(:), POINTER               :: occupation
      TYPE(cp_fm_struct_type), POINTER                   :: matrix_struct
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fm_work
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s, rho_ao
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rho_ao_weighted
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_type), POINTER                         :: kpoints_Sigma
      TYPE(mp2_type), POINTER                            :: mp2_env
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_orb
      TYPE(particle_list_type), POINTER                  :: particles
      TYPE(qs_ks_env_type), POINTER                      :: ks_env
      TYPE(qs_scf_env_type), POINTER                     :: scf_env
      TYPE(qs_subsys_type), POINTER                      :: subsys
      TYPE(section_vals_type), POINTER                   :: gw_section

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env=qs_env, para_env=para_env, mp2_env=mp2_env, ks_env=ks_env, matrix_s=matrix_s, &
                      scf_env=scf_env, sab_orb=sab_orb, dft_control=dft_control, subsys=subsys)

      ! compute valence band maximum (VBM) and conduction band minimum (CBM)
      nkp = SIZE(Eigenval, 2)
      E_VBM = -1.0E3_dp
      E_CBM = 1.0E3_dp

      DO ikp = 1, nkp

         E_VBM_at_k = MAXVAL(Eigenval(homo - gw_corr_lev_occ + 1:homo, ikp, 1))
         IF (E_VBM_at_k > E_VBM) E_VBM = E_VBM_at_k

         E_CBM_at_k = MINVAL(Eigenval(homo + 1:homo + gw_corr_lev_virt, ikp, 1))
         IF (E_CBM_at_k < E_CBM) E_CBM = E_CBM_at_k

      END DO

      d_E = mp2_env%ri_g0w0%energy_spacing_print_loc_bandgap

      n_E = INT(mp2_env%ri_g0w0%energy_window_print_loc_bandgap/d_E)

      n_E_occ = n_E/2
      ALLOCATE (E_array(n_E))
      DO i_E = 1, n_E_occ
         E_array(i_E) = E_VBM - REAL(n_E_occ - i_E, KIND=dp)*d_E
      END DO
      DO i_E = n_E_occ + 1, n_E
         E_array(i_E) = E_CBM + REAL(i_E - n_E_occ - 1, KIND=dp)*d_E
      END DO

      kpoints_Sigma => qs_env%mp2_env%ri_rpa_im_time%kpoints_Sigma

      nkp_self_energy = kpoints_Sigma%nkp
      CPASSERT(nkp == nkp_self_energy)

      kpoints_Sigma%sab_nl => sab_orb

      DEALLOCATE (kpoints_Sigma%cell_to_index)
      NULLIFY (kpoints_Sigma%cell_to_index)
      CALL kpoint_init_cell_index(kpoints_Sigma, sab_orb, para_env, dft_control%nimages)

      nimg = MAXVAL(kpoints_Sigma%cell_to_index)

      NULLIFY (rho_ao_weighted)
      CALL dbcsr_allocate_matrix_set(rho_ao_weighted, 2, nimg)

      DO i_spin = 1, 2
         DO i_img = 1, nimg
            ALLOCATE (rho_ao_weighted(i_spin, i_img)%matrix)
            CALL dbcsr_create(matrix=rho_ao_weighted(i_spin, i_img)%matrix, template=matrix_s(1)%matrix)
            CALL cp_dbcsr_alloc_block_from_nbl(rho_ao_weighted(i_spin, i_img)%matrix, sab_orb)
            CALL dbcsr_set(rho_ao_weighted(i_spin, i_img)%matrix, 0.0_dp)
         END DO
      END DO

      ALLOCATE (fm_work(nimg))
      matrix_struct => kpoints_Sigma%kp_env(1)%mos(1)%cmo_coeff%matrix_struct
      DO i_img = 1, nimg
         CALL cp_fm_create(fm_work(i_img), matrix_struct)
      END DO

      DO i_E = 1, n_E

         ! occupation = weight factor for computing LDOS
         DO ikp = 1, nkp
            CALL get_mo_set(kpoints_Sigma%kp_env(ikp)%mos(1), &
                            occupation_numbers=occupation)

            occupation(:) = 0.0_dp
            DO imo = homo - gw_corr_lev_occ + 1, homo + gw_corr_lev_virt
               E_diff = E_array(i_E) - Eigenval(imo, ikp, 1)
               occupation(imo) = EXP(-(E_diff/d_E)**2)
            END DO

         END DO

         CALL get_mo_set(kpoints_Sigma%kp_env(1)%mos(1), &
                         occupation_numbers=occupation)

         ! density matrices
         CALL kpoint_density_matrices(kpoints_Sigma)

         ! density matrices in real space
         CALL kpoint_density_transform(kpoints_Sigma, rho_ao_weighted, .FALSE., &
                                       matrix_s(1)%matrix, sab_orb, fm_work)

         rho_ao => rho_ao_weighted(1, :)

         CALL calculate_rho_elec(matrix_p_kp=rho_ao, &
                                 rho=LDOS(i_E), &
                                 rho_gspace=rho_g_dummy, &
                                 ks_env=ks_env)

         DO i_spin = 1, 2
            DO i_img = 1, nimg
               CALL dbcsr_set(rho_ao_weighted(i_spin, i_img)%matrix, 0.0_dp)
            END DO
         END DO

      END DO

      n_x_start = LBOUND(LDOS(1)%array, 1)
      n_x_end = UBOUND(LDOS(1)%array, 1)
      n_y_start = LBOUND(LDOS(1)%array, 2)
      n_y_end = UBOUND(LDOS(1)%array, 2)
      n_z_start = LBOUND(LDOS(1)%array, 3)
      n_z_end = UBOUND(LDOS(1)%array, 3)

      CALL pw_zero(E_VBM_rspace)
      CALL pw_zero(E_CBM_rspace)

      DO i_x = n_x_start, n_x_end
         DO i_y = n_y_start, n_y_end
            DO i_z = n_z_start, n_z_end
               ! compute average occ and virt LDOS
               avg_LDOS_occ = 0.0_dp
               DO i_E = 1, n_E_occ
                  avg_LDOS_occ = avg_LDOS_occ + LDOS(i_E)%array(i_x, i_y, i_z)
               END DO
               avg_LDOS_occ = avg_LDOS_occ/REAL(n_E_occ, KIND=dp)

               avg_LDOS_virt = 0.0_dp
               DO i_E = n_E_occ + 1, n_E
                  avg_LDOS_virt = avg_LDOS_virt + LDOS(i_E)%array(i_x, i_y, i_z)
               END DO
               avg_LDOS_virt = avg_LDOS_virt/REAL(n_E - n_E_occ, KIND=dp)

               ! compute local valence band maximum (VBM)
               DO i_E = n_E_occ, 1, -1
                  IF (LDOS(i_E)%array(i_x, i_y, i_z) > mp2_env%ri_g0w0%ldos_thresh_print_loc_bandgap*avg_LDOS_occ) THEN
                     E_VBM_rspace%array(i_x, i_y, i_z) = E_array(i_E)
                     EXIT
                  END IF
               END DO

               ! compute local valence band maximum (VBM)
               DO i_E = n_E_occ + 1, n_E
                  IF (LDOS(i_E)%array(i_x, i_y, i_z) > mp2_env%ri_g0w0%ldos_thresh_print_loc_bandgap*avg_LDOS_virt) THEN
                     E_CBM_rspace%array(i_x, i_y, i_z) = E_array(i_E)
                     EXIT
                  END IF
               END DO

            END DO
         END DO
      END DO

      CALL pw_scale(E_VBM_rspace, evolt)
      CALL pw_scale(E_CBM_rspace, evolt)

      CALL pw_axpy(E_gap_rspace, E_CBM_rspace, E_VBM_rspace, -1.0_dp)

      gw_section => section_vals_get_subs_vals(qs_env%input, "DFT%XC%WF_CORRELATION%RI_RPA%GW")
      CALL qs_subsys_get(subsys, particles=particles)

      CALL print_file(E_gap_rspace, dft_gw_char//"_Gap_in_eV", gw_section, particles, mp2_env)
      CALL print_file(E_VBM_rspace, dft_gw_char//"_VBM_in_eV", gw_section, particles, mp2_env)
      CALL print_file(E_CBM_rspace, dft_gw_char//"_CBM_in_eV", gw_section, particles, mp2_env)
      CALL print_file(LDOS(n_E_occ), dft_gw_char//"_LDOS_VBM_in_eV", gw_section, particles, mp2_env)
      CALL print_file(LDOS(n_E_occ + 1), dft_gw_char//"_LDOS_CBM_in_eV", gw_section, particles, mp2_env)

      CALL dbcsr_deallocate_matrix_set(rho_ao_weighted)

      CALL cp_fm_release(fm_work)

      DEALLOCATE (E_array)

      NULLIFY (kpoints_Sigma%sab_nl)

      CALL timestop(handle)

   END SUBROUTINE calculate_E_gap_rspace

! **************************************************************************************************
!> \brief ...
!> \param pw_print ...
!> \param middle_name ...
!> \param gw_section ...
!> \param particles ...
!> \param mp2_env ...
! **************************************************************************************************
   SUBROUTINE print_file(pw_print, middle_name, gw_section, particles, mp2_env)
      TYPE(pw_r3d_rs_type)                               :: pw_print
      CHARACTER(LEN=*)                                   :: middle_name
      TYPE(section_vals_type), POINTER                   :: gw_section
      TYPE(particle_list_type), POINTER                  :: particles
      TYPE(mp2_type), POINTER                            :: mp2_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'print_file'

      INTEGER                                            :: handle, unit_nr_cube
      LOGICAL                                            :: mpi_io
      TYPE(cp_logger_type), POINTER                      :: logger

      CALL timeset(routineN, handle)

      NULLIFY (logger)
      logger => cp_get_default_logger()
      mpi_io = .TRUE.
      unit_nr_cube = cp_print_key_unit_nr(logger, gw_section, "PRINT%LOCAL_BANDGAP", extension=".cube", &
                                          middle_name=middle_name, file_form="FORMATTED", mpi_io=mpi_io)
      CALL cp_pw_to_cube(pw_print, unit_nr_cube, middle_name, particles=particles, &
                         stride=mp2_env%ri_g0w0%stride_loc_bandgap, mpi_io=mpi_io)
      CALL cp_print_key_finished_output(unit_nr_cube, logger, gw_section, &
                                        "PRINT%LOCAL_BANDGAP", mpi_io=mpi_io)

      CALL timestop(handle)

   END SUBROUTINE print_file

! **************************************************************************************************
!> \brief ...
!> \param E_gap_rspace ...
!> \param E_VBM_rspace ...
!> \param E_CBM_rspace ...
!> \param rho_g_dummy ...
!> \param LDOS ...
!> \param auxbas_pw_pool ...
!> \param qs_env ...
! **************************************************************************************************
   SUBROUTINE create_real_space_grids(E_gap_rspace, E_VBM_rspace, E_CBM_rspace, rho_g_dummy, LDOS, auxbas_pw_pool, qs_env)
      TYPE(pw_r3d_rs_type)                               :: E_gap_rspace, E_VBM_rspace, E_CBM_rspace
      TYPE(pw_c1d_gs_type)                               :: rho_g_dummy
      TYPE(pw_r3d_rs_type), ALLOCATABLE, DIMENSION(:)    :: LDOS
      TYPE(pw_pool_type), POINTER                        :: auxbas_pw_pool
      TYPE(qs_environment_type), POINTER                 :: qs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'create_real_space_grids'

      INTEGER                                            :: handle, i_E, n_E
      TYPE(mp2_type), POINTER                            :: mp2_env
      TYPE(pw_env_type), POINTER                         :: pw_env

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env=qs_env, mp2_env=mp2_env, pw_env=pw_env)

      CALL pw_env_get(pw_env, auxbas_pw_pool=auxbas_pw_pool)

      CALL auxbas_pw_pool%create_pw(E_gap_rspace)
      CALL auxbas_pw_pool%create_pw(E_VBM_rspace)
      CALL auxbas_pw_pool%create_pw(E_CBM_rspace)
      CALL auxbas_pw_pool%create_pw(rho_g_dummy)

      n_E = INT(mp2_env%ri_g0w0%energy_window_print_loc_bandgap/ &
                mp2_env%ri_g0w0%energy_spacing_print_loc_bandgap)

      ALLOCATE (LDOS(n_E))

      DO i_E = 1, n_E
         CALL auxbas_pw_pool%create_pw(LDOS(i_E))
      END DO

      CALL timestop(handle)

   END SUBROUTINE create_real_space_grids

! **************************************************************************************************
!> \brief ...
!> \param delta_corr ...
!> \param qs_env ...
!> \param para_env ...
!> \param para_env_RPA ...
!> \param kp_grid ...
!> \param homo ...
!> \param nmo ...
!> \param gw_corr_lev_occ ...
!> \param gw_corr_lev_virt ...
!> \param omega ...
!> \param fm_mo_coeff ...
!> \param Eigenval ...
!> \param matrix_berry_re_mo_mo ...
!> \param matrix_berry_im_mo_mo ...
!> \param first_cycle_periodic_correction ...
!> \param kpoints ...
!> \param do_mo_coeff_Gamma_only ...
!> \param num_kp_grids ...
!> \param eps_kpoint ...
!> \param do_extra_kpoints ...
!> \param do_aux_bas ...
!> \param frac_aux_mos ...
! **************************************************************************************************
   SUBROUTINE calc_periodic_correction(delta_corr, qs_env, para_env, para_env_RPA, kp_grid, homo, nmo, &
                                       gw_corr_lev_occ, gw_corr_lev_virt, omega, fm_mo_coeff, Eigenval, &
                                       matrix_berry_re_mo_mo, matrix_berry_im_mo_mo, &
                                       first_cycle_periodic_correction, kpoints, do_mo_coeff_Gamma_only, &
                                       num_kp_grids, eps_kpoint, do_extra_kpoints, do_aux_bas, frac_aux_mos)

      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(INOUT)                                   :: delta_corr
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(mp_para_env_type), POINTER                    :: para_env, para_env_RPA
      INTEGER, DIMENSION(:), POINTER                     :: kp_grid
      INTEGER, INTENT(IN)                                :: homo, nmo, gw_corr_lev_occ, &
                                                            gw_corr_lev_virt
      REAL(KIND=dp), INTENT(IN)                          :: omega
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_mo_coeff
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: Eigenval
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_berry_re_mo_mo, &
                                                            matrix_berry_im_mo_mo
      LOGICAL, INTENT(INOUT) :: first_cycle_periodic_correction
      TYPE(kpoint_type), POINTER                         :: kpoints
      LOGICAL, INTENT(IN)                                :: do_mo_coeff_Gamma_only
      INTEGER, INTENT(IN)                                :: num_kp_grids
      REAL(KIND=dp), INTENT(IN)                          :: eps_kpoint
      LOGICAL, INTENT(IN)                                :: do_extra_kpoints, do_aux_bas
      REAL(KIND=dp), INTENT(IN)                          :: frac_aux_mos

      CHARACTER(LEN=*), PARAMETER :: routineN = 'calc_periodic_correction'

      INTEGER                                            :: handle
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eps_head, eps_inv_head
      REAL(KIND=dp), DIMENSION(3, 3)                     :: h_inv

      CALL timeset(routineN, handle)

      IF (first_cycle_periodic_correction) THEN

         CALL get_kpoints(qs_env, kpoints, kp_grid, num_kp_grids, para_env, h_inv, nmo, do_mo_coeff_Gamma_only, &
                          do_extra_kpoints)

         CALL get_berry_phase(qs_env, kpoints, matrix_berry_re_mo_mo, matrix_berry_im_mo_mo, fm_mo_coeff, &
                              para_env, do_mo_coeff_Gamma_only, homo, nmo, gw_corr_lev_virt, eps_kpoint, do_aux_bas, &
                              frac_aux_mos)

      END IF

      CALL compute_eps_head_Berry(eps_head, kpoints, matrix_berry_re_mo_mo, matrix_berry_im_mo_mo, para_env_RPA, &
                                  qs_env, homo, Eigenval, omega)

      CALL compute_eps_inv_head(eps_inv_head, eps_head, kpoints)

      CALL kpoint_sum_for_eps_inv_head_Berry(delta_corr, eps_inv_head, kpoints, qs_env, &
                                             matrix_berry_re_mo_mo, matrix_berry_im_mo_mo, &
                                             homo, gw_corr_lev_occ, gw_corr_lev_virt, para_env_RPA, &
                                             do_extra_kpoints)

      DEALLOCATE (eps_head, eps_inv_head)

      first_cycle_periodic_correction = .FALSE.

      CALL timestop(handle)

   END SUBROUTINE calc_periodic_correction

! **************************************************************************************************
!> \brief ...
!> \param eps_head ...
!> \param kpoints ...
!> \param matrix_berry_re_mo_mo ...
!> \param matrix_berry_im_mo_mo ...
!> \param para_env_RPA ...
!> \param qs_env ...
!> \param homo ...
!> \param Eigenval ...
!> \param omega ...
! **************************************************************************************************
   SUBROUTINE compute_eps_head_Berry(eps_head, kpoints, matrix_berry_re_mo_mo, matrix_berry_im_mo_mo, para_env_RPA, &
                                     qs_env, homo, Eigenval, omega)

      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: eps_head
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(dbcsr_p_type), DIMENSION(:), INTENT(IN)       :: matrix_berry_re_mo_mo, &
                                                            matrix_berry_im_mo_mo
      TYPE(mp_para_env_type), INTENT(IN)                 :: para_env_RPA
      TYPE(qs_environment_type), POINTER                 :: qs_env
      INTEGER, INTENT(IN)                                :: homo
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: Eigenval
      REAL(KIND=dp), INTENT(IN)                          :: omega

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_eps_head_Berry'

      INTEGER :: col, col_end_in_block, col_offset, col_size, handle, i_col, i_row, ikp, nkp, nmo, &
         row, row_offset, row_size, row_start_in_block
      REAL(KIND=dp)                                      :: abs_k_square, cell_volume, &
                                                            correct_kpoint(3), cos_square, &
                                                            eigen_diff, relative_kpoint(3), &
                                                            sin_square
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: P_head
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: data_block
      TYPE(cell_type), POINTER                           :: cell
      TYPE(dbcsr_iterator_type)                          :: iter

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env=qs_env, cell=cell)
      CALL get_cell(cell=cell, deth=cell_volume)

      NULLIFY (data_block)

      nkp = kpoints%nkp

      nmo = SIZE(Eigenval)

      ALLOCATE (P_head(nkp))
      P_head(:) = 0.0_dp

      ALLOCATE (eps_head(nkp))
      eps_head(:) = 0.0_dp

      DO ikp = 1, nkp

         relative_kpoint(1:3) = MATMUL(cell%hmat, kpoints%xkp(1:3, ikp))

         correct_kpoint(1:3) = twopi*kpoints%xkp(1:3, ikp)

         abs_k_square = (correct_kpoint(1))**2 + (correct_kpoint(2))**2 + (correct_kpoint(3))**2

         ! real part of the Berry phase
         CALL dbcsr_iterator_start(iter, matrix_berry_re_mo_mo(ikp)%matrix)
         DO WHILE (dbcsr_iterator_blocks_left(iter))

            CALL dbcsr_iterator_next_block(iter, row, col, data_block, &
                                           row_size=row_size, col_size=col_size, &
                                           row_offset=row_offset, col_offset=col_offset)

            IF (row_offset + row_size <= homo .OR. col_offset > homo) CYCLE

            IF (row_offset <= homo) THEN
               row_start_in_block = homo - row_offset + 2
            ELSE
               row_start_in_block = 1
            END IF

            IF (col_offset + col_size - 1 > homo) THEN
               col_end_in_block = homo - col_offset + 1
            ELSE
               col_end_in_block = col_size
            END IF

            DO i_row = row_start_in_block, MIN(row_size, nmo - row_offset + 1)

               DO i_col = 1, MIN(col_end_in_block, nmo - col_offset + 1)

                  eigen_diff = Eigenval(i_col + col_offset - 1) - Eigenval(i_row + row_offset - 1)

                  cos_square = (data_block(i_row, i_col))**2

                  P_head(ikp) = P_head(ikp) + 2.0_dp*eigen_diff/(omega**2 + eigen_diff**2)*cos_square/abs_k_square

               END DO

            END DO

         END DO

         CALL dbcsr_iterator_stop(iter)

         ! imaginary part of the Berry phase
         CALL dbcsr_iterator_start(iter, matrix_berry_im_mo_mo(ikp)%matrix)
         DO WHILE (dbcsr_iterator_blocks_left(iter))

            CALL dbcsr_iterator_next_block(iter, row, col, data_block, &
                                           row_size=row_size, col_size=col_size, &
                                           row_offset=row_offset, col_offset=col_offset)

            IF (row_offset + row_size <= homo .OR. col_offset > homo) CYCLE

            IF (row_offset <= homo) THEN
               row_start_in_block = homo - row_offset + 2
            ELSE
               row_start_in_block = 1
            END IF

            IF (col_offset + col_size - 1 > homo) THEN
               col_end_in_block = homo - col_offset + 1
            ELSE
               col_end_in_block = col_size
            END IF

            DO i_row = row_start_in_block, MIN(row_size, nmo - row_offset + 1)

               DO i_col = 1, MIN(col_end_in_block, nmo - col_offset + 1)

                  eigen_diff = Eigenval(i_col + col_offset - 1) - Eigenval(i_row + row_offset - 1)

                  sin_square = (data_block(i_row, i_col))**2

                  P_head(ikp) = P_head(ikp) + 2.0_dp*eigen_diff/(omega**2 + eigen_diff**2)*sin_square/abs_k_square

               END DO

            END DO

         END DO

         CALL dbcsr_iterator_stop(iter)

      END DO

      CALL para_env_RPA%sum(P_head)

      ! normalize eps_head
      ! 2.0_dp due to closed shell
      eps_head(:) = 1.0_dp - 2.0_dp*P_head(:)/cell_volume*fourpi

      DEALLOCATE (P_head)

      CALL timestop(handle)

   END SUBROUTINE compute_eps_head_Berry

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param kpoints ...
!> \param matrix_berry_re_mo_mo ...
!> \param matrix_berry_im_mo_mo ...
!> \param fm_mo_coeff ...
!> \param para_env ...
!> \param do_mo_coeff_Gamma_only ...
!> \param homo ...
!> \param nmo ...
!> \param gw_corr_lev_virt ...
!> \param eps_kpoint ...
!> \param do_aux_bas ...
!> \param frac_aux_mos ...
! **************************************************************************************************
   SUBROUTINE get_berry_phase(qs_env, kpoints, matrix_berry_re_mo_mo, matrix_berry_im_mo_mo, fm_mo_coeff, para_env, &
                              do_mo_coeff_Gamma_only, homo, nmo, gw_corr_lev_virt, eps_kpoint, do_aux_bas, &
                              frac_aux_mos)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_berry_re_mo_mo, &
                                                            matrix_berry_im_mo_mo
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_mo_coeff
      TYPE(mp_para_env_type), POINTER                    :: para_env
      LOGICAL, INTENT(IN)                                :: do_mo_coeff_Gamma_only
      INTEGER, INTENT(IN)                                :: homo, nmo, gw_corr_lev_virt
      REAL(KIND=dp), INTENT(IN)                          :: eps_kpoint
      LOGICAL, INTENT(IN)                                :: do_aux_bas
      REAL(KIND=dp), INTENT(IN)                          :: frac_aux_mos

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'get_berry_phase'

      INTEGER                                            :: col_index, handle, i_col_local, ikind, &
                                                            ikp, nao_aux, ncol_local, ncol_total, &
                                                            nkind, nkp, nmo_for_aux_bas
      INTEGER, DIMENSION(:), POINTER                     :: col_indices
      REAL(dp)                                           :: abs_kpoint, correct_kpoint(3), &
                                                            scale_kpoint
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: col_mask
      REAL(KIND=dp), DIMENSION(:), POINTER               :: evals_P, evals_P_sqrt_inv
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct_aux_aux
      TYPE(cp_fm_type) :: fm_mat_eigv_P, fm_mat_P, fm_mat_P_sqrt_inv, fm_mat_s_aux_aux_inv, &
         fm_mat_scaled_eigv_P, fm_mat_work_aux_aux, fm_mo_coeff_im, fm_mo_coeff_re
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s, matrix_s_aux_aux, &
                                                            matrix_s_aux_orb
      TYPE(dbcsr_type), POINTER :: cosmat, cosmat_desymm, mat_mo_coeff_aux, mat_mo_coeff_aux_2, &
         mat_mo_coeff_Gamma_all, mat_mo_coeff_Gamma_occ_and_GW, mat_mo_coeff_im, mat_mo_coeff_re, &
         mat_work_aux_orb, mat_work_aux_orb_2, matrix_P, matrix_P_sqrt, matrix_P_sqrt_inv, &
         matrix_s_inv_aux_aux, sinmat, sinmat_desymm, tmp
      TYPE(gto_basis_set_p_type), DIMENSION(:), POINTER  :: gw_aux_basis_set_list, orb_basis_set_list
      TYPE(gto_basis_set_type), POINTER                  :: basis_set_gw_aux
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_orb, sab_orb_mic, sgwgw_list, &
                                                            sgworb_list
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(qs_kind_type), POINTER                        :: qs_kind
      TYPE(qs_ks_env_type), POINTER                      :: ks_env

      CALL timeset(routineN, handle)

      nkp = kpoints%nkp

      NULLIFY (matrix_berry_re_mo_mo, matrix_s, cell, matrix_berry_im_mo_mo, sinmat, cosmat, tmp, &
               cosmat_desymm, sinmat_desymm, qs_kind_set, orb_basis_set_list, sab_orb_mic)

      CALL get_qs_env(qs_env=qs_env, &
                      cell=cell, &
                      matrix_s=matrix_s, &
                      qs_kind_set=qs_kind_set, &
                      nkind=nkind, &
                      ks_env=ks_env, &
                      sab_orb=sab_orb)

      ALLOCATE (orb_basis_set_list(nkind))
      CALL basis_set_list_setup(orb_basis_set_list, "ORB", qs_kind_set)

      CALL setup_neighbor_list(sab_orb_mic, orb_basis_set_list, qs_env=qs_env, mic=.FALSE.)

      ! create dbcsr matrix of mo_coeff for multiplcation
      NULLIFY (mat_mo_coeff_re)
      CALL dbcsr_init_p(mat_mo_coeff_re)
      CALL dbcsr_create(matrix=mat_mo_coeff_re, &
                        template=matrix_s(1)%matrix, &
                        matrix_type=dbcsr_type_no_symmetry)

      NULLIFY (mat_mo_coeff_im)
      CALL dbcsr_init_p(mat_mo_coeff_im)
      CALL dbcsr_create(matrix=mat_mo_coeff_im, &
                        template=matrix_s(1)%matrix, &
                        matrix_type=dbcsr_type_no_symmetry)

      NULLIFY (mat_mo_coeff_Gamma_all)
      CALL dbcsr_init_p(mat_mo_coeff_Gamma_all)
      CALL dbcsr_create(matrix=mat_mo_coeff_Gamma_all, &
                        template=matrix_s(1)%matrix, &
                        matrix_type=dbcsr_type_no_symmetry)

      CALL copy_fm_to_dbcsr(fm_mo_coeff, mat_mo_coeff_Gamma_all, keep_sparsity=.FALSE.)

      NULLIFY (mat_mo_coeff_Gamma_occ_and_GW)
      CALL dbcsr_init_p(mat_mo_coeff_Gamma_occ_and_GW)
      CALL dbcsr_create(matrix=mat_mo_coeff_Gamma_occ_and_GW, &
                        template=matrix_s(1)%matrix, &
                        matrix_type=dbcsr_type_no_symmetry)

      CALL copy_fm_to_dbcsr(fm_mo_coeff, mat_mo_coeff_Gamma_occ_and_GW, keep_sparsity=.FALSE.)

      IF (.NOT. do_aux_bas) THEN

         ! allocate intermediate matrices
         CALL dbcsr_init_p(cosmat)
         CALL dbcsr_init_p(sinmat)
         CALL dbcsr_init_p(tmp)
         CALL dbcsr_init_p(cosmat_desymm)
         CALL dbcsr_init_p(sinmat_desymm)
         CALL dbcsr_create(matrix=cosmat, template=matrix_s(1)%matrix)
         CALL dbcsr_create(matrix=sinmat, template=matrix_s(1)%matrix)
         CALL dbcsr_create(matrix=tmp, &
                           template=matrix_s(1)%matrix, &
                           matrix_type=dbcsr_type_no_symmetry)
         CALL dbcsr_create(matrix=cosmat_desymm, &
                           template=matrix_s(1)%matrix, &
                           matrix_type=dbcsr_type_no_symmetry)
         CALL dbcsr_create(matrix=sinmat_desymm, &
                           template=matrix_s(1)%matrix, &
                           matrix_type=dbcsr_type_no_symmetry)
         CALL dbcsr_copy(cosmat, matrix_s(1)%matrix)
         CALL dbcsr_copy(sinmat, matrix_s(1)%matrix)

         CALL dbcsr_allocate_matrix_set(matrix_berry_re_mo_mo, nkp)
         CALL dbcsr_allocate_matrix_set(matrix_berry_im_mo_mo, nkp)

      ELSE

         NULLIFY (gw_aux_basis_set_list)
         ALLOCATE (gw_aux_basis_set_list(nkind))

         DO ikind = 1, nkind

            NULLIFY (gw_aux_basis_set_list(ikind)%gto_basis_set)

            NULLIFY (basis_set_gw_aux)

            qs_kind => qs_kind_set(ikind)
            CALL get_qs_kind(qs_kind=qs_kind, basis_set=basis_set_gw_aux, basis_type="AUX_GW")
            CPASSERT(ASSOCIATED(basis_set_gw_aux))

            basis_set_gw_aux%kind_radius = orb_basis_set_list(ikind)%gto_basis_set%kind_radius

            gw_aux_basis_set_list(ikind)%gto_basis_set => basis_set_gw_aux

         END DO

         ! neighbor lists
         NULLIFY (sgwgw_list, sgworb_list)
         CALL setup_neighbor_list(sgwgw_list, gw_aux_basis_set_list, qs_env=qs_env)
         CALL setup_neighbor_list(sgworb_list, gw_aux_basis_set_list, orb_basis_set_list, qs_env=qs_env)

         NULLIFY (matrix_s_aux_aux, matrix_s_aux_orb)

         ! build overlap matrix in gw aux basis and the mixed gw aux basis-orb basis
         CALL build_overlap_matrix_simple(ks_env, matrix_s_aux_aux, &
                                          gw_aux_basis_set_list, gw_aux_basis_set_list, sgwgw_list)

         CALL build_overlap_matrix_simple(ks_env, matrix_s_aux_orb, &
                                          gw_aux_basis_set_list, orb_basis_set_list, sgworb_list)

         CALL dbcsr_get_info(matrix_s_aux_aux(1)%matrix, nfullrows_total=nao_aux)

         nmo_for_aux_bas = FLOOR(frac_aux_mos*REAL(nao_aux, KIND=dp))

         CALL cp_fm_struct_create(fm_struct_aux_aux, &
                                  context=fm_mo_coeff%matrix_struct%context, &
                                  nrow_global=nao_aux, &
                                  ncol_global=nao_aux, &
                                  para_env=para_env)

         NULLIFY (mat_work_aux_orb)
         CALL dbcsr_init_p(mat_work_aux_orb)
         CALL dbcsr_create(matrix=mat_work_aux_orb, &
                           template=matrix_s_aux_orb(1)%matrix, &
                           matrix_type=dbcsr_type_no_symmetry)

         NULLIFY (mat_work_aux_orb_2)
         CALL dbcsr_init_p(mat_work_aux_orb_2)
         CALL dbcsr_create(matrix=mat_work_aux_orb_2, &
                           template=matrix_s_aux_orb(1)%matrix, &
                           matrix_type=dbcsr_type_no_symmetry)

         NULLIFY (mat_mo_coeff_aux)
         CALL dbcsr_init_p(mat_mo_coeff_aux)
         CALL dbcsr_create(matrix=mat_mo_coeff_aux, &
                           template=matrix_s_aux_orb(1)%matrix, &
                           matrix_type=dbcsr_type_no_symmetry)

         NULLIFY (mat_mo_coeff_aux_2)
         CALL dbcsr_init_p(mat_mo_coeff_aux_2)
         CALL dbcsr_create(matrix=mat_mo_coeff_aux_2, &
                           template=matrix_s_aux_orb(1)%matrix, &
                           matrix_type=dbcsr_type_no_symmetry)

         NULLIFY (matrix_s_inv_aux_aux)
         CALL dbcsr_init_p(matrix_s_inv_aux_aux)
         CALL dbcsr_create(matrix=matrix_s_inv_aux_aux, &
                           template=matrix_s_aux_aux(1)%matrix, &
                           matrix_type=dbcsr_type_no_symmetry)

         NULLIFY (matrix_P)
         CALL dbcsr_init_p(matrix_P)
         CALL dbcsr_create(matrix=matrix_P, &
                           template=matrix_s(1)%matrix, &
                           matrix_type=dbcsr_type_no_symmetry)

         NULLIFY (matrix_P_sqrt)
         CALL dbcsr_init_p(matrix_P_sqrt)
         CALL dbcsr_create(matrix=matrix_P_sqrt, &
                           template=matrix_s(1)%matrix, &
                           matrix_type=dbcsr_type_no_symmetry)

         NULLIFY (matrix_P_sqrt_inv)
         CALL dbcsr_init_p(matrix_P_sqrt_inv)
         CALL dbcsr_create(matrix=matrix_P_sqrt_inv, &
                           template=matrix_s(1)%matrix, &
                           matrix_type=dbcsr_type_no_symmetry)

         CALL cp_fm_create(fm_mat_s_aux_aux_inv, fm_struct_aux_aux, name="inverse overlap mat")
         CALL cp_fm_create(fm_mat_work_aux_aux, fm_struct_aux_aux, name="work mat")
         CALL cp_fm_create(fm_mat_P, fm_mo_coeff%matrix_struct)
         CALL cp_fm_create(fm_mat_eigv_P, fm_mo_coeff%matrix_struct)
         CALL cp_fm_create(fm_mat_scaled_eigv_P, fm_mo_coeff%matrix_struct)
         CALL cp_fm_create(fm_mat_P_sqrt_inv, fm_mo_coeff%matrix_struct)

         NULLIFY (evals_P)
         ALLOCATE (evals_P(nmo))

         NULLIFY (evals_P_sqrt_inv)
         ALLOCATE (evals_P_sqrt_inv(nmo))

         CALL copy_dbcsr_to_fm(matrix_s_aux_aux(1)%matrix, fm_mat_s_aux_aux_inv)
         ! Calculate S_inverse
         CALL cp_fm_cholesky_decompose(fm_mat_s_aux_aux_inv)
         CALL cp_fm_cholesky_invert(fm_mat_s_aux_aux_inv)
         ! Symmetrize the guy
         CALL cp_fm_uplo_to_full(fm_mat_s_aux_aux_inv, fm_mat_work_aux_aux)

         CALL copy_fm_to_dbcsr(fm_mat_s_aux_aux_inv, matrix_s_inv_aux_aux, keep_sparsity=.FALSE.)

         CALL dbcsr_multiply('N', 'N', 1.0_dp, matrix_s_inv_aux_aux, matrix_s_aux_orb(1)%matrix, 0.0_dp, mat_work_aux_orb, &
                             filter_eps=1.0E-15_dp)

         CALL dbcsr_multiply('N', 'N', 1.0_dp, mat_work_aux_orb, mat_mo_coeff_Gamma_all, 0.0_dp, mat_mo_coeff_aux_2, &
                             filter_eps=1.0E-15_dp)
         CALL dbcsr_get_info(mat_mo_coeff_aux_2, nfullcols_total=ncol_total)
         IF (nmo_for_aux_bas < ncol_total) THEN
            ALLOCATE (col_mask(ncol_total))
            col_mask(:) = 0.0_dp
            col_mask(1:MAX(0, nmo_for_aux_bas)) = 1.0_dp
            CALL dbcsr_scale_by_vector(mat_mo_coeff_aux_2, col_mask, side='right')
            CALL dbcsr_filter(mat_mo_coeff_aux_2, 1.0E-15_dp)
            DEALLOCATE (col_mask)
         END IF

         CALL dbcsr_multiply('N', 'N', 1.0_dp, matrix_s_aux_aux(1)%matrix, mat_mo_coeff_aux_2, 0.0_dp, mat_work_aux_orb, &
                             filter_eps=1.0E-15_dp)

         CALL dbcsr_multiply('T', 'N', 1.0_dp, mat_mo_coeff_aux_2, mat_work_aux_orb, 0.0_dp, matrix_P, &
                             filter_eps=1.0E-15_dp)

         CALL copy_dbcsr_to_fm(matrix_P, fm_mat_P)

         CALL cp_fm_syevd(fm_mat_P, fm_mat_eigv_P, evals_P)

         ! only invert the eigenvalues which correspond to the MOs used in the aux. basis
         evals_P_sqrt_inv(1:nmo - nmo_for_aux_bas) = 0.0_dp
         evals_P_sqrt_inv(nmo - nmo_for_aux_bas + 1:nmo) = 1.0_dp/SQRT(evals_P(nmo - nmo_for_aux_bas + 1:nmo))

         CALL cp_fm_to_fm(fm_mat_eigv_P, fm_mat_scaled_eigv_P)

         CALL cp_fm_get_info(matrix=fm_mat_scaled_eigv_P, &
                             ncol_local=ncol_local, &
                             col_indices=col_indices)

         CALL para_env%sync()

         ! multiply eigenvectors with inverse sqrt of eigenvalues
         DO i_col_local = 1, ncol_local

            col_index = col_indices(i_col_local)

            fm_mat_scaled_eigv_P%local_data(:, i_col_local) = &
               fm_mat_scaled_eigv_P%local_data(:, i_col_local)*evals_P_sqrt_inv(col_index)

         END DO

         CALL para_env%sync()

         CALL parallel_gemm(transa="N", transb="T", m=nmo, n=nmo, k=nmo, alpha=1.0_dp, &
                            matrix_a=fm_mat_eigv_P, matrix_b=fm_mat_scaled_eigv_P, beta=0.0_dp, &
                            matrix_c=fm_mat_P_sqrt_inv)

         CALL copy_fm_to_dbcsr(fm_mat_P_sqrt_inv, matrix_P_sqrt_inv, keep_sparsity=.FALSE.)

         CALL dbcsr_multiply('N', 'N', 1.0_dp, mat_mo_coeff_aux_2, matrix_P_sqrt_inv, 0.0_dp, mat_mo_coeff_aux, &
                             filter_eps=1.0E-15_dp)

         ! allocate intermediate matrices
         CALL dbcsr_init_p(cosmat)
         CALL dbcsr_init_p(sinmat)
         CALL dbcsr_init_p(tmp)
         CALL dbcsr_init_p(cosmat_desymm)
         CALL dbcsr_init_p(sinmat_desymm)
         CALL dbcsr_create(matrix=cosmat, template=matrix_s_aux_aux(1)%matrix)
         CALL dbcsr_create(matrix=sinmat, template=matrix_s_aux_aux(1)%matrix)
         CALL dbcsr_create(matrix=tmp, &
                           template=matrix_s_aux_orb(1)%matrix, &
                           matrix_type=dbcsr_type_no_symmetry)
         CALL dbcsr_create(matrix=cosmat_desymm, &
                           template=matrix_s_aux_aux(1)%matrix, &
                           matrix_type=dbcsr_type_no_symmetry)
         CALL dbcsr_create(matrix=sinmat_desymm, &
                           template=matrix_s_aux_aux(1)%matrix, &
                           matrix_type=dbcsr_type_no_symmetry)
         CALL dbcsr_copy(cosmat, matrix_s_aux_aux(1)%matrix)
         CALL dbcsr_copy(sinmat, matrix_s_aux_aux(1)%matrix)

         CALL dbcsr_allocate_matrix_set(matrix_berry_re_mo_mo, nkp)
         CALL dbcsr_allocate_matrix_set(matrix_berry_im_mo_mo, nkp)

         ! allocate the new MO coefficients in the aux basis
         CALL dbcsr_release_p(mat_mo_coeff_Gamma_all)
         CALL dbcsr_release_p(mat_mo_coeff_Gamma_occ_and_GW)

         NULLIFY (mat_mo_coeff_Gamma_all)
         CALL dbcsr_init_p(mat_mo_coeff_Gamma_all)
         CALL dbcsr_create(matrix=mat_mo_coeff_Gamma_all, &
                           template=matrix_s_aux_orb(1)%matrix, &
                           matrix_type=dbcsr_type_no_symmetry)

         CALL dbcsr_copy(mat_mo_coeff_Gamma_all, mat_mo_coeff_aux)

         NULLIFY (mat_mo_coeff_Gamma_occ_and_GW)
         CALL dbcsr_init_p(mat_mo_coeff_Gamma_occ_and_GW)
         CALL dbcsr_create(matrix=mat_mo_coeff_Gamma_occ_and_GW, &
                           template=matrix_s_aux_orb(1)%matrix, &
                           matrix_type=dbcsr_type_no_symmetry)

         CALL dbcsr_copy(mat_mo_coeff_Gamma_occ_and_GW, mat_mo_coeff_aux)

         DEALLOCATE (evals_P, evals_P_sqrt_inv)

      END IF

      CALL remove_unnecessary_blocks(mat_mo_coeff_Gamma_occ_and_GW, homo, gw_corr_lev_virt)

      DO ikp = 1, nkp

         ALLOCATE (matrix_berry_re_mo_mo(ikp)%matrix)
         CALL dbcsr_init_p(matrix_berry_re_mo_mo(ikp)%matrix)
         CALL dbcsr_create(matrix_berry_re_mo_mo(ikp)%matrix, &
                           template=matrix_s(1)%matrix, &
                           matrix_type=dbcsr_type_no_symmetry)
         CALL dbcsr_desymmetrize(matrix_s(1)%matrix, matrix_berry_re_mo_mo(ikp)%matrix)
         CALL dbcsr_set(matrix_berry_re_mo_mo(ikp)%matrix, 0.0_dp)

         ALLOCATE (matrix_berry_im_mo_mo(ikp)%matrix)
         CALL dbcsr_init_p(matrix_berry_im_mo_mo(ikp)%matrix)
         CALL dbcsr_create(matrix_berry_im_mo_mo(ikp)%matrix, &
                           template=matrix_s(1)%matrix, &
                           matrix_type=dbcsr_type_no_symmetry)
         CALL dbcsr_desymmetrize(matrix_s(1)%matrix, matrix_berry_im_mo_mo(ikp)%matrix)
         CALL dbcsr_set(matrix_berry_im_mo_mo(ikp)%matrix, 0.0_dp)

         correct_kpoint(1:3) = -twopi*kpoints%xkp(1:3, ikp)

         abs_kpoint = SQRT(correct_kpoint(1)**2 + correct_kpoint(2)**2 + correct_kpoint(3)**2)

         IF (abs_kpoint < eps_kpoint) THEN

            scale_kpoint = eps_kpoint/abs_kpoint
            correct_kpoint(:) = correct_kpoint(:)*scale_kpoint

         END IF

         ! get the Berry phase
         IF (do_aux_bas) THEN
            CALL build_berry_moment_matrix(qs_env, cosmat, sinmat, correct_kpoint, sab_orb_external=sab_orb_mic, &
                                           basis_type="AUX_GW")
         ELSE
            CALL build_berry_moment_matrix(qs_env, cosmat, sinmat, correct_kpoint, sab_orb_external=sab_orb_mic, &
                                           basis_type="ORB")
         END IF

         IF (do_mo_coeff_Gamma_only) THEN

            CALL dbcsr_desymmetrize(cosmat, cosmat_desymm)

            CALL dbcsr_multiply('N', 'N', 1.0_dp, cosmat_desymm, mat_mo_coeff_Gamma_occ_and_GW, 0.0_dp, tmp, &
                                filter_eps=1.0E-15_dp)

            CALL dbcsr_multiply('T', 'N', 1.0_dp, mat_mo_coeff_Gamma_all, tmp, 0.0_dp, &
                                matrix_berry_re_mo_mo(ikp)%matrix, filter_eps=1.0E-15_dp)

            CALL dbcsr_desymmetrize(sinmat, sinmat_desymm)

            CALL dbcsr_multiply('N', 'N', 1.0_dp, sinmat_desymm, mat_mo_coeff_Gamma_occ_and_GW, 0.0_dp, tmp, &
                                filter_eps=1.0E-15_dp)

            CALL dbcsr_multiply('T', 'N', 1.0_dp, mat_mo_coeff_Gamma_all, tmp, 0.0_dp, &
                                matrix_berry_im_mo_mo(ikp)%matrix, filter_eps=1.0E-15_dp)

         ELSE

            ! get mo coeff at the ikp
            CALL cp_fm_create(fm_mo_coeff_re, kpoints%kp_env(ikp)%mos(1)%cmo_coeff%matrix_struct)
            CALL cp_fm_create(fm_mo_coeff_im, kpoints%kp_env(ikp)%mos(1)%cmo_coeff%matrix_struct)
            CALL cp_cfm_to_fm(kpoints%kp_env(ikp)%mos(1)%cmo_coeff, &
                              fm_mo_coeff_re, fm_mo_coeff_im)
            CALL copy_fm_to_dbcsr(fm_mo_coeff_re, mat_mo_coeff_re, keep_sparsity=.FALSE.)
            CALL copy_fm_to_dbcsr(fm_mo_coeff_im, mat_mo_coeff_im, keep_sparsity=.FALSE.)
            CALL cp_fm_release(fm_mo_coeff_re)
            CALL cp_fm_release(fm_mo_coeff_im)

            CALL dbcsr_desymmetrize(cosmat, cosmat_desymm)

            CALL dbcsr_desymmetrize(sinmat, sinmat_desymm)

            ! I.
            CALL dbcsr_multiply('N', 'N', 1.0_dp, cosmat_desymm, mat_mo_coeff_re, 0.0_dp, tmp)

            ! I.1
            CALL dbcsr_multiply('T', 'N', 1.0_dp, mat_mo_coeff_Gamma_all, tmp, 0.0_dp, &
                                matrix_berry_re_mo_mo(ikp)%matrix)

            ! II.
            CALL dbcsr_multiply('N', 'N', 1.0_dp, sinmat_desymm, mat_mo_coeff_re, 0.0_dp, tmp)

            ! II.5
            CALL dbcsr_multiply('T', 'N', 1.0_dp, mat_mo_coeff_Gamma_all, tmp, 0.0_dp, &
                                matrix_berry_im_mo_mo(ikp)%matrix)

            ! III.
            CALL dbcsr_multiply('N', 'N', 1.0_dp, cosmat_desymm, mat_mo_coeff_im, 0.0_dp, tmp)

            ! III.7
            CALL dbcsr_multiply('T', 'N', 1.0_dp, mat_mo_coeff_Gamma_all, tmp, 1.0_dp, &
                                matrix_berry_im_mo_mo(ikp)%matrix)

            ! IV.
            CALL dbcsr_multiply('N', 'N', 1.0_dp, sinmat_desymm, mat_mo_coeff_im, 0.0_dp, tmp)

            ! IV.3
            CALL dbcsr_multiply('T', 'N', -1.0_dp, mat_mo_coeff_Gamma_all, tmp, 1.0_dp, &
                                matrix_berry_re_mo_mo(ikp)%matrix)

         END IF

         IF (abs_kpoint < eps_kpoint) THEN

            CALL dbcsr_scale(matrix_berry_im_mo_mo(ikp)%matrix, 1.0_dp/scale_kpoint)
            CALL dbcsr_set(matrix_berry_re_mo_mo(ikp)%matrix, 0.0_dp)
            CALL dbcsr_add_on_diag(matrix_berry_re_mo_mo(ikp)%matrix, 1.0_dp)

         END IF

      END DO

      CALL dbcsr_release_p(cosmat)
      CALL dbcsr_release_p(sinmat)
      CALL dbcsr_release_p(mat_mo_coeff_re)
      CALL dbcsr_release_p(mat_mo_coeff_im)
      CALL dbcsr_release_p(mat_mo_coeff_Gamma_all)
      CALL dbcsr_release_p(mat_mo_coeff_Gamma_occ_and_GW)
      CALL dbcsr_release_p(tmp)
      CALL dbcsr_release_p(cosmat_desymm)
      CALL dbcsr_release_p(sinmat_desymm)
      DEALLOCATE (orb_basis_set_list)

      CALL release_neighbor_list_sets(sab_orb_mic)

      IF (do_aux_bas) THEN

         DEALLOCATE (gw_aux_basis_set_list)
         CALL dbcsr_deallocate_matrix_set(matrix_s_aux_aux)
         CALL dbcsr_deallocate_matrix_set(matrix_s_aux_orb)
         CALL dbcsr_release_p(mat_work_aux_orb)
         CALL dbcsr_release_p(mat_work_aux_orb_2)
         CALL dbcsr_release_p(mat_mo_coeff_aux)
         CALL dbcsr_release_p(mat_mo_coeff_aux_2)
         CALL dbcsr_release_p(matrix_s_inv_aux_aux)
         CALL dbcsr_release_p(matrix_P)
         CALL dbcsr_release_p(matrix_P_sqrt)
         CALL dbcsr_release_p(matrix_P_sqrt_inv)

         CALL cp_fm_struct_release(fm_struct_aux_aux)

         CALL cp_fm_release(fm_mat_s_aux_aux_inv)
         CALL cp_fm_release(fm_mat_work_aux_aux)
         CALL cp_fm_release(fm_mat_P)
         CALL cp_fm_release(fm_mat_eigv_P)
         CALL cp_fm_release(fm_mat_scaled_eigv_P)
         CALL cp_fm_release(fm_mat_P_sqrt_inv)

         ! Deallocate the neighbor list structure
         CALL release_neighbor_list_sets(sgwgw_list)
         CALL release_neighbor_list_sets(sgworb_list)

      END IF

      CALL timestop(handle)

   END SUBROUTINE get_berry_phase

! **************************************************************************************************
!> \brief ...
!> \param mat_mo_coeff_Gamma_occ_and_GW ...
!> \param homo ...
!> \param gw_corr_lev_virt ...
! **************************************************************************************************
   SUBROUTINE remove_unnecessary_blocks(mat_mo_coeff_Gamma_occ_and_GW, homo, gw_corr_lev_virt)

      TYPE(dbcsr_type), POINTER                          :: mat_mo_coeff_Gamma_occ_and_GW
      INTEGER, INTENT(IN)                                :: homo, gw_corr_lev_virt

      INTEGER                                            :: col, col_offset, row
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: data_block
      TYPE(dbcsr_iterator_type)                          :: iter

      CALL dbcsr_iterator_start(iter, mat_mo_coeff_Gamma_occ_and_GW)

      DO WHILE (dbcsr_iterator_blocks_left(iter))

         CALL dbcsr_iterator_next_block(iter, row, col, data_block, &
                                        col_offset=col_offset)

         IF (col_offset > homo + gw_corr_lev_virt) THEN

            data_block = 0.0_dp

         END IF

      END DO

      CALL dbcsr_iterator_stop(iter)

      CALL dbcsr_filter(mat_mo_coeff_Gamma_occ_and_GW, 1.0E-15_dp)

   END SUBROUTINE remove_unnecessary_blocks

! **************************************************************************************************
!> \brief ...
!> \param delta_corr ...
!> \param eps_inv_head ...
!> \param kpoints ...
!> \param qs_env ...
!> \param matrix_berry_re_mo_mo ...
!> \param matrix_berry_im_mo_mo ...
!> \param homo ...
!> \param gw_corr_lev_occ ...
!> \param gw_corr_lev_virt ...
!> \param para_env_RPA ...
!> \param do_extra_kpoints ...
! **************************************************************************************************
   SUBROUTINE kpoint_sum_for_eps_inv_head_Berry(delta_corr, eps_inv_head, kpoints, qs_env, matrix_berry_re_mo_mo, &
                                                matrix_berry_im_mo_mo, homo, gw_corr_lev_occ, gw_corr_lev_virt, &
                                                para_env_RPA, do_extra_kpoints)

      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(INOUT)                                   :: delta_corr
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: eps_inv_head
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:), INTENT(IN)       :: matrix_berry_re_mo_mo, &
                                                            matrix_berry_im_mo_mo
      INTEGER, INTENT(IN)                                :: homo, gw_corr_lev_occ, gw_corr_lev_virt
      TYPE(mp_para_env_type), INTENT(IN), OPTIONAL       :: para_env_RPA
      LOGICAL, INTENT(IN)                                :: do_extra_kpoints

      INTEGER                                            :: col, col_offset, col_size, i_col, i_row, &
                                                            ikp, m_level, n_level_gw, nkp, row, &
                                                            row_offset, row_size
      REAL(KIND=dp)                                      :: abs_k_square, cell_volume, &
                                                            check_int_one_over_ksq, contribution, &
                                                            weight
      REAL(KIND=dp), DIMENSION(3)                        :: correct_kpoint
      REAL(KIND=dp), DIMENSION(:), POINTER               :: delta_corr_extra
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: data_block
      TYPE(cell_type), POINTER                           :: cell
      TYPE(dbcsr_iterator_type)                          :: iter, iter_new

      CALL get_qs_env(qs_env=qs_env, cell=cell)

      CALL get_cell(cell=cell, deth=cell_volume)

      nkp = kpoints%nkp

      delta_corr = 0.0_dp

      IF (do_extra_kpoints) THEN
         NULLIFY (delta_corr_extra)
         ALLOCATE (delta_corr_extra(1 + homo - gw_corr_lev_occ:homo + gw_corr_lev_virt))
         delta_corr_extra = 0.0_dp
      END IF

      check_int_one_over_ksq = 0.0_dp

      DO ikp = 1, nkp

         weight = kpoints%wkp(ikp)

         correct_kpoint(1:3) = twopi*kpoints%xkp(1:3, ikp)

         abs_k_square = (correct_kpoint(1))**2 + (correct_kpoint(2))**2 + (correct_kpoint(3))**2

         ! cos part of the Berry phase
         CALL dbcsr_iterator_start(iter, matrix_berry_re_mo_mo(ikp)%matrix)
         DO WHILE (dbcsr_iterator_blocks_left(iter))

            CALL dbcsr_iterator_next_block(iter, row, col, data_block, &
                                           row_size=row_size, col_size=col_size, &
                                           row_offset=row_offset, col_offset=col_offset)

            DO i_col = 1, col_size

               DO n_level_gw = 1 + homo - gw_corr_lev_occ, homo + gw_corr_lev_virt

                  IF (n_level_gw == i_col + col_offset - 1) THEN

                     DO i_row = 1, row_size

                        contribution = weight*(eps_inv_head(ikp) - 1.0_dp)/abs_k_square*(data_block(i_row, i_col))**2

                        m_level = i_row + row_offset - 1

                        ! we only compute the correction for n=m
                        IF (m_level /= n_level_gw) CYCLE

                        IF (.NOT. do_extra_kpoints) THEN

                           delta_corr(n_level_gw) = delta_corr(n_level_gw) + contribution

                        ELSE

                           IF (ikp <= nkp*8/9) THEN

                              delta_corr(n_level_gw) = delta_corr(n_level_gw) + contribution

                           ELSE

                              delta_corr_extra(n_level_gw) = delta_corr_extra(n_level_gw) + contribution

                           END IF

                        END IF

                     END DO

                  END IF

               END DO

            END DO

         END DO

         CALL dbcsr_iterator_stop(iter)

         ! the same for the im. part of the Berry phase
         CALL dbcsr_iterator_start(iter_new, matrix_berry_im_mo_mo(ikp)%matrix)
         DO WHILE (dbcsr_iterator_blocks_left(iter_new))

            CALL dbcsr_iterator_next_block(iter_new, row, col, data_block, &
                                           row_size=row_size, col_size=col_size, &
                                           row_offset=row_offset, col_offset=col_offset)

            DO i_col = 1, col_size

               DO n_level_gw = 1 + homo - gw_corr_lev_occ, homo + gw_corr_lev_virt

                  IF (n_level_gw == i_col + col_offset - 1) THEN

                     DO i_row = 1, row_size

                        m_level = i_row + row_offset - 1

                        contribution = weight*(eps_inv_head(ikp) - 1.0_dp)/abs_k_square*(data_block(i_row, i_col))**2

                        ! we only compute the correction for n=m
                        IF (m_level /= n_level_gw) CYCLE

                        IF (.NOT. do_extra_kpoints) THEN

                           delta_corr(n_level_gw) = delta_corr(n_level_gw) + contribution

                        ELSE

                           IF (ikp <= nkp*8/9) THEN

                              delta_corr(n_level_gw) = delta_corr(n_level_gw) + contribution

                           ELSE

                              delta_corr_extra(n_level_gw) = delta_corr_extra(n_level_gw) + contribution

                           END IF

                        END IF

                     END DO

                  END IF

               END DO

            END DO

         END DO

         CALL dbcsr_iterator_stop(iter_new)

         check_int_one_over_ksq = check_int_one_over_ksq + weight/abs_k_square

      END DO

      ! normalize by the cell volume
      delta_corr = delta_corr/cell_volume*fourpi

      check_int_one_over_ksq = check_int_one_over_ksq/cell_volume

      CALL para_env_RPA%sum(delta_corr)

      IF (do_extra_kpoints) THEN

         delta_corr_extra = delta_corr_extra/cell_volume*fourpi

         CALL para_env_RPA%sum(delta_corr_extra)

         delta_corr(:) = delta_corr(:) + (delta_corr(:) - delta_corr_extra(:))

         DEALLOCATE (delta_corr_extra)

      END IF

   END SUBROUTINE kpoint_sum_for_eps_inv_head_Berry

! **************************************************************************************************
!> \brief ...
!> \param eps_inv_head ...
!> \param eps_head ...
!> \param kpoints ...
! **************************************************************************************************
   SUBROUTINE compute_eps_inv_head(eps_inv_head, eps_head, kpoints)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: eps_inv_head
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: eps_head
      TYPE(kpoint_type), POINTER                         :: kpoints

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_eps_inv_head'

      INTEGER                                            :: handle, ikp, nkp

      CALL timeset(routineN, handle)

      nkp = kpoints%nkp

      ALLOCATE (eps_inv_head(nkp))

      DO ikp = 1, nkp

         eps_inv_head(ikp) = 1.0_dp/eps_head(ikp)

      END DO

      CALL timestop(handle)

   END SUBROUTINE compute_eps_inv_head

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param kpoints ...
!> \param kp_grid ...
!> \param num_kp_grids ...
!> \param para_env ...
!> \param h_inv ...
!> \param nmo ...
!> \param do_mo_coeff_Gamma_only ...
!> \param do_extra_kpoints ...
! **************************************************************************************************
   SUBROUTINE get_kpoints(qs_env, kpoints, kp_grid, num_kp_grids, para_env, h_inv, nmo, &
                          do_mo_coeff_Gamma_only, do_extra_kpoints)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      INTEGER, DIMENSION(:), POINTER                     :: kp_grid
      INTEGER, INTENT(IN)                                :: num_kp_grids
      TYPE(mp_para_env_type), INTENT(IN)                 :: para_env
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(INOUT)      :: h_inv
      INTEGER, INTENT(IN)                                :: nmo
      LOGICAL, INTENT(IN)                                :: do_mo_coeff_Gamma_only, do_extra_kpoints

      INTEGER                                            :: end_kp, i, i_grid_level, ix, iy, iz, &
                                                            nkp_inner_grid, nkp_outer_grid, &
                                                            npoints, start_kp
      INTEGER, DIMENSION(3)                              :: outer_kp_grid
      REAL(KIND=dp)                                      :: kpoint_weight_left, single_weight
      REAL(KIND=dp), DIMENSION(3)                        :: kpt_latt, reducing_factor
      TYPE(cell_type), POINTER                           :: cell
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      NULLIFY (kpoints, cell, particle_set)

      ! check whether kp_grid includes the Gamma point. If so, abort.
      CPASSERT(MOD(kp_grid(1)*kp_grid(2)*kp_grid(3), 2) == 0)
      IF (do_extra_kpoints) THEN
         CPASSERT(do_mo_coeff_Gamma_only)
      END IF

      IF (do_mo_coeff_Gamma_only) THEN

         outer_kp_grid(1) = kp_grid(1) - 1
         outer_kp_grid(2) = kp_grid(2) - 1
         outer_kp_grid(3) = kp_grid(3) - 1

         CALL get_qs_env(qs_env=qs_env, cell=cell, particle_set=particle_set)

         CALL get_cell(cell, h_inv=h_inv)

         CALL kpoint_create(kpoints)

         kpoints%kp_scheme = "GENERAL"
         kpoints%symmetry = .FALSE.
         kpoints%verbose = .FALSE.
         kpoints%full_grid = .FALSE.
         kpoints%use_real_wfn = .FALSE.
         kpoints%eps_geo = 1.e-6_dp
         npoints = kp_grid(1)*kp_grid(2)*kp_grid(3)/2 + &
                   (num_kp_grids - 1)*((outer_kp_grid(1) + 1)/2*outer_kp_grid(2)*outer_kp_grid(3) - 1)

         IF (do_extra_kpoints) THEN

            CPASSERT(num_kp_grids == 1)
            CPASSERT(MOD(kp_grid(1), 4) == 0)
            CPASSERT(MOD(kp_grid(2), 4) == 0)
            CPASSERT(MOD(kp_grid(3), 4) == 0)

         END IF

         IF (do_extra_kpoints) THEN

            npoints = kp_grid(1)*kp_grid(2)*kp_grid(3)/2 + kp_grid(1)*kp_grid(2)*kp_grid(3)/2/8

         END IF

         kpoints%full_grid = .TRUE.
         kpoints%nkp = npoints
         ALLOCATE (kpoints%xkp(3, npoints), kpoints%wkp(npoints))
         kpoints%xkp = 0.0_dp
         kpoints%wkp = 0.0_dp

         nkp_outer_grid = outer_kp_grid(1)*outer_kp_grid(2)*outer_kp_grid(3)
         nkp_inner_grid = kp_grid(1)*kp_grid(2)*kp_grid(3)

         i = 0
         reducing_factor(:) = 1.0_dp
         kpoint_weight_left = 1.0_dp

         ! the outer grids
         DO i_grid_level = 1, num_kp_grids - 1

            single_weight = kpoint_weight_left/REAL(nkp_outer_grid, KIND=dp)

            start_kp = i + 1

            DO ix = 1, outer_kp_grid(1)
               DO iy = 1, outer_kp_grid(2)
                  DO iz = 1, outer_kp_grid(3)

                     ! exclude Gamma
                     IF (2*ix - outer_kp_grid(1) - 1 == 0 .AND. 2*iy - outer_kp_grid(2) - 1 == 0 .AND. &
                         2*iz - outer_kp_grid(3) - 1 == 0) CYCLE

                     ! use time reversal symmetry k<->-k
                     IF (2*ix - outer_kp_grid(1) - 1 < 0) CYCLE

                     i = i + 1
                     kpt_latt(1) = REAL(2*ix - outer_kp_grid(1) - 1, KIND=dp)/(2._dp*REAL(outer_kp_grid(1), KIND=dp)) &
                                   *reducing_factor(1)
                     kpt_latt(2) = REAL(2*iy - outer_kp_grid(2) - 1, KIND=dp)/(2._dp*REAL(outer_kp_grid(2), KIND=dp)) &
                                   *reducing_factor(2)
                     kpt_latt(3) = REAL(2*iz - outer_kp_grid(3) - 1, KIND=dp)/(2._dp*REAL(outer_kp_grid(3), KIND=dp)) &
                                   *reducing_factor(3)
                     kpoints%xkp(1:3, i) = MATMUL(TRANSPOSE(h_inv), kpt_latt(:))

                     IF (2*ix - outer_kp_grid(1) - 1 == 0) THEN
                        kpoints%wkp(i) = single_weight
                     ELSE
                        kpoints%wkp(i) = 2._dp*single_weight
                     END IF

                  END DO
               END DO
            END DO

            end_kp = i

            kpoint_weight_left = kpoint_weight_left - SUM(kpoints%wkp(start_kp:end_kp))

            reducing_factor(1) = reducing_factor(1)/REAL(outer_kp_grid(1), KIND=dp)
            reducing_factor(2) = reducing_factor(2)/REAL(outer_kp_grid(2), KIND=dp)
            reducing_factor(3) = reducing_factor(3)/REAL(outer_kp_grid(3), KIND=dp)

         END DO

         single_weight = kpoint_weight_left/REAL(nkp_inner_grid, KIND=dp)

         ! the inner grid
         DO ix = 1, kp_grid(1)
            DO iy = 1, kp_grid(2)
               DO iz = 1, kp_grid(3)

                  ! use time reversal symmetry k<->-k
                  IF (2*ix - kp_grid(1) - 1 < 0) CYCLE

                  i = i + 1
                  kpt_latt(1) = REAL(2*ix - kp_grid(1) - 1, KIND=dp)/(2._dp*REAL(kp_grid(1), KIND=dp))*reducing_factor(1)
                  kpt_latt(2) = REAL(2*iy - kp_grid(2) - 1, KIND=dp)/(2._dp*REAL(kp_grid(2), KIND=dp))*reducing_factor(2)
                  kpt_latt(3) = REAL(2*iz - kp_grid(3) - 1, KIND=dp)/(2._dp*REAL(kp_grid(3), KIND=dp))*reducing_factor(3)

                  kpoints%xkp(1:3, i) = MATMUL(TRANSPOSE(h_inv), kpt_latt(:))

                  kpoints%wkp(i) = 2._dp*single_weight

               END DO
            END DO
         END DO

         IF (do_extra_kpoints) THEN

            single_weight = kpoint_weight_left/REAL(kp_grid(1)*kp_grid(2)*kp_grid(3)/8, KIND=dp)

            DO ix = 1, kp_grid(1)/2
               DO iy = 1, kp_grid(2)/2
                  DO iz = 1, kp_grid(3)/2

                     ! use time reversal symmetry k<->-k
                     IF (2*ix - kp_grid(1)/2 - 1 < 0) CYCLE

                     i = i + 1
                     kpt_latt(1) = REAL(2*ix - kp_grid(1)/2 - 1, KIND=dp)/(REAL(kp_grid(1), KIND=dp))
                     kpt_latt(2) = REAL(2*iy - kp_grid(2)/2 - 1, KIND=dp)/(REAL(kp_grid(2), KIND=dp))
                     kpt_latt(3) = REAL(2*iz - kp_grid(3)/2 - 1, KIND=dp)/(REAL(kp_grid(3), KIND=dp))

                     kpoints%xkp(1:3, i) = MATMUL(TRANSPOSE(h_inv), kpt_latt(:))

                     kpoints%wkp(i) = 2._dp*single_weight

                  END DO
               END DO
            END DO

         END IF

         ! default: no symmetry settings
         ALLOCATE (kpoints%kp_sym(kpoints%nkp))
         DO i = 1, kpoints%nkp
            NULLIFY (kpoints%kp_sym(i)%kpoint_sym)
            CALL kpoint_sym_create(kpoints%kp_sym(i)%kpoint_sym)
         END DO

      ELSE

         BLOCK
            TYPE(qs_environment_type), POINTER :: qs_env_kp_Gamma_only
            CALL create_kp_from_gamma(qs_env, qs_env_kp_Gamma_only)

            CALL get_qs_env(qs_env=qs_env, cell=cell, particle_set=particle_set)

            CALL calculate_kp_orbitals(qs_env_kp_Gamma_only, kpoints, "MONKHORST-PACK", nadd=nmo, mp_grid=kp_grid(1:3), &
                                       group_size_ext=para_env%num_pe)

            CALL qs_env_release(qs_env_kp_Gamma_only)
            DEALLOCATE (qs_env_kp_Gamma_only)
         END BLOCK

      END IF

   END SUBROUTINE get_kpoints

! **************************************************************************************************
!> \brief ...
!> \param vec_Sigma_c_gw ...
!> \param Eigenval_DFT ...
!> \param eps_eigenval ...
! **************************************************************************************************
   PURE SUBROUTINE average_degenerate_levels(vec_Sigma_c_gw, Eigenval_DFT, eps_eigenval)
      COMPLEX(KIND=dp), DIMENSION(:, :, :), &
         INTENT(INOUT)                                   :: vec_Sigma_c_gw
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: Eigenval_DFT
      REAL(KIND=dp), INTENT(IN)                          :: eps_eigenval

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: avg_self_energy
      INTEGER :: degeneracy, first_degenerate_level, i_deg_level, i_level_gw, j_deg_level, jquad, &
         num_deg_levels, num_integ_points, num_levels_gw
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: list_degenerate_levels

      num_levels_gw = SIZE(vec_Sigma_c_gw, 1)

      ALLOCATE (list_degenerate_levels(num_levels_gw))
      list_degenerate_levels = 1

      num_integ_points = SIZE(vec_Sigma_c_gw, 2)

      ALLOCATE (avg_self_energy(num_integ_points))

      DO i_level_gw = 2, num_levels_gw

         IF (ABS(Eigenval_DFT(i_level_gw) - Eigenval_DFT(i_level_gw - 1)) < eps_eigenval) THEN

            list_degenerate_levels(i_level_gw) = list_degenerate_levels(i_level_gw - 1)

         ELSE

            list_degenerate_levels(i_level_gw) = list_degenerate_levels(i_level_gw - 1) + 1

         END IF

      END DO

      num_deg_levels = list_degenerate_levels(num_levels_gw)

      DO i_deg_level = 1, num_deg_levels

         degeneracy = 0

         DO i_level_gw = 1, num_levels_gw

            IF (degeneracy == 0 .AND. i_deg_level == list_degenerate_levels(i_level_gw)) THEN

               first_degenerate_level = i_level_gw

            END IF

            IF (i_deg_level == list_degenerate_levels(i_level_gw)) THEN

               degeneracy = degeneracy + 1

            END IF

         END DO

         DO jquad = 1, num_integ_points

            avg_self_energy(jquad) = SUM(vec_Sigma_c_gw(first_degenerate_level:first_degenerate_level + degeneracy - 1, jquad, 1)) &
                                     /REAL(degeneracy, KIND=dp)

         END DO

         DO j_deg_level = 0, degeneracy - 1

            vec_Sigma_c_gw(first_degenerate_level + j_deg_level, :, 1) = avg_self_energy(:)

         END DO

      END DO

   END SUBROUTINE average_degenerate_levels

! **************************************************************************************************
!> \brief ...
!> \param vec_gw_energ ...
!> \param vec_omega_fit_gw ...
!> \param z_value ...
!> \param m_value ...
!> \param vec_Sigma_c_gw ...
!> \param vec_Sigma_x_minus_vxc_gw ...
!> \param Eigenval ...
!> \param Eigenval_scf ...
!> \param n_level_gw ...
!> \param gw_corr_lev_occ ...
!> \param gw_corr_lev_vir ...
!> \param num_poles ...
!> \param num_fit_points ...
!> \param crossing_search ...
!> \param homo ...
!> \param stop_crit ...
!> \param fermi_level_offset ...
!> \param do_gw_im_time ...
! **************************************************************************************************
   SUBROUTINE fit_and_continuation_2pole(vec_gw_energ, vec_omega_fit_gw, &
                                         z_value, m_value, vec_Sigma_c_gw, vec_Sigma_x_minus_vxc_gw, &
                                         Eigenval, Eigenval_scf, n_level_gw, &
                                         gw_corr_lev_occ, gw_corr_lev_vir, num_poles, &
                                         num_fit_points, crossing_search, homo, stop_crit, &
                                         fermi_level_offset, do_gw_im_time)

      REAL(KIND=dp), DIMENSION(:), INTENT(INOUT)         :: vec_gw_energ, vec_omega_fit_gw, z_value, &
                                                            m_value
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: vec_Sigma_c_gw
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: vec_Sigma_x_minus_vxc_gw, Eigenval, &
                                                            Eigenval_scf
      INTEGER, INTENT(IN)                                :: n_level_gw, gw_corr_lev_occ, &
                                                            gw_corr_lev_vir, num_poles, &
                                                            num_fit_points, crossing_search, homo
      REAL(KIND=dp), INTENT(IN)                          :: stop_crit, fermi_level_offset
      LOGICAL, INTENT(IN)                                :: do_gw_im_time

      CHARACTER(LEN=*), PARAMETER :: routineN = 'fit_and_continuation_2pole'
      REAL(KIND=dp), PARAMETER                           :: eps_delta = 1.0E-08_dp

      COMPLEX(KIND=dp)                                   :: func_val, rho1
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: dLambda, dLambda_2, Lambda, &
                                                            Lambda_without_offset, vec_b_gw, &
                                                            vec_b_gw_copy
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: mat_A_gw, mat_B_gw
      INTEGER                                            :: handle4, ierr, iii, iiter, info, &
                                                            integ_range, jjj, jquad, kkk, &
                                                            max_iter_fit, n_level_gw_ref, num_var, &
                                                            xpos
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: ipiv
      LOGICAL                                            :: could_exit
      REAL(KIND=dp) :: chi2, chi2_old, delta, deriv_val_real, e_fermi, gw_energ, Ldown, &
         level_energ_GW, Lup, range_step, ScalParam, sign_occ_virt, stat_error
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: Lambda_Im, Lambda_Re, stat_errors, &
                                                            vec_N_gw, vec_omega_fit_gw_sign
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: mat_N_gw

      max_iter_fit = 10000

      num_var = 2*num_poles + 1
      ALLOCATE (Lambda(num_var))
      Lambda = z_zero
      ALLOCATE (Lambda_without_offset(num_var))
      Lambda_without_offset = z_zero
      ALLOCATE (Lambda_Re(num_var))
      Lambda_Re = 0.0_dp
      ALLOCATE (Lambda_Im(num_var))
      Lambda_Im = 0.0_dp

      ALLOCATE (vec_omega_fit_gw_sign(num_fit_points))

      IF (n_level_gw <= gw_corr_lev_occ) THEN
         sign_occ_virt = -1.0_dp
      ELSE
         sign_occ_virt = 1.0_dp
      END IF

      n_level_gw_ref = n_level_gw + homo - gw_corr_lev_occ

      DO jquad = 1, num_fit_points
         vec_omega_fit_gw_sign(jquad) = ABS(vec_omega_fit_gw(jquad))*sign_occ_virt
      END DO

      ! initial guess
      range_step = (vec_omega_fit_gw_sign(num_fit_points) - vec_omega_fit_gw_sign(1))/(num_poles - 1)
      DO iii = 1, num_poles
         Lambda_Im(2*iii + 1) = vec_omega_fit_gw_sign(1) + (iii - 1)*range_step
      END DO
      range_step = (vec_omega_fit_gw_sign(num_fit_points) - vec_omega_fit_gw_sign(1))/num_poles
      DO iii = 1, num_poles
         Lambda_Re(2*iii + 1) = ABS(vec_omega_fit_gw_sign(1) + (iii - 0.5_dp)*range_step)
      END DO

      DO iii = 1, num_var
         Lambda(iii) = Lambda_Re(iii) + gaussi*Lambda_Im(iii)
      END DO

      CALL calc_chi2(chi2_old, Lambda, vec_Sigma_c_gw, vec_omega_fit_gw_sign, num_poles, &
                     num_fit_points, n_level_gw)

      ALLOCATE (mat_A_gw(num_poles + 1, num_poles + 1))
      ALLOCATE (vec_b_gw(num_poles + 1))
      ALLOCATE (ipiv(num_poles + 1))
      mat_A_gw = z_zero
      vec_b_gw = 0.0_dp

      mat_A_gw(1:num_poles + 1, 1) = z_one
      integ_range = num_fit_points/num_poles
      DO kkk = 1, num_poles + 1
         xpos = (kkk - 1)*integ_range + 1
         xpos = MIN(xpos, num_fit_points)
         ! calculate coefficient at this point
         DO iii = 1, num_poles
            jjj = iii*2
            func_val = z_one/(gaussi*vec_omega_fit_gw_sign(xpos) - &
                              CMPLX(Lambda_Re(jjj + 1), Lambda_Im(jjj + 1), KIND=dp))
            mat_A_gw(kkk, iii + 1) = func_val
         END DO
         vec_b_gw(kkk) = vec_Sigma_c_gw(n_level_gw, xpos)
      END DO

      ! Solve system of linear equations
      CALL ZGETRF(num_poles + 1, num_poles + 1, mat_A_gw, num_poles + 1, ipiv, info)

      CALL ZGETRS('N', num_poles + 1, 1, mat_A_gw, num_poles + 1, ipiv, vec_b_gw, num_poles + 1, info)

      Lambda_Re(1) = REAL(vec_b_gw(1))
      Lambda_Im(1) = AIMAG(vec_b_gw(1))
      DO iii = 1, num_poles
         jjj = iii*2
         Lambda_Re(jjj) = REAL(vec_b_gw(iii + 1))
         Lambda_Im(jjj) = AIMAG(vec_b_gw(iii + 1))
      END DO

      DEALLOCATE (mat_A_gw)
      DEALLOCATE (vec_b_gw)
      DEALLOCATE (ipiv)

      ALLOCATE (mat_A_gw(num_var*2, num_var*2))
      ALLOCATE (mat_B_gw(num_fit_points, num_var*2))
      ALLOCATE (dLambda(num_fit_points))
      ALLOCATE (dLambda_2(num_fit_points))
      ALLOCATE (vec_b_gw(num_var*2))
      ALLOCATE (vec_b_gw_copy(num_var*2))
      ALLOCATE (ipiv(num_var*2))

      ScalParam = 0.01_dp
      Ldown = 1.5_dp
      Lup = 10.0_dp
      could_exit = .FALSE.

      ! iteration loop for fitting
      DO iiter = 1, max_iter_fit

         CALL timeset(routineN//"_fit_loop_1", handle4)

         ! calc delta lambda
         DO iii = 1, num_var
            Lambda(iii) = Lambda_Re(iii) + gaussi*Lambda_Im(iii)
         END DO
         dLambda = z_zero

         DO kkk = 1, num_fit_points
            func_val = Lambda(1)
            DO iii = 1, num_poles
               jjj = iii*2
               func_val = func_val + Lambda(jjj)/(vec_omega_fit_gw_sign(kkk)*gaussi - Lambda(jjj + 1))
            END DO
            dLambda(kkk) = vec_Sigma_c_gw(n_level_gw, kkk) - func_val
         END DO
         rho1 = SUM(dLambda*dLambda)

         ! fill matrix
         mat_B_gw = z_zero
         DO iii = 1, num_fit_points
            mat_B_gw(iii, 1) = 1.0_dp
            mat_B_gw(iii, num_var + 1) = gaussi
         END DO
         DO iii = 1, num_poles
            jjj = iii*2
            DO kkk = 1, num_fit_points
               mat_B_gw(kkk, jjj) = 1.0_dp/(gaussi*vec_omega_fit_gw_sign(kkk) - Lambda(jjj + 1))
               mat_B_gw(kkk, jjj + num_var) = gaussi/(gaussi*vec_omega_fit_gw_sign(kkk) - Lambda(jjj + 1))
               mat_B_gw(kkk, jjj + 1) = Lambda(jjj)/(gaussi*vec_omega_fit_gw_sign(kkk) - Lambda(jjj + 1))**2
               mat_B_gw(kkk, jjj + 1 + num_var) = (-Lambda_Im(jjj) + gaussi*Lambda_Re(jjj))/ &
                                                  (gaussi*vec_omega_fit_gw_sign(kkk) - Lambda(jjj + 1))**2
            END DO
         END DO

         CALL timestop(handle4)

         CALL timeset(routineN//"_fit_matmul_1", handle4)

         CALL zgemm('C', 'N', num_var*2, num_var*2, num_fit_points, z_one, mat_B_gw, num_fit_points, mat_B_gw, num_fit_points, &
                    z_zero, mat_A_gw, num_var*2)
         CALL timestop(handle4)

         CALL timeset(routineN//"_fit_zgemv_1", handle4)
         CALL zgemv('C', num_fit_points, num_var*2, z_one, mat_B_gw, num_fit_points, dLambda, 1, &
                    z_zero, vec_b_gw, 1)

         CALL timestop(handle4)

         ! scale diagonal elements of a_mat
         DO iii = 1, num_var*2
            mat_A_gw(iii, iii) = mat_A_gw(iii, iii) + ScalParam*mat_A_gw(iii, iii)
         END DO

         ! solve linear system
         ierr = 0
         ipiv = 0

         CALL timeset(routineN//"_fit_lin_eq_2", handle4)

         CALL ZGETRF(2*num_var, 2*num_var, mat_A_gw, 2*num_var, ipiv, info)

         CALL ZGETRS('N', 2*num_var, 1, mat_A_gw, 2*num_var, ipiv, vec_b_gw, 2*num_var, info)

         CALL timestop(handle4)

         DO iii = 1, num_var
            Lambda(iii) = Lambda_Re(iii) + gaussi*Lambda_Im(iii) + vec_b_gw(iii) + vec_b_gw(iii + num_var)
         END DO

         ! calculate chi2
         CALL calc_chi2(chi2, Lambda, vec_Sigma_c_gw, vec_omega_fit_gw_sign, num_poles, &
                        num_fit_points, n_level_gw)

         ! if the fit is already super accurate, exit. otherwise maybe issues when dividing by 0
         IF (chi2 < 1.0E-30_dp) EXIT

         IF (chi2 < chi2_old) THEN
            ScalParam = MAX(ScalParam/Ldown, 1E-12_dp)
            DO iii = 1, num_var
               Lambda_Re(iii) = Lambda_Re(iii) + REAL(vec_b_gw(iii) + vec_b_gw(iii + num_var))
               Lambda_Im(iii) = Lambda_Im(iii) + AIMAG(vec_b_gw(iii) + vec_b_gw(iii + num_var))
            END DO
            IF (chi2_old/chi2 - 1.0_dp < stop_crit) could_exit = .TRUE.
            chi2_old = chi2
         ELSE
            ScalParam = ScalParam*Lup
         END IF
         IF (ScalParam > 100.0_dp .AND. could_exit) EXIT

         IF (ScalParam > 1E+10_dp) ScalParam = 1E-4_dp

      END DO

      IF (.NOT. do_gw_im_time) THEN

         ! change a_0 [Lambda(1)], so that Sigma(i0) = Fit(i0)
         ! do not do this for imaginary time since we do not have many fit points and the fit should be perfect
         func_val = Lambda(1)
         DO iii = 1, num_poles
            jjj = iii*2
            ! calculate value of the fit function
            func_val = func_val + Lambda(jjj)/(-Lambda(jjj + 1))
         END DO

         Lambda_Re(1) = Lambda_Re(1) - REAL(func_val) + REAL(vec_Sigma_c_gw(n_level_gw, num_fit_points))
         Lambda_Im(1) = Lambda_Im(1) - AIMAG(func_val) + AIMAG(vec_Sigma_c_gw(n_level_gw, num_fit_points))

      END IF

      Lambda_without_offset(:) = Lambda(:)

      DO iii = 1, num_var
         Lambda(iii) = CMPLX(Lambda_Re(iii), Lambda_Im(iii), KIND=dp)
      END DO

      IF (do_gw_im_time) THEN
         ! for cubic-scaling GW, we have one Green's function for occ and virt states with the Fermi level
         ! in the middle of homo and lumo
         e_fermi = 0.5_dp*(Eigenval(homo) + Eigenval(homo + 1))
      ELSE
         ! in case of O(N^4) GW, we have the Fermi level differently for occ and virt states, see
         ! Fig. 1 in JCTC 12, 3623-3635 (2016)
         IF (n_level_gw <= gw_corr_lev_occ) THEN
            e_fermi = MAXVAL(Eigenval(homo - gw_corr_lev_occ + 1:homo)) + fermi_level_offset
         ELSE
            e_fermi = MINVAL(Eigenval(homo + 1:homo + gw_corr_lev_vir)) - fermi_level_offset
         END IF
      END IF

      ! either Z-shot or Newton/bisection crossing search for evaluating Sigma_c
      IF (crossing_search == ri_rpa_g0w0_crossing_z_shot .OR. &
          crossing_search == ri_rpa_g0w0_crossing_newton) THEN

         ! calculate Sigma_c_fit(e_n) and Z
         func_val = Lambda(1)
         z_value(n_level_gw) = 1.0_dp
         DO iii = 1, num_poles
            jjj = iii*2
            z_value(n_level_gw) = z_value(n_level_gw) + REAL(Lambda(jjj)/ &
                                                             (Eigenval(n_level_gw_ref) - e_fermi - Lambda(jjj + 1))**2)
            func_val = func_val + Lambda(jjj)/(Eigenval(n_level_gw_ref) - e_fermi - Lambda(jjj + 1))
         END DO
         ! m is the slope of the correl self-energy
         m_value(n_level_gw) = 1.0_dp - z_value(n_level_gw)
         z_value(n_level_gw) = 1.0_dp/z_value(n_level_gw)
         gw_energ = REAL(func_val)
         vec_gw_energ(n_level_gw) = gw_energ

         ! in case one wants to do Newton-Raphson on top of the Z-shot
         IF (crossing_search == ri_rpa_g0w0_crossing_newton) THEN

            level_energ_GW = (Eigenval_scf(n_level_gw_ref) - &
                              m_value(n_level_gw)*Eigenval(n_level_gw_ref) + &
                              vec_gw_energ(n_level_gw) + &
                              vec_Sigma_x_minus_vxc_gw(n_level_gw_ref))* &
                             z_value(n_level_gw)

            ! Newton-Raphson iteration
            DO kkk = 1, 1000

               ! calculate the value of the fit function for level_energ_GW
               func_val = Lambda(1)
               z_value(n_level_gw) = 1.0_dp
               DO iii = 1, num_poles
                  jjj = iii*2
                  func_val = func_val + Lambda(jjj)/(level_energ_GW - e_fermi - Lambda(jjj + 1))
               END DO

               ! Derivative of the QP residual: Re[sum_j -r_j/(E-e_fermi-p_j)^2] - 1.
               deriv_val_real = -1.0_dp
               DO iii = 1, num_poles
                  jjj = iii*2
                  deriv_val_real = deriv_val_real - REAL(Lambda(jjj)/ &
                                                         (level_energ_GW - e_fermi - Lambda(jjj + 1))**2, KIND=dp)

               END DO

              delta = (Eigenval_scf(n_level_gw_ref) + vec_Sigma_x_minus_vxc_gw(n_level_gw_ref) + REAL(func_val) - level_energ_GW)/ &
                       deriv_val_real

               level_energ_GW = level_energ_GW - delta

               IF (ABS(delta) < eps_delta) EXIT

            END DO

            ! update the GW-energy by Newton-Raphson and set the Z-value to 1

            vec_gw_energ(n_level_gw) = REAL(func_val)
            z_value(n_level_gw) = 1.0_dp
            m_value(n_level_gw) = 0.0_dp

         END IF ! Newton-Raphson on top of Z-shot

      ELSE
         CPABORT("Only NONE, ZSHOT and NEWTON implemented for 2-pole model")
      END IF ! decision crossing search none, Z-shot

      !   --------------------------------------------
      !  | calculate statistical error due to fitting |
      !   --------------------------------------------

      ! estimate the statistical error of the calculated Sigma_c(i*omega)
      ! by sqrt(chi2/n), where n is the number of fit points

      CALL calc_chi2(chi2, Lambda_without_offset, vec_Sigma_c_gw, vec_omega_fit_gw_sign, num_poles, &
                     num_fit_points, n_level_gw)

      ! Estimate the statistical error of every fit point
      stat_error = SQRT(chi2/num_fit_points)

      ! allocate N array containing the second derivatives of chi^2
      ALLOCATE (vec_N_gw(num_var*2))
      vec_N_gw = 0.0_dp

      ALLOCATE (mat_N_gw(num_var*2, num_var*2))
      mat_N_gw = 0.0_dp

      DO iii = 1, num_var*2
         CALL calc_mat_N(vec_N_gw(iii), Lambda_without_offset, vec_Sigma_c_gw, vec_omega_fit_gw_sign, &
                         iii, iii, num_poles, num_fit_points, n_level_gw, 0.001_dp)
      END DO

      DO iii = 1, num_var*2
         DO jjj = 1, num_var*2
            CALL calc_mat_N(mat_N_gw(iii, jjj), Lambda_without_offset, vec_Sigma_c_gw, vec_omega_fit_gw_sign, &
                            iii, jjj, num_poles, num_fit_points, n_level_gw, 0.001_dp)
         END DO
      END DO

      CALL DGETRF(2*num_var, 2*num_var, mat_N_gw, 2*num_var, ipiv, info)

      ! vec_b_gw is only working array
      CALL DGETRI(2*num_var, mat_N_gw, 2*num_var, ipiv, vec_b_gw, 2*num_var, info)

      ALLOCATE (stat_errors(2*num_var))
      stat_errors = 0.0_dp

      DO iii = 1, 2*num_var
         stat_errors(iii) = SQRT(ABS(mat_N_gw(iii, iii)))*stat_error
      END DO

      DEALLOCATE (mat_N_gw)
      DEALLOCATE (vec_N_gw)
      DEALLOCATE (mat_A_gw)
      DEALLOCATE (mat_B_gw)
      DEALLOCATE (stat_errors)
      DEALLOCATE (dLambda)
      DEALLOCATE (dLambda_2)
      DEALLOCATE (vec_b_gw)
      DEALLOCATE (vec_b_gw_copy)
      DEALLOCATE (ipiv)
      DEALLOCATE (vec_omega_fit_gw_sign)
      DEALLOCATE (Lambda)
      DEALLOCATE (Lambda_without_offset)
      DEALLOCATE (Lambda_Re)
      DEALLOCATE (Lambda_Im)

   END SUBROUTINE fit_and_continuation_2pole

! **************************************************************************************************
!> \brief perform analytic continuation with pade approximation
!> \param vec_gw_energ real Sigma_c
!> \param vec_omega_fit_gw frequency points for Sigma_c(iomega)
!> \param z_value 1/(1-dev)
!> \param m_value derivative of real Sigma_c
!> \param vec_Sigma_c_gw complex Sigma_c(iomega)
!> \param vec_Sigma_x_minus_vxc_gw ...
!> \param Eigenval quasiparticle energy during ev self-consistent GW
!> \param Eigenval_scf KS/HF eigenvalue
!> \param do_hedin_shift ...
!> \param n_level_gw ...
!> \param gw_corr_lev_occ ...
!> \param gw_corr_lev_vir ...
!> \param nparam_pade number of pade parameters
!> \param num_fit_points number of fit points for Sigma_c(iomega)
!> \param crossing_search type ofr cross search to find quasiparticle energies
!> \param homo ...
!> \param fermi_level_offset ...
!> \param do_gw_im_time ...
!> \param print_self_energy ...
!> \param count_ev_sc_GW ...
!> \param vec_gw_dos ...
!> \param dos_lower_bound ...
!> \param dos_precision ...
!> \param ndos ...
!> \param min_level_self_energy ...
!> \param max_level_self_energy ...
!> \param dos_eta ...
!> \param dos_min ...
!> \param dos_max ...
!> \param e_fermi_ext ...
!> \param output_spin Optional spin index for the output filename.
!> \param output_kpoint Optional k-point index for the output filename.
!> \param ac_method analytic continuation: gw_ac_pade (default) or gw_ac_nevanlinna
!> \param ac_used continuation actually used; Pade if the Nevanlinna interpolant does not exist
!> \param ac_pick smallest relative eigenvalue of the Pick matrix (Nevanlinna only)
!> \param num_fit_points_pade number of fit points of the Padé approximant, if fewer than num_fit_points
!> \param qp_start_eigenval start the Newton search from the eigenvalue of the level
!> \param qp_newton_max_step if > 0, maximal step of the Newton search (Hartree)
!> \param qp_maxz_radius if > 0, take the solution of largest weight Z within this distance of the
!>        Newton solution (Hartree)
!> \param qp_multi a second solution within qp_maxz_radius carries more than a quarter of the weight,
!>        or a solution of larger weight exists in the window given by qp_wide_below/qp_wide_above
!> \param qp_found the search within qp_maxz_radius found a solution; if not, vec_gw_energ holds the
!>        self-energy at the last Newton step, which solves no quasiparticle equation
!> \param window_fit precomputed Nevanlinna fit for this window when no Pick diagnostic is requested
!> \param qp_wide_below if > 0, the window for qp_multi starts this far below the smaller of the
!>        DFT eigenvalue and the Newton solution (Hartree)
!> \param qp_wide_above if > 0, the window for qp_multi ends this far above the larger of the DFT
!>        eigenvalue and the Newton solution (Hartree)
! **************************************************************************************************
   SUBROUTINE continuation_pade(vec_gw_energ, vec_omega_fit_gw, &
                                z_value, m_value, vec_Sigma_c_gw, vec_Sigma_x_minus_vxc_gw, &
                                Eigenval, Eigenval_scf, do_hedin_shift, n_level_gw, &
                                gw_corr_lev_occ, gw_corr_lev_vir, &
                                nparam_pade, num_fit_points, crossing_search, homo, &
                                fermi_level_offset, do_gw_im_time, print_self_energy, count_ev_sc_GW, &
                                vec_gw_dos, dos_lower_bound, dos_precision, ndos, &
                                min_level_self_energy, max_level_self_energy, &
                                dos_eta, dos_min, dos_max, e_fermi_ext, output_spin, output_kpoint, &
                                ac_method, ac_used, ac_pick, num_fit_points_pade, qp_start_eigenval, &
                                qp_newton_max_step, qp_maxz_radius, qp_multi, qp_found, &
                                window_fit, qp_wide_below, qp_wide_above)

      ! Optional arguments for spectral function
      REAL(KIND=dp), DIMENSION(:), INTENT(INOUT)         :: vec_gw_energ
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: vec_omega_fit_gw
      REAL(KIND=dp), DIMENSION(:), INTENT(INOUT)         :: z_value, m_value
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: vec_Sigma_c_gw
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: vec_Sigma_x_minus_vxc_gw, Eigenval, &
                                                            Eigenval_scf
      LOGICAL, INTENT(IN)                                :: do_hedin_shift
      INTEGER, INTENT(IN)                                :: n_level_gw, gw_corr_lev_occ, &
                                                            gw_corr_lev_vir, nparam_pade, &
                                                            num_fit_points, crossing_search, homo
      REAL(KIND=dp), INTENT(IN)                          :: fermi_level_offset
      LOGICAL, INTENT(IN)                                :: do_gw_im_time, print_self_energy
      INTEGER, INTENT(IN)                                :: count_ev_sc_GW
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), OPTIONAL :: vec_gw_dos
      REAL(KIND=dp), OPTIONAL                            :: dos_lower_bound, dos_precision
      INTEGER, INTENT(IN), OPTIONAL                      :: ndos, min_level_self_energy, &
                                                            max_level_self_energy
      REAL(KIND=dp), OPTIONAL                            :: dos_eta
      INTEGER, INTENT(IN), OPTIONAL                      :: dos_min, dos_max
      REAL(KIND=dp), OPTIONAL                            :: e_fermi_ext
      INTEGER, INTENT(IN), OPTIONAL                      :: output_spin, output_kpoint, ac_method
      INTEGER, INTENT(OUT), OPTIONAL                     :: ac_used
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: ac_pick
      INTEGER, INTENT(IN), OPTIONAL                      :: num_fit_points_pade
      LOGICAL, INTENT(IN), OPTIONAL                      :: qp_start_eigenval
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: qp_newton_max_step, qp_maxz_radius
      LOGICAL, INTENT(OUT), OPTIONAL                     :: qp_multi, qp_found
      TYPE(nevanlinna_type), INTENT(IN), OPTIONAL, &
         TARGET                                          :: window_fit
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: qp_wide_below, qp_wide_above

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'continuation_pade'

      COMPLEX(KIND=dp)                                   :: sigma_c_pade
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: coeff_pade, omega_points_pade, &
                                                            Sigma_c_gw_reorder
      INTEGER                                            :: handle, i_omega, idos, iunit, jquad, &
                                                            n_level_gw_ref, num_fit_pade, num_omega
      LOGICAL                                            :: found, multi
      REAL(KIND=dp) :: e_fermi, energy_val, hedin_shift, level_energ_GW_start, max_step, omega, &
         omega_dos, omega_dos_pade_eval, sign_occ_virt
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: real_frequency, self_energy_im, &
                                                            self_energy_re, vec_omega_fit_gw_sign, &
                                                            vec_omega_fit_gw_sign_reorder
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(nevanlinna_type), POINTER                     :: nev
      TYPE(nevanlinna_type), TARGET                      :: local_fit

      CALL timeset(routineN, handle)

      IF (PRESENT(qp_multi)) qp_multi = .FALSE.
      IF (PRESENT(qp_found)) qp_found = .TRUE.

      ALLOCATE (vec_omega_fit_gw_sign(num_fit_points))

      IF (n_level_gw <= gw_corr_lev_occ) THEN
         sign_occ_virt = -1.0_dp
      ELSE
         sign_occ_virt = 1.0_dp
      END IF

      DO jquad = 1, num_fit_points
         vec_omega_fit_gw_sign(jquad) = ABS(vec_omega_fit_gw(jquad))*sign_occ_virt
      END DO

      IF (PRESENT(e_fermi_ext)) THEN
         e_fermi = e_fermi_ext
      ELSE IF (do_gw_im_time) THEN
         ! for cubic-scaling GW, we have one Green's function for occ and virt states
         ! with the Fermi level in the middle of homo and lumo
         e_fermi = 0.5_dp*(Eigenval(homo) + Eigenval(homo + 1))
      ELSE
         ! in case of O(N^4) GW, we have the Fermi level differently for occ and virt states, see
         ! Fig. 1 in JCTC 12, 3623-3635 (2016)
         IF (n_level_gw <= gw_corr_lev_occ) THEN
            e_fermi = MAXVAL(Eigenval(homo - gw_corr_lev_occ + 1:homo)) + fermi_level_offset
         ELSE
            e_fermi = MINVAL(Eigenval(homo + 1:homo + gw_corr_lev_vir)) - fermi_level_offset
         END IF
      END IF

      n_level_gw_ref = n_level_gw + homo - gw_corr_lev_occ

      !*** reorder, such that omega=i*0 is first entry
      ALLOCATE (Sigma_c_gw_reorder(num_fit_points))
      ALLOCATE (vec_omega_fit_gw_sign_reorder(num_fit_points))
      ! for cubic scaling GW fit points are ordered differently than in N^4 GW
      IF (do_gw_im_time) THEN
         DO jquad = 1, num_fit_points
            Sigma_c_gw_reorder(jquad) = vec_Sigma_c_gw(n_level_gw, jquad)
            vec_omega_fit_gw_sign_reorder(jquad) = vec_omega_fit_gw_sign(jquad)
         END DO
      ELSE
         DO jquad = 1, num_fit_points
            Sigma_c_gw_reorder(jquad) = vec_Sigma_c_gw(n_level_gw, num_fit_points - jquad + 1)
            vec_omega_fit_gw_sign_reorder(jquad) = vec_omega_fit_gw_sign(num_fit_points - jquad + 1)
         END DO
      END IF

      !*** evaluate parameters for pade approximation
      ALLOCATE (coeff_pade(nparam_pade))
      ALLOCATE (omega_points_pade(nparam_pade))
      coeff_pade = 0.0_dp
      num_fit_pade = num_fit_points
      IF (PRESENT(num_fit_points_pade)) num_fit_pade = MIN(num_fit_points_pade, num_fit_points)
      CALL get_pade_parameters(Sigma_c_gw_reorder, vec_omega_fit_gw_sign_reorder, &
                               num_fit_pade, nparam_pade, omega_points_pade, coeff_pade)

      !*** Nevanlinna interpolant through all fit points; the Pade approximant above is kept as
      !*** fallback for levels whose samples admit no causal interpolant
      IF (PRESENT(ac_pick)) ac_pick = 0.0_dp
      nev => local_fit
      IF (PRESENT(ac_method)) THEN
         IF (ac_method == gw_ac_nevanlinna) THEN
            IF (PRESENT(window_fit) .AND. .NOT. PRESENT(ac_pick)) THEN
               nev => window_fit
            ELSE
               CALL nevanlinna_create(local_fit, gaussi*vec_omega_fit_gw_sign_reorder(1:num_fit_points), &
                                      Sigma_c_gw_reorder(1:num_fit_points), pick_min=ac_pick)
            END IF
         END IF
      END IF
      IF (PRESENT(ac_used)) ac_used = MERGE(gw_ac_nevanlinna, gw_ac_pade, nev%solvable)

      !*** calculate start_value for iterative cross-searching methods
      IF ((crossing_search == ri_rpa_g0w0_crossing_bisection) .OR. &
          (crossing_search == ri_rpa_g0w0_crossing_newton)) THEN
         energy_val = Eigenval(n_level_gw_ref) - e_fermi
         CALL evaluate_ac_function(nev, energy_val, nparam_pade, omega_points_pade, &
                                   coeff_pade, sigma_c_pade)
         CALL get_z_and_m_value_ac(nev, energy_val, nparam_pade, omega_points_pade, &
                                   coeff_pade, z_value(n_level_gw), m_value(n_level_gw))
         level_energ_GW_start = (Eigenval_scf(n_level_gw_ref) - &
                                 m_value(n_level_gw)*Eigenval(n_level_gw_ref) + &
                                 REAL(sigma_c_pade) + &
                                 vec_Sigma_x_minus_vxc_gw(n_level_gw_ref))* &
                                z_value(n_level_gw)
         IF (PRESENT(qp_start_eigenval)) THEN
            IF (qp_start_eigenval) level_energ_GW_start = Eigenval(n_level_gw_ref)
         END IF

         ! calculate Hedin shift; the last line is for evGW0 and evGW
         hedin_shift = 0.0_dp
         IF (do_hedin_shift) hedin_shift = REAL(sigma_c_pade) + &
                                           vec_Sigma_x_minus_vxc_gw(n_level_gw_ref) &
                                           - Eigenval(n_level_gw_ref) + Eigenval_scf(n_level_gw_ref)
      END IF

      !*** Calculate spectral function
      !***         1   \‾‾                    |Im 𝚺ₘ(ω)|+η
      !*** A(ω) = ---   |    ---------------------------------------------------
      !***         π   /__   [ω - eₘ^DFT - (Re 𝚺ₘ(ω) - vₘ^xc)]² + (|Im 𝚺ₘ(ω)|+η)²

      IF (PRESENT(ndos)) THEN
      IF (ndos /= 0) THEN
         ! Hedin shift not implemented
         CPASSERT(.NOT. do_hedin_shift)
         logger => cp_get_default_logger()
         IF (logger%para_env%is_source()) THEN
            iunit = cp_logger_get_default_unit_nr()
         ELSE
            iunit = -1
         END IF
         DO idos = 1, ndos
            omega_dos = dos_lower_bound + REAL(idos - 1, KIND=dp)*dos_precision
            omega_dos_pade_eval = omega_dos - e_fermi
            CALL evaluate_ac_function(nev, omega_dos_pade_eval, nparam_pade, omega_points_pade, &
                                      coeff_pade, sigma_c_pade)

            IF (n_level_gw_ref >= dos_min .AND. &
                (n_level_gw_ref <= dos_max .OR. dos_max == 0)) THEN
               vec_gw_dos(idos) = vec_gw_dos(idos) + &
                                  (ABS(AIMAG(sigma_c_pade)) + dos_eta) &
                                  /( &
                                  (omega_dos - Eigenval_scf(n_level_gw_ref) - &
                                   (REAL(sigma_c_pade) + vec_Sigma_x_minus_vxc_gw(n_level_gw_ref)) &
                                   )**2 &
                                  + (ABS(AIMAG(sigma_c_pade)) + dos_eta)**2 &
                                  )
            END IF

         END DO
      END IF
      END IF

      !*** perform crossing search
      SELECT CASE (crossing_search)
      CASE (ri_rpa_g0w0_crossing_z_shot)
         ! Hedin shift not implemented
         CPASSERT(.NOT. do_hedin_shift)
         energy_val = Eigenval(n_level_gw_ref) - e_fermi
         CALL evaluate_ac_function(nev, energy_val, nparam_pade, omega_points_pade, &
                                   coeff_pade, sigma_c_pade)
         vec_gw_energ(n_level_gw) = REAL(sigma_c_pade)

         CALL get_z_and_m_value_ac(nev, energy_val, nparam_pade, omega_points_pade, &
                                   coeff_pade, z_value(n_level_gw), m_value(n_level_gw))

      CASE (ri_rpa_g0w0_crossing_bisection)
         CALL get_sigma_c_bisection_pade(vec_gw_energ(n_level_gw), Eigenval_scf(n_level_gw_ref), &
                                         vec_Sigma_x_minus_vxc_gw(n_level_gw_ref), e_fermi, &
                                         nparam_pade, omega_points_pade, coeff_pade, &
                                         level_energ_GW_start, hedin_shift, nev)
         z_value(n_level_gw) = 1.0_dp
         m_value(n_level_gw) = 0.0_dp

      CASE (ri_rpa_g0w0_crossing_newton)
         max_step = 0.0_dp
         IF (PRESENT(qp_newton_max_step)) max_step = qp_newton_max_step
         CALL get_sigma_c_newton(vec_gw_energ(n_level_gw), Eigenval_scf(n_level_gw_ref), &
                                 vec_Sigma_x_minus_vxc_gw(n_level_gw_ref), level_energ_GW_start, &
                                 e_fermi=e_fermi, nparam_pade=nparam_pade, &
                                 omega_points_pade=omega_points_pade, coeff_pade=coeff_pade, hedin_shift=hedin_shift, &
                                 nev=nev, max_step=max_step)
         IF (PRESENT(qp_maxz_radius)) THEN
            IF (qp_maxz_radius > 0.0_dp) THEN
               CALL select_qp_maxz(vec_gw_energ(n_level_gw), multi, found, &
                                   Eigenval_scf(n_level_gw_ref), &
                                   vec_Sigma_x_minus_vxc_gw(n_level_gw_ref), e_fermi, &
                                   nparam_pade, omega_points_pade, coeff_pade, hedin_shift, &
                                   qp_maxz_radius, nev, qp_wide_below, qp_wide_above)
               IF (PRESENT(qp_multi)) qp_multi = multi
               IF (PRESENT(qp_found)) qp_found = found
            END IF
         END IF
         z_value(n_level_gw) = 1.0_dp
         m_value(n_level_gw) = 0.0_dp

      CASE DEFAULT
         CPABORT("Only Z_SHOT, NEWTON, and BISECTION crossing search implemented.")
      END SELECT

      IF (print_self_energy) THEN
         IF (.NOT. PRESENT(ndos)) CPABORT("PRINT_SELF_ENERGY requires a GW_DOS grid")
         IF (ndos < 1) CPABORT("PRINT_SELF_ENERGY requires a positive PRINT/GW_DOS/STEP")
      END IF
      IF (PRESENT(max_level_self_energy) .AND. PRESENT(min_level_self_energy)) THEN
      IF ((print_self_energy .OR. max_level_self_energy > 0) .AND. &
          n_level_gw_ref >= min_level_self_energy .AND. &
          (max_level_self_energy == 0 .OR. n_level_gw_ref <= max_level_self_energy)) THEN
         num_omega = ndos - 1
         ALLOCATE (real_frequency(num_omega + 1), self_energy_re(num_omega + 1), &
                   self_energy_im(num_omega + 1))
         DO i_omega = 0, num_omega
            omega = dos_lower_bound + REAL(i_omega, dp)*dos_precision
            CALL evaluate_ac_function(nev, omega - e_fermi, nparam_pade, omega_points_pade, &
                                      coeff_pade, sigma_c_pade)
            real_frequency(i_omega + 1) = omega*evolt
            self_energy_re(i_omega + 1) = REAL(sigma_c_pade)
            self_energy_im(i_omega + 1) = AIMAG(sigma_c_pade)
         END DO
         omega = 0.0_dp
         IF (PRESENT(dos_eta)) omega = dos_eta
         CALL write_gw_level_self_energy(n_level_gw_ref, count_ev_sc_GW, &
                                         'Analytic continuation (Pade)', &
                                         Eigenval_scf(n_level_gw_ref), &
                                         vec_Sigma_x_minus_vxc_gw(n_level_gw_ref), omega, &
                                         real_frequency, self_energy_re, self_energy_im, .FALSE., &
                                         output_spin, output_kpoint)
         CALL write_pade_fit_diagnostic(n_level_gw_ref, count_ev_sc_GW, &
                                        vec_omega_fit_gw_sign_reorder, Sigma_c_gw_reorder, &
                                        nparam_pade, omega_points_pade, coeff_pade, &
                                        output_spin, output_kpoint)
         DEALLOCATE (real_frequency, self_energy_re, self_energy_im)
      END IF
      END IF

      CALL nevanlinna_release(local_fit)
      DEALLOCATE (vec_omega_fit_gw_sign)
      DEALLOCATE (Sigma_c_gw_reorder)
      DEALLOCATE (vec_omega_fit_gw_sign_reorder)
      DEALLOCATE (coeff_pade, omega_points_pade)

      CALL timestop(handle)

   END SUBROUTINE continuation_pade

! **************************************************************************************************
!> \brief calculate pade parameter recursively as in  Eq. (A2) in J. Low Temp. Phys., Vol. 29,
!>          1977, pp. 179
!> \param y f(x), here: Sigma_c(iomega)
!> \param x the frequency points omega
!> \param num_fit_points ...
!> \param nparam number of pade parameters
!> \param xpoints set of points used in pade approximation, selection of x
!> \param coeff pade coefficients
! **************************************************************************************************
   PURE SUBROUTINE get_pade_parameters(y, x, num_fit_points, nparam, xpoints, coeff)

      COMPLEX(KIND=dp), DIMENSION(:), INTENT(IN)         :: y
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: x
      INTEGER, INTENT(IN)                                :: num_fit_points, nparam
      COMPLEX(KIND=dp), DIMENSION(:), INTENT(INOUT)      :: xpoints, coeff

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: ypoints
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: g_mat
      INTEGER                                            :: idat, iparam, nstep

      nstep = INT(num_fit_points/(nparam - 1))

      ALLOCATE (ypoints(nparam))
      !omega=i0 is in element x(1)
      idat = 1
      DO iparam = 1, nparam - 1
         xpoints(iparam) = gaussi*x(idat)
         ypoints(iparam) = y(idat)
         idat = idat + nstep
      END DO
      xpoints(nparam) = gaussi*x(num_fit_points)
      ypoints(nparam) = y(num_fit_points)

      !*** generate parameters recursively

      ALLOCATE (g_mat(nparam, nparam))
      g_mat(:, 1) = ypoints(:)
      DO iparam = 2, nparam
         DO idat = iparam, nparam
            g_mat(idat, iparam) = (g_mat(iparam - 1, iparam - 1) - g_mat(idat, iparam - 1))/ &
                                  ((xpoints(idat) - xpoints(iparam - 1))*g_mat(idat, iparam - 1))
         END DO
      END DO

      DO iparam = 1, nparam
         coeff(iparam) = g_mat(iparam, iparam)
      END DO

      DEALLOCATE (ypoints)
      DEALLOCATE (g_mat)

   END SUBROUTINE get_pade_parameters

! **************************************************************************************************
!> \brief evaluate pade function for a real value x_val
!> \param x_val real value
!> \param nparam number of pade parameters
!> \param xpoints selection of points of the original complex function, i.e. here of Sigma_c(iomega)
!> \param coeff pade coefficients
!> \param func_val function value
!> \param do_imag_freq ...
! **************************************************************************************************
   PURE SUBROUTINE evaluate_pade_function(x_val, nparam, xpoints, coeff, func_val, do_imag_freq)

      REAL(KIND=dp), INTENT(IN)                          :: x_val
      INTEGER, INTENT(IN)                                :: nparam
      COMPLEX(KIND=dp), DIMENSION(:), INTENT(IN)         :: xpoints, coeff
      COMPLEX(KIND=dp), INTENT(OUT)                      :: func_val
      LOGICAL, INTENT(IN), OPTIONAL                      :: do_imag_freq

      INTEGER                                            :: iparam
      LOGICAL                                            :: my_do_imag_freq

      my_do_imag_freq = .FALSE.
      IF (PRESENT(do_imag_freq)) my_do_imag_freq = do_imag_freq

      func_val = z_one
      DO iparam = nparam, 2, -1
         IF (my_do_imag_freq) THEN
            func_val = z_one + coeff(iparam)*(gaussi*x_val - xpoints(iparam - 1))/func_val
         ELSE
            func_val = z_one + coeff(iparam)*(x_val*z_one - xpoints(iparam - 1))/func_val
         END IF
      END DO

      func_val = coeff(1)/func_val

   END SUBROUTINE evaluate_pade_function

! **************************************************************************************************
!> \brief get the z-value and the m-value (derivative) of the pade function
!> \param x_val real value
!> \param nparam number of pade parameters
!> \param xpoints selection of points of the original complex function, i.e. here of Sigma_c(iomega)
!> \param coeff pade coefficients
!> \param z_value 1/(1-dev)
!> \param m_value derivative
! **************************************************************************************************
   PURE SUBROUTINE get_z_and_m_value_pade(x_val, nparam, xpoints, coeff, z_value, m_value)

      REAL(KIND=dp), INTENT(IN)                          :: x_val
      INTEGER, INTENT(IN)                                :: nparam
      COMPLEX(KIND=dp), DIMENSION(:), INTENT(IN)         :: xpoints, coeff
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: z_value, m_value

      COMPLEX(KIND=dp)                                   :: denominator, dev_denominator, &
                                                            dev_numerator, dev_val, func_val, &
                                                            numerator
      INTEGER                                            :: iparam

      func_val = z_one
      dev_val = z_zero
      DO iparam = nparam, 2, -1
         numerator = coeff(iparam)*(x_val*z_one - xpoints(iparam - 1))
         dev_numerator = coeff(iparam)*z_one
         denominator = func_val
         dev_denominator = dev_val
         dev_val = dev_numerator/denominator - (numerator*dev_denominator)/(denominator**2)
         func_val = z_one + coeff(iparam)*(x_val*z_one - xpoints(iparam - 1))/func_val
      END DO

      dev_val = -1.0_dp*coeff(1)/(func_val**2)*dev_val
      func_val = coeff(1)/func_val

      IF (PRESENT(z_value)) THEN
         z_value = 1.0_dp - REAL(dev_val)
         z_value = 1.0_dp/z_value
      END IF
      IF (PRESENT(m_value)) m_value = REAL(dev_val)

   END SUBROUTINE get_z_and_m_value_pade

! **************************************************************************************************
!> \brief evaluate the continued correlation self-energy: the Nevanlinna interpolant if one was
!>        built, otherwise the Pade approximant
!> \param nev Nevanlinna interpolant (optional)
!> \param x_val real value
!> \param nparam number of pade parameters
!> \param xpoints selection of points of the original complex function, i.e. here of Sigma_c(iomega)
!> \param coeff pade coefficients
!> \param func_val function value
! **************************************************************************************************
   SUBROUTINE evaluate_ac_function(nev, x_val, nparam, xpoints, coeff, func_val)

      TYPE(nevanlinna_type), INTENT(IN), OPTIONAL        :: nev
      REAL(KIND=dp), INTENT(IN)                          :: x_val
      INTEGER, INTENT(IN)                                :: nparam
      COMPLEX(KIND=dp), DIMENSION(:), INTENT(IN)         :: xpoints, coeff
      COMPLEX(KIND=dp), INTENT(OUT)                      :: func_val

      LOGICAL                                            :: use_nevanlinna

      use_nevanlinna = .FALSE.
      IF (PRESENT(nev)) use_nevanlinna = nev%solvable

      IF (use_nevanlinna) THEN
         CALL nevanlinna_evaluate(nev, x_val, func_val)
      ELSE
         CALL evaluate_pade_function(x_val, nparam, xpoints, coeff, func_val)
      END IF

   END SUBROUTINE evaluate_ac_function

! **************************************************************************************************
!> \brief get the z-value and the m-value (derivative) of the continued correlation self-energy:
!>        of the Nevanlinna interpolant (by central differences) if one was built, otherwise of
!>        the Pade approximant
!> \param nev Nevanlinna interpolant (optional)
!> \param x_val real value
!> \param nparam number of pade parameters
!> \param xpoints selection of points of the original complex function, i.e. here of Sigma_c(iomega)
!> \param coeff pade coefficients
!> \param z_value 1/(1-dev)
!> \param m_value derivative
! **************************************************************************************************
   SUBROUTINE get_z_and_m_value_ac(nev, x_val, nparam, xpoints, coeff, z_value, m_value)

      TYPE(nevanlinna_type), INTENT(IN), OPTIONAL        :: nev
      REAL(KIND=dp), INTENT(IN)                          :: x_val
      INTEGER, INTENT(IN)                                :: nparam
      COMPLEX(KIND=dp), DIMENSION(:), INTENT(IN)         :: xpoints, coeff
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: z_value, m_value

      REAL(KIND=dp), PARAMETER                           :: min_step = 1.0E-2_dp, &
                                                            rel_step = 1.0E-4_dp

      COMPLEX(KIND=dp)                                   :: f_minus, f_plus
      LOGICAL                                            :: use_nevanlinna
      REAL(KIND=dp)                                      :: dev, step

      use_nevanlinna = .FALSE.
      IF (PRESENT(nev)) use_nevanlinna = nev%solvable

      IF (use_nevanlinna) THEN
         step = rel_step*MAX(ABS(x_val), min_step)
         CALL nevanlinna_evaluate(nev, x_val + step, f_plus)
         CALL nevanlinna_evaluate(nev, x_val - step, f_minus)
         dev = REAL(f_plus - f_minus, KIND=dp)/(2.0_dp*step)
         IF (PRESENT(z_value)) z_value = 1.0_dp/(1.0_dp - dev)
         IF (PRESENT(m_value)) m_value = dev
      ELSE
         CALL get_z_and_m_value_pade(x_val, nparam, xpoints, coeff, z_value, m_value)
      END IF

   END SUBROUTINE get_z_and_m_value_ac

! **************************************************************************************************
!> \brief crossing search using the bisection method to find the quasiparticle energy
!> \param gw_energ real Sigma_c
!> \param Eigenval_scf Eigenvalue from the SCF
!> \param Sigma_x_minus_vxc_gw ...
!> \param e_fermi fermi level
!> \param nparam_pade number of pade parameters
!> \param omega_points_pade selection of frequency points of Sigma_c(iomega)
!> \param coeff_pade pade coefficients
!> \param start_val start value for the quasiparticle iteration
!> \param hedin_shift ...
!> \param nev Nevanlinna interpolant, used instead of the Pade approximant if it exists
! **************************************************************************************************
   SUBROUTINE get_sigma_c_bisection_pade(gw_energ, Eigenval_scf, Sigma_x_minus_vxc_gw, e_fermi, &
                                         nparam_pade, omega_points_pade, coeff_pade, start_val, &
                                         hedin_shift, nev)

      REAL(KIND=dp), INTENT(OUT)                         :: gw_energ
      REAL(KIND=dp), INTENT(IN)                          :: Eigenval_scf, Sigma_x_minus_vxc_gw, &
                                                            e_fermi
      INTEGER, INTENT(IN)                                :: nparam_pade
      COMPLEX(KIND=dp), DIMENSION(:), INTENT(IN)         :: omega_points_pade, coeff_pade
      REAL(KIND=dp), INTENT(IN)                          :: start_val, hedin_shift
      TYPE(nevanlinna_type), INTENT(IN), OPTIONAL        :: nev

      CHARACTER(LEN=*), PARAMETER :: routineN = 'get_sigma_c_bisection_pade'

      COMPLEX(KIND=dp)                                   :: sigma_c
      INTEGER                                            :: handle, icount
      REAL(KIND=dp)                                      :: delta, energy_val, qp_energy, &
                                                            qp_energy_old, threshold

      CALL timeset(routineN, handle)

      threshold = 1.0E-7_dp

      qp_energy = start_val
      qp_energy_old = start_val
      delta = 1.0E-3_dp

      icount = 0
      DO WHILE (ABS(delta) > threshold)
         icount = icount + 1
         qp_energy = qp_energy_old + 0.5_dp*delta
         qp_energy_old = qp_energy
         energy_val = qp_energy - e_fermi - hedin_shift
         CALL evaluate_ac_function(nev, energy_val, nparam_pade, omega_points_pade, &
                                   coeff_pade, sigma_c)
         qp_energy = Eigenval_scf + REAL(sigma_c) + Sigma_x_minus_vxc_gw
         delta = qp_energy - qp_energy_old
         ! Self-consistent quasi-particle solution has not been found
         IF (icount > 500) EXIT
      END DO

      gw_energ = REAL(sigma_c)

      CALL timestop(handle)

   END SUBROUTINE get_sigma_c_bisection_pade

! **************************************************************************************************
!> \brief Shared Newton crossing search with the original Pade stopping and return rules.
!> Continue while |E_new-E_old| > 1e-7 Ha; return the last self-energy after the counter exceeds 500.
!> \param gw_energ Real correlation self-energy from the last evaluation.
!> \param Eigenval_scf SCF orbital energy.
!> \param Sigma_x_minus_vxc_gw Static exchange correction.
!> \param start_val Initial quasiparticle energy.
!> \param e_fermi Fermi energy for the Pade frequency reference.
!> \param nparam_pade Number of Pade coefficients.
!> \param omega_points_pade Pade frequency points.
!> \param coeff_pade Pade coefficients.
!> \param hedin_shift Pade self-energy frequency shift.
!> \param modes Exact RPA modes; present only for direct self-energy evaluation.
!> \param eigenval SCF orbital energies for exact RPA.
!> \param homo Number of occupied orbitals for exact RPA.
!> \param eta Exact RPA self-energy broadening.
!> \param para_env Parallel environment for the exact RPA mode sum.
!> \param nev Nevanlinna interpolant, used instead of the Pade approximant if it exists
!> \param max_step if present and > 0, the Newton step is limited to this length
! **************************************************************************************************
   SUBROUTINE get_sigma_c_newton(gw_energ, Eigenval_scf, Sigma_x_minus_vxc_gw, start_val, &
                                 e_fermi, nparam_pade, omega_points_pade, coeff_pade, hedin_shift, &
                                 modes, eigenval, homo, eta, para_env, nev, max_step)
      REAL(KIND=dp), INTENT(OUT)                         :: gw_energ
      REAL(KIND=dp), INTENT(IN)                          :: Eigenval_scf, Sigma_x_minus_vxc_gw, &
                                                            start_val
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: e_fermi
      INTEGER, INTENT(IN), OPTIONAL                      :: nparam_pade
      COMPLEX(KIND=dp), DIMENSION(:), INTENT(IN), &
         OPTIONAL                                        :: omega_points_pade, coeff_pade
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: hedin_shift
      TYPE(exact_rpa_modes_type), INTENT(IN), OPTIONAL   :: modes
      REAL(KIND=dp), DIMENSION(:), INTENT(IN), OPTIONAL  :: eigenval
      INTEGER, INTENT(IN), OPTIONAL                      :: homo
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: eta
      TYPE(mp_para_env_type), OPTIONAL, POINTER          :: para_env
      TYPE(nevanlinna_type), INTENT(IN), OPTIONAL        :: nev
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: max_step

      CHARACTER(LEN=*), PARAMETER :: routineN = 'get_sigma_c_newton'
      INTEGER, PARAMETER                                 :: max_qp_iterations = 500
      REAL(KIND=dp), PARAMETER :: qp_energy_tolerance = 1.0e-7_dp

      COMPLEX(KIND=dp)                                   :: sigma(1)
      INTEGER                                            :: handle, icount
      LOGICAL                                            :: limit_step
      REAL(KIND=dp)                                      :: delta, derivative, energy_val, &
                                                            qp_energy, qp_energy_old, slope(1), &
                                                            step

      CALL timeset(routineN, handle)

      limit_step = .FALSE.
      IF (PRESENT(max_step)) limit_step = (max_step > 0.0_dp)

      qp_energy = start_val
      qp_energy_old = start_val
      delta = 1.0E-3_dp

      icount = 0
      DO WHILE (ABS(delta) > qp_energy_tolerance)
         icount = icount + 1
         IF (PRESENT(modes)) THEN
            CALL evaluate_exact_rpa(modes, eigenval, homo, eta, [qp_energy], para_env, sigma, slope)
            derivative = slope(1)
         ELSE
            energy_val = qp_energy - e_fermi - hedin_shift
            CALL evaluate_ac_function(nev, energy_val, nparam_pade, omega_points_pade, coeff_pade, sigma(1))
            CALL get_z_and_m_value_ac(nev, energy_val, nparam_pade, omega_points_pade, coeff_pade, m_value=derivative)
         END IF
         qp_energy_old = qp_energy
         IF (limit_step) THEN
            step = -(Eigenval_scf + Sigma_x_minus_vxc_gw + REAL(sigma(1)) - qp_energy)/(derivative - 1.0_dp)
            qp_energy = qp_energy + SIGN(MIN(ABS(step), max_step), step)
         ELSE
            qp_energy = qp_energy - (Eigenval_scf + Sigma_x_minus_vxc_gw + REAL(sigma(1)) - qp_energy)/ &
                        (derivative - 1.0_dp)
         END IF
         delta = qp_energy - qp_energy_old
         IF (icount > max_qp_iterations) EXIT
      END DO

      gw_energ = REAL(sigma(1))

      CALL timestop(handle)

   END SUBROUTINE get_sigma_c_newton

! **************************************************************************************************
!> \brief among the quasiparticle solutions within a radius of the Newton solution, select the one
!>        of largest weight Z; the solutions are bracketed on a fine energy grid and refined by
!>        bisection. Optionally, a wider window is scanned on a coarser grid for a solution of
!>        larger weight Z, which the Newton search did not reach; the level is then marked as
!>        multi-solution, while the selected solution stays the one near the Newton solution.
!> \param gw_energ on input Sigma_c at the Newton solution, on output Sigma_c at the selected one
!> \param qp_multi a second solution within the radius carries more than a quarter of the weight,
!>        or a solution of larger weight exists in the wide window
!> \param qp_found a solution exists within the radius; if not, gw_energ is left unchanged
!> \param Eigenval_scf DFT eigenvalue
!> \param Sigma_x_minus_vxc_gw Sigma_x - v_xc
!> \param e_fermi Fermi level
!> \param nparam_pade number of Pade parameters
!> \param omega_points_pade imaginary frequencies of the Pade approximant
!> \param coeff_pade Pade coefficients
!> \param hedin_shift ...
!> \param radius search radius around the Newton solution (Hartree)
!> \param nev Nevanlinna interpolant, used instead of the Pade approximant if it exists
!> \param wide_below if present and > 0, the wide window starts wide_below below the smaller of
!>        the DFT eigenvalue and the Newton solution (Hartree)
!> \param wide_above if present and > 0, the wide window ends wide_above above the larger of the
!>        DFT eigenvalue and the Newton solution (Hartree)
! **************************************************************************************************
   SUBROUTINE select_qp_maxz(gw_energ, qp_multi, qp_found, Eigenval_scf, Sigma_x_minus_vxc_gw, &
                             e_fermi, &
                             nparam_pade, omega_points_pade, coeff_pade, hedin_shift, radius, nev, &
                             wide_below, wide_above)

      REAL(KIND=dp), INTENT(INOUT)                       :: gw_energ
      LOGICAL, INTENT(OUT)                               :: qp_multi, qp_found
      REAL(KIND=dp), INTENT(IN)                          :: Eigenval_scf, Sigma_x_minus_vxc_gw, &
                                                            e_fermi
      INTEGER, INTENT(IN)                                :: nparam_pade
      COMPLEX(KIND=dp), DIMENSION(:), INTENT(IN)         :: omega_points_pade, coeff_pade
      REAL(KIND=dp), INTENT(IN)                          :: hedin_shift, radius
      TYPE(nevanlinna_type), INTENT(IN)                  :: nev
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: wide_below, wide_above

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'select_qp_maxz'
      INTEGER, PARAMETER                                 :: n_bisection = 60
      REAL(KIND=dp), PARAMETER :: grid_step = 0.002_dp/evolt, max_residual = 1.0E-6_dp, &
                                  multi_ratio = 0.25_dp, sign_tol = SQRT(EPSILON(1.0_dp)), &
                                  wide_step = 0.01_dp/evolt, z_max = 1.05_dp, z_min = 0.02_dp

      COMPLEX(KIND=dp)                                   :: sigma_c
      INTEGER                                            :: handle, i, i_best, j, n_grid, n_root
      LOGICAL                                            :: found
      REAL(KIND=dp)                                      :: e_newton, e_ref, e_root, my_wide_above, &
                                                            my_wide_below, z_root
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: grid_e, grid_f, root_e, root_z

      CALL timeset(routineN, handle)

      qp_multi = .FALSE.
      e_ref = Eigenval_scf + Sigma_x_minus_vxc_gw
      e_newton = e_ref + gw_energ
      n_grid = NINT(2.0_dp*radius/grid_step) + 1
      ALLOCATE (grid_e(n_grid), grid_f(n_grid), root_e(n_grid), root_z(n_grid))
      DO i = 1, n_grid
         grid_e(i) = e_newton - radius + REAL(i - 1, KIND=dp)*grid_step
      END DO
      CALL residual_on_grid(grid_e, grid_f)

      ! bracket all sign changes of the residual e_DFT + Sigma_x - v_xc + Re Sigma_c(e) - e
      n_root = 0
      DO i = 1, n_grid - 1
         CALL refine_root(grid_e(i), grid_e(i + 1), grid_f(i), grid_f(i + 1), found, e_root, z_root)
         IF (.NOT. found) CYCLE
         n_root = n_root + 1
         root_e(n_root) = e_root
         root_z(n_root) = z_root
      END DO

      qp_found = (n_root > 0)
      IF (n_root > 0) THEN
         i_best = MAXLOC(root_z(1:n_root), 1)
         CALL evaluate_ac_function(nev, root_e(i_best) - e_fermi - hedin_shift, nparam_pade, &
                                   omega_points_pade, coeff_pade, sigma_c)
         gw_energ = REAL(sigma_c)
         DO j = 1, n_root
            IF (j == i_best) CYCLE
            IF (ABS(root_e(j) - root_e(i_best)) < radius .AND. &
                root_z(j) > multi_ratio*root_z(i_best)) THEN
               qp_multi = .TRUE.
               EXIT
            END IF
         END DO

         my_wide_below = 0.0_dp
         my_wide_above = 0.0_dp
         IF (PRESENT(wide_below)) my_wide_below = wide_below
         IF (PRESENT(wide_above)) my_wide_above = wide_above
         IF (.NOT. qp_multi .AND. (my_wide_below > 0.0_dp .OR. my_wide_above > 0.0_dp)) THEN
            qp_multi = larger_z_in_wide_window(MIN(Eigenval_scf, e_newton) - my_wide_below, &
                                               MAX(Eigenval_scf, e_newton) + my_wide_above, &
                                               root_z(i_best))
         END IF
      END IF

      DEALLOCATE (grid_e, grid_f, root_e, root_z)

      CALL timestop(handle)

   CONTAINS

! **************************************************************************************************
!> \brief residual of the quasiparticle equation
!> \param e quasiparticle energy
!> \return e_DFT + Sigma_x - v_xc + Re Sigma_c(e) - e
! **************************************************************************************************
      FUNCTION qp_residual(e) RESULT(res)
         REAL(KIND=dp), INTENT(IN)                          :: e
         REAL(KIND=dp)                                      :: res

         COMPLEX(KIND=dp)                                   :: sig

         CALL evaluate_ac_function(nev, e - e_fermi - hedin_shift, nparam_pade, omega_points_pade, &
                                   coeff_pade, sig)
         res = e_ref + REAL(sig) - e

      END FUNCTION qp_residual

! **************************************************************************************************
!> \brief residual of the quasiparticle equation on an energy grid
!> \param ge energies
!> \param gf residuals
! **************************************************************************************************
      SUBROUTINE residual_on_grid(ge, gf)
         REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: ge
         REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: gf

         INTEGER                                            :: k

         IF (nev%solvable) THEN
            CALL nevanlinna_evaluate_real_grid(nev, ge - e_fermi - hedin_shift, gf)
            gf(:) = e_ref + gf - ge
            ! At a grid point close to a zero, use the scalar residual to decide its sign.
            DO k = 1, SIZE(ge)
               IF (ABS(gf(k)) <= sign_tol*MAX(1.0_dp, ABS(ge(k)), ABS(e_ref))) THEN
                  gf(k) = qp_residual(ge(k))
               END IF
            END DO
         ELSE
            DO k = 1, SIZE(ge)
               gf(k) = qp_residual(ge(k))
            END DO
         END IF

      END SUBROUTINE residual_on_grid

! **************************************************************************************************
!> \brief refine a sign change of the residual between two grid points by bisection
!> \param e_lo lower grid point
!> \param e_hi upper grid point
!> \param f_lo residual at e_lo
!> \param f_hi residual at e_hi
!> \param found a solution with z_min < Z <= z_max lies between the grid points
!> \param e_sol the solution
!> \param z_sol its weight Z
! **************************************************************************************************
      SUBROUTINE refine_root(e_lo, e_hi, f_lo, f_hi, found, e_sol, z_sol)
         REAL(KIND=dp), INTENT(IN)                          :: e_lo, e_hi, f_lo, f_hi
         LOGICAL, INTENT(OUT)                               :: found
         REAL(KIND=dp), INTENT(OUT)                         :: e_sol, z_sol

         INTEGER                                            :: it
         REAL(KIND=dp)                                      :: e_a, e_b, e_mid, m_val, sign_a

         found = .FALSE.
         e_sol = 0.0_dp
         z_sol = 0.0_dp
         IF (.NOT. (f_lo == f_lo .AND. f_hi == f_hi)) RETURN
         sign_a = SIGN(1.0_dp, f_lo)
         IF (sign_a == SIGN(1.0_dp, f_hi)) RETURN
         e_a = e_lo
         e_b = e_hi
         DO it = 1, n_bisection
            e_mid = 0.5_dp*(e_a + e_b)
            IF (e_mid == e_a .OR. e_mid == e_b) EXIT
            IF (SIGN(1.0_dp, qp_residual(e_mid)) == sign_a) THEN
               e_a = e_mid
            ELSE
               e_b = e_mid
            END IF
         END DO
         e_mid = 0.5_dp*(e_a + e_b)
         ! skip poles of Re Sigma_c, where the residual changes sign without a root
         IF (ABS(qp_residual(e_mid)) > max_residual) RETURN
         CALL get_z_and_m_value_ac(nev, e_mid - e_fermi - hedin_shift, nparam_pade, &
                                   omega_points_pade, coeff_pade, m_value=m_val)
         IF (ABS(1.0_dp - m_val) < 1.0E-12_dp) RETURN
         z_sol = 1.0_dp/(1.0_dp - m_val)
         IF (z_sol <= z_min .OR. z_sol > z_max) RETURN
         e_sol = e_mid
         found = .TRUE.

      END SUBROUTINE refine_root

! **************************************************************************************************
!> \brief whether a solution of larger weight than z_best exists in [e_lo, e_hi] outside the
!>        radius around the Newton solution
!> \param e_lo lower end of the wide window
!> \param e_hi upper end of the wide window
!> \param z_best weight Z of the selected solution
!> \return a solution of larger weight exists
! **************************************************************************************************
      FUNCTION larger_z_in_wide_window(e_lo, e_hi, z_best) RESULT(larger)
         REAL(KIND=dp), INTENT(IN)                          :: e_lo, e_hi, z_best
         LOGICAL                                            :: larger

         INTEGER                                            :: k, n_wide
         LOGICAL                                            :: found_w
         REAL(KIND=dp)                                      :: e_w, z_w
         REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: wide_e, wide_f

         larger = .FALSE.
         n_wide = INT((e_hi - e_lo)/wide_step) + 2
         ALLOCATE (wide_e(n_wide), wide_f(n_wide))
         DO k = 1, n_wide
            wide_e(k) = e_lo + REAL(k - 1, KIND=dp)*wide_step
         END DO
         CALL residual_on_grid(wide_e, wide_f)
         DO k = 1, n_wide - 1
            IF (ABS(0.5_dp*(wide_e(k) + wide_e(k + 1)) - e_newton) < radius) CYCLE
            CALL refine_root(wide_e(k), wide_e(k + 1), wide_f(k), wide_f(k + 1), found_w, e_w, z_w)
            IF (found_w .AND. z_w > z_best) THEN
               larger = .TRUE.
               EXIT
            END IF
         END DO
         DEALLOCATE (wide_e, wide_f)

      END FUNCTION larger_z_in_wide_window

   END SUBROUTINE select_qp_maxz

! **************************************************************************************************
!> \brief Prints the GW stuff to the output and optinally to an external file.
!>        Also updates the eigenvalues for eigenvalue-self-consistent GW
!> \param vec_gw_energ ...
!> \param z_value ...
!> \param m_value ...
!> \param vec_Sigma_x_minus_vxc_gw ...
!> \param Eigenval ...
!> \param Eigenval_last ...
!> \param Eigenval_scf ...
!> \param gw_corr_lev_occ ...
!> \param gw_corr_lev_virt ...
!> \param gw_corr_lev_tot ...
!> \param crossing_search ...
!> \param homo ...
!> \param unit_nr ...
!> \param count_ev_sc_GW ...
!> \param count_sc_GW0 ...
!> \param ikp ...
!> \param nkp_self_energy ...
!> \param kpoints ...
!> \param ispin requested spin-state (1 for alpha, 2 for beta, else closed-shell)
!> \param E_VBM_GW ...
!> \param E_CBM_GW ...
!> \param E_VBM_SCF ...
!> \param E_CBM_SCF ...
! **************************************************************************************************
   SUBROUTINE print_and_update_for_ev_sc(vec_gw_energ, &
                                         z_value, m_value, vec_Sigma_x_minus_vxc_gw, Eigenval, &
                                         Eigenval_last, Eigenval_scf, &
                                         gw_corr_lev_occ, gw_corr_lev_virt, gw_corr_lev_tot, &
                                         crossing_search, homo, unit_nr, count_ev_sc_GW, count_sc_GW0, &
                                         ikp, nkp_self_energy, kpoints, ispin, E_VBM_GW, E_CBM_GW, &
                                         E_VBM_SCF, E_CBM_SCF)

      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: vec_gw_energ, z_value, m_value
      REAL(KIND=dp), DIMENSION(:), INTENT(INOUT)         :: vec_Sigma_x_minus_vxc_gw, Eigenval, &
                                                            Eigenval_last, Eigenval_scf
      INTEGER, INTENT(IN) :: gw_corr_lev_occ, gw_corr_lev_virt, gw_corr_lev_tot, crossing_search, &
                             homo, unit_nr, count_ev_sc_GW, count_sc_GW0, ikp, nkp_self_energy
      TYPE(kpoint_type), INTENT(IN), POINTER             :: kpoints
      INTEGER, INTENT(IN)                                :: ispin
      REAL(KIND=dp), INTENT(INOUT), OPTIONAL             :: E_VBM_GW, E_CBM_GW, E_VBM_SCF, E_CBM_SCF

      CHARACTER(LEN=*), PARAMETER :: routineN = 'print_and_update_for_ev_sc'

      CHARACTER(4)                                       :: occ_virt
      INTEGER                                            :: handle, n_level_gw, n_level_gw_ref
      LOGICAL                                            :: do_alpha, do_beta, do_closed_shell, &
                                                            do_kpoints, is_energy_okay
      REAL(KIND=dp)                                      :: E_GAP_GW, E_HOMO_GW, E_HOMO_SCF, &
                                                            E_LUMO_GW, E_LUMO_SCF, new_energy

      CALL timeset(routineN, handle)

      do_alpha = (ispin == 1)
      do_beta = (ispin == 2)
      do_closed_shell = .NOT. (do_alpha .OR. do_beta)
      do_kpoints = (nkp_self_energy > 1)

      Eigenval_last(:) = Eigenval(:)

      IF (unit_nr > 0) THEN

         IF (count_ev_sc_GW == 1 .AND. count_sc_GW0 == 1 .AND. ikp == 1) THEN

            WRITE (unit_nr, *) ' '

            IF (do_alpha .OR. do_closed_shell) THEN
               WRITE (unit_nr, *) ' '
               WRITE (unit_nr, '(T3,A)') '******************************************************************************'
               WRITE (unit_nr, '(T3,A)') '**                                                                          **'
               WRITE (unit_nr, '(T3,A)') '**                        GW QUASIPARTICLE ENERGIES                         **'
               WRITE (unit_nr, '(T3,A)') '**                                                                          **'
               WRITE (unit_nr, '(T3,A)') '******************************************************************************'
               WRITE (unit_nr, '(T3,A)') ' '
               WRITE (unit_nr, '(T3,A)') ' '
               WRITE (unit_nr, '(T3,A)') 'The GW quasiparticle energies are calculated according to: '

               IF (crossing_search == ri_rpa_g0w0_crossing_z_shot) THEN
                  WRITE (unit_nr, '(T3,A)') 'E_GW = E_SCF + Z * ( Sigc(E_SCF) + Sigx - vxc )'
               ELSE
                  WRITE (unit_nr, '(T3,A)') ' '
                  WRITE (unit_nr, '(T3,A)') '                    E_GW = E_SCF + Sigc(E_GW) + Sigx - vxc '
                  WRITE (unit_nr, '(T3,A)') ' '
                  WRITE (unit_nr, '(T3,A)') 'Upper equation is solved self-consistently for E_GW, see Eq. (12) in J. Phys.'
                  WRITE (unit_nr, '(T3,A)') 'Chem. Lett. 9, 306 (2018), doi: 10.1021/acs.jpclett.7b02740'
               END IF
               WRITE (unit_nr, *) ' '
               WRITE (unit_nr, *) ' '
               WRITE (unit_nr, '(T3,A)') '------------'
               WRITE (unit_nr, '(T3,A)') 'G0W0 results'
               WRITE (unit_nr, '(T3,A)') '------------'

            END IF

            IF (.NOT. do_kpoints) THEN
               IF (do_alpha) THEN
                  WRITE (unit_nr, *) ' '
                  WRITE (unit_nr, '(T3,A)') '---------------------------------------'
                  WRITE (unit_nr, '(T3,A)') 'GW quasiparticle energies of alpha spins'
                  WRITE (unit_nr, '(T3,A)') '----------------------------------------'
               ELSE IF (do_beta) THEN
                  WRITE (unit_nr, *) ' '
                  WRITE (unit_nr, '(T3,A)') '---------------------------------------'
                  WRITE (unit_nr, '(T3,A)') 'GW quasiparticle energies of beta spins'
                  WRITE (unit_nr, '(T3,A)') '---------------------------------------'
               END IF
            END IF

         END IF

         IF (count_ev_sc_GW > 1) THEN
            WRITE (unit_nr, *) ' '
            WRITE (unit_nr, '(T3,A)') '---------------------------------------'
            WRITE (unit_nr, '(T3,A,I4)') 'Eigenvalue-selfconsistency cycle: ', count_ev_sc_GW
            WRITE (unit_nr, '(T3,A)') '---------------------------------------'
         END IF

         IF (count_sc_GW0 > 1) THEN
            WRITE (unit_nr, '(T3,A)') '----------------------------------'
            WRITE (unit_nr, '(T3,A,I4)') 'scGW0 selfconsistency cycle: ', count_sc_GW0
            WRITE (unit_nr, '(T3,A)') '----------------------------------'
         END IF

         IF (do_kpoints) THEN
            WRITE (unit_nr, *) ' '
            WRITE (unit_nr, '(T3,A7,I3,A3,I3,A8,3F7.3,A12,3F7.3)') 'Kpoint ', ikp, '  /', nkp_self_energy, &
               '   xkp =', kpoints%xkp(1, ikp), kpoints%xkp(2, ikp), kpoints%xkp(3, ikp), &
               '  and  xkp =', -kpoints%xkp(1, ikp), -kpoints%xkp(2, ikp), -kpoints%xkp(3, ikp)
            WRITE (unit_nr, '(T3,A72)') '(Relative Brillouin zone size: [-0.5, 0.5] x [-0.5, 0.5] x [-0.5, 0.5])'
            WRITE (unit_nr, *) ' '
            IF (do_alpha) THEN
               WRITE (unit_nr, '(T3,A)') 'GW quasiparticle energies of alpha spins:'
            ELSE IF (do_beta) THEN
               WRITE (unit_nr, '(T3,A)') 'GW quasiparticle energies of beta spins:'
            END IF
         END IF

      END IF

      DO n_level_gw = 1, gw_corr_lev_tot

         n_level_gw_ref = n_level_gw + homo - gw_corr_lev_occ

         new_energy = (Eigenval_scf(n_level_gw_ref) - &
                       m_value(n_level_gw)*Eigenval(n_level_gw_ref) + &
                       vec_gw_energ(n_level_gw) + &
                       vec_Sigma_x_minus_vxc_gw(n_level_gw_ref))* &
                      z_value(n_level_gw)

         is_energy_okay = .TRUE.

         IF (n_level_gw_ref > homo .AND. new_energy < Eigenval(homo)) THEN
            is_energy_okay = .FALSE.
         END IF

         IF (is_energy_okay) THEN
            Eigenval(n_level_gw_ref) = new_energy
         END IF

      END DO

      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T3,A)') ' '
         IF (crossing_search == ri_rpa_g0w0_crossing_z_shot) THEN
            WRITE (unit_nr, '(T13,2A)') 'MO    E_SCF (eV)    Sigc (eV)   Sigx-vxc (eV)    Z         E_GW (eV)'
         ELSE
            WRITE (unit_nr, '(T3,2A)') 'Molecular orbital   E_SCF (eV)       Sigc (eV)   Sigx-vxc (eV)       E_GW (eV)'
         END IF
      END IF

      DO n_level_gw = 1, gw_corr_lev_tot
         n_level_gw_ref = n_level_gw + homo - gw_corr_lev_occ
         IF (n_level_gw <= gw_corr_lev_occ) THEN
            occ_virt = 'occ'
         ELSE
            occ_virt = 'vir'
         END IF

         IF (unit_nr > 0) THEN
            IF (crossing_search == ri_rpa_g0w0_crossing_z_shot) THEN
               WRITE (unit_nr, '(T3,I4,3A,5F13.4)') &
                  n_level_gw_ref, ' ( ', occ_virt, ') ', &
                  Eigenval_last(n_level_gw_ref)*evolt, &
                  vec_gw_energ(n_level_gw)*evolt, &
                  vec_Sigma_x_minus_vxc_gw(n_level_gw_ref)*evolt, &
                  z_value(n_level_gw), &
                  Eigenval(n_level_gw_ref)*evolt
            ELSE
               WRITE (unit_nr, '(T3,I4,3A,4F16.4)') &
                  n_level_gw_ref, ' ( ', occ_virt, ')  ', &
                  Eigenval_last(n_level_gw_ref)*evolt, &
                  vec_gw_energ(n_level_gw)*evolt, &
                  vec_Sigma_x_minus_vxc_gw(n_level_gw_ref)*evolt, &
                  Eigenval(n_level_gw_ref)*evolt
            END IF
         END IF
      END DO

      E_HOMO_SCF = MAXVAL(Eigenval_last(homo - gw_corr_lev_occ + 1:homo))
      E_LUMO_SCF = MINVAL(Eigenval_last(homo + 1:homo + gw_corr_lev_virt))

      E_HOMO_GW = MAXVAL(Eigenval(homo - gw_corr_lev_occ + 1:homo))
      E_LUMO_GW = MINVAL(Eigenval(homo + 1:homo + gw_corr_lev_virt))
      E_GAP_GW = E_LUMO_GW - E_HOMO_GW

      IF (PRESENT(E_VBM_SCF) .AND. PRESENT(E_CBM_SCF) .AND. &
          PRESENT(E_VBM_GW) .AND. PRESENT(E_CBM_GW)) THEN
         IF (E_HOMO_SCF > E_VBM_SCF) E_VBM_SCF = E_HOMO_SCF
         IF (E_LUMO_SCF < E_CBM_SCF) E_CBM_SCF = E_LUMO_SCF
         IF (E_HOMO_GW > E_VBM_GW) E_VBM_GW = E_HOMO_GW
         IF (E_LUMO_GW < E_CBM_GW) E_CBM_GW = E_LUMO_GW
      END IF

      IF (unit_nr > 0) THEN

         IF (do_kpoints) THEN
            IF (do_closed_shell) THEN
               WRITE (unit_nr, '(T3,A)') ' '
               WRITE (unit_nr, '(T3,A,F42.4)') 'GW direct gap at current kpoint (eV)', E_GAP_GW*evolt
            ELSE IF (do_alpha) THEN
               WRITE (unit_nr, '(T3,A)') ' '
               WRITE (unit_nr, '(T3,A,F36.4)') 'Alpha GW direct gap at current kpoint (eV)', &
                  E_GAP_GW*evolt
            ELSE IF (do_beta) THEN
               WRITE (unit_nr, '(T3,A)') ' '
               WRITE (unit_nr, '(T3,A,F37.4)') 'Beta GW direct gap at current kpoint (eV)', &
                  E_GAP_GW*evolt
            END IF
         ELSE
            IF (do_closed_shell) THEN
               WRITE (unit_nr, '(T3,A)') ' '
               IF (count_ev_sc_GW > 1) THEN
                  WRITE (unit_nr, '(T3,A,I3,A,F39.4)') 'HOMO-LUMO gap in evGW iteration', &
                     count_ev_sc_GW, ' (eV)', E_GAP_GW*evolt
               ELSE IF (count_sc_GW0 > 1) THEN
                  WRITE (unit_nr, '(T3,A,I3,A,F38.4)') 'HOMO-LUMO gap in evGW0 iteration', &
                     count_sc_GW0, ' (eV)', E_GAP_GW*evolt
               ELSE
                  WRITE (unit_nr, '(T3,A,F55.4)') 'G0W0 HOMO-LUMO gap (eV)', E_GAP_GW*evolt
               END IF
            ELSE IF (do_alpha) THEN
               WRITE (unit_nr, '(T3,A)') ' '
               WRITE (unit_nr, '(T3,A,F51.4)') 'Alpha GW HOMO-LUMO gap (eV)', E_GAP_GW*evolt
            ELSE IF (do_beta) THEN
               WRITE (unit_nr, '(T3,A)') ' '
               WRITE (unit_nr, '(T3,A,F52.4)') 'Beta GW HOMO-LUMO gap (eV)', E_GAP_GW*evolt
            END IF
         END IF
      END IF

      IF (unit_nr > 0) THEN
         WRITE (unit_nr, *) ' '
         WRITE (unit_nr, '(T3,A)') '------------------------------------------------------------------------------'
      END IF

      CALL timestop(handle)

   END SUBROUTINE print_and_update_for_ev_sc

! **************************************************************************************************
!> \brief ...
!> \param Eigenval ...
!> \param Eigenval_last ...
!> \param gw_corr_lev_occ ...
!> \param gw_corr_lev_virt ...
!> \param homo ...
!> \param nmo ...
! **************************************************************************************************
   PURE SUBROUTINE shift_unshifted_levels(Eigenval, Eigenval_last, gw_corr_lev_occ, gw_corr_lev_virt, &
                                          homo, nmo)

      REAL(KIND=dp), DIMENSION(:), INTENT(INOUT)         :: Eigenval, Eigenval_last
      INTEGER, INTENT(IN)                                :: gw_corr_lev_occ, gw_corr_lev_virt, homo, &
                                                            nmo

      INTEGER                                            :: n_level_gw, n_level_gw_ref
      REAL(KIND=dp)                                      :: eigen_diff

      ! for eigenvalue self-consistent GW, all eigenvalues have to be corrected
      ! 1) the occupied; check if there are occupied MOs not being corrected by GW
      IF (gw_corr_lev_occ < homo .AND. gw_corr_lev_occ > 0) THEN

         ! calculate average GW correction for occupied orbitals
         eigen_diff = 0.0_dp

         DO n_level_gw = 1, gw_corr_lev_occ
            n_level_gw_ref = n_level_gw + homo - gw_corr_lev_occ
            eigen_diff = eigen_diff + Eigenval(n_level_gw_ref) - Eigenval_last(n_level_gw_ref)
         END DO
         eigen_diff = eigen_diff/gw_corr_lev_occ

         ! correct the eigenvalues of the occupied orbitals which have not been corrected by GW
         DO n_level_gw = 1, homo - gw_corr_lev_occ
            Eigenval(n_level_gw) = Eigenval(n_level_gw) + eigen_diff
         END DO

      END IF

      ! 2) the virtual: check if there are virtual orbitals not being corrected by GW
      IF (gw_corr_lev_virt < nmo - homo .AND. gw_corr_lev_virt > 0) THEN

         ! calculate average GW correction for virtual orbitals
         eigen_diff = 0.0_dp
         DO n_level_gw = 1, gw_corr_lev_virt
            n_level_gw_ref = n_level_gw + homo
            eigen_diff = eigen_diff + Eigenval(n_level_gw_ref) - Eigenval_last(n_level_gw_ref)
         END DO
         eigen_diff = eigen_diff/gw_corr_lev_virt

         ! correct the eigenvalues of the virtual orbitals which have not been corrected by GW
         DO n_level_gw = homo + gw_corr_lev_virt + 1, nmo
            Eigenval(n_level_gw) = Eigenval(n_level_gw) + eigen_diff
         END DO

      END IF

   END SUBROUTINE shift_unshifted_levels

! **************************************************************************************************
!> \brief Calculate the matrix mat_N_gw containing the second derivatives
!>        with respect to the fitting parameters. The second derivatives are
!>        calculated numerically by finite differences.
!> \param N_ij matrix element
!> \param Lambda fitting parameters
!> \param Sigma_c ...
!> \param vec_omega_fit_gw ...
!> \param i ...
!> \param j ...
!> \param num_poles ...
!> \param num_fit_points ...
!> \param n_level_gw ...
!> \param h  ...
! **************************************************************************************************
   SUBROUTINE calc_mat_N(N_ij, Lambda, Sigma_c, vec_omega_fit_gw, i, j, &
                         num_poles, num_fit_points, n_level_gw, h)
      REAL(KIND=dp), INTENT(OUT)                         :: N_ij
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(IN)                                      :: Lambda
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: Sigma_c
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(IN)                                      :: vec_omega_fit_gw
      INTEGER, INTENT(IN)                                :: i, j, num_poles, num_fit_points, &
                                                            n_level_gw
      REAL(KIND=dp), INTENT(IN)                          :: h

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'calc_mat_N'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: Lambda_tmp
      INTEGER                                            :: handle, num_var
      REAL(KIND=dp)                                      :: chi2, chi2_sum

      CALL timeset(routineN, handle)

      num_var = 2*num_poles + 1
      ALLOCATE (Lambda_tmp(num_var))
      Lambda_tmp = z_zero
      chi2_sum = 0.0_dp

      !test
      Lambda_tmp(:) = Lambda(:)
      CALL calc_chi2(chi2, Lambda_tmp, Sigma_c, vec_omega_fit_gw, num_poles, &
                     num_fit_points, n_level_gw)

      ! Fitting parameters with offset h
      Lambda_tmp(:) = Lambda(:)
      IF (MODULO(i, 2) == 0) THEN
         Lambda_tmp(i/2) = Lambda_tmp(i/2) + h*z_one
      ELSE
         Lambda_tmp((i + 1)/2) = Lambda_tmp((i + 1)/2) + h*gaussi
      END IF
      IF (MODULO(j, 2) == 0) THEN
         Lambda_tmp(j/2) = Lambda_tmp(j/2) + h*z_one
      ELSE
         Lambda_tmp((j + 1)/2) = Lambda_tmp((j + 1)/2) + h*gaussi
      END IF
      CALL calc_chi2(chi2, Lambda_tmp, Sigma_c, vec_omega_fit_gw, num_poles, &
                     num_fit_points, n_level_gw)
      chi2_sum = chi2_sum + chi2

      IF (MODULO(i, 2) == 0) THEN
         Lambda_tmp(i/2) = Lambda_tmp(i/2) - 2.0_dp*h*z_one
      ELSE
         Lambda_tmp((i + 1)/2) = Lambda_tmp((i + 1)/2) - 2.0_dp*h*gaussi
      END IF
      CALL calc_chi2(chi2, Lambda_tmp, Sigma_c, vec_omega_fit_gw, num_poles, &
                     num_fit_points, n_level_gw)
      chi2_sum = chi2_sum - chi2

      IF (MODULO(j, 2) == 0) THEN
         Lambda_tmp(j/2) = Lambda_tmp(j/2) - 2.0_dp*h*z_one
      ELSE
         Lambda_tmp((j + 1)/2) = Lambda_tmp((j + 1)/2) - 2.0_dp*h*gaussi
      END IF
      CALL calc_chi2(chi2, Lambda_tmp, Sigma_c, vec_omega_fit_gw, num_poles, &
                     num_fit_points, n_level_gw)
      chi2_sum = chi2_sum + chi2

      IF (MODULO(i, 2) == 0) THEN
         Lambda_tmp(i/2) = Lambda_tmp(i/2) + 2.0_dp*h*z_one
      ELSE
         Lambda_tmp((i + 1)/2) = Lambda_tmp((i + 1)/2) + 2.0_dp*h*gaussi
      END IF
      CALL calc_chi2(chi2, Lambda_tmp, Sigma_c, vec_omega_fit_gw, num_poles, &
                     num_fit_points, n_level_gw)
      chi2_sum = chi2_sum - chi2

      ! Second derivative with symmetric difference quotient
      N_ij = 1.0_dp/2.0_dp*chi2_sum/(4.0_dp*h*h)

      DEALLOCATE (Lambda_tmp)

      CALL timestop(handle)

   END SUBROUTINE calc_mat_N

! **************************************************************************************************
!> \brief Calculate chi2
!> \param chi2 ...
!> \param Lambda fitting parameters
!> \param Sigma_c ...
!> \param vec_omega_fit_gw ...
!> \param num_poles ...
!> \param num_fit_points ...
!> \param n_level_gw ...
! **************************************************************************************************
   PURE SUBROUTINE calc_chi2(chi2, Lambda, Sigma_c, vec_omega_fit_gw, num_poles, &
                             num_fit_points, n_level_gw)
      REAL(KIND=dp), INTENT(OUT)                         :: chi2
      COMPLEX(KIND=dp), DIMENSION(:), INTENT(IN)         :: Lambda
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: Sigma_c
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: vec_omega_fit_gw
      INTEGER, INTENT(IN)                                :: num_poles, num_fit_points, n_level_gw

      COMPLEX(KIND=dp)                                   :: func_val
      INTEGER                                            :: iii, jjj, kkk

      chi2 = 0.0_dp
      DO kkk = 1, num_fit_points
         func_val = Lambda(1)
         DO iii = 1, num_poles
            jjj = iii*2
            ! calculate value of the fit function
            func_val = func_val + Lambda(jjj)/(gaussi*vec_omega_fit_gw(kkk) - Lambda(jjj + 1))
         END DO
         chi2 = chi2 + (ABS(Sigma_c(n_level_gw, kkk) - func_val))**2
      END DO

   END SUBROUTINE calc_chi2

! **************************************************************************************************
!> \brief ...
!> \param nmo ...
!> \param grid ...
!> \param matrix_s ...
!> \param Eigenval ...
!> \param eps_filter ...
!> \param e_fermi ...
!> \param fm_mat_W ...
!> \param gw_corr_lev_tot ...
!> \param gw_corr_lev_occ ...
!> \param gw_corr_lev_virt ...
!> \param homo ...
!> \param count_ev_sc_GW ...
!> \param count_sc_GW0 ...
!> \param t_3c_overl_int_ao_mo ...
!> \param t_3c_O_mo_compressed ...
!> \param t_3c_O_mo_ind ...
!> \param t_3c_overl_int_gw_RI ...
!> \param t_3c_overl_int_gw_AO ...
!> \param mat_W ...
!> \param mat_MinvVMinv ...
!> \param mat_dm ...
!> \param vec_Sigma_c_gw ...
!> \param do_periodic ...
!> \param num_points_corr ...
!> \param delta_corr ...
!> \param qs_env ...
!> \param para_env ...
!> \param para_env_RPA ...
!> \param mp2_env ...
!> \param matrix_berry_re_mo_mo ...
!> \param matrix_berry_im_mo_mo ...
!> \param first_cycle_periodic_correction ...
!> \param kpoints ...
!> \param num_fit_points ...
!> \param fm_mo_coeff ...
!> \param do_ri_Sigma_x ...
!> \param vec_Sigma_x_gw ...
!> \param unit_nr ...
!> \param ispin ...
! **************************************************************************************************
   SUBROUTINE compute_self_energy_cubic_gw(nmo, grid, &
                                           matrix_s, Eigenval, eps_filter, &
                                           e_fermi, fm_mat_W, &
                                           gw_corr_lev_tot, gw_corr_lev_occ, gw_corr_lev_virt, homo, &
                                           count_ev_sc_GW, count_sc_GW0, &
                                           t_3c_overl_int_ao_mo, t_3c_O_mo_compressed, t_3c_O_mo_ind, &
                                           t_3c_overl_int_gw_RI, t_3c_overl_int_gw_AO, &
                                           mat_W, mat_MinvVMinv, mat_dm, &
                                           vec_Sigma_c_gw, &
                                           do_periodic, num_points_corr, delta_corr, qs_env, para_env, para_env_RPA, &
                                           mp2_env, matrix_berry_re_mo_mo, matrix_berry_im_mo_mo, &
                                           first_cycle_periodic_correction, kpoints, num_fit_points, fm_mo_coeff, &
                                           do_ri_Sigma_x, vec_Sigma_x_gw, unit_nr, ispin)
      INTEGER, INTENT(IN)                                :: nmo
      TYPE(time_frequency_grid_type), INTENT(IN)         :: grid
      TYPE(dbcsr_p_type), DIMENSION(:), INTENT(IN)       :: matrix_s
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: Eigenval
      REAL(KIND=dp), INTENT(IN)                          :: eps_filter
      REAL(KIND=dp), INTENT(INOUT)                       :: e_fermi
      TYPE(cp_fm_type), DIMENSION(:), INTENT(IN)         :: fm_mat_W
      INTEGER, INTENT(IN)                                :: gw_corr_lev_tot, gw_corr_lev_occ, &
                                                            gw_corr_lev_virt, homo, &
                                                            count_ev_sc_GW, count_sc_GW0
      TYPE(dbt_type)                                     :: t_3c_overl_int_ao_mo
      TYPE(hfx_compression_type)                         :: t_3c_O_mo_compressed
      INTEGER, DIMENSION(:, :)                           :: t_3c_O_mo_ind
      TYPE(dbt_type)                                     :: t_3c_overl_int_gw_RI, &
                                                            t_3c_overl_int_gw_AO
      TYPE(dbcsr_type), INTENT(INOUT), TARGET            :: mat_W
      TYPE(dbcsr_p_type)                                 :: mat_MinvVMinv, mat_dm
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(OUT)  :: vec_Sigma_c_gw
      LOGICAL, INTENT(IN)                                :: do_periodic
      INTEGER, INTENT(IN)                                :: num_points_corr
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(INOUT)                                   :: delta_corr
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(mp_para_env_type), POINTER                    :: para_env, para_env_RPA
      TYPE(mp2_type), INTENT(INOUT)                      :: mp2_env
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_berry_re_mo_mo, &
                                                            matrix_berry_im_mo_mo
      LOGICAL, INTENT(INOUT) :: first_cycle_periodic_correction
      TYPE(kpoint_type), POINTER                         :: kpoints
      INTEGER, INTENT(IN)                                :: num_fit_points
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_mo_coeff
      LOGICAL, INTENT(IN)                                :: do_ri_Sigma_x
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: vec_Sigma_x_gw
      INTEGER, INTENT(IN)                                :: unit_nr, ispin

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_self_energy_cubic_gw'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: delta_corr_omega
      INTEGER :: gw_lev_end, gw_lev_start, handle, handle3, i, iblk_mo, iquad, jquad, mo_end, &
         mo_start, n_level_gw, n_level_gw_ref, nao, nblk_mo, num_integ_points, unit_nr_prv
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: batch_range_mo, dist1, dist2, mo_bsizes, &
                                                            mo_offsets, sizes_AO, sizes_RI
      INTEGER, DIMENSION(2)                              :: mo_bounds, pdims_2d
      INTEGER, DIMENSION(3, 1)                           :: index_to_cell_zero
      LOGICAL                                            :: memory_info
      REAL(KIND=dp)                                      :: ext_scaling, omega_i, omega_sign, &
                                                            sign_occ_virt, t_i_Clenshaw, weight_i
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: samples_tau
      TYPE(cp_fm_type)                                   :: fm_scaled_dm_occ_tau
      TYPE(dbcsr_p_type), DIMENSION(:, :, :), POINTER    :: greens_fct
      TYPE(dbcsr_type), POINTER                          :: mat_greens_fct_occ, mat_greens_fct_virt
      TYPE(dbt_pgrid_type)                               :: pgrid_2d
      TYPE(dbt_type)                                     :: t_3c_ctr_AO, t_3c_ctr_RI, t_AO_tmp, &
                                                            t_dm, t_greens_fct_occ, &
                                                            t_greens_fct_virt, t_RI_tmp, &
                                                            t_SinvVSinv, t_W

      CALL timeset(routineN, handle)

      num_integ_points = SIZE(grid%imaginary_time)

      CALL cp_fm_get_info(fm_mo_coeff, nrow_global=nao)

      CALL decompress_tensor(t_3c_overl_int_ao_mo, t_3c_O_mo_ind, t_3c_O_mo_compressed, &
                             mp2_env%ri_rpa_im_time%eps_compress)

      CALL dbt_copy(t_3c_overl_int_ao_mo, t_3c_overl_int_gw_RI)
      CALL dbt_copy(t_3c_overl_int_ao_mo, t_3c_overl_int_gw_AO, order=[2, 1, 3], move_data=.TRUE.)

      memory_info = mp2_env%ri_rpa_im_time%memory_info
      IF (memory_info) THEN
         unit_nr_prv = unit_nr
      ELSE
         unit_nr_prv = 0
      END IF

      mo_start = homo - gw_corr_lev_occ + 1
      mo_end = homo + gw_corr_lev_virt
      CPASSERT(mo_end - mo_start + 1 == gw_corr_lev_tot)

      ALLOCATE (samples_tau(gw_corr_lev_tot, num_integ_points, 2), SOURCE=0.0_dp)

      ALLOCATE (delta_corr_omega(1 + homo - gw_corr_lev_occ:homo + gw_corr_lev_virt, num_integ_points))
      delta_corr_omega(:, :) = z_zero

      e_fermi = 0.5_dp*(Eigenval(homo) + Eigenval(homo + 1))

      index_to_cell_zero = 0
      NULLIFY (greens_fct)
      CALL create_propagator_matrix_set(greens_fct, 1, matrix_s(1)%matrix, index_to_cell_zero)
      mat_greens_fct_occ => greens_fct(propagator_sector_occupied, 1, 1)%matrix
      mat_greens_fct_virt => greens_fct(propagator_sector_virtual, 1, 1)%matrix

      nblk_mo = dbt_nblks_total(t_3c_overl_int_gw_AO, 3)
      ALLOCATE (mo_offsets(nblk_mo))
      ALLOCATE (mo_bsizes(nblk_mo))
      ALLOCATE (batch_range_mo(nblk_mo - 1))
      CALL dbt_get_info(t_3c_overl_int_gw_AO, blk_offset_3=mo_offsets, blk_size_3=mo_bsizes)

      pdims_2d = 0
      CALL dbt_pgrid_create(para_env, pdims_2d, pgrid_2d)
      ALLOCATE (sizes_RI(dbt_nblks_total(t_3c_overl_int_gw_RI, 1)))
      CALL dbt_get_info(t_3c_overl_int_gw_RI, blk_size_1=sizes_RI)

      CALL create_2c_tensor(t_W, dist1, dist2, pgrid_2d, sizes_RI, sizes_RI, name="(RI|RI)")

      DEALLOCATE (dist1, dist2)

      CALL dbt_create(mat_W, t_RI_tmp, name="(RI|RI)")

      CALL dbt_create(t_3c_overl_int_gw_RI, t_3c_ctr_RI)
      CALL dbt_create(t_3c_overl_int_gw_AO, t_3c_ctr_AO)

      ALLOCATE (sizes_AO(dbt_nblks_total(t_3c_overl_int_gw_AO, 1)))
      CALL dbt_get_info(t_3c_overl_int_gw_AO, blk_size_1=sizes_AO)
      CALL create_2c_tensor(t_greens_fct_occ, dist1, dist2, pgrid_2d, sizes_AO, sizes_AO, name="(AO|AO)")
      DEALLOCATE (dist1, dist2)
      CALL create_2c_tensor(t_greens_fct_virt, dist1, dist2, pgrid_2d, sizes_AO, sizes_AO, name="(AO|AO)")
      DEALLOCATE (dist1, dist2)

      DO jquad = 1, num_integ_points

         CALL compute_gamma_propagator(greens_fct, 1, fm_mo_coeff, homo, Eigenval, nmo, &
                                       eps_filter, e_fermi, grid%imaginary_time(jquad), para_env)

         CALL dbcsr_set(mat_W, 0.0_dp)
         CALL copy_fm_to_dbcsr(fm_mat_W(jquad), mat_W, keep_sparsity=.FALSE.)

         IF (jquad == 1) CALL dbt_create(mat_greens_fct_occ, t_AO_tmp, name="(AO|AO)")

         CALL dbt_copy_matrix_to_tensor(mat_W, t_RI_tmp)
         CALL dbt_copy(t_RI_tmp, t_W)
         CALL dbt_copy_matrix_to_tensor(mat_greens_fct_occ, t_AO_tmp)
         CALL dbt_copy(t_AO_tmp, t_greens_fct_occ)
         CALL dbt_copy_matrix_to_tensor(mat_greens_fct_virt, t_AO_tmp)
         CALL dbt_copy(t_AO_tmp, t_greens_fct_virt)

         batch_range_mo(:) = [(i, i=2, nblk_mo)]
         CALL dbt_batched_contract_init(t_3c_overl_int_gw_AO, batch_range_3=batch_range_mo)
         CALL dbt_batched_contract_init(t_3c_overl_int_gw_RI, batch_range_3=batch_range_mo)
         CALL dbt_batched_contract_init(t_3c_ctr_AO, batch_range_3=batch_range_mo)
         CALL dbt_batched_contract_init(t_3c_ctr_RI, batch_range_3=batch_range_mo)
         CALL dbt_batched_contract_init(t_W)
         CALL dbt_batched_contract_init(t_greens_fct_occ)
         CALL dbt_batched_contract_init(t_greens_fct_virt)

         ! in iteration over MO blocks skip first and last block because they correspond to the MO s
         ! outside of the GW range of required MOs
         DO iblk_mo = 2, nblk_mo - 1
            mo_bounds = [mo_offsets(iblk_mo), mo_offsets(iblk_mo) + mo_bsizes(iblk_mo) - 1]
            CALL contract_cubic_gw(t_3c_overl_int_gw_AO, t_3c_overl_int_gw_RI, &
                                   t_greens_fct_occ, t_W, [1.0_dp, -1.0_dp], &
                                   mo_bounds, unit_nr_prv, &
                                   t_3c_ctr_RI, t_3c_ctr_AO, calculate_ctr_ri=.TRUE.)
            CALL trace_sigma_gw(t_3c_ctr_AO, t_3c_ctr_RI, samples_tau(:, jquad, negative_time), &
                                mo_start, mo_bounds, para_env)

            CALL contract_cubic_gw(t_3c_overl_int_gw_AO, t_3c_overl_int_gw_RI, &
                                   t_greens_fct_virt, t_W, [1.0_dp, 1.0_dp], &
                                   mo_bounds, unit_nr_prv, &
                                   t_3c_ctr_RI, t_3c_ctr_AO, calculate_ctr_ri=.FALSE.)

            CALL trace_sigma_gw(t_3c_ctr_AO, t_3c_ctr_RI, samples_tau(:, jquad, positive_time), &
                                mo_start, mo_bounds, para_env)
         END DO
         CALL dbt_batched_contract_finalize(t_3c_overl_int_gw_AO)
         CALL dbt_batched_contract_finalize(t_3c_overl_int_gw_RI)
         CALL dbt_batched_contract_finalize(t_3c_ctr_AO)
         CALL dbt_batched_contract_finalize(t_3c_ctr_RI)
         CALL dbt_batched_contract_finalize(t_W)
         CALL dbt_batched_contract_finalize(t_greens_fct_occ)
         CALL dbt_batched_contract_finalize(t_greens_fct_virt)

         CALL dbt_clear(t_3c_ctr_AO)
         CALL dbt_clear(t_3c_ctr_RI)

      END DO ! jquad (tau)
      CALL dbt_destroy(t_W)

      CALL dbt_destroy(t_greens_fct_occ)
      CALL dbt_destroy(t_greens_fct_virt)

      CALL transform_time_to_frequency(grid, samples_tau, vec_Sigma_c_gw(:, :, 1))
      ! Occupied levels use negative frequencies; the time-domain samples are real.
      vec_Sigma_c_gw(1:gw_corr_lev_occ, :, 1) = CONJG(vec_Sigma_c_gw(1:gw_corr_lev_occ, :, 1))

      CALL dbcsr_deallocate_matrix_set(greens_fct)

      IF (do_ri_Sigma_x .AND. count_ev_sc_GW == 1 .AND. count_sc_GW0 == 1) THEN

         CALL timeset(routineN//"_RI_HFX_operation_1", handle3)

         CALL cp_fm_create(fm_scaled_dm_occ_tau, fm_mo_coeff%matrix_struct, nrow=nao, ncol=nao)

         ! get density matrix
         CALL parallel_gemm(transa="N", transb="T", m=nao, n=nao, k=homo, alpha=1.0_dp, &
                            matrix_a=fm_mo_coeff, matrix_b=fm_mo_coeff, beta=0.0_dp, &
                            matrix_c=fm_scaled_dm_occ_tau)

         CALL timestop(handle3)

         CALL timeset(routineN//"_RI_HFX_operation_2", handle3)

         CALL copy_fm_to_dbcsr(fm_scaled_dm_occ_tau, &
                               mat_dm%matrix, &
                               keep_sparsity=.FALSE.)

         CALL cp_fm_release(fm_scaled_dm_occ_tau)

         CALL timestop(handle3)

         CALL create_2c_tensor(t_dm, dist1, dist2, pgrid_2d, sizes_AO, sizes_AO, name="(AO|AO)")
         DEALLOCATE (dist1, dist2)

         CALL dbt_copy_matrix_to_tensor(mat_dm%matrix, t_AO_tmp)
         CALL dbt_copy(t_AO_tmp, t_dm)

         CALL create_2c_tensor(t_SinvVSinv, dist1, dist2, pgrid_2d, sizes_RI, sizes_RI, name="(RI|RI)")
         DEALLOCATE (dist1, dist2)

         CALL dbt_copy_matrix_to_tensor(mat_MinvVMinv%matrix, t_RI_tmp)
         CALL dbt_copy(t_RI_tmp, t_SinvVSinv)

         CALL dbt_batched_contract_init(t_3c_overl_int_gw_AO, batch_range_3=batch_range_mo)
         CALL dbt_batched_contract_init(t_3c_overl_int_gw_RI, batch_range_3=batch_range_mo)
         CALL dbt_batched_contract_init(t_3c_ctr_RI, batch_range_3=batch_range_mo)
         CALL dbt_batched_contract_init(t_3c_ctr_AO, batch_range_3=batch_range_mo)
         CALL dbt_batched_contract_init(t_dm)
         CALL dbt_batched_contract_init(t_SinvVSinv)

         DO iblk_mo = 2, nblk_mo - 1
            mo_bounds = [mo_offsets(iblk_mo), mo_offsets(iblk_mo) + mo_bsizes(iblk_mo) - 1]

            CALL contract_cubic_gw(t_3c_overl_int_gw_AO, t_3c_overl_int_gw_RI, &
                                   t_dm, t_SinvVSinv, [1.0_dp, -1.0_dp], &
                                   mo_bounds, unit_nr_prv, &
                                   t_3c_ctr_RI, t_3c_ctr_AO, calculate_ctr_ri=.TRUE.)

            CALL trace_sigma_gw(t_3c_ctr_AO, t_3c_ctr_RI, vec_Sigma_x_gw(mo_start:mo_end, 1), mo_start, mo_bounds, para_env)
         END DO
         CALL dbt_batched_contract_finalize(t_3c_overl_int_gw_AO)
         CALL dbt_batched_contract_finalize(t_3c_overl_int_gw_RI)
         CALL dbt_batched_contract_finalize(t_dm)
         CALL dbt_batched_contract_finalize(t_SinvVSinv)
         CALL dbt_batched_contract_finalize(t_3c_ctr_RI)
         CALL dbt_batched_contract_finalize(t_3c_ctr_AO)

         CALL dbt_destroy(t_dm)
         CALL dbt_destroy(t_SinvVSinv)

         mp2_env%ri_g0w0%vec_Sigma_x_minus_vxc_gw(:, ispin, 1) = &
            mp2_env%ri_g0w0%vec_Sigma_x_minus_vxc_gw(:, ispin, 1) + &
            vec_Sigma_x_gw(:, 1)

      END IF

      CALL dbt_pgrid_destroy(pgrid_2d)

      CALL dbt_destroy(t_3c_ctr_RI)
      CALL dbt_destroy(t_3c_ctr_AO)
      CALL dbt_destroy(t_AO_tmp)
      CALL dbt_destroy(t_RI_tmp)

      ! compute and add the periodic correction
      IF (do_periodic) THEN

         ext_scaling = 0.2_dp

         ! loop over omega' (integration)
         DO iquad = 1, num_points_corr

            ! use the Clenshaw-grid
            t_i_Clenshaw = iquad*pi/(2.0_dp*num_points_corr)
            omega_i = ext_scaling/TAN(t_i_Clenshaw)

            IF (iquad < num_points_corr) THEN
               weight_i = ext_scaling*pi/(num_points_corr*SIN(t_i_Clenshaw)**2)
            ELSE
               weight_i = ext_scaling*pi/(2.0_dp*num_points_corr*SIN(t_i_Clenshaw)**2)
            END IF

            CALL calc_periodic_correction(delta_corr, qs_env, para_env, para_env_RPA, &
                                          mp2_env%ri_g0w0%kp_grid, homo, nmo, gw_corr_lev_occ, &
                                          gw_corr_lev_virt, omega_i, fm_mo_coeff, Eigenval, &
                                          matrix_berry_re_mo_mo, matrix_berry_im_mo_mo, &
                                          first_cycle_periodic_correction, kpoints, &
                                          mp2_env%ri_g0w0%do_mo_coeff_gamma, &
                                          mp2_env%ri_g0w0%num_kp_grids, mp2_env%ri_g0w0%eps_kpoint, &
                                          mp2_env%ri_g0w0%do_extra_kpoints, &
                                          mp2_env%ri_g0w0%do_aux_bas_gw, mp2_env%ri_g0w0%frac_aux_mos)

            DO n_level_gw = 1, gw_corr_lev_tot

               n_level_gw_ref = n_level_gw + homo - gw_corr_lev_occ

               IF (n_level_gw <= gw_corr_lev_occ) THEN
                  sign_occ_virt = -1.0_dp
               ELSE
                  sign_occ_virt = 1.0_dp
               END IF

               DO jquad = 1, num_integ_points

                  omega_sign = grid%frequency(jquad)*sign_occ_virt

                  delta_corr_omega(n_level_gw_ref, jquad) = &
                     delta_corr_omega(n_level_gw_ref, jquad) - &
                     0.5_dp/pi*weight_i/2.0_dp*delta_corr(n_level_gw_ref)* &
                     (1.0_dp/(gaussi*(omega_i + omega_sign) + e_fermi - Eigenval(n_level_gw_ref)) + &
                      1.0_dp/(gaussi*(-omega_i + omega_sign) + e_fermi - Eigenval(n_level_gw_ref)))

               END DO

            END DO

         END DO

         gw_lev_start = 1 + homo - gw_corr_lev_occ
         gw_lev_end = homo + gw_corr_lev_virt

         ! add the periodic correction
         vec_Sigma_c_gw(1:gw_corr_lev_tot, :, 1) = vec_Sigma_c_gw(1:gw_corr_lev_tot, :, 1) + &
                                                   delta_corr_omega(gw_lev_start:gw_lev_end, 1:num_fit_points)

      END IF

      CALL timestop(handle)

   END SUBROUTINE compute_self_energy_cubic_gw

! **************************************************************************************************
!> \brief ...
!> \param grid ...
!> \param matrix_s ...
!> \param Eigenval ...
!> \param e_fermi ...
!> \param fm_mat_W ...
!> \param gw_corr_lev_tot ...
!> \param gw_corr_lev_occ ...
!> \param gw_corr_lev_virt ...
!> \param homo ...
!> \param count_ev_sc_GW ...
!> \param count_sc_GW0 ...
!> \param t_3c_O ...
!> \param t_3c_M ...
!> \param t_3c_O_compressed ...
!> \param t_3c_O_ind ...
!> \param mat_W ...
!> \param mat_MinvVMinv ...
!> \param vec_Sigma_c_gw ...
!> \param qs_env ...
!> \param para_env ...
!> \param mp2_env ...
!> \param fm_mo_coeff ...
!> \param do_ri_Sigma_x ...
!> \param vec_Sigma_x_gw ...
!> \param unit_nr ...
!> \param nspins ...
!> \param starts_array_mc ...
!> \param ends_array_mc ...
!> \param eps_filter ...
! **************************************************************************************************
   SUBROUTINE compute_self_energy_cubic_gw_kpoints(grid, &
                                                   matrix_s, Eigenval, e_fermi, fm_mat_W, &
                                                   gw_corr_lev_tot, gw_corr_lev_occ, gw_corr_lev_virt, homo, &
                                                   count_ev_sc_GW, count_sc_GW0, &
                                                   t_3c_O, t_3c_M, t_3c_O_compressed, t_3c_O_ind, &
                                                   mat_W, mat_MinvVMinv, &
                                                   vec_Sigma_c_gw, &
                                                   qs_env, para_env, &
                                                   mp2_env, fm_mo_coeff, &
                                                   do_ri_Sigma_x, vec_Sigma_x_gw, unit_nr, nspins, &
                                                   starts_array_mc, ends_array_mc, eps_filter)

      TYPE(time_frequency_grid_type), INTENT(IN)         :: grid
      TYPE(dbcsr_p_type), DIMENSION(:), INTENT(IN)       :: matrix_s
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: Eigenval
      REAL(KIND=dp), DIMENSION(:), INTENT(INOUT)         :: e_fermi
      TYPE(cp_fm_type), DIMENSION(:), INTENT(IN)         :: fm_mat_W
      INTEGER, INTENT(IN)                                :: gw_corr_lev_tot
      INTEGER, DIMENSION(:), INTENT(IN)                  :: gw_corr_lev_occ, gw_corr_lev_virt, homo
      INTEGER, INTENT(IN)                                :: count_ev_sc_GW, count_sc_GW0
      TYPE(dbt_type), ALLOCATABLE, DIMENSION(:, :)       :: t_3c_O
      TYPE(dbt_type)                                     :: t_3c_M
      TYPE(hfx_compression_type), ALLOCATABLE, &
         DIMENSION(:, :, :)                              :: t_3c_O_compressed
      TYPE(block_ind_type), ALLOCATABLE, &
         DIMENSION(:, :, :), INTENT(INOUT)               :: t_3c_O_ind
      TYPE(dbcsr_type), INTENT(INOUT), TARGET            :: mat_W
      TYPE(dbcsr_p_type)                                 :: mat_MinvVMinv
      COMPLEX(KIND=dp), DIMENSION(:, :, :, :), &
         INTENT(OUT)                                     :: vec_Sigma_c_gw
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(mp2_type), INTENT(INOUT)                      :: mp2_env
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_mo_coeff
      LOGICAL, INTENT(IN)                                :: do_ri_Sigma_x
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(INOUT)   :: vec_Sigma_x_gw
      INTEGER, INTENT(IN)                                :: unit_nr, nspins
      INTEGER, DIMENSION(:), INTENT(IN)                  :: starts_array_mc, ends_array_mc
      REAL(KIND=dp), INTENT(IN)                          :: eps_filter

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_self_energy_cubic_gw_kpoints'

      INTEGER :: cut_memory, handle, handle2, i_mem, ikp, ispin, j_mem, jquad, nkp_self_energy, &
         num_integ_points, num_points, unit_nr_prv
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: dist1, dist2, sizes_AO, sizes_RI
      INTEGER, DIMENSION(2)                              :: mo_end, mo_start, pdims_2d
      INTEGER, DIMENSION(2, 1)                           :: bounds_RI_i
      INTEGER, DIMENSION(2, 2)                           :: bounds_ao_ao_j
      INTEGER, DIMENSION(3)                              :: dims_3c
      LOGICAL                                            :: memory_info
      REAL(KIND=dp)                                      :: t1, t2, tau
      REAL(KIND=dp), ALLOCATABLE, &
         DIMENSION(:, :, :, :, :)                        :: samples_tau
      TYPE(dbcsr_p_type), DIMENSION(:, :, :), POINTER    :: propagator
      TYPE(dbcsr_type), TARGET :: mat_greens_fct_occ, mat_greens_fct_virt, mat_mo_coeff, &
         mat_self_energy_ao_ao_neg_tau, mat_self_energy_ao_ao_pos_tau
      TYPE(dbt_pgrid_type)                               :: pgrid_2d
      TYPE(dbt_type)                                     :: t_3c_M_W_tmp, t_3c_O_all, t_3c_O_W, &
                                                            t_AO_tmp, t_greens_fct_occ, &
                                                            t_greens_fct_virt, t_RI_tmp, t_W

      CALL timeset(routineN, handle)

      num_integ_points = SIZE(grid%imaginary_time)

      NULLIFY (propagator)

      memory_info = mp2_env%ri_rpa_im_time%memory_info
      IF (memory_info) THEN
         unit_nr_prv = unit_nr
      ELSE
         unit_nr_prv = 0
      END IF

      cut_memory = mp2_env%ri_rpa_im_time%cut_memory

      DO ispin = 1, nspins
         mo_start(ispin) = homo(ispin) - gw_corr_lev_occ(ispin) + 1
         mo_end(ispin) = homo(ispin) + gw_corr_lev_virt(ispin)
         CPASSERT(mo_end(ispin) - mo_start(ispin) + 1 == gw_corr_lev_tot)
      END DO

      nkp_self_energy = mp2_env%ri_g0w0%nkp_self_energy

      ALLOCATE (samples_tau(gw_corr_lev_tot, num_integ_points, 2, nkp_self_energy, nspins), SOURCE=0.0_dp)

      CALL dbcsr_create(matrix=mat_greens_fct_occ, &
                        template=matrix_s(1)%matrix, &
                        matrix_type=dbcsr_type_no_symmetry)

      CALL dbcsr_create(matrix=mat_greens_fct_virt, &
                        template=matrix_s(1)%matrix, &
                        matrix_type=dbcsr_type_no_symmetry)

      CALL dbcsr_create(matrix=mat_self_energy_ao_ao_neg_tau, &
                        template=matrix_s(1)%matrix, &
                        matrix_type=dbcsr_type_no_symmetry)

      CALL dbcsr_create(matrix=mat_self_energy_ao_ao_pos_tau, &
                        template=matrix_s(1)%matrix, &
                        matrix_type=dbcsr_type_no_symmetry)

      CALL dbcsr_create(matrix=mat_mo_coeff, &
                        template=matrix_s(1)%matrix, &
                        matrix_type=dbcsr_type_no_symmetry)

      CALL copy_fm_to_dbcsr(fm_mo_coeff, mat_mo_coeff, keep_sparsity=.FALSE.)

      DO ispin = 1, nspins
         e_fermi(ispin) = 0.5_dp*(MAXVAL(Eigenval(homo, :, ispin)) + MINVAL(Eigenval(homo + 1, :, ispin)))
      END DO

      pdims_2d = 0
      CALL dbt_pgrid_create(para_env, pdims_2d, pgrid_2d)
      ALLOCATE (sizes_RI(dbt_nblks_total(t_3c_O(1, 1), 1)))
      CALL dbt_get_info(t_3c_O(1, 1), blk_size_1=sizes_RI)

      CALL create_2c_tensor(t_W, dist1, dist2, pgrid_2d, sizes_RI, sizes_RI, name="(RI|RI)")
      DEALLOCATE (dist1, dist2)

      CALL dbt_create(mat_W, t_RI_tmp, name="(RI|RI)")

      ALLOCATE (sizes_AO(dbt_nblks_total(t_3c_O(1, 1), 2)))
      CALL dbt_get_info(t_3c_O(1, 1), blk_size_2=sizes_AO)
      CALL create_2c_tensor(t_greens_fct_occ, dist1, dist2, pgrid_2d, sizes_AO, sizes_AO, name="(AO|AO)")

      DEALLOCATE (dist1, dist2)
      CALL create_2c_tensor(t_greens_fct_virt, dist1, dist2, pgrid_2d, sizes_AO, sizes_AO, name="(AO|AO)")
      DEALLOCATE (dist1, dist2)

      CALL dbt_get_info(t_3c_M, nfull_total=dims_3c)

      CALL dbt_create(t_3c_O(1, 1), t_3c_O_all, name="O (RI AO | AO)")

      ! get full 3c tensor
      DO i_mem = 1, cut_memory
         CALL decompress_tensor(t_3c_O(1, 1), &
                                t_3c_O_ind(1, 1, i_mem)%ind, &
                                t_3c_O_compressed(1, 1, i_mem), &
                                mp2_env%ri_rpa_im_time%eps_compress)
         CALL dbt_copy(t_3c_O(1, 1), t_3c_O_all, summation=.TRUE., move_data=.TRUE.)
      END DO

      CALL dbt_create(t_3c_M, t_3c_M_W_tmp, name="M W (RI | AO AO)")
      CALL dbt_create(t_3c_O(1, 1), t_3c_O_W, name="M W (RI AO | AO)")

      CALL dbt_create(mat_greens_fct_occ, t_AO_tmp, name="(AO|AO)")

      IF (count_ev_sc_GW == 1 .AND. count_sc_GW0 == 1 .AND. do_ri_Sigma_x) THEN
         num_points = num_integ_points + 1
      ELSE
         num_points = num_integ_points
      END IF

      DO jquad = 1, num_points

         t1 = m_walltime()

         IF (jquad <= num_integ_points) THEN
            tau = grid%imaginary_time(jquad)

            IF (unit_nr > 0) WRITE (unit_nr, '(/T3,A,1X,I3)') &
               'GW_INFO| Computing self-energy time point', jquad
         ELSE
            tau = 0.0_dp

            IF (unit_nr > 0) WRITE (unit_nr, '(/T3,A,1X,I3)') &
               'GW_INFO| Computing exchange self-energy'
         END IF

         IF (jquad <= num_integ_points) THEN
            CALL dbcsr_set(mat_W, 0.0_dp)
            CALL copy_fm_to_dbcsr(fm_mat_W(jquad), mat_W, keep_sparsity=.FALSE.)
            CALL dbt_copy_matrix_to_tensor(mat_W, t_RI_tmp)
         ELSE
            CALL dbt_copy_matrix_to_tensor(mat_MinvVMinv%matrix, t_RI_tmp)
         END IF

         CALL dbt_copy(t_RI_tmp, t_W)

         DO ispin = 1, nspins

            CALL compute_periodic_dm(propagator, qs_env, &
                                     ispin, num_points, jquad, e_fermi(ispin), tau, &
                                     sector=propagator_sector_occupied)

            CALL compute_periodic_dm(propagator, qs_env, &
                                     ispin, num_points, jquad, e_fermi(ispin), tau, &
                                     sector=propagator_sector_virtual)

            CALL dbcsr_set(mat_greens_fct_occ, 0.0_dp)
            CALL dbcsr_copy(mat_greens_fct_occ, &
                            propagator(propagator_sector_occupied, jquad, 1)%matrix)

            CALL dbcsr_set(mat_greens_fct_virt, 0.0_dp)
            CALL dbcsr_copy(mat_greens_fct_virt, &
                            propagator(propagator_sector_virtual, jquad, 1)%matrix)

            CALL dbt_copy_matrix_to_tensor(mat_greens_fct_occ, t_AO_tmp)
            CALL dbt_copy(t_AO_tmp, t_greens_fct_occ)

            CALL dbt_copy_matrix_to_tensor(mat_greens_fct_virt, t_AO_tmp)
            CALL dbt_copy(t_AO_tmp, t_greens_fct_virt)

            CALL dbcsr_set(mat_self_energy_ao_ao_neg_tau, 0.0_dp)
            CALL dbcsr_set(mat_self_energy_ao_ao_pos_tau, 0.0_dp)

            CALL dbt_copy(t_3c_O_all, t_3c_M)

            CALL dbt_batched_contract_init(t_3c_O_W)
            !         CALL dbt_batched_contract_init(t_3c_O_G)
            !         CALL dbt_batched_contract_init(t_self_energy)

            DO i_mem = 1, cut_memory ! memory cut for RI index

               !            CALL dbt_batched_contract_init(t_W)
               !            CALL dbt_batched_contract_init(t_3c_M)
               !            CALL dbt_batched_contract_init(t_3c_M_W_tmp)

               bounds_RI_i(:, 1) = [qs_env%mp2_env%ri_rpa_im_time%starts_array_mc_RI(i_mem), &
                                    qs_env%mp2_env%ri_rpa_im_time%ends_array_mc_RI(i_mem)]

               DO j_mem = 1, cut_memory ! memory cut for ao index

                  bounds_ao_ao_j(:, 1) = [starts_array_mc(j_mem), ends_array_mc(j_mem)]
                  bounds_ao_ao_j(:, 2) = [1, dims_3c(3)]

                  CALL timeset("tensor_operation_3c_W", handle2)

                  CALL dbt_contract(1.0_dp, t_W, t_3c_M, 0.0_dp, &
                                    t_3c_M_W_tmp, &
                                    contract_1=[2], notcontract_1=[1], &
                                    contract_2=[1], notcontract_2=[2, 3], &
                                    map_1=[1], map_2=[2, 3], &
                                    bounds_2=bounds_RI_i, &
                                    bounds_3=bounds_ao_ao_j, &
                                    filter_eps=eps_filter, &
                                    unit_nr=unit_nr_prv)

                  CALL dbt_copy(t_3c_M_W_tmp, t_3c_O_W, order=[1, 2, 3], move_data=.TRUE.)

                  CALL timestop(handle2)

                  CALL contract_to_self_energy(t_3c_O_all, t_greens_fct_occ, t_3c_O_W, &
                                               mat_self_energy_ao_ao_neg_tau, &
                                               bounds_ao_ao_j, bounds_RI_i, unit_nr_prv, &
                                               eps_filter, do_occ=.TRUE., do_virt=.FALSE.)

                  CALL contract_to_self_energy(t_3c_O_all, t_greens_fct_virt, t_3c_O_W, &
                                               mat_self_energy_ao_ao_pos_tau, &
                                               bounds_ao_ao_j, bounds_RI_i, unit_nr_prv, &
                                               eps_filter, do_occ=.FALSE., do_virt=.TRUE.)

               END DO ! j_mem

               !            CALL dbt_batched_contract_finalize(t_W)
               !            CALL dbt_batched_contract_finalize(t_3c_M)
               !            CALL dbt_batched_contract_finalize(t_3c_M_W_tmp)

            END DO ! i_mem

            CALL dbt_batched_contract_finalize(t_3c_O_W)
            !         CALL dbt_batched_contract_finalize(t_3c_O_G)
            !         CALL dbt_batched_contract_finalize(t_self_energy)

            IF (jquad <= num_integ_points) THEN

               CALL trafo_to_mo_and_kpoints(qs_env, mat_self_energy_ao_ao_neg_tau, &
                                            samples_tau(:, jquad, negative_time, :, ispin), &
                                            homo(ispin), gw_corr_lev_occ(ispin), gw_corr_lev_virt(ispin), ispin)

               CALL trafo_to_mo_and_kpoints(qs_env, mat_self_energy_ao_ao_pos_tau, &
                                            samples_tau(:, jquad, positive_time, :, ispin), &
                                            homo(ispin), gw_corr_lev_occ(ispin), gw_corr_lev_virt(ispin), ispin)
            ELSE

               CALL trafo_to_mo_and_kpoints(qs_env, mat_self_energy_ao_ao_neg_tau, &
                                            vec_Sigma_x_gw(mo_start(ispin):mo_end(ispin), :, ispin), &
                                            homo(ispin), gw_corr_lev_occ(ispin), gw_corr_lev_virt(ispin), ispin)

            END IF

         END DO ! spins

         t2 = m_walltime()

         IF (unit_nr > 0) WRITE (unit_nr, '(T6,A,T56,F25.1)') 'Execution time (s):', t2 - t1

      END DO ! jquad (tau)

      IF (count_ev_sc_GW == 1 .AND. count_sc_GW0 == 1) THEN

         CALL compute_minus_vxc_kpoints(qs_env)

         IF (do_ri_Sigma_x) THEN
            DO ispin = 1, nspins
               mp2_env%ri_g0w0%vec_Sigma_x_minus_vxc_gw(:, ispin, :) = mp2_env%ri_g0w0%vec_Sigma_x_minus_vxc_gw(:, ispin, :) + &
                                                                       vec_Sigma_x_gw(:, :, ispin)
            END DO
         END IF

      END IF

      DO ispin = 1, nspins
         DO ikp = 1, nkp_self_energy
            CALL transform_time_to_frequency(grid, samples_tau(:, :, :, ikp, ispin), &
                                             vec_Sigma_c_gw(:, :, ikp, ispin))
         END DO
         ! Occupied levels use negative frequencies; the time-domain samples are real.
         vec_Sigma_c_gw(1:gw_corr_lev_occ(ispin), :, :, ispin) = &
            CONJG(vec_Sigma_c_gw(1:gw_corr_lev_occ(ispin), :, :, ispin))
      END DO

      CALL dbt_pgrid_destroy(pgrid_2d)

      CALL dbcsr_release(mat_greens_fct_occ)
      CALL dbcsr_release(mat_greens_fct_virt)
      CALL dbcsr_release(mat_self_energy_ao_ao_neg_tau)
      CALL dbcsr_release(mat_self_energy_ao_ao_pos_tau)
      CALL dbcsr_release(mat_mo_coeff)

      CALL dbcsr_deallocate_matrix_set(propagator)

      CALL dbt_destroy(t_W)
      CALL dbt_destroy(t_RI_tmp)
      CALL dbt_destroy(t_greens_fct_occ)
      CALL dbt_destroy(t_greens_fct_virt)
      CALL dbt_destroy(t_AO_tmp)
      CALL dbt_destroy(t_3c_O_all)
      CALL dbt_destroy(t_3c_M_W_tmp)
      CALL dbt_destroy(t_3c_O_W)

      CALL timestop(handle)

   END SUBROUTINE compute_self_energy_cubic_gw_kpoints

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
! **************************************************************************************************
   SUBROUTINE compute_minus_vxc_kpoints(qs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_minus_vxc_kpoints'

      INTEGER                                            :: handle, ikp, ispin, nkp_self_energy, &
                                                            nmo, nspins
      TYPE(cp_cfm_type)                                  :: cfm_dummy, cfm_mo_coeff, cfm_work, vxc
      TYPE(cp_fm_struct_type), POINTER                   :: matrix_struct
      TYPE(cp_fm_type)                                   :: fm_dummy, fm_tmp_re
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_type), POINTER                         :: kpoints_Sigma, kpoints_Sigma_no_xc
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, para_env=para_env, dft_control=dft_control)

      kpoints_Sigma => qs_env%mp2_env%ri_rpa_im_time%kpoints_Sigma

      kpoints_Sigma_no_xc => qs_env%mp2_env%ri_rpa_im_time%kpoints_Sigma_no_xc

      nkp_self_energy = kpoints_Sigma%nkp

      nspins = dft_control%nspins

      matrix_struct => kpoints_Sigma%kp_env(1)%density_struct

      CALL cp_cfm_create(vxc, matrix_struct)
      CALL cp_cfm_create(cfm_mo_coeff, matrix_struct)
      CALL cp_cfm_create(cfm_work, matrix_struct)
      IF (kpoints_Sigma%use_real_wfn) CALL cp_fm_create(fm_tmp_re, matrix_struct)

      CALL cp_cfm_get_info(cfm_mo_coeff, nrow_global=nmo)

      DEALLOCATE (qs_env%mp2_env%ri_g0w0%vec_Sigma_x_minus_vxc_gw)

      ALLOCATE (qs_env%mp2_env%ri_g0w0%vec_Sigma_x_minus_vxc_gw(nmo, 2, nkp_self_energy))

      DO ikp = 1, nkp_self_energy

         DO ispin = 1, nspins

            ASSOCIATE (mo_set => kpoints_Sigma%kp_env(ikp)%mos(ispin))
            IF (kpoints_Sigma%use_real_wfn) THEN
               IF (ASSOCIATED(mo_set%mo_coeff)) THEN
                  CALL cp_fm_copy_general(mo_set%mo_coeff, fm_tmp_re, para_env)
               ELSE
                  CALL cp_fm_copy_general(fm_dummy, fm_tmp_re, para_env)
               END IF
               CALL cp_fm_to_cfm(fm_tmp_re, mtarget=cfm_mo_coeff)
            ELSE
               IF (ASSOCIATED(mo_set%cmo_coeff)) THEN
                  CALL cp_cfm_copy_general(mo_set%cmo_coeff, cfm_mo_coeff, para_env)
               ELSE
                  CALL cp_cfm_copy_general(cfm_dummy, cfm_mo_coeff, para_env)
               END IF
            END IF
            END ASSOCIATE

            ASSOCIATE (wmat => kpoints_Sigma_no_xc%kp_env(ikp)%cwmat(ispin))
            IF (ASSOCIATED(wmat%matrix_struct)) THEN
               CALL cp_cfm_copy_general(wmat, vxc, para_env)
            ELSE
               CALL cp_cfm_copy_general(cfm_dummy, vxc, para_env)
            END IF
            END ASSOCIATE

            CALL contract_ABA_diag(cfm_mo_coeff, vxc, &
                                   qs_env%mp2_env%ri_g0w0%vec_Sigma_x_minus_vxc_gw(:, ispin, ikp), cfm_work)

         END DO

      END DO

      CALL cp_cfm_release(vxc)
      CALL cp_cfm_release(cfm_mo_coeff)
      CALL cp_cfm_release(cfm_work)
      IF (kpoints_Sigma%use_real_wfn) CALL cp_fm_release(fm_tmp_re)

      CALL timestop(handle)

   END SUBROUTINE compute_minus_vxc_kpoints

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param mat_self_energy_ao_ao ...
!> \param vec_Sigma ...
!> \param homo ...
!> \param gw_corr_lev_occ ...
!> \param gw_corr_lev_virt ...
!> \param ispin ...
! **************************************************************************************************
   SUBROUTINE trafo_to_mo_and_kpoints(qs_env, mat_self_energy_ao_ao, vec_Sigma, &
                                      homo, gw_corr_lev_occ, gw_corr_lev_virt, ispin)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_type), TARGET                           :: mat_self_energy_ao_ao
      REAL(KIND=dp), DIMENSION(:, :)                     :: vec_Sigma
      INTEGER                                            :: homo, gw_corr_lev_occ, gw_corr_lev_virt, &
                                                            ispin

      CHARACTER(LEN=*), PARAMETER :: routineN = 'trafo_to_mo_and_kpoints'

      INTEGER                                            :: handle, ikp, nao, ncol_ao, &
                                                            nkp_self_energy
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atom_from_bf
      REAL(KIND=dp), ALLOCATABLE                         :: diag_self_energy(:)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_cfm_type)                                  :: cfm_self_energy, cfm_work
      TYPE(cp_cfm_type), POINTER                         :: cfm_mo_coeff
      TYPE(cp_fm_struct_type), POINTER                   :: matrix_struct
      TYPE(cp_fm_type)                                   :: fm_gamma
      TYPE(kpoint_type), POINTER                         :: kpoints_Sigma
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, cell=cell, particle_set=particle_set)
      kpoints_Sigma => qs_env%mp2_env%ri_rpa_im_time%kpoints_Sigma
      nkp_self_energy = kpoints_Sigma%nkp
      CALL dbcsr_get_info(mat_self_energy_ao_ao, nfullrows_total=nao, nfullcols_total=ncol_ao)
      CPASSERT(nao == ncol_ao)
      ALLOCATE (diag_self_energy(gw_corr_lev_occ + gw_corr_lev_virt), atom_from_bf(nao))
      CALL get_atom_index_from_basis_function_index(qs_env, atom_from_bf, nao, "ORB")

      ! Use the AO layout for the operator; the auxiliary k-point solver supplies all nao MOs.
      matrix_struct => kpoints_Sigma%kp_env(1)%density_struct
      CALL cp_fm_create(fm_gamma, matrix_struct)
      ! The Gamma self-energy is real symmetric in exact arithmetic. Its general
      ! DBCSR storage allows tensor batches to accumulate both matrix orientations.
      CALL copy_dbcsr_to_fm(mat_self_energy_ao_ao, fm_gamma)
      CALL cp_cfm_create(cfm_self_energy, matrix_struct)
      CALL cp_cfm_create(cfm_work, kpoints_Sigma%kp_env(1)%mos(ispin)%cmo_coeff%matrix_struct)

      ! The auxiliary k-point solver uses the ordinary pbc convention for its MO coefficients.
      DO ikp = 1, nkp_self_energy
         CALL fm_gamma_to_kp(cfm_self_energy, fm_gamma, cell, particle_set, atom_from_bf, &
                             kpoints_Sigma%index_to_cell, kpoints_Sigma%xkp(:, ikp), use_stable_pbc=.FALSE.)
         cfm_mo_coeff => kpoints_Sigma%kp_env(ikp)%mos(ispin)%cmo_coeff
         CPASSERT(cfm_mo_coeff%matrix_struct%nrow_global == nao)
         CPASSERT(cfm_mo_coeff%matrix_struct%ncol_global == nao)
         ! The real diagonal selects the Hermitian part within the GW window.
         CALL contract_ABA_diag(cfm_mo_coeff, cfm_self_energy, diag_self_energy, cfm_work, &
                                first_col=homo - gw_corr_lev_occ + 1)
         vec_Sigma(:, ikp) = diag_self_energy
      END DO

      CALL cp_fm_release(fm_gamma)
      CALL cp_cfm_release(cfm_self_energy)
      CALL cp_cfm_release(cfm_work)

      CALL timestop(handle)

   END SUBROUTINE trafo_to_mo_and_kpoints

! **************************************************************************************************
!> \brief ...
!> \param mat_set ...
!> \param mat_size ...
!> \param template ...
!> \param explicitly_no_symmetry ...
! **************************************************************************************************
   SUBROUTINE alloc_mat_set(mat_set, mat_size, template, explicitly_no_symmetry)
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: mat_set
      INTEGER, INTENT(IN)                                :: mat_size
      TYPE(dbcsr_type), TARGET                           :: template
      LOGICAL, OPTIONAL                                  :: explicitly_no_symmetry

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'alloc_mat_set'

      INTEGER                                            :: handle, i_size
      LOGICAL                                            :: my_explicitly_no_symmetry

      CALL timeset(routineN, handle)

      my_explicitly_no_symmetry = .FALSE.
      IF (PRESENT(explicitly_no_symmetry)) my_explicitly_no_symmetry = explicitly_no_symmetry

      NULLIFY (mat_set)
      CALL dbcsr_allocate_matrix_set(mat_set, mat_size)
      DO i_size = 1, mat_size
         ALLOCATE (mat_set(i_size)%matrix)
         IF (my_explicitly_no_symmetry) THEN
            CALL dbcsr_create(matrix=mat_set(i_size)%matrix, template=template, &
                              matrix_type=dbcsr_type_no_symmetry)
         ELSE
            CALL dbcsr_create(matrix=mat_set(i_size)%matrix, template=template)
         END IF
         CALL dbcsr_copy(mat_set(i_size)%matrix, template)
         CALL dbcsr_set(mat_set(i_size)%matrix, 0.0_dp)
      END DO

      CALL timestop(handle)

   END SUBROUTINE alloc_mat_set

! **************************************************************************************************
!> \brief ...
!> \param t_3c_O_all ...
!> \param t_greens_fct ...
!> \param t_3c_O_W ...
!> \param mat_self_energy_ao_ao ...
!> \param bounds_ao_ao_j ...
!> \param bounds_RI_i ...
!> \param unit_nr ...
!> \param eps_filter ...
!> \param do_occ ...
!> \param do_virt ...
! **************************************************************************************************
   SUBROUTINE contract_to_self_energy(t_3c_O_all, t_greens_fct, t_3c_O_W, &
                                      mat_self_energy_ao_ao, bounds_ao_ao_j, bounds_RI_i, &
                                      unit_nr, eps_filter, do_occ, do_virt)

      TYPE(dbt_type)                                     :: t_3c_O_all, t_greens_fct, t_3c_O_W
      TYPE(dbcsr_type), TARGET                           :: mat_self_energy_ao_ao
      INTEGER, DIMENSION(2, 2)                           :: bounds_ao_ao_j
      INTEGER, DIMENSION(2, 1)                           :: bounds_RI_i
      INTEGER                                            :: unit_nr
      REAL(KIND=dp)                                      :: eps_filter
      LOGICAL                                            :: do_occ, do_virt

      CHARACTER(LEN=*), PARAMETER :: routineN = 'contract_to_self_energy'

      INTEGER                                            :: handle
      INTEGER, DIMENSION(2, 1)                           :: bounds_ao_j
      INTEGER, DIMENSION(2, 2)                           :: bounds_ao_all_RI_i, bounds_RI_i_ao_j
      REAL(KIND=dp)                                      :: sign_self_energy
      TYPE(dbt_type)                                     :: t_3c_O_G, t_3c_O_G_tmp, t_self_energy, &
                                                            t_self_energy_tmp

      CALL timeset(routineN, handle)

      CPASSERT(do_occ .EQV. (.NOT. do_virt))

      CALL dbt_create(t_3c_O_all, t_3c_O_G, name="M occ (RI AO | AO)")
      CALL dbt_create(t_3c_O_all, t_3c_O_G_tmp, name="M occ (RI AO | AO)")
      CALL dbt_create(t_greens_fct, t_self_energy, name="(AO|AO)")
      CALL dbt_create(mat_self_energy_ao_ao, t_self_energy_tmp)

      bounds_ao_j(:, 1) = bounds_ao_ao_j(:, 1)
      bounds_ao_all_RI_i(:, 1) = bounds_RI_i(:, 1)
      bounds_ao_all_RI_i(:, 2) = bounds_ao_ao_j(:, 2)

      CALL dbt_contract(1.0_dp, t_greens_fct, t_3c_O_all, 0.0_dp, &
                        t_3c_O_G_tmp, &
                        contract_1=[2], notcontract_1=[1], &
                        contract_2=[3], notcontract_2=[1, 2], &
                        map_1=[3], map_2=[1, 2], &
                        bounds_2=bounds_ao_j, &
                        bounds_3=bounds_ao_all_RI_i, &
                        filter_eps=eps_filter, &
                        unit_nr=unit_nr)

      CALL dbt_copy(t_3c_O_G_tmp, t_3c_O_G, order=[1, 3, 2], move_data=.TRUE.)

      IF (do_occ) sign_self_energy = -1.0_dp
      IF (do_virt) sign_self_energy = 1.0_dp

      bounds_RI_i_ao_j(:, 1) = bounds_RI_i(:, 1)
      bounds_RI_i_ao_j(:, 2) = bounds_ao_ao_j(:, 1)

      CALL dbt_contract(sign_self_energy, t_3c_O_W, t_3c_O_G, 0.0_dp, &
                        t_self_energy, &
                        contract_1=[1, 2], notcontract_1=[3], &
                        contract_2=[1, 2], notcontract_2=[3], &
                        map_1=[1], map_2=[2], &
                        bounds_1=bounds_RI_i_ao_j, &
                        filter_eps=eps_filter, &
                        unit_nr=unit_nr)

      CALL dbt_copy(t_self_energy, t_self_energy_tmp)
      CALL dbt_clear(t_self_energy)

      CALL dbt_copy_tensor_to_matrix(t_self_energy_tmp, mat_self_energy_ao_ao, summation=.TRUE.)

      CALL dbt_destroy(t_3c_O_G)
      CALL dbt_destroy(t_3c_O_G_tmp)
      CALL dbt_destroy(t_self_energy)
      CALL dbt_destroy(t_self_energy_tmp)

      CALL timestop(handle)

   END SUBROUTINE contract_to_self_energy

! **************************************************************************************************
!> \brief ...
!> \param t_3c_overl_int_gw_AO ...
!> \param t_3c_overl_int_gw_RI ...
!> \param t_AO ...
!> \param t_RI ...
!> \param prefac ...
!> \param mo_bounds ...
!> \param unit_nr ...
!> \param t_3c_ctr_RI ...
!> \param t_3c_ctr_AO ...
!> \param calculate_ctr_RI ...
! **************************************************************************************************
   SUBROUTINE contract_cubic_gw(t_3c_overl_int_gw_AO, t_3c_overl_int_gw_RI, &
                                t_AO, t_RI, prefac, &
                                mo_bounds, unit_nr, &
                                t_3c_ctr_RI, t_3c_ctr_AO, calculate_ctr_RI)
      TYPE(dbt_type), INTENT(INOUT)                      :: t_3c_overl_int_gw_AO, &
                                                            t_3c_overl_int_gw_RI, t_AO, t_RI
      REAL(dp), DIMENSION(2), INTENT(IN)                 :: prefac
      INTEGER, DIMENSION(2), INTENT(IN)                  :: mo_bounds
      INTEGER, INTENT(IN)                                :: unit_nr
      TYPE(dbt_type), INTENT(INOUT)                      :: t_3c_ctr_RI, t_3c_ctr_AO
      LOGICAL, INTENT(IN)                                :: calculate_ctr_RI

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'contract_cubic_gw'

      INTEGER                                            :: handle
      INTEGER, DIMENSION(2, 2)                           :: ctr_bounds_mo
      INTEGER, DIMENSION(3)                              :: bounds_3c

      CALL timeset(routineN, handle)

      IF (calculate_ctr_RI) THEN
         CALL dbt_get_info(t_3c_overl_int_gw_RI, nfull_total=bounds_3c)
         ctr_bounds_mo(:, 1) = [1, bounds_3c(2)]
         ctr_bounds_mo(:, 2) = mo_bounds

         CALL dbt_contract(prefac(1), t_RI, t_3c_overl_int_gw_RI, 0.0_dp, &
                           t_3c_ctr_RI, &
                           contract_1=[2], notcontract_1=[1], &
                           contract_2=[1], notcontract_2=[2, 3], &
                           map_1=[1], map_2=[2, 3], &
                           bounds_3=ctr_bounds_mo, &
                           unit_nr=unit_nr)

      END IF

      CALL dbt_get_info(t_3c_overl_int_gw_AO, nfull_total=bounds_3c)
      ctr_bounds_mo(:, 1) = [1, bounds_3c(2)]
      ctr_bounds_mo(:, 2) = mo_bounds

      CALL dbt_contract(prefac(2), t_AO, t_3c_overl_int_gw_AO, 0.0_dp, &
                        t_3c_ctr_AO, &
                        contract_1=[2], notcontract_1=[1], &
                        contract_2=[1], notcontract_2=[2, 3], &
                        map_1=[1], map_2=[2, 3], &
                        bounds_3=ctr_bounds_mo, &
                        unit_nr=unit_nr)

      CALL timestop(handle)

   END SUBROUTINE contract_cubic_gw

! **************************************************************************************************
!> \brief ...
!> \param t3c_1 ...
!> \param t3c_2 ...
!> \param vec_sigma ...
!> \param mo_offset ...
!> \param mo_bounds ...
!> \param para_env ...
! **************************************************************************************************
   SUBROUTINE trace_sigma_gw(t3c_1, t3c_2, vec_sigma, mo_offset, mo_bounds, para_env)
      TYPE(dbt_type), INTENT(INOUT)                      :: t3c_1, t3c_2
      REAL(KIND=dp), DIMENSION(:), INTENT(INOUT)         :: vec_Sigma
      INTEGER, INTENT(IN)                                :: mo_offset
      INTEGER, DIMENSION(2), INTENT(IN)                  :: mo_bounds
      TYPE(mp_para_env_type), INTENT(IN)                 :: para_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'trace_sigma_gw'

      INTEGER                                            :: handle, n, n_end, n_end_block, n_start, &
                                                            n_start_block
      INTEGER, DIMENSION(1)                              :: trace_shape
      INTEGER, DIMENSION(2)                              :: mo_bounds_off
      INTEGER, DIMENSION(3)                              :: boff, bsize, ind
      LOGICAL                                            :: found
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: block_1, block_2
      REAL(KIND=dp), &
         DIMENSION(mo_bounds(2)-mo_bounds(1)+1)          :: vec_Sigma_prv
      TYPE(dbt_iterator_type)                            :: iter
      TYPE(dbt_type)                                     :: t3c_1_redist

      CALL timeset(routineN, handle)

      CALL dbt_create(t3c_2, t3c_1_redist)
      CALL dbt_copy(t3c_1, t3c_1_redist, order=[2, 1, 3], move_data=.TRUE.)

      vec_Sigma_prv = 0.0_dp

!$OMP PARALLEL DEFAULT(NONE) REDUCTION(+:vec_Sigma_prv) &
!$OMP SHARED(t3c_1_redist,t3c_2,mo_bounds) &
!$OMP PRIVATE(iter,ind,bsize,boff,block_1,block_2,found) &
!$OMP PRIVATE(n_start_block,n_start,n_end_block,n_end,trace_shape)
      CALL dbt_iterator_start(iter, t3c_1_redist)
      DO WHILE (dbt_iterator_blocks_left(iter))
         CALL dbt_iterator_next_block(iter, ind, blk_size=bsize, blk_offset=boff)
         CALL dbt_get_block(t3c_1_redist, ind, block_1, found)
         CPASSERT(found)
         CALL dbt_get_block(t3c_2, ind, block_2, found)
         IF (.NOT. found) CYCLE

         IF (boff(3) < mo_bounds(1)) THEN
            n_start_block = mo_bounds(1) - boff(3) + 1
            n_start = 1
         ELSE
            n_start_block = 1
            n_start = boff(3) - mo_bounds(1) + 1
         END IF

         IF (boff(3) + bsize(3) - 1 > mo_bounds(2)) THEN
            n_end_block = mo_bounds(2) - boff(3) + 1
            n_end = mo_bounds(2) - mo_bounds(1) + 1
         ELSE
            n_end_block = bsize(3)
            n_end = boff(3) + bsize(3) - mo_bounds(1)
         END IF

         trace_shape(1) = SIZE(block_1, 1)*SIZE(block_1, 2)
         vec_Sigma_prv(n_start:n_end) = &
            vec_Sigma_prv(n_start:n_end) + &
            [(DOT_PRODUCT(RESHAPE(block_1(:, :, n), trace_shape), &
                          RESHAPE(block_2(:, :, n), trace_shape)), &
              n=n_start_block, n_end_block)]
         DEALLOCATE (block_1, block_2)
      END DO
      CALL dbt_iterator_stop(iter)
!$OMP END PARALLEL

      CALL dbt_destroy(t3c_1_redist)

      CALL para_env%sum(vec_Sigma_prv)

      mo_bounds_off = mo_bounds - mo_offset + 1
      vec_Sigma(mo_bounds_off(1):mo_bounds_off(2)) = &
         vec_Sigma(mo_bounds_off(1):mo_bounds_off(2)) + vec_Sigma_prv

      CALL timestop(handle)
   END SUBROUTINE trace_sigma_gw

! **************************************************************************************************
!> \brief Compute GW quasiparticles and spectra by full singlet RPA diagonalization.
!> i,j label occupied orbitals; a,b virtual orbitals; n the output orbital;
!> m any intermediate orbital; P an RI function; s an excitation mode.
!> The RI Coulomb factors satisfy (nm|ia) ≈ Σ_P B_P,nm B_P,ia.
!> (1) Δ_ia = ε_a - ε_i, T_P,ia = B_P,ia √Δ_ia.
!>     A_ia,jb = Δ_ia δ_ij δ_ab + 2Σ_P B_P,ia B_P,jb;
!>     B_RPA,ia,jb = 2Σ_P B_P,ia B_P,jb.
!> (2) C_ia,jb = √Δ_ia (A+B_RPA)_ia,jb √Δ_jb;
!>     Σ_jb C_ia,jb U_jb,s = Ω_s² U_ia,s, Σ_ia U_ia,s U_ia,t = δ_st.
!> (3) H_ms = Σ_P,ia B_P,nm T_P,ia U_ia,s; R_nm,s = 2 H_ms²/Ω_s.
!> (4) Σ_n^{c,R}(ω) = Σ_ms R_nm,s/(ω-ε_m+τ_m Ω_s+iη),
!>     τ_m = +1 for occupied m and -1 for virtual m; η > 0.
!> (5) E_n = ε_n + (Σ_x-v_xc)_n + Re Σ_n^{c,R}(E_n).
!> Z_SHOT linearizes Eq. (5) at ε_n; NEWTON solves it from that initial estimate.
!> fm_S(P,q) = B_P,ia, with q=(i-1)*virtual+a-homo.
!> fm_S_gw(P,(n-1)*nmo+m) = B_P,nm; all occupied output states are required.
!> All quantities are in atomic units internally; the common writer converts to eV.
!> \param fm_S RI factors B_P,ia for occupied-virtual transitions.
!> \param fm_S_gw RI factors B_P,nm for GW orbital pairs.
!> \param eigenval SCF orbital energies in atomic units.
!> \param homo Number of occupied orbitals.
!> \param gw GW settings and static exchange correction.
!> \param para_env Parallel environment for distributed matrices and reductions.
!> \param unit_nr Main output unit; nonpositive values disable text output.
!> \param sigma_qp Correlation self-energy used in the quasiparticle update.
!> \param z_qp Factor multiplying the quasiparticle energy correction.
!> \param derivative_qp Real self-energy derivative used in the linearized update.
!> \param spectral Summed orbital spectral function on the GW_DOS grid.
! **************************************************************************************************
   SUBROUTINE compute_exact_rpa_diag(fm_S, fm_S_gw, eigenval, homo, gw, para_env, unit_nr, &
                                     sigma_qp, z_qp, derivative_qp, spectral)
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_S, fm_S_gw
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: eigenval
      INTEGER, INTENT(IN)                                :: homo
      TYPE(ri_g0w0_type), INTENT(IN)                     :: gw
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(IN)                                :: unit_nr
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: sigma_qp, z_qp, derivative_qp
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(INOUT)                                   :: spectral

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_exact_rpa_diag'

      INTEGER                                            :: handle, ilevel
      TYPE(exact_rpa_modes_type)                         :: modes

      CALL timeset(routineN, handle)

      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T3,A)') 'GW| Self-energy method: EXACT_RPA_DIAG'
         WRITE (unit_nr, '(T3,A,T74,I7)') 'GW| RPA matrix dimension:', homo*(SIZE(eigenval) - homo)
         WRITE (unit_nr, '(T3,A,T69,F12.5)') 'GW| Self-energy broadening eta [eV]:', &
            gw%exact_rpa_diag%broadening_eta*evolt
      END IF
      CALL prepare_exact_rpa_modes(fm_S, eigenval, homo, gw, para_env, modes)
      DO ilevel = 1, SIZE(sigma_qp)
         CALL contract_exact_rpa_orbital(fm_S_gw, ilevel, modes)
         CALL solve_exact_rpa_qp(modes, eigenval, homo, ilevel, gw, para_env, &
                                 sigma_qp(ilevel), z_qp(ilevel), derivative_qp(ilevel))
         CALL exact_rpa_orbital_spectrum(modes, eigenval, homo, ilevel, gw, para_env, unit_nr, spectral)
      END DO
      CALL release_exact_rpa_modes(modes)

      CALL timestop(handle)

   END SUBROUTINE compute_exact_rpa_diag

! **************************************************************************************************
!> \brief Prepare the distributed RPA modes and orbital contractions, Eqs. (1)-(3).
!> \param fm_S RI factors B_P,ia for occupied-virtual transitions.
!> \param eigenval SCF orbital energies in atomic units.
!> \param homo Number of occupied orbitals.
!> \param gw GW settings and static exchange correction.
!> \param para_env Parallel environment for distributed matrices and reductions.
!> \param modes Distributed RPA modes and orbital contractions.
! **************************************************************************************************
   SUBROUTINE prepare_exact_rpa_modes(fm_S, eigenval, homo, gw, para_env, modes)
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_S
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: eigenval
      INTEGER, INTENT(IN)                                :: homo
      TYPE(ri_g0w0_type), INTENT(IN)                     :: gw
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(exact_rpa_modes_type), INTENT(OUT)            :: modes

      INTEGER                                            :: nmo, nri, ntrans
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct

      nmo = SIZE(eigenval)
      nri = fm_S%matrix_struct%nrow_global
      ntrans = homo*(nmo - homo)
      IF (homo < 1 .OR. homo >= nmo) CPABORT("EXACT_RPA_DIAG needs occupied and virtual orbitals")
      IF (gw%exact_rpa_diag%broadening_eta <= 0.0_dp) CPABORT("BROADENING_ETA must be positive")
      IF (gw%do_hedin_shift) CPABORT("HEDIN_SHIFT is not supported with EXACT_RPA_DIAG")
      ! no quasiparticle equation is solved with PEAK_WEIGHTED_GW: CROSSING_SEARCH is not used there
      IF (.NOT. gw%peak_weighted%enabled .AND. &
          gw%crossing_search /= ri_rpa_g0w0_crossing_z_shot .AND. &
          gw%crossing_search /= ri_rpa_g0w0_crossing_newton) THEN
         CPABORT("EXACT_RPA_DIAG supports CROSSING_SEARCH Z_SHOT or NEWTON")
      END IF
      CALL diagonalize_full_rpa(fm_S, eigenval, homo, nmo - homo, nri, &
                                modes%fm_T, modes%fm_U, modes%excitation_sq)
      NULLIFY (fm_struct)
      CALL cp_fm_struct_create(fm_struct, context=fm_S%matrix_struct%context, &
                               nrow_global=nri, ncol_global=nmo, para_env=para_env)
      CALL cp_fm_create(modes%fm_nm, fm_struct)
      CALL cp_fm_struct_release(fm_struct)
      NULLIFY (fm_struct)
      CALL cp_fm_struct_create(fm_struct, context=fm_S%matrix_struct%context, &
                               nrow_global=nmo, ncol_global=ntrans, para_env=para_env)
      CALL cp_fm_create(modes%fm_G, fm_struct)
      CALL cp_fm_create(modes%fm_H, fm_struct)
      CALL cp_fm_struct_release(fm_struct)

   END SUBROUTINE prepare_exact_rpa_modes

! **************************************************************************************************
!> \brief Contract the RI orbital pair with the RPA modes, Eq. (3), for one output orbital.
!> \param fm_S_gw RI factors B_P,nm for GW orbital pairs.
!> \param ilevel Index of the output orbital n.
!> \param modes Distributed RPA modes and orbital contractions.
! **************************************************************************************************
   SUBROUTINE contract_exact_rpa_orbital(fm_S_gw, ilevel, modes)
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_S_gw
      INTEGER, INTENT(IN)                                :: ilevel
      TYPE(exact_rpa_modes_type), INTENT(INOUT)          :: modes

      CHARACTER(LEN=*), PARAMETER :: routineN = 'contract_exact_rpa_orbital'

      INTEGER                                            :: handle, nmo, nri, ntrans

      CALL timeset(routineN, handle)

      nmo = modes%fm_nm%matrix_struct%ncol_global
      nri = modes%fm_nm%matrix_struct%nrow_global
      ntrans = SIZE(modes%excitation_sq)
      CALL cp_fm_to_fm_submat_general(fm_S_gw, modes%fm_nm, nri, nmo, 1, &
                                      (ilevel - 1)*nmo + 1, 1, 1, modes%fm_T%matrix_struct%context)
      ! G_m,ia = Σ_P B_P,nm T_P,ia; H_ms = Σ_ia G_m,ia U_ia,s.
      CALL parallel_gemm('T', 'N', nmo, ntrans, nri, 1.0_dp, modes%fm_nm, modes%fm_T, 0.0_dp, modes%fm_G)
      CALL parallel_gemm('N', 'N', nmo, ntrans, ntrans, 1.0_dp, modes%fm_G, modes%fm_U, 0.0_dp, modes%fm_H)

      CALL timestop(handle)

   END SUBROUTINE contract_exact_rpa_orbital

! **************************************************************************************************
!> \brief Evaluate Eq. (4) and its real-frequency derivative from distributed pole residues.
!> \param modes Distributed RPA modes and orbital contractions.
!> \param eigenval SCF orbital energies in atomic units.
!> \param homo Number of occupied orbitals.
!> \param eta Positive broadening in atomic units.
!> \param omega Real-frequency evaluation points in atomic units.
!> \param para_env Parallel environment for distributed matrices and reductions.
!> \param sigma Complex correlation self-energy in atomic units.
!> \param derivative Derivative of the real self-energy with respect to frequency.
! **************************************************************************************************
   SUBROUTINE evaluate_exact_rpa(modes, eigenval, homo, eta, omega, para_env, sigma, derivative)
      TYPE(exact_rpa_modes_type), INTENT(IN)             :: modes
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: eigenval
      INTEGER, INTENT(IN)                                :: homo
      REAL(KIND=dp), INTENT(IN)                          :: eta
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: omega
      TYPE(mp_para_env_type), POINTER                    :: para_env
      COMPLEX(KIND=dp), DIMENSION(:), INTENT(OUT)        :: sigma
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: derivative

      CHARACTER(LEN=*), PARAMETER :: routineN = 'evaluate_exact_rpa'

      INTEGER                                            :: handle, icol, im, irow, is, iw, ncol, &
                                                            nrow
      INTEGER, DIMENSION(:), POINTER                     :: cols, rows
      REAL(KIND=dp)                                      :: denominator, excitation, pole, residue, x

      CALL timeset(routineN, handle)

      sigma = CMPLX(0.0_dp, 0.0_dp, KIND=dp)
      derivative = 0.0_dp
      CALL cp_fm_get_info(modes%fm_H, nrow_local=nrow, ncol_local=ncol, &
                          row_indices=rows, col_indices=cols)
      DO icol = 1, ncol
         is = cols(icol)
         excitation = SQRT(modes%excitation_sq(is))
         DO irow = 1, nrow
            im = rows(irow)
            residue = 2.0_dp*modes%fm_H%local_data(irow, icol)**2/excitation
            pole = eigenval(im) - MERGE(excitation, -excitation, im <= homo)
            DO iw = 1, SIZE(omega)
               x = omega(iw) - pole
               denominator = x*x + eta*eta
               sigma(iw) = sigma(iw) + residue*CMPLX(x, -eta, KIND=dp)/denominator
               ! d Re Σ/dω = Σ_ms R_nm,s (η²-x²)/(x²+η²)².
               derivative(iw) = derivative(iw) + residue*(eta*eta - x*x)/denominator**2
            END DO
         END DO
      END DO
      CALL para_env%sum(sigma)
      CALL para_env%sum(derivative)

      CALL timestop(handle)

   END SUBROUTINE evaluate_exact_rpa

! **************************************************************************************************
!> \brief Solve the quasiparticle equation (5), or its Z_SHOT linearization at ε_n.
!> \param modes Distributed RPA modes and orbital contractions.
!> \param eigenval SCF orbital energies in atomic units.
!> \param homo Number of occupied orbitals.
!> \param ilevel Index of the output orbital n.
!> \param gw GW settings and static exchange correction.
!> \param para_env Parallel environment for distributed matrices and reductions.
!> \param sigma_qp Correlation self-energy used in the quasiparticle update.
!> \param z_qp Factor multiplying the quasiparticle energy correction.
!> \param derivative_qp Real self-energy derivative used in the linearized update.
! **************************************************************************************************
   SUBROUTINE solve_exact_rpa_qp(modes, eigenval, homo, ilevel, gw, para_env, sigma_qp, z_qp, derivative_qp)
      TYPE(exact_rpa_modes_type), INTENT(IN)             :: modes
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: eigenval
      INTEGER, INTENT(IN)                                :: homo, ilevel
      TYPE(ri_g0w0_type), INTENT(IN)                     :: gw
      TYPE(mp_para_env_type), POINTER                    :: para_env
      REAL(KIND=dp), INTENT(OUT)                         :: sigma_qp, z_qp, derivative_qp

      COMPLEX(KIND=dp)                                   :: sigma(1)
      REAL(KIND=dp)                                      :: delta_x, derivative(1), omega

      delta_x = gw%vec_Sigma_x_minus_vxc_gw(ilevel, 1, 1)
      CALL evaluate_exact_rpa(modes, eigenval, homo, gw%exact_rpa_diag%broadening_eta, &
                              [eigenval(ilevel)], para_env, sigma, derivative)
      sigma_qp = REAL(sigma(1), dp)
      derivative_qp = derivative(1)
      z_qp = 1.0_dp/(1.0_dp - derivative_qp)
      IF (gw%crossing_search == ri_rpa_g0w0_crossing_z_shot) RETURN
      omega = (eigenval(ilevel) - derivative_qp*eigenval(ilevel) + sigma_qp + delta_x)*z_qp
      CALL get_sigma_c_newton(sigma_qp, eigenval(ilevel), delta_x, omega, &
                              modes=modes, eigenval=eigenval, homo=homo, &
                              eta=gw%exact_rpa_diag%broadening_eta, para_env=para_env)
      z_qp = 1.0_dp
      derivative_qp = 0.0_dp

   END SUBROUTINE solve_exact_rpa_qp

! **************************************************************************************************
!> \brief Use Eq. (4) on the GW_DOS grid and the existing orbital/summed-spectrum output selection.
!> \param modes Distributed RPA modes and orbital contractions.
!> \param eigenval SCF orbital energies in atomic units.
!> \param homo Number of occupied orbitals.
!> \param ilevel Index of the output orbital n.
!> \param gw GW settings and static exchange correction.
!> \param para_env Parallel environment for distributed matrices and reductions.
!> \param unit_nr Main output unit; nonpositive values disable text output.
!> \param spectral Summed orbital spectral function on the GW_DOS grid.
!> \param eigenval_g Optional orbital energies in G of a peak-weighted evGW0 cycle. Only the summed
!>        spectrum is accumulated then: the orbital files of these cycles are written on the frequency
!>        grids of the spectral means by exact_rpa_peak_weighted_energy.
! **************************************************************************************************
   SUBROUTINE exact_rpa_orbital_spectrum(modes, eigenval, homo, ilevel, gw, para_env, unit_nr, spectral, &
                                         eigenval_g)
      TYPE(exact_rpa_modes_type), INTENT(IN)             :: modes
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: eigenval
      INTEGER, INTENT(IN)                                :: homo, ilevel
      TYPE(ri_g0w0_type), INTENT(IN)                     :: gw
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(IN)                                :: unit_nr
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(INOUT)                                   :: spectral
      REAL(KIND=dp), DIMENSION(:), INTENT(IN), OPTIONAL  :: eigenval_g

      COMPLEX(KIND=dp), ALLOCATABLE                      :: sigma(:)
      INTEGER                                            :: iw, nfreq
      LOGICAL                                            :: write_orbital
      REAL(KIND=dp)                                      :: delta_x, gamma
      REAL(KIND=dp), ALLOCATABLE                         :: derivative(:), omega(:)

      write_orbital = (gw%print_self_energy .OR. gw%max_level_self_energy > 0) .AND. ilevel >= gw%min_level_self_energy .AND. &
                      (gw%max_level_self_energy == 0 .OR. ilevel <= gw%max_level_self_energy)
      IF (PRESENT(eigenval_g)) write_orbital = .FALSE.
      IF (.NOT. ALLOCATED(spectral)) THEN
         IF (write_orbital) CPABORT("PRINT_SELF_ENERGY requires a positive PRINT/GW_DOS/STEP")
         RETURN
      END IF
      nfreq = SIZE(spectral)
      ALLOCATE (omega(nfreq), derivative(nfreq), sigma(nfreq))
      omega(:) = [(gw%dos_lower + (iw - 1)*gw%dos_prec, iw=1, nfreq)]
      IF (PRESENT(eigenval_g)) THEN
         ! poles of G at eigenval_g; RPA modes and the bare term eigenval(ilevel) are those of the SCF reference
         CALL evaluate_exact_rpa(modes, eigenval_g, homo, gw%exact_rpa_diag%broadening_eta, &
                                 omega, para_env, sigma, derivative)
      ELSE
         CALL evaluate_exact_rpa(modes, eigenval, homo, gw%exact_rpa_diag%broadening_eta, &
                                 omega, para_env, sigma, derivative)
      END IF
      IF (write_orbital .AND. unit_nr > 0) THEN
         CALL write_gw_level_self_energy(ilevel, 1, 'EXACT_RPA_DIAG', eigenval(ilevel), &
                                         gw%vec_Sigma_x_minus_vxc_gw(ilevel, 1, 1), gw%dos_eta, &
                                         omega*evolt, REAL(sigma, dp), AIMAG(sigma), .TRUE.)
      END IF
      IF (ilevel >= gw%dos_min .AND. (gw%dos_max == 0 .OR. ilevel <= gw%dos_max)) THEN
         delta_x = gw%vec_Sigma_x_minus_vxc_gw(ilevel, 1, 1)
         DO iw = 1, nfreq
            gamma = gw%dos_eta - AIMAG(sigma(iw))
            spectral(iw) = spectral(iw) + gamma/ &
                           ((omega(iw) - eigenval(ilevel) - delta_x - REAL(sigma(iw), dp))**2 + gamma**2)
         END DO
      END IF

   END SUBROUTINE exact_rpa_orbital_spectrum

! **************************************************************************************************
!> \brief One cycle of peak-weighted evGW0: spectral means of all corrected orbitals from fixed RPA modes.
!> \param fm_S_gw RI factors B_P,nm for GW orbital pairs.
!> \param modes RPA modes of the SCF reference (W0); only the one-orbital workspaces are overwritten.
!> \param eigenval_scf SCF orbital energies in atomic units: bare Dyson term of every orbital.
!> \param eigenval_g Orbital energies in G of this cycle in atomic units; the same for all orbitals.
!>        The frequency grid of an orbital is centered on its own entry.
!> \param homo Number of occupied orbitals.
!> \param gw GW settings and static exchange correction.
!> \param para_env Parallel environment for distributed matrices and reductions.
!> \param unit_nr Main output unit; nonpositive values disable text output.
!> \param gw_cycle Index of the evGW0 cycle.
!> \param peak_weighted_energies Spectral means of the corrected orbitals in atomic units, by orbital
!>        index.
!> \param spectral Summed orbital spectral function on the GW_DOS grid.
! **************************************************************************************************
   SUBROUTINE compute_exact_rpa_peak_weighted(fm_S_gw, modes, eigenval_scf, eigenval_g, homo, gw, para_env, &
                                              unit_nr, gw_cycle, peak_weighted_energies, spectral)
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_S_gw
      TYPE(exact_rpa_modes_type), INTENT(INOUT)          :: modes
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: eigenval_scf, eigenval_g
      INTEGER, INTENT(IN)                                :: homo
      TYPE(ri_g0w0_type), INTENT(IN)                     :: gw
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(IN)                                :: unit_nr, gw_cycle
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: peak_weighted_energies
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(INOUT)                                   :: spectral

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_exact_rpa_peak_weighted'

      INTEGER                                            :: handle, ilevel, nhalf

      CALL timeset(routineN, handle)

      CALL peak_weighted_grid_size(gw%peak_weighted%exponent, gw%peak_weighted%energy_step, &
                                   gw%peak_weighted%energy_window, nhalf)
      IF (unit_nr > 0 .AND. gw_cycle == 1) THEN
         WRITE (unit_nr, '(T3,A)') 'GW| Self-energy method: EXACT_RPA_DIAG'
         WRITE (unit_nr, '(T3,A,T74,I7)') 'GW| RPA matrix dimension:', homo*(SIZE(eigenval_scf) - homo)
         WRITE (unit_nr, '(T3,A,T69,F12.5)') 'GW| Self-energy broadening eta [eV]:', &
            gw%exact_rpa_diag%broadening_eta*evolt
         IF (gw%iter_sc_GW0 == 1) THEN
            WRITE (unit_nr, '(T3,A)') 'GW| Orbital energies: PEAK_WEIGHTED_GW spectral means, one cycle (G0W0)'
         ELSE
            WRITE (unit_nr, '(T3,A)') 'GW| Energies in G: PEAK_WEIGHTED_GW spectral means, W0 fixed'
         END IF
         WRITE (unit_nr, '(T3,A)') 'GW| Peak-weighting grids: centered on the orbital energies in G'
         WRITE (unit_nr, '(T3,A,T69,F12.5)') 'GW| Peak-weighting exponent:', gw%peak_weighted%exponent
         WRITE (unit_nr, '(T3,A,T69,F12.5)') 'GW| Peak-weighting Green-function broadening [eV]:', &
            gw%exact_rpa_diag%broadening_eta*evolt
         WRITE (unit_nr, '(T3,A,T69,F12.5)') 'GW| Peak-weighting energy step [eV]:', &
            gw%peak_weighted%energy_step*evolt
         WRITE (unit_nr, '(T3,A,T69,F12.5)') 'GW| Peak-weighting energy window [eV]:', &
            gw%peak_weighted%energy_window*evolt
         WRITE (unit_nr, '(T3,A,T74,I7)') 'GW| Peak-weighting grid points per orbital:', 2*nhalf + 1
      END IF
      ! The grids move with the orbital energies. A step that does not resolve the broadening makes the
      ! trapezoidal means depend on the position of the grid points relative to the peaks.
      IF (gw_cycle == 1 .AND. gw%peak_weighted%energy_step > 0.5_dp*gw%exact_rpa_diag%broadening_eta) THEN
         CALL cp_warn(__LOCATION__, "PEAK_WEIGHTED_GW: ENERGY_STEP is larger than half of "// &
                      "EXACT_RPA_DIAG/BROADENING_ETA. The frequency grids follow the orbital energies; "// &
                      "with such a step the spectral means depend on the position of the grid and the "// &
                      "cycles may not converge.")
      END IF
      DO ilevel = 1, SIZE(peak_weighted_energies)
         CALL contract_exact_rpa_orbital(fm_S_gw, ilevel, modes)
         CALL exact_rpa_peak_weighted_energy(modes, eigenval_scf, eigenval_g, homo, ilevel, nhalf, gw, &
                                             para_env, unit_nr, gw_cycle, peak_weighted_energies(ilevel))
         ! optional summed spectrum on the PRINT/GW_DOS grid; it does not enter the means
         CALL exact_rpa_orbital_spectrum(modes, eigenval_scf, homo, ilevel, gw, para_env, unit_nr, spectral, &
                                         eigenval_g=eigenval_g)
      END DO

      CALL timestop(handle)

   END SUBROUTINE compute_exact_rpa_peak_weighted

! **************************************************************************************************
!> \brief Evaluate Eq. (4) on a frequency grid, real and imaginary part separately and without the
!>        frequency derivative. The loop over blocks of grid points is threaded; every grid point
!>        accumulates the poles in the same order for any number of threads.
!> \param modes Distributed RPA modes and orbital contractions.
!> \param eigenval Orbital energies in G in atomic units.
!> \param homo Number of occupied orbitals.
!> \param eta Positive broadening in atomic units.
!> \param omega Real-frequency evaluation points in atomic units.
!> \param para_env Parallel environment for distributed matrices and reductions.
!> \param sigma_re Real part of the correlation self-energy in atomic units.
!> \param sigma_im Imaginary part of the correlation self-energy in atomic units.
! **************************************************************************************************
   SUBROUTINE evaluate_exact_rpa_grid(modes, eigenval, homo, eta, omega, para_env, sigma_re, sigma_im)
      TYPE(exact_rpa_modes_type), INTENT(IN)             :: modes
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: eigenval
      INTEGER, INTENT(IN)                                :: homo
      REAL(KIND=dp), INTENT(IN)                          :: eta
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: omega
      TYPE(mp_para_env_type), POINTER                    :: para_env
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: sigma_re, sigma_im

      CHARACTER(LEN=*), PARAMETER :: routineN = 'evaluate_exact_rpa_grid'
      INTEGER, PARAMETER                                 :: block_size = 512

      INTEGER                                            :: first, handle, iblock, icol, im, irow, &
                                                            is, iw, last, nblock, ncol, nfreq, nrow
      INTEGER, DIMENSION(:), POINTER                     :: cols, rows
      REAL(KIND=dp)                                      :: eta_sq, excitation, pole, residue, &
                                                            weight, x

      CALL timeset(routineN, handle)

      nfreq = SIZE(omega)
      nblock = (nfreq + block_size - 1)/block_size
      eta_sq = eta*eta
      CALL cp_fm_get_info(modes%fm_H, nrow_local=nrow, ncol_local=ncol, &
                          row_indices=rows, col_indices=cols)
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
!$OMP             SHARED(nblock, nfreq, ncol, nrow, cols, rows, modes, eigenval, homo, eta, eta_sq) &
!$OMP             SHARED(omega, sigma_re, sigma_im) &
!$OMP             PRIVATE(iblock, first, last, icol, is, excitation, irow, im, residue, pole, iw, x) &
!$OMP             PRIVATE(weight)
      DO iblock = 1, nblock
         first = (iblock - 1)*block_size + 1
         last = MIN(iblock*block_size, nfreq)
         sigma_re(first:last) = 0.0_dp
         sigma_im(first:last) = 0.0_dp
         DO icol = 1, ncol
            is = cols(icol)
            excitation = SQRT(modes%excitation_sq(is))
            DO irow = 1, nrow
               im = rows(irow)
               residue = 2.0_dp*modes%fm_H%local_data(irow, icol)**2/excitation
               pole = eigenval(im) - MERGE(excitation, -excitation, im <= homo)
               DO iw = first, last
                  x = omega(iw) - pole
                  weight = residue/(x*x + eta_sq)
                  sigma_re(iw) = sigma_re(iw) + weight*x
                  sigma_im(iw) = sigma_im(iw) - weight*eta
               END DO
            END DO
         END DO
      END DO
!$OMP END PARALLEL DO
      CALL para_env%sum(sigma_re)
      CALL para_env%sum(sigma_im)

      CALL timestop(handle)

   END SUBROUTINE evaluate_exact_rpa_grid

! **************************************************************************************************
!> \brief Spectral mean of one orbital, E = ∫ω A_n(ω)^γ dω / ∫A_n(ω)^γ dω, by the trapezoidal rule on
!>        the equidistant grid E_n - W/2, ..., E_n, ..., E_n + W/2 around the energy E_n of this
!>        orbital in the incoming G, which is its SCF energy ε_n in the first cycle.
!>        A_n(ω) = Γ/π/((ω-ε_n-Δ_x-Re Σ(ω))²+Γ²) with Γ = η - Im Σ(ω); Σ has the poles of G at eigenval_g
!>        and the bare term ε_n + Δ_x stays at its SCF value. The orbital file of PRINT_SELF_ENERGY
!>        is written on the same grid.
!> \param modes Distributed RPA modes (W0) and the contraction of orbital ilevel.
!> \param eigenval_scf SCF orbital energies in atomic units: bare Dyson term.
!> \param eigenval_g Orbital energies in G of this cycle in atomic units; entry ilevel is the grid
!>        center.
!> \param homo Number of occupied orbitals.
!> \param ilevel Index of the output orbital n.
!> \param nhalf Number of grid intervals between the center and either end of the frequency grid.
!> \param gw GW settings and static exchange correction.
!> \param para_env Parallel environment for distributed matrices and reductions.
!> \param unit_nr Main output unit; nonpositive values disable file output.
!> \param gw_cycle Index of the evGW0 cycle, for the name of the orbital file.
!> \param e_peak_weighted Spectral mean in atomic units.
! **************************************************************************************************
   SUBROUTINE exact_rpa_peak_weighted_energy(modes, eigenval_scf, eigenval_g, homo, ilevel, nhalf, gw, &
                                             para_env, unit_nr, gw_cycle, e_peak_weighted)
      TYPE(exact_rpa_modes_type), INTENT(IN)             :: modes
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: eigenval_scf, eigenval_g
      INTEGER, INTENT(IN)                                :: homo, ilevel, nhalf
      TYPE(ri_g0w0_type), INTENT(IN)                     :: gw
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(IN)                                :: unit_nr, gw_cycle
      REAL(KIND=dp), INTENT(OUT)                         :: e_peak_weighted

      CHARACTER(LEN=12)                                  :: label
      INTEGER                                            :: nfreq
      LOGICAL                                            :: valid
      REAL(KIND=dp)                                      :: center, delta_x, eta
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: omega, sigma_im, sigma_re

      nfreq = 2*nhalf + 1
      ALLOCATE (omega(nfreq), sigma_re(nfreq), sigma_im(nfreq))
      ! The grid follows the orbital: it is centered on the energy of this orbital in the incoming G,
      ! the SCF energy in the first cycle. Grid point nhalf+1 is that energy itself.
      center = eigenval_g(ilevel)
      CALL peak_weighted_grid(center, gw%peak_weighted%energy_step, nhalf, omega)
      ! one broadening η for the poles of Σ and for G; Γ = η - Im Σ > 0 for the retarded self-energy
      eta = gw%exact_rpa_diag%broadening_eta
      CALL evaluate_exact_rpa_grid(modes, eigenval_g, homo, eta, omega, para_env, sigma_re, sigma_im)
      ! the bare term of the Dyson equation stays at the SCF energy in all cycles
      delta_x = gw%vec_Sigma_x_minus_vxc_gw(ilevel, 1, 1)
      CALL peak_weighted_mean(omega, center, eigenval_scf(ilevel), delta_x, sigma_re, sigma_im, eta, &
                              gw%peak_weighted%exponent, e_peak_weighted, valid)
      ! no fallback: a weight integral that is not positive or a mean that is not finite stops the
      ! calculation
      IF (.NOT. valid) THEN
         WRITE (label, '(I0)') ilevel
         CALL cp_abort(__LOCATION__, "PEAK_WEIGHTED_GW: no valid spectral mean for MO "//TRIM(label))
      END IF
      ! the orbital file holds the self-energy and the spectral function on the grid of the mean
      IF (unit_nr > 0 .AND. (gw%print_self_energy .OR. gw%max_level_self_energy > 0) .AND. &
          ilevel >= gw%min_level_self_energy .AND. &
          (gw%max_level_self_energy == 0 .OR. ilevel <= gw%max_level_self_energy)) THEN
         CALL write_gw_level_self_energy(ilevel, gw_cycle, 'EXACT_RPA_DIAG', eigenval_scf(ilevel), delta_x, &
                                         eta, omega*evolt, sigma_re, sigma_im, .TRUE.)
      END IF

   END SUBROUTINE exact_rpa_peak_weighted_energy

! **************************************************************************************************
!> \brief Print the spectral means of one peak-weighted evGW0 cycle and use them as energies in G of
!>        the next cycle. All means were evaluated with the incoming energies; they replace the
!>        energies of the corrected MOs together and by MO index. Energies are not sorted, clipped or
!>        skipped and occupations stay as in the SCF reference, also if levels invert. Virtual MOs
!>        without correction keep their own SCF energies.
!> \param peak_weighted_energies Spectral means of the corrected MOs 1, ..., homo+gw_corr_lev_virt in
!>        atomic units.
!> \param one_shot_energies Spectral means of the first cycle: set in the first cycle, printed later.
!> \param Eigenval Orbital energies in G: incoming energies on entry, energies of the next cycle on exit.
!> \param Eigenval_last Incoming orbital energies in G on exit.
!> \param Eigenval_scf SCF orbital energies in atomic units.
!> \param gw_corr_lev_virt Number of corrected virtual MOs.
!> \param homo Number of occupied orbitals, all of them corrected.
!> \param gw GW settings: convergence threshold and the request for the energy file.
!> \param unit_nr Main output unit; nonpositive values disable text output.
!> \param gw_cycle Index of the evGW0 cycle.
!> \param converged Whether the largest absolute update is smaller than EPS_ITER (strictly).
!> \param max_update Largest absolute update of a corrected MO in atomic units.
! **************************************************************************************************
   SUBROUTINE print_and_update_peak_weighted(peak_weighted_energies, one_shot_energies, Eigenval, &
                                             Eigenval_last, Eigenval_scf, gw_corr_lev_virt, homo, gw, &
                                             unit_nr, gw_cycle, converged, max_update)
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: peak_weighted_energies
      REAL(KIND=dp), DIMENSION(:), INTENT(INOUT)         :: one_shot_energies, Eigenval, &
                                                            Eigenval_last
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: Eigenval_scf
      INTEGER, INTENT(IN)                                :: gw_corr_lev_virt, homo
      TYPE(ri_g0w0_type), INTENT(IN)                     :: gw
      INTEGER, INTENT(IN)                                :: unit_nr, gw_cycle
      LOGICAL, INTENT(OUT)                               :: converged
      REAL(KIND=dp), INTENT(OUT)                         :: max_update

      CHARACTER(LEN=*), PARAMETER :: energy_file = 'GW_peak_weighted_energies.dat'
      INTEGER, PARAMETER                                 :: max_print_inversions = 20

      CHARACTER(4)                                       :: occ_virt
      INTEGER                                            :: i_occ, i_virt, iunit, n_corr, &
                                                            n_inversions, n_level, nmo
      LOGICAL                                            :: one_shot
      REAL(KIND=dp)                                      :: gap

      nmo = SIZE(Eigenval)
      n_corr = homo + gw_corr_lev_virt
      CPASSERT(SIZE(peak_weighted_energies) == n_corr)
      CPASSERT(SIZE(one_shot_energies) == n_corr)
      CPASSERT(n_corr <= nmo)

      Eigenval_last(:) = Eigenval(:)
      Eigenval(1:n_corr) = peak_weighted_energies(1:n_corr)
      Eigenval(n_corr + 1:nmo) = Eigenval_scf(n_corr + 1:nmo)
      IF (gw_cycle == 1) one_shot_energies(:) = peak_weighted_energies(:)

      max_update = MAXVAL(ABS(Eigenval(1:n_corr) - Eigenval_last(1:n_corr)))
      converged = (max_update < gw%eps_iter)
      ! a single cycle is the one-shot calculation (peak-weighted G0W0)
      one_shot = (gw%iter_sc_GW0 == 1)

      ! Energies in the next G by SCF occupation: lowest of all virtual MOs, including those that
      ! keep their SCF energy, and highest of all occupied MOs
      i_occ = MAXLOC(Eigenval(1:homo), DIM=1)
      i_virt = homo + MINLOC(Eigenval(homo + 1:nmo), DIM=1)
      gap = Eigenval(i_virt) - Eigenval(i_occ)

      IF (unit_nr > 0) THEN
         IF (gw_cycle == 1) THEN
            WRITE (unit_nr, *) ' '
            WRITE (unit_nr, '(T3,A)') '******************************************************************************'
            WRITE (unit_nr, '(T3,A)') '**                                                                          **'
            WRITE (unit_nr, '(T3,A)') '**                    PEAK-WEIGHTED GW ORBITAL ENERGIES                     **'
            WRITE (unit_nr, '(T3,A)') '**                                                                          **'
            WRITE (unit_nr, '(T3,A)') '******************************************************************************'
            WRITE (unit_nr, '(T3,A)') ' '
            IF (one_shot) THEN
               WRITE (unit_nr, '(T3,A)') 'The orbital energies are spectral means of the orbital spectral functions A_n,'
            ELSE
               WRITE (unit_nr, '(T3,A)') 'The energies in G are spectral means of the orbital spectral functions A_n,'
            END IF
            WRITE (unit_nr, '(T3,A)') ' '
            WRITE (unit_nr, '(T3,A)') '        E_pw = int w A_n(w)^EXPONENT dw / int A_n(w)^EXPONENT dw ,'
            WRITE (unit_nr, '(T3,A)') ' '
            IF (one_shot) THEN
               WRITE (unit_nr, '(T3,A)') 'on a frequency grid centered at E_SCF of orbital n. One cycle (G0W0): G and W'
               WRITE (unit_nr, '(T3,A)') 'are built from the SCF orbital energies. No quasiparticle equation is solved.'
            ELSE
               WRITE (unit_nr, '(T3,A)') 'on a frequency grid centered at the energy of orbital n in G, which is E_SCF'
               WRITE (unit_nr, '(T3,A)') 'in the first cycle. W0, the term E_SCF + Sigx - vxc and the occupations are'
               WRITE (unit_nr, '(T3,A)') 'fixed. E_pw of cycle 1 is the one-shot peak-weighted energy.'
            END IF
         END IF
         WRITE (unit_nr, *) ' '
         WRITE (unit_nr, '(T3,A)') '---------------------------------------'
         IF (one_shot) THEN
            WRITE (unit_nr, '(T3,A)') 'Peak-weighted G0W0 (one cycle)'
         ELSE
            WRITE (unit_nr, '(T3,A,I4)') 'Peak-weighted evGW0 cycle: ', gw_cycle
         END IF
         WRITE (unit_nr, '(T3,A)') '---------------------------------------'
         WRITE (unit_nr, '(T3,A)') ' '
         IF (one_shot) THEN
            WRITE (unit_nr, '(T3,A,T23,A,T46,A)') ' MO', 'E_SCF (eV)', 'E_pw (eV)'
         ELSE IF (gw_cycle == 1) THEN
            WRITE (unit_nr, '(T3,A,T23,A,T37,A)') ' MO', 'E_SCF (eV)', 'E_pw, cycle 1 (eV)'
         ELSE
            WRITE (unit_nr, '(T3,A,T23,A,T37,A,T57,A,I4,A)') ' MO', 'E_SCF (eV)', 'E_pw, cycle 1 (eV)', &
               'E_pw, cycle', gw_cycle, ' (eV)'
         END IF
         DO n_level = 1, n_corr
            occ_virt = 'vir'
            IF (n_level <= homo) occ_virt = 'occ'
            IF (gw_cycle == 1) THEN
               WRITE (unit_nr, '(T3,I4,3A,F18.3,F22.3)') n_level, ' ( ', occ_virt, ')', &
                  Eigenval_scf(n_level)*evolt, Eigenval(n_level)*evolt
            ELSE
               WRITE (unit_nr, '(T3,I4,3A,F18.3,2F22.3)') n_level, ' ( ', occ_virt, ')', &
                  Eigenval_scf(n_level)*evolt, one_shot_energies(n_level)*evolt, Eigenval(n_level)*evolt
            END IF
         END DO
         WRITE (unit_nr, '(T3,A)') ' '
         IF (gw_cycle == 1 .AND. n_corr < nmo) THEN
            IF (one_shot) THEN
               WRITE (unit_nr, '(T3,A,I6,A,I6,A)') 'Virtual MOs', n_corr + 1, ' to', nmo, &
                  ' are not corrected and keep E_SCF'
            ELSE
               WRITE (unit_nr, '(T3,A,I6,A,I6,A)') 'Virtual MOs', n_corr + 1, ' to', nmo, &
                  ' are not corrected and keep E_SCF in G'
            END IF
         END IF
         WRITE (unit_nr, '(T3,A,I5,A,I5,A,F18.3)') 'E(lowest virtual MO', i_virt, &
            ') - E(highest occupied MO', i_occ, ') (eV)', gap*evolt

         ! report every occupied MO above a virtual MO in the energies of the next G
         n_inversions = 0
         DO i_occ = 1, homo
            DO i_virt = homo + 1, nmo
               IF (Eigenval(i_virt) < Eigenval(i_occ)) THEN
                  n_inversions = n_inversions + 1
                  IF (n_inversions > max_print_inversions) CYCLE
                  WRITE (unit_nr, '(T3,A,I6,A,F12.3,A,I6,A,F12.3,A)') &
                     'Inversion: occ MO', i_occ, ' at', Eigenval(i_occ)*evolt, &
                     ' eV above vir MO', i_virt, ' at', Eigenval(i_virt)*evolt, ' eV'
               END IF
            END DO
         END DO
         IF (n_inversions > 0) THEN
            WRITE (unit_nr, '(T3,I8,A)') n_inversions, &
               ' occ/vir level inversions; MO indices and occupations are kept'
         END IF
         IF (converged .AND. .NOT. one_shot) THEN
            WRITE (unit_nr, '(T3,A)') ' '
            WRITE (unit_nr, '(T3,A,I4)') 'Peak-weighted evGW0 converged in cycle', gw_cycle
         END IF
         WRITE (unit_nr, *) ' '
         WRITE (unit_nr, '(T3,A)') '------------------------------------------------------------------------------'

         ! record of every cycle with 14 significant digits for tests and post-processing
         IF (gw%peak_weighted%print_energies) THEN
            IF (gw_cycle == 1) THEN
               CALL open_file(energy_file, unit_number=iunit, file_status='REPLACE', file_action='WRITE')
               IF (one_shot) THEN
                  WRITE (iunit, '(A)') '# Peak-weighted G0W0 orbital energies in eV, one cycle'
               ELSE
                  WRITE (iunit, '(A)') '# Peak-weighted evGW0 orbital energies in eV, appended after every cycle'
               END IF
               WRITE (iunit, '(A,T24,ES21.13)') '# Exponent:', gw%peak_weighted%exponent
               WRITE (iunit, '(A,T24,ES21.13)') '# Energy_step_eV:', gw%peak_weighted%energy_step*evolt
               WRITE (iunit, '(A,T24,ES21.13)') '# Energy_window_eV:', gw%peak_weighted%energy_window*evolt
               WRITE (iunit, '(A,T24,ES21.13)') '# Broadening_eV:', gw%exact_rpa_diag%broadening_eta*evolt
               WRITE (iunit, '(A,T24,ES21.13)') '# EPS_ITER_eV:', gw%eps_iter*evolt
               WRITE (iunit, '(A,T24,ES21.13)') '# Hartree_in_eV:', evolt
               WRITE (iunit, '(A,3I8)') '# Corrected_MOs Occupied_MOs All_MOs:', n_corr, homo, nmo
               WRITE (iunit, '(A)') '# E_G is the energy of the MO in G of the cycle and the center of its grid'
               WRITE (iunit, '(A)') '# Cycle  MO occ  E_SCF_eV  E_G_eV  E_pw_eV'
            ELSE
               CALL open_file(energy_file, unit_number=iunit, file_status='OLD', file_action='WRITE', &
                              file_position='APPEND')
            END IF
            DO n_level = 1, n_corr
               occ_virt = 'vir'
               IF (n_level <= homo) occ_virt = 'occ'
               WRITE (iunit, '(I5,I7,1X,A3,3ES21.13)') gw_cycle, n_level, occ_virt, &
                  Eigenval_scf(n_level)*evolt, Eigenval_last(n_level)*evolt, Eigenval(n_level)*evolt
            END DO
            WRITE (iunit, '(A,I6,A,ES21.13)') '# Largest_update_eV cycle', gw_cycle, ':', max_update*evolt
            i_occ = MAXLOC(Eigenval(1:homo), DIM=1)
            i_virt = homo + MINLOC(Eigenval(homo + 1:nmo), DIM=1)
            WRITE (iunit, '(A,I6,A,ES21.13,2(A,I6))') '# Gap_eV cycle', gw_cycle, ':', gap*evolt, &
               '  vir MO', i_virt, '  occ MO', i_occ
            IF (converged .AND. .NOT. one_shot) WRITE (iunit, '(A,I6)') '# Converged in cycle', gw_cycle
            CALL close_file(iunit)
         END IF
      END IF

   END SUBROUTINE print_and_update_peak_weighted

! **************************************************************************************************
!> \brief Release distributed excitation modes and one-orbital contraction workspaces.
!> \param modes Distributed RPA modes and orbital contractions.
! **************************************************************************************************
   SUBROUTINE release_exact_rpa_modes(modes)
      TYPE(exact_rpa_modes_type), INTENT(INOUT)          :: modes

      CALL cp_fm_release(modes%fm_nm)
      CALL cp_fm_release(modes%fm_T)
      CALL cp_fm_release(modes%fm_G)
      CALL cp_fm_release(modes%fm_U)
      CALL cp_fm_release(modes%fm_H)
      DEALLOCATE (modes%excitation_sq)

   END SUBROUTINE release_exact_rpa_modes

! **************************************************************************************************
!> \brief Build and diagonalize the full singlet RPA matrix, Eqs. (1)-(2).
!> Columns q=(i-1)*virtual+a-homo map the occupied/virtual pair (i,a).
!> \param fm_S RI factors B_P,ia for occupied-virtual transitions.
!> \param eigenval SCF orbital energies in atomic units.
!> \param homo Number of occupied orbitals.
!> \param virtual Number of virtual orbitals.
!> \param dimen_RI Number of auxiliary RI functions.
!> \param fm_T Weighted RI factors T_P,ia from Eq. (1).
!> \param fm_U Eigenvectors U_ia,s of the squared RPA matrix.
!> \param excitation_sq Squared RPA excitation energies.
! **************************************************************************************************
   SUBROUTINE diagonalize_full_rpa(fm_S, eigenval, homo, virtual, dimen_RI, &
                                   fm_T, fm_U, excitation_sq)
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_S
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: eigenval
      INTEGER, INTENT(IN)                                :: homo, virtual, dimen_RI
      TYPE(cp_fm_type), INTENT(OUT)                      :: fm_T, fm_U
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: excitation_sq

      CHARACTER(LEN=*), PARAMETER :: routineN = 'diagonalize_full_rpa'

      INTEGER                                            :: diag_info, handle, ia, iocc, ivirt, &
                                                            ntrans
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: gap
      TYPE(bse_env_type)                                 :: rpa_env
      TYPE(cp_fm_type)                                   :: fm_C, fm_empty(0)

      CALL timeset(routineN, handle)

      ntrans = homo*virtual
      ALLOCATE (gap(ntrans), excitation_sq(ntrans))
      DO ia = 1, ntrans
         iocc = (ia - 1)/virtual + 1
         ivirt = MOD(ia - 1, virtual) + 1
         gap(ia) = eigenval(homo + ivirt) - eigenval(iocc)
      END DO
      IF (MINVAL(gap) <= 0.0_dp) THEN
         CALL cp_abort(__LOCATION__, "EXACT_RPA_DIAG requires positive DFT excitation gaps")
      END IF

      CALL cp_fm_create(fm_T, fm_S%matrix_struct)
      CALL cp_fm_column_scale(fm_T, SQRT(gap), source=fm_S)
      rpa_env%bse_spin_config = bse_singlet
      rpa_env%screening_method = bse_screening_rpa
      CALL create_B([fm_S], fm_empty, fm_C, [homo], [virtual], dimen_RI, -1, rpa_env)
      CALL create_hermitian_form_rpa(fm_C, gap)
      CALL cp_fm_create(fm_U, fm_C%matrix_struct)

      CALL choose_eigv_solver(fm_C, fm_U, excitation_sq, diag_info)
      IF (diag_info /= 0 .OR. MINVAL(excitation_sq) <= 0.0_dp) THEN
         CALL cp_abort(__LOCATION__, &
                       "Full-RPA diagonalization failed or has nonpositive excitation energies")
      END IF
      CALL cp_fm_release(fm_C)

      DEALLOCATE (gap)

      CALL timestop(handle)

   END SUBROUTINE diagonalize_full_rpa

! **************************************************************************************************
!> \brief Write the same orbital self-energy format for direct RPA and analytic continuation.
!> The orbital Green function uses the supplied SCF energy, exchange correction,
!> and correlation self-energy. For a direct retarded self-energy, its imaginary
!> part has the physical negative sign. The legacy Pade spectral convention uses
!> its magnitude because the continuation is not guaranteed to be causal.
!> \param ilevel Index of the output orbital n.
!> \param gw_cycle GW iteration index.
!> \param method Self-energy method label written to the file header.
!> \param scf_energy SCF energy of the output orbital in atomic units.
!> \param sigma_x_minus_vxc Static exchange correction in atomic units.
!> \param eta Positive broadening in atomic units.
!> \param frequency_ev Real-frequency grid in eV.
!> \param sigma_re Real correlation self-energy in atomic units.
!> \param sigma_im Imaginary correlation self-energy in atomic units.
!> \param retarded Use the retarded spectral-width convention.
!> \param output_spin Optional spin index for the output filename.
!> \param output_kpoint Optional k-point index for the output filename.
! **************************************************************************************************
   SUBROUTINE write_gw_level_self_energy(ilevel, gw_cycle, method, scf_energy, sigma_x_minus_vxc, &
                                         eta, frequency_ev, sigma_re, sigma_im, retarded, output_spin, output_kpoint)
      INTEGER, INTENT(IN)                                :: ilevel, gw_cycle
      CHARACTER(LEN=*), INTENT(IN)                       :: method
      REAL(KIND=dp), INTENT(IN)                          :: scf_energy, sigma_x_minus_vxc, eta
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: frequency_ev, sigma_re, sigma_im
      LOGICAL, INTENT(IN)                                :: retarded
      INTEGER, INTENT(IN), OPTIONAL                      :: output_spin, output_kpoint

      CHARACTER(LEN=128)                                 :: filename
      CHARACTER(LEN=64)                                  :: suffix
      INTEGER                                            :: iunit, iw
      REAL(KIND=dp)                                      :: gamma, omega, spectral_value

      IF (SIZE(frequency_ev) /= SIZE(sigma_re) .OR. SIZE(frequency_ev) /= SIZE(sigma_im)) THEN
         CALL cp_abort(__LOCATION__, "GW orbital self-energy arrays have different sizes")
      END IF
      CALL gw_self_energy_suffix(gw_cycle, output_spin, output_kpoint, suffix)
      WRITE (filename, '(A,I0,A)') 'GW_level_', ilevel, '_self_energy'//TRIM(suffix)//'.dat'
      CALL open_file(TRIM(filename), unit_number=iunit, file_status='REPLACE', file_action='WRITE')
      WRITE (iunit, '(A,I0)') '# Orbital: ', ilevel
      WRITE (iunit, '(A,I0)') '# GW_cycle: ', gw_cycle
      WRITE (iunit, '(A,A)') '# Method: ', TRIM(method)
      WRITE (iunit, '(A,ES19.10)') '# SCF_energy_eV: ', scf_energy*evolt
      WRITE (iunit, '(A,ES19.10)') '# Sigma_x_minus_vxc_eV: ', sigma_x_minus_vxc*evolt
      WRITE (iunit, '(A,ES19.10)') '# Green_broadening_eV: ', eta*evolt
      WRITE (iunit, '(A)') '# A_n = Gamma / (pi*((omega-epsilon_n-Delta_x-Re_Sigma_c)^2+Gamma^2))'
      IF (retarded) THEN
         WRITE (iunit, '(A)') '# Retarded self-energy; Gamma = eta - Im_Sigma_c'
      ELSE
         WRITE (iunit, '(A)') '# Pade fit; Gamma = eta + abs(Im_Sigma_c), as in GW_DOS'
         WRITE (iunit, '(A)') '# This magnitude convention does not guarantee a causal Pade fit.'
      END IF
      WRITE (iunit, '(A)') '# epsilon_n = SCF_energy; Delta_x = Sigma_x_minus_vxc; eta = Green_broadening'
      WRITE (iunit, '(A)') '# Real_frequency_eV Re_Sigma_c_eV Im_Sigma_c_eV A_n_1_per_eV'
      DO iw = 1, SIZE(frequency_ev)
         omega = frequency_ev(iw)/evolt
         gamma = eta + ABS(sigma_im(iw))
         IF (retarded) gamma = eta - sigma_im(iw)
         spectral_value = 0.0_dp
         IF (gamma > 0.0_dp) THEN
            spectral_value = gamma/((omega - scf_energy - sigma_x_minus_vxc - &
                                     sigma_re(iw))**2 + gamma**2)/(pi*evolt)
         END IF
         WRITE (iunit, '(4ES19.10)') frequency_ev(iw), sigma_re(iw)*evolt, &
            sigma_im(iw)*evolt, spectral_value
      END DO
      CALL close_file(iunit)

   END SUBROUTINE write_gw_level_self_energy

! **************************************************************************************************
!> \brief Distinguish GW iterations, spin channels and k points without changing the quantity name.
!> \param icycle GW iteration index for the output filename.
!> \param ispin Optional spin index for the output filename.
!> \param ikpoint Optional k-point index for the output filename.
!> \param suffix Filename suffix for iteration, spin and k point.
! **************************************************************************************************
   SUBROUTINE gw_self_energy_suffix(icycle, ispin, ikpoint, suffix)
      INTEGER, INTENT(IN)                                :: icycle
      INTEGER, INTENT(IN), OPTIONAL                      :: ispin, ikpoint
      CHARACTER(LEN=*), INTENT(OUT)                      :: suffix

      CHARACTER(LEN=24)                                  :: part

      suffix = ''
      IF (icycle > 1) THEN
         WRITE (part, '(A,I0)') '_cycle_', icycle
         suffix = TRIM(suffix)//TRIM(part)
      END IF
      IF (PRESENT(ispin)) THEN
         IF (ispin > 0) THEN
            WRITE (part, '(A,I0)') '_spin_', ispin
            suffix = TRIM(suffix)//TRIM(part)
         END IF
      END IF
      IF (PRESENT(ikpoint)) THEN
         IF (ikpoint > 0) THEN
            WRITE (part, '(A,I0)') '_kpoint_', ikpoint
            suffix = TRIM(suffix)//TRIM(part)
         END IF
      END IF

   END SUBROUTINE gw_self_energy_suffix

! **************************************************************************************************
!> \brief Preserve imaginary-frequency input and Pade fit side by side for continuation diagnosis.
!> The signed ξ grid is relative to the Fermi energy, as used to fit Σ_n^c(iξ).
!> \param ilevel Index of the output orbital n.
!> \param icycle GW iteration index for the output filename.
!> \param xi Signed imaginary-frequency grid relative to the Fermi energy.
!> \param sigma Complex correlation self-energy in atomic units.
!> \param nparam Number of Pade coefficients.
!> \param points Interpolation points of the Pade approximant.
!> \param coeff Coefficients of the Pade approximant.
!> \param ispin Optional spin index for the output filename.
!> \param ikpoint Optional k-point index for the output filename.
! **************************************************************************************************
   SUBROUTINE write_pade_fit_diagnostic(ilevel, icycle, xi, sigma, nparam, points, coeff, ispin, ikpoint)
      INTEGER, INTENT(IN)                                :: ilevel, icycle
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: xi
      COMPLEX(KIND=dp), DIMENSION(:), INTENT(IN)         :: sigma
      INTEGER, INTENT(IN)                                :: nparam
      COMPLEX(KIND=dp), DIMENSION(:), INTENT(IN)         :: points, coeff
      INTEGER, INTENT(IN), OPTIONAL                      :: ispin, ikpoint

      CHARACTER(LEN=128)                                 :: filename
      CHARACTER(LEN=64)                                  :: suffix
      COMPLEX(KIND=dp)                                   :: fitted
      INTEGER                                            :: iunit, iw

      CALL gw_self_energy_suffix(icycle, ispin, ikpoint, suffix)
      WRITE (filename, '(A,I0,A)') 'GW_level_', ilevel, &
         '_self_energy_analytic_continuation'//TRIM(suffix)//'.dat'
      CALL open_file(TRIM(filename), unit_number=iunit, file_status='REPLACE', file_action='WRITE')
      WRITE (iunit, '(A)') '# Analytic continuation (Pade); signed imaginary frequency relative to Fermi energy'
      WRITE (iunit, '(A)') '# xi_eV Re_Sigma_c_eV Im_Sigma_c_eV Re_fit_eV Im_fit_eV'
      DO iw = 1, SIZE(xi)
         CALL evaluate_pade_function(xi(iw), nparam, points, coeff, fitted, do_imag_freq=.TRUE.)
         WRITE (iunit, '(5ES16.7)') xi(iw)*evolt, REAL(sigma(iw))*evolt, &
            AIMAG(sigma(iw))*evolt, REAL(fitted)*evolt, AIMAG(fitted)*evolt
      END DO
      CALL close_file(iunit)

   END SUBROUTINE write_pade_fit_diagnostic

END MODULE rpa_gw
