!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Types and set/get functions for HFX
!> \par History
!>      04.2008 created [Manuel Guidon]
!>      05.2019 Moved erfc_cutoff to common/mathlib (A. Bussy)
!>      10.2025 Added gcc from basis_parameter and hfx_library option
!> \author Manuel Guidon
! **************************************************************************************************
MODULE hfx_types
   USE atomic_kind_types,               ONLY: atomic_kind_type,&
                                              get_atomic_kind,&
                                              get_atomic_kind_set
   USE basis_set_types,                 ONLY: allocate_gto_basis_set,&
                                              deallocate_gto_basis_set,&
                                              get_gto_basis_set,&
                                              gto_basis_set_p_type,&
                                              gto_basis_set_type
   USE bibliography,                    ONLY: bussy2023,&
                                              cite_reference,&
                                              guidon2008,&
                                              guidon2009
   USE cell_types,                      ONLY: cell_type,&
                                              get_cell,&
                                              plane_distance,&
                                              scaled_to_real
   USE cp_array_utils,                  ONLY: cp_1d_logical_p_type
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_release,&
                                              dbcsr_type
   USE cp_files,                        ONLY: close_file,&
                                              file_exists,&
                                              open_file
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_type
   USE cp_output_handling,              ONLY: cp_print_key_finished_output,&
                                              cp_print_key_unit_nr
   USE cp_units,                        ONLY: cp_unit_from_cp2k
   USE dbt_api,                         ONLY: &
        dbt_create, dbt_default_distvec, dbt_destroy, dbt_distribution_destroy, &
        dbt_distribution_new, dbt_distribution_type, dbt_mp_dims_create, dbt_pgrid_create, &
        dbt_pgrid_destroy, dbt_pgrid_type, dbt_type
   USE four_center_integral_interface,  ONLY: four_center_integral_cleanup,&
                                              four_center_integral_context_type,&
                                              four_center_integral_init
   USE four_center_integral_preparation,ONLY: prepare_eri4_contraction
   USE four_center_integral_types,      ONLY: eri4_contraction_type,&
                                              eri4_pgf_image_type,&
                                              hfx_cell_type => eri4_cell_type,&
                                              hfx_pgf_list => eri4_pgf_pair_type,&
                                              hfx_screen_coeff_type => eri4_screen_coeff_type
   USE hfx_helpers,                     ONLY: count_cells_perd,&
                                              next_image_cell_perd
   USE hfx_ri_rs_types,                 ONLY: hfx_ri_rs_gamma_release,&
                                              hfx_ri_rs_gamma_type,&
                                              hfx_ri_rs_kp_release,&
                                              hfx_ri_rs_kp_type
   USE input_constants,                 ONLY: &
        do_hfx_auto_shells, do_potential_coulomb, do_potential_gaussian, do_potential_id, &
        do_potential_long, do_potential_mix_cl, do_potential_mix_cl_trunc, do_potential_mix_lg, &
        do_potential_short, do_potential_truncated, hfx_ri_do_2c_diag, hfx_ri_do_2c_iter
   USE input_cp2k_hfx,                  ONLY: ri_mo,&
                                              ri_pmat
   USE input_section_types,             ONLY: section_vals_get,&
                                              section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE integral_library_types,          ONLY: compare_potential_types,&
                                              coulomb_operator_type,&
                                              hfx_potential_type => coulomb_operator_type
   USE kinds,                           ONLY: default_path_length,&
                                              default_string_length,&
                                              dp,&
                                              int_8
   USE machine,                         ONLY: m_chdir,&
                                              m_getcwd
   USE mathlib,                         ONLY: erfc_cutoff
   USE message_passing,                 ONLY: mp_cart_type,&
                                              mp_para_env_type
   USE orbital_pointers,                ONLY: nco,&
                                              ncoset,&
                                              nso
   USE particle_methods,                ONLY: get_particle_set
   USE particle_types,                  ONLY: particle_type
   USE physcon,                         ONLY: a_bohr
   USE qs_integral_utils,               ONLY: basis_set_list_setup
   USE qs_interactions,                 ONLY: init_interaction_radii_orb_basis
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              get_qs_kind_set,&
                                              qs_kind_type
   USE qs_tensors_types,                ONLY: &
        create_2c_tensor, create_3c_tensor, create_tensor_batches, default_block_size, &
        distribution_3d_create, distribution_3d_destroy, distribution_3d_type, pgf_block_sizes, &
        split_block_sizes
   USE ri_rs_types,                     ONLY: ri_rs_first_geometry_type
   USE string_utilities,                ONLY: compress

!$ USE OMP_LIB, ONLY: omp_get_max_threads, omp_get_thread_num, omp_get_num_threads

#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   PUBLIC :: ri_rs_exchange_weights
   PUBLIC :: hfx_type, hfx_create, hfx_release, hfx_set_distr_energy, hfx_set_distr_forces, &
             hfx_cell_type, hfx_distribution, hfx_potential_type, hfx_screening_type, &
             hfx_memory_type, hfx_load_balance_type, hfx_general_type, hfx_container_type, &
             hfx_cache_type, hfx_real_cache_type, hfx_basis_type, hfx_kp_neighbors_type, &
             hfx_kp_atom_image_type, hfx_kp_shell_pair_type, hfx_kp_primitive_pair_type, &
             kp_eri_cache_type, kp_eri_row_type, kp_eri_page_type, kp_eri_record_type, &
             parse_memory_section, hfx_init_eri_storage, hfx_init_container, hfx_basis_info_type, &
             hfx_screen_coeff_type, hfx_cache_bytes, hfx_reset_memory_usage_counter, &
             pair_list_type, pair_list_element_type, pair_set_list_type, hfx_p_kind, hfx_2D_map, &
             hfx_pgf_list, hfx_block_range_type, alloc_containers, dealloc_containers, &
             hfx_task_list_type, hfx_create_neighbor_cells, hfx_create_basis_types, &
             hfx_release_basis_types, hfx_ri_type, hfx_compression_type, block_ind_type, &
             hfx_ri_init, hfx_ri_release, compare_hfx_sections, hfx_libheric_basis_type, &
             hfx_libheric_create_basis_types, hfx_libheric_free_basis_types

#define CACHE_SIZE 1024
#define BITS_MAX_VAL 6

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'hfx_types'
   INTEGER, PARAMETER, PUBLIC                 :: max_atom_block = 32
   INTEGER, PARAMETER, PUBLIC                 :: max_images = 27
   REAL(dp), PARAMETER, PUBLIC                :: log_zero = -1000.0_dp
   REAL(dp), PARAMETER, PUBLIC                :: powell_min_log = -20.0_dp
   ! v(r) = a/r + b erf(ω r)/r with |a + b| below this value is a purely short-range interaction
   REAL(dp), PARAMETER, PUBLIC                :: eps_long_range_weight = 1.0E-12_dp
   REAL(KIND=dp), DIMENSION(0:10), &
      PARAMETER, PUBLIC                       :: mul_fact = [1.0_dp, &
                                                             1.1781_dp, &
                                                             1.3333_dp, &
                                                             1.4726_dp, &
                                                             1.6000_dp, &
                                                             1.7181_dp, &
                                                             1.8286_dp, &
                                                             1.9328_dp, &
                                                             2.0317_dp, &
                                                             2.1261_dp, &
                                                             2.2165_dp]

!***

! **************************************************************************************************
   TYPE hfx_screening_type
      REAL(dp)                                 :: eps_schwarz = 0.0_dp !! threshold
      REAL(dp)                                 :: eps_schwarz_forces = 0.0_dp !! threshold
      LOGICAL                                  :: do_p_screening_forces = .FALSE. !! screen on P^2 ?
      LOGICAL                                  :: do_initial_p_screening = .FALSE. !! screen on initial guess?
   END TYPE hfx_screening_type

! **************************************************************************************************
   TYPE hfx_memory_type
      INTEGER                                  :: max_memory = 0 !! user def max memory MiB
      INTEGER(int_8)                           :: max_compression_counter = 0_int_8 !! corresponding number of reals
      INTEGER(int_8)                           :: final_comp_counter_energy = 0_int_8
      LOGICAL                                  :: do_all_on_the_fly = .FALSE. !! max mem == 0 ?
      REAL(dp)                                 :: eps_storage_scaling = 0.0_dp
      INTEGER                                  :: cache_size = 0
      INTEGER                                  :: bits_max_val = 0
      INTEGER                                  :: actual_memory_usage = 0
      INTEGER                                  :: actual_memory_usage_disk = 0
      INTEGER(int_8)                           :: max_compression_counter_disk = 0_int_8
      LOGICAL                                  :: do_disk_storage = .FALSE.
      CHARACTER(LEN=default_path_length)       :: storage_location = ""
      INTEGER(int_8)                           :: ram_counter = 0_int_8
      INTEGER(int_8)                           :: ram_counter_forces = 0_int_8
      INTEGER(int_8)                           :: size_p_screen = 0_int_8
      LOGICAL                                  :: treat_forces_in_core = .FALSE.
      LOGICAL                                  :: recalc_forces = .FALSE.
   END TYPE hfx_memory_type

! **************************************************************************************************
   TYPE hfx_periodic_type
      INTEGER                                  :: number_of_shells = -1 !! number of periodic image cells
      LOGICAL                                  :: do_periodic = .FALSE. !! periodic ?
      INTEGER                                  :: perd(3) = -1 !! x,xy,xyz,...
      INTEGER                                  :: mode = -1
      REAL(dp)                                 :: R_max_stress = 0.0_dp
      INTEGER                                  :: number_of_shells_from_input = 0
   END TYPE hfx_periodic_type

! **************************************************************************************************
   TYPE hfx_load_balance_type
      INTEGER                                  :: nbins = 0
      INTEGER                                  :: block_size = 0
      INTEGER                                  :: nblocks = 0
      LOGICAL                                  :: rtp_redistribute = .FALSE.
      LOGICAL                                  :: blocks_initialized = .FALSE.
      LOGICAL                                  :: do_randomize = .FALSE.
   END TYPE hfx_load_balance_type

! **************************************************************************************************
   TYPE hfx_general_type
      REAL(dp)                                 :: fraction = 0.0_dp !! for hybrids
      INTEGER                                  :: hfx_library = 0
      LOGICAL                                  :: treat_lsd_in_core = .FALSE.
   END TYPE hfx_general_type

! **************************************************************************************************
   TYPE hfx_distribution
      INTEGER(int_8)                           :: istart = 0_int_8
      INTEGER(int_8)                           :: number_of_atom_quartets = 0_int_8
      INTEGER(int_8)                           :: cost = 0_int_8
      REAL(KIND=dp)                            :: time_first_scf = 0.0_dp
      REAL(KIND=dp)                            :: time_other_scf = 0.0_dp
      REAL(KIND=dp)                            :: time_forces = 0.0_dp
      INTEGER(int_8)                           :: ram_counter = 0_int_8
   END TYPE hfx_distribution

! **************************************************************************************************
   TYPE pair_list_element_type
      INTEGER, DIMENSION(2) :: pair = 0
      INTEGER, DIMENSION(2) :: set_bounds = 0
      INTEGER, DIMENSION(2) :: kind_pair = 0
      REAL(KIND=dp)         :: r1(3) = 0.0_dp, r2(3) = 0.0_dp
      REAL(KIND=dp)         :: dist2 = 0.0_dp
   END TYPE pair_list_element_type

   ! **************************************************************************************************
   TYPE pair_set_list_type
      INTEGER, DIMENSION(2) :: pair = 0
   END TYPE pair_set_list_type

! **************************************************************************************************
   TYPE pair_list_type
      TYPE(pair_list_element_type), DIMENSION(max_atom_block**2) :: elements = pair_list_element_type()
      INTEGER :: n_element = 0
   END TYPE pair_list_type

! **************************************************************************************************
   TYPE hfx_cache_type
      INTEGER(int_8), DIMENSION(CACHE_SIZE)    :: DATA = 0_int_8
      INTEGER                                  :: element_counter = 0
   END TYPE hfx_cache_type

! **************************************************************************************************
   TYPE hfx_real_cache_type
      REAL(dp), DIMENSION(CACHE_SIZE)          :: DATA = 0.0_dp
      INTEGER                                  :: element_counter = 0
   END TYPE hfx_real_cache_type

! **************************************************************************************************
   TYPE hfx_container_node
      TYPE(hfx_container_node), POINTER        :: next => NULL(), prev => NULL()
      INTEGER(int_8), DIMENSION(CACHE_SIZE)    :: DATA = 0_int_8
   END TYPE hfx_container_node

! **************************************************************************************************
   TYPE hfx_container_type
      TYPE(hfx_container_node), POINTER        :: first => NULL(), current => NULL()
      INTEGER                                  :: element_counter = 0
      INTEGER(int_8)                           :: file_counter = 0
      INTEGER                                  :: unit = -1
      CHARACTER(default_path_length)           :: filename = ""
   END TYPE hfx_container_type

! **************************************************************************************************
   TYPE hfx_basis_type
      INTEGER, DIMENSION(:), POINTER           :: lmax => NULL()
      INTEGER, DIMENSION(:), POINTER           :: lmin => NULL()
      INTEGER, DIMENSION(:), POINTER           :: npgf => NULL()
      INTEGER                                  :: nset = 0
      REAL(dp), DIMENSION(:, :), POINTER        :: zet => NULL()
      INTEGER, DIMENSION(:), POINTER           :: nsgf => NULL()
      INTEGER, DIMENSION(:, :), POINTER         :: first_sgf => NULL()
      REAL(dp), DIMENSION(:, :), POINTER        :: sphi => NULL()
      INTEGER                                  :: nsgf_total = 0
      INTEGER, DIMENSION(:, :), POINTER         :: nl => NULL()
      INTEGER, DIMENSION(:, :), POINTER         :: nsgfl => NULL()
      INTEGER, DIMENSION(:), POINTER           :: nshell => NULL()
      REAL(dp), ALLOCATABLE                    :: max_contraction(:)
      TYPE(eri4_contraction_type), ALLOCATABLE       :: contraction(:, :)
      REAL(dp), DIMENSION(:, :, :), POINTER   :: gcc => NULL()
      REAL(dp), DIMENSION(:), POINTER          :: set_radius => NULL()
      REAL(dp), DIMENSION(:, :), POINTER        :: pgf_radius => NULL()
      REAL(dp)                                 :: kind_radius = 0.0_dp
   END TYPE hfx_basis_type

! **************************************************************************************************
   TYPE hfx_libheric_basis_type
      INTEGER, DIMENSION(:), ALLOCATABLE        :: npgf
      INTEGER                                   :: nset = 0
      INTEGER                                   :: nshellsets = 0
      !! Index back into hfx_basis_type
      INTEGER, DIMENSION(:), ALLOCATABLE        :: global_set
      INTEGER, DIMENSION(:, :), ALLOCATABLE     :: global_shl
      REAL(dp), DIMENSION(:, :), ALLOCATABLE    :: zet
      REAL(dp), DIMENSION(:, :, :), ALLOCATABLE :: gcc
      REAL(dp), DIMENSION(:, :), ALLOCATABLE    :: sphi
      INTEGER, DIMENSION(:), ALLOCATABLE        :: nsgf
      INTEGER, DIMENSION(:, :), ALLOCATABLE     :: first_sgf
      INTEGER                                   :: nsgf_total = 0
      INTEGER, DIMENSION(:), ALLOCATABLE        :: nshell
      REAL(dp), DIMENSION(:), ALLOCATABLE       :: set_radius
      REAL(dp), DIMENSION(:, :), ALLOCATABLE    :: pgf_radius
      REAL(dp)                                  :: kind_radius = 0.0_dp
   END TYPE hfx_libheric_basis_type

! **************************************************************************************************
   TYPE hfx_basis_info_type
      INTEGER                                  :: max_pgf = 0, max_sgf_set = 0
      INTEGER                                  :: max_set = 0
      INTEGER                                  :: max_sgf = 0
      INTEGER                                  :: max_am = 0
   END TYPE hfx_basis_info_type

! **************************************************************************************************
   TYPE hfx_p_kind
      REAL(dp), DIMENSION(:, :, :, :), POINTER    :: p_kind => NULL()
   END TYPE hfx_p_kind

! **************************************************************************************************
   TYPE hfx_2D_map
      INTEGER, DIMENSION(:), POINTER           :: iatom_list => NULL()
      INTEGER, DIMENSION(:), POINTER           :: jatom_list => NULL()
   END TYPE hfx_2D_map

! **************************************************************************************************
   TYPE hfx_block_range_type
      INTEGER        :: istart = 0, iend = 0
      INTEGER(int_8) :: cost = 0_int_8
   END TYPE hfx_block_range_type

! **************************************************************************************************
   TYPE hfx_task_list_type
      INTEGER                                  :: thread_id = 0
      INTEGER                                  :: bin_id = 0
      INTEGER(int_8)                           :: cost = 0_int_8
   END TYPE hfx_task_list_type

   TYPE :: hfx_compression_type
      TYPE(hfx_container_type), DIMENSION(:), &
         POINTER        :: maxval_container => NULL()
      TYPE(hfx_cache_type), DIMENSION(:), &
         POINTER            :: maxval_cache => NULL()
      TYPE(hfx_container_type), DIMENSION(:, :), &
         POINTER        :: integral_containers => NULL()
      TYPE(hfx_cache_type), DIMENSION(:, :), &
         POINTER            :: integral_caches => NULL()
   END TYPE hfx_compression_type

   TYPE :: block_ind_type
      INTEGER, DIMENSION(:, :), ALLOCATABLE :: ind
   END TYPE block_ind_type

   TYPE hfx_ri_type
      ! input parameters (see input_cp2k_hfx)
      REAL(KIND=dp) :: filter_eps = 0.0_dp, filter_eps_2c = 0.0_dp, filter_eps_storage = 0.0_dp, filter_eps_mo = 0.0_dp, &
                       eps_lanczos = 0.0_dp, eps_pgf_orb = 0.0_dp, eps_eigval = 0.0_dp, kp_RI_range = 0.0_dp, &
                       kp_image_range = 0.0_dp, kp_bump_rad = 0.0_dp
      INTEGER :: t2c_sqrt_order = 0, max_iter_lanczos = 0, flavor = 0, unit_nr_dbcsr = -1, unit_nr = -1, &
                 min_bsize = 0, max_bsize_MO = 0, t2c_method = 0, nelectron_total = 0, input_flavor = 0, &
                 ncell_RI = 0, nimg = 0, kp_stack_size = 0, nimg_nze = 0, kp_ngroups = 1
      LOGICAL :: check_2c_inv = .FALSE., calc_condnum = .FALSE.

      TYPE(coulomb_operator_type) :: ri_metric = coulomb_operator_type()

      ! input parameters from hfx
      TYPE(coulomb_operator_type) :: hfx_pot = coulomb_operator_type() ! interaction potential
      LOGICAL :: explicit_hfx_cutoff = .FALSE.
      REAL(KIND=dp) :: eps_schwarz = 0.0_dp ! integral screening threshold
      REAL(KIND=dp) :: eps_schwarz_forces = 0.0_dp ! integral derivatives screening threshold

      LOGICAL :: same_op = .FALSE. ! whether RI operator is same as HF potential

      ! default process grid used for 3c tensors
      TYPE(dbt_pgrid_type), POINTER :: pgrid => NULL()
      TYPE(dbt_pgrid_type), POINTER :: pgrid_2d => NULL()

      ! distributions for (RI | AO AO) 3c integral tensor (non split)
      TYPE(distribution_3d_type) :: dist_3d = distribution_3d_type()
      TYPE(dbt_distribution_type) :: dist

      ! block sizes for RI and AO tensor dimensions (split)
      INTEGER, DIMENSION(:), ALLOCATABLE :: bsizes_RI, bsizes_AO, bsizes_RI_split, bsizes_AO_split, &
                                            bsizes_RI_fit, bsizes_AO_fit

      ! KP RI-HFX basis info
      INTEGER, DIMENSION(:), ALLOCATABLE ::  img_to_RI_cell, present_images, idx_to_img, img_to_idx, &
                                            RI_cell_to_img

      ! KP RI-HFX cost information for a given atom pair i,j at a given cell b
      REAL(dp), DIMENSION(:, :, :), ALLOCATABLE :: kp_cost

      ! KP distribution of iatom (of i,j atom pairs) to subgroups
      TYPE(cp_1d_logical_p_type), DIMENSION(:), ALLOCATABLE :: iatom_to_subgroup

      ! Potential-weighted fitted pair densities G_j(P^x; nu^0, lambda^l).
      ! Values are independent of the SCF density and retained on each subgroup.
      ! RI rows are shifted only when forming a KS batch.
      TYPE(dbt_type), DIMENSION(:), ALLOCATABLE :: kp_t_3c_G_sub
      INTEGER, ALLOCATABLE :: kp_G_to_RI(:, :), kp_RI_atom(:)
      LOGICAL, ALLOCATABLE :: kp_RI_neighbors(:, :)
      INTEGER :: kp_G_ngroups = 0

      ! Unweighted fitted pairs on the subgroups, allocated only for forces.
      TYPE(dbt_type), DIMENSION(:), ALLOCATABLE :: kp_t_3c_int

      ! Note: changed static DIMENSION(1,1) of dbt_type to allocatables as workaround for gfortran 8.3.0,
      ! with static dimension gfortran gets stuck during compilation

      ! 2c tensors in (AO | AO) format
      TYPE(dbt_type), DIMENSION(:, :), ALLOCATABLE :: rho_ao_t, ks_t

      ! 2c tensors in (RI | RI) format for forces
      TYPE(dbt_type), DIMENSION(:, :), ALLOCATABLE    :: t_2c_inv
      TYPE(dbt_type), DIMENSION(:, :), ALLOCATABLE    :: t_2c_pot

      ! 2c tensor in matrix format for K-points RI-HFX
      TYPE(dbcsr_type), DIMENSION(:, :), ALLOCATABLE  :: kp_mat_2c_pot

      ! 2c tensor in (RI | RI) format for contraction
      TYPE(dbt_type), DIMENSION(:, :), ALLOCATABLE    :: t_2c_int

      ! 3c integral tensor in (AO RI | AO) format for contraction
      TYPE(dbt_type), DIMENSION(:, :), ALLOCATABLE :: t_3c_int_ctr_1
      TYPE(block_ind_type), DIMENSION(:, :), ALLOCATABLE :: blk_indices
      TYPE(dbt_pgrid_type), POINTER                :: pgrid_1 => NULL()

      ! 3c integral tensor in ( AO | RI AO) (MO) or (AO RI | AO) (RHO) format for contraction
      TYPE(dbt_type), DIMENSION(:, :), ALLOCATABLE :: t_3c_int_ctr_2
      TYPE(dbt_pgrid_type), POINTER                :: pgrid_2 => NULL()

      ! 3c integral tensor in ( RI | AO AO ) format for contraction
      TYPE(dbt_type), DIMENSION(:, :), ALLOCATABLE :: t_3c_int_ctr_3

      ! 3c integral tensor in (RI | MO AO ) format for contraction
      TYPE(dbt_type), DIMENSION(:, :, :), ALLOCATABLE :: t_3c_int_mo
      TYPE(dbt_type), DIMENSION(:, :, :), ALLOCATABLE :: t_3c_ctr_RI
      TYPE(dbt_type), DIMENSION(:, :, :), ALLOCATABLE :: t_3c_ctr_KS
      TYPE(dbt_type), DIMENSION(:, :, :), ALLOCATABLE :: t_3c_ctr_KS_copy

      ! optional: sections for output handling
      ! alternatively set unit_nr_dbcsr (for logging tensor operations) and unit_nr (for general
      ! output) directly
      TYPE(section_vals_type), POINTER :: ri_section => NULL(), hfx_section => NULL()

      ! types of primary and auxiliary basis
      CHARACTER(LEN=default_string_length) :: orb_basis_type = "", ri_basis_type = ""

      ! memory reduction factor
      INTEGER :: n_mem_input = 0, n_mem = 0, n_mem_RI = 0, n_mem_flavor_switch = 0

      ! offsets for memory batches
      INTEGER, DIMENSION(:), ALLOCATABLE :: starts_array_mem_block, ends_array_mem_block
      INTEGER, DIMENSION(:), ALLOCATABLE :: starts_array_mem, ends_array_mem

      INTEGER, DIMENSION(:), ALLOCATABLE :: starts_array_RI_mem_block, ends_array_RI_mem_block
      INTEGER, DIMENSION(:), ALLOCATABLE :: starts_array_RI_mem, ends_array_RI_mem

      INTEGER(int_8) :: dbcsr_nflop = 0_int_8
      REAL(dp)       :: dbcsr_time = 0.0_dp
      INTEGER        :: num_pe = 0
      TYPE(hfx_compression_type), DIMENSION(:, :), ALLOCATABLE :: store_3c

   END TYPE hfx_ri_type

! **************************************************************************************************
!> \brief One Gaussian product in the frame of the first atom and its contraction-weighted Schwarz norm.
   TYPE hfx_kp_primitive_pair_type
      REAL(dp) :: norm = 0.0_dp, deriv = 0.0_dp
      TYPE(hfx_pgf_list) :: exponents = hfx_pgf_list()
      TYPE(eri4_pgf_image_type) :: image = eri4_pgf_image_type()
   END TYPE hfx_kp_primitive_pair_type

   TYPE hfx_kp_shell_pair_type
      INTEGER :: i = 0, j = 0, nprim = 0
      REAL(dp) :: deriv = 0.0_dp, center(3) = 0.0_dp, radius = 0.0_dp, norm = 0.0_dp
      TYPE(hfx_kp_primitive_pair_type), ALLOCATABLE :: pgf(:)
   END TYPE hfx_kp_shell_pair_type

   TYPE hfx_kp_atom_image_type
      INTEGER :: atom = 0, lattice(3) = 0, nshell = 0
      LOGICAL :: bra = .FALSE.
      REAL(dp) :: deriv = 0.0_dp, center(3) = 0.0_dp, radius = 0.0_dp, norm = 0.0_dp
      TYPE(hfx_kp_shell_pair_type), ALLOCATABLE :: shell(:)
   END TYPE hfx_kp_atom_image_type

   TYPE hfx_kp_neighbors_type
      TYPE(hfx_kp_atom_image_type), ALLOCATABLE :: image(:)
   END TYPE hfx_kp_neighbors_type

   ! Offsets in the current density and exchange arrays, never pointers into a previous SCF step.
   TYPE kp_eri_record_type
      INTEGER :: n(4) = 0, density_offset = 0, density_ld = 0, exchange_offset = 0
   END TYPE kp_eri_record_type

   TYPE kp_eri_page_type
      TYPE(kp_eri_record_type), ALLOCATABLE :: record(:)
      REAL(dp), ALLOCATABLE :: value(:)
      INTEGER :: nrecord = 0, nvalue = 0
      TYPE(kp_eri_page_type), ALLOCATABLE :: next
   END TYPE kp_eri_page_type

   ! One writer per local AC block, independent of the OpenMP schedule.
   ! resume is the first uncached (AB image, CD image, bra shell pair, ket shell pair).
   ! Zero means that replay exhausts all contributions to this AC block.
   TYPE kp_eri_row_type
      TYPE(kp_eri_page_type) :: first = kp_eri_page_type()
      INTEGER :: pair = 0, resume(4) = 0
   END TYPE kp_eri_row_type

   TYPE kp_eri_cache_type
      TYPE(kp_eri_row_type), ALLOCATABLE :: row(:)
      INTEGER, ALLOCATABLE :: layout(:, :)
      INTEGER :: max_memory = 0
      INTEGER(int_8) :: bytes_left = 0_int_8, budget = 0_int_8
   END TYPE kp_eri_cache_type

! **************************************************************************************************
!> \brief stores some data used in construction of Kohn-Sham matrix
!> \param potential_parameter stores information on the potential (1/r, erfc(wr)/r
!> \param screening_parameter stores screening infos such as epsilon
!> \param memory_parameter stores infos on memory used for in-core calculations
!> \param periodic_parameter stores information on how to apply pbc
!> \param load_balance_parameter contains infos for Monte Carlo simulated annealing
!> \param general_paramter at the moment stores the fraction of HF amount to be included
!> \param maxval_container stores the maxvals in compressed form
!> \param maxval_cache cache for maxvals in decompressed form
!> \param integral_containers 64 containers for compressed integrals
!> \param integral_caches 64 caches for decompressed integrals
!> \param kp_eri rank-local contracted shell integrals for the current image layout
!> \param kp_neighbors screened Gaussian pairs for periodic four-center k-point exchange
!> \param neighbor_cells manages handling of periodic cells
!> \param distribution_energy stores information on parallelization of energy
!> \param distribution_forces stores information on parallelization of forces
!> \param initial_p stores the initial guess if requested
!> \param is_assoc_atomic_block reflects KS sparsity
!> \param number_of_p_entries Size of P matrix
!> \param n_rep_hf Number of HFX replicas
!> \param b_first_load_balance_x flag to indicate if it is enough just to update
!>        the distribution of the integrals
!> \param full_ks_x full ks matrices
!> \param eri4_context per-thread four-center integral context
!> \param basis_info contains information for basis sets
!> \param screen_funct_coeffs_pgf pgf based near field screening coefficients
!> \param pair_dist_radii_pgf pgf based radii coefficients of pair distributions
!> \param screen_funct_coeffs_set set based near field screening coefficients
!> \param screen_funct_coeffs_kind kind based near field screening coefficients
!> \param screen_funct_is_initialized flag that indicates if the coefficients
!>        have already been fitted
!> \par History
!>      11.2006 created [Manuel Guidon]
!>      02.2009 completely rewritten due to new screening
!> \author Manuel Guidon
! **************************************************************************************************
   TYPE hfx_type
      ! Geometry shared by SCF steps of this HF replica. Only the first thread owns it.
      TYPE(hfx_kp_neighbors_type), ALLOCATABLE :: kp_neighbors(:)
      TYPE(kp_eri_cache_type), ALLOCATABLE :: kp_eri
      LOGICAL :: explicit_sr_cutoff = .FALSE.
      TYPE(hfx_potential_type)                 :: potential_parameter = hfx_potential_type()
      TYPE(hfx_screening_type)                 :: screening_parameter = hfx_screening_type()
      TYPE(hfx_memory_type)                    :: memory_parameter = hfx_memory_type()
      TYPE(hfx_periodic_type)                  :: periodic_parameter = hfx_periodic_type()
      TYPE(hfx_load_balance_type)              :: load_balance_parameter = hfx_load_balance_type()
      TYPE(hfx_general_type)                   :: general_parameter = hfx_general_type()

      TYPE(hfx_compression_type), ALLOCATABLE :: store_ints, store_forces, store_disk
      INTEGER                                  :: storage_id = 0

      TYPE(hfx_cell_type), DIMENSION(:), &
         POINTER                       :: neighbor_cells => NULL()
      REAL(dp)                                  :: neighbor_cell_hmat(3, 3) = 0.0_dp
      TYPE(hfx_distribution), DIMENSION(:), &
         POINTER         :: distribution_energy => NULL()
      TYPE(hfx_distribution), DIMENSION(:), &
         POINTER         :: distribution_forces => NULL()
      INTEGER, DIMENSION(:, :), POINTER         :: is_assoc_atomic_block => NULL()
      INTEGER                                  :: number_of_p_entries = 0
      TYPE(hfx_basis_type), DIMENSION(:), &
         POINTER           :: basis_parameter => NULL()
      INTEGER                                  :: n_rep_hf = 0
      LOGICAL                                  :: b_first_load_balance_energy = .FALSE., &
                                                  b_first_load_balance_forces = .FALSE.
      REAL(dp), DIMENSION(:, :), POINTER        :: full_ks_alpha => NULL()
      REAL(dp), DIMENSION(:, :), POINTER        :: full_ks_beta => NULL()
      TYPE(four_center_integral_context_type) :: eri4_context
      TYPE(hfx_basis_info_type)                :: basis_info = hfx_basis_info_type()
      TYPE(hfx_screen_coeff_type), &
         DIMENSION(:, :, :, :, :, :), POINTER     :: screen_funct_coeffs_pgf => NULL(), &
                                                     pair_dist_radii_pgf => NULL()
      TYPE(hfx_screen_coeff_type), &
         DIMENSION(:, :, :, :), POINTER         :: screen_funct_coeffs_set => NULL()
      TYPE(hfx_screen_coeff_type), &
         DIMENSION(:, :), POINTER             :: screen_funct_coeffs_kind => NULL()
      LOGICAL                                  :: screen_funct_is_initialized = .FALSE.
      TYPE(hfx_p_kind), DIMENSION(:), POINTER  :: initial_p => NULL()
      TYPE(hfx_p_kind), DIMENSION(:), POINTER  :: initial_p_forces => NULL()
      INTEGER, DIMENSION(:), POINTER           :: map_atom_to_kind_atom => NULL()
      TYPE(hfx_2D_map), DIMENSION(:), POINTER  :: map_atoms_to_cpus => NULL()
      INTEGER, DIMENSION(:, :), POINTER         :: atomic_block_offset => NULL()
      INTEGER, DIMENSION(:, :, :, :), POINTER     :: set_offset => NULL()
      INTEGER, DIMENSION(:), POINTER           :: block_offset => NULL()
      TYPE(hfx_block_range_type), DIMENSION(:), &
         POINTER      :: blocks => NULL()
      TYPE(hfx_task_list_type), DIMENSION(:), &
         POINTER        :: task_list => NULL()
      REAL(dp), DIMENSION(:, :), POINTER        :: pmax_atom => NULL(), pmax_atom_forces => NULL()
      REAL(dp), DIMENSION(:, :), POINTER        :: pmax_block => NULL()
      LOGICAL, DIMENSION(:, :), POINTER         :: atomic_pair_list => NULL()
      LOGICAL, DIMENSION(:, :), POINTER         :: atomic_pair_list_forces => NULL()
      LOGICAL                                   :: do_hfx_ri = .FALSE.
      TYPE(hfx_ri_type), POINTER                :: ri_data => NULL()
      ! RI-RS HFX with k-points (DFT%XC%HF%RI_RS)
      LOGICAL                                   :: do_hfx_ri_rs = .FALSE.
      TYPE(hfx_ri_rs_kp_type), POINTER          :: ri_rs_hfx => NULL()
      ! RI-RS grid and AUTO_RI basis of the first geometry, used for all geometries of a run
      TYPE(ri_rs_first_geometry_type)           :: ri_rs_first_geometry = &
                                                   ri_rs_first_geometry_type()
      ! RI-RS HFX without k-points: molecules and the Γ-point of periodic cells
      LOGICAL                                   :: do_hfx_ri_rs_gamma = .FALSE.
      TYPE(hfx_ri_rs_gamma_type), POINTER       :: ri_rs_hfx_gamma => NULL()

      ! ACE fields
      LOGICAL  :: use_ace = .FALSE.
      INTEGER  :: ace_rebuild_freq = 20

      ! ACE pprojectors will be declared in hfx_admm_utils.F
      LOGICAL  :: ace_is_built = .FALSE.
      INTEGER  :: ace_build_counter = 0
   END TYPE hfx_type

CONTAINS

! **************************************************************************************************
!> \brief Weights of 1/r and erf(ωr)/r in RI-RS exchange. Truncation is handled separately.
!> \param potential exchange interaction
!> \param scale_coulomb coefficient of 1/r
!> \param scale_long_range coefficient of erf(ωr)/r
! **************************************************************************************************
   SUBROUTINE ri_rs_exchange_weights(potential, scale_coulomb, scale_long_range)
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential
      REAL(dp), INTENT(OUT)                              :: scale_coulomb, scale_long_range

      SELECT CASE (potential%potential_type)
      CASE (do_potential_coulomb, do_potential_truncated)
         scale_coulomb = 1.0_dp
         scale_long_range = 0.0_dp
      CASE (do_potential_short)
         scale_coulomb = 1.0_dp
         scale_long_range = -1.0_dp
      CASE (do_potential_mix_cl)
         scale_coulomb = potential%scale_coulomb
         scale_long_range = potential%scale_longrange
      CASE DEFAULT
         CALL cp_abort(__LOCATION__, "RI-RS exchange requires POTENTIAL_TYPE COULOMB, SHORTRANGE "// &
                       "or MIX_CL. TRUNCATED is also supported without DFT%KPOINTS.")
      END SELECT
   END SUBROUTINE ri_rs_exchange_weights

! **************************************************************************************************
!> \brief - This routine allocates and initializes all types in hfx_data
!> \param x_data contains all relevant data structures for hfx runs
!> \param para_env ...
!> \param hfx_section input section
!> \param atomic_kind_set ...
!> \param qs_kind_set ...
!> \param particle_set ...
!> \param dft_control ...
!> \param cell ...
!> \param orb_basis ...
!> \param ri_basis ...
!> \param nelectron_total ...
!> \param nkp_grid mesh for an explicit k-point calculation, absent for Gamma-only HFX
!> \param ri_rs_gamma_scf the exchange of the SCF, which may use DFT%XC%HF%RI_RS without k-points
!> \par History
!>      09.2007 created [Manuel Guidon]
!>      01.2024 pushed basis set decision outside of routine, keeps default as
!>              orb_basis = "ORB" and ri_basis = "AUX_FIT"
!>              No more ADMM references!
!> \author Manuel Guidon
!> \note
!>      - All POINTERS and ALLOCATABLES are allocated, even if their size is
!>        unknown at invocation time
! **************************************************************************************************
   SUBROUTINE hfx_create(x_data, para_env, hfx_section, atomic_kind_set, qs_kind_set, &
                         particle_set, dft_control, cell, orb_basis, ri_basis, &
                         nelectron_total, nkp_grid, ri_rs_gamma_scf)
      TYPE(hfx_type), DIMENSION(:, :), POINTER           :: x_data
      TYPE(mp_para_env_type)                             :: para_env
      TYPE(section_vals_type), POINTER                   :: hfx_section
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(cell_type), POINTER                           :: cell
      CHARACTER(LEN=*), OPTIONAL                         :: orb_basis, ri_basis
      INTEGER, OPTIONAL                                  :: nelectron_total
      INTEGER, DIMENSION(3), OPTIONAL                    :: nkp_grid
      LOGICAL, INTENT(IN), OPTIONAL                      :: ri_rs_gamma_scf

      CHARACTER(LEN=*), DIMENSION(4), PARAMETER :: &
         hf_sections_without_effect = ["SCREENING", "MEMORY   ", "PERIODIC ", "ACE      "]
      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'hfx_create'

      CHARACTER(LEN=512)                                 :: error_msg
      CHARACTER(LEN=default_path_length)                 :: char_val
      CHARACTER(LEN=default_string_length)               :: orb_basis_type, ri_basis_type
      INTEGER :: handle, i, i_thread, ikind, int_val, irep, jkind, max_set, n_rep_hf, n_threads, &
         natom, natom_a, natom_b, nkind, nseta, nsetb, pbc_shells
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atom_of_kind
      LOGICAL                                            :: do_ri, explicit, four_center_kp, &
                                                            logic_val, screen_p
      REAL(dp)                                           :: half_height, real_val, scale_coulomb, &
                                                            scale_long_range
      TYPE(hfx_type), POINTER                            :: actual_x_data
      TYPE(section_vals_type), POINTER                   :: hf_sub_section, hfx_ri_section

      CALL timeset(routineN, handle)

      CALL cite_reference(Guidon2008)
      CALL cite_reference(Guidon2009)

      natom = SIZE(particle_set)

      !! There might be 2 hf sections
      CALL section_vals_get(hfx_section, n_repetition=n_rep_hf)
      n_threads = 1
!$    n_threads = omp_get_max_threads()

      CALL section_vals_val_get(hfx_section, "RI%_SECTION_PARAMETERS_", l_val=do_ri)
      IF (do_ri) n_threads = 1 ! RI implementation does not use threads

      IF (PRESENT(orb_basis)) THEN
         orb_basis_type = orb_basis
      ELSE
         orb_basis_type = "ORB"
      END IF
      IF (PRESENT(ri_basis)) THEN
         ri_basis_type = ri_basis
      ELSE
         ri_basis_type = "RI_HFX"
      END IF

      ALLOCATE (x_data(n_rep_hf, n_threads))
      DO i_thread = 1, n_threads
         DO irep = 1, n_rep_hf
            actual_x_data => x_data(irep, i_thread)
            !! Get data from input file
            !!
            !! GENERAL params
            CALL section_vals_val_get(hfx_section, "FRACTION", r_val=real_val, i_rep_section=irep)
            actual_x_data%general_parameter%fraction = real_val
            actual_x_data%n_rep_hf = n_rep_hf

            NULLIFY (actual_x_data%map_atoms_to_cpus)

            CALL section_vals_val_get(hfx_section, "TREAT_LSD_IN_CORE", l_val=logic_val, i_rep_section=irep)
            actual_x_data%general_parameter%treat_lsd_in_core = logic_val

            CALL section_vals_val_get(hfx_section, "HFX_LIBRARY", i_val=int_val, i_rep_section=irep)
            actual_x_data%general_parameter%hfx_library = int_val

            hfx_ri_section => section_vals_get_subs_vals(hfx_section, "RI")
            CALL section_vals_val_get(hfx_ri_section, "_SECTION_PARAMETERS_", l_val=actual_x_data%do_hfx_ri)
            hf_sub_section => section_vals_get_subs_vals(hfx_section, "RI_RS", i_rep_section=irep)
            CALL section_vals_get(hf_sub_section, explicit=explicit)
            actual_x_data%do_hfx_ri_rs = .FALSE.
            actual_x_data%do_hfx_ri_rs_gamma = .FALSE.
            IF (explicit) CALL section_vals_val_get(hf_sub_section, "_SECTION_PARAMETERS_", &
                                                    l_val=actual_x_data%do_hfx_ri_rs)
            ! without DFT%KPOINTS: RI-RS HFX of a molecule or at the Γ-point (hfx_ri_rs_gamma)
            IF (actual_x_data%do_hfx_ri_rs .AND. .NOT. PRESENT(nkp_grid)) THEN
               actual_x_data%do_hfx_ri_rs = .FALSE.
               IF (PRESENT(ri_rs_gamma_scf)) actual_x_data%do_hfx_ri_rs_gamma = ri_rs_gamma_scf
               IF (.NOT. actual_x_data%do_hfx_ri_rs_gamma) THEN
                  CALL cp_abort(__LOCATION__, "HF%RI_RS without k-points is implemented only "// &
                                "for the Hartree-Fock exchange of the SCF (DFT%XC%HF)")
               END IF
            END IF
            IF (actual_x_data%do_hfx_ri_rs .OR. actual_x_data%do_hfx_ri_rs_gamma) THEN
               IF (actual_x_data%do_hfx_ri) CPABORT("DFT%XC%HF: use either RI or RI_RS")
               IF (n_rep_hf > 1) THEN
                  CPABORT("DFT%XC%HF%RI_RS is implemented for a single DFT%XC%HF section")
               END IF
               IF (dft_control%roks) CPABORT("DFT%XC%HF%RI_RS is not implemented with ROKS")
               DO i = 1, SIZE(hf_sections_without_effect)
                  CALL section_vals_get(section_vals_get_subs_vals(hfx_section, &
                                                                   hf_sections_without_effect(i), &
                                                                   i_rep_section=irep), &
                                        explicit=explicit)
                  IF (explicit) CALL cp_abort(__LOCATION__, &
                                              "DFT%XC%HF%"//TRIM(hf_sections_without_effect(i))// &
                                              " has no effect with DFT%XC%HF%RI_RS; remove it")
               END DO
            END IF
            IF (actual_x_data%do_hfx_ri_rs) THEN
               IF (ANY(nkp_grid < 1)) CPABORT("DFT%XC%HF%RI_RS requires a regular k-point mesh")
               IF (COUNT(cell%perd == 1) < 2) THEN
                  CPABORT("DFT%XC%HF%RI_RS with k-points requires two or three periodic directions")
               END IF
               IF (ANY(cell%perd == 0 .AND. nkp_grid /= 1)) THEN
                  CPABORT("DFT%XC%HF%RI_RS requires one k-point along the nonperiodic direction")
               END IF
               CALL section_vals_val_get(hf_sub_section, "CUTOFF_RADIUS_RI", explicit=explicit)
               IF (explicit) CALL cp_abort(__LOCATION__, &
                                           "DFT%XC%HF%RI_RS%CUTOFF_RADIUS_RI has no effect in "// &
                                           "RI-RS Hartree-Fock exchange with k-points; remove it")
            END IF
            four_center_kp = PRESENT(nkp_grid) .AND. &
                             .NOT. (actual_x_data%do_hfx_ri .OR. actual_x_data%do_hfx_ri_rs)

            !! MEMORY section
            hf_sub_section => section_vals_get_subs_vals(hfx_section, "MEMORY", i_rep_section=irep)
            CALL parse_memory_section(actual_x_data%memory_parameter, hf_sub_section, &
                                      skip_disk=.FALSE., skip_in_core_forces=.FALSE.)
            actual_x_data%storage_id = (irep - 1)*para_env%num_pe*n_threads + para_env%mepos*n_threads + i_thread - 1

            !! PERIODIC section
            hf_sub_section => section_vals_get_subs_vals(hfx_section, "PERIODIC", i_rep_section=irep)
            CALL section_vals_val_get(hf_sub_section, "NUMBER_OF_SHELLS", i_val=int_val)
            actual_x_data%periodic_parameter%number_of_shells = int_val
            actual_x_data%periodic_parameter%mode = int_val
            actual_x_data%periodic_parameter%number_of_shells_from_input = int_val
            CALL get_cell(cell=cell, periodic=actual_x_data%periodic_parameter%perd)
            IF (SUM(actual_x_data%periodic_parameter%perd) == 0) THEN
               actual_x_data%periodic_parameter%do_periodic = .FALSE.
            ELSE
               actual_x_data%periodic_parameter%do_periodic = .TRUE.
            END IF

            !! SCREENING section
            hf_sub_section => section_vals_get_subs_vals(hfx_section, "SCREENING", i_rep_section=irep)
            CALL section_vals_val_get(hf_sub_section, "EPS_SCHWARZ", r_val=real_val)
            actual_x_data%screening_parameter%eps_schwarz = real_val
            CALL section_vals_val_get(hf_sub_section, "EPS_SCHWARZ_FORCES", r_val=real_val, explicit=explicit)
            IF (explicit) THEN
               actual_x_data%screening_parameter%eps_schwarz_forces = real_val
            ELSE IF (four_center_kp) THEN
               ! The k-point path screens individual images before summing their strain derivatives.
               actual_x_data%screening_parameter%eps_schwarz_forces = actual_x_data%screening_parameter%eps_schwarz
            ELSE
               actual_x_data%screening_parameter%eps_schwarz_forces = &
                  100._dp*actual_x_data%screening_parameter%eps_schwarz
            END IF
            CALL section_vals_val_get(hf_sub_section, "SCREEN_P_FORCES", l_val=logic_val)
            actual_x_data%screening_parameter%do_p_screening_forces = logic_val
            CALL section_vals_val_get(hf_sub_section, "SCREEN_ON_INITIAL_P", l_val=logic_val)
            actual_x_data%screening_parameter%do_initial_p_screening = logic_val
            actual_x_data%screen_funct_is_initialized = .FALSE.

            !! INTERACTION_POTENTIAL section
            hf_sub_section => section_vals_get_subs_vals(hfx_section, "INTERACTION_POTENTIAL", i_rep_section=irep)
            CALL section_vals_val_get(hf_sub_section, "POTENTIAL_TYPE", i_val=int_val)
            actual_x_data%potential_parameter%potential_type = int_val
            CALL section_vals_val_get(hf_sub_section, "OMEGA", r_val=real_val)
            actual_x_data%potential_parameter%omega = real_val
            CALL section_vals_val_get(hf_sub_section, "SCALE_COULOMB", r_val=real_val)
            actual_x_data%potential_parameter%scale_coulomb = real_val
            CALL section_vals_val_get(hf_sub_section, "SCALE_LONGRANGE", r_val=real_val)
            actual_x_data%potential_parameter%scale_longrange = real_val
            CALL section_vals_val_get(hf_sub_section, "SCALE_GAUSSIAN", r_val=real_val)
            actual_x_data%potential_parameter%scale_gaussian = real_val
            IF (actual_x_data%do_hfx_ri_rs .OR. actual_x_data%do_hfx_ri_rs_gamma) THEN
               CALL ri_rs_exchange_weights(actual_x_data%potential_parameter, scale_coulomb, scale_long_range)
               IF (actual_x_data%potential_parameter%potential_type == do_potential_truncated) THEN
                  IF (actual_x_data%do_hfx_ri_rs) THEN
                     CPABORT("RI-RS exchange with TRUNCATED requires omitting DFT%KPOINTS")
                  END IF
               ELSE IF (actual_x_data%do_hfx_ri_rs_gamma .AND. ANY(cell%perd /= 0) .AND. ANY(cell%perd == 0)) THEN
                  IF (ABS(scale_coulomb + scale_long_range) > eps_long_range_weight) THEN
                     CALL cp_abort(__LOCATION__, "DFT%XC%HF%RI_RS at the Gamma point of a 1D or "// &
                                   "2D cell needs an interaction without long-range Coulomb tail: "// &
                                   "POTENTIAL_TYPE TRUNCATED or SHORTRANGE")
                  END IF
               END IF
            END IF
            ! RI-RS: the images R of K(R) reach CUTOFF_RADIUS beyond the AO overlap, by default half
            ! the shortest periodic edge of the Born-von Karman supercell at the start of the
            ! run, kept in a cell optimisation (the same atom pairs at all cells)
            IF (actual_x_data%do_hfx_ri_rs) THEN
               CALL section_vals_val_get(hf_sub_section, "CUTOFF_RADIUS", explicit=explicit)
               IF (explicit) THEN
                  CALL section_vals_val_get(hf_sub_section, "CUTOFF_RADIUS", &
                                            r_val=actual_x_data%potential_parameter%cutoff_radius)
               ELSE
                  actual_x_data%potential_parameter%cutoff_radius = &
                     0.5_dp*MINVAL(REAL(nkp_grid, dp)*NORM2(cell%hmat, DIM=1), MASK=cell%perd == 1)
               END IF
            END IF
            IF (actual_x_data%potential_parameter%potential_type == do_potential_truncated .OR. &
                actual_x_data%potential_parameter%potential_type == do_potential_mix_cl_trunc) THEN
               CALL section_vals_val_get(hf_sub_section, "CUTOFF_RADIUS", r_val=real_val)
               actual_x_data%potential_parameter%cutoff_radius = real_val
               CALL section_vals_val_get(hf_sub_section, "T_C_G_DATA", c_val=char_val)
               CALL compress(char_val, .TRUE.)
               ! ** Check if file is there
               IF (.NOT. file_exists(char_val)) THEN
                  WRITE (error_msg, '(A,A,A)') "Truncated hfx calculation requested. The file containing "// &
                     "the data could not be found at ", TRIM(char_val), " Please check T_C_G_DATA "// &
                     "in the INTERACTION_POTENTIAL section"
                  CPABORT(error_msg)
               ELSE
                  actual_x_data%potential_parameter%filename = char_val
               END IF
               ! RI-RS without k-points: R_c against half the smallest height of the periodic cell
               IF (actual_x_data%do_hfx_ri_rs_gamma .AND. ANY(cell%perd /= 0) .AND. &
                   i_thread == 1 .AND. irep == 1) THEN
                  half_height = 0.5_dp*MINVAL([plane_distance(1, 0, 0, cell), plane_distance(0, 1, 0, cell), &
                                               plane_distance(0, 0, 1, cell)], MASK=cell%perd /= 0)
                  IF (actual_x_data%potential_parameter%cutoff_radius >= half_height) THEN
                     WRITE (error_msg, "(A,F6.3,A,F6.3,A)") &
                        "Gamma-point Hartree-Fock exchange with RI-RS requested with the use of a "// &
                        "truncated potential. The cutoff radius (", &
                        actual_x_data%potential_parameter%cutoff_radius*a_bohr*1e+10_dp, &
                        " A) is larger than half the minimal cell height along a periodic "// &
                        "direction (", half_height*a_bohr*1e+10_dp, " A). This may lead to "// &
                        "unphysical total energies. Reduce the cutoff radius or use a larger cell "// &
                        "in order to avoid possible problems."
                     CPWARN(error_msg)
                  END IF
               END IF
            END IF
            ! the four-centre integrals screen the short-range potential with EPS_SCHWARZ; RI-RS
            ! sets the range of its lattice sums itself
            IF (actual_x_data%potential_parameter%potential_type == do_potential_short .AND. &
                .NOT. (actual_x_data%do_hfx_ri_rs .OR. actual_x_data%do_hfx_ri_rs_gamma)) THEN
               CALL erfc_cutoff(actual_x_data%screening_parameter%eps_schwarz, &
                                actual_x_data%potential_parameter%omega, &
                                actual_x_data%potential_parameter%cutoff_radius)
               CALL section_vals_val_get(hf_sub_section, "CUTOFF_RADIUS", explicit=actual_x_data%explicit_sr_cutoff)
               IF (actual_x_data%explicit_sr_cutoff) THEN
                  CALL section_vals_val_get(hf_sub_section, "CUTOFF_RADIUS", r_val=real_val)
                  IF (real_val < actual_x_data%potential_parameter%cutoff_radius .AND. &
                      i_thread == 1 .AND. irep == 1) THEN
                     WRITE (error_msg, '(A,F6.3,A,ES8.1,A,F6.3,A,F6.3,A)') &
                        "Periodic Hartree Fock calculation requested with the use "// &
                        "of a shortrange potential erfc(omega*r)/r. Given omega = ", &
                        actual_x_data%potential_parameter%omega, " and EPS_SCHWARZ = ", &
                        actual_x_data%screening_parameter%eps_schwarz, ", the requested "// &
                        "cutoff radius ", real_val*a_bohr*1e+10_dp, " A is smaller than "// &
                        "what is necessary to satisfy erfc(omega*r)/r = EPS_SCHWARZ at r = ", &
                        actual_x_data%potential_parameter%cutoff_radius*a_bohr*1e+10_dp, &
                        " A. Increase input value (or omit keyword to use program default) "// &
                        "to ensure accuracy."
                     CPWARN(error_msg)
                  END IF
                  actual_x_data%potential_parameter%cutoff_radius = real_val
               END IF
            END IF
            IF (actual_x_data%potential_parameter%potential_type == do_potential_id) THEN
               actual_x_data%potential_parameter%cutoff_radius = 0.0_dp
            END IF

            !! LOAD_BALANCE section
            hf_sub_section => section_vals_get_subs_vals(hfx_section, "LOAD_BALANCE", i_rep_section=irep)
            CALL section_vals_val_get(hf_sub_section, "NBINS", i_val=int_val)
            actual_x_data%load_balance_parameter%nbins = MAX(1, int_val)
            actual_x_data%load_balance_parameter%blocks_initialized = .FALSE.

            CALL section_vals_val_get(hf_sub_section, "RANDOMIZE", l_val=logic_val)
            actual_x_data%load_balance_parameter%do_randomize = logic_val

            actual_x_data%load_balance_parameter%rtp_redistribute = .FALSE.
            IF (ASSOCIATED(dft_control%rtp_control)) THEN
               actual_x_data%load_balance_parameter%rtp_redistribute = dft_control%rtp_control%hfx_redistribute
            END IF

            CALL section_vals_val_get(hf_sub_section, "BLOCK_SIZE", i_val=int_val)
            ! negative values ask for a computed default
            IF (int_val <= 0) THEN
               ! this gives a reasonable number of blocks for binning, yet typically results in blocking.
               int_val = CEILING(0.1_dp*natom/ &
                                 REAL(actual_x_data%load_balance_parameter%nbins*n_threads*para_env%num_pe, KIND=dp)**(0.25_dp))
            END IF
            ! at least 1 atom per block, and avoid overly large blocks
            actual_x_data%load_balance_parameter%block_size = MIN(max_atom_block, MAX(1, int_val))

            CALL hfx_create_basis_types(actual_x_data%basis_parameter, actual_x_data%basis_info, qs_kind_set, &
                                        orb_basis_type)

!!**************************************************************************************************
!! **        !! ** This code writes the contraction routines
!! **        !! ** Very UGLY: BASIS_SET has to be 1 primitive and lmin=lmax=l. For g-functions
!! **        !! **
!! **        !! ** 1  4  4  1  1
!! **        !! **    1.0  1.0
!! **        !! **
!! **        k = max_am - 1
!! **        write(filename,'(A,I0,A)') "sphi",k+1,"a"
!! **        OPEN(UNIT=31415,FILE=filename)
!! **        DO i=ncoset(k)+1,SIZE(sphi_a,1)
!! **          DO j=1,SIZE(sphi_a,2)
!! **            IF( sphi_a(i,j) /= 0.0_dp) THEN
!! **              write(31415,'(A,I0,A,I0,A,I0,A,I0,A,I0,A)') "buffer1(i+imax*(",&
!! **                          j,&
!! **                          "-1)) = buffer1(i+imax*(",&
!! **                          j,&
!! **                          "-1)) + work(",&
!! **                          i-ncoset(k),&
!! **                          "+(i-1)*kmax) * sphi_a(",&
!! **                          i-ncoset(k),&
!! **                          ",",&
!! **                          j,&
!! **                          "+s_offset_a1)"
!! **            END IF
!! **          END DO
!! **        END DO
!! **        CLOSE(UNIT=31415)
!! **        write(filename,'(A,I0,A)') "sphi",k+1,"b"
!! **        OPEN(UNIT=31415,FILE=filename)
!! **        DO i=ncoset(k)+1,SIZE(sphi_a,1)
!! **          DO j=1,SIZE(sphi_a,2)
!! **            IF( sphi_a(i,j) /= 0.0_dp) THEN
!! **               write(31415,'(A,I0,A,I0,A,I0,A,I0,A,I0,A)') "buffer2(i+imax*(",&
!! **                          j,&
!! **                          "-1)) = buffer2(i+imax*(",&
!! **                          j,&
!! **                          "-1)) + buffer1(",&
!! **                          i-ncoset(k),&
!! **                          "+(i-1)*kmax) * sphi_b(",&
!! **                          i-ncoset(k),&
!! **                          ",",&
!! **                          j,&
!! **                          "+s_offset_b1)"
!! **
!! **            END IF
!! **          END DO
!! **        END DO
!! **        CLOSE(UNIT=31415)
!! **        write(filename,'(A,I0,A)') "sphi",k+1,"c"
!! **        OPEN(UNIT=31415,FILE=filename)
!! **        DO i=ncoset(k)+1,SIZE(sphi_a,1)
!! **          DO j=1,SIZE(sphi_a,2)
!! **            IF( sphi_a(i,j) /= 0.0_dp) THEN
!! **               write(31415,'(A,I0,A,I0,A,I0,A,I0,A,I0,A)') "buffer1(i+imax*(",&
!! **                          j,&
!! **                          "-1)) = buffer1(i+imax*(",&
!! **                          j,&
!! **                          "-1)) + buffer2(",&
!! **                          i-ncoset(k),&
!! **                          "+(i-1)*kmax) * sphi_c(",&
!! **                          i-ncoset(k),&
!! **                          ",",&
!! **                          j,&
!! **                          "+s_offset_c1)"
!! **
!! **            END IF
!! **          END DO
!! **        END DO
!! **        CLOSE(UNIT=31415)
!! **        write(filename,'(A,I0,A)') "sphi",k+1,"d"
!! **        OPEN(UNIT=31415,FILE=filename)
!! **        DO i=ncoset(k)+1,SIZE(sphi_a,1)
!! **          DO j=1,SIZE(sphi_a,2)
!! **            IF( sphi_a(i,j) /= 0.0_dp) THEN
!! **
!! **
!! **               write(31415,'(A,I0,A)') "primitives(s_offset_a1+i3, s_offset_b1+i2, s_offset_c1+i1, s_offset_d1+",&
!! **                           j,")= &"
!! **               write(31415,'(A,I0,A)') "primitives(s_offset_a1+i3, s_offset_b1+i2, s_offset_c1+i1, s_offset_d1+",&
!! **                           j,")+ &"
!! **               write(31415,'(A,I0,A,I0,A,I0,A)') "buffer1(",&
!! **                          i-ncoset(k),&
!! **                          "+(i-1)*kmax) * sphi_d(",&
!! **                          i-ncoset(k),&
!! **                          ",",&
!! **                          j,&
!! **                          "+s_offset_d1)"
!! **
!! **
!! **            END IF
!! **          END DO
!! **        END DO
!! **        CLOSE(UNIT=31415)
!! **        stop
!! *************************************************************************************************************************

            ! Four-center k-point exchange shares the first thread's image list.
            ! RI-RS HFX without k-points sums the interaction over the lattice itself
            IF (.NOT. four_center_kp .OR. i_thread == 1) THEN
               IF (actual_x_data%periodic_parameter%do_periodic .AND. &
                   .NOT. actual_x_data%do_hfx_ri_rs_gamma) THEN
                  pbc_shells = actual_x_data%periodic_parameter%mode
                  CALL hfx_create_neighbor_cells(actual_x_data, pbc_shells, cell, i_thread, nkp_grid=nkp_grid)
               ELSE
                  ALLOCATE (actual_x_data%neighbor_cells(1))
                  ! Nonperiodic stress calculations use a unit cell extent.
                  actual_x_data%periodic_parameter%R_max_stress = 1.0_dp
               END IF
            END IF

            nkind = SIZE(qs_kind_set, 1)
            max_set = actual_x_data%basis_info%max_set

            !! ** This guy is allocated on the master thread only
            IF (i_thread == 1) THEN
               ALLOCATE (actual_x_data%is_assoc_atomic_block(natom, natom))
               ALLOCATE (actual_x_data%atomic_block_offset(natom, natom))
               ALLOCATE (actual_x_data%set_offset(max_set, max_set, nkind, nkind))
               ALLOCATE (actual_x_data%block_offset(para_env%num_pe + 1))
            END IF

            ALLOCATE (actual_x_data%distribution_forces(1))
            ALLOCATE (actual_x_data%distribution_energy(1))

            actual_x_data%memory_parameter%size_p_screen = 0_int_8
            IF (i_thread == 1) THEN
               ALLOCATE (actual_x_data%atomic_pair_list(natom, natom))
               ALLOCATE (actual_x_data%atomic_pair_list_forces(natom, natom))
            END IF

            ! K-point forces use the current image densities. Only initial-P screening needs a shell table.
            ! RI-RS HFX without k-points has no four-centre screening
            IF (actual_x_data%do_hfx_ri_rs_gamma) THEN
               screen_p = .FALSE.
            ELSE IF (four_center_kp) THEN
               screen_p = actual_x_data%screening_parameter%do_initial_p_screening .AND. i_thread == 1
            ELSE
               screen_p = actual_x_data%screening_parameter%do_initial_p_screening .OR. &
                          actual_x_data%screening_parameter%do_p_screening_forces
            END IF
            IF (screen_p) THEN
               IF (i_thread == 1) THEN
                  ALLOCATE (actual_x_data%initial_p(nkind*(nkind + 1)/2))
                  IF (.NOT. four_center_kp) THEN
                     ALLOCATE (actual_x_data%pmax_atom(natom, natom), actual_x_data%pmax_atom_forces(natom, natom))
                     ALLOCATE (actual_x_data%initial_p_forces(SIZE(actual_x_data%initial_p)))
                  END IF
                  i = 1
                  DO ikind = 1, nkind
                     CALL get_atomic_kind(atomic_kind_set(ikind), natom=natom_a)
                     nseta = actual_x_data%basis_parameter(ikind)%nset
                     DO jkind = ikind, nkind
                        CALL get_atomic_kind(atomic_kind_set(jkind), natom=natom_b)
                        nsetb = actual_x_data%basis_parameter(jkind)%nset
                        ALLOCATE (actual_x_data%initial_p(i)%p_kind(nseta, nsetb, natom_a, natom_b))
                        IF (.NOT. four_center_kp) THEN
                           ALLOCATE (actual_x_data%initial_p_forces(i)%p_kind(nseta, nsetb, natom_a, natom_b))
                        END IF
                        actual_x_data%memory_parameter%size_p_screen = actual_x_data%memory_parameter%size_p_screen + &
                                                                       SIZE(actual_x_data%initial_p(i)%p_kind, KIND=int_8)
                        i = i + 1
                     END DO
                  END DO
                  IF (.NOT. four_center_kp) THEN
                     actual_x_data%memory_parameter%size_p_screen = 2*actual_x_data%memory_parameter%size_p_screen
                  END IF
               END IF
               CALL get_atomic_kind_set(atomic_kind_set, atom_of_kind=atom_of_kind)
               ALLOCATE (actual_x_data%map_atom_to_kind_atom(natom), SOURCE=atom_of_kind)
               DEALLOCATE (atom_of_kind)
            END IF

            CALL four_center_integral_init(actual_x_data%eri4_context, actual_x_data%basis_info%max_am)

            actual_x_data%b_first_load_balance_energy = .TRUE.
            actual_x_data%b_first_load_balance_forces = .TRUE.

            hf_sub_section => section_vals_get_subs_vals(hfx_section, "RI", i_rep_section=irep)
            IF (actual_x_data%do_hfx_ri) THEN
               CPASSERT(PRESENT(nelectron_total))
               ALLOCATE (actual_x_data%ri_data)
               CALL hfx_ri_init_read_input_from_hfx(actual_x_data%ri_data, actual_x_data, hfx_section, &
                                                    hf_sub_section, qs_kind_set, &
                                                    particle_set, atomic_kind_set, dft_control, para_env, irep, &
                                                    nelectron_total, orb_basis_type, ri_basis_type)
            END IF

            ! ACE section — read only on thread 1 to avoid redundant work
            IF (i_thread == 1) THEN
               hf_sub_section => section_vals_get_subs_vals(hfx_section, "ACE", &
                                                            i_rep_section=irep)
               CALL section_vals_get(hf_sub_section, explicit=logic_val)
               IF (logic_val) THEN
                  CALL section_vals_val_get(hf_sub_section, "ACTIVE", &
                                            l_val=actual_x_data%use_ace)
                  CALL section_vals_val_get(hf_sub_section, "REBUILD_FREQUENCY", &
                                            i_val=actual_x_data%ace_rebuild_freq)
               END IF
               ! Sanity checks
               IF (actual_x_data%use_ace) THEN
                  ! ACE requires HFX to be meaningful
                  IF (actual_x_data%general_parameter%fraction <= 0.0_dp) THEN
                     CPABORT("ACE requires FRACTION > 0.")
                  END IF
                  ! If frequency is 1, it is full HFX
                  IF (actual_x_data%ace_rebuild_freq < 1) THEN
                     CPABORT("ACE: REBUILD_FREQUENCY must be >= 1")
                  END IF
               END IF
            END IF
         END DO
      END DO

      DO irep = 1, n_rep_hf
         actual_x_data => x_data(irep, 1)
         CALL hfx_print_info(actual_x_data, hfx_section, irep, PRESENT(nkp_grid))
      END DO

      CALL timestop(handle)

   END SUBROUTINE hfx_create

! **************************************************************************************************
!> \brief Read RI input and initialize RI data for use within Hartree-Fock
!> \param ri_data ...
!> \param x_data ...
!> \param hfx_section ...
!> \param ri_section ...
!> \param qs_kind_set ...
!> \param particle_set ...
!> \param atomic_kind_set ...
!> \param dft_control ...
!> \param para_env ...
!> \param irep ...
!> \param nelectron_total ...
!> \param orb_basis_type ...
!> \param ri_basis_type ...
! **************************************************************************************************
   SUBROUTINE hfx_ri_init_read_input_from_hfx(ri_data, x_data, hfx_section, ri_section, qs_kind_set, &
                                              particle_set, atomic_kind_set, dft_control, para_env, irep, &
                                              nelectron_total, orb_basis_type, ri_basis_type)
      TYPE(hfx_ri_type), INTENT(INOUT)                   :: ri_data
      TYPE(hfx_type), INTENT(INOUT)                      :: x_data
      TYPE(section_vals_type), POINTER                   :: hfx_section, ri_section
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(mp_para_env_type)                             :: para_env
      INTEGER, INTENT(IN)                                :: irep, nelectron_total
      CHARACTER(LEN=*)                                   :: orb_basis_type, ri_basis_type

      CHARACTER(LEN=*), PARAMETER :: routineN = 'hfx_ri_init_read_input_from_hfx'

      CHARACTER(LEN=512)                                 :: error_msg
      CHARACTER(LEN=default_path_length)                 :: char_val, t_c_filename
      INTEGER                                            :: handle, unit_nr, unit_nr_dbcsr
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(section_vals_type), POINTER                   :: hf_sub_section

      CALL timeset(routineN, handle)

      NULLIFY (hf_sub_section)

      ri_data%hfx_pot = x_data%potential_parameter
      ri_data%ri_section => ri_section
      ri_data%hfx_section => hfx_section
      ri_data%eps_schwarz = x_data%screening_parameter%eps_schwarz
      ri_data%eps_schwarz_forces = x_data%screening_parameter%eps_schwarz_forces

      logger => cp_get_default_logger()
      unit_nr_dbcsr = cp_print_key_unit_nr(logger, ri_data%ri_section, "PRINT%RI_INFO", &
                                           extension=".dbcsrLog")

      unit_nr = cp_print_key_unit_nr(logger, ri_data%hfx_section, "HF_INFO", &
                                     extension=".scfLog")

      hf_sub_section => section_vals_get_subs_vals(hfx_section, "INTERACTION_POTENTIAL", i_rep_section=irep)
      CALL section_vals_val_get(hf_sub_section, "CUTOFF_RADIUS", explicit=ri_data%explicit_hfx_cutoff)
      CALL section_vals_val_get(hf_sub_section, "T_C_G_DATA", c_val=char_val)
      CALL compress(char_val, .TRUE.)

      IF (.NOT. file_exists(char_val)) THEN
         WRITE (error_msg, '(A,A,A)') "File not found. Please check T_C_G_DATA "// &
            "in the INTERACTION_POTENTIAL section"
         CPABORT(error_msg)
      ELSE
         t_c_filename = char_val
      END IF

      CALL hfx_ri_init_read_input(ri_data, ri_section, qs_kind_set, particle_set, atomic_kind_set, &
                                  orb_basis_type, ri_basis_type, para_env, unit_nr, unit_nr_dbcsr, &
                                  nelectron_total, t_c_filename=t_c_filename)

      IF (dft_control%smear .AND. ri_data%flavor == ri_mo) THEN
         CPABORT("RI_FLAVOR MO is not consistent with smearing. Please use RI_FLAVOR RHO.")
      END IF

      CALL timestop(handle)

   END SUBROUTINE hfx_ri_init_read_input_from_hfx

! **************************************************************************************************
!> \brief General routine for reading input of RI section and initializing RI data
!> \param ri_data ...
!> \param ri_section ...
!> \param qs_kind_set ...
!> \param particle_set ...
!> \param atomic_kind_set ...
!> \param orb_basis_type ...
!> \param ri_basis_type ...
!> \param para_env ...
!> \param unit_nr unit number of general output
!> \param unit_nr_dbcsr unit number for logging DBCSR tensor operations
!> \param nelectron_total ...
!> \param t_c_filename ...
! **************************************************************************************************
   SUBROUTINE hfx_ri_init_read_input(ri_data, ri_section, qs_kind_set, &
                                     particle_set, atomic_kind_set, orb_basis_type, ri_basis_type, para_env, &
                                     unit_nr, unit_nr_dbcsr, nelectron_total, t_c_filename)
      TYPE(hfx_ri_type), INTENT(INOUT)                   :: ri_data
      TYPE(section_vals_type), POINTER                   :: ri_section
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      CHARACTER(LEN=*), INTENT(IN)                       :: orb_basis_type, ri_basis_type
      TYPE(mp_para_env_type)                             :: para_env
      INTEGER, INTENT(IN)                                :: unit_nr, unit_nr_dbcsr, nelectron_total
      CHARACTER(LEN=*), INTENT(IN), OPTIONAL             :: t_c_filename

      CHARACTER(LEN=*), PARAMETER :: routineN = 'hfx_ri_init_read_input'

      INTEGER                                            :: handle
      LOGICAL                                            :: explicit, explicit_ri_cutoff
      REAL(dp)                                           :: eps_storage_scaling

      CALL timeset(routineN, handle)

      CALL section_vals_val_get(ri_section, "EPS_FILTER", r_val=ri_data%filter_eps)
      CALL section_vals_val_get(ri_section, "EPS_FILTER_2C", r_val=ri_data%filter_eps_2c)
      CALL section_vals_val_get(ri_section, "EPS_STORAGE_SCALING", r_val=eps_storage_scaling)
      ri_data%filter_eps_storage = ri_data%filter_eps*eps_storage_scaling
      CALL section_vals_val_get(ri_section, "EPS_FILTER_MO", r_val=ri_data%filter_eps_mo)

      ASSOCIATE (ri_metric => ri_data%ri_metric, hfx_pot => ri_data%hfx_pot)
         CALL section_vals_val_get(ri_section, "RI_METRIC", i_val=ri_metric%potential_type, explicit=explicit)
         IF (.NOT. explicit .OR. ri_metric%potential_type == 0) THEN
            ri_metric%potential_type = hfx_pot%potential_type
         END IF

         CALL section_vals_val_get(ri_section, "OMEGA", r_val=ri_metric%omega, explicit=explicit)
         IF (.NOT. explicit) THEN
            ri_metric%omega = hfx_pot%omega
         END IF

         CALL section_vals_val_get(ri_section, "CUTOFF_RADIUS", r_val=ri_metric%cutoff_radius, explicit=explicit_ri_cutoff)
         IF (.NOT. explicit_ri_cutoff) THEN
            IF (ri_metric%potential_type == do_potential_short) THEN
               CALL erfc_cutoff(ri_data%eps_schwarz, ri_metric%omega, ri_metric%cutoff_radius)
            ELSE
               ri_metric%cutoff_radius = hfx_pot%cutoff_radius
            END IF
         END IF

         CALL section_vals_val_get(ri_section, "SCALE_COULOMB", r_val=ri_metric%scale_coulomb, explicit=explicit)
         IF (.NOT. explicit) THEN
            ri_metric%scale_coulomb = hfx_pot%scale_coulomb
         END IF

         CALL section_vals_val_get(ri_section, "SCALE_LONGRANGE", r_val=ri_metric%scale_longrange, explicit=explicit)
         IF (.NOT. explicit) THEN
            ri_metric%scale_longrange = hfx_pot%scale_longrange
         END IF

         IF (ri_metric%potential_type == do_potential_id) ri_metric%cutoff_radius = 0.0_dp
         IF (hfx_pot%potential_type == do_potential_short .AND. .NOT. ri_data%explicit_hfx_cutoff) THEN
            ! Use the tighter 2c screening threshold for the exchange metric.
            CALL erfc_cutoff(ri_data%filter_eps_2c, hfx_pot%omega, hfx_pot%cutoff_radius)
         END IF

         ri_data%same_op = compare_potential_types(ri_metric, hfx_pot)
         IF (ri_metric%potential_type == do_potential_short .AND. &
             (explicit_ri_cutoff .OR. ri_data%explicit_hfx_cutoff)) THEN
            ! Distinct user-selected screening ranges require separate 2c matrices.
            ri_data%same_op = ri_data%same_op .AND. ri_metric%cutoff_radius == hfx_pot%cutoff_radius
         END IF
      END ASSOCIATE

      CALL section_vals_val_get(ri_section, "2C_MATRIX_FUNCTIONS", i_val=ri_data%t2c_method)
      CALL section_vals_val_get(ri_section, "EPS_EIGVAL", r_val=ri_data%eps_eigval)
      CALL section_vals_val_get(ri_section, "CHECK_2C_MATRIX", l_val=ri_data%check_2c_inv)
      CALL section_vals_val_get(ri_section, "CALC_COND_NUM", l_val=ri_data%calc_condnum)
      CALL section_vals_val_get(ri_section, "SQRT_ORDER", i_val=ri_data%t2c_sqrt_order)
      CALL section_vals_val_get(ri_section, "EPS_LANCZOS", r_val=ri_data%eps_lanczos)
      CALL section_vals_val_get(ri_section, "MAX_ITER_LANCZOS", i_val=ri_data%max_iter_lanczos)
      CALL section_vals_val_get(ri_section, "RI_FLAVOR", i_val=ri_data%flavor)
      CALL section_vals_val_get(ri_section, "EPS_PGF_ORB", r_val=ri_data%eps_pgf_orb)
      CALL section_vals_val_get(ri_section, "MIN_BLOCK_SIZE", i_val=ri_data%min_bsize)
      CALL section_vals_val_get(ri_section, "MAX_BLOCK_SIZE_MO", i_val=ri_data%max_bsize_MO)
      CALL section_vals_val_get(ri_section, "MEMORY_CUT", i_val=ri_data%n_mem_input)
      CALL section_vals_val_get(ri_section, "FLAVOR_SWITCH_MEMORY_CUT", i_val=ri_data%n_mem_flavor_switch)

      ri_data%orb_basis_type = orb_basis_type
      ri_data%ri_basis_type = ri_basis_type
      ri_data%nelectron_total = nelectron_total
      ri_data%input_flavor = ri_data%flavor

      IF (PRESENT(t_c_filename)) THEN
         ri_data%ri_metric%filename = t_c_filename
         ri_data%hfx_pot%filename = t_c_filename
      END IF

      ri_data%unit_nr_dbcsr = unit_nr_dbcsr
      ri_data%unit_nr = unit_nr
      ri_data%dbcsr_nflop = 0
      ri_data%dbcsr_time = 0.0_dp

      CALL hfx_ri_init(ri_data, qs_kind_set, particle_set, atomic_kind_set, para_env)

      CALL timestop(handle)

   END SUBROUTINE hfx_ri_init_read_input

! **************************************************************************************************
!> \brief ...
!> \param ri_data ...
!> \param qs_kind_set ...
!> \param particle_set ...
!> \param atomic_kind_set ...
!> \param para_env ...
! **************************************************************************************************
   SUBROUTINE hfx_ri_init(ri_data, qs_kind_set, particle_set, atomic_kind_set, para_env)
      TYPE(hfx_ri_type), INTENT(INOUT)                   :: ri_data
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(mp_para_env_type)                             :: para_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'hfx_ri_init'

      INTEGER                                            :: handle, i_mem, j_mem, MO_dim, natom, &
                                                            nkind, nproc
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: bsizes_AO_store, bsizes_RI_store, dist1, &
                                                            dist2, dist3, dist_AO_1, dist_AO_2, &
                                                            dist_RI
      INTEGER, DIMENSION(2)                              :: pdims_2d
      INTEGER, DIMENSION(3)                              :: pdims
      TYPE(distribution_3d_type)                         :: dist_3d
      TYPE(gto_basis_set_p_type), ALLOCATABLE, &
         DIMENSION(:)                                    :: basis_set_AO, basis_set_RI
      TYPE(mp_cart_type)                                 :: mp_comm_3d

      CALL cite_reference(Bussy2023)

      CALL timeset(routineN, handle)

      natom = SIZE(particle_set)
      nkind = SIZE(qs_kind_set, 1)
      nproc = para_env%num_pe

      pdims = 0
      CALL mp_comm_3d%create(para_env, 3, pdims)

      ALLOCATE (ri_data%bsizes_RI(natom))
      ALLOCATE (ri_data%bsizes_AO(natom))
      ALLOCATE (basis_set_RI(nkind), basis_set_AO(nkind))
      CALL basis_set_list_setup(basis_set_RI, ri_data%ri_basis_type, qs_kind_set)
      CALL get_particle_set(particle_set, qs_kind_set, nsgf=ri_data%bsizes_RI, basis=basis_set_RI)
      CALL basis_set_list_setup(basis_set_AO, ri_data%orb_basis_type, qs_kind_set)
      CALL get_particle_set(particle_set, qs_kind_set, nsgf=ri_data%bsizes_AO, basis=basis_set_AO)

      ALLOCATE (dist_RI(natom))
      ALLOCATE (dist_AO_1(natom))
      ALLOCATE (dist_AO_2(natom))
      CALL dbt_default_distvec(natom, pdims(1), ri_data%bsizes_RI, dist_RI)
      CALL dbt_default_distvec(natom, pdims(2), ri_data%bsizes_AO, dist_AO_1)
      CALL dbt_default_distvec(natom, pdims(3), ri_data%bsizes_AO, dist_AO_2)
      CALL distribution_3d_create(dist_3d, dist_RI, dist_ao_1, dist_ao_2, nkind, particle_set, &
                                  mp_comm_3d, own_comm=.TRUE.)

      ALLOCATE (ri_data%pgrid)
      CALL dbt_pgrid_create(para_env, pdims, ri_data%pgrid)

      ALLOCATE (ri_data%pgrid_2d)
      pdims_2d = 0
      CALL dbt_pgrid_create(para_env, pdims_2d, ri_data%pgrid_2d)

      ri_data%dist_3d = dist_3d

      CALL dbt_distribution_new(ri_data%dist, ri_data%pgrid, &
                                dist_RI, dist_AO_1, dist_AO_2)

      DEALLOCATE (dist_AO_1, dist_AO_2, dist_RI)

      ri_data%num_pe = para_env%num_pe

      ! initialize tensors expressed in basis representation
      CALL pgf_block_sizes(atomic_kind_set, basis_set_AO, ri_data%min_bsize, ri_data%bsizes_AO_split)
      CALL pgf_block_sizes(atomic_kind_set, basis_set_RI, ri_data%min_bsize, ri_data%bsizes_RI_split)

      CALL pgf_block_sizes(atomic_kind_set, basis_set_AO, 1, bsizes_AO_store)
      CALL pgf_block_sizes(atomic_kind_set, basis_set_RI, 1, bsizes_RI_store)

      CALL split_block_sizes([SUM(ri_data%bsizes_AO)], ri_data%bsizes_AO_fit, default_block_size)
      CALL split_block_sizes([SUM(ri_data%bsizes_RI)], ri_data%bsizes_RI_fit, default_block_size)

      IF (ri_data%flavor == ri_pmat) THEN

         !2 batching loops in RHO flavor SCF calculations => need to take the square root of MEMORY_CUT
         ri_data%n_mem = ri_data%n_mem_input
         ri_data%n_mem_RI = ri_data%n_mem_input

         CALL create_tensor_batches(ri_data%bsizes_AO_split, ri_data%n_mem, ri_data%starts_array_mem, &
                                    ri_data%ends_array_mem, ri_data%starts_array_mem_block, &
                                    ri_data%ends_array_mem_block)

         CALL create_tensor_batches(ri_data%bsizes_RI_split, ri_data%n_mem_RI, &
                                    ri_data%starts_array_RI_mem, ri_data%ends_array_RI_mem, &
                                    ri_data%starts_array_RI_mem_block, ri_data%ends_array_RI_mem_block)

         ALLOCATE (ri_data%pgrid_1)
         ALLOCATE (ri_data%pgrid_2)
         pdims = 0

         CALL dbt_mp_dims_create(nproc, pdims, [SIZE(ri_data%bsizes_AO_split), SIZE(ri_data%bsizes_RI_split), &
                                                SIZE(ri_data%bsizes_AO_split)])

         CALL dbt_pgrid_create(para_env, pdims, ri_data%pgrid_1)

         pdims = pdims([2, 1, 3])
         CALL dbt_pgrid_create(para_env, pdims, ri_data%pgrid_2)

         ALLOCATE (ri_data%t_3c_int_ctr_1(1, 1))
         CALL create_3c_tensor(ri_data%t_3c_int_ctr_1(1, 1), dist1, dist2, dist3, &
                               ri_data%pgrid_1, ri_data%bsizes_AO_split, ri_data%bsizes_RI_split, &
                               ri_data%bsizes_AO_split, [1, 2], [3], name="(AO RI | AO)")
         DEALLOCATE (dist1, dist2, dist3)

         ALLOCATE (ri_data%blk_indices(ri_data%n_mem, ri_data%n_mem_RI))
         ALLOCATE (ri_data%store_3c(ri_data%n_mem, ri_data%n_mem_RI))
         DO i_mem = 1, ri_data%n_mem
         DO j_mem = 1, ri_data%n_mem_RI
            CALL alloc_containers(ri_data%store_3c(i_mem, j_mem), 1)
         END DO
         END DO

         ALLOCATE (ri_data%t_3c_int_ctr_2(1, 1))
         CALL create_3c_tensor(ri_data%t_3c_int_ctr_2(1, 1), dist1, dist2, dist3, &
                               ri_data%pgrid_1, ri_data%bsizes_AO_split, ri_data%bsizes_RI_split, &
                               ri_data%bsizes_AO_split, [1, 2], [3], name="(AO RI | AO)")
         DEALLOCATE (dist1, dist2, dist3)

         ALLOCATE (ri_data%t_3c_int_ctr_3(1, 1))
         CALL create_3c_tensor(ri_data%t_3c_int_ctr_3(1, 1), dist1, dist2, dist3, &
                               ri_data%pgrid_2, ri_data%bsizes_RI_split, ri_data%bsizes_AO_split, &
                               ri_data%bsizes_AO_split, [1], [2, 3], name="(RI | AO AO)")
         DEALLOCATE (dist1, dist2, dist3)

         ALLOCATE (ri_data%t_2c_int(1, 1))
         CALL create_2c_tensor(ri_data%t_2c_int(1, 1), dist1, dist2, ri_data%pgrid_2d, &
                               ri_data%bsizes_RI_split, ri_data%bsizes_RI_split, &
                               name="(RI | RI)")
         DEALLOCATE (dist1, dist2)

         !We store previous Pmat and KS mat, so that we can work with Delta P and gain sprasity as we go
         ALLOCATE (ri_data%rho_ao_t(2, 1))
         CALL create_2c_tensor(ri_data%rho_ao_t(1, 1), dist1, dist2, ri_data%pgrid_2d, &
                               ri_data%bsizes_AO_split, ri_data%bsizes_AO_split, &
                               name="(AO | AO)")
         DEALLOCATE (dist1, dist2)
         CALL dbt_create(ri_data%rho_ao_t(1, 1), ri_data%rho_ao_t(2, 1))

         ALLOCATE (ri_data%ks_t(2, 1))
         CALL create_2c_tensor(ri_data%ks_t(1, 1), dist1, dist2, ri_data%pgrid_2d, &
                               ri_data%bsizes_AO_split, ri_data%bsizes_AO_split, &
                               name="(AO | AO)")
         DEALLOCATE (dist1, dist2)
         CALL dbt_create(ri_data%ks_t(1, 1), ri_data%ks_t(2, 1))

      ELSE IF (ri_data%flavor == ri_mo) THEN
         ALLOCATE (ri_data%t_2c_int(2, 1))

         CALL create_2c_tensor(ri_data%t_2c_int(1, 1), dist1, dist2, ri_data%pgrid_2d, &
                               ri_data%bsizes_RI_fit, ri_data%bsizes_RI_fit, &
                               name="(RI | RI)")
         CALL dbt_create(ri_data%t_2c_int(1, 1), ri_data%t_2c_int(2, 1))

         DEALLOCATE (dist1, dist2)

         ALLOCATE (ri_data%t_3c_int_ctr_1(1, 1))

         ALLOCATE (ri_data%pgrid_1)
         ALLOCATE (ri_data%pgrid_2)
         pdims = 0

         ri_data%n_mem = ri_data%n_mem_input**2
         IF (ri_data%n_mem > ri_data%nelectron_total/2) ri_data%n_mem = MAX(ri_data%nelectron_total/2, 1)
         ! Size of dimension corresponding to MOs is nelectron/2 and divided by the memory factor
         ! we are using ceiling of that division to make sure that no MO dimension (after memory cut)
         ! is larger than this (it is however not a problem for load balancing if actual MO dimension
         ! is slightly smaller)
         MO_dim = MAX((ri_data%nelectron_total/2 - 1)/ri_data%n_mem + 1, 1)
         MO_dim = (MO_dim - 1)/ri_data%max_bsize_MO + 1

         pdims = 0
         CALL dbt_mp_dims_create(nproc, pdims, [SIZE(ri_data%bsizes_AO_split), SIZE(ri_data%bsizes_RI_split), MO_dim])

         CALL dbt_pgrid_create(para_env, pdims, ri_data%pgrid_1)

         pdims = pdims([3, 2, 1])
         CALL dbt_pgrid_create(para_env, pdims, ri_data%pgrid_2)

         CALL create_3c_tensor(ri_data%t_3c_int_ctr_1(1, 1), dist1, dist2, dist3, &
                               ri_data%pgrid_1, ri_data%bsizes_AO_split, ri_data%bsizes_RI_split, ri_data%bsizes_AO_split, &
                               [1, 2], [3], name="(AO RI | AO)")
         DEALLOCATE (dist1, dist2, dist3)

         ALLOCATE (ri_data%t_3c_int_ctr_2(1, 1))
         CALL create_3c_tensor(ri_data%t_3c_int_ctr_2(1, 1), dist1, dist2, dist3, &
                               ri_data%pgrid_2, ri_data%bsizes_AO_split, ri_data%bsizes_RI_split, ri_data%bsizes_AO_split, &
                               [1], [2, 3], name="(AO | RI AO)")
         DEALLOCATE (dist1, dist2, dist3)

      END IF

      !For forces
      ALLOCATE (ri_data%t_2c_inv(1, 1))
      CALL create_2c_tensor(ri_data%t_2c_inv(1, 1), dist1, dist2, ri_data%pgrid_2d, &
                            ri_data%bsizes_RI_split, ri_data%bsizes_RI_split, &
                            name="(RI | RI)")
      DEALLOCATE (dist1, dist2)

      ALLOCATE (ri_data%t_2c_pot(1, 1))
      CALL create_2c_tensor(ri_data%t_2c_pot(1, 1), dist1, dist2, ri_data%pgrid_2d, &
                            ri_data%bsizes_RI_split, ri_data%bsizes_RI_split, &
                            name="(RI | RI)")
      DEALLOCATE (dist1, dist2)

      CALL timestop(handle)

   END SUBROUTINE hfx_ri_init

! **************************************************************************************************
!> \brief ...
!> \param ri_data ...
! **************************************************************************************************
   SUBROUTINE hfx_ri_write_stats(ri_data)
      TYPE(hfx_ri_type), INTENT(IN)                      :: ri_data

      REAL(dp)                                           :: my_flop_rate

      ASSOCIATE (unit_nr => ri_data%unit_nr, dbcsr_nflop => ri_data%dbcsr_nflop, &
                 dbcsr_time => ri_data%dbcsr_time, num_pe => ri_data%num_pe)
         my_flop_rate = REAL(dbcsr_nflop, dp)/(1.0E09_dp*ri_data%dbcsr_time)
         IF (unit_nr > 0) WRITE (UNIT=unit_nr, FMT="(/T2,A,T73,ES8.2)") &
            "RI-HFX PERFORMANCE| DBT total number of flops:", REAL(dbcsr_nflop*num_pe, dp)
         IF (unit_nr > 0) WRITE (UNIT=unit_nr, FMT="(T2,A,T66,F15.2)") &
            "RI-HFX PERFORMANCE| DBT total execution time:", dbcsr_time
         IF (unit_nr > 0) WRITE (UNIT=unit_nr, FMT="(T2,A,T66,F15.2)") &
            "RI-HFX PERFORMANCE| DBT flop rate (Gflops / MPI rank):", my_flop_rate
      END ASSOCIATE
   END SUBROUTINE hfx_ri_write_stats

! **************************************************************************************************
!> \brief ...
!> \param ri_data ...
!> \param write_stats ...
! **************************************************************************************************
   SUBROUTINE hfx_ri_release(ri_data, write_stats)
      TYPE(hfx_ri_type), INTENT(INOUT)                   :: ri_data
      LOGICAL, OPTIONAL                                  :: write_stats

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'hfx_ri_release'

      INTEGER                                            :: handle, i, i_mem, ispin, j, j_mem, unused
      LOGICAL                                            :: my_write_stats

      CALL timeset(routineN, handle)

      my_write_stats = .TRUE.
      IF (PRESENT(write_stats)) my_write_stats = write_stats
      IF (my_write_stats) CALL hfx_ri_write_stats(ri_data)

      IF (ASSOCIATED(ri_data%pgrid)) THEN
         CALL dbt_pgrid_destroy(ri_data%pgrid)
         DEALLOCATE (ri_data%pgrid)
      END IF
      IF (ASSOCIATED(ri_data%pgrid_1)) THEN
         CALL dbt_pgrid_destroy(ri_data%pgrid_1)
         DEALLOCATE (ri_data%pgrid_1)
      END IF
      IF (ASSOCIATED(ri_data%pgrid_2)) THEN
         CALL dbt_pgrid_destroy(ri_data%pgrid_2)
         DEALLOCATE (ri_data%pgrid_2)
      END IF
      IF (ASSOCIATED(ri_data%pgrid_2d)) THEN
         CALL dbt_pgrid_destroy(ri_data%pgrid_2d)
         DEALLOCATE (ri_data%pgrid_2d)
      END IF

      CALL distribution_3d_destroy(ri_data%dist_3d)
      CALL dbt_distribution_destroy(ri_data%dist)

      DEALLOCATE (ri_data%bsizes_RI)
      DEALLOCATE (ri_data%bsizes_AO)
      DEALLOCATE (ri_data%bsizes_AO_split)
      DEALLOCATE (ri_data%bsizes_RI_split)
      DEALLOCATE (ri_data%bsizes_AO_fit)
      DEALLOCATE (ri_data%bsizes_RI_fit)

      IF (ri_data%flavor == ri_pmat) THEN
         DO i_mem = 1, ri_data%n_mem
         DO j_mem = 1, ri_data%n_mem_RI
            CALL dealloc_containers(ri_data%store_3c(i_mem, j_mem), unused)
         END DO
         END DO

         DO j = 1, SIZE(ri_data%t_3c_int_ctr_1, 2)
            DO i = 1, SIZE(ri_data%t_3c_int_ctr_1, 1)
               CALL dbt_destroy(ri_data%t_3c_int_ctr_1(i, j))
            END DO
         END DO
         DEALLOCATE (ri_data%t_3c_int_ctr_1)

         DO j = 1, SIZE(ri_data%t_3c_int_ctr_2, 2)
            DO i = 1, SIZE(ri_data%t_3c_int_ctr_2, 1)
               CALL dbt_destroy(ri_data%t_3c_int_ctr_2(i, j))
            END DO
         END DO
         DEALLOCATE (ri_data%t_3c_int_ctr_2)

         DO j = 1, SIZE(ri_data%t_3c_int_ctr_3, 2)
            DO i = 1, SIZE(ri_data%t_3c_int_ctr_3, 1)
               CALL dbt_destroy(ri_data%t_3c_int_ctr_3(i, j))
            END DO
         END DO
         DEALLOCATE (ri_data%t_3c_int_ctr_3)

         DO j = 1, SIZE(ri_data%t_2c_int, 2)
            DO i = 1, SIZE(ri_data%t_2c_int, 1)
               CALL dbt_destroy(ri_data%t_2c_int(i, j))
            END DO
         END DO
         DEALLOCATE (ri_data%t_2c_int)

         DO j = 1, SIZE(ri_data%rho_ao_t, 2)
            DO i = 1, SIZE(ri_data%rho_ao_t, 1)
               CALL dbt_destroy(ri_data%rho_ao_t(i, j))
            END DO
         END DO
         DEALLOCATE (ri_data%rho_ao_t)

         DO j = 1, SIZE(ri_data%ks_t, 2)
            DO i = 1, SIZE(ri_data%ks_t, 1)
               CALL dbt_destroy(ri_data%ks_t(i, j))
            END DO
         END DO
         DEALLOCATE (ri_data%ks_t)

         DEALLOCATE (ri_data%starts_array_mem_block, ri_data%ends_array_mem_block, &
                     ri_data%starts_array_mem, ri_data%ends_array_mem)
         DEALLOCATE (ri_data%starts_array_RI_mem_block, ri_data%ends_array_RI_mem_block, &
                     ri_data%starts_array_RI_mem, ri_data%ends_array_RI_mem)

         DEALLOCATE (ri_data%blk_indices)
         DEALLOCATE (ri_data%store_3c)
      ELSE IF (ri_data%flavor == ri_mo) THEN
         CALL dbt_destroy(ri_data%t_3c_int_ctr_1(1, 1))
         CALL dbt_destroy(ri_data%t_3c_int_ctr_2(1, 1))
         DEALLOCATE (ri_data%t_3c_int_ctr_1)
         DEALLOCATE (ri_data%t_3c_int_ctr_2)

         DO ispin = 1, SIZE(ri_data%t_3c_int_mo, 1)
            CALL dbt_destroy(ri_data%t_3c_int_mo(ispin, 1, 1))
            CALL dbt_destroy(ri_data%t_3c_ctr_RI(ispin, 1, 1))
            CALL dbt_destroy(ri_data%t_3c_ctr_KS(ispin, 1, 1))
            CALL dbt_destroy(ri_data%t_3c_ctr_KS_copy(ispin, 1, 1))
         END DO
         DO ispin = 1, 2
            CALL dbt_destroy(ri_data%t_2c_int(ispin, 1))
         END DO
         DEALLOCATE (ri_data%t_2c_int)
         DEALLOCATE (ri_data%t_3c_int_mo)
         DEALLOCATE (ri_data%t_3c_ctr_RI)
         DEALLOCATE (ri_data%t_3c_ctr_KS)
         DEALLOCATE (ri_data%t_3c_ctr_KS_copy)
      END IF

      DO j = 1, SIZE(ri_data%t_2c_inv, 2)
         DO i = 1, SIZE(ri_data%t_2c_inv, 1)
            CALL dbt_destroy(ri_data%t_2c_inv(i, j))
         END DO
      END DO
      DEALLOCATE (ri_data%t_2c_inv)

      DO j = 1, SIZE(ri_data%t_2c_pot, 2)
         DO i = 1, SIZE(ri_data%t_2c_pot, 1)
            CALL dbt_destroy(ri_data%t_2c_pot(i, j))
         END DO
      END DO
      DEALLOCATE (ri_data%t_2c_pot)

      IF (ALLOCATED(ri_data%kp_mat_2c_pot)) THEN
         DO j = 1, SIZE(ri_data%kp_mat_2c_pot, 2)
            DO i = 1, SIZE(ri_data%kp_mat_2c_pot, 1)
               CALL dbcsr_release(ri_data%kp_mat_2c_pot(i, j))
            END DO
         END DO
         DEALLOCATE (ri_data%kp_mat_2c_pot)
      END IF

      IF (ALLOCATED(ri_data%kp_t_3c_G_sub)) THEN
         DO i = 1, SIZE(ri_data%kp_t_3c_G_sub)
            CALL dbt_destroy(ri_data%kp_t_3c_G_sub(i))
         END DO
         DEALLOCATE (ri_data%kp_t_3c_G_sub)
      END IF
      IF (ALLOCATED(ri_data%kp_G_to_RI)) DEALLOCATE (ri_data%kp_G_to_RI)
      IF (ALLOCATED(ri_data%kp_RI_atom)) DEALLOCATE (ri_data%kp_RI_atom)
      IF (ALLOCATED(ri_data%kp_RI_neighbors)) DEALLOCATE (ri_data%kp_RI_neighbors)
      ri_data%kp_G_ngroups = 0

      IF (ALLOCATED(ri_data%kp_t_3c_int)) THEN
         DO i = 1, SIZE(ri_data%kp_t_3c_int)
            CALL dbt_destroy(ri_data%kp_t_3c_int(i))
         END DO
         DEALLOCATE (ri_data%kp_t_3c_int)
      END IF

      IF (ALLOCATED(ri_data%rho_ao_t)) THEN
         DO j = 1, SIZE(ri_data%rho_ao_t, 2)
            DO i = 1, SIZE(ri_data%rho_ao_t, 1)
               CALL dbt_destroy(ri_data%rho_ao_t(i, j))
            END DO
         END DO
         DEALLOCATE (ri_data%rho_ao_t)
      END IF

      IF (ALLOCATED(ri_data%ks_t)) THEN
         DO j = 1, SIZE(ri_data%ks_t, 2)
            DO i = 1, SIZE(ri_data%ks_t, 1)
               CALL dbt_destroy(ri_data%ks_t(i, j))
            END DO
         END DO
         DEALLOCATE (ri_data%ks_t)
      END IF

      IF (ALLOCATED(ri_data%iatom_to_subgroup)) THEN
         DO i = 1, SIZE(ri_data%iatom_to_subgroup)
            DEALLOCATE (ri_data%iatom_to_subgroup(i)%array)
         END DO
         DEALLOCATE (ri_data%iatom_to_subgroup)
      END IF

      CALL timestop(handle)
   END SUBROUTINE hfx_ri_release

! **************************************************************************************************
!> \brief - This routine allocates and initializes the basis_info and basis_parameter types
!> \param basis_parameter ...
!> \param basis_info ...
!> \param qs_kind_set ...
!> \param basis_type ...
!> \par History
!>      07.2011 refactored
! **************************************************************************************************
   SUBROUTINE hfx_create_basis_types(basis_parameter, basis_info, qs_kind_set, &
                                     basis_type)
      TYPE(hfx_basis_type), DIMENSION(:), POINTER        :: basis_parameter
      TYPE(hfx_basis_info_type)                          :: basis_info
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      CHARACTER(LEN=*)                                   :: basis_type

      CHARACTER(LEN=*), PARAMETER :: routineN = 'hfx_create_basis_types'

      INTEGER                                            :: first, handle, i, ikind, iset, j, nc, &
                                                            nkind, nl_count, nset
      INTEGER, DIMENSION(:), POINTER                     :: nshell
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis_a

      CALL timeset(routineN, handle)

      ! BASIS parameter
      nkind = SIZE(qs_kind_set, 1)
      !
      ALLOCATE (basis_parameter(nkind))
      CALL get_qs_kind_set(qs_kind_set, maxsgf=basis_info%max_sgf, maxsgf_set=basis_info%max_sgf_set, &
                           maxnset=basis_info%max_set, maxlgto=basis_info%max_am, basis_type=basis_type)
      basis_info%max_pgf = 0
      DO ikind = 1, nkind
         CALL get_qs_kind(qs_kind_set(ikind), basis_set=orb_basis_a, basis_type=basis_type)
         CALL get_gto_basis_set(gto_basis_set=orb_basis_a, &
                                lmax=basis_parameter(ikind)%lmax, &
                                lmin=basis_parameter(ikind)%lmin, &
                                npgf=basis_parameter(ikind)%npgf, &
                                nset=basis_parameter(ikind)%nset, &
                                zet=basis_parameter(ikind)%zet, &
                                nsgf_set=basis_parameter(ikind)%nsgf, &
                                first_sgf=basis_parameter(ikind)%first_sgf, &
                                sphi=basis_parameter(ikind)%sphi, &
                                gcc=basis_parameter(ikind)%gcc, &
                                nsgf=basis_parameter(ikind)%nsgf_total, &
                                l=basis_parameter(ikind)%nl, &
                                nshell=basis_parameter(ikind)%nshell, &
                                set_radius=basis_parameter(ikind)%set_radius, &
                                pgf_radius=basis_parameter(ikind)%pgf_radius, &
                                kind_radius=basis_parameter(ikind)%kind_radius)
         CALL prepare_eri4_contraction(orb_basis_a, basis_parameter(ikind)%contraction)
         ALLOCATE (basis_parameter(ikind)%nsgfl(0:basis_info%max_am, basis_info%max_set))
         basis_parameter(ikind)%nsgfl = 0
         nset = basis_parameter(ikind)%nset
         nshell => basis_parameter(ikind)%nshell
         ALLOCATE (basis_parameter(ikind)%max_contraction(nset))
         DO iset = 1, nset
            ASSOCIATE (basis => basis_parameter(ikind))
               basis_info%max_pgf = MAX(basis_info%max_pgf, basis%npgf(iset))
               nc = basis%npgf(iset)*ncoset(basis%lmax(iset))
               first = basis%first_sgf(1, iset)
               ! Largest column 1-norm of the Cartesian-to-spherical contraction for this shell set.
               basis%max_contraction(iset) = MAXVAL([(SUM(ABS(basis%sphi(1:nc, j))), j=first, first + basis%nsgf(iset) - 1)])
            END ASSOCIATE
            DO i = 0, basis_info%max_am
               nl_count = 0
               DO j = 1, nshell(iset)
                  IF (basis_parameter(ikind)%nl(j, iset) == i) nl_count = nl_count + 1
               END DO
               basis_parameter(ikind)%nsgfl(i, iset) = nl_count
            END DO
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE hfx_create_basis_types

! **************************************************************************************************
!> \brief - This routine allocates and initializes hfx_libheric_basis_parameter types, i.e.
!>          hfx_basis_parameter types constraint to a specific angular momentum l
!> \param basis_parameter contains the basis sets used to construct hfx_libheric_basis_parameter
!> \param basis_parameter_l libheric basis sets (one per angular momentum and atom kind)
!> \param l_max maximum angular momentum to consider
!> \param eps_pgf_orb needed to reinitialize radii
!> \par History
!>      09.2026 created [Johannes Menzel]
!> \author Johannes Menzel
! **************************************************************************************************
   SUBROUTINE hfx_libheric_create_basis_types(basis_parameter, basis_parameter_l, l_max, &
                                              eps_pgf_orb)
      TYPE(hfx_basis_type), DIMENSION(:), INTENT(IN), &
         POINTER                                         :: basis_parameter
      TYPE(hfx_libheric_basis_type), ALLOCATABLE, &
         DIMENSION(:, :), INTENT(OUT)                    :: basis_parameter_l
      INTEGER, INTENT(IN)                                :: l_max
      REAL(KIND=dp), INTENT(IN)                          :: eps_pgf_orb

      CHARACTER(LEN=*), PARAMETER :: routineN = 'hfx_libheric_create_basis_types'

      INTEGER :: first_pgf, first_pgf_red, handle, ikind, ipgf, iset, iset_red, isgf, ishl, &
         ishl_red, l, max_co, max_pgf, max_pgf_a, max_shl, max_shl_a, nkind, nshellsets, sgf_ctr
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis_reduced
      TYPE(hfx_basis_type), POINTER                      :: orb_a

      CALL timeset(routineN, handle)

      nkind = SIZE(basis_parameter, 1)
      ALLOCATE (basis_parameter_l(nkind, 0:l_max))

      DO ikind = 1, nkind
         orb_a => basis_parameter(ikind)
         !! Use temporary gto_basis_set to re-init orb_radii per l
         NULLIFY (orb_basis_reduced)
         CALL allocate_gto_basis_set(orb_basis_reduced)
         max_co = SIZE(orb_a%sphi, 1)
         max_pgf_a = MAXVAL(orb_a%npgf(1:orb_a%nset))
         max_shl_a = MAXVAL(orb_a%nshell(1:orb_a%nset))
         ALLOCATE (orb_basis_reduced%set_radius(orb_a%nset))
         ALLOCATE (orb_basis_reduced%npgf(orb_a%nset), orb_basis_reduced%nshell(orb_a%nset), &
                   orb_basis_reduced%nsgf_set(orb_a%nset))
         ALLOCATE (orb_basis_reduced%l(max_shl_a, orb_a%nset))
         ALLOCATE (orb_basis_reduced%first_sgf(max_shl_a, orb_a%nset))
         ALLOCATE (orb_basis_reduced%zet(max_pgf_a, orb_a%nset))
         ALLOCATE (orb_basis_reduced%pgf_radius(max_pgf_a, orb_a%nset))
         ALLOCATE (orb_basis_reduced%gcc(max_pgf_a, max_shl_a, orb_a%nset))
         ALLOCATE (orb_basis_reduced%sphi(max_co, orb_a%nsgf_total))
         orb_basis_reduced%pgf_radius = 0.0_dp
         DO l = 0, l_max
            iset_red = 0
            sgf_ctr = 1
            DO iset = 1, orb_a%nset
               !! Extract sets containg GTOs with angular momentum l
               IF (orb_a%lmin(iset) <= l .AND. l <= orb_a%lmax(iset)) THEN
                  iset_red = iset_red + 1
                  ishl_red = 0
                  DO ishl = 1, orb_a%nshell(iset)
                     !! Extract shells with angular momentum l
                     IF (orb_a%nl(ishl, iset) == l) THEN
                        ishl_red = ishl_red + 1
                        !! Clear sphi -> original sphi might contain angular momenta != l
                        orb_basis_reduced%sphi(1:SIZE(orb_basis_reduced%sphi, 1), &
                                               sgf_ctr:sgf_ctr + nso(l) - 1) = 0
                        orb_basis_reduced%l(ishl_red, iset_red) = l
                        DO ipgf = 1, orb_a%npgf(iset)
                           orb_basis_reduced%gcc(ipgf, ishl_red, iset_red) = &
                              orb_a%gcc(ipgf, ishl, iset)
                           DO isgf = 0, nso(l) - 1
                              first_pgf = 1 + (ipgf - 1)*ncoset(orb_a%lmax(iset)) + ncoset(l - 1)
                              first_pgf_red = 1 + (ipgf - 1)*nco(l)
                              orb_basis_reduced%sphi(first_pgf_red:first_pgf_red + nco(l) - 1, &
                                                     sgf_ctr + isgf) = &
                                 orb_a%sphi(first_pgf:first_pgf + nco(l) - 1, &
                                            orb_a%first_sgf(ishl, iset) + isgf)
                           END DO
                        END DO
                        orb_basis_reduced%first_sgf(ishl_red, iset_red) = sgf_ctr
                        sgf_ctr = sgf_ctr + nso(l)
                     END IF
                  END DO
                  orb_basis_reduced%nshell(iset_red) = ishl_red
                  orb_basis_reduced%npgf(iset_red) = orb_a%npgf(iset)
                  orb_basis_reduced%zet(1:max_pgf_a, iset_red) = orb_a%zet(1:max_pgf_a, iset)
                  orb_basis_reduced%nsgf_set(iset_red) = ishl_red*nso(l)
               END IF
            END DO
            orb_basis_reduced%nset = iset_red
            !! Reinitialize radii since they might be lower for a specific angular momentum l
            CALL init_interaction_radii_orb_basis(orb_basis_reduced, eps_pgf_orb)

            max_shl = 0
            max_pgf = 0
            IF (iset_red > 0) THEN
               max_shl = MAXVAL(orb_basis_reduced%nshell(1:iset_red))
               max_pgf = MAXVAL(orb_basis_reduced%npgf(1:iset_red))
            END IF

            ASSOCIATE (bp => basis_parameter_l(ikind, l))

               ALLOCATE (bp%npgf(iset_red))
               ALLOCATE (bp%zet(max_pgf, iset_red))
               ALLOCATE (bp%gcc(max_pgf, max_shl, iset_red))
               ALLOCATE (bp%sphi(max_pgf*nco(l), sgf_ctr - 1))
               ALLOCATE (bp%nsgf(iset_red))
               ALLOCATE (bp%first_sgf(max_shl, iset_red))
               ALLOCATE (bp%nshell(iset_red))
               ALLOCATE (bp%set_radius(iset_red))
               ALLOCATE (bp%pgf_radius(max_pgf, iset_red))
               ALLOCATE (bp%global_set(iset_red))
               ALLOCATE (bp%global_shl(max_shl, iset_red))

               bp%npgf(:) = orb_basis_reduced%npgf(1:iset_red)
               bp%nset = orb_basis_reduced%nset
               bp%zet(:, :) = orb_basis_reduced%zet(1:max_pgf, 1:iset_red)
               bp%gcc(:, :, :) = orb_basis_reduced%gcc(1:max_pgf, 1:max_shl, 1:iset_red)
               bp%sphi(:, :) = orb_basis_reduced%sphi(1:max_pgf*nco(l), 1:sgf_ctr - 1)
               bp%nsgf(:) = orb_basis_reduced%nsgf_set(1:iset_red)
               bp%first_sgf(:, :) = orb_basis_reduced%first_sgf(1:max_shl, 1:iset_red)
               bp%nsgf_total = SUM(orb_basis_reduced%nsgf_set(1:iset_red))
               bp%nshell(:) = orb_basis_reduced%nshell(1:iset_red)
               bp%set_radius(:) = orb_basis_reduced%set_radius(1:iset_red)
               bp%pgf_radius(:, :) = orb_basis_reduced%pgf_radius(1:max_pgf, 1:iset_red)
               bp%kind_radius = orb_basis_reduced%kind_radius

               iset_red = 0
               nshellsets = 0
               DO iset = 1, orb_a%nset
                  IF (orb_a%lmin(iset) <= l .AND. l <= orb_a%lmax(iset)) THEN
                     iset_red = iset_red + 1
                     ishl_red = 0
                     bp%global_set(iset_red) = iset
                     bp%global_shl(:, iset_red) = -1
                     DO ishl = 1, orb_a%nshell(iset)
                        IF (orb_a%nl(ishl, iset) == l) THEN
                           ishl_red = ishl_red + 1
                           nshellsets = nshellsets + 1
                           bp%global_shl(ishl_red, iset_red) = ishl
                        END IF
                     END DO
                  END IF
               END DO
               bp%nshellsets = nshellsets
            END ASSOCIATE
         END DO
         CALL deallocate_gto_basis_set(orb_basis_reduced)
      END DO

      CALL timestop(handle)

   END SUBROUTINE hfx_libheric_create_basis_types

! **************************************************************************************************
!> \brief Deallocate all basis_sets
!> \param basis_parameter_l all libheric basis sets to deallocate
! **************************************************************************************************
   SUBROUTINE hfx_libheric_free_basis_types(basis_parameter_l)
      TYPE(hfx_libheric_basis_type), ALLOCATABLE, &
         DIMENSION(:, :)                                 :: basis_parameter_l

      INTEGER                                            :: ikind, l

      IF (ALLOCATED(basis_parameter_l)) THEN
         DO l = LBOUND(basis_parameter_l, 2), UBOUND(basis_parameter_l, 2)
            DO ikind = 1, SIZE(basis_parameter_l, 1)
               IF (ALLOCATED(basis_parameter_l(ikind, l)%npgf)) DEALLOCATE (basis_parameter_l(ikind, l)%npgf)
               IF (ALLOCATED(basis_parameter_l(ikind, l)%zet)) DEALLOCATE (basis_parameter_l(ikind, l)%zet)
               IF (ALLOCATED(basis_parameter_l(ikind, l)%gcc)) DEALLOCATE (basis_parameter_l(ikind, l)%gcc)
               IF (ALLOCATED(basis_parameter_l(ikind, l)%sphi)) DEALLOCATE (basis_parameter_l(ikind, l)%sphi)
               IF (ALLOCATED(basis_parameter_l(ikind, l)%nsgf)) DEALLOCATE (basis_parameter_l(ikind, l)%nsgf)
               IF (ALLOCATED(basis_parameter_l(ikind, l)%first_sgf)) DEALLOCATE (basis_parameter_l(ikind, l)%first_sgf)
               IF (ALLOCATED(basis_parameter_l(ikind, l)%nshell)) DEALLOCATE (basis_parameter_l(ikind, l)%nshell)
               IF (ALLOCATED(basis_parameter_l(ikind, l)%set_radius)) DEALLOCATE (basis_parameter_l(ikind, l)%set_radius)
               IF (ALLOCATED(basis_parameter_l(ikind, l)%pgf_radius)) DEALLOCATE (basis_parameter_l(ikind, l)%pgf_radius)
               IF (ALLOCATED(basis_parameter_l(ikind, l)%global_set)) DEALLOCATE (basis_parameter_l(ikind, l)%global_set)
               IF (ALLOCATED(basis_parameter_l(ikind, l)%global_shl)) DEALLOCATE (basis_parameter_l(ikind, l)%global_shl)
            END DO
         END DO
         DEALLOCATE (basis_parameter_l)
      END IF
   END SUBROUTINE hfx_libheric_free_basis_types

! **************************************************************************************************
!> \brief ...
!> \param basis_parameter ...
! **************************************************************************************************
   SUBROUTINE hfx_release_basis_types(basis_parameter)
      TYPE(hfx_basis_type), DIMENSION(:), POINTER        :: basis_parameter

      CHARACTER(LEN=*), PARAMETER :: routineN = 'hfx_release_basis_types'

      INTEGER                                            :: handle, i

      CALL timeset(routineN, handle)

      DO i = 1, SIZE(basis_parameter)
         IF (ASSOCIATED(basis_parameter(i)%nsgfl)) DEALLOCATE (basis_parameter(i)%nsgfl)
         ! gfortran may skip allocatable components when deallocating the pointer array.
         IF (ALLOCATED(basis_parameter(i)%max_contraction)) DEALLOCATE (basis_parameter(i)%max_contraction)
         IF (ALLOCATED(basis_parameter(i)%contraction)) DEALLOCATE (basis_parameter(i)%contraction)
      END DO
      DEALLOCATE (basis_parameter)
      CALL timestop(handle)

   END SUBROUTINE hfx_release_basis_types

! **************************************************************************************************
!> \brief - Parses the memory section
!> \param memory_parameter ...
!> \param hf_sub_section ...
!> \param skip_disk ...
!> \param skip_in_core_forces ...
! **************************************************************************************************
   SUBROUTINE parse_memory_section(memory_parameter, hf_sub_section, skip_disk, skip_in_core_forces)
      TYPE(hfx_memory_type)                              :: memory_parameter
      TYPE(section_vals_type), POINTER                   :: hf_sub_section
      LOGICAL, INTENT(IN)                                :: skip_disk, skip_in_core_forces

      CHARACTER(LEN=512)                                 :: error_msg
      CHARACTER(LEN=default_path_length)                 :: char_val, filename, orig_wd
      INTEGER                                            :: int_val, stat
      LOGICAL                                            :: logic_val
      REAL(dp)                                           :: real_val

      ! Memory Storage
      CALL section_vals_val_get(hf_sub_section, "MAX_MEMORY", i_val=int_val)
      memory_parameter%max_memory = int_val
      memory_parameter%max_compression_counter = int_val*1024_int_8*128_int_8
      CALL section_vals_val_get(hf_sub_section, "EPS_STORAGE", r_val=real_val)
      memory_parameter%eps_storage_scaling = real_val
      IF (int_val == 0) THEN
         memory_parameter%do_all_on_the_fly = .TRUE.
      ELSE
         memory_parameter%do_all_on_the_fly = .FALSE.
      END IF
      memory_parameter%cache_size = CACHE_SIZE
      memory_parameter%bits_max_val = BITS_MAX_VAL
      memory_parameter%actual_memory_usage = 1
      IF (.NOT. skip_in_core_forces) THEN
         CALL section_vals_val_get(hf_sub_section, "TREAT_FORCES_IN_CORE", l_val=logic_val)
         memory_parameter%treat_forces_in_core = logic_val
      END IF

      ! ** IF MAX_MEM == 0 overwrite this flag to false
      IF (memory_parameter%do_all_on_the_fly) memory_parameter%treat_forces_in_core = .FALSE.

      ! Disk Storage
      IF (.NOT. skip_disk) THEN
         memory_parameter%actual_memory_usage_disk = 1
         CALL section_vals_val_get(hf_sub_section, "MAX_DISK_SPACE", i_val=int_val)
         memory_parameter%max_compression_counter_disk = int_val*1024_int_8*128_int_8
         IF (int_val == 0) THEN
            memory_parameter%do_disk_storage = .FALSE.
         ELSE
            memory_parameter%do_disk_storage = .TRUE.
         END IF
         CALL section_vals_val_get(hf_sub_section, "STORAGE_LOCATION", c_val=char_val)
         CALL compress(char_val, .TRUE.)
         !! Add ending / if necessary

         IF (SCAN(char_val, "/", .TRUE.) /= LEN_TRIM(char_val)) THEN
            WRITE (filename, '(A,A)') TRIM(char_val), "/"
            CALL compress(filename)
         ELSE
            filename = TRIM(char_val)
         END IF
         CALL compress(filename, .TRUE.)

         !! quickly check if we can write on storage_location
         CALL m_getcwd(orig_wd)
         CALL m_chdir(TRIM(filename), stat)
         IF (stat /= 0) THEN
            WRITE (error_msg, '(A,A,A)') "Request for disk storage failed due to unknown error while writing to ", &
               TRIM(filename), ". Please check STORAGE_LOCATION"
            CPABORT(error_msg)
         END IF
         CALL m_chdir(orig_wd, stat)

         memory_parameter%storage_location = filename
         CALL compress(memory_parameter%storage_location, .TRUE.)
      ELSE
         memory_parameter%do_disk_storage = .FALSE.
      END IF
   END SUBROUTINE parse_memory_section

! **************************************************************************************************
!> \brief Initialize the calling thread's compressed ERI streams on first use by Gamma HFX.
!> \param hfx data for this HF replica and thread
! **************************************************************************************************
   SUBROUTINE hfx_init_eri_storage(hfx)
      TYPE(hfx_type), INTENT(INOUT)                      :: hfx

      INTEGER                                            :: i

      IF (ALLOCATED(hfx%store_ints)) RETURN
      ALLOCATE (hfx%store_ints, hfx%store_forces)
      CALL alloc_containers(hfx%store_ints, 1)
      CALL alloc_containers(hfx%store_forces, 1)

      IF (hfx%memory_parameter%do_disk_storage) THEN
         ALLOCATE (hfx%store_disk)
         ASSOCIATE (disk => hfx%store_disk, path => hfx%memory_parameter%storage_location)
            CALL alloc_containers(disk, 1)
            disk%maxval_container(1)%file_counter = 1
            WRITE (disk%maxval_container(1)%filename, '(A,I0,A,I0)') TRIM(path), hfx%storage_id, "_Max_", BITS_MAX_VAL
            DO i = 1, SIZE(disk%integral_containers, 1)
               disk%integral_containers(i, 1)%file_counter = 1
               WRITE (disk%integral_containers(i, 1)%filename, '(A,I0,A,I0)') TRIM(path), hfx%storage_id, "_Int_", i
            END DO
         END ASSOCIATE
      END IF
   END SUBROUTINE hfx_init_eri_storage

! **************************************************************************************************
!> \brief - This routine deallocates all data structures
!> \param x_data contains all relevant data structures for hfx runs
!> \par History
!>      09.2007 created [Manuel Guidon]
!> \author Manuel Guidon
! **************************************************************************************************
   SUBROUTINE hfx_release(x_data)
      TYPE(hfx_type), DIMENSION(:, :), POINTER           :: x_data

      INTEGER                                            :: i, i_thread, irep, n_rep_hf, n_threads
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(hfx_type), POINTER                            :: actual_x_data

!! There might be 2 hf sections

      n_rep_hf = x_data(1, 1)%n_rep_hf
      n_threads = SIZE(x_data, 2)

      DO i_thread = 1, n_threads
         DO irep = 1, n_rep_hf
            actual_x_data => x_data(irep, i_thread)
            IF (ALLOCATED(actual_x_data%kp_eri)) DEALLOCATE (actual_x_data%kp_eri)
            IF (ALLOCATED(actual_x_data%kp_neighbors)) DEALLOCATE (actual_x_data%kp_neighbors)
            IF (ASSOCIATED(actual_x_data%neighbor_cells)) DEALLOCATE (actual_x_data%neighbor_cells)
            DEALLOCATE (actual_x_data%distribution_energy)
            DEALLOCATE (actual_x_data%distribution_forces)

            IF (actual_x_data%load_balance_parameter%blocks_initialized) THEN
               DEALLOCATE (actual_x_data%blocks)
               IF (i_thread == 1) THEN
                  DEALLOCATE (actual_x_data%pmax_block)
               END IF
            END IF

            IF (i_thread == 1) THEN
               DEALLOCATE (actual_x_data%atomic_pair_list)
               DEALLOCATE (actual_x_data%atomic_pair_list_forces)
            END IF

            IF (ASSOCIATED(actual_x_data%initial_p)) THEN
               DO i = 1, SIZE(actual_x_data%initial_p)
                  DEALLOCATE (actual_x_data%initial_p(i)%p_kind)
               END DO
               DEALLOCATE (actual_x_data%initial_p)
            END IF
            IF (ASSOCIATED(actual_x_data%initial_p_forces)) THEN
               DO i = 1, SIZE(actual_x_data%initial_p_forces)
                  DEALLOCATE (actual_x_data%initial_p_forces(i)%p_kind)
               END DO
               DEALLOCATE (actual_x_data%initial_p_forces, actual_x_data%pmax_atom, actual_x_data%pmax_atom_forces)
            END IF
            IF (ASSOCIATED(actual_x_data%map_atom_to_kind_atom)) DEALLOCATE (actual_x_data%map_atom_to_kind_atom)
            IF (i_thread == 1) THEN
               DEALLOCATE (actual_x_data%is_assoc_atomic_block)
               DEALLOCATE (actual_x_data%atomic_block_offset)
               DEALLOCATE (actual_x_data%set_offset)
               DEALLOCATE (actual_x_data%block_offset)
            END IF

            !! BASIS parameter
            CALL hfx_release_basis_types(actual_x_data%basis_parameter)

            CALL four_center_integral_cleanup(actual_x_data%eri4_context)

            IF (ALLOCATED(actual_x_data%store_ints)) THEN
               IF (ASSOCIATED(actual_x_data%store_ints%maxval_container)) THEN
                  CALL dealloc_containers(actual_x_data%store_ints, actual_x_data%memory_parameter%actual_memory_usage)
               END IF
               CALL dealloc_containers(actual_x_data%store_forces, actual_x_data%memory_parameter%actual_memory_usage)
               DEALLOCATE (actual_x_data%store_ints, actual_x_data%store_forces)
            END IF
            IF (ALLOCATED(actual_x_data%store_disk)) THEN
               ASSOCIATE (disk => actual_x_data%store_disk)
                  CALL close_file(unit_number=disk%maxval_container(1)%unit, file_status="DELETE")
                  DO i = 1, SIZE(disk%integral_containers, 1)
                     CALL close_file(unit_number=disk%integral_containers(i, 1)%unit, file_status="DELETE")
                  END DO
                  CALL dealloc_containers(disk, actual_x_data%memory_parameter%actual_memory_usage_disk)
               END ASSOCIATE
               DEALLOCATE (actual_x_data%store_disk)
            END IF

            ! ** screening functions
            IF (actual_x_data%screen_funct_is_initialized) THEN
               DEALLOCATE (actual_x_data%screen_funct_coeffs_set)
               DEALLOCATE (actual_x_data%screen_funct_coeffs_kind)
               DEALLOCATE (actual_x_data%pair_dist_radii_pgf)
               DEALLOCATE (actual_x_data%screen_funct_coeffs_pgf)
               actual_x_data%screen_funct_is_initialized = .FALSE.
            END IF

            ! ** maps
            IF (ASSOCIATED(actual_x_data%map_atoms_to_cpus)) THEN
               DO i = 1, SIZE(actual_x_data%map_atoms_to_cpus)
                  DEALLOCATE (actual_x_data%map_atoms_to_cpus(i)%iatom_list)
                  DEALLOCATE (actual_x_data%map_atoms_to_cpus(i)%jatom_list)
               END DO
               DEALLOCATE (actual_x_data%map_atoms_to_cpus)
            END IF

            IF (actual_x_data%do_hfx_ri) THEN
               CALL hfx_ri_release(actual_x_data%ri_data)
               IF (ASSOCIATED(actual_x_data%ri_data%ri_section)) THEN
                  logger => cp_get_default_logger()
                  CALL cp_print_key_finished_output(actual_x_data%ri_data%unit_nr_dbcsr, logger, actual_x_data%ri_data%ri_section, &
                                                    "PRINT%RI_INFO")
               END IF
               IF (ASSOCIATED(actual_x_data%ri_data%hfx_section)) THEN
                  logger => cp_get_default_logger()
                  CALL cp_print_key_finished_output(actual_x_data%ri_data%unit_nr, logger, actual_x_data%ri_data%hfx_section, &
                                                    "HF_INFO")
               END IF
               DEALLOCATE (actual_x_data%ri_data)
            END IF

            CALL hfx_ri_rs_kp_release(actual_x_data%ri_rs_hfx)
            CALL hfx_ri_rs_gamma_release(actual_x_data%ri_rs_hfx_gamma)
            actual_x_data%ri_rs_first_geometry = ri_rs_first_geometry_type()

            ! ACE cleanup — just reset scalars, ace_W is managed elsewhere
            actual_x_data%use_ace = .FALSE.
            actual_x_data%ace_is_built = .FALSE.
            actual_x_data%ace_build_counter = 0
         END DO

      END DO

      DEALLOCATE (x_data)
   END SUBROUTINE hfx_release

! **************************************************************************************************
!> \brief - This routine computes the neighbor cells that are taken into account
!>        in periodic runs
!> \param x_data contains all relevant data structures for hfx runs
!> \param pbc_shells number of shells taken into account
!> \param cell cell
!> \param i_thread current thread ID
!> \param nkp_grid ...
!> \par History
!>      09.2007 created [Manuel Guidon]
!> \author Manuel Guidon
! **************************************************************************************************
   SUBROUTINE hfx_create_neighbor_cells(x_data, pbc_shells, cell, i_thread, nkp_grid)
      TYPE(hfx_type), POINTER                            :: x_data
      INTEGER, INTENT(INOUT)                             :: pbc_shells
      TYPE(cell_type), POINTER                           :: cell
      INTEGER, INTENT(IN)                                :: i_thread
      INTEGER, DIMENSION(3), OPTIONAL                    :: nkp_grid

      CHARACTER(LEN=512)                                 :: error_msg
      CHARACTER(LEN=64)                                  :: char_nshells
      INTEGER :: i, idx, ikind, ipgf, iset, ishell, j, jkind, jpgf, jset, jshell, k, kshell, l, &
         m(3), max_shell, nkp(3), nseta, nsetb, perd(3), total_number_of_cells, ub, ub_max
      INTEGER, DIMENSION(:), POINTER                     :: la_max, lb_max, npgfa, npgfb
      LOGICAL                                            :: do_kpoints, image_cell_found, &
                                                            nothing_more_to_add, slab_kp, &
                                                            use_cutoff
      REAL(dp) :: cross_product(3), dist_min, distance(14), eps, l_min, normal(3, 6), P(3, 14), &
         plane_vector(3, 2), point_in_plane(3), r(3), R1, R_max, R_max_stress, s(3), x, y, z, Zeta1
      REAL(dp), DIMENSION(:, :), POINTER                 :: zeta, zetb
      TYPE(hfx_cell_type), ALLOCATABLE, DIMENSION(:)     :: tmp_neighbor_cells

      IF (ASSOCIATED(x_data%neighbor_cells)) DEALLOCATE (x_data%neighbor_cells)
      total_number_of_cells = 0

      ! Explicit k-point lists have no uniform supercell dimensions.
      ! Use the primitive cell for the cutoff check in that case.
      nkp = 1
      IF (PRESENT(nkp_grid)) THEN
         IF (ALL(nkp_grid > 0)) nkp = nkp_grid
      END IF
      do_kpoints = ANY(nkp > 1)
      perd = x_data%periodic_parameter%perd
      slab_kp = PRESENT(nkp_grid) .AND. .NOT. x_data%do_hfx_ri .AND. COUNT(perd /= 0) == 2
      use_cutoff = ANY(x_data%potential_parameter%potential_type == &
                       [do_potential_truncated, do_potential_mix_cl_trunc, do_potential_short])

      ! ** Check some settings; RI-RS HFX sums the Coulomb and short-range potentials over
      !    the lattice
      IF (i_thread == 1 .AND. .NOT. x_data%do_hfx_ri_rs) THEN
         IF (.NOT. use_cutoff .AND. x_data%potential_parameter%potential_type /= do_potential_id) THEN
            CALL cp_warn(__LOCATION__, &
                         "Periodic Hartree Fock calculation requested without use "// &
                         "of a truncated or shortrange potential. This may lead to unphysical total energies. "// &
                         "Use a truncated  potential to avoid possible problems.")
         ELSE IF (use_cutoff) THEN
            ! The vacuum direction does not limit the Born-von Karman supercell.
            s = [plane_distance(1, 0, 0, cell), plane_distance(0, 1, 0, cell), plane_distance(0, 0, 1, cell)]
            l_min = 0.5_dp*MINVAL(REAL(nkp, dp)*s, MASK=.NOT. slab_kp .OR. perd /= 0)
            IF (x_data%potential_parameter%cutoff_radius >= l_min) THEN
               IF (.NOT. do_kpoints) THEN
                  WRITE (error_msg, "(A,F6.3,A,F6.3,A)") &
                     "Periodic Hartree Fock calculation requested with the use "// &
                     "of a truncated or shortrange potential. "// &
                     "The cutoff radius (", x_data%potential_parameter%cutoff_radius*a_bohr*1e+10_dp, &
                     " A) is larger than half the minimal cell dimension (", &
                     l_min*a_bohr*1e+10_dp, " A). This may lead to unphysical "// &
                     "total energies. Reduce the cutoff radius in order to avoid "// &
                     "possible problems."
               ELSE
                  WRITE (error_msg, "(A,F6.3,A,F6.3,A)") &
                     "K-point Hartree-Fock calculation requested with the use of a "// &
                     "truncated or shortrange potential. The cutoff radius (", &
                     x_data%potential_parameter%cutoff_radius*a_bohr*1e+10_dp, &
                     " A) is larger than half the minimal Born-von Karman supercell dimension (", &
                     l_min*a_bohr*1e+10_dp, " A). This may lead "// &
                     "to unphysical total energies. Reduce the cutoff radius or increase "// &
                     "the number of K-points in order to avoid possible problems."
               END IF
               CALL cp_warn(__LOCATION__, error_msg)
            END IF
         END IF
      END IF

      IF (use_cutoff) THEN
         R_max = 0.0_dp
         eps = x_data%screening_parameter%eps_schwarz
         IF (PRESENT(nkp_grid) .AND. .NOT. x_data%do_hfx_ri .AND. x_data%explicit_sr_cutoff) THEN
            eps = MAX(TINY(0.0_dp), MIN(eps, x_data%screening_parameter%eps_schwarz_forces))
         END IF
         DO ikind = 1, SIZE(x_data%basis_parameter)
            la_max => x_data%basis_parameter(ikind)%lmax
            zeta => x_data%basis_parameter(ikind)%zet
            nseta = x_data%basis_parameter(ikind)%nset
            npgfa => x_data%basis_parameter(ikind)%npgf
            DO jkind = 1, SIZE(x_data%basis_parameter)
               lb_max => x_data%basis_parameter(jkind)%lmax
               zetb => x_data%basis_parameter(jkind)%zet
               nsetb = x_data%basis_parameter(jkind)%nset
               npgfb => x_data%basis_parameter(jkind)%npgf
               DO iset = 1, nseta
                  DO jset = 1, nsetb
                     DO ipgf = 1, npgfa(iset)
                        DO jpgf = 1, npgfb(jset)
                           Zeta1 = zeta(ipgf, iset) + zetb(jpgf, jset)
                           R1 = 1.0_dp/SQRT(Zeta1)*mul_fact(la_max(iset) + lb_max(jset))* &
                                SQRT(-LOG(eps))
                           R_max = MAX(R1, R_max)
                        END DO
                     END DO
                  END DO
               END DO
            END DO
         END DO

         R_max = 2.0_dp*R_max + x_data%potential_parameter%cutoff_radius
      END IF

      IF (use_cutoff .AND. slab_kp .AND. pbc_shells == do_hfx_auto_shells) THEN
         ! A wrapped pair spans at most half a cell in each periodic direction.
         ! Bound translations by the reciprocal plane spacings. The 3D corner
         ! and face tests below can miss in-plane images along a slab edge.
         s = 0.5_dp + R_max*NORM2(cell%h_inv, DIM=2)
         m = FLOOR(s + 64.0_dp*EPSILON(1.0_dp)*s)*perd
         ALLOCATE (x_data%neighbor_cells(PRODUCT(2*m + 1)))
         DO i = -m(1), m(1)
         DO j = -m(2), m(2)
         DO k = -m(3), m(3)
            total_number_of_cells = total_number_of_cells + 1
            x_data%neighbor_cells(total_number_of_cells)%cell = REAL([i, j, k], dp)
         END DO
         END DO
         END DO
      ELSE IF (use_cutoff) THEN
         nothing_more_to_add = .FALSE.
         max_shell = 0
         total_number_of_cells = 0
         ub = 1
         ALLOCATE (x_data%neighbor_cells(1))
         x_data%neighbor_cells(1)%cell = 0.0_dp
         x_data%neighbor_cells(1)%cell_r = 0.0_dp

         ! ** What follows is kind of a ray tracing algorithm
         ! ** Given a image cell (ishell, jshell, kshell) we try to figure out the
         ! ** shortest distance of this image cell to the basic unit cell (0,0,0), i.e. the point
         ! ** (0.0, 0.0, 0.0)
         ! ** This is achieved by checking the 8 Corners of the cell, and, in addition, the shortest distance
         ! ** to all 6 faces. The faces are only taken into account if the penetration point of the normal
         ! ** to the plane defined by a face lies within this face.
         ! ** This is very fast, because no trigonometric functions are being used
         ! ** The points are defined as follows
         ! **
         ! **
         ! **               _________________________
         ! **              /P4____________________P8/|
         ! **             / / ___________________/ / |
         ! **            / / /| |               / /  |       z
         ! **           / / / | |              / / . |      /|\  _ y
         ! **          / / /| | |             / / /| |       |   /|
         ! **         / / / | | |            / / / | |       |  /
         ! **        / / /  | | |           / / /| | |       | /
         ! **       / /_/___| | |__________/ / / | | |       |/
         ! **      /P2______| | |_________P6/ /  | | |       ----------> x
         ! **      | _______| | |_________| | |  | | |
         ! **      | | |    | | |________________| | |
         ! **      | | |    |P3___________________P7 |
         ! **      | | |   / / _________________  / /
         ! **      | | |  / / /           | | |/ / /
         ! **      | | | / / /            | | | / /
         ! **      | | |/ / /             | | |/ /
         ! **      | | | / /              | | ' /
         ! **      | | |/_/_______________| |  /
         ! **      | |____________________| | /
         ! **      |P1_____________________P5/
         ! **
         ! **

         DO WHILE (.NOT. nothing_more_to_add)
            ! Calculate distances to the eight points P1 to P8
            image_cell_found = .FALSE.
            ALLOCATE (tmp_neighbor_cells(1:ub))
            DO i = 1, ub - 1
               tmp_neighbor_cells(i) = x_data%neighbor_cells(i)
            END DO
            ub_max = (2*max_shell + 1)**3
            DEALLOCATE (x_data%neighbor_cells)
            ALLOCATE (x_data%neighbor_cells(1:ub_max))
            DO i = 1, ub - 1
               x_data%neighbor_cells(i) = tmp_neighbor_cells(i)
            END DO
            DO i = ub, ub_max
               x_data%neighbor_cells(i)%cell = 0.0_dp
               x_data%neighbor_cells(i)%cell_r = 0.0_dp
            END DO

            DEALLOCATE (tmp_neighbor_cells)

            DO ishell = -max_shell*perd(1), max_shell*perd(1)
            DO jshell = -max_shell*perd(2), max_shell*perd(2)
            DO kshell = -max_shell*perd(3), max_shell*perd(3)
               IF (MAX(ABS(ishell), ABS(jshell), ABS(kshell)) /= max_shell) CYCLE
               idx = 0
               DO j = 0, 1
                  x = -1.0_dp/2.0_dp + j*1.0_dp
                  DO k = 0, 1
                     y = -1.0_dp/2.0_dp + k*1.0_dp
                     DO l = 0, 1
                        z = -1.0_dp/2.0_dp + l*1.0_dp
                        idx = idx + 1
                        P(1, idx) = x + ishell
                        P(2, idx) = y + jshell
                        P(3, idx) = z + kshell
                        CALL scaled_to_real(r, P(:, idx), cell)
                        distance(idx) = SQRT(SUM(r**2))
                        P(1:3, idx) = r
                     END DO
                  END DO
               END DO
               ! Now check distance to Faces and only take them into account if the base point lies within quadrilateral

               ! Face A (1342) 1 is the reference
               idx = idx + 1
               plane_vector(:, 1) = P(:, 3) - P(:, 1)
               plane_vector(:, 2) = P(:, 2) - P(:, 1)
               cross_product(1) = plane_vector(2, 1)*plane_vector(3, 2) - plane_vector(3, 1)*plane_vector(2, 2)
               cross_product(2) = plane_vector(3, 1)*plane_vector(1, 2) - plane_vector(1, 1)*plane_vector(3, 2)
               cross_product(3) = plane_vector(1, 1)*plane_vector(2, 2) - plane_vector(2, 1)*plane_vector(1, 2)
               normal(:, 1) = cross_product/SQRT(SUM(cross_product**2))
               point_in_plane = -normal(:, 1)*(normal(1, 1)*P(1, 1) + normal(2, 1)*P(2, 1) + normal(3, 1)*P(3, 1))

               IF (point_is_in_quadrilateral(P(:, 1), P(:, 3), P(:, 4), P(:, 2), point_in_plane)) THEN
                  distance(idx) = ABS(normal(1, 1)*P(1, 1) + normal(2, 1)*P(2, 1) + normal(3, 1)*P(3, 1))
               ELSE
                  distance(idx) = HUGE(distance(idx))
               END IF

               ! Face B (1562) 1 is the reference
               idx = idx + 1
               plane_vector(:, 1) = P(:, 2) - P(:, 1)
               plane_vector(:, 2) = P(:, 5) - P(:, 1)
               cross_product(1) = plane_vector(2, 1)*plane_vector(3, 2) - plane_vector(3, 1)*plane_vector(2, 2)
               cross_product(2) = plane_vector(3, 1)*plane_vector(1, 2) - plane_vector(1, 1)*plane_vector(3, 2)
               cross_product(3) = plane_vector(1, 1)*plane_vector(2, 2) - plane_vector(2, 1)*plane_vector(1, 2)
               normal(:, 1) = cross_product/SQRT(SUM(cross_product**2))
               point_in_plane = -normal(:, 1)*(normal(1, 1)*P(1, 1) + normal(2, 1)*P(2, 1) + normal(3, 1)*P(3, 1))

               IF (point_is_in_quadrilateral(P(:, 1), P(:, 5), P(:, 6), P(:, 2), point_in_plane)) THEN
                  distance(idx) = ABS(normal(1, 1)*P(1, 1) + normal(2, 1)*P(2, 1) + normal(3, 1)*P(3, 1))
               ELSE
                  distance(idx) = HUGE(distance(idx))
               END IF

               ! Face C (5786) 5 is the reference
               idx = idx + 1
               plane_vector(:, 1) = P(:, 7) - P(:, 5)
               plane_vector(:, 2) = P(:, 6) - P(:, 5)
               cross_product(1) = plane_vector(2, 1)*plane_vector(3, 2) - plane_vector(3, 1)*plane_vector(2, 2)
               cross_product(2) = plane_vector(3, 1)*plane_vector(1, 2) - plane_vector(1, 1)*plane_vector(3, 2)
               cross_product(3) = plane_vector(1, 1)*plane_vector(2, 2) - plane_vector(2, 1)*plane_vector(1, 2)
               normal(:, 1) = cross_product/SQRT(SUM(cross_product**2))
               point_in_plane = -normal(:, 1)*(normal(1, 1)*P(1, 5) + normal(2, 1)*P(2, 5) + normal(3, 1)*P(3, 5))

               IF (point_is_in_quadrilateral(P(:, 5), P(:, 7), P(:, 8), P(:, 6), point_in_plane)) THEN
                  distance(idx) = ABS(normal(1, 1)*P(1, 5) + normal(2, 1)*P(2, 5) + normal(3, 1)*P(3, 5))
               ELSE
                  distance(idx) = HUGE(distance(idx))
               END IF

               ! Face D (3784) 3 is the reference
               idx = idx + 1
               plane_vector(:, 1) = P(:, 7) - P(:, 3)
               plane_vector(:, 2) = P(:, 4) - P(:, 3)
               cross_product(1) = plane_vector(2, 1)*plane_vector(3, 2) - plane_vector(3, 1)*plane_vector(2, 2)
               cross_product(2) = plane_vector(3, 1)*plane_vector(1, 2) - plane_vector(1, 1)*plane_vector(3, 2)
               cross_product(3) = plane_vector(1, 1)*plane_vector(2, 2) - plane_vector(2, 1)*plane_vector(1, 2)
               normal(:, 1) = cross_product/SQRT(SUM(cross_product**2))
               point_in_plane = -normal(:, 1)*(normal(1, 1)*P(1, 3) + normal(2, 1)*P(2, 3) + normal(3, 1)*P(3, 3))

               IF (point_is_in_quadrilateral(P(:, 3), P(:, 7), P(:, 8), P(:, 4), point_in_plane)) THEN
                  distance(idx) = ABS(normal(1, 1)*P(1, 3) + normal(2, 1)*P(2, 3) + normal(3, 1)*P(3, 3))
               ELSE
                  distance(idx) = HUGE(distance(idx))
               END IF

               ! Face E (2684) 2 is the reference
               idx = idx + 1
               plane_vector(:, 1) = P(:, 6) - P(:, 2)
               plane_vector(:, 2) = P(:, 4) - P(:, 2)
               cross_product(1) = plane_vector(2, 1)*plane_vector(3, 2) - plane_vector(3, 1)*plane_vector(2, 2)
               cross_product(2) = plane_vector(3, 1)*plane_vector(1, 2) - plane_vector(1, 1)*plane_vector(3, 2)
               cross_product(3) = plane_vector(1, 1)*plane_vector(2, 2) - plane_vector(2, 1)*plane_vector(1, 2)
               normal(:, 1) = cross_product/SQRT(SUM(cross_product**2))
               point_in_plane = -normal(:, 1)*(normal(1, 1)*P(1, 2) + normal(2, 1)*P(2, 2) + normal(3, 1)*P(3, 2))

               IF (point_is_in_quadrilateral(P(:, 2), P(:, 6), P(:, 8), P(:, 4), point_in_plane)) THEN
                  distance(idx) = ABS(normal(1, 1)*P(1, 2) + normal(2, 1)*P(2, 2) + normal(3, 1)*P(3, 2))
               ELSE
                  distance(idx) = HUGE(distance(idx))
               END IF

               ! Face F (1573) 1 is the reference
               idx = idx + 1
               plane_vector(:, 1) = P(:, 5) - P(:, 1)
               plane_vector(:, 2) = P(:, 3) - P(:, 1)
               cross_product(1) = plane_vector(2, 1)*plane_vector(3, 2) - plane_vector(3, 1)*plane_vector(2, 2)
               cross_product(2) = plane_vector(3, 1)*plane_vector(1, 2) - plane_vector(1, 1)*plane_vector(3, 2)
               cross_product(3) = plane_vector(1, 1)*plane_vector(2, 2) - plane_vector(2, 1)*plane_vector(1, 2)
               normal(:, 1) = cross_product/SQRT(SUM(cross_product**2))
               point_in_plane = -normal(:, 1)*(normal(1, 1)*P(1, 1) + normal(2, 1)*P(2, 1) + normal(3, 1)*P(3, 1))

               IF (point_is_in_quadrilateral(P(:, 1), P(:, 5), P(:, 7), P(:, 3), point_in_plane)) THEN
                  distance(idx) = ABS(normal(1, 1)*P(1, 1) + normal(2, 1)*P(2, 1) + normal(3, 1)*P(3, 1))
               ELSE
                  distance(idx) = HUGE(distance(idx))
               END IF

               dist_min = MINVAL(distance)
               IF (max_shell == 0) THEN
                  image_cell_found = .TRUE.
               END IF
               IF (dist_min < R_max) THEN
                  total_number_of_cells = total_number_of_cells + 1
                  x_data%neighbor_cells(ub)%cell = REAL([ishell, jshell, kshell], dp)
                  ub = ub + 1
                  image_cell_found = .TRUE.
               END IF

            END DO
            END DO
            END DO
            IF (image_cell_found) THEN
               max_shell = max_shell + 1
            ELSE
               nothing_more_to_add = .TRUE.
            END IF
         END DO
         ! now remove what is not needed
         ALLOCATE (tmp_neighbor_cells(total_number_of_cells))
         DO i = 1, ub - 1
            tmp_neighbor_cells(i) = x_data%neighbor_cells(i)
         END DO
         DEALLOCATE (x_data%neighbor_cells)
         ! If we only need the supercell, total_number_of_cells is still 0, repair
         IF (total_number_of_cells == 0) THEN
            total_number_of_cells = 1
            ALLOCATE (x_data%neighbor_cells(total_number_of_cells))
            DO i = 1, total_number_of_cells
               x_data%neighbor_cells(i)%cell = 0.0_dp
               x_data%neighbor_cells(i)%cell_r = 0.0_dp
            END DO
         ELSE
            ALLOCATE (x_data%neighbor_cells(total_number_of_cells))
            DO i = 1, total_number_of_cells
               x_data%neighbor_cells(i) = tmp_neighbor_cells(i)
            END DO
         END IF
         DEALLOCATE (tmp_neighbor_cells)

         IF (x_data%periodic_parameter%number_of_shells == do_hfx_auto_shells) THEN
            ! Do nothing
         ELSE
            total_number_of_cells = 0
            DO i = 0, x_data%periodic_parameter%number_of_shells
               total_number_of_cells = total_number_of_cells + count_cells_perd(i, x_data%periodic_parameter%perd)
            END DO
            IF (total_number_of_cells < SIZE(x_data%neighbor_cells)) THEN
               IF (i_thread == 1) THEN
                  WRITE (char_nshells, '(I3)') SIZE(x_data%neighbor_cells)
                  WRITE (error_msg, '(A,A,A)') "Periodic Hartree Fock calculation requested with use "// &
                     "of a truncated potential. The number of shells to be considered "// &
                     "might be too small. CP2K conservatively estimates to need "//TRIM(char_nshells)//" periodic images "// &
                     "Please carefully check if you get converged results."
                  CPWARN(error_msg)
               END IF
            END IF
            total_number_of_cells = 0
            DO i = 0, x_data%periodic_parameter%number_of_shells
               total_number_of_cells = total_number_of_cells + count_cells_perd(i, x_data%periodic_parameter%perd)
            END DO
            DEALLOCATE (x_data%neighbor_cells)

            ALLOCATE (x_data%neighbor_cells(total_number_of_cells))
            m = 0
            i = 1
            DO WHILE (SUM(m**2) <= x_data%periodic_parameter%number_of_shells)
               x_data%neighbor_cells(i)%cell = REAL(m, dp)
               CALL next_image_cell_perd(m, x_data%periodic_parameter%perd)
               i = i + 1
            END DO
         END IF
      ELSE
         total_number_of_cells = 0
         IF (pbc_shells == -1) pbc_shells = 0
         DO i = 0, pbc_shells
            total_number_of_cells = total_number_of_cells + count_cells_perd(i, x_data%periodic_parameter%perd)
         END DO
         ALLOCATE (x_data%neighbor_cells(total_number_of_cells))

         m = 0
         i = 1
         DO WHILE (SUM(m**2) <= pbc_shells)
            x_data%neighbor_cells(i)%cell = REAL(m, dp)
            CALL next_image_cell_perd(m, x_data%periodic_parameter%perd)
            i = i + 1
         END DO
      END IF

      ! ** Transform into real coord
      DO i = 1, SIZE(x_data%neighbor_cells)
         r = 0.0_dp
         x_data%neighbor_cells(i)%cell_r(:) = 0.0_dp
         x_data%neighbor_cells(i)%cell_i(:) = [NINT(x_data%neighbor_cells(i)%cell(1)), &
                                               NINT(x_data%neighbor_cells(i)%cell(2)), &
                                               NINT(x_data%neighbor_cells(i)%cell(3))]
         s = x_data%neighbor_cells(i)%cell(:)
         CALL scaled_to_real(x_data%neighbor_cells(i)%cell_r, s, cell)
      END DO
      x_data%periodic_parameter%number_of_shells = pbc_shells

      R_max_stress = 0.0_dp
      DO i = 1, SIZE(x_data%neighbor_cells)
         R_max_stress = MAX(R_max_stress, MAXVAL(ABS(x_data%neighbor_cells(i)%cell_r(:))))
      END DO
      R_max_stress = R_max_stress + ABS(MAXVAL(cell%hmat(:, :)))
      x_data%periodic_parameter%R_max_stress = R_max_stress
      x_data%neighbor_cell_hmat = cell%hmat

   END SUBROUTINE hfx_create_neighbor_cells

   ! performs a fuzzy check of being in a quadrilateral
! **************************************************************************************************
!> \brief ...
!> \param A ...
!> \param B ...
!> \param C ...
!> \param D ...
!> \param P ...
!> \return ...
! **************************************************************************************************
   FUNCTION point_is_in_quadrilateral(A, B, C, D, P)
      REAL(dp)                                           :: A(3), B(3), C(3), D(3), P(3)
      LOGICAL                                            :: point_is_in_quadrilateral

      REAL(dp), PARAMETER :: fuzzy = 1000.0_dp*EPSILON(1.0_dp)

      REAL(dp)                                           :: dot00, dot01, dot02, dot11, dot12, &
                                                            invDenom, u, v, v0(3), v1(3), v2(3)

      point_is_in_quadrilateral = .FALSE.

      ! ** Check for both triangles ABC and ACD
      ! **
      ! **     D -------------- C
      ! **    /                /
      ! **   /                /
      ! **  A----------------B
      ! **
      ! **
      ! **

      ! ** ABC

      v0 = D - A
      v1 = C - A
      v2 = P - A

      ! ** Compute dot products
      dot00 = DOT_PRODUCT(v0, v0)
      dot01 = DOT_PRODUCT(v0, v1)
      dot02 = DOT_PRODUCT(v0, v2)
      dot11 = DOT_PRODUCT(v1, v1)
      dot12 = DOT_PRODUCT(v1, v2)

      ! ** Compute barycentric coordinates
      invDenom = 1/(dot00*dot11 - dot01*dot01)
      u = (dot11*dot02 - dot01*dot12)*invDenom
      v = (dot00*dot12 - dot01*dot02)*invDenom
      ! ** Check if point is in triangle
      IF ((u >= 0 - fuzzy) .AND. (v >= 0 - fuzzy) .AND. (u + v <= 1 + fuzzy)) THEN
         point_is_in_quadrilateral = .TRUE.
         RETURN
      END IF
      v0 = C - A
      v1 = B - A
      v2 = P - A

      ! ** Compute dot products
      dot00 = DOT_PRODUCT(v0, v0)
      dot01 = DOT_PRODUCT(v0, v1)
      dot02 = DOT_PRODUCT(v0, v2)
      dot11 = DOT_PRODUCT(v1, v1)
      dot12 = DOT_PRODUCT(v1, v2)

      ! ** Compute barycentric coordinates
      invDenom = 1/(dot00*dot11 - dot01*dot01)
      u = (dot11*dot02 - dot01*dot12)*invDenom
      v = (dot00*dot12 - dot01*dot02)*invDenom

      ! ** Check if point is in triangle
      IF ((u >= 0 - fuzzy) .AND. (v >= 0 - fuzzy) .AND. (u + v <= 1 + fuzzy)) THEN
         point_is_in_quadrilateral = .TRUE.
         RETURN
      END IF

   END FUNCTION point_is_in_quadrilateral

! **************************************************************************************************
!> \brief - This routine deletes all list entries in a container in order to
!>        deallocate the memory.
!> \param container container that contains the compressed elements
!> \param memory_usage ...
!> \param do_disk_storage ...
!> \par History
!>      10.2007 created [Manuel Guidon]
!> \author Manuel Guidon
! **************************************************************************************************
   SUBROUTINE hfx_init_container(container, memory_usage, do_disk_storage)
      TYPE(hfx_container_type)                           :: container
      INTEGER                                            :: memory_usage
      LOGICAL                                            :: do_disk_storage

      TYPE(hfx_container_node), POINTER                  :: current, next

!! DEALLOCATE memory

      current => container%first
      DO WHILE (ASSOCIATED(current))
         next => current%next
         DEALLOCATE (current)
         current => next
      END DO

      !! Allocate first list entry, init members
      ALLOCATE (container%first)
      container%first%prev => NULL()
      container%first%next => NULL()
      container%current => container%first
      container%current%data = 0
      container%element_counter = 1
      memory_usage = 1

      IF (do_disk_storage) THEN
         !! close the file, if this is no the first time
         IF (container%unit /= -1) THEN
            CALL close_file(unit_number=container%unit)
         END IF
         CALL open_file(file_name=TRIM(container%filename), file_status="UNKNOWN", file_form="UNFORMATTED", file_action="WRITE", &
                        unit_number=container%unit)
      END IF

   END SUBROUTINE hfx_init_container

! **************************************************************************************************
!> \brief - This routine stores the data obtained from the load balance routine
!>        for the energy
!> \param ptr_to_distr contains data to store
!> \param x_data contains all relevant data structures for hfx runs
!> \par History
!>      09.2007 created [Manuel Guidon]
!> \author Manuel Guidon
! **************************************************************************************************
   SUBROUTINE hfx_set_distr_energy(ptr_to_distr, x_data)
      TYPE(hfx_distribution), DIMENSION(:), POINTER      :: ptr_to_distr
      TYPE(hfx_type), POINTER                            :: x_data

      DEALLOCATE (x_data%distribution_energy)

      ALLOCATE (x_data%distribution_energy(SIZE(ptr_to_distr)))
      x_data%distribution_energy = ptr_to_distr

   END SUBROUTINE hfx_set_distr_energy

! **************************************************************************************************
!> \brief - This routine stores the data obtained from the load balance routine
!>        for the forces
!> \param ptr_to_distr contains data to store
!> \param x_data contains all relevant data structures for hfx runs
!> \par History
!>      09.2007 created [Manuel Guidon]
!> \author Manuel Guidon
! **************************************************************************************************
   SUBROUTINE hfx_set_distr_forces(ptr_to_distr, x_data)
      TYPE(hfx_distribution), DIMENSION(:), POINTER      :: ptr_to_distr
      TYPE(hfx_type), POINTER                            :: x_data

      DEALLOCATE (x_data%distribution_forces)

      ALLOCATE (x_data%distribution_forces(SIZE(ptr_to_distr)))
      x_data%distribution_forces = ptr_to_distr

   END SUBROUTINE hfx_set_distr_forces

! **************************************************************************************************
!> \brief Bytes available for ERI storage on this rank after the backend's workspace reservation.
!> \param memory_parameter HFX memory settings
!> \param workspace_bytes reserved bytes
!> \return remaining cache budget in bytes
! **************************************************************************************************
   PURE FUNCTION hfx_cache_bytes(memory_parameter, workspace_bytes) RESULT(bytes)
      TYPE(hfx_memory_type), INTENT(IN)                  :: memory_parameter
      INTEGER(int_8), INTENT(IN)                         :: workspace_bytes
      INTEGER(int_8)                                     :: bytes

      bytes = MAX(0_int_8, INT(memory_parameter%max_memory, int_8)*1024**2 - workspace_bytes)
   END FUNCTION hfx_cache_bytes

! **************************************************************************************************
!> \brief Reset the compressed ERI budget, measured in 64-bit words.
!> \param memory_parameter memory settings and counters
!> \param subtr_size_mb reserved workspace in MiB
!> \par History
!>      02.2009 created [Manuel Guidon]
!> \author Manuel Guidon
! **************************************************************************************************
   SUBROUTINE hfx_reset_memory_usage_counter(memory_parameter, subtr_size_mb)
      TYPE(hfx_memory_type), INTENT(INOUT)               :: memory_parameter
      INTEGER(int_8), INTENT(IN)                         :: subtr_size_mb

      memory_parameter%max_compression_counter = hfx_cache_bytes(memory_parameter, subtr_size_mb*1024**2)/8
      memory_parameter%do_all_on_the_fly = memory_parameter%max_compression_counter == 0
   END SUBROUTINE hfx_reset_memory_usage_counter

! **************************************************************************************************
!> \brief - This routine prints some information on HFX
!> \param x_data contains all relevant data structures for hfx runs
!> \param hfx_section HFX input section
!> \par History
!>      03.2008 created [Manuel Guidon]
!> \author Manuel Guidon
! **************************************************************************************************
   SUBROUTINE hfx_print_std_info(x_data, hfx_section)
      TYPE(hfx_type), POINTER                            :: x_data
      TYPE(section_vals_type), POINTER                   :: hfx_section

      INTEGER                                            :: iw
      TYPE(cp_logger_type), POINTER                      :: logger

      NULLIFY (logger)
      logger => cp_get_default_logger()

      iw = cp_print_key_unit_nr(logger, hfx_section, "HF_INFO", &
                                extension=".scfLog")

      IF (iw > 0) THEN
         WRITE (UNIT=iw, FMT="((T3,A,T73,ES8.1))") &
            "HFX_INFO| EPS_SCHWARZ:     ", x_data%screening_parameter%eps_schwarz
         WRITE (UNIT=iw, FMT="((T3,A,T73,ES8.1))") &
            "HFX_INFO| EPS_SCHWARZ_FORCES     ", x_data%screening_parameter%eps_schwarz_forces
         WRITE (UNIT=iw, FMT="((T3,A,T73,ES8.1))") &
            "HFX_INFO| EPS_STORAGE_SCALING:     ", x_data%memory_parameter%eps_storage_scaling
         WRITE (UNIT=iw, FMT="((T3,A,T61,I20))") &
            "HFX_INFO| NBINS:     ", x_data%load_balance_parameter%nbins
         WRITE (UNIT=iw, FMT="((T3,A,T61,I20))") &
            "HFX_INFO| BLOCK_SIZE:     ", x_data%load_balance_parameter%block_size
         IF (x_data%periodic_parameter%do_periodic) THEN
            IF (x_data%periodic_parameter%mode == -1) THEN
               WRITE (UNIT=iw, FMT="((T3,A,T77,A))") &
                  "HFX_INFO| NUMBER_OF_SHELLS:     ", "AUTO"
            ELSE
               WRITE (UNIT=iw, FMT="((T3,A,T61,I20))") &
                  "HFX_INFO| NUMBER_OF_SHELLS:     ", x_data%periodic_parameter%mode
            END IF
            WRITE (UNIT=iw, FMT="((T3,A,T61,I20))") &
               "HFX_INFO| Number of periodic shells considered:     ", x_data%periodic_parameter%number_of_shells
            WRITE (UNIT=iw, FMT="((T3,A,T61,I20),/)") &
               "HFX_INFO| Number of periodic cells considered:     ", SIZE(x_data%neighbor_cells)
         ELSE
            WRITE (UNIT=iw, FMT="((T3,A,T77,A))") &
               "HFX_INFO| Number of periodic shells considered:     ", "NONE"
            WRITE (UNIT=iw, FMT="((T3,A,T77,A),/)") &
               "HFX_INFO| Number of periodic cells considered:     ", "NONE"
         END IF
      END IF
   END SUBROUTINE hfx_print_std_info

! **************************************************************************************************
!> \brief ...
!> \param ri_data ...
!> \param hfx_section ...
! **************************************************************************************************
   SUBROUTINE hfx_print_ri_info(ri_data, hfx_section)
      TYPE(hfx_ri_type), POINTER                         :: ri_data
      TYPE(section_vals_type), POINTER                   :: hfx_section

      INTEGER                                            :: iw
      REAL(dp)                                           :: rc_ang
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(section_vals_type), POINTER                   :: ri_section

      NULLIFY (logger, ri_section)
      logger => cp_get_default_logger()

      ri_section => ri_data%ri_section

      iw = cp_print_key_unit_nr(logger, hfx_section, "HF_INFO", &
                                extension=".scfLog")

      IF (iw > 0) THEN

         ASSOCIATE (ri_metric => ri_data%ri_metric, hfx_pot => ri_data%hfx_pot)
            SELECT CASE (ri_metric%potential_type)
            CASE (do_potential_coulomb)
               WRITE (UNIT=iw, FMT="(/T3,A,T74,A)") &
                  "HFX_RI_INFO| RI metric: ", "COULOMB"
            CASE (do_potential_short)
               WRITE (UNIT=iw, FMT="(T3,A,T71,A)") &
                  "HFX_RI_INFO| RI metric: ", "SHORTRANGE"
               WRITE (iw, '(T3,A,T61,F20.10)') &
                  "HFX_RI_INFO| Omega:     ", ri_metric%omega
               rc_ang = cp_unit_from_cp2k(ri_metric%cutoff_radius, "angstrom")
               WRITE (iw, '(T3,A,T61,F20.10)') &
                  "HFX_RI_INFO| Cutoff Radius [angstrom]:     ", rc_ang
            CASE (do_potential_long)
               WRITE (UNIT=iw, FMT="(T3,A,T72,A)") &
                  "HFX_RI_INFO| RI metric: ", "LONGRANGE"
               WRITE (iw, '(T3,A,T61,F20.10)') &
                  "HFX_RI_INFO| Omega:     ", ri_metric%omega
            CASE (do_potential_id)
               WRITE (UNIT=iw, FMT="(T3,A,T74,A)") &
                  "HFX_RI_INFO| RI metric: ", "OVERLAP"
            CASE (do_potential_truncated)
               WRITE (UNIT=iw, FMT="(T3,A,T64,A)") &
                  "HFX_RI_INFO| RI metric: ", "TRUNCATED COULOMB"
               rc_ang = cp_unit_from_cp2k(ri_metric%cutoff_radius, "angstrom")
               WRITE (iw, '(T3,A,T61,F20.10)') &
                  "HFX_RI_INFO| Cutoff Radius [angstrom]:     ", rc_ang
            END SELECT

         END ASSOCIATE
         SELECT CASE (ri_data%flavor)
         CASE (ri_mo)
            WRITE (UNIT=iw, FMT="(T3, A, T79, A)") &
               "HFX_RI_INFO| RI flavor: ", "MO"
         CASE (ri_pmat)
            WRITE (UNIT=iw, FMT="(T3, A, T78, A)") &
               "HFX_RI_INFO| RI flavor: ", "RHO"
         END SELECT
         SELECT CASE (ri_data%t2c_method)
         CASE (hfx_ri_do_2c_iter)
            WRITE (UNIT=iw, FMT="(T3, A, T69, A)") &
               "HFX_RI_INFO| Matrix SQRT/INV", "DBCSR / iter"
         CASE (hfx_ri_do_2c_diag)
            WRITE (UNIT=iw, FMT="(T3, A, T65, A)") &
               "HFX_RI_INFO| Matrix SQRT/INV", "Dense / diag"
         END SELECT
         WRITE (UNIT=iw, FMT="(T3, A, T73, ES8.1)") &
            "HFX_RI_INFO| EPS_FILTER", ri_data%filter_eps
         WRITE (UNIT=iw, FMT="(T3, A, T73, ES8.1)") &
            "HFX_RI_INFO| EPS_FILTER 2-center", ri_data%filter_eps_2c
         WRITE (UNIT=iw, FMT="(T3, A, T73, ES8.1)") &
            "HFX_RI_INFO| EPS_FILTER storage", ri_data%filter_eps_storage
         WRITE (UNIT=iw, FMT="(T3, A, T73, ES8.1)") &
            "HFX_RI_INFO| EPS_FILTER MO", ri_data%filter_eps_mo
         WRITE (UNIT=iw, FMT="(T3, A, T73, ES8.1)") &
            "HFX_RI_INFO| EPS_PGF_ORB", ri_data%eps_pgf_orb
         WRITE (UNIT=iw, FMT="((T3, A, T73, ES8.1))") &
            "HFX_RI_INFO| EPS_SCHWARZ:     ", ri_data%eps_schwarz
         WRITE (UNIT=iw, FMT="((T3, A, T73, ES8.1))") &
            "HFX_RI_INFO| EPS_SCHWARZ_FORCES:     ", ri_data%eps_schwarz_forces
         WRITE (UNIT=iw, FMT="(T3, A, T78, I3)") &
            "HFX_RI_INFO| Minimum block size", ri_data%min_bsize
         WRITE (UNIT=iw, FMT="(T3, A, T78, I3)") &
            "HFX_RI_INFO| MO block size", ri_data%max_bsize_MO
         WRITE (UNIT=iw, FMT="(T3, A, T79, I2)") &
            "HFX_RI_INFO| Memory reduction factor", ri_data%n_mem_input
      END IF

   END SUBROUTINE hfx_print_ri_info

! **************************************************************************************************
!> \brief ...
!> \param x_data ...
!> \param hfx_section ...
!> \param i_rep ...
!> \param do_kpoints exchange is built on an explicit k-point mesh
! **************************************************************************************************
   SUBROUTINE hfx_print_info(x_data, hfx_section, i_rep, do_kpoints)
      TYPE(hfx_type), POINTER                            :: x_data
      TYPE(section_vals_type), POINTER                   :: hfx_section
      INTEGER, INTENT(IN)                                :: i_rep
      LOGICAL, INTENT(IN)                                :: do_kpoints

      INTEGER                                            :: iw
      REAL(dp)                                           :: rc_ang
      TYPE(cp_logger_type), POINTER                      :: logger

      NULLIFY (logger)
      logger => cp_get_default_logger()

      iw = cp_print_key_unit_nr(logger, hfx_section, "HF_INFO", &
                                extension=".scfLog")

      IF (iw > 0) THEN
         WRITE (UNIT=iw, FMT="(/,(T3,A,T61,I20))") &
            "HFX_INFO| Replica ID:     ", i_rep

         WRITE (iw, '(T3,A,T61,F20.10)') &
            "HFX_INFO| FRACTION:     ", x_data%general_parameter%fraction
         SELECT CASE (x_data%potential_parameter%potential_type)
         CASE (do_potential_coulomb)
            WRITE (UNIT=iw, FMT="((T3,A,T74,A))") &
               "HFX_INFO| Interaction Potential:     ", "COULOMB"
         CASE (do_potential_short)
            WRITE (UNIT=iw, FMT="((T3,A,T71,A))") &
               "HFX_INFO| Interaction Potential:    ", "SHORTRANGE"
            WRITE (iw, '(T3,A,T61,F20.10)') &
               "HFX_INFO| Omega:     ", x_data%potential_parameter%omega
            ! RI-RS without k-points sets the range of erfc(ω r)/r itself
            IF (.NOT. x_data%do_hfx_ri_rs_gamma) THEN
               rc_ang = cp_unit_from_cp2k(x_data%potential_parameter%cutoff_radius, "angstrom")
               WRITE (iw, '(T3,A,T61,F20.10)') &
                  "HFX_INFO| Cutoff Radius [angstrom]:     ", rc_ang
            END IF
         CASE (do_potential_long)
            WRITE (UNIT=iw, FMT="((T3,A,T72,A))") &
               "HFX_INFO| Interaction Potential:     ", "LONGRANGE"
            WRITE (iw, '(T3,A,T61,F20.10)') &
               "HFX_INFO| Omega:     ", x_data%potential_parameter%omega
         CASE (do_potential_mix_cl)
            WRITE (UNIT=iw, FMT="((T3,A,T75,A))") &
               "HFX_INFO| Interaction Potential:     ", "MIX_CL"
            WRITE (iw, '(T3,A,T61,F20.10)') &
               "HFX_INFO| Omega:     ", x_data%potential_parameter%omega
            WRITE (iw, '(T3,A,T61,F20.10)') &
               "HFX_INFO| SCALE_COULOMB:     ", x_data%potential_parameter%scale_coulomb
            WRITE (iw, '(T3,A,T61,F20.10)') &
               "HFX_INFO| SCALE_LONGRANGE:     ", x_data%potential_parameter%scale_longrange
         CASE (do_potential_gaussian)
            WRITE (UNIT=iw, FMT="((T3,A,T73,A))") &
               "HFX_INFO| Interaction Potential:     ", "GAUSSIAN"
            WRITE (iw, '(T3,A,T61,F20.10)') &
               "HFX_INFO| Omega:     ", x_data%potential_parameter%omega
         CASE (do_potential_mix_lg)
            WRITE (UNIT=iw, FMT="((T3,A,T75,A))") &
               "HFX_INFO| Interaction Potential:    ", "MIX_LG"
            WRITE (iw, '(T3,A,T61,F20.10)') &
               "HFX_INFO| Omega:     ", x_data%potential_parameter%omega
            WRITE (iw, '(T3,A,T61,F20.10)') &
               "HFX_INFO| SCALE_LONGRANGE:     ", x_data%potential_parameter%scale_longrange
            WRITE (iw, '(T3,A,T61,F20.10)') &
               "HFX_INFO| SCALE_GAUSSIAN:    ", x_data%potential_parameter%scale_gaussian
         CASE (do_potential_id)
            WRITE (UNIT=iw, FMT="((T3,A,T73,A))") &
               "HFX_INFO| Interaction Potential:    ", "IDENTITY"
         CASE (do_potential_truncated)
            WRITE (UNIT=iw, FMT="((T3,A,T72,A))") &
               "HFX_INFO| Interaction Potential:    ", "TRUNCATED"
            rc_ang = cp_unit_from_cp2k(x_data%potential_parameter%cutoff_radius, "angstrom")
            WRITE (iw, '(T3,A,T61,F20.10)') &
               "HFX_INFO| Cutoff Radius [angstrom]:     ", rc_ang
         CASE (do_potential_mix_cl_trunc)
            WRITE (UNIT=iw, FMT="((T3,A,T65,A))") &
               "HFX_INFO| Interaction Potential:    ", "TRUNCATED MIX_CL"
            rc_ang = cp_unit_from_cp2k(x_data%potential_parameter%cutoff_radius, "angstrom")
            WRITE (iw, '(T3,A,T61,F20.10)') &
               "HFX_INFO| Cutoff Radius [angstrom]:     ", rc_ang
         END SELECT

      END IF
      IF (x_data%do_hfx_ri) THEN
         CALL hfx_print_ri_info(x_data%ri_data, hfx_section)
      ELSE IF (x_data%do_hfx_ri_rs) THEN
         ! the cutoff radius sets the range of the images K(R); SHORTRANGE prints it above
         IF (iw > 0 .AND. x_data%potential_parameter%potential_type /= do_potential_short) THEN
            rc_ang = cp_unit_from_cp2k(x_data%potential_parameter%cutoff_radius, "angstrom")
            WRITE (iw, '(T3,A,T61,F20.10)') &
               "HFX_INFO| Cutoff Radius [angstrom]:     ", rc_ang
         END IF
      ELSE IF (x_data%do_hfx_ri_rs_gamma) THEN
         IF (iw > 0) WRITE (iw, '(T3,A,T61,A20)') "HFX_INFO| RI-RS exchange:     ", &
            "Gamma point/molecule"
      ELSE IF (do_kpoints) THEN
         IF (iw > 0) THEN
            WRITE (iw, '(T3,A,T73,ES8.1)') "HFX_INFO| EPS_SCHWARZ:", x_data%screening_parameter%eps_schwarz
            WRITE (iw, '(T3,A,T73,ES8.1,/)') "HFX_INFO| EPS_SCHWARZ_FORCES:", x_data%screening_parameter%eps_schwarz_forces
         END IF
      ELSE
         CALL hfx_print_std_info(x_data, hfx_section)
      END IF

      ! ACE section
      IF (x_data%use_ace .AND. iw > 0) THEN
         WRITE (UNIT=iw, FMT="(/,T3,A)") &
            "HFX_INFO| ACE (Adaptively Compressed Exchange): ACTIVE"
         WRITE (UNIT=iw, FMT="(T3,A,T61,I20)") &
            "HFX_INFO| ACE rebuild frequency:     ", x_data%ace_rebuild_freq
      END IF

      CALL cp_print_key_finished_output(iw, logger, hfx_section, &
                                        "HF_INFO")
   END SUBROUTINE hfx_print_info

! **************************************************************************************************
!> \brief ...
!> \param DATA ...
!> \param memory_usage ...
! **************************************************************************************************
   SUBROUTINE dealloc_containers(DATA, memory_usage)
      TYPE(hfx_compression_type)                         :: data
      INTEGER                                            :: memory_usage

      INTEGER                                            :: bin, i

      DO bin = 1, SIZE(data%maxval_container)
         CALL hfx_init_container(data%maxval_container(bin), memory_usage, &
                                 .FALSE.)
         DEALLOCATE (data%maxval_container(bin)%first)
      END DO
      DEALLOCATE (data%maxval_container)
      ! compress_tensor (qs_tensors) keeps no caches, a (de)compression holds them while it runs
      IF (ASSOCIATED(data%maxval_cache)) DEALLOCATE (data%maxval_cache)

      DO bin = 1, SIZE(data%integral_containers, 2)
         DO i = 1, 64
            CALL hfx_init_container(data%integral_containers(i, bin), memory_usage, &
                                    .FALSE.)
            DEALLOCATE (data%integral_containers(i, bin)%first)
         END DO
      END DO
      DEALLOCATE (data%integral_containers)

      IF (ASSOCIATED(data%integral_caches)) DEALLOCATE (data%integral_caches)

   END SUBROUTINE dealloc_containers

! **************************************************************************************************
!> \brief ...
!> \param DATA ...
!> \param bin_size ...
! **************************************************************************************************
   SUBROUTINE alloc_containers(DATA, bin_size)
      TYPE(hfx_compression_type)                         :: data
      INTEGER, INTENT(IN)                                :: bin_size

      INTEGER                                            :: bin, i

      ALLOCATE (data%maxval_cache(bin_size))
      DO bin = 1, bin_size
         data%maxval_cache(bin)%element_counter = 1
      END DO
      ALLOCATE (data%maxval_container(bin_size))
      DO bin = 1, bin_size
         ALLOCATE (data%maxval_container(bin)%first)
         data%maxval_container(bin)%first%prev => NULL()
         data%maxval_container(bin)%first%next => NULL()
         data%maxval_container(bin)%current => data%maxval_container(bin)%first
         data%maxval_container(bin)%current%data = 0
         data%maxval_container(bin)%element_counter = 1
      END DO

      ALLOCATE (data%integral_containers(64, bin_size))
      ALLOCATE (data%integral_caches(64, bin_size))

      DO bin = 1, bin_size
         DO i = 1, 64
            data%integral_caches(i, bin)%element_counter = 1
            data%integral_caches(i, bin)%data = 0
            ALLOCATE (data%integral_containers(i, bin)%first)
            data%integral_containers(i, bin)%first%prev => NULL()
            data%integral_containers(i, bin)%first%next => NULL()
            data%integral_containers(i, bin)%current => data%integral_containers(i, bin)%first
            data%integral_containers(i, bin)%current%data = 0
            data%integral_containers(i, bin)%element_counter = 1
         END DO
      END DO

   END SUBROUTINE alloc_containers

! **************************************************************************************************
!> \brief Compares the non-technical parts of two HFX input section and check whether they are the same
!>        Ignore things that would not change results (MEMORY, LOAD_BALANCE)
!> \param hfx_section1 ...
!> \param hfx_section2 ...
!> \param is_identical ...
!> \param same_except_frac ...
!> \return ...
! **************************************************************************************************
   SUBROUTINE compare_hfx_sections(hfx_section1, hfx_section2, is_identical, same_except_frac)

      TYPE(section_vals_type), POINTER                   :: hfx_section1, hfx_section2
      LOGICAL, INTENT(OUT)                               :: is_identical
      LOGICAL, INTENT(OUT), OPTIONAL                     :: same_except_frac

      CHARACTER(LEN=default_path_length)                 :: cval1, cval2
      INTEGER                                            :: irep, ival1, ival2, n_rep_hf1, n_rep_hf2
      LOGICAL                                            :: explicit1, explicit2, lval1, lval2
      REAL(dp)                                           :: rval1, rval2
      TYPE(section_vals_type), POINTER                   :: hfx_sub_section1, hfx_sub_section2

      is_identical = .TRUE.
      IF (PRESENT(same_except_frac)) same_except_frac = .FALSE.

      CALL section_vals_get(hfx_section1, n_repetition=n_rep_hf1)
      CALL section_vals_get(hfx_section2, n_repetition=n_rep_hf2)
      is_identical = n_rep_hf1 == n_rep_hf2
      IF (.NOT. is_identical) RETURN

      DO irep = 1, n_rep_hf1
         CALL section_vals_val_get(hfx_section1, "PW_HFX", l_val=lval1, i_rep_section=irep)
         CALL section_vals_val_get(hfx_section2, "PW_HFX", l_val=lval2, i_rep_section=irep)
         IF (lval1 .NEQV. lval2) is_identical = .FALSE.

         CALL section_vals_val_get(hfx_section1, "PW_HFX_BLOCKSIZE", i_val=ival1, i_rep_section=irep)
         CALL section_vals_val_get(hfx_section2, "PW_HFX_BLOCKSIZE", i_val=ival2, i_rep_section=irep)
         IF (ival1 /= ival2) is_identical = .FALSE.

         CALL section_vals_val_get(hfx_section1, "TREAT_LSD_IN_CORE", l_val=lval1, i_rep_section=irep)
         CALL section_vals_val_get(hfx_section2, "TREAT_LSD_IN_CORE", l_val=lval2, i_rep_section=irep)
         IF (lval1 .NEQV. lval2) is_identical = .FALSE.

         hfx_sub_section1 => section_vals_get_subs_vals(hfx_section1, "INTERACTION_POTENTIAL", i_rep_section=irep)
         hfx_sub_section2 => section_vals_get_subs_vals(hfx_section2, "INTERACTION_POTENTIAL", i_rep_section=irep)

         CALL section_vals_val_get(hfx_sub_section1, "OMEGA", r_val=rval1, i_rep_section=irep)
         CALL section_vals_val_get(hfx_sub_section2, "OMEGA", r_val=rval2, i_rep_section=irep)
         IF (ABS(rval1 - rval2) > EPSILON(1.0_dp)) is_identical = .FALSE.

         CALL section_vals_val_get(hfx_sub_section1, "POTENTIAL_TYPE", i_val=ival1, i_rep_section=irep)
         CALL section_vals_val_get(hfx_sub_section2, "POTENTIAL_TYPE", i_val=ival2, i_rep_section=irep)
         IF (ival1 /= ival2) is_identical = .FALSE.
         IF (.NOT. is_identical) RETURN

         IF (ival1 == do_potential_short) THEN
            CALL section_vals_val_get(hfx_sub_section1, "CUTOFF_RADIUS", explicit=explicit1)
            CALL section_vals_val_get(hfx_sub_section2, "CUTOFF_RADIUS", explicit=explicit2)
            IF (explicit1 .NEQV. explicit2) is_identical = .FALSE.
            IF (explicit1 .AND. explicit2) THEN
               CALL section_vals_val_get(hfx_sub_section1, "CUTOFF_RADIUS", r_val=rval1)
               CALL section_vals_val_get(hfx_sub_section2, "CUTOFF_RADIUS", r_val=rval2)
               IF (ABS(rval1 - rval2) > EPSILON(1.0_dp)) is_identical = .FALSE.
            END IF
         END IF

         IF (ival1 == do_potential_truncated .OR. ival1 == do_potential_mix_cl_trunc) THEN
            CALL section_vals_val_get(hfx_sub_section1, "CUTOFF_RADIUS", r_val=rval1, i_rep_section=irep)
            CALL section_vals_val_get(hfx_sub_section2, "CUTOFF_RADIUS", r_val=rval2, i_rep_section=irep)
            IF (ABS(rval1 - rval2) > EPSILON(1.0_dp)) is_identical = .FALSE.

            CALL section_vals_val_get(hfx_sub_section1, "T_C_G_DATA", c_val=cval1, i_rep_section=irep)
            CALL section_vals_val_get(hfx_sub_section2, "T_C_G_DATA", c_val=cval2, i_rep_section=irep)
            IF (cval1 /= cval2) is_identical = .FALSE.
         END IF

         CALL section_vals_val_get(hfx_sub_section1, "SCALE_COULOMB", r_val=rval1, i_rep_section=irep)
         CALL section_vals_val_get(hfx_sub_section2, "SCALE_COULOMB", r_val=rval2, i_rep_section=irep)
         IF (ABS(rval1 - rval2) > EPSILON(1.0_dp)) is_identical = .FALSE.

         CALL section_vals_val_get(hfx_sub_section1, "SCALE_GAUSSIAN", r_val=rval1, i_rep_section=irep)
         CALL section_vals_val_get(hfx_sub_section2, "SCALE_GAUSSIAN", r_val=rval2, i_rep_section=irep)
         IF (ABS(rval1 - rval2) > EPSILON(1.0_dp)) is_identical = .FALSE.

         CALL section_vals_val_get(hfx_sub_section1, "SCALE_LONGRANGE", r_val=rval1, i_rep_section=irep)
         CALL section_vals_val_get(hfx_sub_section2, "SCALE_LONGRANGE", r_val=rval2, i_rep_section=irep)
         IF (ABS(rval1 - rval2) > EPSILON(1.0_dp)) is_identical = .FALSE.

         hfx_sub_section1 => section_vals_get_subs_vals(hfx_section1, "PERIODIC", i_rep_section=irep)
         hfx_sub_section2 => section_vals_get_subs_vals(hfx_section2, "PERIODIC", i_rep_section=irep)

         CALL section_vals_val_get(hfx_sub_section1, "NUMBER_OF_SHELLS", i_val=ival1, i_rep_section=irep)
         CALL section_vals_val_get(hfx_sub_section2, "NUMBER_OF_SHELLS", i_val=ival2, i_rep_section=irep)
         IF (ival1 /= ival2) is_identical = .FALSE.

         hfx_sub_section1 => section_vals_get_subs_vals(hfx_section1, "RI", i_rep_section=irep)
         hfx_sub_section2 => section_vals_get_subs_vals(hfx_section2, "RI", i_rep_section=irep)

         CALL section_vals_val_get(hfx_sub_section1, "_SECTION_PARAMETERS_", l_val=lval1, i_rep_section=irep)
         CALL section_vals_val_get(hfx_sub_section2, "_SECTION_PARAMETERS_", l_val=lval2, i_rep_section=irep)
         IF (lval1 .NEQV. lval2) is_identical = .FALSE.

         CALL section_vals_val_get(hfx_sub_section1, "CUTOFF_RADIUS", r_val=rval1, i_rep_section=irep)
         CALL section_vals_val_get(hfx_sub_section2, "CUTOFF_RADIUS", r_val=rval2, i_rep_section=irep)
         IF (ABS(rval1 - rval2) > EPSILON(1.0_dp)) is_identical = .FALSE.

         CALL section_vals_val_get(hfx_sub_section1, "EPS_EIGVAL", r_val=rval1, i_rep_section=irep)
         CALL section_vals_val_get(hfx_sub_section2, "EPS_EIGVAL", r_val=rval2, i_rep_section=irep)
         IF (ABS(rval1 - rval2) > EPSILON(1.0_dp)) is_identical = .FALSE.

         CALL section_vals_val_get(hfx_sub_section1, "EPS_FILTER", r_val=rval1, i_rep_section=irep)
         CALL section_vals_val_get(hfx_sub_section2, "EPS_FILTER", r_val=rval2, i_rep_section=irep)
         IF (ABS(rval1 - rval2) > EPSILON(1.0_dp)) is_identical = .FALSE.

         CALL section_vals_val_get(hfx_sub_section1, "EPS_FILTER_2C", r_val=rval1, i_rep_section=irep)
         CALL section_vals_val_get(hfx_sub_section2, "EPS_FILTER_2C", r_val=rval2, i_rep_section=irep)
         IF (ABS(rval1 - rval2) > EPSILON(1.0_dp)) is_identical = .FALSE.

         CALL section_vals_val_get(hfx_sub_section1, "EPS_FILTER_MO", r_val=rval1, i_rep_section=irep)
         CALL section_vals_val_get(hfx_sub_section2, "EPS_FILTER_MO", r_val=rval2, i_rep_section=irep)
         IF (ABS(rval1 - rval2) > EPSILON(1.0_dp)) is_identical = .FALSE.

         CALL section_vals_val_get(hfx_sub_section1, "EPS_PGF_ORB", r_val=rval1, i_rep_section=irep)
         CALL section_vals_val_get(hfx_sub_section2, "EPS_PGF_ORB", r_val=rval2, i_rep_section=irep)
         IF (ABS(rval1 - rval2) > EPSILON(1.0_dp)) is_identical = .FALSE.

         CALL section_vals_val_get(hfx_sub_section1, "MAX_BLOCK_SIZE_MO", i_val=ival1, i_rep_section=irep)
         CALL section_vals_val_get(hfx_sub_section2, "MAX_BLOCK_SIZE_MO", i_val=ival2, i_rep_section=irep)
         IF (ival1 /= ival2) is_identical = .FALSE.

         CALL section_vals_val_get(hfx_sub_section1, "MIN_BLOCK_SIZE", i_val=ival1, i_rep_section=irep)
         CALL section_vals_val_get(hfx_sub_section2, "MIN_BLOCK_SIZE", i_val=ival2, i_rep_section=irep)
         IF (ival1 /= ival2) is_identical = .FALSE.

         CALL section_vals_val_get(hfx_sub_section1, "OMEGA", r_val=rval1, i_rep_section=irep)
         CALL section_vals_val_get(hfx_sub_section2, "OMEGA", r_val=rval2, i_rep_section=irep)
         IF (ABS(rval1 - rval2) > EPSILON(1.0_dp)) is_identical = .FALSE.

         CALL section_vals_val_get(hfx_sub_section1, "RI_FLAVOR", i_val=ival1, i_rep_section=irep)
         CALL section_vals_val_get(hfx_sub_section2, "RI_FLAVOR", i_val=ival2, i_rep_section=irep)
         IF (ival1 /= ival2) is_identical = .FALSE.

         CALL section_vals_val_get(hfx_sub_section1, "RI_METRIC", i_val=ival1, i_rep_section=irep)
         CALL section_vals_val_get(hfx_sub_section2, "RI_METRIC", i_val=ival2, i_rep_section=irep)
         IF (ival1 /= ival2) is_identical = .FALSE.

         hfx_sub_section1 => section_vals_get_subs_vals(hfx_section1, "SCREENING", i_rep_section=irep)
         hfx_sub_section2 => section_vals_get_subs_vals(hfx_section2, "SCREENING", i_rep_section=irep)

         CALL section_vals_val_get(hfx_sub_section1, "EPS_SCHWARZ", r_val=rval1, i_rep_section=irep)
         CALL section_vals_val_get(hfx_sub_section2, "EPS_SCHWARZ", r_val=rval2, i_rep_section=irep)
         IF (ABS(rval1 - rval2) > EPSILON(1.0_dp)) is_identical = .FALSE.

         CALL section_vals_val_get(hfx_sub_section1, "EPS_SCHWARZ_FORCES", r_val=rval1, i_rep_section=irep)
         CALL section_vals_val_get(hfx_sub_section2, "EPS_SCHWARZ_FORCES", r_val=rval2, i_rep_section=irep)
         IF (ABS(rval1 - rval2) > EPSILON(1.0_dp)) is_identical = .FALSE.

         CALL section_vals_val_get(hfx_sub_section1, "P_SCREEN_CORRECTION_FACTOR", r_val=rval1, i_rep_section=irep)
         CALL section_vals_val_get(hfx_sub_section2, "P_SCREEN_CORRECTION_FACTOR", r_val=rval2, i_rep_section=irep)
         IF (ABS(rval1 - rval2) > EPSILON(1.0_dp)) is_identical = .FALSE.

         CALL section_vals_val_get(hfx_sub_section1, "SCREEN_ON_INITIAL_P", l_val=lval1, i_rep_section=irep)
         CALL section_vals_val_get(hfx_sub_section2, "SCREEN_ON_INITIAL_P", l_val=lval2, i_rep_section=irep)
         IF (lval1 .NEQV. lval2) is_identical = .FALSE.

         CALL section_vals_val_get(hfx_sub_section1, "SCREEN_P_FORCES", l_val=lval1, i_rep_section=irep)
         CALL section_vals_val_get(hfx_sub_section2, "SCREEN_P_FORCES", l_val=lval2, i_rep_section=irep)
         IF (lval1 .NEQV. lval2) is_identical = .FALSE.

      END DO

      !Test of the fraction
      IF (is_identical) THEN
         DO irep = 1, n_rep_hf1
            CALL section_vals_val_get(hfx_section1, "FRACTION", r_val=rval1, i_rep_section=irep)
            CALL section_vals_val_get(hfx_section2, "FRACTION", r_val=rval2, i_rep_section=irep)
            IF (ABS(rval1 - rval2) > EPSILON(1.0_dp)) is_identical = .FALSE.
         END DO

         IF (PRESENT(same_except_frac)) THEN
            IF (.NOT. is_identical) same_except_frac = .TRUE.
         END IF
      END IF

   END SUBROUTINE compare_hfx_sections

END MODULE hfx_types

