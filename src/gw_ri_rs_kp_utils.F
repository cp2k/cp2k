!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Green functions, screening and self-energy for periodic RI-RS GW.
!> \author Jan Wilhelm (with help of ChatGPT, GPT-6 Sol and GPT-6 Astra)
! **************************************************************************************************
MODULE gw_ri_rs_kp_utils
   USE cp_blacs_env,                    ONLY: cp_blacs_env_create,&
                                              cp_blacs_env_release,&
                                              cp_blacs_env_type
   USE cp_cfm_basic_linalg,             ONLY: cp_cfm_add_on_diag,&
                                              cp_cfm_get_diag,&
                                              cp_cfm_scale_and_add,&
                                              cp_cfm_transpose,&
                                              cp_cfm_uplo_to_full
   USE cp_cfm_cholesky,                 ONLY: cp_cfm_cholesky_decompose,&
                                              cp_cfm_cholesky_invert
   USE cp_cfm_diag,                     ONLY: cp_cfm_power
   USE cp_cfm_types,                    ONLY: cp_cfm_create,&
                                              cp_cfm_get_submatrix,&
                                              cp_cfm_release,&
                                              cp_cfm_set_submatrix,&
                                              cp_cfm_type
   USE cp_dbcsr_operations,             ONLY: dbcsr_deallocate_matrix_set
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_get_info,&
                                              cp_fm_release,&
                                              cp_fm_type
   USE cp_log_handling,                 ONLY: cp_logger_get_default_io_unit
   USE fft_tools,                       ONLY: BWFFT,&
                                              fft_allocate,&
                                              fft_deallocate
   USE gw_ri_rs_kp_lattice,             ONLY: &
        assemble_AA_contraction, block_range, build_full_cell_grid, build_ri_2c_lattice, &
        complex_bytes, gamma_auxiliary_charges, grid_pair_gemm_panel, grid_pair_indices, &
        grid_pair_panel_cols, grid_pair_shift, grid_pair_stencil_denominator, &
        grid_pair_stencil_weight, image_weight, owned_mo_coefficients, real_bytes, &
        ri_2c_lattice_to_kp, ri_function_bloch_phases, ri_metric_head_zero
   USE gw_ri_rs_kp_q0_corr,             ONLY: add_gamma_corr_pairs,&
                                              q_mesh_and_gamma_shell_average,&
                                              singular_head_cell_factors
   USE gw_ri_rs_kp_types,               ONLY: gwkp_type,&
                                              ri_q_matrix_block_type,&
                                              sigma_projection_type
   USE gw_utils_fm,                     ONLY: local_complex_power,&
                                              regularized_inverse_eigenvalues,&
                                              regularized_metric_inverse
   USE input_constants,                 ONLY: G0W0,&
                                              evGW0
   USE kinds,                           ONLY: dp,&
                                              int_1,&
                                              int_1_size,&
                                              int_8
   USE kpoint_coulomb_2c,               ONLY: add_ewald_reciprocal
   USE kpoint_lattice_fft,              ONLY: &
        fft_profile_enabled, k_grid_to_cell_execute, k_grid_to_cell_panel_width, &
        k_grid_to_cell_prepare, k_grid_to_cell_release, k_grid_to_cell_work_type, &
        lattice_fft_execute_pair_major, lattice_fft_profile_type, lattice_fft_real_sink_type
   USE kpoint_transform,                ONLY: cell_to_k_transform
   USE machine,                         ONLY: m_flush,&
                                              m_walltime
   USE mathconstants,                   ONLY: fourpi,&
                                              gaussi,&
                                              pi,&
                                              twopi,&
                                              z_one,&
                                              z_zero
   USE mathlib,                         ONLY: det_3x3,&
                                              inv_3x3
   USE message_passing,                 ONLY: mp_comm_type,&
                                              mp_mem_avail_per_rank_GB,&
                                              mp_para_env_release,&
                                              mp_para_env_type,&
                                              mp_request_type,&
                                              mp_waitall
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE post_scf_bandstructure_types,    ONLY: finite_temperature,&
                                              post_scf_bandstructure_type
   USE post_scf_bandstructure_utils,    ONLY: green_function_half_exponent,&
                                              occupied_and_empty_band_range,&
                                              orbital_occupation
   USE qs_environment_types,            ONLY: qs_environment_type
   USE ri_rs_grid_setup,                ONLY: setup_ri_rs_grid
   USE ri_rs_kp_compute_Z_lP,           ONLY: compute_Z_lP_q,&
                                              evaluate_mu_rl_R
   USE ri_rs_utils,                     ONLY: precompute_ri_rs_radii,&
                                              write_ri_rs_progress

!$ USE omp_lib, ONLY: omp_get_max_threads, omp_get_thread_num
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'gw_ri_rs_kp_utils'

   PUBLIC :: compute_Sigma_x, &
             compute_chi, &
             compute_exchange_energy_ri_rs, &
             compute_W0, &
             compute_sigma_c_from_w_pq, &
             prepare_ri_rs, &
             release_gw_work, &
             zero_q_index, &
             release_pair_fft, &
             k_to_grid_pairs, &
             exchange_singular_mesh_sum, sum_of_squared_occupations, &
             f_one_minus_f_and_derivative, &
             start_time_loop_progress, &
             count_time_loop_k_points, &
             build_green_pairs, &
             prepare_pair_fft, &
             execute_pair_fft, &
             project_fft_pairs_to_chi, &
             project_auxiliary_q_to_fft_pairs, &
             coulomb_factor_to_interaction, &
             hermitian_columns_from_real, &
             add_grid_pair_matrices_times_vectors, &
             regularized_metric_inverse_adjoint, &
             transform_with_vectors, &
             library_bytes, &
             fft_panel_bytes, &
             gw_pair_fft_work_type, &
             budget_after_reserve, &
             pair_exchange_width

   ! Tolerance for a sum of fractional k-point coordinates to be a reciprocal lattice vector.
   REAL(KIND=dp), PARAMETER :: eps_kpoint = 1.0E-8_dp
   ! Tolerance (bohr^-1) for |q + G| to be the Γ-point.
   REAL(KIND=dp), PARAMETER :: eps_q_gamma = 1.0E-8_dp

   ! Blocking limits and named slots in the six existing CP2K matrix workspaces.
   INTEGER, PARAMETER :: column_block_cols = 32
   INTEGER, PARAMETER :: chi_ri_panel_cols = 64
   INTEGER, PARAMETER :: band_kpoints_per_pass = 512, pair_batch_size = 256, sigma_rhs_cols = 64
   INTEGER, PARAMETER :: w_chi = 1, w_metric = 2, w_tmp = 3, w_dielectric = 4, &
                         w_output = 5, n_w_matrices = 5

   ! Memory estimates: bytes per MiB and per GB (mp_mem_avail_per_rank_GB).
   REAL(KIND=dp), PARAMETER :: bytes_per_MiB = 1024.0_dp**2, bytes_per_GB = 1.0E9_dp
   ! A single stage may use stage_memory_share of the available memory. Stages that keep earlier
   ! data alive reserve reserve_share of it (at least min_reserve_GB) and add library_bytes.
   REAL(KIND=dp), PARAMETER :: stage_memory_share = 0.5_dp, reserve_share = 0.1_dp, &
                               min_reserve_GB = 1.0_dp, library_bytes = 256.0_dp*bytes_per_MiB
   ! Workspace limit for AO-image panels and payload limit for batched exchanges.
   REAL(KIND=dp), PARAMETER :: projection_workspace = 64.0_dp*bytes_per_MiB, &
                               projection_round_bytes = 512.0_dp*bytes_per_MiB
   INTEGER(KIND=int_8), PARAMETER :: fft_panel_bytes = 32_int_8*1024_int_8**2

   ! One stencil representation: signed bytes with denominator 64 and a shared cell phase.
   TYPE gw_pair_fft_batch_type
      INTEGER(KIND=int_1), ALLOCATABLE :: weight(:, :)
      COMPLEX(KIND=dp), CONTIGUOUS, POINTER :: input(:) => NULL()
   END TYPE gw_pair_fft_batch_type

   TYPE pair_segment_type
      INTEGER :: rank = -1, first_row = 0, last_row = 0, displacement = 0
   END TYPE pair_segment_type

   ! The pairs of the grid columns first_col, ..., last_col of the packed triangle; this rank owns
   ! the n_pairs pairs from first_pair on.
   TYPE gw_pair_fft_work_type
      INTEGER :: first_col = 1, last_col = 0, first_pair = 1
      INTEGER :: n_pairs = 0, width = 0, k_batch = 0, green_reuses = 0, nmesh(3) = 0
      INTEGER(KIND=int_8) :: nfft_grid = 0_int_8, spectrum_columns = 0_int_8
      LOGICAL :: cache_hit = .FALSE.
      COMPLEX(KIND=dp), ALLOCATABLE :: product_phase(:)
      INTEGER, ALLOCATABLE :: grid_linear(:), partner_linear(:), extract_q(:), extract_partner(:), mirror_cell(:)
      INTEGER, ALLOCATABLE :: input_to_native(:), green_source(:), pair_counts(:), pair_displs(:), column_segments(:)
      INTEGER, ALLOCATABLE :: q_source(:), q_slot(:)
      TYPE(pair_segment_type), ALLOCATABLE :: segments(:)
      LOGICAL, ALLOCATABLE :: diagonal(:)
      ! Lattice shift of the nearest image, directions with two nearest images, and r_l - r_l'
      INTEGER, ALLOCATABLE :: image_shift(:, :)
      INTEGER(KIND=int_1), ALLOCATABLE :: image_tie(:, :)
      REAL(KIND=dp), ALLOCATABLE :: displacement(:, :)
      TYPE(k_grid_to_cell_work_type) :: inverse
      TYPE(gw_pair_fft_batch_type), ALLOCATABLE :: batches(:)
      TYPE(lattice_fft_profile_type) :: profile = lattice_fft_profile_type()
      REAL(KIND=dp) :: setup_seconds = 0.0_dp
   END TYPE gw_pair_fft_work_type

   TYPE, EXTENDS(lattice_fft_real_sink_type) :: gw_pair_extraction_type
      LOGICAL :: product = .FALSE.
      REAL(KIND=dp) :: scale = 1.0_dp
      REAL(KIND=dp), ALLOCATABLE :: norms(:, :)
      REAL(KIND=dp), CONTIGUOUS, POINTER :: values(:, :, :) => NULL(), multiply(:, :, :) => NULL()
      TYPE(gw_pair_fft_work_type), POINTER :: fft => NULL()
   CONTAINS
      PROCEDURE :: consume => extract_grid_pairs
   END TYPE gw_pair_extraction_type

CONTAINS

! **************************************************************************************************
!> \brief Release the inverse FFT workspace and the aligned inputs of the product panels.
!> \param work ...
! **************************************************************************************************
   SUBROUTINE release_pair_fft(work)
      TYPE(gw_pair_fft_work_type), INTENT(INOUT)         :: work

      INTEGER                                            :: ibatch

      CALL k_grid_to_cell_release(work%inverse)
      IF (ALLOCATED(work%batches)) THEN
         DO ibatch = 1, SIZE(work%batches)
            IF (ASSOCIATED(work%batches(ibatch)%input)) CALL fft_deallocate(work%batches(ibatch)%input)
         END DO
         DEALLOCATE (work%batches, work%product_phase, work%grid_linear, work%partner_linear, &
                     work%extract_q, work%extract_partner, work%mirror_cell, work%diagonal, work%input_to_native, &
                     work%green_source, work%pair_counts, work%pair_displs, work%column_segments, work%segments, &
                     work%image_shift, work%image_tie, work%displacement)
      END IF
      IF (ALLOCATED(work%q_source)) DEALLOCATE (work%q_source, work%q_slot)
      work%profile = lattice_fft_profile_type()
      work%setup_seconds = 0.0_dp
      work%cache_hit = .FALSE.
      work%green_reuses = 0
   END SUBROUTINE release_pair_fft

! **************************************************************************************************
!> \brief Consume K2R spectra once: original Green norms, physical output and next-FFT input.
!> χ stores its first Green in the input panel and replaces it in place with the weighted
!> product on the second call. Self-energy retains the physical product for band interpolation.
!> \param sink extraction recipe and result
!> \param first first local pair in this FFT panel
!> \param nbatch physical pairs in this panel
!> \param spectrum pair-major FFT output
!> \param cell_slot FFT slot of each physical cell
!> \param cell_phase common inverse-transform phase and normalization
! **************************************************************************************************
   SUBROUTINE extract_grid_pairs(sink, first, nbatch, spectrum, cell_slot, cell_phase)
      CLASS(gw_pair_extraction_type), INTENT(INOUT)      :: sink
      INTEGER(KIND=int_8), INTENT(IN)                    :: first
      INTEGER, INTENT(IN)                                :: nbatch
      COMPLEX(KIND=dp), INTENT(IN)                       :: spectrum(:, :)
      INTEGER, INTENT(IN)                                :: cell_slot(:)
      COMPLEX(KIND=dp), INTENT(IN)                       :: cell_phase(:)

      COMPLEX(KIND=dp)                                   :: input_phase, phase, raw, saved
      COMPLEX(KIND=dp), CONTIGUOUS, POINTER              :: input(:, :)
      INTEGER                                            :: fft_count, i, ia, ib, icell, ipair, &
                                                            jpair, slot
      LOGICAL                                            :: collect_norm
      REAL(KIND=dp)                                      :: a, b, norm, offnorm, product_a, product_b
      TYPE(gw_pair_fft_batch_type), POINTER              :: batch
      TYPE(gw_pair_fft_work_type), POINTER               :: plan

      fft_count = (nbatch + 1)/2
      IF (.NOT. sink%two_real) THEN
         CPASSERT(nbatch == 1)
      END IF
      NULLIFY (input, batch)
      collect_norm = ALLOCATED(sink%norms)
      plan => sink%fft
      IF (ASSOCIATED(plan)) THEN
         CPASSERT(MODULO(INT(first) - 1, plan%width) == 0)
         batch => plan%batches((INT(first) - 1)/plan%width + 1)
         input(1:fft_count, 1:INT(plan%nfft_grid)) => batch%input
      END IF
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
      !$OMP SHARED(sink, first, nbatch, fft_count, spectrum, cell_slot, cell_phase, plan, batch, input) &
      !$OMP SHARED(collect_norm) &
      !$OMP PRIVATE(icell, slot, phase, i, ia, ib, ipair, jpair, raw, saved, A, b, product_a, product_b, norm, offnorm) &
      !$OMP PRIVATE(input_phase)
      DO icell = 1, SIZE(cell_slot)
         slot = cell_slot(icell)
         phase = MERGE(0.5_dp, 1.0_dp, sink%two_real)*cell_phase(icell)
         norm = 0.0_dp
         offnorm = 0.0_dp
         IF (sink%product) input_phase = plan%product_phase(icell)
         !$OMP SIMD REDUCTION(+:norm, offnorm) &
         !$OMP PRIVATE(ia, ib, ipair, jpair, raw, saved, A, b, product_a, product_b)
         DO i = 1, fft_count
            ia = 2*i - 1
            ib = MIN(2*i, nbatch)
            ipair = INT(first) + ia - 1
            jpair = INT(first) + ib - 1
            raw = phase*spectrum(i, slot)
            a = REAL(raw, dp)
            b = 0.0_dp
            IF (ib > ia) b = AIMAG(raw)
            IF (collect_norm) THEN
               norm = norm + a*a + b*b
               IF (.NOT. plan%diagonal(ipair)) offnorm = offnorm + a*a
               IF (ib > ia) THEN
                  IF (.NOT. plan%diagonal(jpair)) offnorm = offnorm + b*b
               END IF
            END IF
            product_a = a
            product_b = b
            IF (ASSOCIATED(sink%multiply)) THEN
               product_a = (sink%scale*a)*sink%multiply(ipair, 1, icell)
               IF (ib > ia) product_b = (sink%scale*b)*sink%multiply(jpair, 1, icell)
            ELSE IF (sink%product) THEN
               saved = input(i, slot)
               product_a = (sink%scale*REAL(saved, dp))*a
               product_b = (sink%scale*AIMAG(saved))*b
            END IF
            IF (ASSOCIATED(sink%values)) THEN
               sink%values(ipair, 1, icell) = product_a
               IF (ib > ia) sink%values(jpair, 1, icell) = product_b
            END IF
            IF (.NOT. ASSOCIATED(plan)) CYCLE
            IF (.NOT. sink%product) THEN
               input(i, slot) = CMPLX(a, b, dp)
               CYCLE
            END IF
            input(i, slot) = input_phase* &
                             CMPLX(REAL(batch%weight(ia, icell), dp)*product_a, REAL(batch%weight(ib, icell), dp)*product_b, dp)
         END DO
         IF (collect_norm) THEN
            sink%norms(1, icell) = sink%norms(1, icell) + norm
            sink%norms(2, icell) = sink%norms(2, icell) + offnorm
         END IF
      END DO
      !$OMP END PARALLEL DO
   END SUBROUTINE extract_grid_pairs

! **************************************************************************************************
!> \brief Single GW K2R pipeline for unordered pairs and fused product consumers.
!> The squared Frobenius norm counts each upper pair at R and its missing lower partner at -R;
!> a diagonal is counted once. The MP boundary twist drops out of this squared norm.
!> \param values_k unordered pairs on the input mesh
!> \param work shared lattice geometry and next-FFT input
!> \param values_R optional physical field or product required by a later consumer
!> \param multiply_R second physical field for the self-energy product
!> \param product_scale finish the R2K stencil using multiply_R or the saved χ Green
!> \param norm_squared original full-matrix squared norm per cell
! **************************************************************************************************
   SUBROUTINE k_to_grid_pairs(values_k, work, values_R, multiply_R, product_scale, norm_squared)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(IN)           :: values_k(:, :, :)
      TYPE(gw_pair_fft_work_type), INTENT(INOUT), TARGET :: work
      REAL(KIND=dp), CONTIGUOUS, INTENT(INOUT), &
         OPTIONAL, TARGET                                :: values_R(:, :, :)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN), OPTIONAL, &
         TARGET                                          :: multiply_R(:, :, :)
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: product_scale
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: norm_squared(:)

      CHARACTER(LEN=14), PARAMETER :: stages(9) = [CHARACTER(LEN=14) :: 'initialize', 'geometry', &
         'buffers', 'grid-fill', 'FFT-X/plan', 'FFT-Y/plan', 'FFT-Z/plan', 'extract', 'release']

      INTEGER                                            :: i, n_cells, unit_nr
      REAL(KIND=dp)                                      :: total_started
      TYPE(gw_pair_extraction_type)                      :: sink
      TYPE(lattice_fft_profile_type), ALLOCATABLE        :: profile

      IF (fft_profile_enabled) total_started = m_walltime()
      CPASSERT(ALLOCATED(work%batches))
      CPASSERT(SIZE(values_k, 1) == work%n_pairs .AND. SIZE(values_k, 2) == 1)
      n_cells = SIZE(work%inverse%cell_slot)
      sink%product = PRESENT(product_scale)
      IF (PRESENT(product_scale)) sink%scale = product_scale
      IF (sink%product .OR. .NOT. PRESENT(values_R)) sink%fft => work
      IF (PRESENT(values_R)) THEN
         CPASSERT(ALL(SHAPE(values_R) == [work%n_pairs, 1, n_cells]))
         sink%values => values_R
      END IF
      IF (PRESENT(multiply_R)) THEN
         CPASSERT(sink%product)
         CPASSERT(ALL(SHAPE(multiply_R) == [work%n_pairs, 1, n_cells]))
         sink%multiply => multiply_R
      END IF
      IF (PRESENT(norm_squared)) THEN
         CPASSERT(ASSOCIATED(sink%fft))
         CPASSERT(SIZE(norm_squared) == n_cells)
         ALLOCATE (sink%norms(2, n_cells), SOURCE=0.0_dp)
      END IF
      IF (fft_profile_enabled) ALLOCATE (profile)
      CALL k_grid_to_cell_execute(work%inverse, values_k, require_fft=.TRUE., profile=profile, &
                                  max_workspace_bytes=fft_panel_bytes, real_sink=sink)
      IF (PRESENT(norm_squared)) THEN
         norm_squared = sink%norms(1, :) + sink%norms(2, work%mirror_cell)
      END IF
      unit_nr = 0
      IF (fft_profile_enabled) unit_nr = cp_logger_get_default_io_unit()
      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T2,A)') 'K2R_FFT_PROFILE| Unordered grid pairs; logger-rank wall seconds, no MPI reduction'
         WRITE (unit_nr, '(T2,A,3I10)') 'K2R_FFT_PROFILE| source shape: ', SHAPE(values_k)
         WRITE (unit_nr, '(T2,A,6I8)') 'K2R_FFT_PROFILE| grid / padded: ', work%nmesh, profile%nfft
         WRITE (unit_nr, '(T2,A,L2)') 'K2R_FFT_PROFILE| two real outputs per complex FFT: ', profile%two_real
         WRITE (unit_nr, '(T2,A,L2)') 'K2R_FFT_PROFILE| extraction feeds next FFT input: ', ASSOCIATED(sink%fft)
         WRITE (unit_nr, '(T2,A,2I16)') 'K2R_FFT_PROFILE| FFT transforms / real outputs: ', profile%transforms, profile%elements
         WRITE (unit_nr, '(T2,A,2I16)') 'K2R_FFT_PROFILE| complex FFT elements / full: ', &
            PRODUCT(INT(profile%nfft, int_8))*profile%transforms, PRODUCT(INT(profile%nfft, int_8))*profile%elements
         WRITE (unit_nr, '(T2,A,2I16,2I8)') 'K2R_FFT_PROFILE| elements/batches/tile min/max: ', &
            profile%elements, profile%batches, profile%tile_min, profile%tile_max
         WRITE (unit_nr, '(T2,A,L2)') 'K2R_FFT_PROFILE| pair-major FFT input/output: ', profile%pair_major
         WRITE (unit_nr, '(T2,A)') 'K2R_FFT_PROFILE| FFT-X/plan reports full 3D batched FFT (Y/Z entries zero)'
         DO i = 1, SIZE(stages)
            WRITE (unit_nr, '(T2,A,A14,F14.6)') 'K2R_FFT_PROFILE| ', stages(i), profile%seconds(i)
         END DO
         WRITE (unit_nr, '(T2,A,F14.6)') 'K2R_FFT_PROFILE| total         ', m_walltime() - total_started
      END IF
   END SUBROUTINE k_to_grid_pairs

! **************************************************************************************************
!> \brief Prepare RI-RS radial data, grid values, and Bloch orbitals.
!> \param bs_env Band-structure settings and physical results.
!> \param gwkp_env Temporary periodic GW work data.
! **************************************************************************************************
   SUBROUTINE prepare_ri_rs(bs_env, gwkp_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(INOUT)                     :: gwkp_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'prepare_ri_rs'

      COMPLEX(dp), ALLOCATABLE                           :: phi_lmu_k(:, :, :)
      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      CALL precompute_ri_rs_radii(bs_env%ri_rs, bs_env%basis_set_AO, bs_env%basis_set_RI, &
                                  bs_env%ri_rs%ao_radius_factor*bs_env%eps_filter, bs_env%unit_nr)
      CALL setup_ri_rs_grid(bs_env, bs_env%ri_rs%grid_points)
      CALL minus_q_partners(bs_env%kpoints_chi_eps_W%xkp(:, :bs_env%nkp_scf_desymm), gwkp_env%q_partner)
      CALL compact_q_slots(gwkp_env%q_partner, bs_env%para_env%num_pe, gwkp_env%q_slot)
      CALL compute_Z_lP_q(bs_env, bs_env%ri_rs%grid_points, gwkp_env%q_slot, &
                          Z_lP_q=gwkp_env%Z_lP_q, Z_lP_zero=gwkp_env%Z_lP_zero)
      CALL build_all_phi_k(bs_env, phi_lmu_k)
      CALL build_all_psi_k(bs_env, phi_lmu_k, gwkp_env%psi_lm_k)
      DEALLOCATE (phi_lmu_k)
      IF (bs_env%gw_flavour == evGW0) THEN
         CPASSERT(ALLOCATED(gwkp_env%eigenvalues_G))
         CPASSERT(ALLOCATED(bs_env%eigenval_evGW0))
         CPASSERT(SIZE(bs_env%eigenval_scf, 2) >= bs_env%nkp_scf_desymm)
         bs_env%eigenval_evGW0(:, :, :) = bs_env%eigenval_scf
      END IF

      CALL timestop(handle)

   END SUBROUTINE prepare_ri_rs

! **************************************************************************************************
!> \brief Compute ε, Wᶜ and its imaginary-time transform, Eqs. (7)-(8), and the RPA correlation
!>        energy per unit cell from the same Cholesky factors of ε(q,iω):
!>        E_c^RPA = 1/(2π N_k) Σ_q ∫_0^∞ dω Tr[ln ε(q,iω) - ε(q,iω) + I],
!>        stored in gwkp_env%e_c_rpa. The minimax weights w_j integrate 4 ∫_0^∞ dω (normalization of get_rpa_minimax_coeff),
!>        and ε(-q) = ε(q)* contributes the same trace as ε(q). Wᶜ is computed for GW and for the
!>        RPA derivatives, which store N_k dE_c/dχ(q,iω_j) = w_j/(8π) Wᶜ(q,iω_j), i.e. dE_c/dχ
!>        without the factor 1/N_k of the q sum, in W_PQ_tau.
!> \param qs_env Required by the existing two-centre integral interfaces.
!> \param bs_env Band-structure settings and physical results.
!> \param gwkp_env Periodic GW work data.
! **************************************************************************************************
   SUBROUTINE compute_W0(qs_env, bs_env, gwkp_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(INOUT)                     :: gwkp_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'compute_W0'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: chi_k_w(:, :), MWM_k_w(:, :)
      INTEGER :: handle, i_batch, i_group_size, ikp, ikp_local, j_w, my_qgroup, n_qgroups, n_RI, &
         next_progress, nkp, nkp_local, q_group, q_owner, q_root
      INTEGER, ALLOCATABLE                               :: group_load(:), q_batch(:, :), q_roots(:)
      LOGICAL                                            :: need_W
      REAL(KIND=dp)                                      :: available_GB, required_bytes, &
                                                            rpa_integrand, t_start
      TYPE(cp_blacs_env_type), POINTER                   :: w_blacs
      TYPE(cp_cfm_type)                                  :: w_matrices(n_w_matrices)
      TYPE(cp_fm_struct_type), POINTER                   :: w_matrix_struct
      TYPE(mp_para_env_type), POINTER                    :: w_group_env

      CALL timeset(routineN, handle)

      CALL compute_metric_coulomb_factor(bs_env, qs_env, gwkp_env)
      ! Σˣ and Σᶜ use the band-path orbitals, which include the SCF mesh. The RPA derivatives use
      ! the orbitals of the SCF mesh.
      IF (.NOT. gwkp_env%rpa_derivative) DEALLOCATE (gwkp_env%psi_lm_k)
      ! GW needs Wᶜ(q,iτ); the RPA derivatives need dE_c/dχ(q,iω_j) = w_j/(8π N_k) Wᶜ(q,iω_j),
      ! Wᶜ = K(ε⁻¹ - I)Kᴴ, which is stored without the factor 1/N_k
      need_W = bs_env%do_gw .OR. gwkp_env%rpa_derivative
      n_RI = bs_env%n_RI
      nkp = bs_env%nkp_scf_desymm
      IF (bs_env%nkp_chi_eps_W_orig_plus_extra /= nkp) THEN
         CPABORT("Periodic RI-RS GW requires the complete SCF transfer mesh")
      END IF
      IF (ANY(bs_env%nkp_grid_chi_eps_W_orig /= &
              bs_env%kpoints_scf_desymm%nkp_grid)) THEN
         CPABORT("Periodic RI-RS GW requires the SCF mesh dimensions for W")
      END IF
      nkp_local = SIZE(gwkp_env%metric_coulomb_factor, 3)
      ! Distributed solver matrices plus equal workspace reserve; owner buffers remain local.
      ! Select the smallest feasible divisor, independently of the number of q points.
      CALL mp_mem_avail_per_rank_GB(bs_env%para_env, available_GB)
      DO i_group_size = 1, bs_env%para_env%num_pe
         IF (MODULO(bs_env%para_env%num_pe, i_group_size) /= 0) CYCLE
         required_bytes = REAL(n_RI, dp)**2*(2.0_dp*complex_bytes + &
                                             2.0_dp*complex_bytes*n_w_matrices/REAL(i_group_size, dp)) + &
                          complex_bytes*REAL(n_RI, dp)*REAL(column_block_cols, dp)
         IF (required_bytes <= stage_memory_share*MAX(0.0_dp, available_GB)*bytes_per_GB) EXIT
      END DO
      IF (i_group_size > bs_env%para_env%num_pe) THEN
         ! All ranks solve each q.
         CPWARN('RPA ε(q,iω): estimated memory exceeds the available memory')
         i_group_size = bs_env%para_env%num_pe
      ELSE IF (required_bytes + &
               real_bytes*REAL(bs_env%num_time_freq_points, dp)*REAL(n_RI, dp)**2 > &
               budget_after_reserve(available_GB)) THEN
         ! W(q,iω) of the q in transit comes on top of the solver matrices.
         CPWARN('RPA ε(q,iω): estimated memory exceeds the available memory')
      END IF
      n_qgroups = bs_env%para_env%num_pe/i_group_size
      CALL grouped_w_partition(bs_env%para_env, n_qgroups, my_qgroup, q_roots)
      ! Store W only at the first q of each inversion pair. Its conjugate is
      ! reconstructed after projecting to grid pairs in the correlation step.
      ALLOCATE (group_load(0:n_qgroups - 1), SOURCE=0)
      DO ikp = 1, nkp
         IF (gwkp_env%q_slot(ikp) > 0) group_load(MODULO(ikp, n_qgroups)) = group_load(MODULO(ikp, n_qgroups)) + 1
      END DO
      ALLOCATE (q_batch(MAXVAL(group_load), 0:n_qgroups - 1), SOURCE=0)
      group_load(:) = 0
      DO ikp = 1, nkp
         IF (gwkp_env%q_slot(ikp) == 0) CYCLE
         q_group = MODULO(ikp, n_qgroups)
         group_load(q_group) = group_load(q_group) + 1
         q_batch(group_load(q_group), q_group) = ikp
      END DO
      ! The RPA energy needs only E_c^RPA from the Cholesky factor of ε; GW and the RPA derivatives
      ! also store W
      IF (need_W) ALLOCATE (gwkp_env%W_PQ_tau(nkp_local))
      IF (gwkp_env%rpa_derivative) THEN
         ALLOCATE (gwkp_env%gamma_K(n_RI, n_RI, nkp_local), &
                   gwkp_env%gamma_metric(n_RI, n_RI, nkp_local), &
                   SOURCE=z_zero)
      END IF
      IF (nkp_local > 0 .OR. bs_env%para_env%mepos == q_roots(my_qgroup + 1)) THEN
         ALLOCATE (chi_k_w(n_RI, n_RI), MWM_k_w(n_RI, n_RI))
      ELSE
         ALLOCATE (chi_k_w(0, 0), MWM_k_w(0, 0))
      END IF

      ALLOCATE (w_group_env)
      CALL w_group_env%from_split(bs_env%para_env, my_qgroup)
      CALL grouped_w_create(w_matrices, w_blacs, w_matrix_struct, w_group_env, n_RI)
      next_progress = 1
      t_start = m_walltime()
      ! Each group holds one q at a time, reusing K(q) for all frequencies. Group MODULO(q, n_qgroups)
      ! handles q, so with one rank per group the owner of q solves it without communication.
      ! Ordered world transfers also cover incomplete batches and idle groups.
      DO i_batch = 1, SIZE(q_batch, 1)
         DO q_group = 0, n_qgroups - 1
            ikp = q_batch(i_batch, q_group)
            IF (ikp == 0) CYCLE
            q_root = q_roots(q_group + 1)
            q_owner = MODULO(ikp, bs_env%para_env%num_pe)
            ikp_local = gwkp_env%q_slot(ikp)
            IF (bs_env%para_env%mepos == q_owner) THEN
               CALL grouped_w_copy_matrix(bs_env%para_env, n_RI, q_owner, q_root, &
                                          gwkp_env%metric_coulomb_factor(:, :, ikp_local), chi_k_w)
               IF (need_W) ALLOCATE (gwkp_env%W_PQ_tau(ikp_local)%values( &
                                     n_RI, n_RI, bs_env%num_time_freq_points), SOURCE=0.0_dp)
            ELSE
               CALL grouped_w_copy_matrix(bs_env%para_env, n_RI, q_owner, q_root, MWM_k_w, chi_k_w)
            END IF
            IF (q_group == my_qgroup) THEN
               CALL set_owner_matrix(w_matrices(w_metric), chi_k_w, w_group_env, 0, n_RI)
            END IF
         END DO
         DO j_w = 1, bs_env%num_time_freq_points
            DO q_group = 0, n_qgroups - 1
               ikp = q_batch(i_batch, q_group)
               IF (ikp == 0) CYCLE
               q_owner = MODULO(ikp, bs_env%para_env%num_pe)
               ikp_local = gwkp_env%q_slot(ikp)
               IF (bs_env%para_env%mepos == q_owner) THEN
                  CALL hermitian_columns_from_real(gwkp_env%chi_q_frequency(ikp_local)%values(:, :, j_w), &
                                                   1, n_RI, MWM_k_w)
                  ! The RI fit gives occupied-virtual pair densities a spurious charge m_ia that makes
                  ! ε_00 - 1 ~ C(ω)/q and the q sum log-divergent. As in the Γ-point model (P = 1 - c c^H),
                  ! remove it from the fitted coefficients, d' = d - (c/|c|) m, i.e. Z^H ρ' = Z^H ρ - e m:
                  ! χ' = χ - e X^H - X e^H + L0 e e^H. m and d are taken at q = 0, so the physical
                  ! O(q) dipole charge is kept; the error is O(q). e and X carry the Bloch phases
                  ! exp(i q.τ_A) of the atoms (compute_metric_coulomb_factor).
                  CALL neutralise_fitted_pair_charge(gwkp_env%leak_l0(j_w), &
                                                     gwkp_env%leak_e(:, ikp_local), &
                                                     gwkp_env%leak_x(:, j_w, ikp_local), MWM_k_w)
               END IF
               CALL grouped_w_copy_matrix(bs_env%para_env, n_RI, q_owner, q_roots(q_group + 1), MWM_k_w, chi_k_w)
            END DO
            ikp = q_batch(i_batch, my_qgroup)
            IF (ikp > 0) THEN
               CALL grouped_w_solve(w_matrices, w_group_env, n_RI, 0, chi_k_w, &
                                    bs_env%eps_eigval_mat_RI, MWM_k_w, rpa_integrand, need_W, &
                                    bs_env%do_gw)
               IF (w_group_env%mepos == 0) THEN
                  gwkp_env%e_c_rpa = gwkp_env%e_c_rpa + MERGE(1.0_dp, 2.0_dp, gwkp_env%q_partner(ikp) == ikp)* &
                                     bs_env%time_frequency_grid%frequency_weights(j_w)*rpa_integrand/ &
                                     (8.0_dp*pi*REAL(nkp, dp))
               END IF
            END IF
            DO q_group = 0, n_qgroups - 1
               ikp = q_batch(i_batch, q_group)
               IF (ikp == 0) CYCLE
               q_owner = MODULO(ikp, bs_env%para_env%num_pe)
               ikp_local = gwkp_env%q_slot(ikp)
               IF (need_W) THEN
                  CALL grouped_w_copy_matrix(bs_env%para_env, n_RI, q_roots(q_group + 1), q_owner, MWM_k_w, chi_k_w)
                  IF (bs_env%para_env%mepos == q_owner) THEN
                     IF (gwkp_env%rpa_derivative) THEN
                        chi_k_w(:, :) = chi_k_w*bs_env%time_frequency_grid%frequency_weights(j_w)/ &
                                        (8.0_dp*pi)
                        CALL accumulate_metric_coulomb_adjoint(bs_env, gwkp_env, ikp, j_w, chi_k_w)
                     END IF
                     CALL add_hermitian_columns_to_real(chi_k_w, 1, n_RI, gwkp_env%W_PQ_tau(ikp_local)%values(:, :, j_w))
                  END IF
               END IF
               IF (bs_env%para_env%mepos == q_owner .AND. j_w == bs_env%num_time_freq_points) THEN
                  DEALLOCATE (gwkp_env%chi_q_frequency(ikp_local)%values)
               END IF
            END DO
         END DO
         DO q_group = 0, n_qgroups - 1
            ikp = q_batch(i_batch, q_group)
            IF (ikp == 0 .OR. .NOT. bs_env%do_gw) CYCLE
            IF (bs_env%para_env%mepos /= MODULO(ikp, bs_env%para_env%num_pe)) CYCLE
            CALL cosine_transform_ri_q(gwkp_env%W_PQ_tau(gwkp_env%q_slot(ikp)), &
                                       bs_env%time_frequency_grid%cosine_frequency_to_time)
         END DO
         CALL write_ri_rs_progress(bs_env%unit_nr, &
                                   TRIM(MERGE('GW W(q,iω) q points  ', 'RPA ε(q,iω) q points', &
                                              bs_env%do_gw)), &
                                   INT(COUNT(q_batch(1:i_batch, :) > 0), int_8), &
                                   INT(COUNT(q_batch > 0), int_8), next_progress, t_start)
      END DO
      IF (gwkp_env%rpa_derivative) CALL chi_adjoint_to_time(bs_env, gwkp_env)
      CALL bs_env%para_env%sum(gwkp_env%e_c_rpa)

      CALL grouped_w_release(w_matrices, w_matrix_struct, w_blacs)
      CALL mp_para_env_release(w_group_env)

      ! Release the matrices that carried K(q), χ(q,iω) and W(q,iω) of one q between its owner and
      ! its q group.
      DEALLOCATE (chi_k_w, MWM_k_w)

      CPASSERT(gwkp_env%ngroups == 1 .AND. gwkp_env%my_group == 0)
      CPASSERT(gwkp_env%group_env%num_pe == bs_env%para_env%num_pe)
      CPASSERT(gwkp_env%group_env%mepos == bs_env%para_env%mepos)

      DEALLOCATE (group_load, q_batch, gwkp_env%leak_e, gwkp_env%leak_x, gwkp_env%leak_l0)
      IF (ALLOCATED(gwkp_env%chi_q_frequency)) DEALLOCATE (gwkp_env%chi_q_frequency)

      CALL timestop(handle)

   END SUBROUTINE compute_W0

! **************************************************************************************************
!> \brief Removes the spurious charge of the fitted pair densities from χ_PQ(q,iω) (compute_W0):
!>
!>          χ'_PQ = χ_PQ + L0 e_P e_Q* - e_P X_Q* - X_P e_Q*
!>
!>        with e(q) = M(q) c/|c|, X(q,iω) = M(q) M(0)⁻¹ X0(iω) and L0(iω) of compute_charge_leak_q0.
!>
!> \param L0 L0(iω)
!> \param e e_P(q), indexed (P)
!> \param X X_P(q,iω), indexed (P)
!> \param chi χ_PQ(q,iω) on input, χ'_PQ(q,iω) on output, indexed (P, Q)
! **************************************************************************************************
   SUBROUTINE neutralise_fitted_pair_charge(L0, e, X, chi)
      REAL(KIND=dp), INTENT(IN)                          :: L0
      COMPLEX(KIND=dp), INTENT(IN)                       :: e(:), X(:)
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: chi(:, :)

      INTEGER                                            :: n_RI

      n_RI = SIZE(e)
      CALL zgerc(n_RI, n_RI, CMPLX(L0, 0.0_dp, dp), e, 1, e, 1, chi, n_RI)
      CALL zgerc(n_RI, n_RI, -z_one, e, 1, X, 1, chi, n_RI)
      CALL zgerc(n_RI, n_RI, -z_one, X, 1, e, 1, chi, n_RI)

   END SUBROUTINE neutralise_fitted_pair_charge

! **************************************************************************************************
!> \brief Evaluate exchange and prepare band orbitals for correlation.
!> \param bs_env Band-structure settings and physical results.
!> \param gwkp_env Temporary periodic GW work data.
! **************************************************************************************************
   SUBROUTINE compute_Sigma_x(bs_env, gwkp_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(INOUT)                     :: gwkp_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'compute_Sigma_x'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      CALL collect_band_bloch_orbitals(bs_env, gwkp_env%band_orbitals)
      CALL prepare_sigma_projection(bs_env, bs_env%para_env, gwkp_env%band_orbitals, gwkp_env%sigma_projection)
      CALL compute_Sigma_x_from_V(bs_env, gwkp_env)
      CALL prepare_self_energy_groups(bs_env, gwkp_env)
      IF (gwkp_env%ngroups > 1) THEN
         DEALLOCATE (gwkp_env%sigma_projection%partner_orbitals)
         CALL band_orbitals_to_groups(bs_env, gwkp_env)
         CALL prepare_sigma_projection(bs_env, gwkp_env%group_env, gwkp_env%band_orbitals, gwkp_env%sigma_projection)
      END IF

      CALL timestop(handle)

   END SUBROUTINE compute_Sigma_x

! **************************************************************************************************
!> \brief Retain Z and fixed W in the smallest memory-feasible time groups.
!>
!> Each group owns τ = group + 1, group + 1 + ngroups, ... . Within a group,
!> Z and W retain the representative q points, in native order within owner MOD(q,g).
!> \param bs_env Band-structure settings.
!> \param gwkp_env Work arrays and their MPI distribution.
! **************************************************************************************************
   SUBROUTINE prepare_self_energy_groups(bs_env, gwkp_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(INOUT)                     :: gwkp_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'prepare_self_energy_groups'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: Z_group(:, :, :)
      INTEGER :: handle, i_dest, i_group_size, i_root, i_source, i_tag, iq, iq_local, it, &
         it_local, n_ao, n_aux, n_grid, n_images, n_jobs, n_k, n_local_k, n_local_q, n_local_time, &
         n_offmesh, n_q_exchange, n_spin, n_stored_q, n_threads, n_time, n_world
      INTEGER(KIND=int_8)                                :: n_pairs_total
      REAL(KIND=dp) :: available_GB, block_bytes, budget_bytes, grid_bytes, input_bytes, n_pairs, &
         peak_bytes, persistent_bytes, result_bytes, sigma_geometry_bytes
      TYPE(mp_comm_type)                                 :: column_env
      TYPE(ri_q_matrix_block_type), ALLOCATABLE          :: W_group(:)

      CALL timeset(routineN, handle)

      n_threads = 1
!$    n_threads = omp_get_max_threads()
      n_world = bs_env%para_env%num_pe
      n_grid = bs_env%ri_rs%n_grid_points
      n_pairs_total = INT(n_grid, int_8)*(n_grid + 1)/2
      n_ao = bs_env%n_ao
      n_spin = bs_env%n_spin
      n_aux = bs_env%n_RI
      n_k = bs_env%nkp_scf_desymm
      n_time = bs_env%num_time_freq_points
      n_jobs = SUM(gwkp_env%sigma_projection%counts)
      n_offmesh = COUNT(gwkp_env%sigma_projection%mesh_index == 0)
      n_images = PRODUCT(bs_env%kpoints_scf_desymm%nkp_grid + 2)
      CALL mp_mem_avail_per_rank_GB(bs_env%para_env, available_GB)
      CALL bs_env%para_env%min(available_GB)
      input_bytes = complex_bytes*REAL(SIZE(gwkp_env%Z_lP_q, KIND=int_8), dp) + &
                    real_bytes*REAL(ri_q_storage_elements(gwkp_env%W_PQ_tau), dp)
      CALL bs_env%para_env%min(input_bytes)
      ! World inputs remain alive during redistribution. Count the complete new
      ! group storage in addition to measured usage; retain a library reserve.
      budget_bytes = budget_after_reserve(available_GB)
      block_bytes = complex_bytes*REAL(n_grid, dp)*REAL(n_aux, dp)
      result_bytes = 2.0_dp*complex_bytes*REAL(n_ao, dp)*REAL(SIZE(bs_env%eigenval_scf, 2), dp)* &
                     REAL(n_time*n_spin, dp)
      DO i_group_size = MIN(2, MAX(1, n_world/2)), n_world
         IF (MODULO(n_world, i_group_size) /= 0) CYCLE
         gwkp_env%ngroups = n_world/i_group_size
         IF (gwkp_env%ngroups > n_time) CYCLE
         n_local_k = (n_k + i_group_size - 1)/i_group_size
         n_q_exchange = pair_exchange_width(n_pairs_total, n_k, i_group_size)
         n_local_time = (n_time + gwkp_env%ngroups - 1)/gwkp_env%ngroups
         n_stored_q = 0
         DO iq = 1, MIN(n_k, i_group_size)
            n_stored_q = MAX(n_stored_q, COUNT(gwkp_env%q_slot(iq:n_k:i_group_size) > 0))
         END DO
         persistent_bytes = complex_bytes*REAL(n_stored_q, dp)*REAL(n_grid, dp)*REAL(n_aux, dp) + &
                            real_bytes*REAL(n_aux, dp)**2*REAL(n_stored_q*n_local_time, dp)
         n_pairs = REAL(CEILING(REAL(n_grid, dp)*REAL(n_grid + 1, dp)/(2.0_dp*REAL(i_group_size, dp)), KIND=int_8), dp)
         sigma_geometry_bytes = 0.0_dp
         IF (n_offmesh > 0) THEN
            sigma_geometry_bytes = 3.0_dp*n_pairs*(real_bytes + REAL(int_1_size + STORAGE_SIZE(0)/8, dp)) + &
                                   complex_bytes*REAL(n_offmesh, dp)*REAL(n_images, dp)
         END IF
         ! G(k), W(R), the retained off-mesh product, and the prepared FFT input coexist.
         ! Count the band orbitals of the owned band k points alongside these panels.
         ! q matrices, band projection, and Green blocks belong to separate stages.
         grid_bytes = (n_pairs*(complex_bytes + 3.0_dp*real_bytes) + real_bytes)*REAL(n_k, dp) + &
                      REAL(int_1_size, dp)*n_pairs*REAL(n_k, dp) + &
                      MAX(REAL(fft_panel_bytes, dp), 3.0_dp*complex_bytes*REAL(n_k, dp)) + &
                      real_bytes*(n_pairs + REAL(n_k, dp)) + &
                      complex_bytes*REAL(n_grid, dp)*REAL(n_ao, dp)*REAL(n_spin, dp)* &
                      REAL((bs_env%nkp_bs_and_DOS + i_group_size - 1)/i_group_size + n_stored_q, dp) + &
                      MAX(complex_bytes*REAL(n_grid, dp)*REAL(n_grid + 1, dp)*REAL(n_local_k, dp)/2.0_dp + &
                          complex_bytes*REAL(n_aux, dp)**2*REAL(n_local_k, dp) + &
                          complex_bytes*REAL(n_threads, dp)*REAL(n_grid, dp)* &
                          REAL(n_ao + n_aux + MIN(n_grid, grid_pair_panel_cols), dp) + &
                          block_bytes*REAL(MAX(0, n_q_exchange - n_threads), dp), &
                          projection_workspace_bytes(n_grid, n_pairs_total, i_group_size, bs_env%nkp_bs_and_DOS, &
                                                     n_jobs, n_offmesh, n_images, n_ao, n_threads)) + &
                      2.0_dp*complex_bytes*REAL(n_threads*n_k, dp) + sigma_geometry_bytes + library_bytes
         peak_bytes = MAX(persistent_bytes + block_bytes, &
                          persistent_bytes - input_bytes + grid_bytes + result_bytes)
         IF (gwkp_env%ngroups == 1) peak_bytes = grid_bytes + result_bytes
         IF (peak_bytes <= budget_bytes) EXIT
      END DO
      ! If no group holds all its grid pairs at once, one group of all ranks processes them in
      ! batches (compute_Sigma_c_from_W_PQ).
      i_group_size = MIN(i_group_size, n_world)
      gwkp_env%ngroups = n_world/i_group_size
      gwkp_env%my_group = bs_env%para_env%mepos/i_group_size
      CALL mp_para_env_release(gwkp_env%group_env)
      ALLOCATE (gwkp_env%group_env)
      CALL gwkp_env%group_env%from_split(bs_env%para_env, gwkp_env%my_group)
      CPASSERT(gwkp_env%group_env%num_pe == i_group_size)
      IF (gwkp_env%ngroups == 1) THEN
         CALL timestop(handle)
         RETURN
      END IF
      CALL column_env%from_split(bs_env%para_env, gwkp_env%group_env%mepos)
      CALL gather_group_columns(bs_env, gwkp_env, column_env, i_group_size, gwkp_env%group_env%mepos, Z_group)
      CALL MOVE_ALLOC(Z_group, gwkp_env%Z_lP_q)
      n_local_q = SIZE(gwkp_env%Z_lP_q, 3)
      n_local_time = (n_time - gwkp_env%my_group + gwkp_env%ngroups - 1)/gwkp_env%ngroups
      ALLOCATE (W_group(n_local_q))
      iq_local = 0
      DO iq = MODULO(gwkp_env%group_env%mepos - 1, i_group_size) + 1, n_k, i_group_size
         IF (gwkp_env%q_slot(iq) == 0) CYCLE
         i_root = MODULO(iq, n_world)/i_group_size
         iq_local = iq_local + 1
         ALLOCATE (W_group(iq_local)%values(n_aux, n_aux, n_local_time))
         DO it = 1, n_time
            i_dest = MODULO(it - 1, gwkp_env%ngroups)
            IF (column_env%mepos == i_root) THEN
               IF (i_dest == i_root) THEN
                  it_local = (it - 1)/gwkp_env%ngroups + 1
                  W_group(iq_local)%values(:, :, it_local) = gwkp_env%W_PQ_tau(gwkp_env%q_slot(iq))%values(:, :, it)
               ELSE
                  CALL column_env%send(gwkp_env%W_PQ_tau(gwkp_env%q_slot(iq))%values(:, :, it), i_dest, 0)
               END IF
            ELSE IF (column_env%mepos == i_dest) THEN
               i_source = i_root
               i_tag = 0
               it_local = (it - 1)/gwkp_env%ngroups + 1
               CALL column_env%recv(W_group(iq_local)%values(:, :, it_local), i_source, i_tag)
            END IF
         END DO
         IF (column_env%mepos == i_root) DEALLOCATE (gwkp_env%W_PQ_tau(gwkp_env%q_slot(iq))%values)
      END DO
      CALL column_env%free()
      CALL MOVE_ALLOC(W_group, gwkp_env%W_PQ_tau)

      CALL timestop(handle)

   END SUBROUTINE prepare_self_energy_groups

! **************************************************************************************************
!> \brief Copy the Z(q), and optionally the orbitals ψ(k), needed by one rank of a time group
!> from their world owners.
!> World rank r owns k with MOD(k-1,n_world)=r and q with MOD(q,n_world)=r. Group rank i
!> receives k with MOD(k-1,g)=i and q with MOD(q,g)=i. column_env connects the ranks with
!> the same group rank; its rank is the time-group index.
!> \param bs_env Band-structure settings.
!> \param gwkp_env World-distributed ψ(k) and Z(q).
!> \param column_env Ranks with the same within-group index.
!> \param group_size Ranks per time group g.
!> \param group_rank Within-group index i.
!> \param Z_group Z(q) of this group rank, indexed (grid, RI, local q).
!> \param psi_group ψ(k) of this group rank, indexed (grid, AO, local k, spin).
! **************************************************************************************************
   SUBROUTINE gather_group_columns(bs_env, gwkp_env, column_env, group_size, group_rank, Z_group, psi_group)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(IN)                        :: gwkp_env
      TYPE(mp_comm_type), INTENT(IN)                     :: column_env
      INTEGER, INTENT(IN)                                :: group_size, group_rank
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: Z_group(:, :, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT), &
         OPTIONAL                                        :: psi_group(:, :, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gather_group_columns'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: psi_block(:, :, :)
      INTEGER                                            :: handle, i_root, ik, ik_local, iq, &
                                                            iq_first, iq_local, n_grid, n_k, &
                                                            n_world

      CALL timeset(routineN, handle)

      n_world = bs_env%para_env%num_pe
      n_grid = bs_env%ri_rs%n_grid_points
      n_k = bs_env%nkp_scf_desymm
      IF (PRESENT(psi_group)) THEN
         ALLOCATE (psi_group(n_grid, bs_env%n_ao, COUNT([(MODULO(ik - 1, group_size) == group_rank, ik=1, n_k)]), &
                             bs_env%n_spin))
         ALLOCATE (psi_block(n_grid, bs_env%n_ao, bs_env%n_spin))
         ik_local = 0
         DO ik = group_rank + 1, n_k, group_size
            i_root = MODULO(ik - 1, n_world)/group_size
            IF (column_env%mepos == i_root) psi_block(:, :, :) = gwkp_env%psi_lm_k(:, :, (ik - 1)/n_world + 1, :)
            CALL column_env%bcast(psi_block, i_root)
            ik_local = ik_local + 1
            psi_group(:, :, ik_local, :) = psi_block
         END DO
         DEALLOCATE (psi_block)
      END IF
      iq_first = MODULO(group_rank - 1, group_size) + 1
      ALLOCATE (Z_group(n_grid, bs_env%n_RI, COUNT(gwkp_env%q_slot(iq_first:n_k:group_size) > 0)))
      iq_local = 0
      DO iq = iq_first, n_k, group_size
         IF (gwkp_env%q_slot(iq) == 0) CYCLE
         i_root = MODULO(iq, n_world)/group_size
         iq_local = iq_local + 1
         IF (column_env%mepos == i_root) Z_group(:, :, iq_local) = gwkp_env%Z_lP_q(:, :, gwkp_env%q_slot(iq))
         CALL column_env%bcast(Z_group(:, :, iq_local), i_root)
      END DO

      CALL timestop(handle)

   END SUBROUTINE gather_group_columns

! **************************************************************************************************
!> \brief Compute χ_PQ^R(i τ) through the periodic real-space grid representation.
!> \param bs_env Band-structure settings and physical results.
!> \param gwkp_env Periodic GW work data.
! **************************************************************************************************
   SUBROUTINE compute_chi(bs_env, gwkp_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(INOUT), TARGET             :: gwkp_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'compute_chi'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: chi_grid_q(:, :, :), G_grid_k(:, :, :)
      COMPLEX(KIND=dp), ALLOCATABLE, TARGET              :: psi_time(:, :, :, :), Z_group(:, :, :)
      COMPLEX(KIND=dp), CONTIGUOUS, POINTER              :: Z_time(:, :, :)
      COMPLEX(KIND=dp), POINTER                          :: psi_values(:, :, :, :)
      INTEGER :: first_col, handle, i_batch, i_group, i_needed, i_q_world, i_rank, i_root, i_size, &
         i_source, i_t, i_tag, i_time_group, i_time_local, il, iq, iq_local, ispin, last_col, &
         max_batches, n_aux, n_cells, n_grid, n_groups, n_local, n_needed_local, n_pair_batches, &
         n_ref, n_threads, n_time_local, n_world, previous_batches, projection_workers, q_batch, &
         q_room, unit_nr
      INTEGER(KIND=int_8)                                :: n_batch_pairs, n_pairs_total
      INTEGER, ALLOCATABLE                               :: full_cells(:, :), needed_q(:), &
                                                            q_counts(:)
      LOGICAL, ALLOCATABLE                               :: cell_active(:), needed(:)
      REAL(KIND=dp) :: available_GB, batch_fraction, budget, chi_seconds(7), chi_started, &
         common_bytes, fft_bytes, green_bytes, input_bytes, live_bytes, n_pair_max, n_q_max, &
         n_q_of_rank, pair_bytes, panel_bytes, peak, previous_peak, projection_bytes, rows_bytes, &
         stage_started, tau, time_bytes
      REAL(KIND=dp), ALLOCATABLE                         :: green_norms(:, :)
      TYPE(gw_pair_fft_work_type)                        :: fft_stencil_work
      TYPE(mp_comm_type)                                 :: column_env
      TYPE(mp_para_env_type), POINTER                    :: chi_env
      TYPE(ri_q_matrix_block_type), ALLOCATABLE          :: chi_partial(:)

      CALL timeset(routineN, handle)

      CPASSERT(.NOT. ASSOCIATED(gwkp_env%group_env))
      gwkp_env%group_env => bs_env%para_env
      CALL gwkp_env%group_env%retain()
      CALL build_full_cell_grid(bs_env, full_cells)
      n_grid = bs_env%ri_rs%n_grid_points
      n_pairs_total = INT(n_grid, int_8)*(n_grid + 1)/2
      n_aux = bs_env%n_RI
      n_world = gwkp_env%group_env%num_pe
      ALLOCATE (needed(bs_env%nkp_scf_desymm))
      needed(:) = gwkp_env%q_slot > 0
      ALLOCATE (needed_q(COUNT(needed)))
      CALL mp_mem_avail_per_rank_GB(gwkp_env%group_env, available_GB)
      budget = budget_after_reserve(available_GB)
      n_cells = SIZE(full_cells, 2)
      n_threads = 1
!$    n_threads = omp_get_max_threads()
      projection_workers = MIN(n_threads, MAX(1, n_grid/grid_pair_panel_cols, n_aux/chi_ri_panel_cols))
      CALL gwkp_env%group_env%max(n_threads)
      panel_bytes = complex_bytes*REAL(n_grid, dp)*REAL(MIN(n_grid, grid_pair_panel_cols), dp)
      ! Choose the smallest time group that holds all its grid pairs at once, with one receive matrix
      ! and one projection panel before increasing either. If no group does, all ranks form one group
      ! and process the pairs in the fewest batches of grid columns of the packed triangle that fit,
      ! at most (n_grid+1)/2 batches, so that each batch holds at least one full column.
      max_batches = MAX(1, (n_grid + 1)/2)
      n_pair_batches = 1
      DO i_size = MIN(2, MAX(1, n_world/2)), n_world
         IF (MODULO(n_world, i_size) /= 0) CYCLE
         n_groups = n_world/i_size
         IF (n_groups > bs_env%num_time_freq_points) CYCLE
         i_rank = MODULO(gwkp_env%group_env%mepos, i_size)
         i_group = gwkp_env%group_env%mepos/i_size
         n_time_local = (bs_env%num_time_freq_points + n_groups - 1 - i_group)/n_groups
         n_q_max = REAL(COUNT([(MODULO(iq, i_size) == i_rank .AND. needed(iq), &
                                iq=1, bs_env%nkp_scf_desymm)]), dp)
         input_bytes = 0.0_dp
         IF (n_groups > 1) THEN
            input_bytes = complex_bytes*REAL(n_grid, dp)*REAL(n_aux, dp)*n_q_max
            input_bytes = input_bytes + &
                          complex_bytes*REAL(n_grid, dp)*REAL(bs_env%n_ao*bs_env%n_spin, dp)* &
                          REAL((bs_env%nkp_scf_desymm + i_size - 1 - i_rank)/i_size, dp)
         END IF
         time_bytes = real_bytes*REAL(n_aux, dp)**2*n_q_max*REAL(n_time_local, dp)
         ! Keep only this group's time slices, not a full frequency set per group.
         ! The shared lattice backend uses bounded matrix tiles; library_bytes reserves its scratch.
         ! The occupied K2R stores directly in the persistent input; the virtual K2R updates it.
         common_bytes = input_bytes + time_bytes + &
                        2.0_dp*complex_bytes*REAL(n_threads*bs_env%nkp_scf_desymm, dp) + library_bytes
         previous_peak = HUGE(0.0_dp)
         DO
            ! A batch ends with a full column, so it holds at most n_grid pairs more than its share.
            n_batch_pairs = MIN(n_pairs_total, n_pairs_total/n_pair_batches + n_grid)
            n_pair_max = REAL(n_batch_pairs*(i_rank + 1)/i_size - n_batch_pairs*i_rank/i_size, dp)
            pair_bytes = complex_bytes*REAL(n_batch_pairs, dp)
            rows_bytes = n_pair_max*complex_bytes*REAL(bs_env%nkp_scf_desymm, dp) + &
                         real_bytes*(n_pair_max + 1.0_dp)*REAL(n_cells, dp)
            fft_bytes = REAL(int_1_size, dp)*n_pair_max*REAL(n_cells, dp) + &
                        MAX(REAL(fft_panel_bytes, dp), 3.0_dp*complex_bytes*REAL(n_cells, dp)) + &
                        real_bytes*(n_pair_max + REAL(n_cells, dp))
            ! The pair-local FFT output remains live while a bounded received batch is projected.
            projection_bytes = fft_bytes + real_bytes*(n_pair_max + 1.0_dp)*REAL(n_cells, dp) + &
                               complex_bytes*n_pair_max*REAL(SIZE(needed_q), dp)
            IF (n_q_max > 0.0_dp) THEN
               projection_bytes = projection_bytes + complex_bytes*REAL(n_grid + n_aux, dp)*REAL(n_aux, dp) + panel_bytes
            END IF
            green_bytes = pair_bytes*REAL(pair_exchange_width(n_batch_pairs, bs_env%nkp_scf_desymm, i_size), dp)
            live_bytes = MAX(fft_bytes + rows_bytes + green_bytes + &
                             complex_bytes*REAL(n_threads, dp)*REAL(n_grid, dp)*REAL(bs_env%n_ao + 32, dp), &
                             projection_bytes + pair_bytes*MIN(1.0_dp, n_q_max))
            peak = common_bytes + MAX(live_bytes, real_bytes*REAL(n_aux, dp)**2*REAL(bs_env%num_time_freq_points, dp))
            CALL gwkp_env%group_env%max(peak)
            IF (peak <= budget .OR. n_groups > 1 .OR. n_pair_batches == max_batches) EXIT
            ! More batches only repeat the per-batch work once the memory left is not held by the grid pairs.
            IF (previous_peak - peak < 0.01_dp*budget) THEN
               n_pair_batches = previous_batches
               peak = previous_peak
               EXIT
            END IF
            previous_peak = peak
            previous_batches = n_pair_batches
            n_pair_batches = MIN(max_batches, 2*n_pair_batches)
         END DO
         IF (peak <= budget) EXIT
      END DO
      IF (peak > budget) THEN
         CPWARN("GW χ(iτ): estimated memory exceeds the available memory")
      END IF
      ! The step after χ(iτ) keeps χ(q,iω) of the q of the rank, adds K(q) (and for the RPA
      ! derivatives the eigenvectors of M(q) and V(q)) of every q of the rank, the work matrices
      ! of compute_metric_coulomb_factor, and W(q,iω) of the q in transit in compute_W0.
      n_q_of_rank = REAL(COUNT([(MODULO(iq, n_world) == gwkp_env%group_env%mepos .AND. needed(iq), &
                                 iq=1, bs_env%nkp_scf_desymm)]), dp)
      n_ref = n_aux
      IF (bs_env%auto_ri%enabled) n_ref = SUM(bs_env%auto_ri%sizes_ref_RI)
      peak = real_bytes*REAL(bs_env%num_time_freq_points, dp)*REAL(n_aux, dp)**2*(n_q_of_rank + &
                                                                                  1.0_dp) + &
             complex_bytes*REAL(n_aux, dp)**2*n_q_of_rank*MERGE(3.0_dp, 1.0_dp, &
                                                                gwkp_env%rpa_derivative) + &
             complex_bytes*(3.0_dp*REAL(n_aux, dp)**2 + 2.0_dp*REAL(n_ref, dp)**2)
      CALL gwkp_env%group_env%max(peak)
      IF (peak > budget) THEN
         CPWARN("GW W(q): the step after χ(iτ) may exceed the available memory")
      END IF
      i_size = MIN(i_size, n_world)
      n_groups = n_world/i_size
      i_group = gwkp_env%group_env%mepos/i_size
      ALLOCATE (chi_env)
      CALL chi_env%from_split(gwkp_env%group_env, i_group)
      CALL column_env%from_split(gwkp_env%group_env, chi_env%mepos)
      IF (n_q_max > 0.0_dp) THEN
         projection_workers = 1 + INT(MIN(REAL(projection_workers - 1, dp), &
                                          MAX(0.0_dp, budget - common_bytes - projection_bytes - pair_bytes)/panel_bytes))
         projection_bytes = projection_bytes + panel_bytes*REAL(projection_workers - 1, dp)
      END IF
      q_batch = pair_exchange_width(n_batch_pairs, SIZE(needed), i_size)
      q_room = MAX(1, INT(MIN(REAL(q_batch, dp), MAX(0.0_dp, budget - common_bytes - projection_bytes)/pair_bytes)))
      IF (REAL(q_room, dp) < n_q_max) q_batch = q_room
      CALL chi_env%min(q_batch)

      ALLOCATE (q_counts(0:i_size - 1))
      BLOCK
         INTEGER :: first_q, job, n_send, next_q(0:i_size - 1)

         DO i_rank = 0, i_size - 1
            first_q = MODULO(i_rank - 1, i_size) + 1
            q_counts(i_rank) = COUNT(needed(first_q:SIZE(needed):i_size))
            next_q(i_rank) = first_q
         END DO
         q_batch = MIN(q_batch, MAX(1, MAXVAL(q_counts)))
         ! R2K writes the compact q columns directly in the order of the outgoing messages.
         i_needed = 0
         DO first_q = 1, MAXVAL(q_counts), q_batch
            DO i_rank = 0, i_size - 1
               n_send = MAX(0, MIN(q_batch, q_counts(i_rank) - first_q + 1))
               iq = next_q(i_rank)
               DO job = 1, n_send
                  DO WHILE (.NOT. needed(iq))
                     iq = iq + i_size
                  END DO
                  i_needed = i_needed + 1
                  needed_q(i_needed) = iq
                  iq = iq + i_size
               END DO
               next_q(i_rank) = iq
            END DO
         END DO
         CPASSERT(i_needed == SIZE(needed_q))
      END BLOCK
      IF (n_groups > 1) THEN
         CALL gather_group_columns(bs_env, gwkp_env, column_env, i_size, chi_env%mepos, Z_group, psi_time)
         psi_values => psi_time
         Z_time => Z_group
      ELSE
         psi_values => gwkp_env%psi_lm_k
         Z_time => gwkp_env%Z_lP_q
      END IF
      n_time_local = (bs_env%num_time_freq_points + n_groups - 1 - i_group)/n_groups
      n_needed_local = SIZE(Z_time, 3)
      CPASSERT(n_needed_local == q_counts(chi_env%mepos))
      ALLOCATE (chi_partial(n_needed_local))
      DO iq_local = 1, n_needed_local
         ALLOCATE (chi_partial(iq_local)%values(n_aux, n_aux, n_time_local), SOURCE=0.0_dp)
      END DO
      ALLOCATE (green_norms(n_cells, 2), cell_active(n_cells))
      IF (bs_env%unit_nr > 0) THEN
         WRITE (bs_env%unit_nr, '(T2,A,I0)') 'GW χ projection q points per rank and exchange: ', q_batch
         IF (n_pair_batches > 1) WRITE (bs_env%unit_nr, '(T2,A,T71,I10)') &
            'GW χ(iτ): batches of grid columns of the grid pairs', n_pair_batches
      END IF
      CALL start_time_loop_progress(bs_env, 'χ(iτ)', 'k points of G and q points of χ', n_groups, i_size, &
                                    INT(n_pair_batches*n_time_local*bs_env%n_spin, int_8)* &
                                    INT(2*bs_env%nkp_scf_desymm + COUNT(needed), int_8))
      ! χ_PQ(q) = Σ_ll' Z_lP(q)* χ_ll'(q) Z_l'Q(q) is a sum over grid pairs: each batch of grid columns
      ! adds its pairs to the stored time slices.
      last_col = 0
      DO i_batch = 1, n_pair_batches
         first_col = last_col + 1
         CALL grid_pair_indices(INT(n_pairs_total*i_batch/n_pair_batches), il, last_col)
         batch_fraction = REAL(INT(last_col, int_8)*(last_col + 1)/2 - INT(first_col - 1, int_8)*first_col/2, dp)/ &
                          REAL(n_pairs_total, dp)
         CALL prepare_pair_fft(bs_env, full_cells, first_col, last_col, chi_env, fft_stencil_work, .FALSE., needed_q)
         DO i_t = i_group + 1, bs_env%num_time_freq_points, n_groups
            i_time_local = (i_t - 1)/n_groups + 1
            tau = bs_env%time_frequency_grid%imaginary_time(i_t)
            DO ispin = 1, bs_env%n_spin
               chi_seconds = 0.0_dp
               IF (fft_profile_enabled) THEN
                  chi_started = m_walltime()
                  stage_started = chi_started
               END IF
               ALLOCATE (G_grid_k(fft_stencil_work%n_pairs, 1, bs_env%nkp_scf_desymm))
               CALL build_green_pairs(bs_env, psi_values(:, :, :, ispin), chi_env, tau, ispin, &
                                      .TRUE., fft_stencil_work, G_grid_k)
               IF (fft_profile_enabled) chi_seconds(1) = m_walltime() - stage_started
               IF (fft_profile_enabled) stage_started = m_walltime()
               CALL k_to_grid_pairs(G_grid_k, fft_stencil_work, norm_squared=green_norms(:, 1))
               IF (fft_profile_enabled) chi_seconds(2) = m_walltime() - stage_started
               IF (fft_profile_enabled) stage_started = m_walltime()
               CALL build_green_pairs(bs_env, psi_values(:, :, :, ispin), chi_env, tau, ispin, &
                                      .FALSE., fft_stencil_work, G_grid_k)
               IF (fft_profile_enabled) chi_seconds(1) = chi_seconds(1) + m_walltime() - stage_started
               IF (fft_profile_enabled) stage_started = m_walltime()
               CALL k_to_grid_pairs(G_grid_k, fft_stencil_work, norm_squared=green_norms(:, 2), &
                                    product_scale=bs_env%spin_degeneracy)
               IF (fft_profile_enabled) chi_seconds(2) = chi_seconds(2) + m_walltime() - stage_started
               IF (fft_profile_enabled) stage_started = m_walltime()
               ! Each original Green is filtered by its own Frobenius norm over the pairs of the batch,
               ! scaled to all pairs, so that the cells dropped in all batches stay below EPS_FILTER.
               ! Scalar cell masks commute with their product: (m_o G_o)(m_v G_v)=m_o m_v G_o G_v.
               CPASSERT(bs_env%n_atom > 0)
               CALL chi_env%sum(green_norms)
               green_norms(:, :) = green_norms/batch_fraction
               cell_active(:) = .NOT. (SQRT(green_norms(:, 1))/REAL(bs_env%n_atom, dp)**2 < bs_env%eps_filter) .AND. &
                                .NOT. (SQRT(green_norms(:, 2))/REAL(bs_env%n_atom, dp)**2 < bs_env%eps_filter)
               IF (fft_profile_enabled) chi_seconds(3) = m_walltime() - stage_started
               IF (fft_profile_enabled) stage_started = m_walltime()
               DEALLOCATE (G_grid_k)
               ALLOCATE (chi_grid_q(fft_stencil_work%n_pairs, 1, SIZE(needed_q)))
               CALL execute_pair_fft(fft_stencil_work, chi_grid_q, cell_active, &
                                     'GW chi (K2R extraction feeds R2K input)')
               IF (fft_profile_enabled) chi_seconds(4) = m_walltime() - stage_started

               IF (fft_profile_enabled) stage_started = m_walltime()
               CALL project_fft_pairs_to_chi(chi_grid_q, chi_env, fft_stencil_work, q_counts, n_grid, n_aux, &
                                             Z_time, chi_partial, i_time_local, q_batch, projection_workers, &
                                             chi_seconds(6))
               DEALLOCATE (chi_grid_q)
               IF (fft_profile_enabled) chi_seconds(5) = MAX(0.0_dp, m_walltime() - stage_started - chi_seconds(6))
               IF (fft_profile_enabled) chi_seconds(7) = m_walltime() - chi_started
               unit_nr = 0
               IF (fft_profile_enabled) unit_nr = cp_logger_get_default_io_unit()
               IF (unit_nr > 0) THEN
                  WRITE (unit_nr, '(T2,A)') 'GW_CHI_PROFILE| logger-rank wall seconds, no MPI reduction'
                  WRITE (unit_nr, '(T2,A,4I12)') 'GW_CHI_PROFILE| time/spin/pairs/cells: ', &
                     i_t, ispin, fft_stencil_work%n_pairs, n_cells
                  WRITE (unit_nr, '(T2,A,2I12)') 'GW_CHI_PROFILE| received q batch capacity / full local: ', &
                     MIN(q_batch, n_needed_local), n_needed_local
                  ! product+R2K includes allocations, input release and nested FFT profile output.
                  WRITE (unit_nr, '(T2,A,7F12.6)') &
                     'GW_CHI_PROFILE| build+alloc/K2R/filter/product+R2K/transfer/projection/total: ', chi_seconds
               END IF
               CALL count_time_loop_k_points(bs_env, INT(COUNT(needed), int_8))
            END DO
         END DO
         CALL release_pair_fft(fft_stencil_work)
      END DO
      bs_env%gwkp_env%k_points_total = 0

      IF (ALLOCATED(psi_time)) DEALLOCATE (psi_time)
      n_local = SIZE(gwkp_env%Z_lP_q, 3)
      ALLOCATE (gwkp_env%chi_q_frequency(n_local))
      iq_local = 0
      DO iq = MODULO(chi_env%mepos - 1, i_size) + 1, bs_env%nkp_scf_desymm, i_size
         IF (.NOT. needed(iq)) CYCLE
         iq_local = iq_local + 1
         i_root = MODULO(iq, n_world)/i_size
         i_q_world = gwkp_env%q_slot(iq)
         IF (column_env%mepos == i_root) THEN
            ALLOCATE (gwkp_env%chi_q_frequency(i_q_world)%values(n_aux, n_aux, &
                                                                 bs_env%num_time_freq_points))
         END IF
         ! Send each computed time slice once, point to point, to the world q owner, which alone
         ! forms the complete frequency result; slices and frequency sets are never replicated.
         DO i_t = 1, bs_env%num_time_freq_points
            i_time_group = MODULO(i_t - 1, n_groups)
            i_time_local = (i_t - 1)/n_groups + 1
            IF (column_env%mepos == i_root) THEN
               IF (i_time_group == i_root) THEN
                  gwkp_env%chi_q_frequency(i_q_world)%values(:, :, i_t) = &
                     chi_partial(iq_local)%values(:, :, i_time_local)
               ELSE
                  i_source = i_time_group
                  i_tag = 0
                  CALL column_env%recv(gwkp_env%chi_q_frequency(i_q_world)%values(:, :, i_t), i_source, i_tag)
               END IF
            ELSE IF (column_env%mepos == i_time_group) THEN
               CALL column_env%send(chi_partial(iq_local)%values(:, :, i_time_local), i_root, 0)
            END IF
         END DO
         IF (column_env%mepos == i_root) THEN
            CALL cosine_transform_ri_q(gwkp_env%chi_q_frequency(i_q_world), &
                                       bs_env%time_frequency_grid%cosine_time_to_frequency)
         END IF
         DEALLOCATE (chi_partial(iq_local)%values)
      END DO
      DEALLOCATE (chi_partial)
      NULLIFY (Z_time)
      IF (ALLOCATED(Z_group)) DEALLOCATE (Z_group)
      CALL column_env%free()
      CALL mp_para_env_release(chi_env)
      DEALLOCATE (full_cells, needed, needed_q, green_norms, cell_active)

      CALL timestop(handle)

   END SUBROUTINE compute_chi

! **************************************************************************************************
!> \brief Build K(q) = M(q)^-1 V(q)^1/2 from the Gaussian RI metric M and the Ewald Coulomb matrix V,
!>        and the charge-neutralisation vectors e(q) = M(q) D(q) c/|c| and
!>        X(q,iω) = M(q) D(q) M(0)⁻¹ X0(iω) with the Bloch phases D_PP(q) = exp(i q.τ_A(P)) of the
!>        atoms (ri_function_bloch_phases). M(q)⁻¹ is the smoothly regularized inverse of
!>        regularized_metric_inverse; for the RPA derivatives its eigenvectors and eigenvalues,
!>        Uᴴ V(q) U and the neutralisation vectors of q = 0 are kept.
!> The head of W in the mesh cell around the Γ-point is corrected separately from these
!> operators. M(q) and V(q) in the reference
!> RI basis are formed for batches of the q points of each rank that fit into the free memory.
!> \param bs_env q mesh of χ, ε and W, RI basis, RI metric, regularization of M and para_env
!> \param qs_env cell, atoms and basis sets for the two-centre integrals of M and V
!> \param gwkp_env K(q) and the neutralisation vectors for the q points owned by this rank
! **************************************************************************************************
   SUBROUTINE compute_metric_coulomb_factor(bs_env, qs_env, gwkp_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(gwkp_type), INTENT(INOUT)                     :: gwkp_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_metric_coulomb_factor'

      COMPLEX(KIND=dp), ALLOCATABLE :: bloch_phases(:, :), charge(:), charge_hat(:), M_inv(:, :), &
         M_metric(:, :), M_ref(:, :, :), M_zero(:, :), U_Pp(:, :), V_ref(:, :, :), V_sqrt(:, :), &
         X0(:, :), X_coef(:, :)
      INTEGER                                            :: first_local, handle, i_batch_q, i_w, &
                                                            ikp, ilocal, n_batch_local, n_q_batch, &
                                                            n_ref, n_RI, nkp, nkp_local, &
                                                            nkp_local_max
      INTEGER, ALLOCATABLE                               :: metric_cells(:, :), q_slot_batch(:), &
                                                            ri_function_atom(:)
      REAL(KIND=dp)                                      :: available_GB, charge_norm, q_bytes, &
                                                            values_R_bytes
      REAL(KIND=dp), ALLOCATABLE                         :: local_q(:, :)
      TYPE(cp_fm_type), ALLOCATABLE                      :: fm_metric(:)

      CALL timeset(routineN, handle)

      n_RI = bs_env%n_RI
      n_ref = n_RI
      IF (bs_env%auto_ri%enabled) n_ref = SUM(bs_env%auto_ri%sizes_ref_RI)
      nkp = bs_env%nkp_scf_desymm
      CPASSERT(bs_env%nkp_chi_eps_W_orig == nkp)
      nkp_local = SIZE(gwkp_env%Z_lP_q, 3)
      ALLOCATE (local_q(3, nkp_local))
      DO ikp = 1, nkp
         IF (MODULO(ikp, bs_env%para_env%num_pe) /= bs_env%para_env%mepos) CYCLE
         ilocal = gwkp_env%q_slot(ikp)
         IF (ilocal > 0) local_q(:, ilocal) = bs_env%kpoints_chi_eps_W%xkp(:, ikp)
      END DO
      CALL ri_function_bloch_phases(qs_env, bs_env, local_q, bloch_phases, ri_function_atom)
      ! Filled with zeros, so that the free memory read below already excludes K(q).
      ALLOCATE (gwkp_env%metric_coulomb_factor(n_RI, n_RI, nkp_local), SOURCE=z_zero)
      IF (gwkp_env%rpa_derivative) THEN
         ALLOCATE (gwkp_env%metric_vectors(n_RI, n_RI, nkp_local), &
                   gwkp_env%metric_eigenvalues(n_RI, nkp_local), &
                   gwkp_env%coulomb_q(n_RI, n_RI, nkp_local))
      END IF
      ALLOCATE (M_inv(n_RI, n_RI), M_metric(n_RI, n_RI), V_sqrt(n_RI, n_RI))
      CALL build_ri_2c_lattice(fm_metric, metric_cells, bs_env%ri_metric, &
                               0.0_dp, bs_env, qs_env, reference_basis=bs_env%auto_ri%enabled)
      ALLOCATE (M_zero(n_ref, n_ref), charge(n_ref), charge_hat(n_RI))
      CALL ri_2c_lattice_to_kp(fm_metric, metric_cells, [0.0_dp, 0.0_dp, 0.0_dp], M_zero)
      CALL gamma_auxiliary_charges(qs_env, charge)
      IF (bs_env%auto_ri%enabled) CALL assemble_AA_contraction(bs_env, U_Pp)
      IF (bs_env%auto_ri%enabled) THEN
         M_inv(:, :) = MATMUL(CONJG(TRANSPOSE(U_Pp)), MATMUL(M_zero, U_Pp))
         charge_hat(:) = MATMUL(CONJG(TRANSPOSE(U_Pp)), charge)
      ELSE
         M_inv(:, :) = M_zero
         charge_hat(:) = charge
      END IF
      DEALLOCATE (M_zero, charge)
      charge_norm = SQRT(REAL(DOT_PRODUCT(charge_hat, charge_hat), dp))
      charge_hat(:) = charge_hat/charge_norm
      M_metric(:, :) = M_inv
      IF (gwkp_env%rpa_derivative) THEN
         ALLOCATE (gwkp_env%metric_zero_vectors(n_RI, n_RI), gwkp_env%metric_zero_eigenvalues(n_RI))
         CALL regularized_metric_inverse(M_metric, bs_env%regularization_RI, M_inv, &
                                         gwkp_env%metric_zero_vectors, &
                                         gwkp_env%metric_zero_eigenvalues)
      ELSE
         CALL regularized_metric_inverse(M_metric, bs_env%regularization_RI, M_inv)
      END IF
      ! The pair densities enter χ as Z^H ρ = M d. Neutralise the fitted coefficients d, which are
      ! continuous in q: X0 = Σ (Z(0)^H ρ) m* becomes M(0)^-1 X0 = Σ d m*, and M(q) M(0)^-1 X0 at q.
      ! Carrying X0 itself to q would let M(q)^-1 amplify its O(q) mismatch in ill-conditioned metrics.
      CALL compute_charge_leak_q0(bs_env, gwkp_env, MATMUL(M_inv, charge_hat), 1.0_dp/charge_norm, &
                                  X0)
      ALLOCATE (X_coef(n_RI, SIZE(X0, 2)))
      X_coef(:, :) = MATMUL(M_inv, X0)
      IF (gwkp_env%rpa_derivative) THEN
         ALLOCATE (gwkp_env%leak_charge_coefficients, SOURCE=MATMUL(M_inv, charge_hat))
         ALLOCATE (gwkp_env%leak_charge_direction, SOURCE=charge_hat)
         ALLOCATE (gwkp_env%leak_x_zero, SOURCE=X0)
         ALLOCATE (gwkp_env%leak_x_coefficients, SOURCE=X_coef)
      END IF
      DEALLOCATE (X0)
      ALLOCATE (gwkp_env%leak_e(n_RI, nkp_local), SOURCE=z_zero)
      ALLOCATE (gwkp_env%leak_x(n_RI, SIZE(X_coef, 2), nkp_local), SOURCE=z_zero)
      ! Per q point of a batch: M(q) and V(q) in the reference basis and the send and receive buffers of
      ! ri_2c_lattice_to_owned_q, 4 n_ref² complex numbers; besides, the copy of the local lattice blocks,
      ! V^1/2, the two MATMUL temporaries (n_ref x n_RI) and the eigenvectors and work of local_complex_power.
      CALL mp_mem_avail_per_rank_GB(bs_env%para_env, available_GB)
      q_bytes = 4.0_dp*complex_bytes*REAL(n_ref, dp)**2
      values_R_bytes = real_bytes*REAL(n_ref, dp)**2*REAL(SIZE(fm_metric), dp)/REAL(bs_env%para_env%num_pe, dp) + &
                       complex_bytes*(2.0_dp*REAL(n_ref, dp)*REAL(n_RI, dp) + 4.0_dp*REAL(n_RI, dp)**2)
      nkp_local_max = nkp_local
      CALL bs_env%para_env%max(nkp_local_max)
      n_q_batch = MAX(1, MIN(nkp_local_max, INT(MAX(0.0_dp, budget_after_reserve(available_GB) - values_R_bytes)/q_bytes)))
      CALL bs_env%para_env%min(n_q_batch)
      IF (bs_env%unit_nr > 0 .AND. n_q_batch < nkp_local_max) WRITE (bs_env%unit_nr, '(T2,A,T71,I10)') &
         'GW K(q): batches of q points', (nkp_local_max + n_q_batch - 1)/n_q_batch
      ALLOCATE (q_slot_batch(nkp))
      DO first_local = 1, nkp_local_max, n_q_batch
         ! The q points of each rank with local slots first_local, ..., first_local + n_q_batch - 1
         q_slot_batch(:) = MERGE(gwkp_env%q_slot - first_local + 1, 0, &
                                 gwkp_env%q_slot >= first_local .AND. gwkp_env%q_slot < first_local + n_q_batch)
         n_batch_local = MAX(0, MIN(n_q_batch, nkp_local - first_local + 1))
         ALLOCATE (M_ref(n_ref, n_ref, n_batch_local), V_ref(n_ref, n_ref, n_batch_local))
         CALL ri_2c_lattice_to_owned_q(fm_metric, metric_cells, &
                                       bs_env%kpoints_chi_eps_W%xkp(1:3, 1:nkp), &
                                       bs_env%kpoints_chi_eps_W%nkp_grid, q_slot_batch, M_ref, &
                                       bs_env%kpoints_chi_eps_W%rskp_transform)
         ! The erfc(ω r)/r metric is the real-space Ewald part of the Coulomb matrix. At q = 0 of an
         ! odd mesh the reciprocal part drops the singular G = 0 term, which the Γ-point correction integrates.
         V_ref(:, :, :) = M_ref
         CALL add_ewald_reciprocal(V_ref, qs_env, local_q(:, first_local:first_local + n_batch_local - 1), &
                                   'RI_AUX', bs_env%ri_metric%omega)
         DO i_batch_q = 1, n_batch_local
            ilocal = first_local + i_batch_q - 1
            IF (bs_env%auto_ri%enabled) THEN
               M_inv(:, :) = MATMUL(CONJG(TRANSPOSE(U_Pp)), MATMUL(M_ref(:, :, i_batch_q), U_Pp))
               V_sqrt(:, :) = MATMUL(CONJG(TRANSPOSE(U_Pp)), MATMUL(V_ref(:, :, i_batch_q), U_Pp))
            ELSE
               M_inv(:, :) = M_ref(:, :, i_batch_q)
               V_sqrt(:, :) = V_ref(:, :, i_batch_q)
            END IF
            gwkp_env%leak_e(:, ilocal) = MATMUL(M_inv, bloch_phases(:, ilocal)*charge_hat)
            DO i_w = 1, SIZE(X_coef, 2)
               gwkp_env%leak_x(:, i_w, ilocal) = MATMUL(M_inv, bloch_phases(:, ilocal)*X_coef(:, i_w))
            END DO
            M_metric(:, :) = M_inv
            IF (gwkp_env%rpa_derivative) THEN
               ASSOCIATE (U => gwkp_env%metric_vectors(:, :, ilocal))
                  CALL regularized_metric_inverse(M_metric, bs_env%regularization_RI, M_inv, U, &
                                                  gwkp_env%metric_eigenvalues(:, ilocal))
                  CALL transform_with_vectors(U, .TRUE., V_sqrt, gwkp_env%coulomb_q(:, :, ilocal))
               END ASSOCIATE
            ELSE
               CALL regularized_metric_inverse(M_metric, bs_env%regularization_RI, M_inv)
            END IF
            CALL local_complex_power(V_sqrt, 0.5_dp, 0.0_dp)
            gwkp_env%metric_coulomb_factor(:, :, ilocal) = MATMUL(M_inv, V_sqrt)
         END DO
         DEALLOCATE (M_ref, V_ref)
      END DO
      CALL cp_fm_release(fm_metric)
      DEALLOCATE (metric_cells, q_slot_batch)
      IF (gwkp_env%rpa_derivative) THEN
         CALL MOVE_ALLOC(bloch_phases, gwkp_env%leak_bloch_phases)
         CALL MOVE_ALLOC(ri_function_atom, gwkp_env%ri_function_atom)
         ALLOCATE (gwkp_env%leak_bloch_phase_gradient(3, bs_env%n_atom), SOURCE=0.0_dp)
      ELSE
         DEALLOCATE (bloch_phases, ri_function_atom)
      END IF
      DEALLOCATE (M_inv, M_metric, V_sqrt, charge_hat, X_coef)
      IF (ALLOCATED(U_Pp)) DEALLOCATE (U_Pp)

      CALL timestop(handle)

   END SUBROUTINE compute_metric_coulomb_factor

! **************************************************************************************************
!> \brief Spurious charge of the fitted q = 0 pair densities. The RI fit gives the pair density
!>        ρ_nm = ψ_nk* ψ_mk the charge (in units of |c|)
!>
!>          m_nm(k) = Σ_l g_l* ψ_nk(r_l)* ψ_mk(r_l),   g = Z(0) v0,  v0 = M(0)⁻¹ c/|c|,
!>
!>        whose exact value is δ_nm t, t = 1/|c|. Summed with the time dependence and the
!>        cosine transform of compute_chi over all pairs, |m|² gives L0(iω) = v0ᴴ χ(q=0,iω) v0
!>        and the overlap with the fitted pair densities X0(iω) = χ(q=0,iω) v0, both in the
!>        projection space Z(0)ᴴ ρ. On meshes that contain q = 0 they are taken from χ_PQ(q=0,iω)
!>        itself, so that E_c depends on the orbitals only through χ_PQ(q,iω), as the RPA
!>        derivatives require; otherwise (even k meshes) they are summed over the orbitals with
!>        chi_zero_times_grid_vectors.
!>
!>        At finite temperature, χ(q=0) also contains the terms n = m, ψ_nk(r) ψ*_nk(r), of every
!>        partially occupied state, with the weight f_nk (1 - f_nk) at every time point, i.e.
!>        f_nk (1 - f_nk) S_j at frequency point j, S_j = Σ_t c_jt the sum of the cosine weights.
!>        The exact charge t of these terms is physical; only the fit error m_nn - t of their
!>        charge is removed:
!>
!>          X0_j ← X0_j - t S_j Ŷ,   L0_j ← L0_j - 2 t S_j Re(v0ᴴ Ŷ) + t² S_j N,   Ŷ = Z(0)ᴴ ρ,
!>
!>        with
!>
!>          ρ_l = (s/N_k) Σ_kn f_nk (1 - f_nk) |ψ_nk(r_l)|²,   N = (s/N_k) Σ_kn f_nk (1 - f_nk).
!>
!> \param bs_env q mesh of χ, imaginary-time grid with the cosine weights, number of RI functions,
!>        para_env that owns the q points
!> \param gwkp_env χ_PQ(q,iω) of the owned q points or Z_lP(q=0) and ψ_nk(r_l) of the SCF
!>        mesh; leak_l0 = L0(iω) is set here, and for the RPA derivatives at finite temperature
!>        ρ and t
!> \param v0 M(0)⁻¹ c/|c|
!> \param exact_pair_charge t = 1/|c|, the exact charge of |ψ_nk|² in units of |c|
!> \param X0 X0(iω), indexed (RI function, frequency point)
! **************************************************************************************************
   SUBROUTINE compute_charge_leak_q0(bs_env, gwkp_env, v0, exact_pair_charge, X0)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(INOUT)                     :: gwkp_env
      COMPLEX(KIND=dp), INTENT(IN)                       :: v0(:)
      REAL(KIND=dp), INTENT(IN)                          :: exact_pair_charge
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: X0(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_charge_leak_q0'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: chi(:, :), g0(:, :, :), T_tau(:, :, :), &
                                                            X_tau(:, :), Y_fit(:)
      INTEGER                                            :: handle, iq_zero, j_t, j_w, n_t
      REAL(KIND=dp)                                      :: sum_f_one_minus_f
      REAL(KIND=dp), ALLOCATABLE                         :: cosine_weight_sum(:), &
                                                            density_f_one_minus_f(:), L_tau(:)

      CALL timeset(routineN, handle)

      n_t = bs_env%num_time_freq_points
      ALLOCATE (X0(bs_env%n_RI, n_t), SOURCE=z_zero)
      ALLOCATE (gwkp_env%leak_l0(n_t), SOURCE=0.0_dp)
      iq_zero = zero_q_index(bs_env)
      IF (iq_zero > 0) THEN
         ! X0(iω) = χ_PQ(q=0,iω) v0 and L0(iω) = v0ᴴ X0(iω) on the owner of q = 0
         IF (MODULO(iq_zero, bs_env%para_env%num_pe) == bs_env%para_env%mepos) THEN
            ALLOCATE (chi(bs_env%n_RI, bs_env%n_RI))
            DO j_w = 1, n_t
               ASSOCIATE (chi_q0 => gwkp_env%chi_q_frequency(gwkp_env%q_slot(iq_zero))% &
                          values(:, :, j_w))
                  CALL hermitian_columns_from_real(chi_q0, 1, bs_env%n_RI, chi)
               END ASSOCIATE
               X0(:, j_w) = MATMUL(chi, v0)
               gwkp_env%leak_l0(j_w) = REAL(DOT_PRODUCT(v0, X0(:, j_w)), dp)
            END DO
            DEALLOCATE (chi)
         END IF
         CALL bs_env%para_env%sum(X0)
         CALL bs_env%para_env%sum(gwkp_env%leak_l0)
      ELSE
         ! T(iτ) = χ(q=0,iτ) g on the grid, X(iτ) = Z(0)ᴴ T(iτ), L(iτ) = gᴴ T(iτ), then the cosine
         ! transform to iω
         ALLOCATE (g0(bs_env%ri_rs%n_grid_points, 1, 1), X_tau(bs_env%n_RI, n_t), L_tau(n_t))
         g0(:, 1, 1) = MATMUL(gwkp_env%Z_lP_zero(:, 2:, 1), v0)
         CALL chi_zero_times_grid_vectors(bs_env, gwkp_env, g0, T_tau)
         CALL ZGEMM("C", "N", bs_env%n_RI, n_t, bs_env%ri_rs%n_grid_points, z_one, &
                    gwkp_env%Z_lP_zero(:, 2:, 1), bs_env%ri_rs%n_grid_points, T_tau(:, 1, :), &
                    bs_env%ri_rs%n_grid_points, z_zero, X_tau, bs_env%n_RI)
         DO j_t = 1, n_t
            L_tau(j_t) = REAL(DOT_PRODUCT(g0(:, 1, 1), T_tau(:, 1, j_t)), dp)
         END DO
         X0(:, :) = MATMUL(X_tau, TRANSPOSE(bs_env%time_frequency_grid%cosine_time_to_frequency))
         gwkp_env%leak_l0(:) = MATMUL(bs_env%time_frequency_grid%cosine_time_to_frequency, L_tau)
         DEALLOCATE (g0, L_tau, T_tau, X_tau)
      END IF
      IF (bs_env%temperature == finite_temperature) THEN
         CALL density_f_one_minus_f_on_grid(bs_env, gwkp_env, density_f_one_minus_f, &
                                            sum_f_one_minus_f)
         ALLOCATE (Y_fit(bs_env%n_RI))
         Y_fit(:) = MATMUL(CONJG(TRANSPOSE(gwkp_env%Z_lP_zero(:, 2:, 1))), &
                           CMPLX(density_f_one_minus_f, 0.0_dp, dp))
         ! S_j = Σ_t c_jt
         ALLOCATE (cosine_weight_sum(n_t))
         cosine_weight_sum(:) = SUM(bs_env%time_frequency_grid%cosine_time_to_frequency, DIM=2)
         DO j_w = 1, n_t
            X0(:, j_w) = X0(:, j_w) - exact_pair_charge*cosine_weight_sum(j_w)*Y_fit
            gwkp_env%leak_l0(j_w) = gwkp_env%leak_l0(j_w) + &
                                    cosine_weight_sum(j_w)*exact_pair_charge* &
                                    (exact_pair_charge*sum_f_one_minus_f - &
                                     2.0_dp*REAL(DOT_PRODUCT(v0, Y_fit), dp))
         END DO
         IF (gwkp_env%rpa_derivative) THEN
            CALL MOVE_ALLOC(density_f_one_minus_f, gwkp_env%density_f_one_minus_f)
            gwkp_env%exact_pair_charge = exact_pair_charge
         ELSE
            DEALLOCATE (density_f_one_minus_f)
         END IF
         DEALLOCATE (cosine_weight_sum, Y_fit)
      END IF

      CALL timestop(handle)

   END SUBROUTINE compute_charge_leak_q0

! **************************************************************************************************
!> \brief Terms n = m of χ(q=0) at finite temperature on the RI-RS grid,
!>
!>          ρ_l = (s/N_k) Σ_σ Σ_kn f_nk (1 - f_nk) |ψ_nk(r_l)|²,
!>
!>          N = (s/N_k) Σ_σ Σ_kn f_nk (1 - f_nk).
!>
!> \param bs_env SCF mesh, Fermi level, k_B T, spin degeneracy s and para_env that owns the
!>        k points
!> \param gwkp_env ψ_nk(r_l) and ε_nk of the SCF mesh k points owned by this rank, MOD(k-1,P)
!> \param density ρ_l, summed over all ranks
!> \param sum_f_one_minus_f N
! **************************************************************************************************
   SUBROUTINE density_f_one_minus_f_on_grid(bs_env, gwkp_env, density, sum_f_one_minus_f)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(IN)                        :: gwkp_env
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: density(:)
      REAL(KIND=dp), INTENT(OUT)                         :: sum_f_one_minus_f

      INTEGER                                            :: ikp, ikp_local, ispin, n
      REAL(KIND=dp)                                      :: derivative, weight

      ALLOCATE (density(bs_env%ri_rs%n_grid_points), SOURCE=0.0_dp)
      sum_f_one_minus_f = 0.0_dp
      DO ispin = 1, bs_env%n_spin
         DO ikp = bs_env%para_env%mepos + 1, bs_env%nkp_scf_desymm, bs_env%para_env%num_pe
            ikp_local = (ikp - 1)/bs_env%para_env%num_pe + 1
            DO n = 1, bs_env%n_ao
               CALL f_one_minus_f_and_derivative(gwkp_env%eigenvalues_G(n, ikp, ispin) - &
                                                 bs_env%e_fermi(ispin), bs_env%kT, weight, &
                                                 derivative)
               IF (weight == 0.0_dp) CYCLE
               density(:) = density + weight*ABS(gwkp_env%psi_lm_k(:, n, ikp_local, ispin))**2
               sum_f_one_minus_f = sum_f_one_minus_f + weight
            END DO
         END DO
      END DO
      CALL bs_env%para_env%sum(density)
      CALL bs_env%para_env%sum(sum_f_one_minus_f)
      density(:) = bs_env%spin_degeneracy/REAL(bs_env%nkp_scf_desymm, dp)*density
      sum_f_one_minus_f = bs_env%spin_degeneracy/REAL(bs_env%nkp_scf_desymm, dp)*sum_f_one_minus_f

   END SUBROUTINE density_f_one_minus_f_on_grid

! **************************************************************************************************
!> \brief Weight w = f (1 - f) of a term n = m of χ(q=0) at finite temperature and its
!>        derivative with respect to the orbital energy at fixed μ,
!>
!>          dw/dε = f' (1 - 2f),   f' = -f (1 - f)/k_BT.
!>
!> \param energy ε - μ
!> \param kT k_B T
!> \param weight w
!> \param derivative dw/dε
! **************************************************************************************************
   ELEMENTAL SUBROUTINE f_one_minus_f_and_derivative(energy, kT, weight, derivative)
      REAL(KIND=dp), INTENT(IN)                          :: energy, kT
      REAL(KIND=dp), INTENT(OUT)                         :: weight, derivative

      REAL(KIND=dp)                                      :: occupation

      occupation = orbital_occupation(energy, kT, finite_temperature)
      weight = occupation*orbital_occupation(-energy, kT, finite_temperature)
      derivative = -weight*(1.0_dp - 2.0_dp*occupation)/kT

   END SUBROUTINE f_one_minus_f_and_derivative

! **************************************************************************************************
!> \brief products(:, v, t) = χ(q=0,iτ_t) vectors(:, v, t) on the RI-RS grid, with
!>        χ_ll'(q=0,iτ) = (s/N_k) Σ_k Σ_ia ψ_ik(r_l) ψ_ak(r_l)* ψ_ik(r_l')* ψ_ak(r_l')
!>                        f_ik(τ) f_ak(τ),
!>        the q = 0 term of χ_ll'(R,iτ) = s G^occ_ll'(R,iτ) G^emp_ll'(R,iτ) of compute_chi with the
!>        factors f_nk(τ) = exp(-2h_nk) of build_green_pairs; at finite temperature i and a run over
!>        the occupied and empty band ranges, including the pairs i = a, as in χ_PQ(q=0).
!> \param bs_env SCF mesh, Fermi level, imaginary-time grid, spin degeneracy s and para_env that
!>        owns the k points
!> \param gwkp_env ψ_nk(r_l) of the SCF mesh k points owned by this rank, MOD(k-1,P)
!> \param vectors indexed (grid point l, vector, time point); with one time point the same vectors
!>        are used at all time points
!> \param products summed over all ranks, indexed (grid point l, vector, time point)
! **************************************************************************************************
   SUBROUTINE chi_zero_times_grid_vectors(bs_env, gwkp_env, vectors, products)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(IN)                        :: gwkp_env
      COMPLEX(KIND=dp), INTENT(IN)                       :: vectors(:, :, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: products(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'chi_zero_times_grid_vectors'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: pair_amplitude(:, :), psi_vector(:, :), &
                                                            virtual_sum(:, :)
      INTEGER                                            :: a, first_vir, handle, i, ikp, ikp_local, &
                                                            ispin, n, n_ao, n_grid, n_occ, n_t, &
                                                            n_t_vectors, n_vectors, n_vir, t, v
      REAL(KIND=dp)                                      :: tau, tau_E
      REAL(KIND=dp), ALLOCATABLE                         :: occupied_factor(:), virtual_factor(:)

      CALL timeset(routineN, handle)

      n_grid = bs_env%ri_rs%n_grid_points
      n_vectors = SIZE(vectors, 2)
      n_t_vectors = SIZE(vectors, 3)
      n_t = bs_env%num_time_freq_points
      n_ao = bs_env%n_ao
      ALLOCATE (products(n_grid, n_vectors, n_t), SOURCE=z_zero)
      ALLOCATE (occupied_factor(n_ao), virtual_factor(n_ao))
      DO ispin = 1, bs_env%n_spin
         CALL occupied_and_empty_band_range(bs_env, gwkp_env%eigenvalues_G(:, :, ispin), ispin, n_occ, first_vir)
         n_vir = n_ao - first_vir + 1
         IF (n_occ == 0 .OR. n_vir == 0) CYCLE
         ALLOCATE (pair_amplitude(n_occ, n_vir), psi_vector(n_grid, n_occ), &
                   virtual_sum(n_grid, n_occ))
         DO ikp = bs_env%para_env%mepos + 1, bs_env%nkp_scf_desymm, bs_env%para_env%num_pe
            ikp_local = (ikp - 1)/bs_env%para_env%num_pe + 1
            ASSOCIATE (psi_occ => gwkp_env%psi_lm_k(:, 1:n_occ, ikp_local, ispin))
               DO t = 1, n_t
                  tau = bs_env%time_frequency_grid%imaginary_time(t)
                  occupied_factor(:) = 0.0_dp
                  virtual_factor(:) = 0.0_dp
                  DO n = 1, n_ao
                     tau_E = green_function_half_exponent(bs_env, &
                                                          gwkp_env%eigenvalues_G(n, ikp, ispin) - &
                                                          bs_env%e_fermi(ispin), tau)
                     IF (tau_E < bs_env%stabilize_exp) occupied_factor(n) = EXP(-2.0_dp*tau_E)
                     tau_E = green_function_half_exponent(bs_env, bs_env%e_fermi(ispin) - &
                                                          gwkp_env%eigenvalues_G(n, ikp, ispin), &
                                                          tau)
                     IF (tau_E < bs_env%stabilize_exp) virtual_factor(n) = EXP(-2.0_dp*tau_E)
                  END DO
                  DO v = 1, n_vectors
                     ! Σ_l' ψ_i(r_l')* ψ_a(r_l') vector_l' f_i f_a,
                     ! then Σ_ia ψ_i(r_l) ψ_a(r_l)* of it
                     DO i = 1, n_occ
                        psi_vector(:, i) = CONJG(psi_occ(:, i))*vectors(:, v, MIN(t, n_t_vectors))
                     END DO
                     CALL ZGEMM("T", "N", n_occ, n_vir, n_grid, z_one, psi_vector, n_grid, &
                                gwkp_env%psi_lm_k(:, first_vir:n_ao, ikp_local, ispin), n_grid, &
                                z_zero, pair_amplitude, n_occ)
                     DO a = 1, n_vir
                        pair_amplitude(:, a) = pair_amplitude(:, a)*occupied_factor(1:n_occ)* &
                                               virtual_factor(first_vir + a - 1)
                     END DO
                     ! conjugate of ψ_a(r_l) pair_amplitudeᴴ
                     CALL ZGEMM("N", "C", n_grid, n_occ, n_vir, z_one, &
                                gwkp_env%psi_lm_k(:, first_vir:n_ao, ikp_local, ispin), n_grid, &
                                pair_amplitude, n_occ, z_zero, virtual_sum, n_grid)
                     virtual_sum(:, :) = CONJG(virtual_sum)
                     products(:, v, t) = products(:, v, t) + SUM(psi_occ*virtual_sum, DIM=2)
                  END DO
               END DO
            END ASSOCIATE
         END DO
         DEALLOCATE (pair_amplitude, psi_vector, virtual_sum)
      END DO
      CALL bs_env%para_env%sum(products)
      products(:, :, :) = bs_env%spin_degeneracy/REAL(bs_env%nkp_scf_desymm, dp)*products
      DEALLOCATE (occupied_factor, virtual_factor)

      CALL timestop(handle)

   END SUBROUTINE chi_zero_times_grid_vectors

! **************************************************************************************************
!> \brief transformed = vectors · matrix · vectorsᴴ or, with dagger_first,
!>        transformed = vectorsᴴ · matrix · vectors, with two ZGEMM
!> \param vectors indexed (row, vector)
!> \param dagger_first .TRUE.: vectorsᴴ · matrix · vectors
!> \param matrix square, of the number of vectors (of rows if dagger_first)
!> \param transformed square, of the number of rows (of vectors if dagger_first)
! **************************************************************************************************
   SUBROUTINE transform_with_vectors(vectors, dagger_first, matrix, transformed)
      COMPLEX(KIND=dp), INTENT(IN)                       :: vectors(:, :)
      LOGICAL, INTENT(IN)                                :: dagger_first
      COMPLEX(KIND=dp), INTENT(IN)                       :: matrix(:, :)
      COMPLEX(KIND=dp), INTENT(OUT)                      :: transformed(:, :)

      COMPLEX(KIND=dp), ALLOCATABLE                      :: half(:, :)
      INTEGER                                            :: n_rows, n_vectors

      n_rows = SIZE(vectors, 1)
      n_vectors = SIZE(vectors, 2)
      ALLOCATE (half(n_rows, n_vectors))
      IF (dagger_first) THEN
         CALL ZGEMM("N", "N", n_rows, n_vectors, n_rows, z_one, matrix, n_rows, vectors, n_rows, &
                    z_zero, half, n_rows)
         CALL ZGEMM("C", "N", n_vectors, n_vectors, n_rows, z_one, vectors, n_rows, half, n_rows, &
                    z_zero, transformed, n_vectors)
      ELSE
         CALL ZGEMM("N", "N", n_rows, n_vectors, n_vectors, z_one, vectors, n_rows, matrix, &
                    n_vectors, z_zero, half, n_rows)
         CALL ZGEMM("N", "C", n_rows, n_rows, n_vectors, z_one, half, n_rows, vectors, n_rows, &
                    z_zero, transformed, n_rows)
      END IF
      DEALLOCATE (half)

   END SUBROUTINE transform_with_vectors

! **************************************************************************************************
!> \brief Index of q = 0 in the q mesh of χ, ε and W; 0 if it is not a mesh point (even k meshes).
!> \param bs_env q mesh kpoints_chi_eps_W%xkp(:, 1:nkp_scf_desymm) in fractional coordinates
!> \return index of q = 0 in that mesh, 0 if q = 0 is not a mesh point
! **************************************************************************************************
   PURE FUNCTION zero_q_index(bs_env) RESULT(iq_zero)
      TYPE(post_scf_bandstructure_type), INTENT(IN)      :: bs_env
      INTEGER                                            :: iq_zero

      INTEGER                                            :: ikp

      iq_zero = 0
      DO ikp = 1, bs_env%nkp_scf_desymm
         IF (ALL(ABS(bs_env%kpoints_chi_eps_W%xkp(:, ikp)) < eps_kpoint)) iq_zero = ikp
      END DO

   END FUNCTION zero_q_index

! **************************************************************************************************
!> \brief Contract the occupied density with the bare RI Coulomb operator.
!> \param bs_env Band-structure settings and physical results.
!> \param gwkp_env Periodic GW work data.
! **************************************************************************************************
   SUBROUTINE compute_Sigma_x_from_V(bs_env, gwkp_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(INOUT), TARGET             :: gwkp_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_Sigma_x_from_V'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: G_grid_k(:, :, :), head_cell_factor(:)
      INTEGER                                            :: first_col, handle, i_batch, il, ispin, &
                                                            last_col, n_grid, n_pair_batches
      INTEGER, ALLOCATABLE                               :: full_cells(:, :)
      LOGICAL, ALLOCATABLE                               :: cell_active(:)
      REAL(KIND=dp)                                      :: head_metric_zero
      REAL(KIND=dp), ALLOCATABLE                         :: sigma_band(:, :), Sigma_grid_R(:, :, :), &
                                                            V_grid_R(:, :, :)
      TYPE(gw_pair_fft_work_type)                        :: fft_stencil_work
      TYPE(ri_q_matrix_block_type), ALLOCATABLE          :: coulomb_q(:)

      CALL timeset(routineN, handle)

      ALLOCATE (gwkp_env%sigma_x_bands(bs_env%n_ao, bs_env%nkp_bs_and_DOS, bs_env%n_spin), SOURCE=0.0_dp)
      ALLOCATE (sigma_band(bs_env%n_ao, bs_env%nkp_bs_and_DOS))
      n_grid = bs_env%ri_rs%n_grid_points
      IF (SIZE(gwkp_env%Z_lP_zero, 2) /= bs_env%n_RI + 1 .OR. SIZE(gwkp_env%Z_lP_zero, 3) /= 1) THEN
         CPABORT("Periodic RI-RS GW requires the direct Gamma auxiliary fit")
      END IF
      CPASSERT(SIZE(gwkp_env%Z_lP_q, 2) == bs_env%n_RI)
      CPASSERT(ALLOCATED(gwkp_env%metric_coulomb_factor))
      CALL build_full_cell_grid(bs_env, full_cells)
      CALL singular_head_cell_factors(bs_env, full_cells, head_cell_factor)
      head_metric_zero = ri_metric_head_zero(bs_env)
      head_cell_factor = (MERGE(twopi, fourpi, ALL(bs_env%periodic == [1, 1, 0]))/head_metric_zero**2)*head_cell_factor
      CALL coulomb_factor_to_interaction(gwkp_env%metric_coulomb_factor, coulomb_q)
      DEALLOCATE (gwkp_env%metric_coulomb_factor)
      ALLOCATE (cell_active(SIZE(full_cells, 2)), SOURCE=.TRUE.)
      ! Same grid-pair distribution as Σc with q owners MOD(q,P), one batch of grid columns at a time.
      n_pair_batches = self_energy_pair_batches(bs_env, gwkp_env, bs_env%para_env, 'Σˣ')
      last_col = 0
      DO i_batch = 1, n_pair_batches
         first_col = last_col + 1
         CALL grid_pair_indices(INT(INT(n_grid, int_8)*(n_grid + 1)/2*i_batch/n_pair_batches), il, last_col)
         CALL prepare_pair_fft(bs_env, full_cells, first_col, last_col, bs_env%para_env, &
                               fft_stencil_work, .FALSE., q_partner=gwkp_env%q_partner)
         ALLOCATE (G_grid_k(fft_stencil_work%n_pairs, 1, bs_env%nkp_scf_desymm))
         ALLOCATE (V_grid_R(fft_stencil_work%n_pairs, 1, SIZE(full_cells, 2)))
         ALLOCATE (Sigma_grid_R, MOLD=V_grid_R)
         CALL project_auxiliary_q_to_fft_pairs(n_grid, bs_env%n_RI, gwkp_env%Z_lP_q, coulomb_q, 1, bs_env%para_env, &
                                               fft_stencil_work, G_grid_k)
         CALL q_mesh_and_gamma_shell_average(bs_env, values_q=G_grid_k, q_order=fft_stencil_work%input_to_native, &
                                             pair_displacement=fft_stencil_work%displacement)
         CALL k_to_grid_pairs(G_grid_k, fft_stencil_work, values_R=V_grid_R)
         CALL add_gamma_corr_pairs(bs_env, full_cells, head_cell_factor, &
                                   gwkp_env%Z_lP_zero(:, 1, 1), fft_stencil_work%first_pair, V_grid_R)
         DO ispin = 1, bs_env%n_spin
            CALL build_green_pairs(bs_env, gwkp_env%band_orbitals(:, :, :, ispin), bs_env%para_env, &
                                   0.0_dp, ispin, .TRUE., fft_stencil_work, G_grid_k)
            CALL k_to_grid_pairs(G_grid_k, fft_stencil_work, values_R=Sigma_grid_R, multiply_R=V_grid_R, &
                                 product_scale=-1.0_dp)
            CALL execute_pair_fft(fft_stencil_work, G_grid_k, cell_active, &
                                  'GW self-energy (K2R extraction feeds R2K input)', Sigma_grid_R)
            CALL self_energy_pairs_to_Bloch(bs_env, G_grid_k, Sigma_grid_R, bs_env%para_env, &
                                            fft_stencil_work, gwkp_env%sigma_projection, gwkp_env%band_orbitals, &
                                            ispin, sigma_band, .FALSE.)
            gwkp_env%sigma_x_bands(:, :, ispin) = gwkp_env%sigma_x_bands(:, :, ispin) + sigma_band
         END DO
         DEALLOCATE (G_grid_k, V_grid_R, Sigma_grid_R)
         CALL release_pair_fft(fft_stencil_work)
      END DO

      DEALLOCATE (coulomb_q, full_cells, cell_active, head_cell_factor, sigma_band)

      CALL timestop(handle)

   END SUBROUTINE compute_Sigma_x_from_V

! **************************************************************************************************
!> \brief Exact exchange energy with RI-RS from the real-space grid pairs, the self-energy product
!>        of compute_Sigma_x_from_V contracted with the occupied density matrix,
!>        E^EXX = -s/2 Σ_σ Σ_R Σ_ll' V_ll'(R) D^σ_ll'(R)², s the spin degeneracy,
!>        plus the q → 0 limit of the Coulomb singularity (exchange_energy_singular_correction),
!>        which is missing in V(q = 0) (no G = 0 term). In runs with forces or stress the sum over
!>        the grid pairs is taken from compute_chi_z_adjoint, which has computed it for dE^EXX/dZ.
!> \param bs_env Band-structure settings, orbitals, and RI-RS work data.
!> \param gwkp_env RI-RS coefficients and the metric-Coulomb factor of compute_W0
!> \param e_exx exact exchange energy per unit cell
! **************************************************************************************************
   SUBROUTINE compute_exchange_energy_ri_rs(bs_env, gwkp_env, e_exx)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(INOUT), TARGET             :: gwkp_env
      REAL(KIND=dp), INTENT(OUT)                         :: e_exx

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_exchange_energy_ri_rs'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: D_k(:, :, :), V_q(:, :, :)
      INTEGER                                            :: first_in_batch, first_pair, handle, &
                                                            i_batch, i_cell, i_pair, il, ilp, &
                                                            ispin, last_in_batch, n_grid, &
                                                            n_pairs_local
      INTEGER, ALLOCATABLE                               :: full_cells(:, :)
      REAL(KIND=dp), ALLOCATABLE                         :: D_R(:, :, :), pair_weight(:), &
                                                            V_R(:, :, :)
      TYPE(gw_pair_fft_work_type)                        :: fft_stencil_work
      TYPE(ri_q_matrix_block_type), ALLOCATABLE          :: coulomb_q(:)

      CALL timeset(routineN, handle)

      IF (gwkp_env%rpa_derivative) THEN
         ! runs with forces or stress: E^EXX = (1/N_k) Σ_q Tr[K(q) Φ_PQ(q)] with the Φ_PQ(q) of
         ! compute_chi_z_adjoint
         e_exx = gwkp_env%e_exx_from_exchange_adjoint
         IF (bs_env%unit_nr > 0) WRITE (bs_env%unit_nr, '(T2,A,T55,F26.10)') &
            'RI-RS-RPA| E^EXX without q -> 0 correction:', e_exx
         e_exx = e_exx + exchange_energy_singular_correction(bs_env)
         CALL timestop(handle)
         RETURN
      END IF

      CALL collect_band_bloch_orbitals(bs_env, gwkp_env%band_orbitals)

      n_grid = bs_env%ri_rs%n_grid_points
      CPASSERT(ALLOCATED(gwkp_env%metric_coulomb_factor))

      ! V_ll'(q) = (ZK)(ZK)† as in compute_Sigma_x_from_V
      CALL build_full_cell_grid(bs_env, full_cells)
      CALL prepare_pair_fft(bs_env, full_cells, 1, n_grid, bs_env%para_env, &
                            fft_stencil_work, .FALSE., q_partner=gwkp_env%q_partner)
      first_pair = fft_stencil_work%first_pair
      n_pairs_local = fft_stencil_work%n_pairs
      ALLOCATE (V_q(n_pairs_local, 1, bs_env%nkp_scf_desymm), D_k(n_pairs_local, 1, bs_env%nkp_scf_desymm))
      CALL coulomb_factor_to_interaction(gwkp_env%metric_coulomb_factor, coulomb_q)
      DEALLOCATE (gwkp_env%metric_coulomb_factor)
      CALL project_auxiliary_q_to_fft_pairs(n_grid, bs_env%n_RI, gwkp_env%Z_lP_q, coulomb_q, 1, bs_env%para_env, &
                                            fft_stencil_work, V_q)
      DEALLOCATE (coulomb_q)
      ALLOCATE (V_R(n_pairs_local, 1, SIZE(full_cells, 2)), D_R(n_pairs_local, 1, SIZE(full_cells, 2)))
      CALL k_to_grid_pairs(V_q, fft_stencil_work, values_R=V_R)
      DEALLOCATE (V_q)

      ! an unordered pair l < l' stands for (l,l') and (l',l)
      ALLOCATE (pair_weight(n_pairs_local))
      DO i_pair = 1, n_pairs_local
         CALL grid_pair_indices(first_pair + i_pair - 1, il, ilp)
         pair_weight(i_pair) = MERGE(1.0_dp, 2.0_dp, il == ilp)
      END DO

      e_exx = 0.0_dp
      DO ispin = 1, bs_env%n_spin
         CALL build_green_pairs(bs_env, gwkp_env%band_orbitals(:, :, :, ispin), bs_env%para_env, &
                                0.0_dp, ispin, .TRUE., fft_stencil_work, D_k)
         CALL k_to_grid_pairs(D_k, fft_stencil_work, values_R=D_R)
         ! The cells R are centred at the lattice vector nearest to r_l - r_l'. On a k mesh without
         ! the Γ-point (N k-points along a_i), V_ll'(R) changes sign from R to R + N a_i while
         ! D_ll'(R)² does not: the stencil weight carries this sign and removes the cells at
         ! distance N/2 from the centre, where the terms of R and -R cancel.
         DO i_batch = 1, SIZE(fft_stencil_work%batches)
            first_in_batch = (i_batch - 1)*fft_stencil_work%width + 1
            last_in_batch = first_in_batch + SIZE(fft_stencil_work%batches(i_batch)%weight, 1) - 1
            DO i_cell = 1, SIZE(full_cells, 2)
               e_exx = e_exx - 0.5_dp*bs_env%spin_degeneracy/REAL(grid_pair_stencil_denominator, dp)* &
                       SUM(pair_weight(first_in_batch:last_in_batch)* &
                           REAL(fft_stencil_work%batches(i_batch)%weight(:, i_cell), dp)* &
                           V_R(first_in_batch:last_in_batch, 1, i_cell)* &
                           D_R(first_in_batch:last_in_batch, 1, i_cell)**2)
            END DO
         END DO
      END DO
      CALL bs_env%para_env%sum(e_exx)
      CALL release_pair_fft(fft_stencil_work)

      DEALLOCATE (full_cells, D_k, D_R, V_R, pair_weight)

      IF (bs_env%unit_nr > 0) WRITE (bs_env%unit_nr, '(T2,A,T55,F26.10)') &
         'RI-RS-RPA| E^EXX without q -> 0 correction:', e_exx
      e_exx = e_exx + exchange_energy_singular_correction(bs_env)

      CALL timestop(handle)

   END SUBROUTINE compute_exchange_energy_ri_rs

! **************************************************************************************************
!> \brief q → 0 correction of the exchange energy for the Coulomb singularity with the periodic
!>        auxiliary function F(q) = Σ_G exp(-α|q+G|²)/|q+G|² of Gygi and Baldereschi,
!>        Phys. Rev. B 34, 4405 (1986). The exchange integrand is a/q² + O(q⁰) with the exact
!>        a = -2π N_e/Ω (N_e electrons per cell, cell volume Ω). The q-mesh sum misses
!>        a [⟨F⟩_BZ - 1/N_q Σ_{q≠0} F(q)] and, if q = 0 is on the mesh, a [α - Σ_{G≠0} F_G(0)]/N_q,
!>        the finite limit of a F(q) - a/q² at q = 0. ⟨F⟩_BZ = 2π^{3/2}/(√α V_BZ).
!>        Not included: the direction-dependent q⁰ term at q = 0 of Γ-centred (odd) meshes.
!> \param bs_env Band-structure settings with cell and q mesh.
!> \return correction to E^EXX per unit cell
! **************************************************************************************************
   FUNCTION exchange_energy_singular_correction(bs_env) RESULT(correction)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp)                                      :: correction

      INTEGER                                            :: n_q
      LOGICAL                                            :: gamma_on_mesh
      REAL(KIND=dp)                                      :: a_singular, alpha, cell_volume, mesh_sum

      IF (ANY(bs_env%periodic /= 1)) THEN
         CPABORT("RI_RS_RPA exchange energy requires 3D periodicity")
      END IF

      n_q = PRODUCT(bs_env%nkp_grid_chi_eps_W_orig)
      cell_volume = ABS(det_3x3(bs_env%hmat))
      a_singular = -twopi*sum_of_squared_occupations(bs_env)/cell_volume
      CALL exchange_singular_mesh_sum(bs_env, alpha, mesh_sum, gamma_on_mesh)

      correction = a_singular*(2.0_dp*pi**1.5_dp/(SQRT(alpha)*twopi**3/cell_volume) - &
                               mesh_sum/REAL(n_q, dp))

      IF (bs_env%unit_nr > 0) THEN
         WRITE (bs_env%unit_nr, '(T2,A,T55,F26.10)') &
            'RI-RS-RPA| E^EXX correction of the 1/q^2 singularity:', correction
         IF (gamma_on_mesh) WRITE (bs_env%unit_nr, '(T2,A)') &
            'RI-RS-RPA| Gamma-centred q mesh: the q^0 term at q = 0 is missing (error ~ 1/N_k)'
      END IF

   END FUNCTION exchange_energy_singular_correction

! **************************************************************************************************
!> \brief (s/N_k) Σ_σ Σ_nk f_nk², the prefactor of the 1/q² term of the E^EXX integrand (from the
!>        pair densities |ψ_nk|², weighted f_nk²). At T = 0 the number of electrons.
!> \param bs_env ...
!> \return (s/N_k) Σ_σ Σ_nk f_nk²
! **************************************************************************************************
   FUNCTION sum_of_squared_occupations(bs_env) RESULT(occupation_sum)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp)                                      :: occupation_sum

      INTEGER                                            :: ispin

      occupation_sum = 0.0_dp
      DO ispin = 1, bs_env%n_spin
         ASSOCIATE (eigenvalues => bs_env%eigenval_scf(:, 1:bs_env%nkp_scf_desymm, ispin))
            occupation_sum = occupation_sum + &
                             SUM(orbital_occupation(eigenvalues - bs_env%e_fermi(ispin), &
                                                    bs_env%kT, bs_env%temperature)**2)
         END ASSOCIATE
      END DO
      occupation_sum = bs_env%spin_degeneracy*occupation_sum/REAL(bs_env%nkp_scf_desymm, dp)

   END FUNCTION sum_of_squared_occupations

! **************************************************************************************************
!> \brief Sum of the auxiliary function of exchange_energy_singular_correction over the q mesh,
!>
!>          S = Σ_q Σ_G' exp(-α k²)/k² (- α for q = 0),   k = q + G,   α = 1/max_i |b_i|²,
!>
!>        with the reciprocal lattice vectors b_i, and optionally its strain derivative. Under the
!>        strain ε, k -> (1 - εᵀ) k and dα/dε_ij = 2 α² b_m,i b_m,j for the longest b_m:
!>
!>          dS/dε_ij = Σ_q Σ_G' [2 k_i k_j (α + 1/k²) exp(-αk²)/k² - exp(-αk²) dα/dε_ij]
!>                     (- dα/dε_ij for q = 0).
!>
!> \param bs_env cell hmat and q mesh of χ, ε and W
!> \param alpha α
!> \param mesh_sum S
!> \param gamma_on_mesh q = 0 is a mesh point
!> \param d_alpha dα/dε_ij, indexed (i, j)
!> \param d_mesh_sum dS/dε_ij, indexed (i, j)
! **************************************************************************************************
   SUBROUTINE exchange_singular_mesh_sum(bs_env, alpha, mesh_sum, gamma_on_mesh, d_alpha, &
                                         d_mesh_sum)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(OUT)                         :: alpha, mesh_sum
      LOGICAL, INTENT(OUT)                               :: gamma_on_mesh
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: d_alpha(3, 3), d_mesh_sum(3, 3)

      INTEGER                                            :: i, iq, j, k, longest, n_max(3), n_q
      LOGICAL                                            :: strain_derivative
      REAL(KIND=dp)                                      :: bmat(3, 3), q(3), qg(3), qg2, weight

      strain_derivative = PRESENT(d_mesh_sum)
      n_q = PRODUCT(bs_env%nkp_grid_chi_eps_W_orig)
      bmat = twopi*TRANSPOSE(inv_3x3(bs_env%hmat))
      longest = MAXLOC(SUM(bmat**2, DIM=1), DIM=1)
      alpha = 1.0_dp/SUM(bmat(:, longest)**2)
      IF (strain_derivative) THEN
         DO j = 1, 3
            d_alpha(:, j) = 2.0_dp*alpha**2*bmat(:, longest)*bmat(j, longest)
         END DO
         d_mesh_sum(:, :) = 0.0_dp
      END IF
      ! exp(-α|q+G|²) < e^-40 beyond n_max
      DO i = 1, 3
         n_max(i) = CEILING(SQRT(40.0_dp/alpha)*NORM2(bs_env%hmat(:, i))/twopi) + 1
      END DO

      mesh_sum = 0.0_dp
      gamma_on_mesh = .FALSE.
      DO iq = 1, n_q
         q = MATMUL(bmat, bs_env%kpoints_chi_eps_W%xkp(1:3, iq) - &
                    ANINT(bs_env%kpoints_chi_eps_W%xkp(1:3, iq)))
         IF (NORM2(q) < eps_q_gamma) THEN
            gamma_on_mesh = .TRUE.
            mesh_sum = mesh_sum - alpha
            IF (strain_derivative) d_mesh_sum(:, :) = d_mesh_sum - d_alpha
         END IF
         DO k = -n_max(3), n_max(3)
            DO j = -n_max(2), n_max(2)
               DO i = -n_max(1), n_max(1)
                  qg = q + i*bmat(:, 1) + j*bmat(:, 2) + k*bmat(:, 3)
                  qg2 = SUM(qg**2)
                  IF (qg2 < eps_q_gamma**2) CYCLE
                  weight = EXP(-alpha*qg2)
                  mesh_sum = mesh_sum + weight/qg2
                  IF (strain_derivative) THEN
                     d_mesh_sum(:, :) = d_mesh_sum + 2.0_dp*(alpha + 1.0_dp/qg2)*weight/qg2* &
                                        SPREAD(qg, 2, 3)*SPREAD(qg, 1, 3) - weight*d_alpha
                  END IF
               END DO
            END DO
         END DO
      END DO

   END SUBROUTINE exchange_singular_mesh_sum

! **************************************************************************************************
!> \brief Form Σc with one owner per unordered (l,l') pair through both lattice FFTs.
!> \param bs_env Band-structure settings and physical results.
!> \param gwkp_env Periodic GW work data.
! **************************************************************************************************
   SUBROUTINE compute_Sigma_c_from_W_PQ(bs_env, gwkp_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(INOUT), TARGET             :: gwkp_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_Sigma_c_from_W_PQ'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: G_grid_k(:, :, :)
      INTEGER                                            :: first_col, handle, i_batch, i_component, &
                                                            i_t, i_time_local, il, ispin, &
                                                            last_col, n_grid, n_pair_batches, &
                                                            n_time_local
      INTEGER, ALLOCATABLE                               :: full_cells(:, :)
      LOGICAL, ALLOCATABLE                               :: cell_active(:)
      REAL(KIND=dp)                                      :: batch_fraction, tau
      REAL(KIND=dp), ALLOCATABLE                         :: green_norms(:), sigma_band(:, :), &
                                                            Sigma_grid_R(:, :, :), &
                                                            sigma_result_buffer(:), &
                                                            W_grid_R(:, :, :)
      TYPE(gw_pair_fft_work_type)                        :: fft_stencil_work

      CALL timeset(routineN, handle)

      CPASSERT(ALLOCATED(gwkp_env%band_orbitals))
      IF (ALLOCATED(gwkp_env%sigma_c_bands)) DEALLOCATE (gwkp_env%sigma_c_bands)
      CALL build_full_cell_grid(bs_env, full_cells)
      n_grid = bs_env%ri_rs%n_grid_points
      ALLOCATE (green_norms(SIZE(full_cells, 2)), cell_active(SIZE(full_cells, 2)))
      CPASSERT(bs_env%n_atom > 0)
      ALLOCATE (sigma_band(bs_env%n_ao, bs_env%nkp_bs_and_DOS))
      ALLOCATE (gwkp_env%sigma_c_bands(bs_env%n_ao, bs_env%nkp_bs_and_DOS, &
                                       bs_env%num_time_freq_points, 2, bs_env%n_spin))
      gwkp_env%sigma_c_bands = 0.0_dp
      n_pair_batches = self_energy_pair_batches(bs_env, gwkp_env, gwkp_env%group_env, 'Σ_c(iτ)')

      n_time_local = (bs_env%num_time_freq_points - gwkp_env%my_group + gwkp_env%ngroups - 1)/gwkp_env%ngroups
      CALL start_time_loop_progress(bs_env, 'Σ_c(iτ)', 'k points of G and Σ_c', gwkp_env%ngroups, &
                                    gwkp_env%group_env%num_pe, INT(2*n_pair_batches*n_time_local*bs_env%n_spin, int_8)* &
                                    INT(bs_env%nkp_scf_desymm + bs_env%nkp_bs_and_DOS, int_8))
      ! Σ_ll'(R,τ) = G_ll'(R,τ) W_ll'(R,τ) and its projection on the band orbitals are local in the
      ! grid pair: each batch of grid columns adds its pairs to Σc of the band points.
      last_col = 0
      DO i_batch = 1, n_pair_batches
         first_col = last_col + 1
         CALL grid_pair_indices(INT(INT(n_grid, int_8)*(n_grid + 1)/2*i_batch/n_pair_batches), il, last_col)
         batch_fraction = REAL(INT(last_col, int_8)*(last_col + 1)/2 - INT(first_col - 1, int_8)*first_col/2, dp)/ &
                          REAL(INT(n_grid, int_8)*(n_grid + 1)/2, dp)
         CALL prepare_pair_fft(bs_env, full_cells, first_col, last_col, gwkp_env%group_env, &
                               fft_stencil_work, .TRUE., q_partner=gwkp_env%q_partner)
         ALLOCATE (G_grid_k(fft_stencil_work%n_pairs, 1, bs_env%nkp_scf_desymm))
         ALLOCATE (W_grid_R(fft_stencil_work%n_pairs, 1, SIZE(full_cells, 2)))
         ALLOCATE (Sigma_grid_R, MOLD=W_grid_R)
         DO i_t = gwkp_env%my_group + 1, bs_env%num_time_freq_points, gwkp_env%ngroups
            i_time_local = (i_t - gwkp_env%my_group - 1)/gwkp_env%ngroups + 1
            CALL project_auxiliary_q_to_fft_pairs(n_grid, bs_env%n_RI, gwkp_env%Z_lP_q, gwkp_env%W_PQ_tau, i_time_local, &
                                                  gwkp_env%group_env, fft_stencil_work, G_grid_k)
            CALL q_mesh_and_gamma_shell_average(bs_env, values_q=G_grid_k, q_order=fft_stencil_work%input_to_native, &
                                                pair_displacement=fft_stencil_work%displacement)
            CALL k_to_grid_pairs(G_grid_k, fft_stencil_work, values_R=W_grid_R)
            CALL add_gamma_corr_pairs(bs_env, full_cells, gwkp_env%gamma_correction%head_cell_tau(:, i_t), &
                                      gwkp_env%Z_lP_zero(:, 1, 1), fft_stencil_work%first_pair, W_grid_R, &
                                      gwkp_env%gamma_correction, i_t)
            tau = bs_env%time_frequency_grid%imaginary_time(i_t)
            DO ispin = 1, bs_env%n_spin
               ! Preserve the component order: occupied (2, -G W), then virtual (1, +G W).
               DO i_component = 2, 1, -1
                  CALL build_green_pairs(bs_env, gwkp_env%band_orbitals(:, :, :, ispin), gwkp_env%group_env, &
                                         tau, ispin, i_component == 2, fft_stencil_work, G_grid_k)
                  CALL k_to_grid_pairs(G_grid_k, fft_stencil_work, values_R=Sigma_grid_R, multiply_R=W_grid_R, &
                                       product_scale=MERGE(-1.0_dp, 1.0_dp, i_component == 2), norm_squared=green_norms)
                  ! Cells are filtered by the Frobenius norm of G over the pairs of the batch, scaled to
                  ! all pairs, so that the cells dropped in all batches stay below EPS_FILTER.
                  CALL gwkp_env%group_env%sum(green_norms)
                  green_norms(:) = green_norms/batch_fraction
                  cell_active(:) = .NOT. (SQRT(green_norms)/REAL(bs_env%n_atom, dp)**2 < bs_env%eps_filter)
                  CALL execute_pair_fft(fft_stencil_work, G_grid_k, cell_active, &
                                        'GW self-energy (K2R extraction feeds R2K input)', Sigma_grid_R)
                  CALL self_energy_pairs_to_Bloch(bs_env, G_grid_k, Sigma_grid_R, gwkp_env%group_env, &
                                                  fft_stencil_work, gwkp_env%sigma_projection, gwkp_env%band_orbitals, &
                                                  ispin, sigma_band, .TRUE.)
                  IF (gwkp_env%group_env%mepos == 0) gwkp_env%sigma_c_bands(:, :, i_t, i_component, ispin) = &
                     gwkp_env%sigma_c_bands(:, :, i_t, i_component, ispin) + sigma_band
               END DO
            END DO
         END DO
         DEALLOCATE (G_grid_k, W_grid_R, Sigma_grid_R)
         CALL release_pair_fft(fft_stencil_work)
      END DO
      gwkp_env%k_points_total = 0

      ALLOCATE (sigma_result_buffer(SIZE(gwkp_env%sigma_c_bands)))
      sigma_result_buffer(:) = RESHAPE(gwkp_env%sigma_c_bands, [SIZE(gwkp_env%sigma_c_bands)])
      CALL bs_env%para_env%sum(sigma_result_buffer)
      gwkp_env%sigma_c_bands(:, :, :, :, :) = RESHAPE(sigma_result_buffer, SHAPE(gwkp_env%sigma_c_bands))

      DEALLOCATE (full_cells, sigma_band, sigma_result_buffer, green_norms, cell_active)

      CALL timestop(handle)

   END SUBROUTINE compute_Sigma_c_from_W_PQ

! **************************************************************************************************
!> \brief Print how the imaginary-time points of χ or Σc are split into groups of MPI ranks and
!> start the progress count of the group of rank 0.
!> Each group computes every n_groups-th time point without communicating with the other groups.
!> Only rank 0 writes output, so the progress lines are those of the group of rank 0.
!> \param bs_env Band-structure settings.
!> \param quantity χ(iτ) or Σ_c(iτ).
!> \param counted_in What the progress counts.
!> \param n_groups Number of groups that compute time points in parallel.
!> \param group_size MPI ranks per group.
!> \param k_points_total Number of k and q points the group of rank 0 processes in the time loop.
! **************************************************************************************************
   SUBROUTINE start_time_loop_progress(bs_env, quantity, counted_in, n_groups, group_size, k_points_total)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      CHARACTER(LEN=*), INTENT(IN)                       :: quantity, counted_in
      INTEGER, INTENT(IN)                                :: n_groups, group_size
      INTEGER(KIND=int_8), INTENT(IN)                    :: k_points_total

      INTEGER                                            :: n_time

      bs_env%gwkp_env%k_points_done = 0
      bs_env%gwkp_env%k_points_total = k_points_total
      bs_env%gwkp_env%next_progress = 1
      bs_env%gwkp_env%progress_start = m_walltime()
      bs_env%gwkp_env%progress_label = quantity//' progress of group'
      IF (bs_env%unit_nr <= 0) RETURN
      n_time = bs_env%num_time_freq_points
      IF (n_groups == 1) THEN
         WRITE (bs_env%unit_nr, '(/,T2,3A,I0,A,I0,A)') 'GW ', quantity, ': all ', n_time, &
            ' time points computed by one group of ', group_size, ' MPI ranks'
      ELSE
         WRITE (bs_env%unit_nr, '(/,T2,3A,I0,A,I0,A,I0,A)') 'GW ', quantity, ': ', n_time, &
            ' time points split over ', n_groups, ' groups of ', group_size, ' MPI ranks'
      END IF
      WRITE (bs_env%unit_nr, '(T2,6A)') 'GW ', quantity, ': progress of one group, counted in ', counted_in
      CALL m_flush(bs_env%unit_nr)

   END SUBROUTINE start_time_loop_progress

! **************************************************************************************************
!> \brief Count k points processed in the χ or Σc time loop and print the progress of the group of
!>        rank 0 at 0.1, 0.3, 1, 3, 10, 30, 60, 90 and 100 %. Does nothing outside these loops.
!> \param bs_env Band-structure settings.
!> \param n_k_points Number of k points just processed by the group.
! **************************************************************************************************
   SUBROUTINE count_time_loop_k_points(bs_env, n_k_points)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER(KIND=int_8), INTENT(IN)                    :: n_k_points

      TYPE(gwkp_type), POINTER                           :: gwkp_env

      gwkp_env => bs_env%gwkp_env
      IF (gwkp_env%k_points_total == 0) RETURN
      gwkp_env%k_points_done = gwkp_env%k_points_done + n_k_points
      CALL write_ri_rs_progress(bs_env%unit_nr, TRIM(gwkp_env%progress_label), gwkp_env%k_points_done, &
                                gwkp_env%k_points_total, gwkp_env%next_progress, gwkp_env%progress_start)

   END SUBROUTINE count_time_loop_k_points

! **************************************************************************************************
!> \brief Form the unordered pairs of G(k,τ)=U(k,τ) U(k,τ)^H and exchange bounded k batches.
!> Each upper-triangle Gram tile writes directly to its destination's message. No full
!> grid matrix, conjugate lower triangle, or separate send-packing pass is formed.
!> The exchange sends each reusable inversion pair once; pair owners restore its partner.
!> \param bs_env ...
!> \param orbitals Band Bloch orbitals of one spin at the k points owned in env, MOD(k-1,P).
!> \param env Ranks that share the grid pairs and the band k points.
!> \param tau ...
!> \param ispin ...
!> \param occupied ...
!> \param work shared geometry and exchange layout
!> \param G_pairs unordered pairs in source-rank-major k order within each exchange
! **************************************************************************************************
   SUBROUTINE build_green_pairs(bs_env, orbitals, env, tau, ispin, occupied, work, G_pairs)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      COMPLEX(KIND=dp), INTENT(IN)                       :: orbitals(:, :, :)
      TYPE(mp_para_env_type), POINTER                    :: env
      REAL(KIND=dp), INTENT(IN)                          :: tau
      INTEGER, INTENT(IN)                                :: ispin
      LOGICAL, INTENT(IN)                                :: occupied
      TYPE(gw_pair_fft_work_type), INTENT(IN)            :: work
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(OUT), TARGET  :: G_pairs(:, :, :)

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'build_green_pairs'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: gram(:, :), scaled_coeff(:, :, :), &
                                                            sent(:)
      INTEGER :: chunk_first, first_band, first_empty, handle, i_band, i_batch, i_col, i_first, &
         i_job, ikp, k_batch, last_occupied, n_active, n_bands, n_chunk, n_cols, n_grid, n_jobs, &
         n_k, n_local, n_owned, n_pairs, n_rank, n_round, n_scheduled, unit_nr
      INTEGER(KIND=int_8)                                :: active_bands, possible_bands
      INTEGER, ALLOCATABLE                               :: active_columns(:), k_jobs(:), &
                                                            recv_counts(:), recv_displs(:)
      REAL(KIND=dp)                                      :: seconds(4), started, tau_E, total_started
      TYPE(gwkp_type), POINTER                           :: gwkp_env

      CALL timeset(routineN, handle)
      IF (fft_profile_enabled) total_started = m_walltime()
      seconds = 0.0_dp
      active_bands = 0_int_8
      possible_bands = 0_int_8

      gwkp_env => bs_env%gwkp_env

      n_grid = bs_env%ri_rs%n_grid_points
      n_k = bs_env%nkp_scf_desymm
      n_local = SIZE(G_pairs, 1)
      n_rank = env%num_pe
      CALL occupied_and_empty_band_range(bs_env, gwkp_env%eigenvalues_G(:, :, ispin), ispin, last_occupied, first_empty)
      IF (occupied) THEN
         first_band = 1
         n_bands = last_occupied
      ELSE
         first_band = first_empty
         n_bands = bs_env%n_ao - first_empty + 1
      END IF
      CPASSERT(n_bands >= 0 .AND. n_bands <= bs_env%n_ao)
      IF (n_bands == 0) THEN
         G_pairs = z_zero
         CALL timestop(handle)
         RETURN
      END IF
      k_batch = work%k_batch
      n_pairs = SUM(work%pair_counts)
      CPASSERT(n_local == work%pair_counts(env%mepos))
      n_chunk = 1
!$    n_chunk = MIN(k_batch, omp_get_max_threads())
      ALLOCATE (scaled_coeff(n_grid, n_bands, n_chunk), active_columns(n_chunk))
      ALLOCATE (sent(MAX(1, n_pairs*k_batch)), k_jobs(k_batch), &
                recv_counts(0:n_rank - 1), recv_displs(0:n_rank - 1))
      IF (fft_profile_enabled) seconds(1) = m_walltime() - total_started
      ! G_ll′(k,τ) = Σ_n [ψ_ln(k) exp(-h_nk)] [ψ_l′n(k) exp(-h_nk)]*, exp(-2h_nk) = f_nk e^{τ(ε_nk-μ)} (occupied)
      ! or (1-f_nk) e^{-τ(ε_nk-μ)} (empty); at T = 0 h_nk = |τ(ε_nk-ε_F)|/2.
      DO i_first = 1, n_k, n_rank*k_batch
         n_round = MIN(n_rank*k_batch, n_k - i_first + 1)
         CALL pair_exchange_jobs(work, work%green_source, env, i_first, n_round, 0, &
                                 k_jobs, n_owned, n_scheduled, recv_counts, recv_displs)
         IF (n_scheduled == 0) THEN
            CALL count_time_loop_k_points(bs_env, INT(n_round, int_8))
            CYCLE
         END IF
         IF (fft_profile_enabled) started = m_walltime()
         ! Scale at most one reciprocal point per worker, then distribute the Gram
         ! column blocks independently so one owned k point can occupy the whole team.
         !$OMP PARALLEL DEFAULT(NONE) IF(n_owned > 0) &
         !$OMP SHARED(bs_env, first_band, gwkp_env, k_jobs, n_bands, n_chunk, n_grid, n_owned, n_rank) &
         !$OMP SHARED(active_columns, orbitals, scaled_coeff, sent, tau, ispin, work, occupied) &
         !$OMP PRIVATE(chunk_first, gram, i_band, i_batch, i_col, i_job, ikp, n_active, n_cols, n_jobs, tau_E) &
         !$OMP REDUCTION(+:active_bands, possible_bands)
         ALLOCATE (gram(n_grid, MIN(n_grid, column_block_cols)))
         DO chunk_first = 1, n_owned, n_chunk
            n_jobs = MIN(n_chunk, n_owned - chunk_first + 1)
            !$OMP DO SCHEDULE(STATIC)
            DO i_job = 1, n_jobs
               ikp = k_jobs(chunk_first + i_job - 1)
               n_active = 0
               DO i_band = 1, n_bands
                  tau_E = gwkp_env%eigenvalues_G(first_band + i_band - 1, ikp, ispin) - bs_env%e_fermi(ispin)
                  tau_E = green_function_half_exponent(bs_env, MERGE(tau_E, -tau_E, occupied), tau)
                  IF (tau_E < bs_env%stabilize_exp) THEN
                     n_active = n_active + 1
                     scaled_coeff(:, n_active, i_job) = &
                        orbitals(:, first_band + i_band - 1, (ikp - 1)/n_rank + 1)*EXP(-tau_E)
                  END IF
               END DO
               active_columns(i_job) = n_active
               IF (fft_profile_enabled) THEN
                  active_bands = active_bands + INT(n_active, int_8)
                  possible_bands = possible_bands + INT(n_bands, int_8)
               END IF
            END DO
            !$OMP END DO
            ! Successive column tiles grow in cost. Interleave them among workers.
            ! Only the grid columns of the pair batch, rows up to the diagonal, are formed.
            !$OMP DO COLLAPSE(2) SCHEDULE(STATIC, 1)
            DO i_job = 1, n_jobs
               DO i_col = work%first_col, work%last_col, column_block_cols
                  i_batch = chunk_first + i_job - 1
                  n_cols = MIN(column_block_cols, work%last_col - i_col + 1)
                  n_active = active_columns(i_job)
                  IF (n_active == 0) THEN
                     gram(:, :) = z_zero
                  ELSE
                     CALL zherk('U', 'N', n_cols, n_active, 1.0_dp, scaled_coeff(i_col, 1, i_job), n_grid, &
                                0.0_dp, gram(i_col, 1), n_grid)
                     IF (i_col > 1) THEN
                        CALL zgemm('N', 'C', i_col - 1, n_cols, n_active, z_one, scaled_coeff(:, :, i_job), n_grid, &
                                   scaled_coeff(i_col, 1, i_job), n_grid, z_zero, gram, n_grid)
                     END IF
                  END IF
                  CALL pack_grid_pair_panel(work, i_col, n_cols, gram, n_owned, i_batch, sent)
               END DO
            END DO
            !$OMP END DO
         END DO
         DEALLOCATE (gram)
         !$OMP END PARALLEL
         IF (fft_profile_enabled) seconds(2) = seconds(2) + m_walltime() - started
         IF (fft_profile_enabled) started = m_walltime()
         CALL exchange_pair_round(work, work%green_source, env, i_first, n_round, 0, &
                                  n_owned, sent, recv_counts, recv_displs, G_pairs)
         IF (fft_profile_enabled) seconds(3) = seconds(3) + m_walltime() - started
         CALL count_time_loop_k_points(bs_env, INT(n_round, int_8))
      END DO
      IF (work%green_reuses > 0) THEN
         IF (fft_profile_enabled) started = m_walltime()
         CALL restore_pair_conjugates(work%green_source, G_pairs)
         IF (fft_profile_enabled) seconds(3) = seconds(3) + m_walltime() - started
      END IF
      IF (fft_profile_enabled) seconds(4) = m_walltime() - total_started
      unit_nr = 0
      IF (fft_profile_enabled) unit_nr = cp_logger_get_default_io_unit()
      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T2,A)') 'GW_GREEN_PROFILE| logger-rank wall seconds, no MPI reduction'
         WRITE (unit_nr, '(T2,A,L2,2I12)') 'GW_GREEN_PROFILE| occupied / k points / local pairs: ', occupied, n_k, n_local
         WRITE (unit_nr, '(T2,A,2I16)') 'GW_GREEN_PROFILE| active / possible local band columns: ', active_bands, possible_bands
         WRITE (unit_nr, '(T2,A,I12)') 'GW_GREEN_PROFILE| k points per rank / exchange: ', k_batch
         WRITE (unit_nr, '(T2,A,I12)') 'GW_GREEN_PROFILE| conjugate k points reused: ', work%green_reuses
         WRITE (unit_nr, '(T2,A,4F12.6)') 'GW_GREEN_PROFILE| setup/build/transfer/total: ', seconds
      END IF

      CALL timestop(handle)

   END SUBROUTINE build_green_pairs

! **************************************************************************************************
!> \brief Schedule only the representatives in one rank-blocked reciprocal batch.
!> \param work FFT input order and pair ownership
!> \param source representative slot for every FFT input column
!> \param env pair and reciprocal point owners
!> \param first first FFT input column of the batch
!> \param n_round number of FFT input columns of the batch
!> \param owner_shift shift of cyclic source ownership (zero for k, one for q)
!> \param jobs native reciprocal indices to compute on this rank
!> \param n_owned number of local jobs
!> \param n_scheduled number of jobs over all ranks
!> \param recv_counts ...
!> \param recv_displs ...
! **************************************************************************************************
   SUBROUTINE pair_exchange_jobs(work, source, env, first, n_round, owner_shift, &
                                 jobs, n_owned, n_scheduled, recv_counts, recv_displs)
      TYPE(gw_pair_fft_work_type), INTENT(IN)            :: work
      INTEGER, INTENT(IN)                                :: source(:)
      TYPE(mp_para_env_type), INTENT(IN)                 :: env
      INTEGER, INTENT(IN)                                :: first, n_round, owner_shift
      INTEGER, INTENT(OUT)                               :: jobs(:), n_owned, n_scheduled, &
                                                            recv_counts(0:), recv_displs(0:)

      INTEGER                                            :: block_first, block_size, i_input, &
                                                            i_rank, n_local, n_rank, packed, sender

      n_rank = env%num_pe
      n_local = work%pair_counts(env%mepos)
      n_owned = 0
      n_scheduled = 0
      block_first = first
      DO i_rank = 0, n_rank - 1
         sender = MODULO(i_rank + owner_shift, n_rank)
         block_size = (n_round + n_rank - 1 - i_rank)/n_rank
         packed = 0
         DO i_input = block_first, block_first + block_size - 1
            IF (source(i_input) /= i_input) CYCLE
            packed = packed + 1
            IF (sender == env%mepos) jobs(packed) = work%input_to_native(i_input)
         END DO
         recv_counts(sender) = n_local*packed
         recv_displs(sender) = n_local*(block_first - first)
         IF (sender == env%mepos) n_owned = packed
         n_scheduled = n_scheduled + packed
         block_first = block_first + block_size
      END DO
   END SUBROUTINE pair_exchange_jobs

! **************************************************************************************************
!> \brief Receive one batch directly into its FFT input and expand the packed source blocks in place.
!> \param work FFT input order and pair ownership
!> \param source representative slot for every FFT input column
!> \param env pair and reciprocal point owners
!> \param first first FFT input column of the batch
!> \param n_round number of FFT input columns of the batch
!> \param owner_shift shift of cyclic source ownership (zero for k, one for q)
!> \param n_owned number of local jobs
!> \param sent grid pairs packed by destination rank
!> \param recv_counts ...
!> \param recv_displs ...
!> \param pairs partially filled inverse FFT input
! **************************************************************************************************
   SUBROUTINE exchange_pair_round(work, source, env, first, n_round, owner_shift, &
                                  n_owned, sent, recv_counts, recv_displs, pairs)
      TYPE(gw_pair_fft_work_type), INTENT(IN)            :: work
      INTEGER, INTENT(IN)                                :: source(:)
      TYPE(mp_para_env_type), INTENT(IN)                 :: env
      INTEGER, INTENT(IN)                                :: first, n_round, owner_shift, n_owned
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(IN)           :: sent(:)
      INTEGER, CONTIGUOUS, INTENT(IN)                    :: recv_counts(0:), recv_displs(0:)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(INOUT), &
         TARGET                                          :: pairs(:, :, :)

      COMPLEX(KIND=dp), CONTIGUOUS, POINTER              :: received(:)
      COMPLEX(KIND=dp), TARGET                           :: unused_receive(1)
      INTEGER :: block_first, block_size, i_input, i_rank, n_local, n_rank, packed, sender, &
         send_displs(0:env%num_pe - 1), send_counts(0:env%num_pe - 1)

      n_rank = env%num_pe
      n_local = SIZE(pairs, 1)
      send_counts(:) = work%pair_counts*n_owned
      send_displs(:) = work%pair_displs*n_owned
      unused_receive = z_zero
      received => unused_receive
      IF (n_local > 0) received(1:n_local*n_round) => pairs(:, :, first:first + n_round - 1)
      CALL env%alltoall(sent, send_counts, send_displs, received, recv_counts, recv_displs)
      IF (n_local == 0) RETURN

      ! Expand from the last column to preserve data still to be read.
      DO i_rank = 0, n_rank - 1
         sender = MODULO(i_rank + owner_shift, n_rank)
         block_first = first + recv_displs(sender)/n_local
         block_size = (n_round + n_rank - 1 - i_rank)/n_rank
         packed = block_first + recv_counts(sender)/n_local - 1
         DO i_input = block_first + block_size - 1, block_first, -1
            IF (source(i_input) /= i_input) CYCLE
            IF (i_input /= packed) pairs(:, 1, i_input) = pairs(:, 1, packed)
            packed = packed - 1
         END DO
      END DO
   END SUBROUTINE exchange_pair_round

! **************************************************************************************************
!> \brief Complete the inverse FFT input after all representatives have been exchanged.
!> \param source representative slot for every FFT input column
!> \param pairs partially filled inverse FFT input
! **************************************************************************************************
   SUBROUTINE restore_pair_conjugates(source, pairs)
      INTEGER, INTENT(IN)                                :: source(:)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(INOUT)        :: pairs(:, :, :)

      INTEGER                                            :: i_input

      IF (SIZE(pairs, 1) == 0) RETURN
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) IF(SIZE(pairs, 1) > 256) &
      !$OMP SHARED(pairs, source) PRIVATE(i_input)
      DO i_input = 1, SIZE(source)
         IF (source(i_input) /= i_input) pairs(:, 1, i_input) = CONJG(pairs(:, 1, source(i_input)))
      END DO
      !$OMP END PARALLEL DO
   END SUBROUTINE restore_pair_conjugates

! **************************************************************************************************
!> \brief Packed unordered grid-pair blocks of all ranks, as assigned by block_range.
!> Rank r owns the pairs displs(r)+1, ..., displs(r)+counts(r) of a batch.
!> \param n_pairs unordered grid pairs of the batch
!> \param n_rank ...
!> \param counts ...
!> \param displs ...
! **************************************************************************************************
   SUBROUTINE grid_pair_blocks(n_pairs, n_rank, counts, displs)
      INTEGER, INTENT(IN)                                :: n_pairs, n_rank
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: counts(:), displs(:)

      INTEGER                                            :: i_rank

      ALLOCATE (counts(0:n_rank - 1), displs(0:n_rank - 1))
      DO i_rank = 0, n_rank - 1
         CALL block_range(n_pairs, i_rank, n_rank, displs(i_rank), counts(i_rank))
      END DO
      displs(:) = displs - 1

   END SUBROUTINE grid_pair_blocks

! **************************************************************************************************
!> \brief Bound one exchange by its send buffer and the MPI wrapper's byte counter.
!> \param n_pairs unordered grid pairs exchanged, all ranks
!> \param n_k ...
!> \param n_rank ...
!> \return source k points per rank
! **************************************************************************************************
   PURE INTEGER FUNCTION pair_exchange_width(n_pairs, n_k, n_rank) RESULT(width)
      INTEGER(KIND=int_8), INTENT(IN)                    :: n_pairs
      INTEGER, INTENT(IN)                                :: n_k, n_rank

      REAL(KIND=dp)                                      :: pair_elements, recv_elements

      pair_elements = REAL(n_pairs, dp)
      recv_elements = REAL(CEILING(pair_elements/REAL(n_rank, dp)), dp)*REAL(n_rank, dp)
      width = MAX(1, MIN((n_k + n_rank - 1)/n_rank, INT(projection_round_bytes/(complex_bytes*pair_elements)), &
                         INT(REAL(HUGE(0), dp)/(complex_bytes*(pair_elements + recv_elements)))))
   END FUNCTION pair_exchange_width

! **************************************************************************************************
!> \brief Write each upper-triangular column segment directly into its rank's message.
!> \param work ...
!> \param first_col ...
!> \param n_cols ...
!> \param panel ...
!> \param n_owned source points in this batch
!> \param i_batch point within the batch
!> \param sent destination-rank-major send buffer
! **************************************************************************************************
   SUBROUTINE pack_grid_pair_panel(work, first_col, n_cols, panel, n_owned, i_batch, sent)
      TYPE(gw_pair_fft_work_type), INTENT(IN)            :: work
      INTEGER, INTENT(IN)                                :: first_col, n_cols
      COMPLEX(KIND=dp), INTENT(IN)                       :: panel(:, :)
      INTEGER, INTENT(IN)                                :: n_owned, i_batch
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: sent(:)

      INTEGER                                            :: col, i_rank, j_col, offset, row_first, &
                                                            row_last, segment

      DO col = 1, n_cols
         j_col = first_col + col - 1
         DO segment = work%column_segments(j_col), work%column_segments(j_col + 1) - 1
            i_rank = work%segments(segment)%rank
            row_first = work%segments(segment)%first_row
            row_last = work%segments(segment)%last_row
            offset = work%pair_displs(i_rank)*n_owned + (i_batch - 1)*work%pair_counts(i_rank) + &
                     work%segments(segment)%displacement
            sent(offset + 1:offset + row_last - row_first + 1) = panel(row_first:row_last, col)
         END DO
      END DO
   END SUBROUTINE pack_grid_pair_panel

! **************************************************************************************************
!> \brief Form a column panel of U=triu(H,1)+diag(H)/2 from the source-rank receive blocks.
!> \param work Grid-pair partition and column segments
!> \param first_col First column of the panel
!> \param n_cols Number of columns in the panel
!> \param i_job Point within the current receive batch
!> \param received Source-major receive buffer
!> \param recv_displs Start of each source rank's block
!> \param panel Output panel through its last diagonal row
! **************************************************************************************************
   SUBROUTINE unpack_grid_pair_panel(work, first_col, n_cols, i_job, received, recv_displs, panel)
      TYPE(gw_pair_fft_work_type), INTENT(IN)            :: work
      INTEGER, INTENT(IN)                                :: first_col, n_cols, i_job
      COMPLEX(KIND=dp), INTENT(IN)                       :: received(:)
      INTEGER, INTENT(IN)                                :: recv_displs(0:)
      COMPLEX(KIND=dp), INTENT(OUT)                      :: panel(:, :)

      INTEGER                                            :: i_col, i_panel, i_rank, last_col, &
                                                            offset, row_first, row_last, segment

      last_col = first_col + n_cols - 1
      DO i_col = first_col, last_col
         i_panel = i_col - first_col + 1
         DO segment = work%column_segments(i_col), work%column_segments(i_col + 1) - 1
            i_rank = work%segments(segment)%rank
            row_first = work%segments(segment)%first_row
            row_last = work%segments(segment)%last_row
            offset = recv_displs(i_rank) + (i_job - 1)*work%pair_counts(i_rank) + work%segments(segment)%displacement
            panel(row_first:row_last, i_panel) = received(offset + 1:offset + row_last - row_first + 1)
         END DO
         panel(i_col, i_panel) = CMPLX(0.5_dp*REAL(panel(i_col, i_panel), dp), 0.0_dp, dp)
         panel(i_col + 1:last_col, i_panel) = z_zero
      END DO
   END SUBROUTINE unpack_grid_pair_panel

! **************************************************************************************************
!> \brief Cache grid values of every Bloch molecular orbital without replicating all MO matrices.
!> \param bs_env ...
!> \param phi_lmu_k ...
!> \param psi_lm_k ...
! **************************************************************************************************
   SUBROUTINE build_all_psi_k(bs_env, phi_lmu_k, psi_lm_k)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: phi_lmu_k
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: psi_lm_k(:, :, :, :)

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'build_all_psi_k'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: mo_coeff(:, :, :, :)
      INTEGER                                            :: handle, ikp_local, ispin

      CALL timeset(routineN, handle)

      CALL owned_mo_coefficients(bs_env, bs_env%cfm_mo_coeff_kp(1:bs_env%nkp_scf_desymm, :), mo_coeff)
      ALLOCATE (psi_lm_k(bs_env%ri_rs%n_grid_points, bs_env%n_ao, SIZE(phi_lmu_k, 3), &
                         bs_env%n_spin), SOURCE=z_zero)
      DO ispin = 1, bs_env%n_spin
         DO ikp_local = 1, SIZE(mo_coeff, 3)
            psi_lm_k(:, :, ikp_local, ispin) = MATMUL(phi_lmu_k(:, :, ikp_local), mo_coeff(:, :, ikp_local, ispin))
         END DO
      END DO
      DEALLOCATE (mo_coeff)

      CALL timestop(handle)

   END SUBROUTINE build_all_psi_k

! **************************************************************************************************
!> \brief Cache Bloch sums of the RI-RS grid values for the k-points owned by this rank.
!> \param bs_env ...
!> \param phi_lmu_k ...
! **************************************************************************************************
   SUBROUTINE build_all_phi_k(bs_env, phi_lmu_k)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT)              :: phi_lmu_k(:, :, :)

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'build_all_phi_k'

      INTEGER                                            :: first, handle, i_R, ikp, image_width, &
                                                            last, n_k_local
      INTEGER, ALLOCATABLE                               :: owned_k(:)
      REAL(dp), ALLOCATABLE                              :: phi_R(:, :, :)

      CALL timeset(routineN, handle)

      n_k_local = (bs_env%nkp_scf_desymm + bs_env%para_env%num_pe - 1 - &
                   bs_env%para_env%mepos)/bs_env%para_env%num_pe
      ALLOCATE (phi_lmu_k(bs_env%ri_rs%n_grid_points, bs_env%n_ao, n_k_local))
      phi_lmu_k = z_zero
      IF (n_k_local > 0) THEN
         ALLOCATE (owned_k(n_k_local))
         owned_k(:) = [(ikp, ikp=bs_env%para_env%mepos + 1, bs_env%nkp_scf_desymm, bs_env%para_env%num_pe)]
         ! Retain a bounded panel of AO images; each image is sampled once.
         image_width = MAX(1, MIN(SIZE(bs_env%index_to_cell_3c, 2), &
                                  INT(projection_workspace/(real_bytes* &
                                                            REAL(bs_env%ri_rs%n_grid_points, dp)*REAL(bs_env%n_ao, dp)))))
         ALLOCATE (phi_R(bs_env%ri_rs%n_grid_points, bs_env%n_ao, image_width))
         DO first = 1, SIZE(bs_env%index_to_cell_3c, 2), image_width
            last = MIN(first + image_width - 1, SIZE(bs_env%index_to_cell_3c, 2))
            DO i_R = first, last
               CALL evaluate_mu_rl_R(bs_env, bs_env%ri_rs%grid_points, i_R, phi_R(:, :, i_R - first + 1))
            END DO
            CALL cell_to_k_transform(phi_R(:, :, 1:last - first + 1), &
                                     bs_env%index_to_cell_3c(:, first:last), &
                                     bs_env%kpoints_scf_desymm%xkp(:, owned_k), &
                                     bs_env%kpoints_scf_desymm%nkp_grid, phi_lmu_k, &
                                     bs_env%kpoints_scf_desymm%rskp_transform, accumulate=.TRUE., profile_fft=fft_profile_enabled)
         END DO
      END IF

      CALL timestop(handle)

   END SUBROUTINE build_all_phi_k

! **************************************************************************************************
!> \brief Fourier transform distributed real RI lattice blocks to cyclic q owners in one exchange.
!>
!> I_PQ(q) = Σ_R exp(2πiq·R) I_PQ(R).  Each sender transforms its own matrix block
!> for the retained q points with the selected RSKP backend and sends the blocks to their q owners, iq mod P.
!> \param fm_R ...
!> \param cells ...
!> \param qpoints ...
!> \param nkp_grid regular q mesh of qpoints
!> \param q_slot compact owner-local indices; zero omits a q point
!> \param matrices_q ...
!> \param backend GEMM or FFT
! **************************************************************************************************
   SUBROUTINE ri_2c_lattice_to_owned_q(fm_R, cells, qpoints, nkp_grid, q_slot, matrices_q, backend)
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_R(:)
      INTEGER, INTENT(IN)                                :: cells(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: qpoints(:, :)
      INTEGER, INTENT(IN)                                :: nkp_grid(3), q_slot(:)
      COMPLEX(KIND=dp), INTENT(OUT)                      :: matrices_q(:, :, :)
      INTEGER, INTENT(IN)                                :: backend

      CHARACTER(LEN=*), PARAMETER :: routineN = 'ri_2c_lattice_to_owned_q'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: recv_buffer(:)
      COMPLEX(KIND=dp), ALLOCATABLE, TARGET              :: send_buffer(:)
      COMPLEX(KIND=dp), CONTIGUOUS, POINTER              :: values_q(:, :, :)
      INTEGER                                            :: dest, handle, icell, icol, iq, iq_local, &
                                                            irow, n_q, n_q_local, n_RI, &
                                                            n_selected, ncols, nprocs, nrecv, &
                                                            nrows, nsend, pos, source
      INTEGER, ALLOCATABLE :: block_metadata(:), q_order(:), recv_counts(:), recv_displs(:), &
         send_counts(:), send_displs(:), source_cols(:, :), source_rows(:, :), source_sizes(:, :)
      INTEGER, POINTER                                   :: cols(:), rows(:)
      REAL(KIND=dp), ALLOCATABLE                         :: values_R(:, :, :)
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      CPASSERT(SIZE(fm_R) > 0)
      CPASSERT(SIZE(cells, 1) == 3 .AND. SIZE(cells, 2) == SIZE(fm_R))
      CPASSERT(SIZE(qpoints, 1) == 3)
      n_q = SIZE(qpoints, 2)
      n_RI = SIZE(matrices_q, 1)
      CPASSERT(SIZE(matrices_q, 2) == n_RI)
      para_env => fm_R(1)%matrix_struct%para_env
      nprocs = para_env%num_pe
      n_q_local = COUNT(q_slot(MODULO(para_env%mepos - 1, nprocs) + 1:n_q:nprocs) > 0)
      n_selected = COUNT(q_slot > 0)
      CPASSERT(SIZE(matrices_q, 3) == n_q_local)
      CALL cp_fm_get_info(fm_R(1), nrow_local=nrows, ncol_local=ncols, &
                          row_indices=rows, col_indices=cols)

      ALLOCATE (block_metadata(2 + 2*n_RI), source_sizes(2, 0:nprocs - 1), &
                source_rows(n_RI, 0:nprocs - 1), source_cols(n_RI, 0:nprocs - 1))
      DO source = 0, nprocs - 1
         block_metadata = 0
         IF (para_env%mepos == source) THEN
            block_metadata(1:2) = [nrows, ncols]
            block_metadata(3:2 + nrows) = rows(1:nrows)
            block_metadata(3 + n_RI:2 + n_RI + ncols) = cols(1:ncols)
         END IF
         CALL para_env%bcast(block_metadata, source)
         source_sizes(:, source) = block_metadata(1:2)
         source_rows(:, source) = block_metadata(3:2 + n_RI)
         source_cols(:, source) = block_metadata(3 + n_RI:2 + 2*n_RI)
      END DO

      ! The q points sorted by owner make the transformed blocks the send buffer itself.
      ALLOCATE (q_order(n_selected), send_counts(0:nprocs - 1), recv_counts(0:nprocs - 1), &
                send_displs(0:nprocs - 1), recv_displs(0:nprocs - 1))
      pos = 0
      DO dest = 0, nprocs - 1
         send_displs(dest) = pos*nrows*ncols
         DO iq = 1, n_q
            IF (q_slot(iq) == 0 .OR. MODULO(iq, nprocs) /= dest) CYCLE
            pos = pos + 1
            q_order(pos) = iq
         END DO
         send_counts(dest) = pos*nrows*ncols - send_displs(dest)
      END DO
      nsend = n_selected*nrows*ncols
      CALL para_env%alltoall(send_counts, recv_counts, 1)
      recv_displs(0) = 0
      DO source = 1, nprocs - 1
         recv_displs(source) = recv_displs(source - 1) + recv_counts(source - 1)
      END DO
      nrecv = recv_displs(nprocs - 1) + recv_counts(nprocs - 1)
      ALLOCATE (send_buffer(MAX(1, nsend)), recv_buffer(MAX(1, nrecv)))
      IF (nsend > 0) THEN
         ALLOCATE (values_R(nrows, ncols, SIZE(fm_R)))
         DO icell = 1, SIZE(fm_R)
            values_R(:, :, icell) = fm_R(icell)%local_data(1:nrows, 1:ncols)
         END DO
         values_q(1:nrows, 1:ncols, 1:n_selected) => send_buffer(1:nsend)
         CALL cell_to_k_transform(values_R, cells, qpoints(:, q_order), nkp_grid, values_q, backend, &
                                  profile_fft=fft_profile_enabled)
         DEALLOCATE (values_R)
      END IF
      CALL para_env%alltoall(send_buffer, send_counts, send_displs, &
                             recv_buffer, recv_counts, recv_displs)
      matrices_q = z_zero
      DO source = 0, nprocs - 1
         nrows = source_sizes(1, source)
         ncols = source_sizes(2, source)
         CPASSERT(recv_counts(source) == nrows*ncols*n_q_local)
         pos = recv_displs(source)
         DO iq_local = 1, n_q_local
            DO icol = 1, ncols
               DO irow = 1, nrows
                  matrices_q(source_rows(irow, source), source_cols(icol, source), iq_local) = &
                     recv_buffer(pos + (icol - 1)*nrows + irow)
               END DO
            END DO
            pos = pos + nrows*ncols
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE ri_2c_lattice_to_owned_q

! **************************************************************************************************
!> \brief Evaluate the band Bloch orbitals of the k points owned by this rank, MOD(k-1,P), one AO
!> cell at a time. No rank stores the orbitals of other k points.
!> \param bs_env ...
!> \param orbitals orbitals(:, :, (k-1)/P+1, spin) on the RI-RS grid
! **************************************************************************************************
   SUBROUTINE collect_band_bloch_orbitals(bs_env, orbitals)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT)              :: orbitals(:, :, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'collect_band_bloch_orbitals'

      COMPLEX(dp), ALLOCATABLE                           :: coefficients(:, :, :, :), phi_k(:, :)
      INTEGER                                            :: handle, i_kp, i_local, i_R, ispin, &
                                                            n_grid, n_own, n_partner
      REAL(dp)                                           :: available_GB, orbital_bytes
      REAL(dp), ALLOCATABLE                              :: phi_R(:, :)
      TYPE(mp_para_env_type), POINTER                    :: env

      CALL timeset(routineN, handle)

      env => bs_env%para_env
      n_grid = bs_env%ri_rs%n_grid_points
      CALL owned_mo_coefficients(bs_env, bs_env%cfm_mo_coeff_kp, coefficients)
      n_own = SIZE(coefficients, 3)
      n_partner = 0
      DO i_kp = env%mepos + 1, bs_env%nkp_scf_desymm, env%num_pe
         IF (bs_env%gwkp_env%q_partner(i_kp) > i_kp) n_partner = n_partner + 1
      END DO
      orbital_bytes = REAL(n_grid, dp)*REAL(bs_env%n_ao, dp)* &
                      (complex_bytes*REAL((n_own + n_partner)*bs_env%n_spin, dp) + complex_bytes + real_bytes)
      CALL mp_mem_avail_per_rank_GB(env, available_GB)
      CALL env%min(available_GB)
      CALL env%max(orbital_bytes)
      IF (orbital_bytes > stage_memory_share*MAX(0.0_dp, available_GB)*bytes_per_GB) THEN
         CPWARN("GW band-path orbitals: estimated memory exceeds the limit")
      END IF
      ALLOCATE (phi_R(n_grid, bs_env%n_ao))
      ALLOCATE (orbitals(n_grid, bs_env%n_ao, n_own, bs_env%n_spin))
      orbitals = z_zero
      DO i_R = 1, SIZE(bs_env%index_to_cell_3c, 2)
         IF (n_own == 0) EXIT
         CALL evaluate_mu_rl_R(bs_env, bs_env%ri_rs%grid_points, i_R, phi_R)
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
         !$OMP SHARED(bs_env, env, i_R, n_own, orbitals, phi_R) PRIVATE(i_kp, i_local)
         DO i_local = 1, n_own
            i_kp = env%mepos + 1 + (i_local - 1)*env%num_pe
            orbitals(:, :, i_local, 1) = orbitals(:, :, i_local, 1) + phi_R* &
                                         EXP(gaussi*twopi*SUM(bs_env%kpoints_DOS%xkp(:, i_kp)* &
                                                              REAL(bs_env%index_to_cell_3c(:, i_R), dp)))
         END DO
         !$OMP END PARALLEL DO
      END DO
      !$OMP PARALLEL DEFAULT(NONE) SHARED(bs_env, coefficients, n_grid, n_own, orbitals) &
      !$OMP PRIVATE(i_local, ispin, phi_k)
      ALLOCATE (phi_k(n_grid, bs_env%n_ao))
      !$OMP DO SCHEDULE(STATIC)
      DO i_local = 1, n_own
         phi_k(:, :) = orbitals(:, :, i_local, 1)
         DO ispin = 1, bs_env%n_spin
            CALL zgemm('N', 'N', n_grid, bs_env%n_ao, bs_env%n_ao, z_one, &
                       phi_k, n_grid, coefficients(:, :, i_local, ispin), &
                       bs_env%n_ao, z_zero, orbitals(:, :, i_local, ispin), n_grid)
         END DO
      END DO
      !$OMP END DO
      DEALLOCATE (phi_k)
      !$OMP END PARALLEL

      CALL timestop(handle)

   END SUBROUTINE collect_band_bloch_orbitals

! **************************************************************************************************
!> \brief Move the band orbitals from their owners in all ranks, MOD(k-1,P), to their owners in
!> the time groups of Σc, MOD(k-1,g). As g divides P, both owners have the same rank within their
!> group, so every k point is broadcast once among the ranks with this group rank.
!> \param bs_env ...
!> \param gwkp_env ...
! **************************************************************************************************
   SUBROUTINE band_orbitals_to_groups(bs_env, gwkp_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(INOUT)                     :: gwkp_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'band_orbitals_to_groups'

      COMPLEX(dp), ALLOCATABLE                           :: group_orbitals(:, :, :, :)
      INTEGER                                            :: handle, i_kp, i_local, i_root, ispin, &
                                                            n_group, n_own, n_rank
      TYPE(mp_comm_type)                                 :: column_env

      CALL timeset(routineN, handle)

      n_rank = bs_env%para_env%num_pe
      n_group = gwkp_env%group_env%num_pe
      n_own = (bs_env%nkp_bs_and_DOS - gwkp_env%group_env%mepos + n_group - 1)/n_group
      ALLOCATE (group_orbitals(SIZE(gwkp_env%band_orbitals, 1), SIZE(gwkp_env%band_orbitals, 2), &
                               n_own, bs_env%n_spin))
      CALL column_env%from_split(bs_env%para_env, gwkp_env%group_env%mepos)
      DO i_local = 1, n_own
         i_kp = gwkp_env%group_env%mepos + 1 + (i_local - 1)*n_group
         i_root = MODULO(i_kp - 1, n_rank)/n_group
         DO ispin = 1, bs_env%n_spin
            IF (column_env%mepos == i_root) THEN
               group_orbitals(:, :, i_local, ispin) = gwkp_env%band_orbitals(:, :, (i_kp - 1)/n_rank + 1, ispin)
            END IF
            CALL column_env%bcast(group_orbitals(:, :, i_local, ispin), i_root)
         END DO
      END DO
      CALL column_env%free()
      CALL MOVE_ALLOC(group_orbitals, gwkp_env%band_orbitals)

      CALL timestop(handle)

   END SUBROUTINE band_orbitals_to_groups

! **************************************************************************************************
!> \brief Return the SCF-mesh index of a band k point, or 0 if it lies off the mesh.
!> The first nkp_scf_desymm band points are the SCF mesh in the same order.
!> \param bs_env ...
!> \param i_kp_eval Band k point.
!> \return ...
! **************************************************************************************************
   FUNCTION native_q_index(bs_env, i_kp_eval) RESULT(native_iq)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: i_kp_eval
      INTEGER                                            :: native_iq

      INTEGER                                            :: iq
      REAL(KIND=dp)                                      :: delta_k(3)

      native_iq = 0
      DO iq = 1, bs_env%nkp_scf_desymm
         IF (i_kp_eval <= bs_env%nkp_scf_desymm .AND. iq /= i_kp_eval) CYCLE
         delta_k = bs_env%kpoints_DOS%xkp(:, i_kp_eval) - bs_env%kpoints_scf_desymm%xkp(:, iq)
         IF (MAXVAL(ABS(delta_k - ANINT(delta_k))) <= 64.0_dp*EPSILON(1.0_dp)) THEN
            native_iq = iq
            RETURN
         END IF
      END DO

   END FUNCTION native_q_index

! **************************************************************************************************
!> \brief Schedule one Σ matrix per native inversion pair and cache the actual partner orbitals.
!> \param bs_env ...
!> \param env ...
!> \param orbitals Orbitals with cyclic ownership, MOD(k-1,P).
!> \param plan Destination-rank job lists and conjugated partner orbitals.
! **************************************************************************************************
   SUBROUTINE prepare_sigma_projection(bs_env, env, orbitals, plan)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(mp_para_env_type), INTENT(IN)                 :: env
      COMPLEX(KIND=dp), ASYNCHRONOUS, CONTIGUOUS, &
         INTENT(IN)                                      :: orbitals(:, :, :, :)
      TYPE(sigma_projection_type), ASYNCHRONOUS, &
         INTENT(OUT)                                     :: plan

      CHARACTER(LEN=*), PARAMETER :: routineN = 'prepare_sigma_projection'

      COMPLEX(KIND=dp)                                   :: phase
      INTEGER :: c1, c2, c3, first_pair, handle, i_dim, i_image, i_kp, i_local, i_pair, i_partner, &
         i_rank, i_slot, il, ilp, ispin, n_cells, n_grid, n_kp, n_mesh, n_off, n_pairs, n_partner, &
         n_rank, n_requests, nmesh(3), partner_rank, shift(3), tied, tied_directions(3)
      LOGICAL                                            :: tie(3)
      REAL(KIND=dp)                                      :: angle, boundary(3), xk(3)
      REAL(KIND=dp), ALLOCATABLE                         :: fractional_grid(:, :)
      TYPE(mp_request_type), ALLOCATABLE                 :: requests(:)

      CALL timeset(routineN, handle)
      n_kp = bs_env%nkp_bs_and_DOS
      n_mesh = bs_env%nkp_scf_desymm
      n_rank = env%num_pe
      ALLOCATE (plan%counts(0:n_rank - 1), plan%mesh_index(n_kp), plan%partner(n_kp), plan%partner_slot(n_kp))
      ALLOCATE (plan%jobs((n_kp + n_rank - 1)/n_rank, 0:n_rank - 1))
      plan%counts(:) = 0
      plan%partner(:) = 0
      plan%partner_slot(:) = 0
      DO i_kp = 1, n_kp
         plan%mesh_index(i_kp) = native_q_index(bs_env, i_kp)
      END DO
      n_partner = 0
      DO i_kp = 1, n_kp
         IF (i_kp <= n_mesh) THEN
            i_partner = bs_env%gwkp_env%q_partner(i_kp)
            ! Σ comes from the real-output K2R and a real-space product. Its R2K
            ! conjugacy also holds when evGW0 constructs both Green spectra separately.
            ! Keep independent band-path targets even when they land on the mesh.
            IF (i_kp /= i_partner .AND. plan%mesh_index(i_kp) == i_kp .AND. &
                plan%mesh_index(i_partner) == i_partner) THEN
               IF (i_partner < i_kp) CYCLE
               plan%partner(i_kp) = i_partner
            END IF
         END IF
         i_rank = MODULO(i_kp - 1, n_rank)
         plan%counts(i_rank) = plan%counts(i_rank) + 1
         plan%jobs(plan%counts(i_rank), i_rank) = i_kp
         IF (i_rank /= env%mepos .OR. plan%partner(i_kp) == 0) CYCLE
         n_partner = n_partner + 1
         plan%partner_slot(i_kp) = n_partner
      END DO
      ALLOCATE (plan%partner_orbitals(SIZE(orbitals, 1), SIZE(orbitals, 2), n_partner, SIZE(orbitals, 4)))
      ALLOCATE (requests((n_partner + SIZE(orbitals, 3))*SIZE(orbitals, 4)))
      n_requests = 0
      ! MPI preserves message order between each pair of ranks. Both peers visit
      ! the representatives and spin channels in the same order.
      DO i_kp = 1, n_mesh
         i_partner = plan%partner(i_kp)
         IF (i_partner == 0) CYCLE
         i_rank = MODULO(i_kp - 1, n_rank)
         partner_rank = MODULO(i_partner - 1, n_rank)
         i_local = (i_partner - 1)/n_rank + 1
         i_slot = plan%partner_slot(i_kp)
         DO ispin = 1, SIZE(orbitals, 4)
            IF (env%mepos == i_rank) THEN
               IF (i_rank == partner_rank) THEN
                  plan%partner_orbitals(:, :, i_slot, ispin) = orbitals(:, :, i_local, ispin)
               ELSE
                  n_requests = n_requests + 1
                  CALL env%irecv(plan%partner_orbitals(:, :, i_slot, ispin), partner_rank, requests(n_requests), tag=0)
               END IF
            ELSE IF (env%mepos == partner_rank) THEN
               n_requests = n_requests + 1
               CALL env%isend(orbitals(:, :, i_local, ispin), i_rank, requests(n_requests), tag=0)
            END IF
         END DO
      END DO
      CALL mp_waitall(requests(:n_requests))
      !$OMP PARALLEL DO DEFAULT(NONE) COLLAPSE(2) SCHEDULE(STATIC) IF(n_partner > 1) &
      !$OMP SHARED(plan, n_partner, orbitals) PRIVATE(ispin, i_slot)
      DO ispin = 1, SIZE(orbitals, 4)
         DO i_slot = 1, n_partner
            plan%partner_orbitals(:, :, i_slot, ispin) = CONJG(plan%partner_orbitals(:, :, i_slot, ispin))
         END DO
      END DO
      !$OMP END PARALLEL DO
      ! The image geometry and off-mesh phases are common to Σx and every Σc time slice.
      n_off = COUNT(plan%mesh_index == 0)
      n_grid = SIZE(orbitals, 1)
      IF (n_off > 0) THEN
         ! All batches of grid pairs share one image range, with one more image in each direction
         ! in which any pair has two equidistant images.
         CALL block_range(INT(INT(n_grid, int_8)*(n_grid + 1)/2), env%mepos, n_rank, first_pair, n_pairs)
         ALLOCATE (fractional_grid(3, n_grid))
         fractional_grid(:, :) = MATMUL(bs_env%ri_rs%cell%h_inv, bs_env%ri_rs%grid_points)
         DO i_dim = 1, 3
            IF (bs_env%periodic(i_dim) == 0) fractional_grid(i_dim, :) = 0.0_dp
         END DO
         tied_directions(:) = 0
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
         !$OMP SHARED(first_pair, fractional_grid, n_pairs) PRIVATE(i_pair, il, ilp, shift, tie) &
         !$OMP REDUCTION(MAX:tied_directions)
         DO i_pair = 1, n_pairs
            CALL grid_pair_indices(first_pair + i_pair - 1, il, ilp)
            CALL grid_pair_shift(il, ilp, fractional_grid, shift, tie)
            tied_directions(:) = MAX(tied_directions, MERGE(1, 0, tie))
         END DO
         !$OMP END PARALLEL DO
         CALL env%max(tied_directions)
         DEALLOCATE (fractional_grid)

         nmesh = bs_env%kpoints_scf_desymm%nkp_grid
         boundary = 0.25_dp*(1.0_dp + COS(twopi*bs_env%kpoints_scf_desymm%xkp(:, 1)*nmesh))
         ! Omit endpoints with zero weight for both pair-center choices from the GEMM dimension.
         plan%first_image = -nmesh/2
         DO i_dim = 1, 3
            IF (image_weight(plan%first_image(i_dim), nmesh(i_dim), .FALSE., boundary(i_dim)) == 0.0_dp) THEN
               plan%first_image(i_dim) = plan%first_image(i_dim) + 1
            END IF
         END DO
         plan%last_image = -plan%first_image + tied_directions
         n_cells = PRODUCT(plan%last_image - plan%first_image + 1)
         ALLOCATE (plan%image_weights(MAXVAL(plan%last_image - plan%first_image + 1), 3, 0:1))
         DO tied = 0, 1
            DO i_dim = 1, 3
               DO i_image = plan%first_image(i_dim), plan%last_image(i_dim)
                  plan%image_weights(i_image - plan%first_image(i_dim) + 1, i_dim, tied) = &
                     image_weight(i_image, nmesh(i_dim), tied == 1, boundary(i_dim))
               END DO
            END DO
         END DO
         ALLOCATE (plan%offmesh_slot(n_kp), plan%phase_cos(n_cells, n_off), plan%phase_sin(n_cells, n_off))
         plan%offmesh_slot(:) = 0
         n_off = 0
         DO i_kp = 1, n_kp
            IF (plan%mesh_index(i_kp) /= 0) CYCLE
            n_off = n_off + 1
            plan%offmesh_slot(i_kp) = n_off
         END DO
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
         !$OMP SHARED(bs_env, n_kp, plan) PRIVATE(angle, c1, c2, c3, i_image, i_kp, i_slot, phase, xk)
         DO i_kp = 1, n_kp
            i_slot = plan%offmesh_slot(i_kp)
            IF (i_slot == 0) CYCLE
            xk = bs_env%kpoints_DOS%xkp(:, i_kp)
            i_image = 0
            DO c3 = plan%first_image(3), plan%last_image(3)
               DO c2 = plan%first_image(2), plan%last_image(2)
                  DO c1 = plan%first_image(1), plan%last_image(1)
                     i_image = i_image + 1
                     angle = twopi*(xk(1)*c1 + xk(2)*c2 + xk(3)*c3)
                     phase = EXP(CMPLX(0.0_dp, angle, KIND=dp))
                     plan%phase_cos(i_image, i_slot) = REAL(phase, KIND=dp)
                     plan%phase_sin(i_image, i_slot) = AIMAG(phase)
                  END DO
               END DO
            END DO
         END DO
         !$OMP END PARALLEL DO
      END IF
      CALL timestop(handle)
   END SUBROUTINE prepare_sigma_projection

! **************************************************************************************************
!> \brief Exchange batched Σ matrices and contract the packed panels with the actual target orbitals.
!> \param bs_env ...
!> \param sigma_mesh Native Σ(k) for the local pairs.
!> \param sigma_R Real-space Σ for the local pairs.
!> \param env Pair and band owners.
!> \param fft FFT pair partition.
!> \param plan Projection jobs and conjugated partner orbitals.
!> \param orbitals Local band orbitals.
!> \param ispin Spin channel.
!> \param sigma_band Diagonals in the original band-point order.
!> \param apply_cutoff Use the W distance cutoff in off-mesh image sums.
! **************************************************************************************************
   SUBROUTINE self_energy_pairs_to_Bloch(bs_env, sigma_mesh, sigma_R, env, fft, plan, orbitals, &
                                         ispin, sigma_band, apply_cutoff)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      COMPLEX(KIND=dp), INTENT(IN)                       :: sigma_mesh(:, :, :)
      REAL(KIND=dp), INTENT(IN)                          :: sigma_R(:, :, :)
      TYPE(mp_para_env_type), INTENT(IN)                 :: env
      TYPE(gw_pair_fft_work_type), INTENT(IN)            :: fft
      TYPE(sigma_projection_type), INTENT(IN), TARGET    :: plan
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(IN), TARGET   :: orbitals(:, :, :, :)
      INTEGER, INTENT(IN)                                :: ispin
      REAL(KIND=dp), INTENT(OUT)                         :: sigma_band(:, :)
      LOGICAL, INTENT(IN)                                :: apply_cutoff

      CHARACTER(LEN=*), PARAMETER :: routineN = 'self_energy_pairs_to_Bloch'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: received(:)
      COMPLEX(KIND=dp), ALLOCATABLE, TARGET              :: send_buffer(:, :)
      COMPLEX(KIND=dp), CONTIGUOUS, POINTER              :: sent(:)
      COMPLEX(KIND=dp), TARGET                           :: unused_send(1)
      INTEGER                                            :: handle, i_first, i_rank, m, n_ao, &
                                                            n_batch, n_done, n_grid, n_kp, &
                                                            n_local, n_recv, n_round, n_send
      INTEGER, ALLOCATABLE                               :: jobs(:), recv_counts(:), recv_displs(:), &
                                                            send_counts(:), send_displs(:)

      CALL timeset(routineN, handle)

      n_grid = bs_env%ri_rs%n_grid_points
      n_ao = bs_env%n_ao
      n_kp = bs_env%nkp_bs_and_DOS
      n_local = SIZE(sigma_mesh, 1)
      n_batch = MIN(sigma_rhs_cols, n_ao)
      m = projection_round_kpoints(SUM(INT(fft%pair_counts, int_8)), n_kp, env%num_pe)
      n_round = SUM(MIN(m, plan%counts))
      n_recv = MIN(m, plan%counts(env%mepos))
      ALLOCATE (received(MAX(1, SUM(fft%pair_counts)*n_recv)), &
                send_buffer(n_local, n_round), jobs(n_round))
      ALLOCATE (recv_counts(0:env%num_pe - 1), recv_displs(0:env%num_pe - 1), &
                send_counts(0:env%num_pe - 1), send_displs(0:env%num_pe - 1))
      unused_send = z_zero
      sigma_band(:, :) = 0.0_dp

      DO i_first = 1, MAXVAL(plan%counts), m
         ! The send buffer is destination-major, with consecutive k columns per destination.
         n_round = 0
         DO i_rank = 0, env%num_pe - 1
            n_send = MAX(0, MIN(m, plan%counts(i_rank) - i_first + 1))
            send_displs(i_rank) = n_local*n_round
            send_counts(i_rank) = n_local*n_send
            IF (n_send > 0) THEN
               jobs(n_round + 1:n_round + n_send) = plan%jobs(i_first:i_first + n_send - 1, i_rank)
            END IF
            n_round = n_round + n_send
         END DO
         sent => unused_send
         IF (n_local > 0) THEN
            CALL band_self_energy(bs_env, sigma_mesh, sigma_R, jobs(:n_round), plan, fft, &
                                  send_buffer(:, :n_round), apply_cutoff)
            sent(1:n_local*n_round) => send_buffer(:, :n_round)
         END IF
         n_recv = MAX(0, MIN(m, plan%counts(env%mepos) - i_first + 1))
         recv_counts(:) = fft%pair_counts*n_recv
         recv_displs(:) = fft%pair_displs*n_recv
         CALL env%alltoall(sent, send_counts, send_displs, received, recv_counts, recv_displs)

         IF (n_recv > 0) CALL project_received_panels(n_ao, n_recv)
         n_done = n_round + COUNT(plan%partner(jobs(:n_round)) > 0)
         CALL count_time_loop_k_points(bs_env, INT(n_done, int_8))
      END DO
      CALL env%sum(sigma_band)

      CALL timestop(handle)

   CONTAINS

! **************************************************************************************************
!> \brief Contract the received panels and store the band diagonals for this round.
!> \param n_ao Number of orbitals.
!> \param n_recv Number of local projection jobs in this round.
! **************************************************************************************************
      SUBROUTINE project_received_panels(n_ao, n_recv)
         INTEGER, INTENT(IN)                                :: n_ao, n_recv

         COMPLEX(KIND=dp), ALLOCATABLE                      :: panel(:, :), work(:, :)
         COMPLEX(KIND=dp), CONTIGUOUS, POINTER              :: psi(:, :)
         INTEGER                                            :: first_col, i_band, i_batch, i_job, &
                                                               i_kp, i_local, i_orbital, i_slot, &
                                                               i_target, last_col, n_cols, n_rhs
         REAL(KIND=dp)                                      :: diagonal(n_ao, 2, n_recv)

         diagonal(:, :, :) = 0.0_dp
         !$OMP PARALLEL DEFAULT(NONE) REDUCTION(+:diagonal) &
         !$OMP SHARED(env, fft, i_first, ispin, n_ao, n_batch, n_grid, n_recv, orbitals, plan, received, recv_displs) &
         !$OMP PRIVATE(first_col, i_band, i_batch, i_job, i_kp, i_local, i_orbital, i_slot, &
         !$OMP         i_target, last_col, n_cols, n_rhs, panel, psi, work)
         ALLOCATE (panel(n_grid, MIN(n_grid, grid_pair_panel_cols)), &
                   work(n_batch, MIN(n_grid, grid_pair_panel_cols)))
         !$OMP DO COLLAPSE(2) SCHEDULE(STATIC, 1)
         DO i_job = 1, n_recv
            DO first_col = fft%first_col, fft%last_col, grid_pair_panel_cols
               last_col = MIN(first_col + grid_pair_panel_cols - 1, fft%last_col)
               n_cols = last_col - first_col + 1
               CALL unpack_grid_pair_panel(fft, first_col, n_cols, i_job, received, recv_displs, panel)
               i_kp = plan%jobs(i_first + i_job - 1, env%mepos)
               i_local = (i_kp - 1)/env%num_pe + 1
               i_slot = plan%partner_slot(i_kp)
               ! Contract Ψ^H U_panel first so the result has only one column per panel column.
               DO i_target = 1, MERGE(2, 1, i_slot > 0)
                  IF (i_target == 1) THEN
                     psi => orbitals(:, :, i_local, ispin)
                  ELSE
                     psi => plan%partner_orbitals(:, :, i_slot, ispin)
                  END IF
                  DO i_batch = 1, n_ao, n_batch
                     n_rhs = MIN(n_batch, n_ao - i_batch + 1)
                     CALL zgemm('C', 'N', n_rhs, n_cols, last_col, z_one, psi(:, i_batch:i_batch + n_rhs - 1), &
                                n_grid, panel, n_grid, z_zero, work, n_batch)
                     DO i_band = 1, n_rhs
                        i_orbital = i_batch + i_band - 1
                        diagonal(i_orbital, i_target, i_job) = diagonal(i_orbital, i_target, i_job) + &
                                                             REAL(SUM(work(i_band, :n_cols)*psi(first_col:last_col, i_orbital)), dp)
                     END DO
                  END DO
               END DO
            END DO
         END DO
         !$OMP END DO NOWAIT
         DEALLOCATE (panel, work)
         !$OMP END PARALLEL
         DO i_job = 1, n_recv
            i_kp = plan%jobs(i_first + i_job - 1, env%mepos)
            sigma_band(:, i_kp) = 2.0_dp*diagonal(:, 1, i_job)
            IF (plan%partner(i_kp) > 0) sigma_band(:, plan%partner(i_kp)) = 2.0_dp*diagonal(:, 2, i_job)
         END DO
      END SUBROUTINE project_received_panels

   END SUBROUTINE self_energy_pairs_to_Bloch

! **************************************************************************************************
!> \brief Bound the peak per-rank workspace for the Σ(k) exchange and projection.
!> \param n_grid ...
!> \param n_pairs unordered grid pairs of one batch, all ranks
!> \param n_rank ...
!> \param n_kp Total band targets.
!> \param n_jobs Targets exchanged after pairing conjugate matrices.
!> \param n_offmesh Targets requiring real-space interpolation.
!> \param n_images Bound of the image cells summed per pair.
!> \param n_ao ...
!> \param n_threads ...
!> \return ...
! **************************************************************************************************
   FUNCTION projection_workspace_bytes(n_grid, n_pairs, n_rank, n_kp, n_jobs, n_offmesh, n_images, n_ao, n_threads) &
      RESULT(bytes)
      INTEGER, INTENT(IN)                                :: n_grid
      INTEGER(KIND=int_8), INTENT(IN)                    :: n_pairs
      INTEGER, INTENT(IN)                                :: n_rank, n_kp, n_jobs, n_offmesh, &
                                                            n_images, n_ao, n_threads
      REAL(dp)                                           :: bytes

      REAL(dp), PARAMETER :: integer_bytes = REAL(STORAGE_SIZE(0)/8, dp)

      REAL(dp)                                           :: contraction_bytes, exchange_bytes, &
                                                            interpolation_bytes, m, n_c, n_off, &
                                                            n_round

      m = REAL(MIN(n_jobs, projection_round_kpoints(n_pairs, n_kp, n_rank)), dp)
      n_round = MIN(m*REAL(n_rank, dp), REAL(n_jobs, dp))
      exchange_bytes = complex_bytes*(REAL((n_pairs + n_rank - 1)/n_rank, dp)*n_round + REAL(n_pairs, dp)*m + 2.0_dp) + &
                       integer_bytes*(n_round + 4.0_dp*REAL(n_rank, dp))
      n_off = MIN(n_round, REAL(n_offmesh, dp))
      interpolation_bytes = integer_bytes*n_round
      IF (n_off > 0.0_dp) THEN
         n_c = REAL(n_images, dp)
         interpolation_bytes = interpolation_bytes + real_bytes*((2.0_dp*n_c + 3.0_dp)*n_off + &
                                                                 REAL(n_threads*pair_batch_size, dp)*(n_c + 2.0_dp*n_off))
      END IF
      contraction_bytes = REAL(n_threads, dp)*complex_bytes*REAL(MIN(n_grid, grid_pair_panel_cols), dp)* &
                          REAL(n_grid + MIN(sigma_rhs_cols, n_ao), dp) + &
                          2.0_dp*real_bytes*REAL(n_ao, dp)*m*REAL(n_threads + 1, dp)
      ! The interpolation temporaries are released before the panel contraction allocates its work arrays.
      bytes = exchange_bytes + MAX(interpolation_bytes, contraction_bytes)
   END FUNCTION projection_workspace_bytes

! **************************************************************************************************
!> \brief Band k points per rank and projection round: a round evaluates up to
!> band_kpoints_per_pass k points, with the exchange width bounded as for Green and W.
!> \param n_pairs unordered grid pairs of one batch, all ranks
!> \param n_kp ...
!> \param n_rank ...
!> \return ...
! **************************************************************************************************
   PURE INTEGER FUNCTION projection_round_kpoints(n_pairs, n_kp, n_rank) RESULT(m)
      INTEGER(KIND=int_8), INTENT(IN)                    :: n_pairs
      INTEGER, INTENT(IN)                                :: n_kp, n_rank

      m = MAX(1, MIN(band_kpoints_per_pass/n_rank, pair_exchange_width(n_pairs, n_kp, n_rank)))
   END FUNCTION projection_round_kpoints

! **************************************************************************************************
!> \brief Bytes left for a stage after the reserve for data that stays alive and for libraries.
!> \param available_GB ...
!> \return ...
! **************************************************************************************************
   PURE REAL(KIND=dp) FUNCTION budget_after_reserve(available_GB) RESULT(budget)
      REAL(KIND=dp), INTENT(IN)                          :: available_GB

      budget = MAX(0.0_dp, available_GB - MAX(min_reserve_GB, reserve_share*available_GB))*bytes_per_GB
   END FUNCTION budget_after_reserve

! **************************************************************************************************
!> \brief Σ_ll′(k) = Σ_R exp(2πik·R) Σ_ll′(R) at the band k points of one projection round.
!> Native k points are copied from the mesh transform. Elsewhere every pair sums its images
!> R = s+c around the lattice shift s nearest to H⁻¹(r_l-r_l′), weighted by image_weight in
!> each direction; on the native mesh this is the pair-centered lattice FFT. The two images on
!> the supercell boundary share (1+cos(2πk₀N))/2 for the mesh offset k₀: on a Γ-centered mesh
!> they are equivalent, on a half-shifted mesh G and W are antiperiodic there and the images
!> cancel. All pairs share the phases exp(2πik·c), so batches of pairs are summed by two real
!> GEMMs.
!> \param bs_env ...
!> \param sigma_mesh ...
!> \param sigma_R ...
!> \param k_targets band k points in send-buffer order
!> \param plan cached native indices, image range, and off-mesh phases
!> \param fft lattice images of the local pairs
!> \param sigma_k ...
!> \param apply_cutoff use the W distance cutoff on the same centered images as the native FFT
! **************************************************************************************************
   SUBROUTINE band_self_energy(bs_env, sigma_mesh, sigma_R, k_targets, plan, fft, sigma_k, apply_cutoff)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      COMPLEX(KIND=dp), INTENT(IN)                       :: sigma_mesh(:, :, :)
      REAL(KIND=dp), INTENT(IN)                          :: sigma_R(:, :, :)
      INTEGER, INTENT(IN)                                :: k_targets(:)
      TYPE(sigma_projection_type), INTENT(IN)            :: plan
      TYPE(gw_pair_fft_work_type), INTENT(IN)            :: fft
      COMPLEX(KIND=dp), INTENT(OUT)                      :: sigma_k(:, :)
      LOGICAL, INTENT(IN)                                :: apply_cutoff

      INTEGER :: c1, c2, c3, first_c(3), i_c, i_col, i_first, i_local, i_off, i_pair, i_slot, &
         last_c(3), lower(3), n_c, n_off, n_pairs, native_iq, nmesh(3), shift(3), tied(3), &
         wrapped(3)
      INTEGER, ALLOCATABLE                               :: offmesh_col(:)
      REAL(KIND=dp)                                      :: angle, cutoff_squared, distance(3), &
                                                            weight
      REAL(KIND=dp), ALLOCATABLE                         :: cos_c(:, :), images(:, :), sin_c(:, :), &
                                                            sum_im(:, :), sum_re(:, :), xk(:, :)

      ALLOCATE (offmesh_col(SIZE(sigma_k, 2)))
      n_off = 0
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
      !$OMP SHARED(k_targets, plan, sigma_k, sigma_mesh) PRIVATE(i_col, native_iq)
      DO i_col = 1, SIZE(sigma_k, 2)
         native_iq = plan%mesh_index(k_targets(i_col))
         IF (native_iq > 0) sigma_k(:, i_col) = sigma_mesh(:, 1, native_iq)
      END DO
      !$OMP END PARALLEL DO
      DO i_col = 1, SIZE(sigma_k, 2)
         IF (plan%mesh_index(k_targets(i_col)) > 0) CYCLE
         n_off = n_off + 1
         offmesh_col(n_off) = i_col
      END DO
      IF (n_off == 0) RETURN

      nmesh = bs_env%kpoints_scf_desymm%nkp_grid
      lower = -nmesh/2
      cutoff_squared = -1.0_dp
      IF (apply_cutoff .AND. bs_env%ri_rs%cutoff_radius_v_w > 0.0_dp) THEN
         cutoff_squared = bs_env%ri_rs%cutoff_radius_v_w**2
      END IF
      first_c = plan%first_image
      last_c = plan%last_image
      n_c = SIZE(plan%phase_cos, 1)
      ALLOCATE (xk(3, n_off), cos_c(n_c, n_off), sin_c(n_c, n_off))
      DO i_off = 1, n_off
         i_col = k_targets(offmesh_col(i_off))
         i_slot = plan%offmesh_slot(i_col)
         xk(:, i_off) = bs_env%kpoints_DOS%xkp(:, i_col)
         cos_c(:, i_off) = plan%phase_cos(:, i_slot)
         sin_c(:, i_off) = plan%phase_sin(:, i_slot)
      END DO

      !$OMP PARALLEL DEFAULT(NONE) &
      !$OMP SHARED(bs_env, cutoff_squared, cos_c, first_c, last_c, lower, n_c, n_off, nmesh) &
      !$OMP SHARED(fft, offmesh_col, plan, sigma_k, sigma_R, sin_c, xk) &
      !$OMP PRIVATE(angle, c1, c2, c3, distance, i_c, i_first, i_local, i_off, i_pair, images, n_pairs, shift, &
      !$OMP         sum_im, sum_re, tied, weight, wrapped)
      ALLOCATE (images(n_c, pair_batch_size), sum_re(pair_batch_size, n_off), sum_im(pair_batch_size, n_off))
      !$OMP DO SCHEDULE(DYNAMIC)
      DO i_first = 1, SIZE(sigma_R, 1), pair_batch_size
         n_pairs = MIN(pair_batch_size, SIZE(sigma_R, 1) - i_first + 1)
         DO i_pair = 1, n_pairs
            i_local = i_first + i_pair - 1
            shift = fft%image_shift(:, i_local)
            tied = INT(fft%image_tie(:, i_local))
            i_c = 0
            DO c3 = first_c(3), last_c(3)
               DO c2 = first_c(2), last_c(2)
                  DO c1 = first_c(1), last_c(1)
                     i_c = i_c + 1
                     images(i_c, i_pair) = 0.0_dp
                     weight = plan%image_weights(c1 - first_c(1) + 1, 1, tied(1))* &
                              plan%image_weights(c2 - first_c(2) + 1, 2, tied(2))* &
                              plan%image_weights(c3 - first_c(3) + 1, 3, tied(3))
                     IF (weight == 0.0_dp) CYCLE
                     IF (cutoff_squared > 0.0_dp) THEN
                        distance = fft%displacement(:, i_local) - MATMUL(bs_env%hmat, REAL(shift + [c1, c2, c3], dp))
                        IF (SUM(distance**2) > cutoff_squared) CYCLE
                     END IF
                     wrapped = MODULO(shift + [c1, c2, c3] - lower, nmesh) + lower
                     images(i_c, i_pair) = weight*sigma_R(i_local, 1, 1 + wrapped(3) - lower(3) + &
                                                          nmesh(3)*(wrapped(2) - lower(2) + nmesh(2)*(wrapped(1) - lower(1))))
                  END DO
               END DO
            END DO
         END DO
         CALL dgemm('T', 'N', n_pairs, n_off, n_c, 1.0_dp, images, n_c, cos_c, n_c, 0.0_dp, sum_re, pair_batch_size)
         CALL dgemm('T', 'N', n_pairs, n_off, n_c, 1.0_dp, images, n_c, sin_c, n_c, 0.0_dp, sum_im, pair_batch_size)
         DO i_off = 1, n_off
            DO i_pair = 1, n_pairs
               angle = twopi*DOT_PRODUCT(xk(:, i_off), REAL(fft%image_shift(:, i_first + i_pair - 1), dp))
               sigma_k(i_first + i_pair - 1, offmesh_col(i_off)) = &
                  EXP(CMPLX(0.0_dp, angle, KIND=dp))*CMPLX(sum_re(i_pair, i_off), sum_im(i_pair, i_off), KIND=dp)
            END DO
         END DO
      END DO
      !$OMP END DO
      DEALLOCATE (images, sum_re, sum_im)
      !$OMP END PARALLEL
      DEALLOCATE (cos_c, offmesh_col, sin_c, xk)
   END SUBROUTINE band_self_energy

! **************************************************************************************************
!> \brief Prepare the common unordered-pair geometry and persistent two-real R2K input panels.
!> The first χ K2R stores its real fields in these panels; the last K2R replaces them with
!> the weighted product. Cell filtering is applied after the global Green norms are known.
!> \param bs_env RI-RS grid points and cell, periodicity, k mesh; for RI_RS_RPA the grid of the
!>        first geometry
!> \param cells canonical physical cells
!> \param first_col first grid column of the batch of unordered pairs
!> \param last_col last grid column of the batch
!> \param env ranks sharing the k points and the grid pairs of the batch
!> \param plan cached geometry, coefficients, and next-FFT input
!> \param apply_cutoff apply the configured W distance cutoff to the centered product images
!> \param q_indices requested output q points
!> \param q_partner inversion partners in the native W mesh
! **************************************************************************************************
   SUBROUTINE prepare_pair_fft(bs_env, cells, first_col, last_col, env, plan, apply_cutoff, q_indices, q_partner)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: cells(:, :), first_col, last_col
      TYPE(mp_para_env_type), INTENT(IN)                 :: env
      TYPE(gw_pair_fft_work_type), INTENT(INOUT), TARGET :: plan
      LOGICAL, INTENT(IN)                                :: apply_cutoff
      INTEGER, INTENT(IN), OPTIONAL                      :: q_indices(:), q_partner(:)

      INTEGER :: count, fft_count, first, first_empty, first_pair, half_shift(3), i, i_col, &
         i_extract, i_first, i_rank, i_time, ibatch, icell, idir, ik, il, ilp, iq, isource, &
         last_occupied, lower(3), n_extract, n_k, n_pairs, n_rank, n_round, n_segments, ngrid, &
         nmesh(3), pair_first, pair_last, partner, partner_native, partner_output, rank_end, &
         reflected(3), row_first, row_last, width
      INTEGER(KIND=int_8)                                :: n_batch_pairs, nfft_grid, pairs_before, &
                                                            spectrum_columns
      INTEGER, ALLOCATABLE :: extract_partner(:), extract_q(:), grid_linear(:), &
         input_to_native(:), native_to_input(:), partner_linear(:), q_position(:)
      LOGICAL                                            :: tie(3)
      REAL(KIND=dp)                                      :: cutoff_squared, energy_tolerance, &
                                                            started, tau, total_started
      REAL(KIND=dp), ALLOCATABLE                         :: fractional_grid(:, :)
      TYPE(gw_pair_fft_batch_type), POINTER              :: batch

      IF (fft_profile_enabled) total_started = m_walltime()
      CPASSERT(.NOT. ALLOCATED(plan%batches))
      ngrid = bs_env%ri_rs%n_grid_points
      nmesh = bs_env%kpoints_scf_desymm%nkp_grid
      lower = -nmesh/2
      ! GW uses the same native reciprocal mesh for Green functions, χ and W.
      IF (.NOT. ALL(bs_env%kpoints_chi_eps_W%xkp(:, 1:bs_env%nkp_scf_desymm) == bs_env%kpoints_scf_desymm%xkp)) THEN
         CPABORT('GW lattice transforms require one native reciprocal mesh')
      END IF
      n_k = bs_env%nkp_scf_desymm
      n_rank = env%num_pe

      ! The batch holds the pairs of the columns first_col, ..., last_col of the packed triangle.
      pairs_before = INT(first_col - 1, int_8)*first_col/2
      n_batch_pairs = INT(last_col, int_8)*(last_col + 1)/2 - pairs_before
      plan%k_batch = pair_exchange_width(n_batch_pairs, n_k, n_rank)
      CALL grid_pair_blocks(INT(n_batch_pairs), n_rank, plan%pair_counts, plan%pair_displs)
      first_pair = INT(pairs_before) + plan%pair_displs(env%mepos) + 1
      n_pairs = plan%pair_counts(env%mepos)
      plan%first_col = first_col
      plan%last_col = last_col
      plan%first_pair = first_pair
      ! Columns and destination blocks partition the same packed batch. Only a column
      ! or rank boundary can begin a new segment, so the map is linear in its columns + n_rank.
      ALLOCATE (plan%column_segments(first_col:last_col + 1), plan%segments(last_col - first_col + 1 + n_rank))
      i_rank = 0
      n_segments = 0
      pair_first = 1
      DO i_col = first_col, last_col
         plan%column_segments(i_col) = n_segments + 1
         pair_last = pair_first + i_col - 1
         DO WHILE (i_rank < n_rank)
            rank_end = plan%pair_displs(i_rank) + plan%pair_counts(i_rank)
            row_first = MAX(pair_first, plan%pair_displs(i_rank) + 1) - pair_first + 1
            row_last = MIN(pair_last, rank_end) - pair_first + 1
            IF (row_first <= row_last) THEN
               n_segments = n_segments + 1
               plan%segments(n_segments) = pair_segment_type(i_rank, row_first, row_last, &
                                                             pair_first + (row_first - 1) - plan%pair_displs(i_rank) - 1)
            END IF
            IF (rank_end > pair_last) EXIT
            i_rank = i_rank + 1
         END DO
         IF (i_col < last_col) pair_first = pair_last + 1
      END DO
      plan%column_segments(last_col + 1) = n_segments + 1
      ALLOCATE (input_to_native(n_k), native_to_input(n_k), plan%green_source(n_k))
      i_extract = 0
      ! Receive contiguous source-rank blocks; the inverse FFT owns the resulting k permutation.
      DO i_first = 1, n_k, n_rank*plan%k_batch
         n_round = MIN(n_rank*plan%k_batch, n_k - i_first + 1)
         DO i_rank = 0, n_rank - 1
            DO ik = i_first + i_rank, i_first + n_round - 1, n_rank
               i_extract = i_extract + 1
               input_to_native(i_extract) = ik
               native_to_input(ik) = i_extract
               plan%green_source(i_extract) = i_extract
            END DO
         END DO
      END DO
      CPASSERT(i_extract == n_k)
      ALLOCATE (plan%product_phase(SIZE(cells, 2)))
      CALL k_grid_to_cell_prepare(plan%inverse, bs_env%kpoints_scf_desymm%xkp(:, input_to_native), nmesh, cells, &
                                  cell_phase_forward=plan%product_phase)
      CPASSERT(ALL(plan%inverse%nfft == nmesh([3, 2, 1])))
      CPASSERT(ALLOCATED(plan%inverse%k_partner))
      IF (PRESENT(q_partner)) THEN
         ALLOCATE (plan%q_source(n_k))
         CALL compact_q_slots(q_partner, n_rank, plan%q_slot)
         DO isource = 1, n_k
            ik = input_to_native(isource)
            plan%q_source(isource) = native_to_input(MIN(ik, q_partner(ik)))
         END DO
      END IF
      ! For the scalar KS problem H(-k)=H(k)* and S(-k)=S(k)*. Its spectral
      ! projectors give G(-k,τ)=G(k,τ)* when the weights and selected subspaces
      ! agree. Eigenvalue updates in evGW0 may give the two points different weights.
      IF (bs_env%gw_flavour == G0W0 .AND. bs_env%n_spin == 1 .AND. .NOT. bs_env%do_soc) THEN
         ASSOCIATE (energies => bs_env%gwkp_env%eigenvalues_G(:, :, 1))
            CALL occupied_and_empty_band_range(bs_env, energies, 1, last_occupied, first_empty)
            DO isource = 1, n_k
               partner = plan%inverse%k_partner(isource)
               IF (partner <= isource) CYCLE
               ik = input_to_native(isource)
               partner_native = input_to_native(partner)
               energy_tolerance = 1024.0_dp*EPSILON(1.0_dp)* &
                                  MAX(1.0_dp, MAXVAL(ABS(energies(:, ik))), MAXVAL(ABS(energies(:, partner_native))))
               IF (MAXVAL(ABS(energies(:, ik) - energies(:, partner_native))) > energy_tolerance) CYCLE
               IF (last_occupied > 0 .AND. last_occupied < first_empty .AND. first_empty <= bs_env%n_ao) THEN
                  ! A projector cannot select part of a degenerate eigenspace.
                  IF (energies(first_empty, ik) - energies(last_occupied, ik) <= 2.0_dp*energy_tolerance) CYCLE
               END IF
               ! a band whose weight in build_green_pairs changes between ε - tolerance and ε + tolerance
               DO i_time = 1, bs_env%num_time_freq_points
                  tau = ABS(bs_env%time_frequency_grid%imaginary_time(i_time))
                  IF (ANY((green_function_half_exponent(bs_env, energies(:, ik) - energy_tolerance - bs_env%e_fermi(1), &
                                                        tau) < bs_env%stabilize_exp) .NEQV. &
                          (green_function_half_exponent(bs_env, energies(:, ik) + energy_tolerance - bs_env%e_fermi(1), &
                                                        tau) < bs_env%stabilize_exp)) .OR. &
                      ANY((green_function_half_exponent(bs_env, bs_env%e_fermi(1) - energies(:, ik) - energy_tolerance, &
                                                        tau) < bs_env%stabilize_exp) .NEQV. &
                          (green_function_half_exponent(bs_env, bs_env%e_fermi(1) - energies(:, ik) + energy_tolerance, &
                                                        tau) < bs_env%stabilize_exp))) EXIT
               END DO
               IF (i_time <= bs_env%num_time_freq_points) CYCLE
               plan%green_source(partner) = isource
               plan%green_reuses = plan%green_reuses + 1
            END DO
         END ASSOCIATE
      END IF
      ! The packed forward transform keeps its factor of 1/2 for the two-real unpacking.
      plan%product_phase(:) = plan%product_phase/(2.0_dp*grid_pair_stencil_denominator)
      half_shift = MODULO(NINT(2.0_dp*REAL(nmesh, dp)*bs_env%kpoints_scf_desymm%xkp(:, 1)), 2)
      ! Forward FFT extraction follows the requested q order, independently of the inverse input layout.
      n_extract = n_k
      IF (PRESENT(q_indices)) THEN
         IF (ANY(q_indices < 1 .OR. q_indices > n_k)) THEN
            CPABORT('Invalid GW FFT output q indices')
         END IF
         n_extract = SIZE(q_indices)
      END IF
      ! GNU Fortran can give nested vector subscripts a zero lower bound in ALLOCATE(SOURCE=...).
      ALLOCATE (grid_linear(n_extract), partner_linear(n_extract))
      DO iq = 1, n_extract
         ik = iq
         IF (PRESENT(q_indices)) ik = q_indices(iq)
         isource = native_to_input(ik)
         grid_linear(iq) = plan%inverse%k_slot(isource)
         partner_linear(iq) = plan%inverse%k_slot(plan%inverse%k_partner(isource))
      END DO
      CPASSERT(SIZE(cells, 2, KIND=int_8) == PRODUCT(INT(nmesh, int_8)))
      ALLOCATE (plan%mirror_cell(SIZE(cells, 2)), plan%diagonal(n_pairs))
      ALLOCATE (plan%image_shift(3, n_pairs), plan%image_tie(3, n_pairs), plan%displacement(3, n_pairs))
      DO icell = 1, SIZE(cells, 2)
         isource = 1 + cells(3, icell) - lower(3) + &
                   nmesh(3)*(cells(2, icell) - lower(2) + nmesh(2)*(cells(1, icell) - lower(1)))
         IF (isource /= icell) CPABORT('GW product needs canonical cells')
         reflected = MODULO(-cells(:, icell) - lower, nmesh) + lower
         plan%mirror_cell(icell) = 1 + reflected(3) - lower(3) + &
                                   nmesh(3)*(reflected(2) - lower(2) + nmesh(2)*(reflected(1) - lower(1)))
      END DO
      ALLOCATE (fractional_grid(3, ngrid))
      fractional_grid(:, :) = MATMUL(bs_env%ri_rs%cell%h_inv, bs_env%ri_rs%grid_points)
      IF (bs_env%ri_rs%use_grid_and_ri_of_first_geometry) THEN
         ! RI_RS_RPA, later geometries of an MD or optimisation: the cells of every pair are those
         ! of the first geometry, moved by the lattice vector by which a grid point was folded back
         ! into the cell since then
         ASSOCIATE (first_geometry => bs_env%ri_rs%fractional_grid_first_geometry( &
                    :, bs_env%ri_rs%grid_point_input_order))
            fractional_grid(:, :) = first_geometry + ANINT(fractional_grid - first_geometry)
         END ASSOCIATE
      END IF
      DO idir = 1, 3
         IF (bs_env%periodic(idir) == 0) fractional_grid(idir, :) = 0.0_dp
      END DO
      nfft_grid = PRODUCT(INT(plan%inverse%nfft, int_8))
      width = MAX(1, k_grid_to_cell_panel_width(plan%inverse, INT(n_pairs, int_8), fft_panel_bytes, real_output=.TRUE.))
      CPASSERT(nfft_grid*width <= HUGE(0))
      ALLOCATE (extract_q(n_extract), extract_partner(n_extract), SOURCE=0)
      spectrum_columns = 0_int_8
      ! When both q and -q are requested, one unpack produces both output columns.
      ALLOCATE (q_position(INT(nfft_grid)), SOURCE=0)
      DO ik = 1, SIZE(grid_linear)
         CPASSERT(q_position(grid_linear(ik)) == 0)
         q_position(grid_linear(ik)) = ik
      END DO
      n_extract = 0
      DO ik = 1, SIZE(grid_linear)
         partner_output = q_position(partner_linear(ik))
         IF (partner_output > 0 .AND. partner_output < ik) CYCLE
         n_extract = n_extract + 1
         extract_q(n_extract) = ik
         IF (partner_output /= ik) extract_partner(n_extract) = partner_output
      END DO
      DEALLOCATE (q_position)
      IF (fft_profile_enabled) THEN
         DO i_extract = 1, n_extract
            ik = extract_q(i_extract)
            spectrum_columns = spectrum_columns + MERGE(1_int_8, 2_int_8, grid_linear(ik) == partner_linear(ik))
         END DO
      END IF

      plan%n_pairs = n_pairs
      plan%width = width
      plan%nmesh = nmesh
      plan%nfft_grid = nfft_grid
      plan%spectrum_columns = spectrum_columns
      cutoff_squared = -1.0_dp
      IF (apply_cutoff .AND. bs_env%ri_rs%cutoff_radius_v_w > 0.0_dp) THEN
         cutoff_squared = bs_env%ri_rs%cutoff_radius_v_w**2
      END IF
      ALLOCATE (plan%batches((n_pairs + width - 1)/width))
      DO first = 1, n_pairs, width
         count = MIN(width, n_pairs - first + 1)
         fft_count = (count + 1)/2
         ibatch = (first - 1)/width + 1
         batch => plan%batches(ibatch)
         IF (fft_profile_enabled) started = m_walltime()
         CALL fft_allocate(batch%input, [INT(nfft_grid)*fft_count])
         IF (fft_profile_enabled) plan%profile%seconds(3) = plan%profile%seconds(3) + m_walltime() - started
         IF (fft_profile_enabled) started = m_walltime()
         ALLOCATE (batch%weight(count, SIZE(cells, 2)))
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
         !$OMP SHARED(first, count, first_pair, fractional_grid, batch, bs_env, cells, nmesh, half_shift, cutoff_squared, plan) &
         !$OMP PRIVATE(i, il, ilp, tie, icell)
         DO i = 1, count
            CALL grid_pair_indices(first_pair + first + i - 2, il, ilp)
            plan%diagonal(first + i - 1) = il == ilp
            CALL grid_pair_shift(il, ilp, fractional_grid, plan%image_shift(:, first + i - 1), tie)
            plan%image_tie(:, first + i - 1) = MERGE(1_int_1, 0_int_1, tie)
            plan%displacement(:, first + i - 1) = bs_env%ri_rs%grid_points(:, il) - bs_env%ri_rs%grid_points(:, ilp)
            DO icell = 1, SIZE(cells, 2)
               batch%weight(i, icell) = INT(grid_pair_stencil_weight(cells(:, icell), plan%image_shift(:, first + i - 1), &
                                                                     tie, nmesh, half_shift, plan%displacement(:, first + i - 1), &
                                                                     bs_env%hmat, cutoff_squared), int_1)
            END DO
         END DO
         !$OMP END PARALLEL DO
         IF (fft_profile_enabled) plan%setup_seconds = plan%setup_seconds + m_walltime() - started
      END DO
      CALL MOVE_ALLOC(grid_linear, plan%grid_linear)
      CALL MOVE_ALLOC(partner_linear, plan%partner_linear)
      CALL MOVE_ALLOC(input_to_native, plan%input_to_native)
      ALLOCATE (plan%extract_q, SOURCE=extract_q(:n_extract))
      ALLOCATE (plan%extract_partner, SOURCE=extract_partner(:n_extract))
      IF (fft_profile_enabled) plan%profile%seconds(2) = m_walltime() - total_started - plan%profile%seconds(3)
   END SUBROUTINE prepare_pair_fft

! **************************************************************************************************
!> \brief Execute prepared pair-product panels after the global physical-cell filtering decision.
!> No real-space gather or packing pass is needed; active input panels are already in FFT order.
!> \param plan prepared geometry and product input
!> \param values_k compact unordered-pair output
!> \param cell_active full-cell mask from the global original-Green norms
!> \param profile_label χ or self-energy
!> \param values_R physical product retained for off-mesh self-energy projection
! **************************************************************************************************
   SUBROUTINE execute_pair_fft(plan, values_k, cell_active, profile_label, values_R)
      TYPE(gw_pair_fft_work_type), INTENT(INOUT), TARGET :: plan
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(OUT)          :: values_k(:, :, :)
      LOGICAL, INTENT(IN)                                :: cell_active(:)
      CHARACTER(LEN=*), INTENT(IN)                       :: profile_label
      REAL(KIND=dp), INTENT(INOUT), OPTIONAL             :: values_R(:, :, :)

      COMPLEX(KIND=dp)                                   :: result_a, result_b, spectrum_a, &
                                                            spectrum_b
      COMPLEX(KIND=dp), CONTIGUOUS, POINTER              :: fft_in(:), fft_out(:), input(:, :), &
                                                            output(:, :), scratch(:)
      INTEGER                                            :: count, fft_count, first, i, i_extract, &
                                                            ibatch, icell, ik, n_extract, nfft(3), &
                                                            nmesh(3), partner_output, unit_nr, &
                                                            width
      INTEGER(KIND=int_8)                                :: extract_reads, fft_transforms, &
                                                            nfft_grid, spectrum_columns
      INTEGER, POINTER                                   :: extract_partner(:), extract_q(:), &
                                                            grid_linear(:), partner_linear(:)
      REAL(KIND=dp)                                      :: elapsed, other_seconds, &
                                                            prepared_seconds, started, &
                                                            total_started
      TYPE(lattice_fft_profile_type), ALLOCATABLE        :: profile

      IF (fft_profile_enabled) total_started = m_walltime()
      CPASSERT(ALLOCATED(plan%batches))
      CPASSERT(SIZE(cell_active) == SIZE(plan%inverse%cell_slot))
      CPASSERT(SIZE(values_k, 1) == plan%n_pairs)
      CPASSERT(SIZE(values_k, 2) == 1)
      CPASSERT(SIZE(values_k, 3) == SIZE(plan%grid_linear))
      IF (fft_profile_enabled) THEN
         ALLOCATE (profile, SOURCE=plan%profile)
         prepared_seconds = SUM(profile%seconds(1:3))
      END IF
      nfft = plan%inverse%nfft
      nmesh = plan%nmesh
      nfft_grid = plan%nfft_grid
      width = plan%width
      n_extract = SIZE(plan%extract_q)
      spectrum_columns = plan%spectrum_columns
      grid_linear => plan%grid_linear
      partner_linear => plan%partner_linear
      extract_q => plan%extract_q
      extract_partner => plan%extract_partner
      fft_transforms = 0_int_8
      extract_reads = 0_int_8
      IF (fft_profile_enabled) started = m_walltime()
      CALL fft_allocate(scratch, [INT(nfft_grid)*((width + 1)/2)])
      IF (fft_profile_enabled) profile%seconds(3) = profile%seconds(3) + m_walltime() - started
      DO first = 1, plan%n_pairs, width
         count = MIN(width, plan%n_pairs - first + 1)
         fft_count = (count + 1)/2
         IF (fft_profile_enabled) fft_transforms = fft_transforms + INT(fft_count, int_8)
         ibatch = (first - 1)/width + 1
         IF (fft_profile_enabled) THEN
            profile%elements = profile%elements + INT(count, int_8)
            profile%batches = profile%batches + 1_int_8
            profile%tile_min = MIN(profile%tile_min, count)
            profile%tile_max = MAX(profile%tile_max, count)
         END IF
         fft_in => plan%batches(ibatch)%input
         fft_out => scratch
         input(1:fft_count, 1:INT(nfft_grid)) => fft_in
         IF (fft_profile_enabled) started = m_walltime()
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
         !$OMP SHARED(cell_active, input, plan, first, count, values_R) PRIVATE(icell)
         DO icell = 1, SIZE(cell_active)
            IF (cell_active(icell)) CYCLE
            input(:, plan%inverse%cell_slot(icell)) = z_zero
            IF (PRESENT(values_R)) values_R(first:first + count - 1, 1, icell) = 0.0_dp
         END DO
         !$OMP END PARALLEL DO
         IF (fft_profile_enabled) THEN
            profile%seconds(4) = profile%seconds(4) + m_walltime() - started
            profile%pair_major = .TRUE.
         END IF
         CALL lattice_fft_execute_pair_major(BWFFT, nfft, fft_count, fft_in, fft_out, profile)
         output(1:fft_count, 1:INT(nfft_grid)) => fft_in
         IF (fft_profile_enabled) started = m_walltime()
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
         !$OMP SHARED(values_k, output, grid_linear, partner_linear, first, count, fft_count) &
         !$OMP SHARED(n_extract, extract_q, extract_partner) &
         !$OMP PRIVATE(ik, partner_output, i, spectrum_a, spectrum_b, result_a, result_b)
         DO i_extract = 1, n_extract
            ik = extract_q(i_extract)
            partner_output = extract_partner(i_extract)
            ! The cached stencil packs Z=(F_a+i*F_b)/2. Extract with real
            ! additions/subtractions only; partner_linear includes the MP shift.
            IF (grid_linear(ik) == partner_linear(ik)) THEN
               !$OMP SIMD PRIVATE(spectrum_a)
               DO i = 1, count/2
                  spectrum_a = output(i, grid_linear(ik))
                  values_k(first + 2*i - 2, 1, ik) = CMPLX(2.0_dp*REAL(spectrum_a, dp), 0.0_dp, dp)
                  values_k(first + 2*i - 1, 1, ik) = CMPLX(2.0_dp*AIMAG(spectrum_a), 0.0_dp, dp)
               END DO
            ELSE IF (partner_output > 0) THEN
               !$OMP SIMD PRIVATE(spectrum_a, spectrum_b, result_a, result_b)
               DO i = 1, count/2
                  spectrum_a = output(i, grid_linear(ik))
                  spectrum_b = output(i, partner_linear(ik))
                  result_a = CMPLX(REAL(spectrum_a, dp) + REAL(spectrum_b, dp), &
                                   AIMAG(spectrum_a) - AIMAG(spectrum_b), dp)
                  result_b = CMPLX(AIMAG(spectrum_a) + AIMAG(spectrum_b), &
                                   REAL(spectrum_b, dp) - REAL(spectrum_a, dp), dp)
                  values_k(first + 2*i - 2, 1, ik) = result_a
                  values_k(first + 2*i - 1, 1, ik) = result_b
                  values_k(first + 2*i - 2, 1, partner_output) = CONJG(result_a)
                  values_k(first + 2*i - 1, 1, partner_output) = CONJG(result_b)
               END DO
            ELSE
               !$OMP SIMD PRIVATE(spectrum_a, spectrum_b)
               DO i = 1, count/2
                  spectrum_a = output(i, grid_linear(ik))
                  spectrum_b = output(i, partner_linear(ik))
                  values_k(first + 2*i - 2, 1, ik) = &
                     CMPLX(REAL(spectrum_a, dp) + REAL(spectrum_b, dp), AIMAG(spectrum_a) - AIMAG(spectrum_b), dp)
                  values_k(first + 2*i - 1, 1, ik) = &
                     CMPLX(AIMAG(spectrum_a) + AIMAG(spectrum_b), REAL(spectrum_b, dp) - REAL(spectrum_a, dp), dp)
               END DO
            END IF
            IF (MODULO(count, 2) /= 0) THEN
               ! The lone transform is also half-scaled; preserve its complex roundoff.
               values_k(first + count - 1, 1, ik) = 2.0_dp*output(fft_count, grid_linear(ik))
               IF (partner_output > 0) THEN
                  values_k(first + count - 1, 1, partner_output) = CONJG(values_k(first + count - 1, 1, ik))
               END IF
            END IF
         END DO
         !$OMP END PARALLEL DO
         IF (fft_profile_enabled) THEN
            profile%seconds(8) = profile%seconds(8) + m_walltime() - started
            extract_reads = extract_reads + INT(count/2, int_8)*spectrum_columns + &
                            INT(MODULO(count, 2), int_8)*INT(n_extract, int_8)
         END IF
      END DO

      IF (fft_profile_enabled) started = m_walltime()
      CALL fft_deallocate(scratch)
      unit_nr = 0
      IF (fft_profile_enabled) THEN
         profile%seconds(9) = m_walltime() - started
         elapsed = m_walltime() - total_started + prepared_seconds
         other_seconds = MAX(0.0_dp, elapsed - profile%seconds(4) - SUM(profile%seconds(5:8)))
         unit_nr = cp_logger_get_default_io_unit()
      END IF
      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T2,A)') 'R2K_FFT_PROFILE| GW unordered-pair panels; logger-rank wall seconds'
         WRITE (unit_nr, '(T2,A,A)') 'R2K_FFT_PROFILE| operation: ', profile_label
         WRITE (unit_nr, '(T2,A,L2)') 'R2K_FFT_PROFILE| input packed by K2R extraction: ', .TRUE.
         WRITE (unit_nr, '(T2,A,2I10)') 'R2K_FFT_PROFILE| active / full input cells: ', &
            SUM(MERGE(1, 0, cell_active)), SIZE(cell_active)
         WRITE (unit_nr, '(T2,A,3I10)') 'R2K_FFT_PROFILE| source shape: ', plan%n_pairs, 1, SIZE(cell_active)
         WRITE (unit_nr, '(T2,A,2I10)') 'R2K_FFT_PROFILE| extracted / full q points: ', &
            SIZE(values_k, 3), SIZE(plan%inverse%k_slot)
         WRITE (unit_nr, '(T2,A,2I10)') 'R2K_FFT_PROFILE| unpack q jobs / conjugate reuses: ', &
            n_extract, SIZE(values_k, 3) - n_extract
         WRITE (unit_nr, '(T2,A,2F14.6)') 'R2K_FFT_PROFILE| extract read/write [GB, logical]: ', &
            complex_bytes*REAL(extract_reads, dp)/bytes_per_GB, &
            complex_bytes*REAL(profile%elements, dp)*REAL(SIZE(values_k, 3), dp)/bytes_per_GB
         WRITE (unit_nr, '(T2,A)') 'R2K_FFT_PROFILE| pair-major FFT-X/plan includes the full 3D batched FFT'
         WRITE (unit_nr, '(T2,A,6I8)') 'R2K_FFT_PROFILE| grid / padded: ', nmesh, nfft
         WRITE (unit_nr, '(T2,A,L2)') 'R2K_FFT_PROFILE| two real pairs per complex FFT: ', .TRUE.
         WRITE (unit_nr, '(T2,A,2I16)') 'R2K_FFT_PROFILE| FFT transforms / real pairs: ', &
            fft_transforms, profile%elements
         WRITE (unit_nr, '(T2,A,2I16)') 'R2K_FFT_PROFILE| complex FFT elements / full: ', &
            nfft_grid*fft_transforms, nfft_grid*profile%elements
         WRITE (unit_nr, '(T2,A,2I16,2I8)') 'R2K_FFT_PROFILE| elements/batches/tile min/max: ', &
            profile%elements, profile%batches, profile%tile_min, profile%tile_max
         WRITE (unit_nr, '(T2,A,9F12.6)') 'R2K_FFT_PROFILE| init/geometry/buffers/fill/X/Y/Z/extract/release: ', profile%seconds
         WRITE (unit_nr, '(T2,A,F14.6)') 'R2K_FFT_PROFILE| stencil-setup (included in geometry): ', plan%setup_seconds
         WRITE (unit_nr, '(T2,A,I16)') 'R2K_FFT_PROFILE| cached real stencil [bytes]: ', &
            INT(int_1_size, int_8)*INT(plan%n_pairs, int_8)*SIZE(cell_active, KIND=int_8)
         WRITE (unit_nr, '(T2,A,L2)') 'R2K_FFT_PROFILE| reused stencil cache: ', plan%cache_hit
         WRITE (unit_nr, '(T2,A,5F12.6)') 'R2K_FFT_PROFILE| grid-fill/FFT+plan/extract/other/total: ', &
            profile%seconds(4), SUM(profile%seconds(5:7)), profile%seconds(8), other_seconds, elapsed
         WRITE (unit_nr, '(T2,A,F14.6)') 'R2K_FFT_PROFILE| total         ', elapsed
      END IF
      plan%profile = lattice_fft_profile_type()
      plan%setup_seconds = 0.0_dp
      plan%cache_hit = .TRUE.
   END SUBROUTINE execute_pair_fft

! **************************************************************************************************
!> \brief Cosine transform of one q block between imaginary time and frequency,
!>        X_PQ(q,j) = Σ_i T_ji Y_PQ(q,i), as one GEMM over all (P,Q).
!> \param block Y on input, X on output
!> \param transform T, the real minimax cosine transform in either direction
! **************************************************************************************************
   SUBROUTINE cosine_transform_ri_q(block, transform)
      TYPE(ri_q_matrix_block_type), INTENT(INOUT)        :: block
      REAL(KIND=dp), INTENT(IN)                          :: transform(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cosine_transform_ri_q'

      INTEGER                                            :: handle, n_elements
      REAL(KIND=dp), ALLOCATABLE                         :: values(:, :, :)

      CALL timeset(routineN, handle)

      ! T is real, so it transforms the real and imaginary parts in the real storage separately.
      CPASSERT(SIZE(transform, 2) == SIZE(block%values, 3))
      n_elements = SIZE(block%values, 1)*SIZE(block%values, 2)
      ALLOCATE (values(SIZE(block%values, 1), SIZE(block%values, 2), SIZE(transform, 1)))
      CALL dgemm('N', 'T', n_elements, SIZE(transform, 1), SIZE(transform, 2), 1.0_dp, block%values, &
                 n_elements, transform, SIZE(transform, 1), 0.0_dp, values, n_elements)
      CALL MOVE_ALLOC(values, block%values)

      CALL timestop(handle)

   END SUBROUTINE cosine_transform_ri_q

! **************************************************************************************************
!> \brief Count live real elements across independently allocated q blocks.
!> \param blocks ...
!> \return ...
! **************************************************************************************************
   FUNCTION ri_q_storage_elements(blocks) RESULT(nelements)
      TYPE(ri_q_matrix_block_type), INTENT(IN)           :: blocks(:)
      INTEGER(KIND=int_8)                                :: nelements

      INTEGER                                            :: iq

      nelements = 0_int_8
      DO iq = 1, SIZE(blocks)
         IF (ALLOCATED(blocks(iq)%values)) THEN
            nelements = nelements + SIZE(blocks(iq)%values, KIND=int_8)
         END IF
      END DO
   END FUNCTION ri_q_storage_elements

! **************************************************************************************************
!> \brief Transfer unordered grid pairs into bounded q batches and consume the Hermitian
!>        panels as Z(q)^H χ(q) Z(q), without expanding a full grid matrix.
!> \param fft_pairs Compact q columns in batch and destination order
!> \param para_env ...
!> \param fft Pair ownership and grid column segments of the batch
!> \param q_counts Number of representative q points owned by each rank
!> \param n_grid ...
!> \param n_aux ...
!> \param Z_q interpolation matrices at the q points owned by this rank, MOD(q,P)
!> \param chi_q accumulate the projected Hermitian matrices in compact local q order
!> \param i_time time slice of χ_q
!> \param batch_width Maximum q points per destination and exchange
!> \param n_workers OpenMP workers and panel workspaces
!> \param projection_seconds logger-rank projection wall time, excluding transfers
! **************************************************************************************************
   SUBROUTINE project_fft_pairs_to_chi(fft_pairs, para_env, fft, q_counts, n_grid, n_aux, &
                                       Z_q, chi_q, i_time, batch_width, n_workers, projection_seconds)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(IN), TARGET   :: fft_pairs(:, :, :)
      TYPE(mp_para_env_type), INTENT(IN)                 :: para_env
      TYPE(gw_pair_fft_work_type), INTENT(IN)            :: fft
      INTEGER, INTENT(IN)                                :: q_counts(0:), n_grid, n_aux
      COMPLEX(KIND=dp), INTENT(IN) :: Z_q(n_grid, n_aux, q_counts(para_env%mepos))
      TYPE(ri_q_matrix_block_type), INTENT(INOUT)        :: chi_q(:)
      INTEGER, INTENT(IN)                                :: i_time, batch_width, n_workers
      REAL(KIND=dp), INTENT(OUT)                         :: projection_seconds

      CHARACTER(LEN=*), PARAMETER :: routineN = 'project_fft_pairs_to_chi'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: chi_batch(:, :), panel(:, :), &
                                                            received(:), work(:, :)
      COMPLEX(KIND=dp), CONTIGUOUS, POINTER              :: sent(:)
      COMPLEX(KIND=dp), TARGET                           :: unused_send(1)
      INTEGER :: capacity, first_col, first_q, first_row, handle, i_column, i_job, i_needed, &
         i_rank, last_col, last_ri_panel, n_cols, n_local, n_rank, n_recv, n_rows, n_selected, &
         n_send
      REAL(KIND=dp)                                      :: started
      INTEGER :: send_displs(0:para_env%num_pe - 1), send_counts(0:para_env%num_pe - 1), &
         recv_displs(0:para_env%num_pe - 1), recv_counts(0:para_env%num_pe - 1)

      CALL timeset(routineN, handle)

      n_rank = para_env%num_pe
      n_local = SIZE(fft_pairs, 1)
      CPASSERT(SIZE(fft_pairs, 2) == 1)
      CPASSERT(SIZE(fft_pairs, 3) == SUM(q_counts))
      CPASSERT(SIZE(chi_q) == q_counts(para_env%mepos))
      CPASSERT(batch_width > 0)
      ! T = U^H Z has rows only in the grid columns of the batch.
      first_row = fft%first_col
      n_rows = fft%last_col - fft%first_col + 1
      capacity = MIN(batch_width, q_counts(para_env%mepos))
      ALLOCATE (received(MAX(1, SUM(fft%pair_counts)*capacity)), work(n_rows, MERGE(n_aux, 0, capacity > 0)), &
                chi_batch(MERGE(n_aux, 0, capacity > 0), n_aux))
      last_ri_panel = 1 + (n_aux - 1)/chi_ri_panel_cols*chi_ri_panel_cols
      unused_send = z_zero
      i_column = 0
      projection_seconds = 0.0_dp
      DO first_q = 1, MAXVAL(q_counts), batch_width
         n_selected = 0
         DO i_rank = 0, n_rank - 1
            n_send = MAX(0, MIN(batch_width, q_counts(i_rank) - first_q + 1))
            send_counts(i_rank) = n_local*n_send
            send_displs(i_rank) = n_local*n_selected
            n_selected = n_selected + n_send
         END DO
         sent => unused_send
         IF (n_local > 0) sent(1:n_local*n_selected) => fft_pairs(:, :, i_column + 1:i_column + n_selected)
         i_column = i_column + n_selected
         n_recv = MAX(0, MIN(batch_width, q_counts(para_env%mepos) - first_q + 1))
         recv_counts(:) = fft%pair_counts*n_recv
         recv_displs(:) = fft%pair_displs*n_recv
         CALL para_env%alltoall(sent, send_counts, send_displs, received, recv_counts, recv_displs)

         IF (n_recv == 0) CYCLE
         IF (fft_profile_enabled) started = m_walltime()
         !$OMP PARALLEL DEFAULT(NONE) IF(n_workers > 1) NUM_THREADS(n_workers) &
         !$OMP SHARED(chi_batch, chi_q, fft, first_q, first_row, i_time, last_ri_panel, n_aux, n_grid, n_recv, n_rows) &
         !$OMP SHARED(received, recv_displs, work, Z_q) &
         !$OMP PRIVATE(first_col, i_job, i_needed, last_col, n_cols, panel)
         ALLOCATE (panel(n_grid, MIN(n_grid, grid_pair_panel_cols)))
         DO i_job = 1, n_recv
            i_needed = first_q + i_job - 1
            ! Each column panel of U contributes disjoint rows of T=U^H Z.
            !$OMP DO SCHEDULE(STATIC, 1)
            DO first_col = fft%first_col, fft%last_col, grid_pair_panel_cols
               last_col = MIN(first_col + grid_pair_panel_cols - 1, fft%last_col)
               n_cols = last_col - first_col + 1
               CALL unpack_grid_pair_panel(fft, first_col, n_cols, i_job, received, recv_displs, panel)
               CALL zgemm('C', 'N', n_cols, n_aux, last_col, z_one, panel, n_grid, Z_q(1, 1, i_needed), n_grid, &
                          z_zero, work(first_col - first_row + 1, 1), n_rows)
            END DO
            !$OMP END DO
            ! The upper triangle of Z^H T + T^H Z in disjoint RI column blocks, added to the real storage.
            !$OMP DO SCHEDULE(DYNAMIC, 1)
            DO first_col = last_ri_panel, 1, -chi_ri_panel_cols
               n_cols = MIN(chi_ri_panel_cols, n_aux - first_col + 1)
               IF (first_col > 1) THEN
                  CALL zgemm('C', 'N', first_col - 1, n_cols, n_rows, z_one, Z_q(first_row, 1, i_needed), n_grid, &
                             work(1, first_col), n_rows, z_zero, chi_batch(1, first_col), n_aux)
                  CALL zgemm('C', 'N', first_col - 1, n_cols, n_rows, z_one, work, n_rows, &
                             Z_q(first_row, first_col, i_needed), n_grid, z_one, chi_batch(1, first_col), n_aux)
               END IF
               CALL zher2k('U', 'C', n_cols, n_rows, z_one, Z_q(first_row, first_col, i_needed), n_grid, &
                           work(1, first_col), n_rows, 0.0_dp, chi_batch(first_col, first_col), n_aux)
               CALL add_hermitian_columns_to_real(chi_batch, first_col, n_cols, chi_q(i_needed)%values(:, :, i_time))
            END DO
            !$OMP END DO
         END DO
         DEALLOCATE (panel)
         !$OMP END PARALLEL
         IF (fft_profile_enabled) projection_seconds = projection_seconds + m_walltime() - started
      END DO
      CPASSERT(i_column == SIZE(fft_pairs, 3))

      CALL timestop(handle)

   END SUBROUTINE project_fft_pairs_to_chi

! **************************************************************************************************
!> \brief Project a Hermitian interaction X(q), W(q,iτ) or the RI Coulomb interaction V(q), as
!> Z X Z^H on the grid pairs of the batch, then exchange its panels. Its columns l' of the batch
!> are Z (Z_l' X)^H, so X is applied to the rows of Z of the batch columns only.
!> D(q) and d(q) come from real-space real coefficients, so the RI fit obeys Z(-q)=Z(q)*.
!> Apply the same conjugation to the projected W after exchanging it with the grid-pair owners.
!> \param n_grid number of RI-RS grid points
!> \param n_RI number of RI functions
!> \param Z_q ...
!> \param interaction_q Compact local Hermitian matrices X(q) in real storage
!> \param itime ...
!> \param para_env ...
!> \param work shared geometry and exchange layout
!> \param fft_pairs ...
! **************************************************************************************************
   SUBROUTINE project_auxiliary_q_to_fft_pairs(n_grid, n_RI, Z_q, interaction_q, itime, para_env, work, &
                                               fft_pairs)
      INTEGER, INTENT(IN)                                :: n_grid, n_RI
      COMPLEX(KIND=dp), INTENT(IN)                       :: Z_q(n_grid, n_RI, *)
      TYPE(ri_q_matrix_block_type), INTENT(IN)           :: interaction_q(:)
      INTEGER, INTENT(IN)                                :: itime
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(gw_pair_fft_work_type), INTENT(IN)            :: work
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(OUT), TARGET  :: fft_pairs(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'project_auxiliary_q_to_fft_pairs'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: panel(:, :), sent(:), X_columns(:, :), &
                                                            ZX(:, :, :)
      INTEGER :: first_col, handle, i_first, i_q, i_z, n_aux_cols, n_cols, n_owned, n_pairs, n_q, &
         n_q_local, n_rank, n_round, n_rows, n_scheduled, n_threads, ri_block
      INTEGER, ALLOCATABLE                               :: jobs(:), recv_counts(:), recv_displs(:)

      CALL timeset(routineN, handle)

      n_q_local = SIZE(interaction_q)
      n_q = SIZE(fft_pairs, 3)
      n_rank = para_env%num_pe
      n_pairs = SUM(work%pair_counts)
      CPASSERT(SIZE(fft_pairs, 1) == work%pair_counts(para_env%mepos))
      CPASSERT(ALLOCATED(work%q_source))
      n_rows = work%last_col - work%first_col + 1
      ALLOCATE (sent(MAX(1, n_pairs*MIN(n_q_local, work%k_batch))), ZX(n_rows, n_RI, MIN(n_q_local, work%k_batch)), &
                jobs(work%k_batch), recv_counts(0:n_rank - 1), recv_displs(0:n_rank - 1))
      n_threads = 1
!$    n_threads = omp_get_max_threads()
      ri_block = MAX(64, (n_RI + n_threads - 1)/n_threads)

      DO i_first = 1, n_q, n_rank*work%k_batch
         n_round = MIN(n_rank*work%k_batch, n_q - i_first + 1)
         CALL pair_exchange_jobs(work, work%q_source, para_env, i_first, n_round, 1, &
                                 jobs, n_owned, n_scheduled, recv_counts, recv_displs)
         IF (n_scheduled == 0) CYCLE

         !$OMP PARALLEL DEFAULT(NONE) IF(n_owned > 0) &
         !$OMP SHARED(Z_q, ZX, interaction_q, itime, work, sent, jobs, n_owned, n_grid, n_RI, n_rows, ri_block) &
         !$OMP PRIVATE(first_col, i_q, i_z, n_aux_cols, n_cols, panel, X_columns)
         ALLOCATE (panel(n_grid, MIN(n_grid, grid_pair_panel_cols)), X_columns(n_RI, ri_block))
         !$OMP DO COLLAPSE(2) SCHEDULE(STATIC)
         DO i_q = 1, n_owned
            DO first_col = 1, n_RI, ri_block
               i_z = work%q_slot(jobs(i_q))
               n_aux_cols = MIN(ri_block, n_RI - first_col + 1)
               CALL hermitian_columns_from_real(interaction_q(i_z)%values(:, :, itime), first_col, n_aux_cols, X_columns)
               CALL zgemm('N', 'N', n_rows, n_aux_cols, n_RI, z_one, Z_q(work%first_col, 1, i_z), n_grid, &
                          X_columns, n_RI, z_zero, ZX(1, first_col, i_q), n_rows)
            END DO
         END DO
         !$OMP END DO
         !$OMP DO COLLAPSE(2) SCHEDULE(STATIC, 1)
         DO i_q = 1, n_owned
            DO first_col = work%first_col, work%last_col, grid_pair_panel_cols
               i_z = work%q_slot(jobs(i_q))
               n_cols = MIN(grid_pair_panel_cols, work%last_col - first_col + 1)
               CALL grid_pair_gemm_panel(n_grid, n_RI, first_col, n_cols, Z_q(:, :, i_z), &
                                         ZX(first_col - work%first_col + 1, 1, i_q), n_rows, panel)
               CALL pack_grid_pair_panel(work, first_col, n_cols, panel, n_owned, i_q, sent)
            END DO
         END DO
         !$OMP END DO
         DEALLOCATE (panel, X_columns)
         !$OMP END PARALLEL

         CALL exchange_pair_round(work, work%q_source, para_env, i_first, n_round, 1, &
                                  n_owned, sent, recv_counts, recv_displs, fft_pairs)
      END DO
      CALL restore_pair_conjugates(work%q_source, fft_pairs)

      CALL timestop(handle)

   END SUBROUTINE project_auxiliary_q_to_fft_pairs

! **************************************************************************************************
!> \brief ...
!> \param distributed ...
!> \param owner_matrix ...
!> \param group_env ...
!> \param root ...
!> \param n ...
! **************************************************************************************************
   SUBROUTINE set_owner_matrix(distributed, owner_matrix, group_env, root, n)
      TYPE(cp_cfm_type), INTENT(IN)                      :: distributed
      COMPLEX(KIND=dp), INTENT(IN)                       :: owner_matrix(:, :)
      TYPE(mp_para_env_type), INTENT(INOUT)              :: group_env
      INTEGER, INTENT(IN)                                :: root, n

      COMPLEX(KIND=dp), ALLOCATABLE                      :: column_block(:, :)
      INTEGER                                            :: first, width

      IF (group_env%mepos == root) THEN
         CPASSERT(ALL(SHAPE(owner_matrix) == [n, n]))
      END IF
      ALLOCATE (column_block(n, column_block_cols))
      DO first = 1, n, column_block_cols
         width = MIN(column_block_cols, n - first + 1)
         IF (group_env%mepos == root) column_block(:, 1:width) = owner_matrix(:, first:first + width - 1)
         CALL group_env%bcast(column_block(:, 1:width), root)
         CALL cp_cfm_set_submatrix(distributed, column_block(:, 1:width), &
                                   start_row=1, start_col=first)
      END DO
      DEALLOCATE (column_block)
   END SUBROUTINE set_owner_matrix

! **************************************************************************************************
!> \brief ...
!> \param distributed ...
!> \param owner_matrix ...
!> \param group_env ...
!> \param root ...
!> \param n ...
! **************************************************************************************************
   SUBROUTINE get_owner_matrix(distributed, owner_matrix, group_env, root, n)
      TYPE(cp_cfm_type), INTENT(IN)                      :: distributed
      COMPLEX(KIND=dp), INTENT(OUT)                      :: owner_matrix(:, :)
      TYPE(mp_para_env_type), INTENT(INOUT)              :: group_env
      INTEGER, INTENT(IN)                                :: root, n

      COMPLEX(KIND=dp), ALLOCATABLE                      :: column_block(:, :)
      INTEGER                                            :: first, width

      IF (group_env%mepos == root) THEN
         CPASSERT(ALL(SHAPE(owner_matrix) == [n, n]))
      END IF
      ALLOCATE (column_block(n, column_block_cols))
      DO first = 1, n, column_block_cols
         width = MIN(column_block_cols, n - first + 1)
         CALL cp_cfm_get_submatrix(distributed, column_block(:, 1:width), &
                                   start_row=1, start_col=first)
         IF (group_env%mepos == root) owner_matrix(:, first:first + width - 1) = column_block(:, 1:width)
      END DO
      DEALLOCATE (column_block)
   END SUBROUTINE get_owner_matrix

! **************************************************************************************************
!> \brief Number representative q points in native order within each cyclic owner.
!> \param q_partner ...
!> \param n_rank ...
!> \param q_slot local slot for each q, with zero for its omitted partner
! **************************************************************************************************
   SUBROUTINE compact_q_slots(q_partner, n_rank, q_slot)
      INTEGER, INTENT(IN)                                :: q_partner(:), n_rank
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: q_slot(:)

      INTEGER                                            :: iq, owner, counts(0:n_rank - 1)

      ALLOCATE (q_slot(SIZE(q_partner)), SOURCE=0)
      counts(:) = 0
      DO iq = 1, SIZE(q_partner)
         IF (q_partner(iq) < iq) CYCLE
         owner = MODULO(iq, n_rank)
         counts(owner) = counts(owner) + 1
         q_slot(iq) = counts(owner)
      END DO
   END SUBROUTINE compact_q_slots

! **************************************************************************************************
!> \brief Find -q in the same mesh for every q; q is its own partner where -q ≡ q.
!> \param xkp q points in fractional coordinates
!> \param q_partner index of -q for every q
! **************************************************************************************************
   SUBROUTINE minus_q_partners(xkp, q_partner)
      REAL(KIND=dp), INTENT(IN)                          :: xkp(:, :)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: q_partner(:)

      INTEGER                                            :: ikp, jkp
      REAL(KIND=dp)                                      :: q_sum(3)

      ALLOCATE (q_partner(SIZE(xkp, 2)), SOURCE=0)
      DO ikp = 1, SIZE(xkp, 2)
         DO jkp = 1, SIZE(xkp, 2)
            q_sum(:) = xkp(:, ikp) + xkp(:, jkp)
            IF (ALL(ABS(q_sum - ANINT(q_sum)) < eps_kpoint)) THEN
               q_partner(ikp) = jkp
               EXIT
            END IF
         END DO
         CPASSERT(q_partner(ikp) > 0)
      END DO
   END SUBROUTINE minus_q_partners

! **************************************************************************************************
!> \brief Partition MPI ranks into balanced contiguous q groups.
!> \param para_env ...
!> \param n_qgroups ...
!> \param my_qgroup ...
!> \param q_roots ...
! **************************************************************************************************
   SUBROUTINE grouped_w_partition(para_env, n_qgroups, my_qgroup, q_roots)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(IN)                                :: n_qgroups
      INTEGER, INTENT(OUT)                               :: my_qgroup
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: q_roots(:)

      INTEGER                                            :: i_first, i_group, i_last

      CPASSERT(n_qgroups > 0 .AND. n_qgroups <= para_env%num_pe)
      ALLOCATE (q_roots(n_qgroups))
      DO i_group = 0, n_qgroups - 1
         i_first = (para_env%num_pe*i_group)/n_qgroups
         i_last = (para_env%num_pe*(i_group + 1))/n_qgroups - 1
         q_roots(i_group + 1) = i_first
         IF (para_env%mepos >= i_first .AND. para_env%mepos <= i_last) my_qgroup = i_group
      END DO

   END SUBROUTINE grouped_w_partition

! **************************************************************************************************
!> \brief ...
!> \param matrices ...
!> \param blacs ...
!> \param matrix_struct ...
!> \param group_env ...
!> \param n ...
!> Construct block-cyclic matrices on the MPI ranks assigned to a q group.
! **************************************************************************************************
   SUBROUTINE grouped_w_create(matrices, blacs, matrix_struct, group_env, n)
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: matrices(n_w_matrices)
      TYPE(cp_blacs_env_type), POINTER                   :: blacs
      TYPE(cp_fm_struct_type), POINTER                   :: matrix_struct
      TYPE(mp_para_env_type), INTENT(INOUT), TARGET      :: group_env
      INTEGER, INTENT(IN)                                :: n

      CPASSERT(n > 0)
      CALL cp_blacs_env_create(blacs, group_env)
      CALL cp_fm_struct_create(matrix_struct, context=blacs, &
                               nrow_global=n, ncol_global=n)
      CALL cp_cfm_create(matrices(w_chi), matrix_struct)
      CALL cp_cfm_create(matrices(w_metric), matrix_struct)
      CALL cp_cfm_create(matrices(w_tmp), matrix_struct)
      CALL cp_cfm_create(matrices(w_dielectric), matrix_struct)
      CALL cp_cfm_create(matrices(w_output), matrix_struct)
   END SUBROUTINE grouped_w_create

! **************************************************************************************************
!> \brief ...
!> \param world ...
!> \param n ...
!> \param source_rank ...
!> \param destination_rank ...
!> \param source ...
!> \param destination ...
!> Transfer a matrix between world owners without a full-size communication buffer.
! **************************************************************************************************
   SUBROUTINE grouped_w_copy_matrix(world, n, source_rank, destination_rank, source, destination)
      TYPE(mp_para_env_type), INTENT(INOUT)              :: world
      INTEGER, INTENT(IN)                                :: n, source_rank, destination_rank
      COMPLEX(KIND=dp), INTENT(IN)                       :: source(:, :)
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: destination(:, :)

      INTEGER                                            :: first, last, sender, tag

      IF (source_rank == destination_rank) THEN
         IF (world%mepos == source_rank) destination = source
         RETURN
      END IF
      DO first = 1, n, column_block_cols
         last = MIN(first + column_block_cols - 1, n)
         IF (world%mepos == source_rank) THEN
            CALL world%send(source(:, first:last), destination_rank, 0)
         ELSE IF (world%mepos == destination_rank) THEN
            sender = source_rank
            tag = 0
            CALL world%recv(destination(:, first:last), sender, tag)
         END IF
      END DO
   END SUBROUTINE grouped_w_copy_matrix

! **************************************************************************************************
!> \brief Evaluate screened W with a distributed positive-definite dielectric inverse.
!> For ε=I+BᴴχB (GW: after the positive χ filter), Cholesky gives ε⁻¹.
!> Reuse K=M^-1 V^1/2 to form W=K(ε^-1-I)Kᴴ.
!> The Cholesky factor ε = UᴴU also gives the RPA integrand Tr[ln ε - ε + I] = Σ_P [2 ln U_PP - ε_PP + 1].
!> \param matrices distributed work matrices of grouped_w_create; w_metric holds K
!> \param group_env ranks of the q group
!> \param n number of RI functions
!> \param root rank in the group that holds χ and receives W
!> \param chi_owner χ_PQ(q,iω) on the root rank
!> \param cutoff eigenvalue threshold of the χ filter (GW only)
!> \param output_owner W on the root rank, only computed with compute_W
!> \param rpa_integrand Tr[ln ε - ε + I] on all ranks of the group
!> \param compute_W W is needed by GW and by the RPA derivatives; the RPA energy needs only the RPA
!>        integrand
!> \param do_gw GW drops the eigenvalues of χ below cutoff
! **************************************************************************************************
   SUBROUTINE grouped_w_solve(matrices, group_env, n, root, chi_owner, cutoff, output_owner, rpa_integrand, &
                              compute_W, do_gw)
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: matrices(n_w_matrices)
      TYPE(mp_para_env_type), INTENT(INOUT)              :: group_env
      INTEGER, INTENT(IN)                                :: n, root
      COMPLEX(KIND=dp), INTENT(IN)                       :: chi_owner(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: cutoff
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: output_owner(:, :)
      REAL(KIND=dp), INTENT(OUT)                         :: rpa_integrand
      LOGICAL, INTENT(IN)                                :: compute_W, do_gw

      COMPLEX(KIND=dp), ALLOCATABLE                      :: diag_eps(:), diag_U(:)
      INTEGER                                            :: info

      CPASSERT(root >= 0 .AND. root < group_env%num_pe)
      CALL set_owner_matrix(matrices(w_chi), chi_owner, group_env, root, n)

      ! Match the dense reference: symmetrize before each Hermitian eigensolve.
      CALL cp_cfm_transpose(matrices(w_chi), 'C', matrices(w_output))
      CALL cp_cfm_scale_and_add(CMPLX(0.5_dp, 0.0_dp, KIND=dp), matrices(w_chi), &
                                CMPLX(0.5_dp, 0.0_dp, KIND=dp), matrices(w_output))
      ! RPA keeps all eigenvalues: the neutralised χ' of compute_W0 has tiny negative eigenvalues,
      ! and dropping them would make E_c^RPA non-differentiable. ε stays positive definite
      ! (Cholesky check).
      IF (do_gw) CALL cp_cfm_power(matrices(w_chi), exponent=1.0_dp, threshold=cutoff)
      CALL parallel_gemm('C', 'N', n, n, n, z_one, matrices(w_metric), &
                         matrices(w_chi), z_zero, matrices(w_tmp))
      CALL parallel_gemm('N', 'N', n, n, n, z_one, matrices(w_tmp), &
                         matrices(w_metric), z_zero, matrices(w_dielectric))
      CALL cp_cfm_add_on_diag(matrices(w_dielectric), z_one)
      CALL cp_cfm_transpose(matrices(w_dielectric), 'C', matrices(w_output))
      CALL cp_cfm_scale_and_add(CMPLX(0.5_dp, 0.0_dp, KIND=dp), matrices(w_dielectric), &
                                CMPLX(0.5_dp, 0.0_dp, KIND=dp), matrices(w_output))
      ALLOCATE (diag_eps(n), diag_U(n))
      CALL cp_cfm_get_diag(matrices(w_dielectric), diag_eps)
      ! GW: χ is positive semidefinite after the eigenvalue filter, so ε = I + Kᴴ χ K has
      ! λ_min >= 1. RPA: χ is not filtered and may have tiny negative eigenvalues; the factorization
      ! below aborts if ε is not positive definite.
      CALL cp_cfm_cholesky_decompose(matrices(w_dielectric), info_out=info)
      IF (info /= 0) THEN
         CPABORT("Screened dielectric Cholesky factorization failed")
      END IF
      CALL cp_cfm_get_diag(matrices(w_dielectric), diag_U)
      rpa_integrand = SUM(2.0_dp*LOG(REAL(diag_U, dp)) - REAL(diag_eps, dp) + 1.0_dp)
      DEALLOCATE (diag_eps, diag_U)
      IF (.NOT. compute_W) RETURN
      CALL cp_cfm_cholesky_invert(matrices(w_dielectric), info_out=info)
      IF (info /= 0) CPABORT("Screened dielectric Cholesky inversion failed")
      CALL cp_cfm_uplo_to_full(matrices(w_dielectric), matrices(w_output), uplo='U')
      CALL cp_cfm_add_on_diag(matrices(w_dielectric), -z_one)
      ! With K=M^-1 V^1/2 and Hermitian M^-1, W=K(ε^-1-I)Kᴴ.
      ! The existing factor removes two matrix products at every later frequency.
      CALL parallel_gemm('N', 'N', n, n, n, z_one, matrices(w_metric), &
                         matrices(w_dielectric), z_zero, matrices(w_tmp))
      CALL parallel_gemm('N', 'C', n, n, n, z_one, matrices(w_tmp), &
                         matrices(w_metric), z_zero, matrices(w_output))
      CALL get_owner_matrix(matrices(w_output), output_owner, group_env, root, n)
   END SUBROUTINE grouped_w_solve

! **************************************************************************************************
!> \brief Release the distributed dielectric workspaces for a q-point group.
!> \param matrices Distributed matrix storage.
!> \param matrix_struct ...
!> \param blacs ...
! **************************************************************************************************
   SUBROUTINE grouped_w_release(matrices, matrix_struct, blacs)
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: matrices(n_w_matrices)
      TYPE(cp_fm_struct_type), POINTER                   :: matrix_struct
      TYPE(cp_blacs_env_type), POINTER                   :: blacs

      CALL cp_cfm_release(matrices(w_chi))
      CALL cp_cfm_release(matrices(w_metric))
      CALL cp_cfm_release(matrices(w_tmp))
      CALL cp_cfm_release(matrices(w_dielectric))
      CALL cp_cfm_release(matrices(w_output))
      CALL cp_fm_struct_release(matrix_struct)
      CALL cp_blacs_env_release(blacs)
   END SUBROUTINE grouped_w_release

! **************************************************************************************************
!> \brief Release all periodic RI-RS work data after the last quasiparticle iteration.
!> \param bs_env Band-structure environment owning the work data.
! **************************************************************************************************
   SUBROUTINE release_gw_work(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'release_gw_work'

      INTEGER                                            :: handle
      TYPE(gwkp_type), POINTER                           :: gwkp_env

      CALL timeset(routineN, handle)

      gwkp_env => bs_env%gwkp_env
      CALL mp_para_env_release(gwkp_env%group_env)
      IF (ALLOCATED(gwkp_env%eigenvalues_G)) DEALLOCATE (gwkp_env%eigenvalues_G)
      ! GW releases the AO images in the Γ-point contraction of W; RPA never contracts them.
      IF (ASSOCIATED(gwkp_env%gamma_corr_d)) CALL dbcsr_deallocate_matrix_set(gwkp_env%gamma_corr_d)
      IF (ASSOCIATED(gwkp_env%gamma_corr_h)) CALL dbcsr_deallocate_matrix_set(gwkp_env%gamma_corr_h)
      IF (ASSOCIATED(gwkp_env%gamma_corr_s)) CALL dbcsr_deallocate_matrix_set(gwkp_env%gamma_corr_s)
      IF (ASSOCIATED(gwkp_env%gamma_corr_index_to_cell)) DEALLOCATE (gwkp_env%gamma_corr_index_to_cell)
      IF (ASSOCIATED(gwkp_env%gamma_corr_cell_to_index)) DEALLOCATE (gwkp_env%gamma_corr_cell_to_index)
      DEALLOCATE (bs_env%gwkp_env)
      NULLIFY (gwkp_env)

      CALL timestop(handle)

   END SUBROUTINE release_gw_work

! **************************************************************************************************
!> \brief RI Coulomb interaction V(q) = K(q) K(q)^H from the Coulomb factors K(q) = M(q)^-1 V(q)^1/2,
!>        which Σx and E^EXX project on the grid pairs as Z K K^H Z^H.
!> \param factor_q K(q) of the q points of this rank
!> \param interaction_q K(q) K(q)^H in real storage, in the same q order
! **************************************************************************************************
   SUBROUTINE coulomb_factor_to_interaction(factor_q, interaction_q)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(IN)           :: factor_q(:, :, :)
      TYPE(ri_q_matrix_block_type), ALLOCATABLE, &
         INTENT(OUT)                                     :: interaction_q(:)

      COMPLEX(KIND=dp), ALLOCATABLE                      :: interaction(:, :)
      INTEGER                                            :: iq, n

      n = SIZE(factor_q, 1)
      ALLOCATE (interaction_q(SIZE(factor_q, 3)))
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) SHARED(factor_q, interaction_q, n) PRIVATE(interaction, iq)
      DO iq = 1, SIZE(factor_q, 3)
         ALLOCATE (interaction(n, n), interaction_q(iq)%values(n, n, 1))
         CALL zherk('U', 'N', n, n, 1.0_dp, factor_q(:, :, iq), n, 0.0_dp, interaction, n)
         interaction_q(iq)%values(:, :, 1) = 0.0_dp
         CALL add_hermitian_columns_to_real(interaction, 1, n, interaction_q(iq)%values(:, :, 1))
         DEALLOCATE (interaction)
      END DO
      !$OMP END PARALLEL DO
   END SUBROUTINE coulomb_factor_to_interaction

! **************************************************************************************************
!> \brief Fewest batches of grid columns of the packed pair triangle for Σx or Σc whose grid-pair
!>        arrays and exchange buffers fit into the free memory per rank. Each batch holds at least
!>        one full column, so at most (n_grid+1)/2 batches are formed; if these do not fit either,
!>        a warning is printed.
!> \param bs_env ...
!> \param gwkp_env stored q points and band projection
!> \param env ranks that share the grid pairs
!> \param quantity Σˣ or Σ_c(iτ), for the output
!> \return number of batches
! **************************************************************************************************
   FUNCTION self_energy_pair_batches(bs_env, gwkp_env, env, quantity) RESULT(n_batches)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(IN)                        :: gwkp_env
      TYPE(mp_para_env_type), INTENT(IN)                 :: env
      CHARACTER(LEN=*), INTENT(IN)                       :: quantity
      INTEGER                                            :: n_batches

      INTEGER                                            :: k_batch, max_batches, n_batch_cols, &
                                                            n_cells, n_grid, n_k, n_threads, &
                                                            previous_batches
      INTEGER(KIND=int_8)                                :: n_batch_pairs, n_pairs_total
      REAL(KIND=dp)                                      :: available_GB, budget, pair_bytes, peak, &
                                                            previous_peak

      n_threads = 1
!$    n_threads = omp_get_max_threads()
      n_grid = bs_env%ri_rs%n_grid_points
      n_k = bs_env%nkp_scf_desymm
      n_cells = PRODUCT(bs_env%kpoints_scf_desymm%nkp_grid)
      n_pairs_total = INT(n_grid, int_8)*(n_grid + 1)/2
      ! Per local pair: G(k), the FFT input, W(R) or V(R), Σ(R), stencil weights and lattice images
      pair_bytes = complex_bytes*REAL(n_k, dp) + real_bytes*REAL(n_k + 2*n_cells + 3, dp) + &
                   REAL(int_1_size*(n_cells + 3) + 3*STORAGE_SIZE(0)/8 + 1, dp)
      CALL mp_mem_avail_per_rank_GB(bs_env%para_env, available_GB)
      budget = budget_after_reserve(available_GB)
      max_batches = MAX(1, (n_grid + 1)/2)
      n_batches = 1
      previous_peak = HUGE(0.0_dp)
      DO
         ! A batch ends with a full column, so it holds at most n_grid pairs more than its share.
         n_batch_pairs = MIN(n_pairs_total, n_pairs_total/n_batches + n_grid)
         k_batch = pair_exchange_width(n_batch_pairs, n_k, env%num_pe)
         ! The first batch has the most grid columns c, the smallest c with c(c+1)/2 >= its pairs.
         n_batch_cols = MIN(n_grid, CEILING(SQRT(2.0_dp*REAL(n_batch_pairs, dp))) + 1)
         ! Pair arrays, the exchange of G and of Z X Z^H, Z X on the batch rows, the band
         ! projection, the scaled orbitals and Gram tiles of the threads, and the columns of X
         peak = pair_bytes*REAL((n_batch_pairs + env%num_pe - 1)/env%num_pe, dp) + &
                complex_bytes*REAL(n_batch_pairs, dp)*REAL(k_batch, dp) + &
                complex_bytes*REAL(n_batch_cols, dp)*REAL(bs_env%n_RI, dp)*REAL(MIN(SIZE(gwkp_env%Z_lP_q, 3), k_batch), dp) + &
                projection_workspace_bytes(n_grid, n_batch_pairs, env%num_pe, bs_env%nkp_bs_and_DOS, &
                                           SUM(gwkp_env%sigma_projection%counts), &
                                           COUNT(gwkp_env%sigma_projection%mesh_index == 0), &
                                           PRODUCT(bs_env%kpoints_scf_desymm%nkp_grid + 2), bs_env%n_ao, n_threads) + &
                complex_bytes*REAL(n_threads, dp)*REAL(n_grid, dp)*REAL(bs_env%n_ao + column_block_cols, dp) + &
                complex_bytes*REAL(bs_env%n_RI, dp)*REAL(MAX(bs_env%n_RI, 64*n_threads), dp) + &
                REAL(fft_panel_bytes, dp) + library_bytes
         CALL bs_env%para_env%max(peak)
         IF (peak <= budget .OR. n_batches == max_batches) EXIT
         ! More batches only repeat the per-batch work once the memory left is not held by the grid pairs.
         IF (previous_peak - peak < 0.01_dp*budget) THEN
            n_batches = previous_batches
            peak = previous_peak
            EXIT
         END IF
         previous_peak = peak
         previous_batches = n_batches
         n_batches = MIN(max_batches, 2*n_batches)
      END DO
      IF (peak > budget) THEN
         CPWARN("GW "//quantity//": estimated memory exceeds the available memory")
      END IF
      IF (bs_env%unit_nr > 0 .AND. n_batches > 1) THEN
         WRITE (bs_env%unit_nr, '(T2,A,T71,I10)') 'GW '//quantity//': batches of grid columns of the grid pairs', n_batches
      END IF
   END FUNCTION self_energy_pair_batches

! **************************************************************************************************
!> \brief Add the upper triangle of columns first_col, ..., first_col + n_cols - 1 of a Hermitian
!>        matrix A to its real storage (ri_q_matrix_block_type): Re A_PQ at (P,Q), Im A_PQ at (Q,P).
!> \param A Hermitian matrix; only the upper triangle of these columns is read
!> \param first_col first column
!> \param n_cols number of columns
!> \param A_real real storage of A
! **************************************************************************************************
   SUBROUTINE add_hermitian_columns_to_real(A, first_col, n_cols, A_real)
      COMPLEX(KIND=dp), INTENT(IN)                       :: A(:, :)
      INTEGER, INTENT(IN)                                :: first_col, n_cols
      REAL(KIND=dp), INTENT(INOUT)                       :: A_real(:, :)

      INTEGER                                            :: Q

      DO Q = first_col, first_col + n_cols - 1
         A_real(1:Q, Q) = A_real(1:Q, Q) + REAL(A(1:Q, Q), dp)
         A_real(Q, 1:Q - 1) = A_real(Q, 1:Q - 1) + AIMAG(A(1:Q - 1, Q))
      END DO
   END SUBROUTINE add_hermitian_columns_to_real

! **************************************************************************************************
!> \brief Columns first_col, ..., first_col + n_cols - 1 of a Hermitian matrix A from its real
!>        storage (ri_q_matrix_block_type): A_PQ = Re + i Im for P < Q and A_PQ = (A_QP)* for P > Q.
!> \param A_real real storage of A
!> \param first_col first column
!> \param n_cols number of columns
!> \param A_columns the columns of A
! **************************************************************************************************
   SUBROUTINE hermitian_columns_from_real(A_real, first_col, n_cols, A_columns)
      REAL(KIND=dp), INTENT(IN)                          :: A_real(:, :)
      INTEGER, INTENT(IN)                                :: first_col, n_cols
      COMPLEX(KIND=dp), INTENT(OUT)                      :: A_columns(:, :)

      INTEGER                                            :: j, n, Q

      n = SIZE(A_real, 1)
      DO j = 1, n_cols
         Q = first_col + j - 1
         A_columns(1:Q - 1, j) = CMPLX(A_real(1:Q - 1, Q), A_real(Q, 1:Q - 1), KIND=dp)
         A_columns(Q, j) = CMPLX(A_real(Q, Q), 0.0_dp, KIND=dp)
         A_columns(Q + 1:n, j) = CMPLX(A_real(Q, Q + 1:n), -A_real(Q + 1:n, Q), KIND=dp)
      END DO
   END SUBROUTINE hermitian_columns_from_real

! **************************************************************************************************
!> \brief Products H(p) Y(p) of the Hermitian grid matrices H_ll'(p) of the k or q points p from
!>        execute_pair_fft with grid vectors Y(p) of the owner of p: each point is sent to its
!>        owner, which adds the grid columns of the batch, H Y = U Y + Uᴴ Y with
!>        U = triu(H,1) + diag(H)/2 of unpack_grid_pair_panel.
!> \param fft_pairs H_ll'(p), indexed
!>        (grid pair of this rank, 1, point p in the order of mesh_points_in_exchange_order)
!> \param para_env parallel environment of the ranks that own the points
!> \param fft grid pairs and grid columns of the batch
!> \param counts number of points of each rank, indexed (rank), from 0
!> \param vectors Y(p), indexed (grid point l, vector, own point)
!> \param products H(p) Y(p) is added, same layout as vectors
! **************************************************************************************************
   SUBROUTINE add_grid_pair_matrices_times_vectors(fft_pairs, para_env, fft, counts, vectors, &
                                                   products)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(IN), TARGET   :: fft_pairs(:, :, :)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(gw_pair_fft_work_type), INTENT(IN)            :: fft
      INTEGER, INTENT(IN)                                :: counts(0:)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(IN), TARGET   :: vectors(:, :, :)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(INOUT), &
         TARGET                                          :: products(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'add_grid_pair_matrices_times_vectors'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: pair_columns(:, :), received(:)
      COMPLEX(KIND=dp), CONTIGUOUS, POINTER              :: products_job(:), sent(:), vectors_job(:)
      COMPLEX(KIND=dp), TARGET                           :: unused_send(1)
      INTEGER :: first_col, handle, i_rank, job, last_col, n_cols, n_grid, n_pairs_local, &
         n_points_sent, n_recv, n_sending_ranks, n_vectors, send_displs(0:para_env%num_pe - 1), &
         send_counts(0:para_env%num_pe - 1), recv_displs(0:para_env%num_pe - 1), &
         recv_counts(0:para_env%num_pe - 1)

      CALL timeset(routineN, handle)

      n_grid = SIZE(vectors, 1)
      n_vectors = SIZE(vectors, 2)
      n_pairs_local = SIZE(fft_pairs, 1)
      ! The MPI counts and displacements and the 1D views of one point below are default INTEGER.
      IF (INT(n_pairs_local, int_8)*para_env%num_pe > HUGE(0) .OR. &
          INT(n_grid, int_8)*n_vectors > HUGE(0)) THEN
         CALL cp_abort(__LOCATION__, &
                       "RI_RS_RPA forces and stress: the pairs of RI-RS grid points of one MPI "// &
                       "rank times the number of ranks, or the grid points times the number of "// &
                       "vectors, exceed 2^31.")
      END IF
      CPASSERT(SIZE(fft_pairs, 3) == SUM(counts))
      CPASSERT(SIZE(vectors, 3) == counts(para_env%mepos))
      ALLOCATE (received(MAX(1, SUM(fft%pair_counts))), &
                pair_columns(n_grid, MIN(n_grid, grid_pair_panel_cols)))
      unused_send = z_zero
      n_points_sent = 0
      DO job = 1, MAXVAL(counts)
         n_sending_ranks = 0
         DO i_rank = 0, para_env%num_pe - 1
            send_counts(i_rank) = MERGE(n_pairs_local, 0, counts(i_rank) >= job)
            send_displs(i_rank) = n_pairs_local*n_sending_ranks
            n_sending_ranks = n_sending_ranks + MERGE(1, 0, counts(i_rank) >= job)
         END DO
         sent => unused_send
         IF (n_pairs_local > 0) sent(1:n_pairs_local*n_sending_ranks) => &
            fft_pairs(:, :, n_points_sent + 1:n_points_sent + n_sending_ranks)
         n_points_sent = n_points_sent + n_sending_ranks
         n_recv = MERGE(1, 0, counts(para_env%mepos) >= job)
         recv_counts(:) = fft%pair_counts*n_recv
         recv_displs(:) = fft%pair_displs*n_recv
         CALL para_env%alltoall(sent, send_counts, send_displs, received, recv_counts, recv_displs)
         IF (n_recv == 0) CYCLE
         vectors_job(1:n_grid*n_vectors) => vectors(:, :, job)
         products_job(1:n_grid*n_vectors) => products(:, :, job)
         ! The rows of U Y overlap between the blocks of grid columns: the blocks are added one
         ! after the other.
         DO first_col = fft%first_col, fft%last_col, grid_pair_panel_cols
            last_col = MIN(first_col + grid_pair_panel_cols - 1, fft%last_col)
            n_cols = last_col - first_col + 1
            CALL unpack_grid_pair_panel(fft, first_col, n_cols, 1, received, recv_displs, &
                                        pair_columns)
            CALL zgemm('N', 'N', last_col, n_vectors, n_cols, z_one, pair_columns, n_grid, &
                       vectors_job(first_col:), n_grid, &
                       z_one, products_job, n_grid)
            CALL zgemm('C', 'N', n_cols, n_vectors, last_col, z_one, pair_columns, n_grid, &
                       vectors_job, n_grid, &
                       z_one, products_job(first_col:), n_grid)
         END DO
      END DO
      CPASSERT(n_points_sent == SIZE(fft_pairs, 3))
      DEALLOCATE (received, pair_columns)

      CALL timestop(handle)

   END SUBROUTINE add_grid_pair_matrices_times_vectors

! **************************************************************************************************
!> \brief Adds the frequency term j of the adjoints of K(q) = M⁻¹ V M⁻¹ and of the direct M(q)
!>        dependence of the neutralised χ' = χ + L0 e eᴴ - e Xᴴ - X eᴴ, e = M D c/|c|, X = M D a,
!>        a = M(0)⁻¹ X0, with the Bloch phases D_PP(q) = exp(i q.τ_A(P)) of the atoms. With the
!>        integrand c_j [ln det(I + χ' K) - Tr(χ' K)] and A = dE_c/dχ' = c_j [K (I + χ' K)⁻¹ - K]
!>        (W_PQ_tau, without 1/N_k), dE_c/dK = -χ'(A + c_j K)χ' and, for the e and X of this q,
!>        Tr[Γ dM] with Γ = Dc uᴴ + u (Dc)ᴴ - Da (A e)ᴴ - (A e) (Da)ᴴ, u = A (L0 e - X).
!>        On the owner of q = 0, χ_PQ(0,iω_j) is kept. The phases depend on the atom positions:
!>        with dD_PP = i q.dτ_A(P) D_PP,
!>        Tr[A dχ'] = Σ_P q.dτ_A(P) 2 Im[(Dc)_P* (M u)_P - (Da)_P* (M A e)_P],
!>        accumulated for both q and -q in leak_bloch_phase_gradient as the derivative with respect
!>        to the fractional atom coordinates. dE_c/dK is accumulated in the eigenbasis of
!>        M(q) = U λ Uᴴ, where K = f(λ) Uᴴ V U f(λ) with the regularized inverse eigenvalues f(λ).
!> \param bs_env q mesh, frequency weights w_j (c_j = w_j/(8π)), regularization of M
!> \param gwkp_env chi_q_frequency of the owned q; gamma_K, gamma_metric updated
!> \param ikp q index, owned by this rank
!> \param j_w frequency index
!> \param A_j A_PQ(q,iω_j) of compute_W0, including c_j, without 1/N_k
! **************************************************************************************************
   SUBROUTINE accumulate_metric_coulomb_adjoint(bs_env, gwkp_env, ikp, j_w, A_j)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(INOUT)                     :: gwkp_env
      INTEGER, INTENT(IN)                                :: ikp, j_w
      COMPLEX(KIND=dp), INTENT(IN)                       :: A_j(:, :)

      COMPLEX(KIND=dp), ALLOCATABLE                      :: A_e(:), a_q(:), c_q(:), chi(:, :), &
                                                            M_A_e(:), M_u(:), &
                                                            partial_product(:, :), &
                                                            screened_coulomb(:, :), u_vector(:)
      INTEGER                                            :: i, i_RI, ikp_local, j, n_RI
      REAL(KIND=dp)                                      :: q_multiplicity, weight
      REAL(KIND=dp), ALLOCATABLE                         :: f_lambda(:)

      n_RI = bs_env%n_RI
      ikp_local = gwkp_env%q_slot(ikp)
      q_multiplicity = MERGE(1.0_dp, 2.0_dp, gwkp_env%q_partner(ikp) == ikp)
      weight = bs_env%time_frequency_grid%frequency_weights(j_w)/(8.0_dp*pi)
      ALLOCATE (chi(n_RI, n_RI), screened_coulomb(n_RI, n_RI), partial_product(n_RI, n_RI), &
                u_vector(n_RI), A_e(n_RI), &
                f_lambda(n_RI), a_q(n_RI), c_q(n_RI), M_u(n_RI), M_A_e(n_RI))
      CALL hermitian_columns_from_real(gwkp_env%chi_q_frequency(ikp_local)%values(:, :, j_w), 1, &
                                       n_RI, chi)
      IF (ikp == zero_q_index(bs_env)) THEN
         IF (.NOT. ALLOCATED(gwkp_env%chi_zero)) THEN
            ALLOCATE (gwkp_env%chi_zero(n_RI, n_RI, bs_env%num_time_freq_points))
         END IF
         gwkp_env%chi_zero(:, :, j_w) = chi
      END IF
      ASSOCIATE (e => gwkp_env%leak_e(:, ikp_local), X => gwkp_env%leak_x(:, j_w, ikp_local), &
                 a => gwkp_env%leak_x_coefficients(:, j_w))
         CALL neutralise_fitted_pair_charge(gwkp_env%leak_l0(j_w), e, X, chi)
         chi(:, :) = 0.5_dp*(chi + CONJG(TRANSPOSE(chi)))
         ASSOCIATE (U => gwkp_env%metric_vectors(:, :, ikp_local), &
                    V => gwkp_env%coulomb_q(:, :, ikp_local))
            f_lambda(:) = regularized_inverse_eigenvalues( &
                          gwkp_env%metric_eigenvalues(:, ikp_local), bs_env%regularization_RI)
            ! χ' and A + c_j K in the eigenbasis of M, then dE_c/dK -= χ' (A + c_j K) χ'
            CALL zgemm('N', 'N', n_RI, n_RI, n_RI, z_one, chi, n_RI, U, n_RI, z_zero, &
                       partial_product, n_RI)
            CALL zgemm('C', 'N', n_RI, n_RI, n_RI, z_one, U, n_RI, partial_product, n_RI, z_zero, &
                       chi, n_RI)
            CALL zgemm('N', 'N', n_RI, n_RI, n_RI, z_one, A_j, n_RI, U, n_RI, z_zero, &
                       partial_product, n_RI)
            CALL zgemm('C', 'N', n_RI, n_RI, n_RI, z_one, U, n_RI, partial_product, n_RI, z_zero, &
                       screened_coulomb, n_RI)
            DO j = 1, n_RI
               DO i = 1, n_RI
                  screened_coulomb(i, j) = screened_coulomb(i, j) + &
                                           weight*f_lambda(i)*V(i, j)*f_lambda(j)
               END DO
            END DO
            CALL zgemm('N', 'N', n_RI, n_RI, n_RI, z_one, screened_coulomb, n_RI, chi, n_RI, &
                       z_zero, partial_product, n_RI)
            CALL zgemm('N', 'N', n_RI, n_RI, n_RI, -z_one, chi, n_RI, partial_product, n_RI, &
                       z_one, &
                       gwkp_env%gamma_K(:, :, ikp_local), n_RI)
         END ASSOCIATE
         A_e(:) = MATMUL(A_j, e)
         ! u = A (L0 e - X) of the header
         u_vector(:) = MATMUL(A_j, gwkp_env%leak_l0(j_w)*e - X)
         c_q(:) = gwkp_env%leak_bloch_phases(:, ikp_local)*gwkp_env%leak_charge_direction
         a_q(:) = gwkp_env%leak_bloch_phases(:, ikp_local)*a
         CALL zgerc(n_RI, n_RI, z_one, c_q, 1, u_vector, 1, &
                    gwkp_env%gamma_metric(:, :, ikp_local), n_RI)
         CALL zgerc(n_RI, n_RI, z_one, u_vector, 1, c_q, 1, &
                    gwkp_env%gamma_metric(:, :, ikp_local), n_RI)
         CALL zgerc(n_RI, n_RI, -z_one, a_q, 1, A_e, 1, gwkp_env%gamma_metric(:, :, ikp_local), &
                    n_RI)
         CALL zgerc(n_RI, n_RI, -z_one, A_e, 1, a_q, 1, gwkp_env%gamma_metric(:, :, ikp_local), &
                    n_RI)
         ASSOCIATE (vectors => gwkp_env%metric_vectors(:, :, ikp_local), &
                    lambda => gwkp_env%metric_eigenvalues(:, ikp_local))
            M_u(:) = MATMUL(vectors, lambda*MATMUL(CONJG(TRANSPOSE(vectors)), u_vector))
            M_A_e(:) = MATMUL(vectors, lambda*MATMUL(CONJG(TRANSPOSE(vectors)), A_e))
         END ASSOCIATE
         DO i_RI = 1, n_RI
            ASSOCIATE (gradient => &
                       gwkp_env%leak_bloch_phase_gradient(:, gwkp_env%ri_function_atom(i_RI)))
               gradient(:) = gradient + &
                             q_multiplicity*twopi*bs_env%kpoints_chi_eps_W%xkp(1:3, ikp)*2.0_dp* &
                             AIMAG(CONJG(c_q(i_RI))*M_u(i_RI) - CONJG(a_q(i_RI))*M_A_e(i_RI))
            END ASSOCIATE
         END DO
      END ASSOCIATE
      DEALLOCATE (chi, screened_coulomb, partial_product, u_vector, A_e, f_lambda, a_q, c_q, M_u, &
                  M_A_e)

   END SUBROUTINE accumulate_metric_coulomb_adjoint

! **************************************************************************************************
!> \brief Turn A(q,iω_j) = dE_c/dχ'(q,iω_j) of the solved q into dE_c/dχ(q,iτ_t).
!> χ' is the neutralised χ of compute_W0, χ'(q) = χ(q) + L0 e(q)e(q)ᴴ - e(q)X(q)ᴴ - X(q)e(q)ᴴ with
!> L0 = v0ᴴ χ(0) v0 and X(q) = M(q) D(q) M(0)⁻¹ χ(0) v0, so that χ(0) receives in addition
!> β v0 v0ᴴ - v0 yᴴ - y v0ᴴ, β = Σ_q e(q)ᴴ A(q) e(q), y = M(0)⁻¹ Σ_q D(q)ᴴ M(q) A(q) e(q), where
!> the q sum runs over the whole mesh and -q contributes the complex conjugate of q. Then
!> dE_c/dχ(q,iτ_t) = Σ_j c_jt dE_c/dχ(q,iω_j) with the cosine weights c_jt of χ(iτ) -> χ(iω).
!> If q = 0 is a mesh point, the adjoint of χ(0) is added to A(0); otherwise (even k meshes)
!> chi_zero_adjoint_without_mesh_point stores it for the k sum of compute_charge_leak_q0.
!> At finite temperature, the terms n = m of compute_charge_leak_q0 change L0_j and
!> X0_j through Ŷ = Z(0)ᴴ ρ and N. With
!> dE_c = (1/N_k) Σ_j [β_j dL0_j - 2 Re(y_jᴴ dX0_j)] (A without 1/N_k) this gives
!>
!>   dE_c = 2 Re(aᴴ dŶ) + b dN,   a = (t/N_k) Σ_j S_j (y_j - β_j v0),   b = (t²/N_k) Σ_j S_j β_j,
!>
!> S_j = Σ_t c_jt, stored as dE_c_d_fitted_density (a) and dE_c_d_sum_f_one_minus_f (b).
!> \param bs_env q mesh, cosine weights c_jt of the time-frequency grid, regularization of M
!> \param gwkp_env W_PQ_tau: A(q,iω_j) of the solved owned q on input, dE_c/dχ(q,iτ_t) on output;
!>        q_partner, q_slot
! **************************************************************************************************
   SUBROUTINE chi_adjoint_to_time(bs_env, gwkp_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(INOUT)                     :: gwkp_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'chi_adjoint_to_time'

      COMPLEX(KIND=dp), ALLOCATABLE :: A(:, :), A_e(:), adjoint_inverse(:, :), &
         adjoint_metric(:, :), c(:), chi_y(:), D_M_A_e(:), x0(:), y(:, :), y_metric(:, :), &
         y_prime(:, :)
      INTEGER                                            :: handle, ikp, ikp_local, iq_zero, j_w, &
                                                            n_RI, n_w, nkp, num_pe
      REAL(KIND=dp)                                      :: multiplicity
      REAL(KIND=dp), ALLOCATABLE                         :: beta(:), cosine_weight_sum(:)

      CALL timeset(routineN, handle)

      n_RI = bs_env%n_RI
      n_w = bs_env%num_time_freq_points
      nkp = bs_env%nkp_scf_desymm
      num_pe = bs_env%para_env%num_pe
      iq_zero = zero_q_index(bs_env)

      ALLOCATE (y(n_RI, n_w), y_prime(n_RI, n_w), y_metric(n_RI, n_w), A_e(n_RI), D_M_A_e(n_RI), &
                A(n_RI, n_RI), SOURCE=z_zero)
      ALLOCATE (beta(n_w), SOURCE=0.0_dp)
      IF (ALLOCATED(gwkp_env%density_f_one_minus_f)) THEN
         ALLOCATE (gwkp_env%dE_c_d_fitted_density(n_RI), SOURCE=z_zero)
         ! S_j = Σ_t c_jt of compute_charge_leak_q0
         ALLOCATE (cosine_weight_sum(n_w))
         cosine_weight_sum(:) = SUM(bs_env%time_frequency_grid%cosine_time_to_frequency, DIM=2)
      END IF
      DO ikp = 1, nkp
         IF (MODULO(ikp, num_pe) /= bs_env%para_env%mepos .OR. gwkp_env%q_slot(ikp) == 0) CYCLE
         ikp_local = gwkp_env%q_slot(ikp)
         multiplicity = MERGE(1.0_dp, 2.0_dp, gwkp_env%q_partner(ikp) == ikp)
         DO j_w = 1, n_w
            CALL hermitian_columns_from_real(gwkp_env%W_PQ_tau(ikp_local)%values(:, :, j_w), 1, &
                                             n_RI, A)
            A_e(:) = MATMUL(A, gwkp_env%leak_e(:, ikp_local))
            beta(j_w) = beta(j_w) + &
                        multiplicity*REAL(DOT_PRODUCT(gwkp_env%leak_e(:, ikp_local), A_e), dp)
            ! D(q)ᴴ M(q) A(q) e(q), the term of q in y' = M(0) y
            ASSOCIATE (U => gwkp_env%metric_vectors(:, :, ikp_local), &
                       lambda => gwkp_env%metric_eigenvalues(:, ikp_local))
               D_M_A_e(:) = CONJG(gwkp_env%leak_bloch_phases(:, ikp_local))* &
                            MATMUL(U, lambda*MATMUL(CONJG(TRANSPOSE(U)), A_e))
            END ASSOCIATE
            IF (gwkp_env%q_partner(ikp) == ikp) THEN
               y_prime(:, j_w) = y_prime(:, j_w) + D_M_A_e
            ELSE
               y_prime(:, j_w) = y_prime(:, j_w) + 2.0_dp*REAL(D_M_A_e, dp)
            END IF
         END DO
      END DO
      CALL bs_env%para_env%sum(beta)
      CALL bs_env%para_env%sum(y_prime)

      ! The adjoints of χ(0) and of M(0): on the owner of q = 0, or on every rank if q = 0 is not a
      ! mesh point
      IF (iq_zero == 0 .OR. MODULO(iq_zero, num_pe) == bs_env%para_env%mepos) THEN
         ! M(0) enters through v0 = M(0)⁻¹ c in L0 and X0 and through M(0)⁻¹ in
         ! X(q) = M(q) D(q) M(0)⁻¹ X0: Tr[G d(M(0)⁻¹)] with
         ! G = Σ_j β (c X0ᴴ + X0 cᴴ) - X0 y'ᴴ - y' X0ᴴ - c (χ(0) y)ᴴ - χ(0) y cᴴ,
         ! y' = Σ_q D(q)ᴴ M(q) A(q) e(q) = M(0) y. G is formed from the vectors in the eigenbasis of
         ! M(0) = U λ Uᴴ.
         ALLOCATE (adjoint_inverse(n_RI, n_RI), adjoint_metric(n_RI, n_RI), SOURCE=z_zero)
         ALLOCATE (chi_y(n_RI), c(n_RI), x0(n_RI))
         ASSOCIATE (U => gwkp_env%metric_zero_vectors, lambda => gwkp_env%metric_zero_eigenvalues)
            c(:) = MATMUL(CONJG(TRANSPOSE(U)), gwkp_env%leak_charge_direction)
            DO j_w = 1, n_w
               y_metric(:, j_w) = MATMUL(CONJG(TRANSPOSE(U)), y_prime(:, j_w))
               y(:, j_w) = MATMUL(U, y_metric(:, j_w)* &
                                  regularized_inverse_eigenvalues(lambda, bs_env%regularization_RI))
               IF (ALLOCATED(gwkp_env%dE_c_d_fitted_density)) THEN
                  gwkp_env%dE_c_d_fitted_density(:) = &
                     gwkp_env%dE_c_d_fitted_density + &
                     gwkp_env%exact_pair_charge/REAL(nkp, dp)*cosine_weight_sum(j_w)* &
                     (y(:, j_w) - beta(j_w)*gwkp_env%leak_charge_coefficients)
               END IF
               x0(:) = MATMUL(CONJG(TRANSPOSE(U)), gwkp_env%leak_x_zero(:, j_w))
               CALL zgerc(n_RI, n_RI, CMPLX(beta(j_w), 0.0_dp, dp), c, 1, x0, 1, adjoint_inverse, &
                          n_RI)
               CALL zgerc(n_RI, n_RI, CMPLX(beta(j_w), 0.0_dp, dp), x0, 1, c, 1, adjoint_inverse, &
                          n_RI)
               CALL zgerc(n_RI, n_RI, -z_one, x0, 1, y_metric(:, j_w), 1, adjoint_inverse, n_RI)
               CALL zgerc(n_RI, n_RI, -z_one, y_metric(:, j_w), 1, x0, 1, adjoint_inverse, n_RI)
            END DO
            ! Σ_j χ(0,iω_j) y_j
            IF (iq_zero == 0) THEN
               CALL chi_zero_adjoint_without_mesh_point(bs_env, gwkp_env, beta, y, chi_y)
            ELSE
               chi_y(:) = z_zero
               DO j_w = 1, n_w
                  chi_y(:) = chi_y + MATMUL(gwkp_env%chi_zero(:, :, j_w), y(:, j_w))
               END DO
               DEALLOCATE (gwkp_env%chi_zero)
            END IF
            chi_y(:) = MATMUL(CONJG(TRANSPOSE(U)), chi_y)
            CALL zgerc(n_RI, n_RI, -z_one, c, 1, chi_y, 1, adjoint_inverse, n_RI)
            CALL zgerc(n_RI, n_RI, -z_one, chi_y, 1, c, 1, adjoint_inverse, n_RI)
            CALL regularized_metric_inverse_adjoint(lambda, bs_env%regularization_RI, &
                                                    adjoint_inverse, adjoint_metric)
            adjoint_inverse(:, :) = adjoint_metric
            CALL transform_with_vectors(U, .FALSE., adjoint_inverse, adjoint_metric)
         END ASSOCIATE
         IF (iq_zero == 0) THEN
            CALL MOVE_ALLOC(adjoint_metric, gwkp_env%gamma_metric_zero)
         ELSE
            ikp_local = gwkp_env%q_slot(iq_zero)
            gwkp_env%gamma_metric(:, :, ikp_local) = gwkp_env%gamma_metric(:, :, ikp_local) + &
                                                     adjoint_metric
            DO j_w = 1, n_w
               A(:, :) = z_zero
               ASSOCIATE (v0 => gwkp_env%leak_charge_coefficients)
                  CALL zgerc(n_RI, n_RI, CMPLX(beta(j_w), 0.0_dp, dp), v0, 1, v0, 1, A, n_RI)
                  CALL zgerc(n_RI, n_RI, -z_one, v0, 1, y(:, j_w), 1, A, n_RI)
                  CALL zgerc(n_RI, n_RI, -z_one, y(:, j_w), 1, v0, 1, A, n_RI)
               END ASSOCIATE
               CALL add_hermitian_columns_to_real(A, 1, n_RI, &
                                                  gwkp_env%W_PQ_tau(ikp_local)%values(:, :, j_w))
            END DO
            DEALLOCATE (adjoint_metric)
         END IF
         DEALLOCATE (adjoint_inverse, chi_y, c, x0)
      END IF

      DO ikp = 1, nkp
         IF (MODULO(ikp, num_pe) /= bs_env%para_env%mepos .OR. gwkp_env%q_slot(ikp) == 0) CYCLE
         CALL cosine_transform_ri_q(gwkp_env%W_PQ_tau(gwkp_env%q_slot(ikp)), &
                                    TRANSPOSE(bs_env%time_frequency_grid%cosine_time_to_frequency))
      END DO

      IF (ALLOCATED(gwkp_env%dE_c_d_fitted_density)) THEN
         IF (iq_zero > 0) CALL bs_env%para_env%sum(gwkp_env%dE_c_d_fitted_density)
         gwkp_env%dE_c_d_sum_f_one_minus_f = gwkp_env%exact_pair_charge**2/REAL(nkp, dp)* &
                                             SUM(beta*cosine_weight_sum)
         DEALLOCATE (cosine_weight_sum)
      END IF

      DEALLOCATE (A, A_e, D_M_A_e, beta, y, y_prime, y_metric, gwkp_env%leak_charge_coefficients, &
                  gwkp_env%metric_zero_vectors, &
                  gwkp_env%metric_zero_eigenvalues)

      CALL timestop(handle)

   END SUBROUTINE chi_adjoint_to_time

! **************************************************************************************************
!> \brief Γ with Tr[G d(M^+)] = Tr[Γ dM] for the regularized inverse M^+ of
!>        regularized_metric_inverse, G and Γ in the eigenbasis of M
!>        (Daleckii-Krein plus dμ = ε Tr(dM)/n): Γ_ij = F_ij G_ij + δ_ij ε/n Σ_k G_kk ∂f(λ_k)/∂μ,
!>        F_ij = [f(λ_i) - f(λ_j)]/(λ_i - λ_j) = (μ² - λ_i λ_j)/[(λ_i² + μ²)(λ_j² + μ²)],
!>        ∂f/∂μ = -2μλ/(λ² + μ²)².
!> \param eigenvalues λ of M
!> \param relative_eps ε
!> \param adjoint_inverse G in the eigenbasis of M, only its Hermitian part enters
!> \param adjoint_matrix Γ in the eigenbasis of M
! **************************************************************************************************
   SUBROUTINE regularized_metric_inverse_adjoint(eigenvalues, relative_eps, adjoint_inverse, &
                                                 adjoint_matrix)
      REAL(KIND=dp), INTENT(IN)                          :: eigenvalues(:), relative_eps
      COMPLEX(KIND=dp), INTENT(IN)                       :: adjoint_inverse(:, :)
      COMPLEX(KIND=dp), INTENT(OUT)                      :: adjoint_matrix(:, :)

      INTEGER                                            :: i, j, n
      REAL(KIND=dp)                                      :: mu, mu_term

      n = SIZE(eigenvalues)
      mu = relative_eps*SUM(eigenvalues)/REAL(n, dp)
      mu_term = 0.0_dp
      DO i = 1, n
         mu_term = mu_term - REAL(adjoint_inverse(i, i), dp)*2.0_dp*mu*eigenvalues(i)/ &
                   (eigenvalues(i)**2 + mu**2)**2
      END DO
      DO j = 1, n
         DO i = 1, n
            adjoint_matrix(i, j) = 0.5_dp*(adjoint_inverse(i, j) + CONJG(adjoint_inverse(j, i)))* &
                                   (mu**2 - eigenvalues(i)*eigenvalues(j))/ &
                                   ((eigenvalues(i)**2 + mu**2)*(eigenvalues(j)**2 + mu**2))
         END DO
      END DO
      DO i = 1, n
         adjoint_matrix(i, i) = adjoint_matrix(i, i) + relative_eps*mu_term/REAL(n, dp)
      END DO

   END SUBROUTINE regularized_metric_inverse_adjoint

! **************************************************************************************************
!> \brief Even k meshes: the adjoint β_j v0 v0ᴴ - v0 y_jᴴ - y_j v0ᴴ of χ_PQ(q=0,iω_j)
!>        (chi_adjoint_to_time) for χ_PQ(0) = Z(0)ᴴ χ(0) Z(0) with the k sum χ(0) of
!>        chi_zero_times_grid_vectors. In imaginary time it is
!>        A0(iτ_t) = v0 (β_t v0 - y_t)ᴴ - y_t v0ᴴ
!>        with β_t = Σ_j c_jt β_j, y_t = Σ_j c_jt y_j and the cosine weights c_jt of χ(iτ) -> χ(iω).
!>        Stored are g = Z(0) v0, h_t = Z(0) y_t and β_t, which give the adjoint
!>        g (β_t g - h_t)ᴴ - h_t gᴴ of χ(0,iτ_t) on the grid for compute_rpa_theta, and
!>        R(q=0) = Σ_t χ(0,iτ_t) Z(0) A0(iτ_t) = Σ_t [χ g] (β_t v0 - y_t)ᴴ - [χ h_t] v0ᴴ,
!>        the right-hand side of the adjoint RI-RS equations at q = 0 with
!>        dE_c = (1/N_k) 2 Re Σ_lP R_lP(0)* dZ_lP(0).
!> \param bs_env RI-RS grid, number of RI functions, time-frequency grid with the cosine weights
!>        c_jt
!> \param gwkp_env chi_zero_adjoint_g, chi_zero_adjoint_h, chi_zero_adjoint_beta, chi_z_adjoint_zero
!>        are set
!> \param beta β_j, indexed (frequency point j)
!> \param y y_j, indexed (P, j)
!> \param chi_y Σ_j χ_PQ(0,iω_j) y_j = Z(0)ᴴ Σ_t χ(0,iτ_t) h_t, indexed (P)
! **************************************************************************************************
   SUBROUTINE chi_zero_adjoint_without_mesh_point(bs_env, gwkp_env, beta, y, chi_y)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(INOUT)                     :: gwkp_env
      REAL(KIND=dp), INTENT(IN)                          :: beta(:)
      COMPLEX(KIND=dp), INTENT(IN)                       :: y(:, :)
      COMPLEX(KIND=dp), INTENT(OUT)                      :: chi_y(:)

      COMPLEX(KIND=dp), ALLOCATABLE                      :: chi_vectors(:, :, :), vectors(:, :, :), &
                                                            y_tau(:, :)
      INTEGER                                            :: j_t, n_grid, n_RI, n_t

      n_grid = bs_env%ri_rs%n_grid_points
      n_RI = bs_env%n_RI
      n_t = bs_env%num_time_freq_points
      ALLOCATE (y_tau(n_RI, n_t), vectors(n_grid, 2, n_t))
      ALLOCATE (gwkp_env%chi_zero_adjoint_g(n_grid), gwkp_env%chi_zero_adjoint_h(n_grid, n_t), &
                gwkp_env%chi_zero_adjoint_beta(n_t))
      ASSOCIATE (Z_q_zero => gwkp_env%Z_lP_zero(:, 2:, 1), &
                 c_jt => bs_env%time_frequency_grid%cosine_time_to_frequency)
         gwkp_env%chi_zero_adjoint_beta(:) = MATMUL(beta, c_jt)
         y_tau(:, :) = MATMUL(y, c_jt)
         gwkp_env%chi_zero_adjoint_g(:) = MATMUL(Z_q_zero, gwkp_env%leak_charge_coefficients)
         CALL ZGEMM("N", "N", n_grid, n_t, n_RI, z_one, Z_q_zero, n_grid, y_tau, n_RI, z_zero, &
                    gwkp_env%chi_zero_adjoint_h, n_grid)
         DO j_t = 1, n_t
            vectors(:, 1, j_t) = gwkp_env%chi_zero_adjoint_g
            vectors(:, 2, j_t) = gwkp_env%chi_zero_adjoint_h(:, j_t)
         END DO
         CALL chi_zero_times_grid_vectors(bs_env, gwkp_env, vectors, chi_vectors)
         chi_y(:) = MATMUL(CONJG(TRANSPOSE(Z_q_zero)), SUM(chi_vectors(:, 2, :), DIM=2))
      END ASSOCIATE
      ALLOCATE (gwkp_env%chi_z_adjoint_zero(n_grid, n_RI), SOURCE=z_zero)
      ASSOCIATE (v0 => gwkp_env%leak_charge_coefficients)
         DO j_t = 1, n_t
            CALL zgerc(n_grid, n_RI, z_one, chi_vectors(:, 1, j_t), 1, &
                       gwkp_env%chi_zero_adjoint_beta(j_t)*v0 - y_tau(:, j_t), 1, &
                       gwkp_env%chi_z_adjoint_zero, n_grid)
            CALL zgerc(n_grid, n_RI, -z_one, chi_vectors(:, 2, j_t), 1, v0, 1, &
                       gwkp_env%chi_z_adjoint_zero, n_grid)
         END DO
      END ASSOCIATE
      DEALLOCATE (y_tau, vectors, chi_vectors)

   END SUBROUTINE chi_zero_adjoint_without_mesh_point

END MODULE gw_ri_rs_kp_utils
