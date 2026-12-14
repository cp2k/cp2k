!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Helpers shared by the GW drivers with RI-RS (molecules and periodic cells at the Γ-point):
!>        set-up of the periodic Γ-only drivers, memory estimates and the bookkeeping of evGW0.
! **************************************************************************************************
MODULE gw_utils_ri_rs
   USE cp_cfm_types,                    ONLY: cp_cfm_create,&
                                              cp_cfm_release
   USE cp_dbcsr_api,                    ONLY: dbcsr_get_info,&
                                              dbcsr_get_occupation
   USE cp_fm_struct,                    ONLY: cp_fm_struct_release,&
                                              cp_fm_struct_retain,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_release,&
                                              cp_fm_type
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_type
   USE cp_output_handling,              ONLY: cp_p_file,&
                                              cp_print_key_should_output
   USE gw_ri_rs_Gamma_q0_corr,          ONLY: gamma_corr_build_coulomb_maps,&
                                              gamma_corr_init,&
                                              gamma_corr_response,&
                                              gamma_corr_tail_operator
   USE gw_ri_rs_Gamma_q0_corr_kernels,  ONLY: gamma_corr_classify_atoms,&
                                              gamma_corr_n_tab_rem,&
                                              gamma_corr_tabulate
   USE input_constants,                 ONLY: evGW0,&
                                              ri_rs_Gamma_static_cohsex
   USE input_section_types,             ONLY: section_vals_type
   USE kinds,                           ONLY: dp,&
                                              int_8,&
                                              max_line_length
   USE message_passing,                 ONLY: mp_mem_avail_per_rank_GB,&
                                              mp_mem_used_per_rank_GB,&
                                              mp_print_mem_per_rank
   USE physcon,                         ONLY: evolt
   USE post_scf_bandstructure_types,    ONLY: post_scf_bandstructure_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE ri_rs_api,                       ONLY: rs_ao_ratio_of_kind
   USE ri_rs_gamma_dbcsr_matrices,      ONLY: choose_grid_block_batches,&
                                              count_elements_of_batch_template,&
                                              mask_grid_blocks_near_batch,&
                                              memory_of_grid_block_batch_GB
   USE ri_rs_setup,                     ONLY: build_ri_rs_grid_and_Z_lP_gamma
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'gw_utils_ri_rs'

   PUBLIC :: gamma_only_gamma_corr_setup, gamma_only_restore_work_matrices, gamma_only_setup, &
             init_evGW0, print_evGW0_band_edges, print_ri_rs_memory_estimate, &
             reset_and_clean_bs_env, update_eigenvalues_G

CONTAINS

! **************************************************************************************************
!> \brief Set-up of the periodic Γ-only RI-RS drivers: release of the unused work matrices, dense
!>        memory estimate, Γ-point correction set-up and RI-RS grid r_l, ϕ_µ(r_l) and Z_lP
!>        (gamma_corr_init, build_ri_rs_grid_and_Z_lP_gamma), panel memory estimate and peak
!>        estimate of the whole run.
!> \param qs_env QS environment
!> \param bs_env band-structure environment
!> \param fm_struct_ao AO x AO layout, retained here for gamma_only_restore_work_matrices
! **************************************************************************************************
   SUBROUTINE gamma_only_setup(qs_env, bs_env, fm_struct_ao)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct_ao

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'gamma_only_setup'

      INTEGER                                            :: handle
      REAL(KIND=dp)                                      :: dense_GB, panels_GB

      CALL timeset(routineN, handle)

      ! AO and RI work matrices of the generic set-up that the Γ-only drivers do not use
      CALL gamma_only_release_work_matrices(bs_env, fm_struct_ao)

      CALL gamma_only_memory_estimate(qs_env, bs_env, dense_GB)

      ! Γ-point correction: frequency set and wire, slab or bulk geometry (aborts for a cell that
      ! the correction does not support before the grid and the Z_lP fit are computed)
      CALL gamma_corr_init(bs_env)

      CALL build_ri_rs_grid_and_Z_lP_gamma(qs_env, bs_env)
      CALL print_ri_rs_memory_estimate(bs_env, panels_GB=panels_GB)

      CALL mp_print_mem_per_rank(bs_env%para_env, bs_env%unit_nr, &
                                 label='Memory per MPI process after computing Z_lP:')

      ! Peak of the whole run: the dense terms of the governing phase + the memory in use after
      ! the Z_lP fit (grids, ϕ, Z, setup matrices) + the χ/W/Σ panel term.
      CALL gamma_only_peak_estimate(bs_env, dense_GB, panels_GB)

      CALL timestop(handle)

   END SUBROUTINE gamma_only_setup

! **************************************************************************************************
!> \brief Releases the AO and RI work matrices of the generic GW set-up that the Γ-only RI-RS
!>        drivers do not use (fm_work_mo(2:), cfm_work_mo, cfm_work_mo_2, fm_Gocc, fm_Gvir,
!>        fm_RI_RI); fm_work_mo(1) is kept (G_occ_vir).
!> \param bs_env band-structure environment
!> \param fm_struct_ao AO x AO layout, retained here for gamma_only_restore_work_matrices
! **************************************************************************************************
   SUBROUTINE gamma_only_release_work_matrices(bs_env, fm_struct_ao)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct_ao

      INTEGER                                            :: i_work

      fm_struct_ao => bs_env%fm_work_mo(1)%matrix_struct
      CALL cp_fm_struct_retain(fm_struct_ao)
      DO i_work = 2, SIZE(bs_env%fm_work_mo)
         CALL cp_fm_release(bs_env%fm_work_mo(i_work))
      END DO
      CALL cp_cfm_release(bs_env%cfm_work_mo)
      CALL cp_cfm_release(bs_env%cfm_work_mo_2)
      CALL cp_fm_release(bs_env%fm_Gocc)
      CALL cp_fm_release(bs_env%fm_Gvir)
      CALL cp_fm_release(bs_env%fm_RI_RI)

   END SUBROUTINE gamma_only_release_work_matrices

! **************************************************************************************************
!> \brief Recreates the work matrices released by gamma_only_release_work_matrices and releases
!>        the retained AO x AO layout.
!> \param bs_env band-structure environment
!> \param fm_struct_ao AO x AO layout from gamma_only_release_work_matrices
! **************************************************************************************************
   SUBROUTINE gamma_only_restore_work_matrices(bs_env, fm_struct_ao)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct_ao

      INTEGER                                            :: i_work

      DO i_work = 2, SIZE(bs_env%fm_work_mo)
         CALL cp_fm_create(bs_env%fm_work_mo(i_work), fm_struct_ao)
      END DO
      CALL cp_cfm_create(bs_env%cfm_work_mo, fm_struct_ao)
      CALL cp_cfm_create(bs_env%cfm_work_mo_2, fm_struct_ao)
      CALL cp_fm_create(bs_env%fm_Gocc, fm_struct_ao)
      CALL cp_fm_create(bs_env%fm_Gvir, fm_struct_ao)
      CALL cp_fm_struct_release(fm_struct_ao)
      CALL cp_fm_create(bs_env%fm_RI_RI, bs_env%fm_struct_RI_RI)

   END SUBROUTINE gamma_only_restore_work_matrices

! **************************************************************************************************
!> \brief Γ-point head-and-wing correction set-up on the RI-RS grid route (step 5 of
!>        gw_calc_ri_rs_Gamma), on the frequency set of gamma_corr_init: the minimax
!>        ω_k (G0W0, evGW0) or ω = 0 (static COHSEX):
!>          V(0), ĉ, Π, F_density = M⁺_c Π V_b^(1/2), G_extern = V(0) Π V_b^(-1/2)
!>          S_αβ(iω) = Y_αβ − [Eᵀ B⁻¹ E]_αβ,  T_Pα(iω) = [G_extern B⁻¹ E]_Pα,  E = F_densityᵀ Zᵀ X
!>          1D, 2D: kernel tables over R;  3D: head constant, A and B tensors and the sphere-tail
!>          operator K = V^tr − V^E − ξ c cᵀ
!> \param qs_env QS environment
!> \param bs_env band-structure environment; χ_PQ(iτ) in bs_env%mat_chi_Gamma_tau
! **************************************************************************************************
   SUBROUTINE gamma_only_gamma_corr_setup(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gamma_only_gamma_corr_setup'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      ! check_gw_input admits PERIODIC X, Y, Z, XY, XZ, YZ or XYZ only and setup_kpoints_chi_eps_W sets
      ! the single-point mesh, so gamma_corr_init has switched the correction on.
      CPASSERT(bs_env%gamma_corr%enabled)
      ! V(0), c, Π, V_b^(±1/2) and the maps F_density = M⁺_c Π V_b^(1/2),
      ! G_extern = V(0) Π V_b^(-1/2) (Π = 1 in 3D), all as distributed n_RI x n_RI matrices.
      CALL gamma_corr_build_coulomb_maps(qs_env, bs_env)
      ! Head S_αβ(iω) = Y_αβ − [Eᵀ B⁻¹ E]_αβ, RI wing vector T_Pα(iω) = [G_extern B⁻¹ E]_Pα and
      ! the finite-q pair weights that give the head its |q| dependence.
      CALL gamma_corr_response(bs_env, qs_env, bs_env%mat_chi_Gamma_tau)
      ! 2D: cell integrals K_h(R,iω), K_w,α(R,iω) on a gamma_corr_n_tab_slab² mesh of in-plane
      ! minimum-image displacements R; 3D: head constant and the A, B tensors by quadrature;
      ! 1D: kernels K_1 .. K_5 (R,iω) on a table of its own size (n_tab is not used).
      CALL gamma_corr_tabulate(bs_env, qs_env=qs_env)
      ! From here on get_W_MIC may add ΔW to W_f (gamma_corr_add_folded_to_W asserts this).
      bs_env%gamma_corr%ready = .TRUE.
      ! 3D sphere-tail operator K = V^tr − V^E − ξ c cᵀ (built while gc%fm_V_zero exists), used
      ! in get_W_MIC. Not needed for a W read from file: the W restart files are written after
      ! the tail (and the 1D or 2D ΔW) has been added. Static COHSEX never reads W files.
      IF (bs_env%gamma_corr%bulk .AND. bs_env%gamma_corr%tail_3d .AND. &
          .NOT. bs_env%all_W_exist) THEN
         CALL gamma_corr_tail_operator(qs_env, bs_env, bs_env%gamma_corr%fm_K_tail)
      END IF

      CALL timestop(handle)

   END SUBROUTINE gamma_only_gamma_corr_setup

! **************************************************************************************************
!> \brief Memory estimate of the Γ-only RI-RS GW run per MPI process, printed before the RI-RS
!>        representation is built: peak = max(W step, Σ^c and QP step, Γ-point correction) + replicated
!>        arrays, with dense matrices in units of R = 8 n_RI²/n_proc and A = 8 n_AO²/n_proc bytes;
!>        aborts when it cannot fit. Static COHSEX (one frequency ω = 0, no Σ^c(iτ), no W files):
!>        Σ^c and QP step 2 R + (15 + 2 n_spin) A, X(iτ) and X(0) only, tables at one frequency.
!> \param qs_env QS environment, for the atoms (form-factor classes) and the input
!> \param bs_env band-structure environment
!> \param dense_GB the dense and replicated peak of the governing phase per process (GB)
! **************************************************************************************************
   SUBROUTINE gamma_only_memory_estimate(qs_env, bs_env, dense_GB)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(OUT)                         :: dense_GB

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gamma_only_memory_estimate'
      INTEGER, PARAMETER :: n_ao_dos_warn = 10000, n_tab_rem = gamma_corr_n_tab_rem, n_w_extra = 9
      REAL(KIND=dp), PARAMETER :: bytes_dp = 8.0_dp, eps_kp_duplicate = 1.0E-10_dp, &
         mem_fraction = 0.9_dp, to_GB = 1.0E-9_dp, W_restart_warn_GB = 100.0_dp

      CHARACTER(LEN=1024)                                :: msg
      INTEGER                                            :: handle, ikp, jkp, n_class, n_k, n_mo, &
                                                            n_occ, n_proc, n_t, n_t_max, n_vir, n_w
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atom_class, rep_atom
      LOGICAL                                            :: bulk, dos_default, duplicate, slab, &
                                                            static, write_W
      REAL(KIND=dp) :: A, corr_GB, d_grid, d_occ, d_vir, distributed_GB, mem_avail_GB, peak_GB, &
         qp_GB, qp_work, R, rem_GB, repl_GB, sig_GB, w_GB, W_restart_GB, w_work
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: d_class
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(section_vals_type), POINTER                   :: input

      CALL timeset(routineN, handle)

      n_proc = bs_env%para_env%num_pe
      n_t = bs_env%num_time_freq_points
      ! static COHSEX: the Γ-point correction at the single frequency ω = 0
      static = bs_env%gw_implementation == ri_rs_Gamma_static_cohsex
      n_w = n_t
      IF (static) n_w = 1
      n_mo = bs_env%n_mo_retained
      IF (n_mo <= 0) n_mo = bs_env%n_ao
      n_occ = MAXVAL(bs_env%n_occ(1:bs_env%n_spin))
      n_vir = n_mo - MINVAL(bs_env%n_occ(1:bs_env%n_spin))
      ! N_r = α N_AO grid points; α = RS_AO_RATIO is the same for every kind outside full-k GW
      d_grid = rs_ao_ratio_of_kind(bs_env%ri_rs, 1)*REAL(bs_env%n_ao, dp)
      d_occ = REAL(n_occ, dp)
      d_vir = REAL(n_vir, dp)
      ! the Γ-point correction is always on in this driver: wire (1D), slab (2D) or bulk (3D)
      ! version; the wire tables K_wire (≤ 4097 x 5 x n_t) are negligible
      slab = COUNT(bs_env%periodic == 1) == 2
      bulk = ALL(bs_env%periodic == [1, 1, 1])

      ! R and A in GB per process
      R = bytes_dp*REAL(bs_env%n_RI, dp)**2/REAL(n_proc, dp)*to_GB
      A = bytes_dp*REAL(bs_env%n_ao, dp)**2/REAL(n_proc, dp)*to_GB

      ! distinct k-points of the quasiparticle step and its work relative to the W step
      n_k = 0
      dos_default = .FALSE.
      IF (ASSOCIATED(bs_env%kpoints_DOS)) THEN
         DO ikp = 1, bs_env%kpoints_DOS%nkp
            duplicate = .FALSE.
            DO jkp = 1, ikp - 1
               IF (ALL(ABS(bs_env%kpoints_DOS%xkp(:, ikp) - bs_env%kpoints_DOS%xkp(:, jkp)) &
                       < eps_kp_duplicate)) duplicate = .TRUE.
            END DO
            IF (.NOT. duplicate) n_k = n_k + 1
         END DO
         dos_default = ANY(bs_env%nkp_grid_DOS_input < 0)
      END IF
      ! distributed dense matrices per phase
      w_GB = REAL(n_t + n_w_extra, dp)*R + REAL(2 + 3*bs_env%n_spin, dp)*A
      IF (static) THEN
         ! W_f(0), W_aux; G^occ, G^vir, Σ^c pair, Σ^x and Σ^c per spin; QP step: 6 real
         qp_GB = 2.0_dp*R + REAL(10 + 2*bs_env%n_spin, dp)*A
      ELSE
         qp_GB = REAL(n_t + 4, dp)*R + REAL(8 + 2*bs_env%n_spin + 2*n_k*bs_env%n_spin, dp)*A
      END IF
      IF (bulk) qp_GB = qp_GB + REAL(bs_env%n_spin + 1, dp)*A
      corr_GB = 11.0_dp*R + bytes_dp*(2.0_dp*d_grid*d_occ + REAL(bs_env%n_ao, dp)*d_occ + &
                                      3.0_dp*d_occ*d_vir)/REAL(n_proc, dp)*to_GB
      distributed_GB = MAX(w_GB, qp_GB, corr_GB)

      ! replicated arrays of the correction: X(iτ), X(iω) (static: X(0)) and the slab remainder tables
      IF (static) THEN
         repl_GB = 3.0_dp*d_grid*REAL(n_t + n_w, dp)*bytes_dp*to_GB
      ELSE
         repl_GB = 2.0_dp*3.0_dp*d_grid*REAL(n_t, dp)*bytes_dp*to_GB
      END IF
      rem_GB = 0.0_dp
      n_class = 0
      IF (slab) THEN
         CALL gamma_corr_classify_atoms(qs_env, n_class, atom_class, d_class, rep_atom)
         DEALLOCATE (atom_class, d_class, rep_atom)
         rem_GB = REAL(n_tab_rem**2, dp)*REAL(n_w, dp)* &
                  (REAL(n_class*(n_class + 1)/2, dp) + 2.0_dp*REAL(n_class, dp))*bytes_dp*to_GB
      END IF
      ! Σ^c_nn(k, ±iτ_j) at the distinct k-points, replicated (not in static COHSEX)
      sig_GB = 0.0_dp
      IF (.NOT. static) THEN
         sig_GB = 2.0_dp*REAL(n_t, dp)*REAL(bs_env%n_ao, dp)*REAL(n_k*bs_env%n_spin, dp)*bytes_dp*to_GB
      END IF
      repl_GB = repl_GB + sig_GB
      peak_GB = distributed_GB + repl_GB + rem_GB
      dense_GB = peak_GB

      ! Dense memory held during the panel contractions (the larger of the χ and Σ^c loops, plus
      ! the replicated arrays), reserved before choose_grid_block_batches sets the panel budget.
      bs_env%ri_rs%batch_reserve_GB = MAX(REAL(n_t, dp)*R + REAL(2 + 3*bs_env%n_spin, dp)*A, qp_GB) + &
                                      repl_GB + rem_GB

      qp_work = REAL(n_k, dp)*REAL(2*n_t + 2, dp)*8.0_dp*REAL(bs_env%n_ao, dp)**3
      w_work = 8.0_dp*REAL(n_t, dp)*REAL(bs_env%n_RI, dp)**3

      ! size of the W(iτ) restart files, if &PRINT%RESTART is active (static COHSEX writes none)
      logger => cp_get_default_logger()
      CALL get_qs_env(qs_env, input=input)
      write_W = BTEST(cp_print_key_should_output(logger%iter_info, input, &
                                                 'PROPERTIES%BANDSTRUCTURE%GW%PRINT%RESTART'), &
                      cp_p_file)
      IF (static) write_W = .FALSE.
      W_restart_GB = REAL(n_t, dp)*bytes_dp*REAL(bs_env%n_RI, dp)**2*to_GB

      CALL mp_mem_avail_per_rank_GB(bs_env%para_env, mem_avail_GB)

      IF (bs_env%unit_nr > 0) THEN
         WRITE (bs_env%unit_nr, '(T2,A)') 'Γ-only RI-RS GW memory estimate per MPI process:'
         WRITE (bs_env%unit_nr, '(T4,A,T69,F9.2,A)') &
            'Available memory per process (system)', mem_avail_GB, ' GB'
         WRITE (bs_env%unit_nr, '(T4,A,T69,F9.2,A)') &
            'W step, dense n_RI x n_RI and n_AO x n_AO matrices', w_GB, ' GB'
         WRITE (bs_env%unit_nr, '(T4,A,T69,F9.2,A)') &
            'Self-energy and quasiparticle step (dense)', qp_GB, ' GB'
         WRITE (bs_env%unit_nr, '(T4,A,T70,F9.2,A)') &
            'Γ-point correction: maps and response (dense)', corr_GB, ' GB'
         WRITE (bs_env%unit_nr, '(T4,A,T71,F9.2,A)') &
            'Replicated wing grid vectors X(iτ), X(iω)', repl_GB - sig_GB, ' GB'
         IF (slab) THEN
            WRITE (bs_env%unit_nr, '(T4,A,T71,I10)') 'Form-factor classes of the slab correction', &
               n_class
            WRITE (bs_env%unit_nr, '(T4,A,T69,F9.2,A)') &
               'Replicated zone-remainder tables', rem_GB, ' GB'
         END IF
         IF (.NOT. static) WRITE (bs_env%unit_nr, '(T4,A,T72,F9.2,A)') &
            'Replicated MO diagonals Σ^c_nn(k, ±iτ)', sig_GB, ' GB'
         WRITE (bs_env%unit_nr, '(T4,A,T71,I10)') &
            'Quasiparticle step: distinct band and DOS k-points', n_k
         ! candidate peaks, each with all replicated arrays; the larger one governs
         WRITE (bs_env%unit_nr, '(T4,A,T69,F9.2,A)') &
            'Estimated peak in the W step', w_GB + repl_GB + rem_GB, ' GB'
         WRITE (bs_env%unit_nr, '(T4,A,I0,A,T70,F9.2,A)') &
            'Estimated peak in the Σ^c and QP step (', n_k, ' k-points)', &
            qp_GB + repl_GB + rem_GB, ' GB'
         WRITE (bs_env%unit_nr, '(T4,A,T70,F9.2,A)') &
            'Estimated peak in the Γ-point correction', corr_GB + repl_GB + rem_GB, ' GB'
         IF (w_GB >= MAX(qp_GB, corr_GB)) THEN
            WRITE (bs_env%unit_nr, '(T4,A,T75,A)') 'Phase that sets the peak', 'W step'
         ELSE IF (qp_GB >= corr_GB) THEN
            WRITE (bs_env%unit_nr, '(T4,A,T71,A)') 'Phase that sets the peak', 'Σ^c and QP'
         ELSE
            WRITE (bs_env%unit_nr, '(T4,A,T74,A)') 'Phase that sets the peak', 'Γ corr.'
         END IF
         IF (.NOT. static) WRITE (bs_env%unit_nr, '(T4,A,T71,F8.1,A)') &
            'Quasiparticle step work relative to the W step', 100.0_dp*qp_work/MAX(w_work, 1.0_dp), ' %'
         IF (write_W) WRITE (bs_env%unit_nr, '(T4,A,T70,F9.2,A)') &
            'W(iτ) restart files, all written by one process', W_restart_GB, ' GB'
         WRITE (bs_env%unit_nr, '(A)') ' '
      END IF

      IF (write_W .AND. W_restart_GB > W_restart_warn_GB) THEN
         WRITE (msg, '(A,F0.1,A)') 'The W(iτ) restart files of this run take ', W_restart_GB, &
            ' GB and are written through one MPI process. Switch them off with '// &
            '&PROPERTIES&BANDSTRUCTURE&GW&PRINT&RESTART OFF if no restart is needed.'
         CPWARN(TRIM(msg))
      END IF

      IF (dos_default .AND. bs_env%n_ao > n_ao_dos_warn .AND. n_k > 1 .AND. .NOT. static) THEN
         WRITE (msg, '(A,I0,A)') 'DOS%KPOINTS is not set, so the default DOS mesh adds its k-points '// &
            'to the quasiparticle step (', n_k, ' distinct k-points in total), each a full pass '// &
            'over all Σ^c(iτ). For Γ-point results set &DOS KPOINTS 1 1 1 in &BANDSTRUCTURE.'
         CPWARN(TRIM(msg))
      END IF

      ! Abort on the certain part only: the n_RI² and n_AO² terms scale as 1/n_proc, the
      ! replicated arrays do not.
      IF (mem_avail_GB > 0.0_dp .AND. peak_GB > mem_fraction*mem_avail_GB) THEN
         ! W step: (n_t + n_w_extra) R + replicated ≤ mem_fraction × available
         n_t_max = INT((mem_fraction*mem_avail_GB - repl_GB - rem_GB)/R) - n_w_extra
         IF (mem_fraction*mem_avail_GB > repl_GB + rem_GB) THEN
            WRITE (msg, '(A,F0.1,A,F0.1,A,I0,A,I0,A)') &
               'The Γ-only RI-RS GW run needs about ', peak_GB, ' GB per MPI process (dense matrices '// &
               'and replicated arrays), but only ', mem_avail_GB, ' GB are available. The dense '// &
               'matrices are distributed: about ', &
               CEILING(REAL(n_proc, dp)*distributed_GB/(mem_fraction*mem_avail_GB - repl_GB - rem_GB)), &
               ' MPI processes with the same memory per process would fit (now ', n_proc, &
               '). Alternatively use fewer time points or fewer MPI processes per node.'
         ELSE
            WRITE (msg, '(A,F0.1,A,F0.1,A)') &
               'The Γ-only RI-RS GW run needs about ', peak_GB, ' GB per MPI process, but only ', &
               mem_avail_GB, ' GB are available, and the arrays replicated on every process alone '// &
               'do not fit: use fewer MPI processes per node or fewer time points.'
         END IF
         IF (n_t_max < n_t .AND. w_GB >= MAX(qp_GB, corr_GB)) THEN
            WRITE (msg, '(2A,I0,A)') TRIM(msg), ' The W step alone allows at most ', &
               MAX(n_t_max, 0), ' time points on this allocation.'
         END IF
         CPABORT(TRIM(msg))
      END IF

      CALL timestop(handle)

   END SUBROUTINE gamma_only_memory_estimate

! **************************************************************************************************
!> \brief Estimated peak memory of the Γ-only RI-RS GW run per MPI process, printed after the
!>        Z_lP fit: peak ≈ max(dense + in use after the fit + χ/W/Σ panels, in use after the fit
!>        + Z_lP fit bound). Aborts if it exceeds the available memory by more than 20 %.
!> \param bs_env band-structure environment
!> \param dense_GB dense and replicated peak of the governing phase (GB)
!> \param panels_GB panel term (GB)
! **************************************************************************************************
   SUBROUTINE gamma_only_peak_estimate(bs_env, dense_GB, panels_GB)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: dense_GB, panels_GB

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gamma_only_peak_estimate'
      REAL(KIND=dp), PARAMETER                           :: mem_abort_factor = 1.2_dp, &
                                                            to_GB = 1.0E-9_dp

      CHARACTER(LEN=1024)                                :: msg
      INTEGER                                            :: handle
      REAL(KIND=dp)                                      :: mem_avail_GB, mem_used_GB, peak_GB

      CALL timeset(routineN, handle)

      CALL mp_mem_avail_per_rank_GB(bs_env%para_env, mem_avail_GB)
      CALL mp_mem_used_per_rank_GB(bs_env%para_env, mem_used_GB)
      ! the larger of the panel phases and the Z_lP fit (ϕ_µ(r_l) inside the sphere, D_ll' and d_lP on
      ! every rank; 0 if Z_lP was read from file)
      peak_GB = MAX(dense_GB + mem_used_GB + panels_GB, &
                    mem_used_GB + bs_env%ri_rs%fit_peak_bytes*to_GB)

      IF (bs_env%unit_nr > 0) THEN
         WRITE (bs_env%unit_nr, '(T2,A,T69,F9.2,A)') &
            'Estimated peak of the run per MPI process', peak_GB, ' GB'
         WRITE (bs_env%unit_nr, '(T4,A,T45,3F9.2)') '(dense, in use after Z_lP, panels)', &
            dense_GB, mem_used_GB, panels_GB
         WRITE (bs_env%unit_nr, '(A)') ' '
      END IF

      IF (mem_avail_GB > 0.0_dp .AND. peak_GB > mem_abort_factor*mem_avail_GB) THEN
         WRITE (msg, '(A,F0.1,A,F0.1,A,F0.1,A)') 'The Γ-only RI-RS GW run needs an estimated ', peak_GB, &
            ' GB per MPI process at its peak (dense matrices, memory in use after the Z_lP fit and '// &
            'the χ/W/Σ panels), more than ', mem_abort_factor, ' times the ', mem_avail_GB, &
            ' GB available. Use more MPI processes (nodes), fewer time points or fewer MPI processes per node.'
         CPABORT(TRIM(msg))
      END IF

      CALL timestop(handle)

   END SUBROUTINE gamma_only_peak_estimate

! **************************************************************************************************
!> \brief Estimates and prints per-process memory requirements for the RI-RS GW calculation.
!> \param bs_env ...
!> \param panels_GB (optional) the largest panel step of the χ and Σ steps per process (GB); a
!>        caller that asks for it (Γ-only RI-RS GW) prints and checks its own estimate of the
!>        χ, W and Σ steps, so the estimate of these steps is not printed here
! **************************************************************************************************
   SUBROUTINE print_ri_rs_memory_estimate(bs_env, panels_GB)

      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: panels_GB

      CHARACTER(LEN=*), PARAMETER :: routineN = 'print_ri_rs_memory_estimate'

      CHARACTER(LEN=max_line_length)                     :: msg
      INTEGER                                            :: handle, ipan, n_grid_total, n_procs, &
                                                            n_RI, n_t, pan_rows, pan_width
      INTEGER(KIND=int_8)                                :: nze_tmpl
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: pan_first, pan_last
      INTEGER, DIMENSION(:), POINTER                     :: r_blk_sizes
      LOGICAL                                            :: use_cutoff
      LOGICAL, ALLOCATABLE, DIMENSION(:)                 :: grid_used
      REAL(KIND=dp)                                      :: mem_AO_GB, mem_avail_GB, &
                                                            mem_chi_Sigma_GB, mem_pan_GB, &
                                                            mem_panels_GB, mem_RI_GB, mem_W_GB, &
                                                            mem_Z_lP_GB, nnz_row

      CALL timeset(routineN, handle)

      n_grid_total = bs_env%ri_rs%n_grid_points
      CALL dbcsr_get_info(bs_env%ri_rs%mat_phi_mu_l, row_blk_size=r_blk_sizes)
      CPASSERT(SUM(r_blk_sizes) == n_grid_total)
      n_RI = bs_env%n_RI
      n_procs = bs_env%para_env%num_pe

      ! Z_lP upper bound: dense n_grid × n_RI, distributed evenly across all ranks.
      ! The actual sparse Z_lP is smaller due to the per-atom locality cutoff.
      mem_Z_lP_GB = REAL(n_grid_total, dp)*REAL(n_RI, dp)*8.0_dp/ &
                    REAL(n_procs, dp)*1.0E-9_dp

      ! Peak panel memory during Σ^c: two G panels (A_occ, A_vir) + one W panel, the work buffers
      ! of dbcsr_multiply and the grid × RI / grid × AO intermediates. With the CUTOFF_RADIUS_RL_W
      ! restriction the panel matrices only allocate the geo-template blocks, so use the same
      ! nze-aware model as the panel planner (memory_of_grid_block_batch_GB); without the cutoff, dense
      ! panel_rows × n_grid. Distributed over n_procs ranks.
      use_cutoff = bs_env%ri_rs%cutoff_radius_v_w > 0.0_dp .AND. &
                   ALLOCATED(bs_env%ri_rs%chunk_centroids)
      CALL choose_grid_block_batches(bs_env%ri_rs, bs_env%para_env, pan_first, pan_last, &
                                     bs_env%ri_rs%cutoff_radius_v_w, unit_nr=bs_env%unit_nr)
      nnz_row = dbcsr_get_occupation(bs_env%ri_rs%mat_phi_mu_l)*REAL(bs_env%n_ao, dp) + &
                dbcsr_get_occupation(bs_env%ri_rs%mat_Z_lP)*REAL(n_RI, dp)
      mem_panels_GB = 0.0_dp
      DO ipan = 1, SIZE(pan_first)
         pan_rows = SUM(r_blk_sizes(pan_first(ipan):pan_last(ipan)))
         IF (use_cutoff) THEN
            CALL mask_grid_blocks_near_batch(bs_env%ri_rs%chunk_centroids, pan_first(ipan), &
                                             pan_last(ipan), bs_env%ri_rs%cutoff_radius_v_w, &
                                             grid_used, cell=bs_env%ri_rs%cell)
            pan_width = SUM(r_blk_sizes, MASK=grid_used)
            CALL count_elements_of_batch_template(r_blk_sizes, bs_env%ri_rs%chunk_centroids, &
                                                  grid_used, pan_first(ipan), pan_last(ipan), &
                                                  bs_env%ri_rs%cutoff_radius_v_w, nze_tmpl, cell=bs_env%ri_rs%cell)
         ELSE
            pan_width = n_grid_total
            nze_tmpl = INT(pan_rows, int_8)*INT(pan_width, int_8)
         END IF
         CALL memory_of_grid_block_batch_GB(nze_tmpl, pan_rows, pan_width, n_grid_total, &
                                            n_RI, bs_env%n_ao, n_procs, mem_pan_GB, nnz_row)
         mem_panels_GB = MAX(mem_panels_GB, mem_pan_GB)
      END DO
      IF (PRESENT(panels_GB)) panels_GB = mem_panels_GB

      ! Memory per rank of the χ, W and Σ steps on top of the memory in use now (Z_lP, ϕ, MOs);
      ! N = number of time points, all matrices are distributed over all ranks:
      !   χ, Σ^x, Σ^c: largest panel step + (N+1) RI x RI matrices (χ_PQ(iτ) of all time points
      !                in the χ step, W_PQ(iτ) of all time points and W_aux in the Σ steps)
      !                + 2 N n_spin AO x AO matrices Σ^c(±iτ)
      !   W:           χ_PQ(iτ) and W_PQ(iτ) of all time points + 7 RI x RI matrices
      !                (χ(iω) as DBCSR and full matrix, W(iω), ε(iω), work, M^-1 V M^-1, M^-1 B^T)
      n_t = bs_env%num_time_freq_points
      mem_RI_GB = REAL(n_RI, dp)*REAL(n_RI, dp)*8.0_dp/REAL(n_procs, dp)*1.0E-9_dp
      mem_AO_GB = REAL(bs_env%n_ao, dp)*REAL(bs_env%n_ao, dp)*8.0_dp/REAL(n_procs, dp)*1.0E-9_dp
      mem_chi_Sigma_GB = mem_panels_GB + REAL(n_t + 1, dp)*mem_RI_GB + &
                         REAL(2*n_t*bs_env%n_spin, dp)*mem_AO_GB
      mem_W_GB = REAL(2*n_t + 7, dp)*mem_RI_GB

      ! Available memory per process = node MemLikelyFree / ranks-per-node, min across ranks
      ! (0 on non-Linux => warnings suppressed below).
      CALL mp_mem_avail_per_rank_GB(bs_env%para_env, mem_avail_GB)

      IF (bs_env%unit_nr > 0) THEN
         WRITE (bs_env%unit_nr, '(A)') ' '
         WRITE (bs_env%unit_nr, '(T2,A)') 'RI-RS memory estimate per MPI process:'
         WRITE (bs_env%unit_nr, '(T4,A,T69,F9.2,A)') &
            'Available memory per process (system)', mem_avail_GB, ' GB'
         WRITE (bs_env%unit_nr, '(T4,A,T69,F9.2,A)') &
            'Required for Z_lP (dense upper bound; actual is sparser)', mem_Z_lP_GB, ' GB'
         IF (.NOT. PRESENT(panels_GB)) THEN
            WRITE (bs_env%unit_nr, '(T4,A,F44.2,A)') &
               'Required for the χ and Σ steps', mem_chi_Sigma_GB, ' GB'
            WRITE (bs_env%unit_nr, '(T4,A,F51.2,A)') &
               'Required for the W step', mem_W_GB, ' GB'
         END IF
         IF (bs_env%ri_rs%Z_lP_exists .AND. .NOT. bs_env%auto_ri%enabled) THEN
            WRITE (bs_env%unit_nr, '(T4,A)') 'Z_lP fitting skipped (matrix read from restart)'
         END IF
         WRITE (bs_env%unit_nr, '(A)') ' '

      END IF

      IF (mem_avail_GB > 0.0_dp .AND. mem_Z_lP_GB > mem_avail_GB) THEN
         WRITE (msg, '(A,F0.2,A,F0.2,A)') &
            "The estimated memory for Z_lP, ", mem_Z_lP_GB, " GB per process, exceeds the "// &
            "available ", mem_avail_GB, " GB. Z_lP (n_grid x n_RI) is distributed across all "// &
            "MPI ranks, so add nodes or use fewer MPI ranks per node."
         CPWARN(TRIM(msg))
      END IF

      IF (.NOT. PRESENT(panels_GB) .AND. mem_avail_GB > 0.0_dp .AND. &
          MAX(mem_chi_Sigma_GB, mem_W_GB) > mem_avail_GB) THEN
         WRITE (msg, '(A,F0.2,A,F0.2,A)') &
            "The estimated peak memory of the chi, W and Sigma steps, ", &
            MAX(mem_chi_Sigma_GB, mem_W_GB), " GB per process, exceeds the available ", &
            mem_avail_GB, " GB. All matrices of these steps are distributed over all MPI "// &
            "ranks, so only more nodes reduce the memory per node."
         CPWARN(TRIM(msg))
      END IF

      CALL timestop(handle)

   END SUBROUTINE print_ri_rs_memory_estimate

! **************************************************************************************************
!> \brief Sets up the evGW0 eigenvalue self-consistency loop: the cycle count, the eigenvalues
!>        the first Green's function is built from, and the DFT reference that the loop
!>        overwrites. A G0W0 run reduces to a single cycle and needs none of it.
!> \param bs_env ...
!> \param n_iter ...
!> \param band_prev ...
!> \param eigenval_scf_Gamma_dft ...
!> \param e_fermi_dft ...
! **************************************************************************************************
   SUBROUTINE init_evGW0(bs_env, n_iter, band_prev, eigenval_scf_Gamma_dft, e_fermi_dft)

      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(OUT)                               :: n_iter
      REAL(KIND=dp), DIMENSION(3, 2), INTENT(OUT)        :: band_prev
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: eigenval_scf_Gamma_dft
      REAL(KIND=dp), DIMENSION(2), INTENT(OUT)           :: e_fermi_dft

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'init_evGW0'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      n_iter = bs_env%evgw0_n_iter
      band_prev(:, :) = 0.0_dp
      e_fermi_dft(:) = 0.0_dp

      IF (bs_env%gw_flavour == evGW0) THEN

         ! eigenvalues currently in G; the first cycle starts is a plain G0W0 step
         bs_env%eigenval_evGW0(:, :, :) = bs_env%eigenval_scf(:, :, :)
         ! the loop overwrites these; post-GW printing expects the DFT values back
         ALLOCATE (eigenval_scf_Gamma_dft, SOURCE=bs_env%eigenval_scf_Gamma)
         e_fermi_dft(:) = bs_env%e_fermi(:)
      END IF

      CALL timestop(handle)

   END SUBROUTINE init_evGW0

! **************************************************************************************************
!> \brief Feeds the quasiparticle energies of the current evGW0 cycle back into the Green's
!>        function used by the next one, and re-centres the Fermi level between the new
!>        quasiparticle HOMO and LUMO.
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE update_eigenvalues_G(bs_env)

      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'update_eigenvalues_G'

      INTEGER                                            :: handle, i_mo, ispin

      CALL timeset(routineN, handle)

      ! record this cycle's evGW0 result; it is also what the next Green's function is built from
      bs_env%eigenval_evGW0(:, :, :) = bs_env%eigenval_GW(:, :, :)

      DO ispin = 1, bs_env%n_spin
         ! Update all physical states; exclude linear-dependency placeholders.
         DO i_mo = 1, bs_env%n_mo_retained
            bs_env%eigenval_scf_Gamma(i_mo, ispin) = bs_env%eigenval_GW(i_mo, 1, ispin)
         END DO
         bs_env%e_fermi(ispin) = &
            0.5_dp*(bs_env%eigenval_GW(bs_env%n_occ(ispin), 1, ispin) + &
                    bs_env%eigenval_GW(bs_env%n_occ(ispin) + 1, 1, ispin))
      END DO

      CALL timestop(handle)

   END SUBROUTINE update_eigenvalues_G

! **************************************************************************************************
!> \brief Print the quasiparticle HOMO, LUMO and HOMO-LUMO gap of the current evGW0 cycle
!> \param bs_env ...
!> \param band_prev ...
!> \param i_iter ...
!> \param n_iter ...
!> \param converged ...
! **************************************************************************************************
   SUBROUTINE print_evGW0_band_edges(bs_env, band_prev, i_iter, n_iter, converged)

      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), DIMENSION(3, 2), INTENT(INOUT)      :: band_prev
      INTEGER, INTENT(IN)                                :: i_iter, n_iter
      LOGICAL, INTENT(OUT)                               :: converged

      CHARACTER(LEN=*), PARAMETER :: routineN = 'print_evGW0_band_edges'
      CHARACTER(LEN=6), DIMENSION(2), PARAMETER :: spin_name = [" alpha", " beta "]

      CHARACTER(LEN=6)                                   :: spin
      INTEGER                                            :: handle, homo, ispin, u
      REAL(KIND=dp)                                      :: max_delta
      REAL(KIND=dp), DIMENSION(3)                        :: band

      CALL timeset(routineN, handle)

      u = bs_env%unit_nr

      converged = (i_iter > 1)
      max_delta = 0.0_dp

      IF (u > 0) THEN
         WRITE (u, '(A)') ' '
         WRITE (u, '(T2,A)') REPEAT('-', 79)
         WRITE (u, '(T2,A,I4,A,I4)') 'evGW0 cycle', i_iter, ' /', n_iter
         WRITE (u, '(T2,A)') REPEAT('-', 79)
      END IF

      DO ispin = 1, bs_env%n_spin

         homo = bs_env%n_occ(ispin)
         band(1) = bs_env%eigenval_GW(homo, 1, ispin)
         band(2) = bs_env%eigenval_GW(homo + 1, 1, ispin)
         band(3) = band(2) - band(1)

         IF (i_iter > 1) THEN
            max_delta = MAX(max_delta, MAXVAL(ABS(band(:) - band_prev(:, ispin))))
         END IF

         IF (u > 0) THEN
            ! open shell: the lines carry the name of the spin channel
            spin = ''
            IF (bs_env%n_spin == 2) spin = spin_name(ispin)
            WRITE (u, '(T2,3A,T61,F20.3)') 'evGW0', TRIM(spin), ' HOMO (eV)', band(1)*evolt
            WRITE (u, '(T2,3A,T61,F20.3)') 'evGW0', TRIM(spin), ' LUMO (eV)', band(2)*evolt
            WRITE (u, '(T2,3A,T61,F20.3)') 'evGW0', TRIM(spin), ' HOMO-LUMO gap (eV)', band(3)*evolt
         END IF

         band_prev(:, ispin) = band(:)

      END DO

      IF (i_iter > 1) THEN
         converged = (max_delta < bs_env%evgw0_eps_iter)
         IF (u > 0) WRITE (u, '(T2,A,T61,F20.6)') 'Max. change to previous cycle (eV)', &
            max_delta*evolt
      END IF

      IF (u > 0) WRITE (u, '(T2,A)') REPEAT('-', 79)

      IF (converged) THEN
         IF (u > 0) THEN
            WRITE (u, '(A)') ' '
            WRITE (u, '(T2,A,I4,A)') &
               'evGW0 eigenvalue self-consistency reached in', i_iter, ' cycles.'
            WRITE (u, '(A)') ' '
         END IF
      ELSE IF (i_iter == n_iter) THEN
         CALL cp_warn(__LOCATION__, &
                      "The evGW0 eigenvalue self-consistency cycle did not converge "// &
                      "within MAX_ITER cycles. The reported quasiparticle energies are "// &
                      "those of the last cycle.")
      END IF

      CALL timestop(handle)

   END SUBROUTINE print_evGW0_band_edges

! **************************************************************************************************
!> \brief Restores the DFT reference that the evGW0 loop overwrote and cleanup
!> \param bs_env ...
!> \param eigenval_scf_Gamma_dft ...
!> \param e_fermi_dft ...
!> \param fm_Sigma_x_Gamma ..
! **************************************************************************************************
   SUBROUTINE reset_and_clean_bs_env(bs_env, eigenval_scf_Gamma_dft, e_fermi_dft, fm_Sigma_x_Gamma)

      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(INOUT)                                   :: eigenval_scf_Gamma_dft
      REAL(KIND=dp), DIMENSION(2), INTENT(IN)            :: e_fermi_dft
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fm_Sigma_x_Gamma

      CHARACTER(LEN=*), PARAMETER :: routineN = 'reset_and_clean_bs_env'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      IF (bs_env%gw_flavour == evGW0) THEN
         ! Update array with final evGW0 result
         bs_env%eigenval_evGW0(:, :, :) = bs_env%eigenval_GW(:, :, :)
         ! put the DFT reference back for the post-GW DOS/band-edge printing
         bs_env%eigenval_scf_Gamma(:, :) = eigenval_scf_Gamma_dft(:, :)
         bs_env%e_fermi(:) = e_fermi_dft(:)
         DEALLOCATE (eigenval_scf_Gamma_dft)
         CALL cp_fm_release(fm_Sigma_x_Gamma)
      END IF

      CALL timestop(handle)

   END SUBROUTINE reset_and_clean_bs_env

END MODULE gw_utils_ri_rs
