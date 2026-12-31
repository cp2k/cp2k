!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Coulomb matrices and screened interactions for imaginary-time GW.
! **************************************************************************************************
MODULE gw_utils_compute_V_and_W
   USE atomic_kind_types,               ONLY: atomic_kind_type
   USE cell_types,                      ONLY: cell_type
   USE constants_operator,              ONLY: operator_coulomb
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_create, dbcsr_deallocate_matrix, dbcsr_distribution_release, &
        dbcsr_distribution_type, dbcsr_p_type, dbcsr_release, dbcsr_set, dbcsr_type, &
        dbcsr_type_no_symmetry
   USE cp_dbcsr_contrib,                ONLY: dbcsr_reserve_all_blocks
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm,&
                                              cp_dbcsr_dist2d_to_dist,&
                                              dbcsr_deallocate_matrix_set
   USE cp_files,                        ONLY: close_file,&
                                              open_file
   USE cp_fm_basic_linalg,              ONLY: cp_fm_add_on_diag,&
                                              cp_fm_scale_and_add,&
                                              cp_fm_syrk,&
                                              cp_fm_transpose,&
                                              cp_fm_triangular_multiply,&
                                              cp_fm_uplo_to_full
   USE cp_fm_cholesky,                  ONLY: cp_fm_cholesky_decompose
   USE cp_fm_diag,                      ONLY: cp_fm_power
   USE cp_fm_redistribution,            ONLY: cp_fm_to_replicated_array
   USE cp_fm_types,                     ONLY: &
        cp_fm_create, cp_fm_get_diag, cp_fm_get_info, cp_fm_read_unformatted, cp_fm_release, &
        cp_fm_set_all, cp_fm_to_fm, cp_fm_type, cp_fm_write_unformatted
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_type
   USE cp_output_handling,              ONLY: cp_p_file,&
                                              cp_print_key_should_output,&
                                              cp_print_key_unit_nr
   USE distribution_2d_types,           ONLY: distribution_2d_type
   USE gw_gamma_q0_corr,                ONLY: q0_corr_add_folded_to_W
   USE gw_gamma_q0_corr_types,          ONLY: q0_corr_slab
   USE gw_utils_dbcsr,                  ONLY: dbcsr_weighted_sum_to_fm
   USE gw_utils_fm,                     ONLY: fm_sqrt
   USE input_constants,                 ONLY: ri_rs_non_periodic,&
                                              rtp_method_bse,&
                                              rtp_method_bse_linearized
   USE input_section_types,             ONLY: section_vals_type
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: default_path_length,&
                                              default_string_length,&
                                              dp
   USE kpoint_coulomb_2c,               ONLY: build_2c_coulomb_matrix_kp
   USE machine,                         ONLY: m_walltime
   USE message_passing,                 ONLY: mp_file_delete
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE particle_methods,                ONLY: get_particle_set
   USE particle_types,                  ONLY: particle_type
   USE post_scf_bandstructure_types,    ONLY: Sigma_c_freq_zero_name,&
                                              Sigma_n_name,&
                                              Sigma_p_name,&
                                              W_time_name,&
                                              chi_name,&
                                              post_scf_bandstructure_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_kind_types,                   ONLY: qs_kind_type
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type,&
                                              release_neighbor_list_sets
   USE qs_tensors,                      ONLY: build_2c_integrals,&
                                              build_2c_neighbor_lists
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'gw_utils_compute_V_and_W'
   PUBLIC :: compute_W, &
             compute_W_freq_zero, &
             compute_coulomb_factors, &
             dielectric_matrix_cholesky, &
             get_W_MIC, &
             compute_W_MIC_freq_zero_Gamma, &
             fm_read, &
             fm_write, &
             restart_file_name, &
             restart_matrix_name, &
             delete_unnecessary_files, &
             get_V_tr_R

CONTAINS

! **************************************************************************************************
!> \brief Static screened interaction of a molecule at the single frequency ω = 0, directly from
!>        χ(iω = 0), entirely in the RI auxiliary (PQ) basis:
!>          χ_PQ(0) = Σ_t w⁰_t χ_PQ(iτ_t)                        (zero-frequency time weights)
!>          V = Bᵀ B, A = M⁻¹ Bᵀ                                 (Coulomb and RI metric factors)
!>          ε(0)    = Id + Aᵀ χ(0) A                             (static dielectric function)
!>          W_f(0)  = M⁻¹ W^c(0) M⁻¹ = A (ε⁻¹(0) − Id) Aᵀ        (metric-dressed correlation part)
!>        V is the bare Coulomb matrix.
!> \param bs_env band-structure environment; time grid, M⁻¹, work matrices
!> \param qs_env QS environment
!> \param mat_chi_Gamma_tau χ_PQ(iτ_t) for every time point; deallocated here
!> \param fm_W_freq_zero W_f(0) as the single element of the array; allocated here
! **************************************************************************************************
   SUBROUTINE compute_W_freq_zero(bs_env, qs_env, mat_chi_Gamma_tau, fm_W_freq_zero)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: mat_chi_Gamma_tau
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fm_W_freq_zero

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_W_freq_zero'

      INTEGER                                            :: handle
      REAL(KIND=dp)                                      :: t1
      TYPE(cp_fm_type)                                   :: fm_Minv_coulomb_factor, fm_Minv_V_Minv

      CALL timeset(routineN, handle)

      t1 = m_walltime()

      ! 1. V = Bᵀ B, A = M⁻¹ Bᵀ and M⁻¹ V M⁻¹ = A Aᵀ
      CALL compute_coulomb_factors(bs_env, qs_env, fm_Minv_V_Minv, fm_Minv_coulomb_factor)

      ! 2. χ_PQ(0) = Σ_t w⁰_t χ_PQ(iτ_t) -> bs_env%fm_chi_Gamma_freq
      CALL dbcsr_weighted_sum_to_fm(bs_env%mat_RI_RI%matrix, mat_chi_Gamma_tau, &
                                    bs_env%time_frequency_grid%time_weights_at_zero_frequency( &
                                    1:bs_env%num_time_freq_points), bs_env%fm_chi_Gamma_freq)

      ! 3. ε(0) = Id + Aᵀ χ(0) A,  W_f(0) = A (ε⁻¹(0) − Id) Aᵀ
      ALLOCATE (fm_W_freq_zero(1))
      CALL cp_fm_create(fm_W_freq_zero(1), bs_env%fm_struct_RI_RI)
      CALL compute_fm_W_freq(bs_env, bs_env%fm_chi_Gamma_freq, fm_Minv_V_Minv, &
                             fm_Minv_coulomb_factor, fm_W_freq_zero(1))

      ! 4. χ(iτ) and the work matrices are released
      CALL dbcsr_deallocate_matrix_set(mat_chi_Gamma_tau)
      CALL cp_fm_release(fm_Minv_V_Minv)
      CALL cp_fm_release(fm_Minv_coulomb_factor)

      IF (bs_env%unit_nr > 0) THEN
         WRITE (bs_env%unit_nr, '(T2,A,T58,A,F7.1,A)') &
            'Computed W(iω=0),', ' Execution time', m_walltime() - t1, ' s'
         WRITE (bs_env%unit_nr, '(A)') ' '
      END IF

      CALL timestop(handle)

   END SUBROUTINE compute_W_freq_zero

! **************************************************************************************************
!> \brief W_f(iτ_i) = M⁻¹ W^c(iτ_i) M⁻¹ of the large-cell Γ-point GW (tensor, periodic RI-RS):
!>        read from the restart files if all exist, otherwise computed by compute_W from
!>        χ_PQ(iτ_i, k = 0) = bs_env%mat_chi_Gamma_tau, which is deallocated here.
!> \param bs_env band-structure environment
!> \param qs_env QS environment
!> \param fm_W_MIC_time W_f(iτ_i) for every time point; allocated here
! **************************************************************************************************
   SUBROUTINE get_W_MIC(bs_env, qs_env, fm_W_MIC_time)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fm_W_MIC_time

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'get_W_MIC'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      IF (bs_env%all_W_exist) THEN
         CALL read_W_MIC_time(bs_env, bs_env%mat_chi_Gamma_tau, fm_W_MIC_time)
      ELSE
         CALL compute_W(bs_env, qs_env, bs_env%mat_chi_Gamma_tau, fm_W_MIC_time)
      END IF

      CALL timestop(handle)

   END SUBROUTINE get_W_MIC

! **************************************************************************************************
!> \brief Screened interaction of the Γ-point GW on the imaginary-time grid, folded with the inverse
!>        RI metric, W_f(iτ_i) = M⁻¹ W^c(iτ_i) M⁻¹, in real arithmetic:
!>          periodic cell: the single point k = 0 (compute_W_MIC_Gamma_real) + Γ-point correction (not for slabs),
!>          molecule:      compute_W_molecule, shared by the tensor and the RI-RS GW.
!>        Then the W(iτ_i) restart files and W_f(iω = 0) = Σ_i w⁰_i W_f(iτ_i) for RT-BSE (restart
!>        file W_freq_rtp) and PROPERTIES%BSE (keep_W_freq_zero).
!> \param bs_env band-structure environment; time-frequency grid, M⁻¹(0), Γ-point correction
!> \param qs_env QS environment
!> \param mat_chi_Gamma_tau χ_PQ(iτ_i, k = 0) for every time point; deallocated here
!> \param fm_W_time W_f(iτ_i) for every time point; allocated here
! **************************************************************************************************
   SUBROUTINE compute_W(bs_env, qs_env, mat_chi_Gamma_tau, fm_W_time)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: mat_chi_Gamma_tau
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fm_W_time

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'compute_W'

      INTEGER                                            :: handle, i_t
      REAL(KIND=dp)                                      :: t1
      TYPE(cp_fm_type)                                   :: fm_A

      CALL timeset(routineN, handle)

      t1 = m_walltime()

      IF (bs_env%do_periodic) THEN

         ! the W mesh is the single point k = 0 (setup_kpoints_chi_eps_W)
         CPASSERT(bs_env%nkp_chi_eps_W_orig_plus_extra == 1)

         ! 1a. Periodic cell:
         !       A = M⁺(0) Bᵀ,  Bᵀ B = V(0)
         !       ε(iω_j) = Id + Aᵀ χ(iω_j) A,  W_f(iω_j) = A (ε⁻¹(iω_j) − Id) Aᵀ
         !       W_f(iτ_i) = Σ_j T^(ω→τ)_ij W_f(iω_j)
         !     χ(iτ) is released and W_f(iτ) created in its place.
         CALL compute_coulomb_factor_Gamma(bs_env, fm_A)
         CALL compute_W_MIC_Gamma_real(bs_env, mat_chi_Gamma_tau, fm_A, fm_W_time)

         ! 2a. The Γ-point correction in the same folded representation (slabs: none, head in Σ^c),
         !       wires: W_f(iτ) += M⁺_c ΔW(iτ) M⁺_c = F K(iτ) Fᵀ,  F = M⁺_c E  (head and wings)
         !       bulk:  W_f(iτ) += [Σ_k T^(ω→τ)(1/ε_0(iω_k) − 1)] M⁺ K M⁺  (sphere-tail term;
         !              head and wings go to Σ^c, q0_corr_sigma_shifts)
         IF (bs_env%q0_corr%enabled) THEN
            CALL q0_corr_add_folded_to_W(bs_env, qs_env, fm_W_time)
         END IF

      ELSE

         ! 1b. Molecule: V = Bᵀ B, A = M⁻¹ Bᵀ, W_f(iω_j) = A (ε⁻¹(iω_j) − Id) Aᵀ, back to iτ
         CALL compute_W_molecule(bs_env, qs_env, mat_chi_Gamma_tau, fm_W_time)

      END IF

      IF (bs_env%unit_nr > 0) THEN
         WRITE (bs_env%unit_nr, '(T2,A,T58,A,F7.1,A)') &
            'Computed W(iτ),', ' Execution time', m_walltime() - t1, ' s'
      END IF

      ! 3. Restart files W_f(iτ_i), including the Γ-point correction, when the print key asks for
      !    them; not for the molecular RI-RS GW and not with AUTO_RI, which never read them back
      IF (bs_env%gw_implementation /= ri_rs_non_periodic .AND. .NOT. bs_env%auto_ri%enabled) THEN
         DO i_t = 1, bs_env%num_time_freq_points
            CALL fm_write(fm_W_time(i_t), i_t, restart_matrix_name(bs_env, W_time_name), qs_env)
         END DO
      END IF

      ! 4. W_f(iω = 0) = Σ_i w⁰_i W_f(iτ_i) for the post-GW consumers; the file is the RT-BSE restart's
      IF (bs_env%rtp_method == rtp_method_bse .OR. &
          bs_env%rtp_method == rtp_method_bse_linearized) THEN
         CALL sum_W_MIC_freq_zero(bs_env, fm_W_time)
         CALL fm_write(bs_env%fm_W_MIC_freq_zero, 0, restart_matrix_name(bs_env, "W_freq_rtp"), qs_env)
      ELSE IF (bs_env%keep_W_freq_zero) THEN
         CALL sum_W_MIC_freq_zero(bs_env, fm_W_time)
      END IF

      IF (bs_env%unit_nr > 0) WRITE (bs_env%unit_nr, '(A)') ' '

      CALL timestop(handle)

   END SUBROUTINE compute_W

! **************************************************************************************************
!> \brief Folded screened interaction of a molecule on the imaginary-time grid, in real arithmetic
!>        in the RI auxiliary (PQ) basis:
!>          χ_PQ(iω_j) = Σ_i T^(τ→ω)_ji χ_PQ(iτ_i)                 (cosine transform)
!>          V = Bᵀ B,  A = M⁻¹ Bᵀ                                  (Coulomb and RI metric factors)
!>          ε(iω_j)    = Id + Aᵀ χ(iω_j) A                         (dielectric function)
!>          W_f(iω_j)  = M⁻¹ W^c(iω_j) M⁻¹ = A (ε⁻¹(iω_j) − Id) Aᵀ  (metric-folded correlation part)
!>          W_f(iτ_i)  = Σ_j T^(ω→τ)_ij W_f(iω_j)                  (back transform)
!>        V is the bare Coulomb matrix, M⁻¹ = bs_env%fm_Minv_Gamma.
!> \param bs_env band-structure environment; time-frequency grid, M⁻¹, work matrices
!> \param qs_env QS environment
!> \param mat_chi_Gamma_tau χ_PQ(iτ_i) for every time point; deallocated here
!> \param fm_W_time W_f(iτ_i) for every time point; allocated here
! **************************************************************************************************
   SUBROUTINE compute_W_molecule(bs_env, qs_env, mat_chi_Gamma_tau, fm_W_time)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: mat_chi_Gamma_tau
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fm_W_time

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_W_molecule'

      INTEGER                                            :: handle, j_w
      TYPE(cp_fm_type)                                   :: fm_Minv_coulomb_factor, fm_Minv_V_Minv

      CALL timeset(routineN, handle)

      CALL create_fm_W_MIC_time(bs_env, fm_W_time)

      ! 1. V = Bᵀ B, A = M⁻¹ Bᵀ and M⁻¹ V M⁻¹ = A Aᵀ
      CALL compute_coulomb_factors(bs_env, qs_env, fm_Minv_V_Minv, fm_Minv_coulomb_factor)

      ! 2. Per frequency: χ(iω_j), W_f(iω_j) = A (ε⁻¹(iω_j) − Id) Aᵀ, added to W_f(iτ_i)
      DO j_w = 1, bs_env%num_time_freq_points
         CALL dbcsr_weighted_sum_to_fm(bs_env%mat_RI_RI%matrix, mat_chi_Gamma_tau, &
                                       bs_env%time_frequency_grid%cosine_time_to_frequency( &
                                       j_w, 1:bs_env%num_time_freq_points), bs_env%fm_chi_Gamma_freq)
         CALL compute_fm_W_freq(bs_env, bs_env%fm_chi_Gamma_freq, fm_Minv_V_Minv, &
                                fm_Minv_coulomb_factor, bs_env%fm_W_MIC_freq)
         CALL Fourier_transform_w_to_t(bs_env, fm_W_time, bs_env%fm_W_MIC_freq, j_w)
      END DO

      ! 3. χ(iτ) and the work matrices are released
      CALL dbcsr_deallocate_matrix_set(mat_chi_Gamma_tau)
      CALL cp_fm_release(fm_Minv_V_Minv)
      CALL cp_fm_release(fm_Minv_coulomb_factor)

      CALL timestop(handle)

   END SUBROUTINE compute_W_molecule

! **************************************************************************************************
!> \brief Folded screened interaction W_f(iτ) = M⁺ W(iτ) M⁺ for the single-point W mesh k = 0,
!>        in real arithmetic and in place of χ_PQ(iτ). With Bᵀ B = V(0) and A = M⁺(0) Bᵀ,
!>        ε(iω) = Id + Aᵀ χ(iω) A and M⁺ W(iω) M⁺ = A (ε⁻¹(iω) − Id) Aᵀ; χ(Γ) is positive
!>        semidefinite, so no eigenvalue clipping is needed.
!> \param bs_env band-structure environment; time-frequency grid, work matrices
!>        fm_chi_Gamma_freq and fm_W_MIC_freq
!> \param mat_chi_Gamma_tau χ_PQ(iτ_i, k=0) for every time point; deallocated here
!> \param fm_A A = M⁺(0) Bᵀ from compute_coulomb_factor_Gamma; released here
!> \param fm_W_MIC_time W_f(iτ_i) = M⁺ W(iτ_i) M⁺ for every time point; allocated here
! **************************************************************************************************
   SUBROUTINE compute_W_MIC_Gamma_real(bs_env, mat_chi_Gamma_tau, fm_A, fm_W_MIC_time)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: mat_chi_Gamma_tau
      TYPE(cp_fm_type), INTENT(INOUT)                    :: fm_A
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fm_W_MIC_time

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_W_MIC_Gamma_real'

      INTEGER                                            :: handle, i_t, j_w, n_RI, n_t
      TYPE(cp_fm_type)                                   :: fm_AAt

      CALL timeset(routineN, handle)

      n_RI = bs_env%n_RI
      n_t = bs_env%num_time_freq_points

      ! 1. A Aᵀ (upper triangle) = M⁺ V(0) M⁺, or M⁺ V_+(0) M⁺ with the positive part V_+ of
      !    V(0) if its square root came from diagonalization
      CALL cp_fm_create(fm_AAt, bs_env%fm_struct_RI_RI)
      CALL cp_fm_syrk('U', 'N', n_RI, 1.0_dp, fm_A, 1, 1, 0.0_dp, fm_AAt)

      ! 2. X_i = χ(iτ_i): dense copy, the sparse original is released at once
      ALLOCATE (fm_W_MIC_time(n_t))
      DO i_t = 1, n_t
         CALL cp_fm_create(fm_W_MIC_time(i_t), bs_env%fm_struct_RI_RI, set_zero=.TRUE.)
         CALL copy_dbcsr_to_fm(mat_chi_Gamma_tau(i_t)%matrix, fm_W_MIC_time(i_t))
         CALL dbcsr_deallocate_matrix(mat_chi_Gamma_tau(i_t)%matrix)
      END DO
      DEALLOCATE (mat_chi_Gamma_tau)

      ! 3. X_j <- Σ_i T^(τ→ω)_ji X_i = χ(iω_j)
      CALL transform_fm_set_in_place(fm_W_MIC_time, &
                                     bs_env%time_frequency_grid%cosine_time_to_frequency)

      ! 4. Per frequency, X_j <- M⁺ W(iω_j) M⁺ = A (ε⁻¹(iω_j) − Id) Aᵀ
      DO j_w = 1, n_t
         CALL W_folded_from_chi_Gamma(bs_env, fm_A, fm_AAt, fm_W_MIC_time(j_w))
      END DO

      CALL cp_fm_release(fm_A)
      CALL cp_fm_release(fm_AAt)

      ! 5. X_i <- Σ_j T^(ω→τ)_ij X_j = M⁺ W(iτ_i) M⁺  (k = 0 with weight 1)
      CALL transform_fm_set_in_place(fm_W_MIC_time, &
                                     bs_env%time_frequency_grid%cosine_frequency_to_time)

      CALL timestop(handle)

   END SUBROUTINE compute_W_MIC_Gamma_real

! **************************************************************************************************
!> \brief Folded screened interaction at one frequency for the single-point W mesh k = 0, in place:
!>
!>          ε = Id + Aᵀ χ A = Uᵀ U ,   Z = U⁻ᵀ Aᵀ ,   M⁺ W M⁺ = A (ε⁻¹ − Id) Aᵀ = Zᵀ Z − A Aᵀ .
!>
!>        χ(Γ) is positive semidefinite, so ε ≥ Id and the Cholesky factor exists.
!>        bs_env%fm_chi_Gamma_freq and bs_env%fm_W_MIC_freq serve as the two work matrices.
!> \param bs_env band-structure environment, for n_RI and the two work matrices
!> \param fm_A A = M⁺(0) Bᵀ, Bᵀ B = V(0)
!> \param fm_AAt A Aᵀ, upper triangle
!> \param fm_X on input χ_PQ(Γ, iω), on output M⁺ W(iω) M⁺ (full)
! **************************************************************************************************
   SUBROUTINE W_folded_from_chi_Gamma(bs_env, fm_A, fm_AAt, fm_X)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_A, fm_AAt
      TYPE(cp_fm_type), INTENT(INOUT)                    :: fm_X

      INTEGER                                            :: info, n_RI

      n_RI = bs_env%n_RI

      ! ε(iω) = Id + Aᵀ χ(iω) A = Uᵀ U (upper triangle of ε); χ(Γ) is positive semidefinite,
      ! so ε ≥ Id
      CALL dielectric_matrix_cholesky(fm_X, fm_A, bs_env%fm_chi_Gamma_freq, bs_env%fm_W_MIC_freq, &
                                      info)
      CPASSERT(info == 0)

      ! Z = U⁻ᵀ Aᵀ, so that Zᵀ Z = A ε⁻¹ Aᵀ
      CALL cp_fm_transpose(fm_A, bs_env%fm_chi_Gamma_freq)
      CALL cp_fm_triangular_multiply(bs_env%fm_W_MIC_freq, bs_env%fm_chi_Gamma_freq, side='L', &
                                     transpose_tr=.TRUE., invert_tr=.TRUE.)

      ! M⁺ W(iω) M⁺ = A (ε⁻¹ − Id) Aᵀ = Zᵀ Z − A Aᵀ, written over χ(iω)
      CALL cp_fm_to_fm(fm_AAt, fm_X)
      CALL cp_fm_syrk('U', 'T', n_RI, 1.0_dp, bs_env%fm_chi_Gamma_freq, 1, 1, -1.0_dp, fm_X)
      CALL cp_fm_uplo_to_full(fm_X, bs_env%fm_chi_Gamma_freq)

   END SUBROUTINE W_folded_from_chi_Gamma

! **************************************************************************************************
!> \brief Static screened interaction of the Γ-point W (static COHSEX of a periodic cell), at the
!>        single frequency ω = 0 directly from χ(iω = 0):
!>
!>          χ_PQ(0) = Σ_t w⁰_t χ_PQ(Γ, iτ_t) ,   A = M⁺(0) Bᵀ ,   Bᵀ B = V(0) ,
!>          ε(0) = Id + Aᵀ χ(0) A ,   W_f(0) = M⁺ W(0) M⁺ = A (ε⁻¹(0) − Id) Aᵀ ,
!>
!>        plus the Γ-point correction at ω = 0 (q0_corr_add_folded_to_W, static frequency set):
!>        1D W_f(0) += M⁺_c ΔW(0) M⁺_c; 3D W_f(0) += (1/ε_0(0) − 1) M⁺ K M⁺.
!>        Needs the correction prepared with the static frequency set (qc%ready, qc%static).
!> \param bs_env band-structure environment; time grid, M⁺(0), correction data
!> \param qs_env QS environment
!> \param mat_chi_Gamma_tau χ_PQ(Γ, iτ_t) for every time point; deallocated here
!> \param fm_W_MIC_freq_zero W_f(0) as the single element of the array; allocated here
! **************************************************************************************************
   SUBROUTINE compute_W_MIC_freq_zero_Gamma(bs_env, qs_env, mat_chi_Gamma_tau, fm_W_MIC_freq_zero)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: mat_chi_Gamma_tau
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fm_W_MIC_freq_zero

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_W_MIC_freq_zero_Gamma'

      INTEGER                                            :: handle, n_RI
      REAL(KIND=dp)                                      :: t1
      TYPE(cp_fm_type)                                   :: fm_A, fm_AAt

      CALL timeset(routineN, handle)

      t1 = m_walltime()
      n_RI = bs_env%n_RI
      CPASSERT(bs_env%q0_corr%ready)
      CPASSERT(bs_env%q0_corr%static)
      ! the W mesh is the single point k = 0 (setup_kpoints_chi_eps_W)
      CPASSERT(bs_env%nkp_chi_eps_W_orig_plus_extra == 1)

      ! 1. χ_PQ(0) = Σ_t w⁰_t χ_PQ(Γ, iτ_t) (frequency 1 of the static set) into W_f(0);
      !    χ(iτ) is released
      ALLOCATE (fm_W_MIC_freq_zero(1))
      CALL cp_fm_create(fm_W_MIC_freq_zero(1), bs_env%fm_struct_RI_RI, set_zero=.TRUE.)
      CALL dbcsr_weighted_sum_to_fm(bs_env%mat_RI_RI%matrix, mat_chi_Gamma_tau, &
                                    bs_env%q0_corr%t2w(1, 1:bs_env%num_time_freq_points), &
                                    fm_W_MIC_freq_zero(1))
      CALL dbcsr_deallocate_matrix_set(mat_chi_Gamma_tau)

      ! 2. A = M⁺(0) Bᵀ and A Aᵀ (upper triangle) = M⁺ V(0) M⁺
      CALL compute_coulomb_factor_Gamma(bs_env, fm_A)
      CALL cp_fm_create(fm_AAt, bs_env%fm_struct_RI_RI)
      CALL cp_fm_syrk('U', 'N', n_RI, 1.0_dp, fm_A, 1, 1, 0.0_dp, fm_AAt)

      ! 3. W_f(0) = A (ε⁻¹(0) − Id) Aᵀ, written over χ(0)
      CALL W_folded_from_chi_Gamma(bs_env, fm_A, fm_AAt, fm_W_MIC_freq_zero(1))
      CALL cp_fm_release(fm_A)
      CALL cp_fm_release(fm_AAt)

      ! 4. Γ-point correction at ω = 0 in the same folded representation; slabs: nothing, the
      !    head enters Σ^c(0) in the AO basis
      CALL q0_corr_add_folded_to_W(bs_env, qs_env, fm_W_MIC_freq_zero)

      IF (bs_env%unit_nr > 0) THEN
         WRITE (bs_env%unit_nr, '(T2,A,T58,A,F7.1,A)') &
            'Computed W(iω=0,k=0),', ' Execution time', m_walltime() - t1, ' s'
         WRITE (bs_env%unit_nr, '(A)') ' '
      END IF

      CALL timestop(handle)

   END SUBROUTINE compute_W_MIC_freq_zero_Gamma

! **************************************************************************************************
!> \brief Linear transformation of a set of full matrices with one layout, in place:
!>        X_out(P,Q) <- Σ_in T(out, in) X_in(P,Q) for every matrix element (P,Q), e.g. the cosine
!>        transform between imaginary time and frequency.
!> \param fm_set the n_set matrices, replaced by their transform
!> \param transform T(out, in), n_set x n_set
! **************************************************************************************************
   SUBROUTINE transform_fm_set_in_place(fm_set, transform)
      TYPE(cp_fm_type), DIMENSION(:), INTENT(INOUT)      :: fm_set
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: transform

      CHARACTER(LEN=*), PARAMETER :: routineN = 'transform_fm_set_in_place'

      INTEGER                                            :: handle, i_col, i_in, i_out, n_set, &
                                                            ncol_local, nrow_local
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: transform_t, x_in, x_out

      CALL timeset(routineN, handle)

      n_set = SIZE(fm_set)
      CPASSERT(SIZE(transform, 1) == n_set)
      CPASSERT(SIZE(transform, 2) == n_set)
      CALL cp_fm_get_info(fm_set(1), nrow_local=nrow_local, ncol_local=ncol_local)
      ALLOCATE (transform_t(n_set, n_set))
      transform_t(:, :) = TRANSPOSE(transform)

!$OMP PARALLEL DEFAULT(NONE) &
!$OMP          SHARED(fm_set, transform_t, n_set, nrow_local, ncol_local) &
!$OMP          PRIVATE(i_col, i_in, i_out, x_in, x_out)
      ALLOCATE (x_in(nrow_local, n_set), x_out(nrow_local, n_set))
!$OMP DO SCHEDULE(static)
      DO i_col = 1, ncol_local
         DO i_in = 1, n_set
            x_in(:, i_in) = fm_set(i_in)%local_data(1:nrow_local, i_col)
         END DO
         ! x_out(:, out) = Σ_in T(out, in) x_in(:, in)
         x_out(:, :) = MATMUL(x_in, transform_t)
         DO i_out = 1, n_set
            fm_set(i_out)%local_data(1:nrow_local, i_col) = x_out(:, i_out)
         END DO
      END DO
!$OMP END DO
      DEALLOCATE (x_in, x_out)
!$OMP END PARALLEL
      DEALLOCATE (transform_t)

      CALL timestop(handle)

   END SUBROUTINE transform_fm_set_in_place

! **************************************************************************************************
!> \brief Real Coulomb factor of a periodic cell at the single point k = 0, A = M⁺(0) Bᵀ with
!>        Bᵀ B = V(0) (B = V_+^½ of the positive part if V(0) is not positive definite); V(0) is the
!>        Ewald sum without its singular G = 0 term, cached by the Γ-point correction.
!> \param bs_env band-structure environment; cached V(0) (consumed here) and fm_Minv_Gamma
!> \param fm_A A = M⁺(0) Bᵀ (N_RI x N_RI); created here
! **************************************************************************************************
   SUBROUTINE compute_coulomb_factor_Gamma(bs_env, fm_A)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(cp_fm_type), INTENT(OUT)                      :: fm_A

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_coulomb_factor_Gamma'

      INTEGER                                            :: handle, n_RI
      TYPE(cp_fm_type)                                   :: fm_B

      CALL timeset(routineN, handle)

      n_RI = bs_env%n_RI
      CPASSERT(bs_env%q0_corr%enabled)
      CPASSERT(bs_env%q0_corr%V_zero_cached)

      ! V(0) = Bᵀ B, upper Cholesky factor; for a slab or wire V(0) need not be positive definite
      ! and fm_sqrt returns the symmetric B = V_+^½ of the eigenvalues > 0.
      CALL cp_fm_create(fm_B, bs_env%fm_struct_RI_RI)
      CALL fm_sqrt(bs_env%q0_corr%fm_V_zero, fm_B)
      CALL cp_fm_release(bs_env%q0_corr%fm_V_zero)
      bs_env%q0_corr%V_zero_cached = .FALSE.

      ! A = M⁺(0) Bᵀ
      CALL cp_fm_create(fm_A, bs_env%fm_struct_RI_RI)
      CALL parallel_gemm('N', 'T', n_RI, n_RI, n_RI, 1.0_dp, bs_env%fm_Minv_Gamma, fm_B, &
                         0.0_dp, fm_A)
      CALL cp_fm_release(fm_B)

      CALL timestop(handle)

   END SUBROUTINE compute_coulomb_factor_Gamma

! **************************************************************************************************
!> \brief ...
!> \param bs_env ...
!> \param mat_chi_Gamma_tau ...
!> \param fm_W_MIC_time ...
! **************************************************************************************************
   SUBROUTINE read_W_MIC_time(bs_env, mat_chi_Gamma_tau, fm_W_MIC_time)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: mat_chi_Gamma_tau
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fm_W_MIC_time

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'read_W_MIC_time'

      INTEGER                                            :: handle, i_t
      REAL(KIND=dp)                                      :: t1

      CALL timeset(routineN, handle)

      CALL dbcsr_deallocate_matrix_set(mat_chi_Gamma_tau)
      CALL create_fm_W_MIC_time(bs_env, fm_W_MIC_time)

      DO i_t = 1, bs_env%num_time_freq_points

         t1 = m_walltime()

         CALL fm_read(fm_W_MIC_time(i_t), bs_env, restart_matrix_name(bs_env, W_time_name), i_t)

         IF (bs_env%unit_nr > 0) THEN
            WRITE (bs_env%unit_nr, '(T2,A,I5,A,I3,A,F10.1,A)') &
               'Read W^MIC(iτ) from file for time point  ', i_t, ' /', bs_env%num_time_freq_points, &
               ', Execution time', m_walltime() - t1, ' s'
         END IF

      END DO

      IF (bs_env%unit_nr > 0) WRITE (bs_env%unit_nr, '(A)') ' '

      ! W_f(iω=0) for the post-GW consumers, built here because fm_W_MIC_time does not outlive
      ! the W stage: RT-BSE reads its own restart file, PROPERTIES%BSE sums the W(iτ) just read.
      IF (bs_env%rtp_method == rtp_method_bse .OR. &
          bs_env%rtp_method == rtp_method_bse_linearized) THEN
         CALL cp_fm_create(bs_env%fm_W_MIC_freq_zero, bs_env%fm_W_MIC_freq%matrix_struct)
         t1 = m_walltime()
         CALL fm_read(bs_env%fm_W_MIC_freq_zero, bs_env, restart_matrix_name(bs_env, "W_freq_rtp"), 0)
         IF (bs_env%unit_nr > 0) THEN
            WRITE (bs_env%unit_nr, '(T2,A,I3,A,I3,A,F10.1,A)') &
               'Read W^MIC(f=0) from file for freq. point  ', 1, ' /', 1, &
               ', Execution time', m_walltime() - t1, ' s'
         END IF
      ELSE IF (bs_env%keep_W_freq_zero) THEN
         ! no RTP file in a LRBSE-only run: W(iτ) was just read from the W_time files
         CALL sum_W_MIC_freq_zero(bs_env, fm_W_MIC_time)
      END IF

      CALL timestop(handle)

   END SUBROUTINE read_W_MIC_time

! **************************************************************************************************
!> \brief Coulomb and RI-metric factors of a molecule: the bare Coulomb matrix V = Bᵀ B,
!>        A = M⁻¹ Bᵀ and M⁻¹ V M⁻¹ = A Aᵀ, with M⁻¹ = bs_env%fm_Minv_Gamma.
!> \param bs_env band-structure environment
!> \param qs_env QS environment
!> \param fm_Minv_V_Minv M⁻¹ V M⁻¹ = A Aᵀ (full symmetric); created here (optional)
!> \param fm_Minv_coulomb_factor A = M⁻¹ Bᵀ; created here
! **************************************************************************************************
   SUBROUTINE compute_coulomb_factors(bs_env, qs_env, fm_Minv_V_Minv, fm_Minv_coulomb_factor)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_fm_type), INTENT(OUT), OPTIONAL            :: fm_Minv_V_Minv
      TYPE(cp_fm_type), INTENT(OUT)                      :: fm_Minv_coulomb_factor

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_coulomb_factors'

      INTEGER                                            :: handle
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_fm_type)                                   :: fm_coulomb_factor, fm_V
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: mat_V_kp
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL timeset(routineN, handle)

      CALL cp_fm_create(fm_V, bs_env%fm_struct_RI_RI)
      CALL cp_fm_create(fm_coulomb_factor, bs_env%fm_struct_RI_RI)
      CALL cp_fm_create(fm_Minv_coulomb_factor, bs_env%fm_struct_RI_RI)

      IF (bs_env%auto_ri%enabled) THEN
         ! -------------------------------------------------------------------
         ! 1a. The optimized AB functions span two atoms, so their previously transformed
         !     Coulomb matrix cannot be rebuilt by the atom-local k-point integral routine.
         ! -------------------------------------------------------------------
         CALL cp_fm_to_fm(bs_env%auto_ri%V_pq, fm_V)
      ELSE
         ! -------------------------------------------------------------------
         ! 1b. Build Coulomb Matrix V(k=0) using the kp-routine but only for ikp=1.
         ! -------------------------------------------------------------------
         CALL get_qs_env(qs_env=qs_env, particle_set=particle_set, cell=cell, &
                         qs_kind_set=qs_kind_set)
         atomic_kind_set => bs_env%ri_rs%atomic_kind_set

         ALLOCATE (mat_V_kp(1:1, 1:2))
         NULLIFY (mat_V_kp(1, 1)%matrix, mat_V_kp(1, 2)%matrix)
         ALLOCATE (mat_V_kp(1, 1)%matrix, mat_V_kp(1, 2)%matrix)
         CALL dbcsr_create(mat_V_kp(1, 1)%matrix, template=bs_env%mat_RI_RI%matrix)
         CALL dbcsr_reserve_all_blocks(mat_V_kp(1, 1)%matrix)
         CALL dbcsr_set(mat_V_kp(1, 1)%matrix, 0.0_dp)
         CALL dbcsr_create(mat_V_kp(1, 2)%matrix, template=bs_env%mat_RI_RI%matrix)
         CALL dbcsr_reserve_all_blocks(mat_V_kp(1, 2)%matrix)
         ! The dummy imaginary part is required only by the k-point routine interface.
         CALL dbcsr_set(mat_V_kp(1, 2)%matrix, 0.0_dp)

         bs_env%kpoints_chi_eps_W%nkp_grid = bs_env%nkp_grid_chi_eps_W_orig
         CALL build_2c_coulomb_matrix_kp(mat_V_kp, bs_env%kpoints_chi_eps_W, "RI_AUX", cell, &
                                         particle_set, qs_kind_set, atomic_kind_set, &
                                         bs_env%size_lattice_sum_V, operator_coulomb, 1, 1)
         CALL copy_dbcsr_to_fm(mat_V_kp(1, 1)%matrix, fm_V)

         CALL dbcsr_deallocate_matrix(mat_V_kp(1, 1)%matrix)
         CALL dbcsr_deallocate_matrix(mat_V_kp(1, 2)%matrix)
         DEALLOCATE (mat_V_kp)
      END IF

      ! -----------------------------------------------------------------------
      ! 2. V -> B, with V = B^T B.
      ! -----------------------------------------------------------------------
      CALL fm_sqrt(fm_V, fm_coulomb_factor, bs_env%eps_eigval_mat_RI, bs_env%unit_nr)
      CALL cp_fm_release(fm_V)

      ! -----------------------------------------------------------------------
      ! 3. A = M^-1(k=0) B^T.
      ! -----------------------------------------------------------------------
      CALL parallel_gemm("N", "T", bs_env%n_RI, bs_env%n_RI, bs_env%n_RI, 1.0_dp, &
                         bs_env%fm_Minv_Gamma, fm_coulomb_factor, 0.0_dp, fm_Minv_coulomb_factor)

      ! -----------------------------------------------------------------------
      ! 4. M^-1 V M^-1 = A A^T (full).
      ! -----------------------------------------------------------------------
      IF (PRESENT(fm_Minv_V_Minv)) THEN
         CALL cp_fm_create(fm_Minv_V_Minv, bs_env%fm_struct_RI_RI)
         CALL cp_fm_syrk('U', 'N', bs_env%n_RI, 1.0_dp, fm_Minv_coulomb_factor, 1, 1, 0.0_dp, &
                         fm_Minv_V_Minv)
         CALL cp_fm_uplo_to_full(fm_Minv_V_Minv, fm_coulomb_factor)
      END IF
      CALL cp_fm_release(fm_coulomb_factor)

      CALL timestop(handle)

   END SUBROUTINE compute_coulomb_factors

! **************************************************************************************************
!> \brief Computes the metric-dressed screened interaction at one imaginary frequency.
!>        With V = B^T B and A = M^-1 B^T, form ε = Id + A^T χ A.
!>        For ε = U^T U, solve Z U = A, then W = Z Z^T - A A^T.
!>        If Cholesky fails, use the same eigenvalue cutoff as the inverse path:
!>        Z = A ε^(-1/2), with discarded eigenmodes set to zero.
!> \param bs_env band-structure environment
!> \param fm_chi_freq_j χ(iω_j) in the RI basis
!> \param fm_Minv_V_Minv full symmetric matrix M^-1 V M^-1 = A A^T
!> \param fm_Minv_coulomb_factor RI metric and Coulomb factor A = M^-1 B^T
!> \param fm_W_freq_j full symmetric metric-dressed correlation interaction W
! **************************************************************************************************
   SUBROUTINE compute_fm_W_freq(bs_env, fm_chi_freq_j, fm_Minv_V_Minv, fm_Minv_coulomb_factor, fm_W_freq_j)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_chi_freq_j, fm_Minv_V_Minv, &
                                                            fm_Minv_coulomb_factor
      TYPE(cp_fm_type), INTENT(INOUT)                    :: fm_W_freq_j

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'compute_fm_W_freq'

      INTEGER                                            :: handle, info, n_dependent, n_RI
      TYPE(cp_fm_type)                                   :: fm_eps_freq_j, fm_work

      CALL timeset(routineN, handle)

      n_RI = bs_env%n_RI

      CALL cp_fm_create(fm_eps_freq_j, fm_chi_freq_j%matrix_struct)
      CALL cp_fm_create(fm_work, fm_chi_freq_j%matrix_struct)

      ! -----------------------------------------------------------------------
      ! 1. ε(iω_j) = Id + A^T χ(iω_j) A = U^T U, A = M^-1 B^T, V = B^T B (ε also kept in fm_work)
      ! -----------------------------------------------------------------------
      CALL dielectric_matrix_cholesky(fm_chi_freq_j, fm_Minv_coulomb_factor, fm_work, &
                                      fm_eps_freq_j, info, symmetrize=.TRUE., keep_eps_in_work=.TRUE.)

      ! -----------------------------------------------------------------------
      ! 2. W(iω_j) = A (ε^-1(iω_j) - Id) A^T = Z Z^T - A A^T.
      ! -----------------------------------------------------------------------
      IF (info == 0) THEN
         ! Z = A U^-1, so Z Z^T = A ε^-1 A^T. No explicit inverse is needed.
         CALL cp_fm_to_fm(fm_Minv_coulomb_factor, fm_work)
         CALL cp_fm_triangular_multiply(fm_eps_freq_j, fm_work, side='R', invert_tr=.TRUE.)
      ELSE
         CALL cp_fm_to_fm(fm_work, fm_eps_freq_j)
         CALL cp_fm_power(fm_eps_freq_j, fm_work, -0.5_dp, bs_env%eps_eigval_mat_RI, n_dependent)
         CALL parallel_gemm('N', 'N', n_RI, n_RI, n_RI, 1.0_dp, &
                            fm_Minv_coulomb_factor, fm_eps_freq_j, 0.0_dp, fm_work)
         IF (bs_env%unit_nr > 0) THEN
            WRITE (bs_env%unit_nr, '(T2,A)') &
               'Cholesky decomposition failed; screening computed by diagonalization.'
            WRITE (bs_env%unit_nr, '(T2,A,T72,I9)') 'Discarded eigenmodes:', n_dependent
         END IF
      END IF

      CALL cp_fm_to_fm(fm_Minv_V_Minv, fm_W_freq_j)
      CALL cp_fm_syrk('U', 'N', n_RI, 1.0_dp, fm_work, 1, 1, -1.0_dp, fm_W_freq_j)
      CALL cp_fm_uplo_to_full(fm_W_freq_j, fm_work)

      ! Cleanup
      CALL cp_fm_release(fm_work)
      CALL cp_fm_release(fm_eps_freq_j)

      CALL timestop(handle)

   END SUBROUTINE compute_fm_W_freq

! **************************************************************************************************
!> \brief Dielectric matrix ε = Id + Aᵀ χ A = Uᵀ U (A = M⁻¹ Bᵀ, Bᵀ B = V) at one imaginary frequency,
!>        its Cholesky factor U and Tr[ln ε − ε + Id] = Σ_P [2 ln U_PP − ε_PP + 1] (rpa_integrand).
!> \param fm_chi χ_PQ(iω)
!> \param fm_A A = M⁻¹ Bᵀ
!> \param fm_work work matrix (χ A); with keep_eps_in_work it holds ε on exit
!> \param fm_eps on exit U in the upper triangle if info = 0, otherwise overwritten
!> \param info info of the Cholesky decomposition
!> \param symmetrize copy the upper triangle of ε to the lower one before the factorization
!> \param keep_eps_in_work copy ε to fm_work before the factorization
!> \param rpa_integrand Σ_P [2 ln U_PP − ε_PP + 1]; zero if the factorization fails
! **************************************************************************************************
   SUBROUTINE dielectric_matrix_cholesky(fm_chi, fm_A, fm_work, fm_eps, info, symmetrize, &
                                         keep_eps_in_work, rpa_integrand)
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_chi, fm_A, fm_work, fm_eps
      INTEGER, INTENT(OUT)                               :: info
      LOGICAL, INTENT(IN), OPTIONAL                      :: symmetrize, keep_eps_in_work
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: rpa_integrand

      INTEGER                                            :: n_RI
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: diag_eps, diag_U

      CALL cp_fm_get_info(fm_A, nrow_global=n_RI)

      ! ε = Id + Aᵀ (χ A)
      CALL parallel_gemm('N', 'N', n_RI, n_RI, n_RI, 1.0_dp, fm_chi, fm_A, 0.0_dp, fm_work)
      CALL parallel_gemm('T', 'N', n_RI, n_RI, n_RI, 1.0_dp, fm_A, fm_work, 0.0_dp, fm_eps)
      CALL cp_fm_add_on_diag(fm_eps, 1.0_dp)

      IF (PRESENT(symmetrize)) THEN
         IF (symmetrize) CALL cp_fm_uplo_to_full(fm_eps, fm_work)
      END IF
      IF (PRESENT(keep_eps_in_work)) THEN
         IF (keep_eps_in_work) CALL cp_fm_to_fm(fm_eps, fm_work)
      END IF
      IF (PRESENT(rpa_integrand)) THEN
         ALLOCATE (diag_eps(n_RI), diag_U(n_RI))
         CALL cp_fm_get_diag(fm_eps, diag_eps)
      END IF

      ! ε = Uᵀ U
      CALL cp_fm_cholesky_decompose(fm_eps, info_out=info)

      IF (PRESENT(rpa_integrand)) THEN
         rpa_integrand = 0.0_dp
         IF (info == 0) THEN
            CALL cp_fm_get_diag(fm_eps, diag_U)
            rpa_integrand = SUM(2.0_dp*LOG(diag_U) - diag_eps + 1.0_dp)
         END IF
         DEALLOCATE (diag_eps, diag_U)
      END IF

   END SUBROUTINE dielectric_matrix_cholesky

! **************************************************************************************************
!> \brief ...
!> \param fm ...
!> \param bs_env ...
!> \param mat_name ...
!> \param idx ...
! **************************************************************************************************
   SUBROUTINE fm_read(fm, bs_env, mat_name, idx)
      TYPE(cp_fm_type)                                   :: fm
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      CHARACTER(LEN=*)                                   :: mat_name
      INTEGER                                            :: idx

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'fm_read'

      CHARACTER(LEN=default_path_length)                 :: f_chi
      INTEGER                                            :: handle, unit_nr

      CALL timeset(routineN, handle)

      unit_nr = -1
      IF (bs_env%para_env%is_source()) THEN

         f_chi = restart_file_name(bs_env%prefix, mat_name, idx, ".matrix")

         CALL open_file(file_name=TRIM(f_chi), file_action="READ", file_form="UNFORMATTED", &
                        file_position="REWIND", file_status="OLD", unit_number=unit_nr)

      END IF

      CALL cp_fm_read_unformatted(fm, unit_nr)

      IF (bs_env%para_env%is_source()) CALL close_file(unit_number=unit_nr)

      CALL timestop(handle)

   END SUBROUTINE fm_read

! **************************************************************************************************
!> \brief Write a GW restart matrix when requested by the print key.
!> \param fm Matrix to write, or reusable conversion buffer when matrix is supplied.
!> \param matrix_index ...
!> \param matrix_name ...
!> \param qs_env ...
!> \param matrix Optional DBCSR source, converted to fm only when output is enabled.
! **************************************************************************************************
   SUBROUTINE fm_write(fm, matrix_index, matrix_name, qs_env, matrix)
      TYPE(cp_fm_type)                                   :: fm
      INTEGER                                            :: matrix_index
      CHARACTER(LEN=*)                                   :: matrix_name
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_type), INTENT(IN), OPTIONAL             :: matrix

      CHARACTER(LEN=*), PARAMETER :: key = 'PROPERTIES%BANDSTRUCTURE%GW%PRINT%RESTART', &
         routineN = 'fm_write'

      CHARACTER(LEN=default_path_length)                 :: filename
      INTEGER                                            :: handle, unit_nr
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(section_vals_type), POINTER                   :: input

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, input=input)

      logger => cp_get_default_logger()

      IF (BTEST(cp_print_key_should_output(logger%iter_info, input, key), cp_p_file)) THEN

         IF (PRESENT(matrix)) THEN
            CALL cp_fm_set_all(fm, 0.0_dp)
            CALL copy_dbcsr_to_fm(matrix, fm)
         END IF

         ! passed as extension: a middle name is cut after 80 characters, which can remove the index
         filename = restart_file_name("-RESTART_", matrix_name, matrix_index, ".matrix")

         unit_nr = cp_print_key_unit_nr(logger, input, key, extension=TRIM(filename), &
                                        file_form="UNFORMATTED", file_position="REWIND", &
                                        file_action="WRITE")

         CALL cp_fm_write_unformatted(fm, unit_nr)
         IF (unit_nr > 0) THEN
            CALL close_file(unit_nr)
         END IF
      END IF

      CALL timestop(handle)

   END SUBROUTINE fm_write

! **************************************************************************************************
!> \brief Name of a GW restart matrix file, prefix + matrix name + "_" + two-digit index + extension,
!>        e.g. "<project>-RESTART_chi_omega_3.00000E-01_03.matrix".
!> \param prefix file-name prefix
!> \param mat_name matrix name, e.g. chi_name
!> \param idx index (time/frequency point, spin or combined spin and time index), 0 .. 99
!> \param extension appended after the index, e.g. ".matrix"
!> \return the file name
! **************************************************************************************************
   FUNCTION restart_file_name(prefix, mat_name, idx, extension) RESULT(file_name)
      CHARACTER(LEN=*), INTENT(IN)                       :: prefix, mat_name
      INTEGER, INTENT(IN)                                :: idx
      CHARACTER(LEN=*), INTENT(IN)                       :: extension
      CHARACTER(LEN=default_path_length)                 :: file_name

      IF (idx < 10) THEN
         WRITE (file_name, '(3A,I1,A)') TRIM(prefix), TRIM(mat_name), "_0", idx, extension
      ELSE IF (idx < 100) THEN
         WRITE (file_name, '(3A,I2,A)') TRIM(prefix), TRIM(mat_name), "_", idx, extension
      ELSE
         CPABORT('Please implement more than 99 time/frequency points.')
      END IF

   END FUNCTION restart_file_name

! **************************************************************************************************
!> \brief Name of a GW restart matrix with ω of the RI metric erfc(ω r)/r, e.g. chi_omega_3.00000E-01:
!>        files of another RI metric are not found and the matrices are computed again. For a slab,
!>        W(iτ) and Σ^c(±iτ) without the 2D Γ-point correction get the tag _wo_head, Σ^c(iω = 0) with
!>        it the tag _lowdin_head.
!> \param bs_env band-structure environment
!> \param mat_name plain matrix name, e.g. W_time_name
!> \return the matrix name of the restart file
! **************************************************************************************************
   FUNCTION restart_matrix_name(bs_env, mat_name) RESULT(name)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      CHARACTER(LEN=*), INTENT(IN)                       :: mat_name
      CHARACTER(LEN=default_string_length)               :: name

      CHARACTER(LEN=*), PARAMETER                        :: ao_head_tag = "_lowdin_head", &
                                                            wo_head_tag = "_wo_head"

      CHARACTER(LEN=default_string_length)               :: omega_tag

      ! The tags keep restart files of earlier CP2K versions, whose W contains the 2D head, from being read
      name = mat_name
      IF (bs_env%q0_corr%geometry == q0_corr_slab) THEN
         SELECT CASE (mat_name)
         CASE (W_time_name, Sigma_p_name, Sigma_n_name)
            name = TRIM(mat_name)//wo_head_tag
         CASE (Sigma_c_freq_zero_name)
            name = TRIM(mat_name)//ao_head_tag
         END SELECT
      END IF
      WRITE (omega_tag, '(A,ES11.5)') "_omega_", bs_env%ri_metric%omega
      name = TRIM(name)//TRIM(omega_tag)

   END FUNCTION restart_matrix_name

! **************************************************************************************************
!> \brief Deletes the χ(iτ) and W(iτ) restart files of all time points, if present.
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE delete_unnecessary_files(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'delete_unnecessary_files'

      INTEGER                                            :: handle, i_t

      CALL timeset(routineN, handle)

      DO i_t = 1, bs_env%num_time_freq_points

         CALL safe_delete(restart_file_name(bs_env%prefix, restart_matrix_name(bs_env, chi_name), i_t, &
                                            ".matrix"), bs_env)
         CALL safe_delete(restart_file_name(bs_env%prefix, restart_matrix_name(bs_env, W_time_name), i_t, &
                                            ".matrix"), bs_env)

      END DO

      CALL timestop(handle)

   END SUBROUTINE delete_unnecessary_files

! **************************************************************************************************
!> \brief ...
!> \param filename ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE safe_delete(filename, bs_env)
      CHARACTER(LEN=*)                                   :: filename
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'safe_delete'

      INTEGER                                            :: handle
      LOGICAL                                            :: file_exists

      CALL timeset(routineN, handle)

      IF (bs_env%para_env%mepos == 0) THEN

         INQUIRE (file=TRIM(filename), exist=file_exists)
         IF (file_exists) CALL mp_file_delete(TRIM(filename))

      END IF

      CALL timestop(handle)

   END SUBROUTINE safe_delete

! **************************************************************************************************
!> \brief W_f(iω=0) = sum_j w_j W_f(iτ_j) with the time weights w_j of the grid at zero
!>        frequency, into bs_env%fm_W_MIC_freq_zero
!> \param bs_env time grid and its weights; receives fm_W_MIC_freq_zero
!> \param fm_W_MIC_time W_f(iτ_j) for every time point j
! **************************************************************************************************
   SUBROUTINE sum_W_MIC_freq_zero(bs_env, fm_W_MIC_time)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(cp_fm_type), DIMENSION(:)                     :: fm_W_MIC_time

      CHARACTER(LEN=*), PARAMETER :: routineN = 'sum_W_MIC_freq_zero'

      INTEGER                                            :: handle, i_t
      REAL(KIND=dp)                                      :: t_start

      CALL timeset(routineN, handle)

      t_start = m_walltime()
      CALL cp_fm_create(bs_env%fm_W_MIC_freq_zero, bs_env%fm_W_MIC_freq%matrix_struct)
      CALL cp_fm_set_all(bs_env%fm_W_MIC_freq_zero, 0.0_dp)
      DO i_t = 1, bs_env%num_time_freq_points
         CALL cp_fm_scale_and_add(1.0_dp, bs_env%fm_W_MIC_freq_zero, &
                                  bs_env%time_frequency_grid%time_weights_at_zero_frequency(i_t), &
                                  fm_W_MIC_time(i_t))
      END DO
      IF (bs_env%unit_nr > 0) THEN
         WRITE (bs_env%unit_nr, '(T2,A,I11,A,I3,A,F10.1,A)') &
            'Computed W(ω=0,k) for k-point batch', &
            1, ' /', 1, &
            ', Execution time', m_walltime() - t_start, ' s'
      END IF

      CALL timestop(handle)

   END SUBROUTINE sum_W_MIC_freq_zero

! **************************************************************************************************
!> \brief ...
!> \param bs_env ...
!> \param fm_W_MIC_time ...
! **************************************************************************************************
   SUBROUTINE create_fm_W_MIC_time(bs_env, fm_W_MIC_time)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fm_W_MIC_time

      CHARACTER(LEN=*), PARAMETER :: routineN = 'create_fm_W_MIC_time'

      INTEGER                                            :: handle, i_t

      CALL timeset(routineN, handle)

      ALLOCATE (fm_W_MIC_time(bs_env%num_time_freq_points))
      DO i_t = 1, bs_env%num_time_freq_points
         CALL cp_fm_create(fm_W_MIC_time(i_t), bs_env%fm_struct_RI_RI, set_zero=.TRUE.)
      END DO

      CALL timestop(handle)

   END SUBROUTINE create_fm_W_MIC_time

! **************************************************************************************************
!> \brief ...
!> \param bs_env ...
!> \param fm_W_MIC_time ...
!> \param fm_W_MIC_freq_j ...
!> \param j_w ...
! **************************************************************************************************
   SUBROUTINE Fourier_transform_w_to_t(bs_env, fm_W_MIC_time, fm_W_MIC_freq_j, j_w)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fm_W_MIC_time
      TYPE(cp_fm_type)                                   :: fm_W_MIC_freq_j
      INTEGER                                            :: j_w

      CHARACTER(LEN=*), PARAMETER :: routineN = 'Fourier_transform_w_to_t'

      INTEGER                                            :: handle, i_t
      REAL(KIND=dp)                                      :: weight_ij

      CALL timeset(routineN, handle)

      DO i_t = 1, bs_env%num_time_freq_points

         weight_ij = bs_env%time_frequency_grid%cosine_frequency_to_time(i_t, j_w)

         ! actual Fourier transform
         CALL cp_fm_scale_and_add(alpha=1.0_dp, matrix_a=fm_W_MIC_time(i_t), &
                                  beta=weight_ij, matrix_b=fm_W_MIC_freq_j)

      END DO

      CALL timestop(handle)

   END SUBROUTINE Fourier_transform_w_to_t

! **************************************************************************************************
!> \brief ...
!> \param V_tr_R ...
!> \param pot_type ...
!> \param regularization_RI ...
!> \param bs_env ...
!> \param qs_env ...
! **************************************************************************************************
   SUBROUTINE get_V_tr_R(V_tr_R, pot_type, regularization_RI, bs_env, qs_env)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: V_tr_R
      TYPE(coulomb_operator_type)                        :: pot_type
      REAL(KIND=dp)                                      :: regularization_RI
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'get_V_tr_R'

      INTEGER                                            :: handle, img, nimages_scf_desymm
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: sizes_RI
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: col_bsize, row_bsize
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fm_V_tr_R
      TYPE(dbcsr_distribution_type)                      :: dbcsr_dist
      TYPE(dbcsr_type), ALLOCATABLE, DIMENSION(:)        :: mat_V_tr_R
      TYPE(distribution_2d_type), POINTER                :: dist_2d
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_RI
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL timeset(routineN, handle)

      NULLIFY (sab_RI, dist_2d)

      CALL get_qs_env(qs_env=qs_env, &
                      blacs_env=blacs_env, &
                      distribution_2d=dist_2d, &
                      qs_kind_set=qs_kind_set, &
                      particle_set=particle_set)

      ALLOCATE (sizes_RI(bs_env%n_atom))
      CALL get_particle_set(particle_set, qs_kind_set, nsgf=sizes_RI, basis=bs_env%basis_set_RI)
      CALL build_2c_neighbor_lists(sab_RI, bs_env%basis_set_RI, bs_env%basis_set_RI, &
                                   pot_type, "2c_nl_RI", qs_env, sym_ij=.FALSE., &
                                   dist_2d=dist_2d)
      CALL cp_dbcsr_dist2d_to_dist(dist_2d, dbcsr_dist)
      ALLOCATE (row_bsize(SIZE(sizes_RI)))
      ALLOCATE (col_bsize(SIZE(sizes_RI)))
      row_bsize(:) = sizes_RI
      col_bsize(:) = sizes_RI

      nimages_scf_desymm = bs_env%nimages_scf_desymm
      ALLOCATE (mat_V_tr_R(nimages_scf_desymm))
      CALL dbcsr_create(mat_V_tr_R(1), "(RI|RI)", dbcsr_dist, dbcsr_type_no_symmetry, &
                        row_bsize, col_bsize)
      DEALLOCATE (row_bsize, col_bsize)

      DO img = 2, nimages_scf_desymm
         CALL dbcsr_create(mat_V_tr_R(img), template=mat_V_tr_R(1))
      END DO

      CALL build_2c_integrals(mat_V_tr_R, 0.0_dp, qs_env, sab_RI, bs_env%basis_set_RI, &
                              bs_env%basis_set_RI, pot_type, do_kpoints=.TRUE., &
                              ext_kpoints=bs_env%kpoints_scf_desymm, &
                              regularization_RI=regularization_RI)

      ALLOCATE (fm_V_tr_R(nimages_scf_desymm))
      DO img = 1, nimages_scf_desymm
         CALL cp_fm_create(fm_V_tr_R(img), bs_env%fm_struct_RI_RI)
         CALL copy_dbcsr_to_fm(mat_V_tr_R(img), fm_V_tr_R(img))
         CALL dbcsr_release(mat_V_tr_R(img))
      END DO

      IF (.NOT. ALLOCATED(V_tr_R)) THEN
         ALLOCATE (V_tr_R(bs_env%n_RI, bs_env%n_RI, nimages_scf_desymm))
      END IF

      CALL cp_fm_to_replicated_array(fm_V_tr_R, V_tr_R)

      CALL cp_fm_release(fm_V_tr_R)
      CALL dbcsr_distribution_release(dbcsr_dist)
      CALL release_neighbor_list_sets(sab_RI)

      CALL timestop(handle)

   END SUBROUTINE get_V_tr_R

END MODULE gw_utils_compute_V_and_W
