!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Quasiparticle part of static COHSEX at the Γ-point, shared by the tensor-based
!>        and the RI-RS static COHSEX drivers. From Σ^x_µν(k=0) and Σ^c_µν(iω=0,k=0) at the Γ-point:
!>
!>          H^KS C = S C ϵ (Γ-point KS MOs),   O_mn = [C^T O C]_mn,   O = v^xc, Σ^x, Σ^c
!>          H^QP_mn = ϵ_n δ_mn + Σ^x_mn − v^xc_mn + α_mn Σ^c_mn   (occ-vir blocks zero,
!>                       α = COHSEX%SCALE_OCC in occ-occ, COHSEX%SCALE_VIRT in vir-vir)
!>          DIAGONAL:  ϵ_n^DG = H^QP_nn;   QP_UPDATE: H^QP U = U ϵ^CN, QP MOs C U
!>
!>        the restart file of Σ^c(iω=0,k=0) and the references of static COHSEX.
!> \author Ritaj Tyagi
! **************************************************************************************************
MODULE gw_utils_static_cohsex
   USE atomic_kind_types,               ONLY: atomic_kind_type
   USE bibliography,                    ONLY: Hedin1965,&
                                              Hybertsen1986,&
                                              Tyagi2024,&
                                              Tyagi2026,&
                                              cite_reference
   USE cell_types,                      ONLY: cell_type
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_files,                        ONLY: close_file,&
                                              open_file
   USE cp_fm_diag,                      ONLY: cp_fm_syevx
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_diag,&
                                              cp_fm_get_info,&
                                              cp_fm_release,&
                                              cp_fm_to_fm,&
                                              cp_fm_type
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_type
   USE cp_output_handling,              ONLY: cp_print_key_finished_output,&
                                              cp_print_key_should_output,&
                                              cp_print_key_unit_nr
   USE cp_realspace_grid_cube,          ONLY: cp_pw_to_cube
   USE gw_gamma_q0_corr,                ONLY: q0_corr_ao_head_sigma
   USE gw_utils_compute_V_and_W,        ONLY: fm_read,&
                                              fm_write,&
                                              restart_matrix_name
   USE input_constants,                 ONLY: cohsex_qp_update
   USE input_section_types,             ONLY: section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: default_path_length,&
                                              default_string_length,&
                                              dp
   USE machine,                         ONLY: m_walltime
   USE parallel_gemm_api,               ONLY: fm_contract_ABA,&
                                              parallel_gemm
   USE particle_list_types,             ONLY: particle_list_type
   USE particle_types,                  ONLY: particle_type
   USE physcon,                         ONLY: evolt
   USE post_scf_bandstructure_types,    ONLY: Sigma_c_freq_zero_name,&
                                              post_scf_bandstructure_type
   USE post_scf_bandstructure_utils,    ONLY: get_all_VBM_CBM_bandgaps
   USE pw_env_methods,                  ONLY: pw_env_create,&
                                              pw_env_rebuild
   USE pw_env_types,                    ONLY: pw_env_get,&
                                              pw_env_release,&
                                              pw_env_type
   USE pw_pool_types,                   ONLY: pw_pool_type
   USE pw_types,                        ONLY: pw_c1d_gs_type,&
                                              pw_r3d_rs_type
   USE qs_collocate_density,            ONLY: calculate_wavefunction
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_kind_types,                   ONLY: qs_kind_type
   USE qs_mo_io,                        ONLY: write_mo_set_to_output_unit
   USE qs_mo_types,                     ONLY: allocate_mo_set,&
                                              deallocate_mo_set,&
                                              init_mo_set,&
                                              mo_set_type
   USE qs_subsys_types,                 ONLY: qs_subsys_get,&
                                              qs_subsys_type
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'gw_utils_static_cohsex'

   PUBLIC :: cite_static_cohsex, &
             add_ao_head_to_static_Sigma_c, &
             read_Sigma_c_freq_zero, &
             write_Sigma_c_freq_zero, &
             static_cohsex_QP_energies

CONTAINS

! **************************************************************************************************
!> \brief GPW slab: head of the 2D Γ-point correction in the AO basis added to the static Σ^c,
!>          Σ^c_λσ(0) += ½ Σ_n K^(n)(A(λ), A(σ)) [E^n (G^vir − G^occ) E^n]_λσ ;
!>        returns at once without bs_env%q0_corr%ao_head.
!> \param bs_env band-structure environment
!> \param fm_Sigma_c_Gamma Σ^c_λσ(iω=0,k=0) per spin, updated in place
! **************************************************************************************************
   SUBROUTINE add_ao_head_to_static_Sigma_c(bs_env, fm_Sigma_c_Gamma)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(cp_fm_type), DIMENSION(:), INTENT(IN)         :: fm_Sigma_c_Gamma

      INTEGER                                            :: ispin

      IF (.NOT. bs_env%q0_corr%ao_head) RETURN
      DO ispin = 1, bs_env%n_spin
         CALL q0_corr_ao_head_sigma(bs_env, 1, 0.0_dp, ispin, fm_Sigma_c_Gamma(ispin), &
                                    fm_Sigma_c_Gamma(ispin), 0.5_dp)
      END DO

   END SUBROUTINE add_ao_head_to_static_Sigma_c

! **************************************************************************************************
!> \brief Read the static COHSEX restart file Σ^c_λσ(iω=0,k=0), one per spin
!> \param bs_env ...
!> \param fm_Sigma_c_Gamma Σ^c_λσ(iω=0,k=0) per spin, created here
! **************************************************************************************************
   SUBROUTINE read_Sigma_c_freq_zero(bs_env, fm_Sigma_c_Gamma)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fm_Sigma_c_Gamma

      CHARACTER(LEN=*), PARAMETER :: routineN = 'read_Sigma_c_freq_zero'

      INTEGER                                            :: handle, ispin
      REAL(KIND=dp)                                      :: t1

      CALL timeset(routineN, handle)

      ALLOCATE (fm_Sigma_c_Gamma(bs_env%n_spin))
      DO ispin = 1, bs_env%n_spin
         t1 = m_walltime()
         CALL cp_fm_create(fm_Sigma_c_Gamma(ispin), bs_env%fm_s_Gamma%matrix_struct)
         CALL fm_read(fm_Sigma_c_Gamma(ispin), bs_env, restart_matrix_name(bs_env, Sigma_c_freq_zero_name), &
                      ispin)
         IF (bs_env%unit_nr > 0) THEN
            WRITE (bs_env%unit_nr, '(T2,A,T55,A,F10.1,A)') &
               'Read Σ^c(k=0) from file,', ' Execution time', m_walltime() - t1, ' s'
         END IF
      END DO

      IF (bs_env%unit_nr > 0) WRITE (bs_env%unit_nr, '(A)') ' '

      CALL timestop(handle)

   END SUBROUTINE read_Sigma_c_freq_zero

! **************************************************************************************************
!> \brief Restart file of Σ^c(iω=0,k=0), one per spin.
!> \param bs_env band-structure environment
!> \param qs_env QS environment
!> \param fm_Sigma_c_Gamma Σ^c_λσ(iω = 0), one per spin
! **************************************************************************************************
   SUBROUTINE write_Sigma_c_freq_zero(bs_env, qs_env, fm_Sigma_c_Gamma)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_fm_type), DIMENSION(:), INTENT(IN)         :: fm_Sigma_c_Gamma

      INTEGER                                            :: ispin

      DO ispin = 1, bs_env%n_spin
         CALL fm_write(fm_Sigma_c_Gamma(ispin), ispin, restart_matrix_name(bs_env, Sigma_c_freq_zero_name), &
                       qs_env)
      END DO

   END SUBROUTINE write_Sigma_c_freq_zero

! **************************************************************************************************
!> \brief References of static COHSEX; with QP_UPDATE the quasiparticle update, and the scaled
!>        self-energy if requested.
!> \param bs_env band-structure environment
! **************************************************************************************************
   SUBROUTINE cite_static_cohsex(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CALL cite_reference(Hedin1965)
      CALL cite_reference(Hybertsen1986)
      IF (bs_env%cohsex_flavor == cohsex_qp_update) CALL cite_reference(Tyagi2024)
      IF (bs_env%cohsex_scale_occ /= 1.0_dp .OR. bs_env%cohsex_scale_virt /= 1.0_dp) THEN
         CALL cite_reference(Tyagi2026)
      END IF

   END SUBROUTINE cite_static_cohsex

! **************************************************************************************************
!> \brief Static COHSEX quasiparticle energies at the Γ-point (see the module description):
!>        Σ^x, v^xc, Σ^c at the Γ-point -> O_mn = [C^T O C]_mn -> H^QP; then the VBM, CBM and band gaps.
!>        Releases fm_Sigma_x_Gamma and fm_Sigma_c_Gamma.
!> \param bs_env ...
!> \param qs_env ...
!> \param fm_Sigma_x_Gamma Σ^x_µν(k=0) per spin
!> \param fm_Sigma_c_Gamma Σ^c_µν(iω=0,k=0) per spin
! **************************************************************************************************
   SUBROUTINE static_cohsex_QP_energies(bs_env, qs_env, fm_Sigma_x_Gamma, fm_Sigma_c_Gamma)

      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fm_Sigma_x_Gamma, fm_Sigma_c_Gamma

      CHARACTER(LEN=*), PARAMETER :: routineN = 'static_cohsex_QP_energies'

      INTEGER                                            :: handle, ikp, ispin
      TYPE(cp_fm_type)                                   :: fm_Sigma_c_mo, fm_Sigma_x_mo, fm_V_xc_mo

      CALL timeset(routineN, handle)

      ! MO-basis operator matrices (n_ao x n_ao)
      CALL cp_fm_create(fm_V_xc_mo, bs_env%fm_s_Gamma%matrix_struct)
      CALL cp_fm_create(fm_Sigma_x_mo, bs_env%fm_s_Gamma%matrix_struct)
      CALL cp_fm_create(fm_Sigma_c_mo, bs_env%fm_s_Gamma%matrix_struct)

      DO ispin = 1, bs_env%n_spin

         ! O_mn = Σ_µν C_µm O_µν C_νn for O = v^xc, Σ^x, Σ^c(iω=0) with the Γ-point KS MOs C_µn.
         ! These are the MOs of G and W; the same C transforms the QP orbitals back to the AO basis.
         CALL fm_contract_ABA(bs_env%fm_mo_coeff_Gamma(ispin), bs_env%fm_V_xc_Gamma(ispin), fm_V_xc_mo)
         CALL fm_contract_ABA(bs_env%fm_mo_coeff_Gamma(ispin), fm_Sigma_x_Gamma(ispin), fm_Sigma_x_mo)
         CALL fm_contract_ABA(bs_env%fm_mo_coeff_Gamma(ispin), fm_Sigma_c_Gamma(ispin), fm_Sigma_c_mo)

         ! every band/DOS k-point is the Γ-point (setup_kpoints_DOS_Gamma)
         DO ikp = 1, bs_env%nkp_bs_and_DOS
            bs_env%eigenval_scf(:, ikp, ispin) = bs_env%eigenval_scf_Gamma(:, ispin)
            CALL diagonalize_and_print(bs_env, qs_env, fm_Sigma_x_mo, fm_V_xc_mo, fm_Sigma_c_mo, &
                                       ikp, ispin)
         END DO

      END DO ! ispin

      CALL get_all_VBM_CBM_bandgaps(bs_env)

      CALL cp_fm_release(fm_Sigma_x_Gamma)
      CALL cp_fm_release(fm_Sigma_c_Gamma)
      CALL cp_fm_release(fm_V_xc_mo)
      CALL cp_fm_release(fm_Sigma_x_mo)
      CALL cp_fm_release(fm_Sigma_c_mo)

      CALL timestop(handle)

   END SUBROUTINE static_cohsex_QP_energies

! **************************************************************************************************
!> \brief Build the static COHSEX quasiparticle Hamiltonian H^QP at the Γ-point and print the
!>        diagonal energies ϵ^DG = H^QP_nn (COHSEX DIAGONAL); with COHSEX QP_UPDATE also
!>        diagonalize H^QP and print the canonical energies ϵ^CN and the canonical MOs C U
!> \param bs_env ...
!> \param qs_env ...
!> \param fm_Sigma_x_mo Σ^x_mn in the Γ-point KS-MO basis
!> \param fm_V_xc_mo v^xc_mn in the Γ-point KS-MO basis
!> \param fm_Sigma_c_mo Σ^c_mn(iω=0) in the Γ-point KS-MO basis
!> \param ikp index in the band/DOS k-point list (every entry is Γ)
!> \param ispin ...
! **************************************************************************************************
   SUBROUTINE diagonalize_and_print(bs_env, qs_env, fm_Sigma_x_mo, fm_V_xc_mo, fm_Sigma_c_mo, &
                                    ikp, ispin)

      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_fm_type)                                   :: fm_Sigma_x_mo, fm_V_xc_mo, fm_Sigma_c_mo
      INTEGER                                            :: ikp, ispin

      CHARACTER(LEN=*), PARAMETER :: routineN = 'diagonalize_and_print'

      CHARACTER(LEN=3)                                   :: occ_vir
      CHARACTER(LEN=default_string_length)               :: fname
      INTEGER                                            :: handle, i_col, i_row, ikp_for_print, &
                                                            iunit, j_col, j_row, m, n_mo, &
                                                            ncol_local, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      LOGICAL                                            :: is_bandstruc_kpoint, print_DOS_kpoints, &
                                                            print_ikp, qp_update
      REAL(KIND=dp)                                      :: val
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: diag_Sigma_c, diag_Sigma_x, diag_SP, &
                                                            diag_V_xc, SP_eigval
      TYPE(cp_fm_type)                                   :: fm_SP_mat, SP_eigvec, SP_eigvec_ao

      CALL timeset(routineN, handle)

      n_mo = bs_env%n_ao
      ! COHSEX QP_UPDATE: diagonalize H^QP (canonical energies and MOs); DIAGONAL: ϵ^DG only
      qp_update = (bs_env%cohsex_flavor == cohsex_qp_update)

      CALL cp_fm_create(fm_SP_mat, bs_env%fm_s_Gamma%matrix_struct)

      ALLOCATE (SP_eigval(n_mo))
      SP_eigval(:) = 0.0_dp

      ! Build the static COHSEX QP Hamiltonian directly in the distributed fm by looping
      ! over local elements only (global indices from row_indices/col_indices):
      !   occ-occ block : Σ^x - v^xc + α Σ^c   (α = COHSEX_SCALE_OCC)
      !   vir-vir block : Σ^x - v^xc + α Σ^c   (α = COHSEX_SCALE_VIRT)
      !   occ-vir / vir-occ : 0, i.e. occupied and virtual states are not mixed
      !   diagonal additionally gets + ϵ^DFT_nk
      CALL cp_fm_get_info(fm_SP_mat, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)

!$OMP PARALLEL DO COLLAPSE(2) DEFAULT(NONE) &
!$OMP             SHARED(ncol_local, nrow_local, col_indices, row_indices, bs_env, ispin, ikp, &
!$OMP                    fm_Sigma_x_mo, fm_V_xc_mo, fm_Sigma_c_mo, fm_SP_mat) &
!$OMP             PRIVATE(i_col, i_row, j_col, j_row, val)
      DO i_col = 1, ncol_local
         DO i_row = 1, nrow_local
            j_col = col_indices(i_col)
            j_row = row_indices(i_row)
            IF (j_row <= bs_env%n_occ(ispin) .AND. j_col <= bs_env%n_occ(ispin)) THEN
               val = fm_Sigma_x_mo%local_data(i_row, i_col) &
                     - fm_V_xc_mo%local_data(i_row, i_col) &
                     + bs_env%cohsex_scale_occ*fm_Sigma_c_mo%local_data(i_row, i_col)
            ELSE IF (j_row > bs_env%n_occ(ispin) .AND. j_col > bs_env%n_occ(ispin)) THEN
               val = fm_Sigma_x_mo%local_data(i_row, i_col) &
                     - fm_V_xc_mo%local_data(i_row, i_col) &
                     + bs_env%cohsex_scale_virt*fm_Sigma_c_mo%local_data(i_row, i_col)
            ELSE
               val = 0.0_dp
            END IF
            IF (j_row == j_col) val = val + bs_env%eigenval_scf(j_row, ikp, ispin)
            fm_SP_mat%local_data(i_row, i_col) = val
         END DO
      END DO
!$OMP END PARALLEL DO

      ! diagonal elements (for the per-MO QP printout) before diagonalization
      ALLOCATE (diag_SP(n_mo), diag_Sigma_c(n_mo), diag_Sigma_x(n_mo), diag_V_xc(n_mo))
      CALL cp_fm_get_diag(fm_SP_mat, diag_SP)
      CALL cp_fm_get_diag(fm_Sigma_c_mo, diag_Sigma_c)
      CALL cp_fm_get_diag(fm_Sigma_x_mo, diag_Sigma_x)
      CALL cp_fm_get_diag(fm_V_xc_mo, diag_V_xc)

      IF (qp_update) THEN
         ! canonical static COHSEX: H^QP U = U ϵ^CN (the occ-virt blocks are zero)
         CALL cp_fm_create(SP_eigvec, bs_env%fm_s_Gamma%matrix_struct)
         CALL cp_fm_create(SP_eigvec_ao, bs_env%fm_s_Gamma%matrix_struct)
         CALL cp_fm_syevx(matrix=fm_SP_mat, eigenvectors=SP_eigvec, eigenvalues=SP_eigval)

         ! QP orbitals in the AO basis: C U, with the Γ-point KS MOs C used for O_mn
         CALL parallel_gemm(transa="N", transb="N", m=n_mo, n=n_mo, k=n_mo, alpha=1.0_dp, &
                            matrix_a=bs_env%fm_mo_coeff_Gamma(ispin), matrix_b=SP_eigvec, &
                            beta=0.0_dp, matrix_c=SP_eigvec_ao)
      ELSE
         ! diagonal static COHSEX: ϵ^DG = H^QP_nn, no diagonalization
         SP_eigval(:) = diag_SP(:)
      END IF

      bs_env%eigenval_GW(:, ikp, ispin) = SP_eigval(:)
      IF (ALLOCATED(bs_env%eigenval_G0W0)) THEN
         bs_env%eigenval_G0W0(:, ikp, ispin) = SP_eigval(:)
      END IF
      DO m = 1, n_mo
         bs_env%eigenval_HF(m, ikp, ispin) = bs_env%eigenval_scf(m, ikp, ispin) + &
                                             diag_Sigma_x(m) - diag_V_xc(m)
      END DO

      ! only print eigenvalues of DOS k-points in case no bandstructure path has been given;
      ! in kpoints_DOS the last nkp_only_bs entries are the bandstructure-path k-points
      print_DOS_kpoints = (bs_env%nkp_only_bs <= 0)
      is_bandstruc_kpoint = (ikp > bs_env%nkp_only_DOS)
      print_ikp = print_DOS_kpoints .OR. is_bandstruc_kpoint

      !! Printing Quasiparticle energies to a file
      IF (bs_env%para_env%is_source() .AND. print_ikp) THEN

         IF (print_DOS_kpoints) THEN
            ikp_for_print = ikp
         ELSE
            ikp_for_print = ikp - bs_env%nkp_only_DOS
         END IF

         fname = "Quasiparticle_energies_singlepole"
         IF (ikp_for_print == 1 .AND. ispin == 1) THEN
            CALL open_file(TRIM(fname), unit_number=iunit, file_status="REPLACE", file_action="WRITE")
         ELSE
            CALL open_file(TRIM(fname), unit_number=iunit, file_status="OLD", file_action="WRITE", &
                           file_position="APPEND")
         END IF

         WRITE (iunit, "(A)") " "
         WRITE (iunit, "(A10,I7,A25,3F10.4)") "kpoint: ", ikp_for_print, "coordinate: ", &
            bs_env%kpoints_DOS%xkp(:, ikp)
         WRITE (iunit, "(A)") " "
         IF (qp_update) THEN
            WRITE (iunit, "(A5,A24,2A17,A16,A18,A18)") "n", "ϵ_nk^DFT (eV)", "Σ^c_nk (eV)", &
               "Σ^x_nk (eV)", "v_nk^xc (eV)", "ϵ_nk^DG (eV)", "ϵ_nk^CN (eV)"
         ELSE
            WRITE (iunit, "(A5,A24,2A17,A16,A18)") "n", "ϵ_nk^DFT (eV)", "Σ^c_nk (eV)", &
               "Σ^x_nk (eV)", "v_nk^xc (eV)", "ϵ_nk^DG (eV)"
         END IF
         WRITE (iunit, "(A)") " "

         DO m = 1, n_mo
            IF (m <= bs_env%n_occ(ispin)) occ_vir = 'occ'
            IF (m > bs_env%n_occ(ispin)) occ_vir = 'vir'
            IF (qp_update) THEN
               WRITE (iunit, "(I5,3A,4F16.3,F17.3,F17.3)") m, ' (', occ_vir, ') ', &
                  bs_env%eigenval_scf(m, ikp, ispin)*evolt, &
                  diag_Sigma_c(m)*evolt, &
                  diag_Sigma_x(m)*evolt, &
                  diag_V_xc(m)*evolt, &
                  diag_SP(m)*evolt, &
                  SP_eigval(m)*evolt
            ELSE
               WRITE (iunit, "(I5,3A,4F16.3,F17.3)") m, ' (', occ_vir, ') ', &
                  bs_env%eigenval_scf(m, ikp, ispin)*evolt, &
                  diag_Sigma_c(m)*evolt, &
                  diag_Sigma_x(m)*evolt, &
                  diag_V_xc(m)*evolt, &
                  diag_SP(m)*evolt
            END IF
         END DO

         WRITE (iunit, "(A)") " "

         CALL close_file(iunit)
      END IF

      IF (qp_update) THEN
         ! canonical MO energies/coefficients and MO cubes (DFT%PRINT%MO, DFT%PRINT%MO_CUBES);
         ! every k-point in the list is Γ, so print once
         IF (ikp == 1) THEN
            CALL print_static_cohsex_mos(bs_env, qs_env, SP_eigvec_ao, SP_eigval, ispin)
         END IF
         CALL cp_fm_release(SP_eigvec)
         CALL cp_fm_release(SP_eigvec_ao)
      END IF

      CALL cp_fm_release(fm_SP_mat)
      DEALLOCATE (SP_eigval, diag_SP, diag_Sigma_c, diag_Sigma_x, diag_V_xc)

      CALL timestop(handle)

   END SUBROUTINE diagonalize_and_print

! **************************************************************************************************
!> \brief Print static COHSEX QP MO energies/occupations/coefficients and MO cubes at the Γ-point,
!>        reusing the standard DFT%PRINT%MO / DFT%PRINT%MO_CUBES print keys.
!> \param bs_env ...
!> \param qs_env ...
!> \param fm_qp_mo_ao ...
!> \param qp_eigval ...
!> \param ispin ...
! **************************************************************************************************
   SUBROUTINE print_static_cohsex_mos(bs_env, qs_env, fm_qp_mo_ao, qp_eigval, ispin)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_fm_type)                                   :: fm_qp_mo_ao
      REAL(KIND=dp), DIMENSION(:)                        :: qp_eigval
      INTEGER                                            :: ispin

      CHARACTER(LEN=*), PARAMETER :: routineN = 'print_static_cohsex_mos'

      CHARACTER(LEN=5)                                   :: spin_label
      CHARACTER(LEN=default_path_length)                 :: fname, title
      INTEGER                                            :: first_mo, handle, ivector, last_mo, &
                                                            n_mo, nelectron, nhomo, nlumo, unit_nr
      INTEGER, DIMENSION(:), POINTER                     :: stride
      LOGICAL                                            :: own_pw_env, print_coeff, print_cubes, &
                                                            print_energies, print_mo, print_occ
      REAL(KIND=dp)                                      :: maxocc
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(mo_set_type)                                  :: qp_mo_set
      TYPE(particle_list_type), POINTER                  :: particles
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(pw_c1d_gs_type)                               :: wf_g
      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(pw_pool_type), POINTER                        :: auxbas_pw_pool
      TYPE(pw_r3d_rs_type)                               :: wf_r
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(qs_subsys_type), POINTER                      :: subsys
      TYPE(section_vals_type), POINTER                   :: dft_section, input

      CALL timeset(routineN, handle)

      n_mo = bs_env%n_ao

      CALL get_qs_env(qs_env, input=input)
      dft_section => section_vals_get_subs_vals(input, "DFT")
      logger => cp_get_default_logger()

      ! ---------------------------------------------------------------------------------------
      ! MO energies / occupation numbers / coefficients
      ! ---------------------------------------------------------------------------------------
      CALL section_vals_val_get(dft_section, "PRINT%MO%ENERGIES", l_val=print_energies)
      CALL section_vals_val_get(dft_section, "PRINT%MO%COEFFICIENTS", l_val=print_coeff)
      CALL section_vals_val_get(dft_section, "PRINT%MO%OCCUPATION_NUMBERS", l_val=print_occ)
      print_mo = (cp_print_key_should_output(logger%iter_info, dft_section, "PRINT%MO") /= 0)

      IF (print_mo .AND. (print_energies .OR. print_occ .OR. print_coeff)) THEN

         ! occupation numbers of the QP states: the lowest n_occ are occupied
         IF (bs_env%n_spin == 1) THEN
            maxocc = 2.0_dp
         ELSE
            maxocc = 1.0_dp
         END IF
         nelectron = NINT(maxocc*REAL(bs_env%n_occ(ispin), KIND=dp))

         CALL allocate_mo_set(qp_mo_set, nao=n_mo, nmo=n_mo, nelectron=nelectron, &
                              n_el_f=REAL(nelectron, KIND=dp), maxocc=maxocc, &
                              flexible_electron_count=0.0_dp)
         CALL init_mo_set(qp_mo_set, fm_struct=fm_qp_mo_ao%matrix_struct, name="static_cohsex")
         qp_mo_set%eigenvalues(:) = qp_eigval(:)
         CALL cp_fm_to_fm(fm_qp_mo_ao, qp_mo_set%mo_coeff)

         CALL get_qs_env(qs_env, particle_set=particle_set, qs_kind_set=qs_kind_set)

         IF (bs_env%n_spin == 1) THEN
            CALL write_mo_set_to_output_unit(qp_mo_set, qs_kind_set, particle_set, dft_section, &
                                             4, 0, final_mos=.TRUE.)
         ELSE
            IF (ispin == 1) THEN
               spin_label = "ALPHA"
            ELSE
               spin_label = "BETA"
            END IF
            CALL write_mo_set_to_output_unit(qp_mo_set, qs_kind_set, particle_set, dft_section, &
                                             4, 0, final_mos=.TRUE., spin=TRIM(spin_label))
         END IF

         CALL deallocate_mo_set(qp_mo_set)
      END IF

      ! ---------------------------------------------------------------------------------------
      ! MO cubes
      ! ---------------------------------------------------------------------------------------
      print_cubes = (cp_print_key_should_output(logger%iter_info, dft_section, "PRINT%MO_CUBES") /= 0)

      IF (print_cubes) THEN
         CALL section_vals_val_get(dft_section, "PRINT%MO_CUBES%NHOMO", i_val=nhomo)
         CALL section_vals_val_get(dft_section, "PRINT%MO_CUBES%NLUMO", i_val=nlumo)
         CALL section_vals_val_get(dft_section, "PRINT%MO_CUBES%STRIDE", i_vals=stride)

         IF (nhomo == -1) nhomo = bs_env%n_occ(ispin)
         IF (nlumo == -1) nlumo = n_mo - bs_env%n_occ(ispin)
         first_mo = MAX(1, bs_env%n_occ(ispin) - nhomo + 1)
         last_mo = MIN(n_mo, bs_env%n_occ(ispin) + nlumo)

         CALL get_qs_env(qs_env, &
                         atomic_kind_set=atomic_kind_set, &
                         qs_kind_set=qs_kind_set, &
                         cell=cell, &
                         dft_control=dft_control, &
                         particle_set=particle_set, &
                         pw_env=pw_env, &
                         subsys=subsys)
         CALL qs_subsys_get(subsys, particles=particles)

         ! GW releases the SCF grids (create_and_init_bs_env_for_gw, kept for GAPW): collocate on
         ! private grids
         own_pw_env = .NOT. ASSOCIATED(pw_env)
         IF (own_pw_env) THEN
            CALL pw_env_create(pw_env)
            CALL pw_env_rebuild(pw_env, qs_env)
         END IF

         CALL pw_env_get(pw_env, auxbas_pw_pool=auxbas_pw_pool)
         CALL auxbas_pw_pool%create_pw(wf_r)
         CALL auxbas_pw_pool%create_pw(wf_g)

         DO ivector = first_mo, last_mo
            CALL calculate_wavefunction(fm_qp_mo_ao, ivector, wf_r, wf_g, atomic_kind_set, &
                                        qs_kind_set, cell, dft_control, particle_set, pw_env)

            WRITE (fname, '(A,I5.5,A,I1)') "static_cohsex_WFN_", ivector, "_", ispin
            unit_nr = cp_print_key_unit_nr(logger, dft_section, "PRINT%MO_CUBES", &
                                           extension=".cube", middle_name=TRIM(fname), &
                                           file_position="REWIND", log_filename=.FALSE.)
            WRITE (title, *) "static COHSEX WAVEFUNCTION ", ivector, " spin ", ispin, &
               " i.e. HOMO ", ivector - bs_env%n_occ(ispin)
            CALL cp_pw_to_cube(wf_r, unit_nr, title, particles, stride=stride)
            CALL cp_print_key_finished_output(unit_nr, logger, dft_section, "PRINT%MO_CUBES")
         END DO

         CALL auxbas_pw_pool%give_back_pw(wf_r)
         CALL auxbas_pw_pool%give_back_pw(wf_g)
         IF (own_pw_env) CALL pw_env_release(pw_env)
      END IF

      CALL timestop(handle)

   END SUBROUTINE print_static_cohsex_mos

END MODULE gw_utils_static_cohsex
