!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Routines for the full diagonalization of GW + Bethe-Salpeter for computing
!> electronic excitations
!> \par History
!>      10.2023 created [Maximilian Graml]
! **************************************************************************************************
MODULE bse_full_diag

   USE bse_print,                       ONLY: print_excitation_energies,&
                                              print_exciton_descriptors,&
                                              print_optical_properties,&
                                              print_output_header,&
                                              print_transition_amplitudes
   USE bse_properties,                  ONLY: calculate_NTOs,&
                                              exciton_descr_type,&
                                              get_exciton_descriptors,&
                                              get_oscillator_strengths
   USE bse_types,                       ONLY: bse_env_type
   USE bse_util,                        ONLY: assemble_joint_ov_slab,&
                                              comp_eigvec_coeff_BSE,&
                                              get_bse_spin_block_layout,&
                                              get_multipoles_mo,&
                                              occ_of_ia,&
                                              reshuffle_eigvec,&
                                              virt_of_ia
   USE cp_blacs_env,                    ONLY: cp_blacs_env_create,&
                                              cp_blacs_env_release,&
                                              cp_blacs_env_type
   USE cp_control_types,                ONLY: dft_control_type,&
                                              tddfpt2_control_type
   USE cp_fm_basic_linalg,              ONLY: cp_fm_column_scale,&
                                              cp_fm_row_scale,&
                                              cp_fm_scale,&
                                              cp_fm_scale_and_add
   USE cp_fm_cholesky,                  ONLY: cp_fm_cholesky_decompose
   USE cp_fm_diag,                      ONLY: choose_eigv_solver
   USE cp_fm_redistribution,            ONLY: cp_fm_permute
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: &
        cp_fm_create, cp_fm_get_diag, cp_fm_get_info, cp_fm_get_submatrix, cp_fm_release, &
        cp_fm_set_all, cp_fm_to_fm, cp_fm_to_fm_submat, cp_fm_to_fm_triangular, cp_fm_type
   USE exstates_types,                  ONLY: excited_energy_type
   USE input_constants,                 ONLY: bse_iterdiag,&
                                              bse_screening_alpha,&
                                              bse_screening_rpa,&
                                              bse_screening_w0,&
                                              bse_singlet,&
                                              bse_triplet
   USE kinds,                           ONLY: dp
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE particle_types,                  ONLY: particle_type
   USE physcon,                         ONLY: evolt
   USE qs_subsys_types,                 ONLY: qs_subsys_get
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'bse_full_diag'

   PUBLIC :: create_A, diagonalize_A, create_B, create_A_and_B, create_hermitian_form_of_ABBA, &
             diagonalize_C, postprocess_bse, create_hermitian_form_rpa

CONTAINS

! **************************************************************************************************
!> \brief Matrix A constructed from GW energies and 3c-B-matrices (cf. subroutine screen_slabs)
!>   A_ia,jb = (ε_a-ε_i) δ_ij δ_ab + α * v_ia,jb - W_ij,ab
!>   ε_a, ε_i are GW singleparticle energies from Eigenval_reduced
!>   α is a spin-dependent factor
!>   v_ia,jb = \sum_P B^P_ia B^P_jb (unscreened Coulomb interaction)
!>   W_ij,ab = \sum_P \bar{B}^P_ij B^P_ab (screened Coulomb interaction)
!> \param fm_S_ia ...
!> \param fm_S_bar_ij ...
!> \param fm_S_ab ...
!> \param fm_A ...
!> \param Eigenval ...
!> \param unit_nr ...
!> \param homo ...
!> \param virtual ...
!> \param dimen_RI ...
!> \param bse_env the BSE environment (settings; para_env, dft_control, exstate_env)
!> \param fm_S_ij ...
!> \param mo_coeff ...
! **************************************************************************************************
   SUBROUTINE create_A(fm_S_ia, fm_S_bar_ij, fm_S_ab, &
                       fm_A, Eigenval, unit_nr, &
                       homo, virtual, dimen_RI, bse_env, fm_S_ij, mo_coeff)

      TYPE(cp_fm_type), DIMENSION(:), INTENT(IN)         :: fm_S_ia, fm_S_bar_ij, fm_S_ab
      TYPE(cp_fm_type), INTENT(INOUT)                    :: fm_A
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: Eigenval
      INTEGER, INTENT(IN)                                :: unit_nr
      INTEGER, DIMENSION(:), INTENT(IN)                  :: homo, virtual
      INTEGER, INTENT(IN)                                :: dimen_RI
      TYPE(bse_env_type), INTENT(IN)                     :: bse_env
      TYPE(cp_fm_type), DIMENSION(:), INTENT(IN)         :: fm_S_ij, mo_coeff

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'create_A'

      INTEGER :: a_virt_row, handle, i_occ_row, i_row_global, ii, isp, j_col_global, jj, k_isp, &
         k_ov, n_ov_joint, ncol_local_A, nrow_local_A, nspins, sizeeigen
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: eig_offsets, n_ov, offsets
      INTEGER, DIMENSION(4)                              :: reordering
      INTEGER, DIMENSION(:), POINTER                     :: col_indices_A, row_indices_A
      REAL(KIND=dp)                                      :: alpha, alpha_screening, eigen_diff
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct_A, fm_struct_mixed, &
                                                            fm_struct_mixedtwo, fm_struct_mocoeff, &
                                                            fm_struct_S_joint, fm_struct_W
      TYPE(cp_fm_type)                                   :: fm_A_copy, fm_S_joint, fm_V, fm_Via, &
                                                            fm_viabc, fm_vijia, fm_W
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(excited_energy_type), POINTER                 :: ex_env
      TYPE(tddfpt2_control_type), POINTER                :: tddfpt_control

      CALL timeset(routineN, handle)

      nspins = SIZE(homo)
      ALLOCATE (n_ov(nspins), offsets(nspins), eig_offsets(nspins))
      CALL get_bse_spin_block_layout(homo, virtual, n_ov, offsets, n_ov_joint)
      ! Flat Eigenval layout: sigma-block isp at eig_offsets(isp)+1 .. eig_offsets(isp)+homo(isp)+virtual(isp)
      eig_offsets(1) = 0
      DO isp = 2, nspins
         eig_offsets(isp) = eig_offsets(isp - 1) + homo(isp - 1) + virtual(isp - 1)
      END DO

      NULLIFY (dft_control, tddfpt_control)
      dft_control => bse_env%dft_control
      tddfpt_control => dft_control%tddfpt2_control

      IF (unit_nr > 0 .AND. bse_env%bse_debug_print) THEN
         WRITE (unit_nr, '(T2,A10,T13,A10)') 'BSE|DEBUG|', 'Creating A'
      END IF

      !Determines factor of exchange term, depending on requested spin configuration (cf. input_constants.F)
      SELECT CASE (bse_env%bse_spin_config)
      CASE (bse_singlet)
         alpha = 2.0_dp
      CASE (bse_triplet)
         alpha = 0.0_dp
      END SELECT
      ! For open-shell (nspins>1): each spin block contributes once; SPIN_CONFIG is ignored.
      IF (nspins > 1) THEN
         CALL cp_warn(__LOCATION__, &
                      "BSE: SPIN_CONFIG ignored for open-shell reference; using alpha=1.")
         alpha = 1.0_dp
      END IF

      IF (bse_env%screening_method == bse_screening_alpha) THEN
         alpha_screening = bse_env%screening_factor
      ELSE
         alpha_screening = 1.0_dp
      END IF

      ! create the blacs env for ij matrices (NOT fm_S_ia%matrix_struct related parallel_gemms!)
      NULLIFY (blacs_env)
      CALL cp_blacs_env_create(blacs_env=blacs_env, para_env=bse_env%para_env)

      ! We have to use the same blacs_env for A as for the matrices fm_S_ia from RPA
      ! Logic: A_ia,jb = (ε_a-ε_i) δ_ij δ_ab + α * v_ia,jb - W_ij,ab
      ! We create v_ia,jb and W_ij,ab, then we communicate entries from local W_ij,ab
      ! to the full matrix v_ia,jb. By adding these and the energy diffenences: v_ia,jb -> A_ia,jb
      ! We use the A matrix already from the start instead of v
      CALL cp_fm_struct_create(fm_struct_A, context=fm_S_ia(1)%matrix_struct%context, &
                               nrow_global=n_ov_joint, ncol_global=n_ov_joint, &
                               para_env=fm_S_ia(1)%matrix_struct%para_env)
      CALL cp_fm_create(fm_A, fm_struct_A, name="fm_A_iajb")
      CALL cp_fm_set_all(fm_A, 0.0_dp)
      ! fm_A_copy only used in the TDDFPT do_bse_w_only path (closed-shell only)
      IF (tddfpt_control%do_bse_w_only .AND. nspins == 1) THEN
         CALL cp_fm_create(fm_A_copy, fm_struct_A, name="fm_A_iajb")
         CALL cp_fm_set_all(fm_A_copy, 0.0_dp)
      END IF
      IF (tddfpt_control%bse_control%do_explicit) THEN
         CALL cp_fm_create(fm_Via, fm_struct_A, name="fm_W_ijab")
         CALL cp_fm_set_all(fm_Via, 0.0_dp)
      END IF

      ! Create A matrix from GW Energies, v_ia,jb and W_ij,ab
      ! v_ia,jb = \sum_P B^P_ia B^P_jb  (Coulomb)
      IF ((.NOT. tddfpt_control%do_bse) .AND. (.NOT. tddfpt_control%do_bse_w_only)) THEN
      IF (nspins > 1) THEN
         ! Assemble joint ia-slab for a single Coulomb gemm across all spin blocks
         CALL cp_fm_struct_create(fm_struct_S_joint, &
                                  context=fm_S_ia(1)%matrix_struct%context, &
                                  nrow_global=dimen_RI, ncol_global=n_ov_joint, &
                                  para_env=fm_S_ia(1)%matrix_struct%para_env)
         CALL cp_fm_create(fm_S_joint, fm_struct_S_joint, name="fm_S_ia_joint")
         CALL cp_fm_set_all(fm_S_joint, 0.0_dp)
         CALL assemble_joint_ov_slab(fm_S_ia, offsets, n_ov, dimen_RI, fm_S_joint)
         CALL parallel_gemm(transa="T", transb="N", m=n_ov_joint, n=n_ov_joint, k=dimen_RI, &
                            alpha=alpha, matrix_a=fm_S_joint, matrix_b=fm_S_joint, beta=0.0_dp, &
                            matrix_c=fm_A)
         CALL cp_fm_release(fm_S_joint)
         CALL cp_fm_struct_release(fm_struct_S_joint)
      ELSE
         CALL parallel_gemm(transa="T", transb="N", m=homo(1)*virtual(1), n=homo(1)*virtual(1), &
                            k=dimen_RI, alpha=alpha, &
                            matrix_a=fm_S_ia(1), matrix_b=fm_S_ia(1), &
                            beta=0.0_dp, matrix_c=fm_A)
      END IF
      END IF
      IF (tddfpt_control%bse_control%do_explicit) THEN
         CALL parallel_gemm(transa="T", transb="N", m=homo(1)*virtual(1), n=homo(1)*virtual(1), &
                            k=dimen_RI, alpha=alpha, &
                            matrix_a=fm_S_ia(1), matrix_b=fm_S_ia(1), &
                            beta=0.0_dp, matrix_c=fm_Via)
      END IF

      IF (unit_nr > 0 .AND. bse_env%bse_debug_print) THEN
         WRITE (unit_nr, '(T2,A10,T13,A16)') 'BSE|DEBUG|', 'Allocated A_iajb'
      END IF

      ! W term on sigma-diagonal blocks only: W^sigma_ij,ab = sum_P barB^P_ij B^P_ab
      ! offsets(isp) places each block at the correct position in joint A.
      ! For nspins=1: offsets(1)=0, equivalent to the original code.
      DO isp = 1, nspins
         IF (bse_env%screening_method /= bse_screening_rpa) THEN
            CALL cp_fm_struct_create(fm_struct_W, context=fm_S_ab(isp)%matrix_struct%context, &
                                     nrow_global=homo(isp)**2, ncol_global=virtual(isp)**2, &
                                     para_env=fm_S_ab(isp)%matrix_struct%para_env)
            CALL cp_fm_create(fm_W, fm_struct_W, name="fm_W_ijab")
            CALL cp_fm_set_all(fm_W, 0.0_dp)
            !W_ij,ab = \sum_P \bar{B}^P_ij B^P_ab
            CALL parallel_gemm(transa="T", transb="N", m=homo(isp)**2, n=virtual(isp)**2, &
                               k=dimen_RI, alpha=alpha_screening, &
                               matrix_a=fm_S_bar_ij(isp), matrix_b=fm_S_ab(isp), &
                               beta=0.0_dp, matrix_c=fm_W)
            IF (tddfpt_control%bse_control%do_explicit) THEN
               CALL cp_fm_create(fm_V, fm_struct_W, name="fm_W_ijab")
               CALL cp_fm_struct_create(fm_struct_mixed, context=fm_S_ab(isp)%matrix_struct%context, &
                                        nrow_global=homo(isp)**2, ncol_global=virtual(isp)*homo(isp), &
                                        para_env=fm_S_ab(isp)%matrix_struct%para_env)
               CALL cp_fm_create(fm_Vijia, fm_struct_mixed, name="fm_V_ijia")
               CALL cp_fm_set_all(fm_Vijia, 0.0_dp)
               CALL cp_fm_struct_create(fm_struct_mixedtwo, context=fm_S_ab(isp)%matrix_struct%context, &
                                        nrow_global=homo(isp)*virtual(isp), ncol_global=virtual(isp)**2, &
                                        para_env=fm_S_ab(isp)%matrix_struct%para_env)
               CALL cp_fm_create(fm_Viabc, fm_struct_mixedtwo, name="fm_V_iabc")
               CALL cp_fm_set_all(fm_Viabc, 0.0_dp)
               CALL parallel_gemm(transa="T", transb="N", m=homo(isp)**2, n=virtual(isp)**2, &
                                  k=dimen_RI, alpha=1.0_dp, &
                                  matrix_a=fm_S_ij(isp), matrix_b=fm_S_ab(isp), &
                                  beta=0.0_dp, matrix_c=fm_V)
               CALL parallel_gemm(transa="T", transb="N", m=homo(1)*homo(1), n=homo(1)*virtual(1), &
                                  k=dimen_RI, alpha=1.0_dp, &
                                  matrix_a=fm_S_ij(1), matrix_b=fm_S_ia(1), &
                                  beta=0.0_dp, matrix_c=fm_Vijia)
               CALL parallel_gemm(transa="T", transb="N", m=homo(1)*virtual(1), n=virtual(1)*virtual(1), &
                                  k=dimen_RI, alpha=1.0_dp, &
                                  matrix_a=fm_S_ia(1), matrix_b=fm_S_ab(1), &
                                  beta=0.0_dp, matrix_c=fm_Viabc)
            END IF
            reordering = [1, 3, 2, 4]
            CALL cp_fm_permute(fm_A, fm_W, -1.0_dp, homo(isp), virtual(isp), virtual(isp), virtual(isp), reordering, &
                               row_offset=offsets(isp), col_offset=offsets(isp))
            IF (nspins == 1 .AND. tddfpt_control%do_bse_w_only) THEN
               CALL cp_fm_permute(fm_A_copy, fm_W, -1.0_dp, homo(1), virtual(1), virtual(1), virtual(1), reordering)
            END IF
            ! W and A stash for TDDFPT path (closed-shell only; open-shell deferred)
            IF (nspins == 1) THEN
               IF (tddfpt_control%do_bse .OR. tddfpt_control%do_bse_w_only .OR. &
                   tddfpt_control%do_bse_gw_only) THEN
                  NULLIFY (ex_env)
                  ex_env => bse_env%exstate_env
                  IF (.NOT. tddfpt_control%do_bse_gw_only) THEN
                     ALLOCATE (ex_env%bse_w_matrix_MO(1, 1))
                     ALLOCATE (ex_env%bse_a_matrix_MO(1, 1))
                     CALL cp_fm_create(ex_env%bse_w_matrix_MO(1, 1), fm_struct_W)
                     CALL cp_fm_create(ex_env%bse_a_matrix_MO(1, 1), fm_struct_A)
                     CALL cp_fm_to_fm(fm_W, ex_env%bse_w_matrix_MO(1, 1))
                     IF (tddfpt_control%do_bse_w_only) THEN
                        CALL cp_fm_to_fm(fm_A_copy, ex_env%bse_a_matrix_MO(1, 1))
                     ELSE IF (tddfpt_control%bse_control%do_explicit) THEN
                        ALLOCATE (ex_env%bse_v_matrix_MO(1, 1))
                        ALLOCATE (ex_env%bse_vijia_matrix_MO(1, 1))
                        ALLOCATE (ex_env%bse_viabc_matrix_MO(1, 1))
                        ALLOCATE (ex_env%bse_mocoeffs(1, 1))
                        CALL cp_fm_create(ex_env%bse_v_matrix_MO(1, 1), fm_struct_A)
                        CALL cp_fm_create(ex_env%bse_vijia_matrix_MO(1, 1), fm_struct_mixed)
                        CALL cp_fm_create(ex_env%bse_viabc_matrix_MO(1, 1), fm_struct_mixedtwo)
                        CALL cp_fm_get_info(mo_coeff(1), matrix_struct=fm_struct_mocoeff)
                        CALL cp_fm_create(ex_env%bse_mocoeffs(1, 1), fm_struct_mocoeff)
                        CALL cp_fm_to_fm(mo_coeff(1), ex_env%bse_mocoeffs(1, 1))
                        CALL cp_fm_to_fm(fm_V, ex_env%bse_w_matrix_MO(1, 1))
                        CALL cp_fm_to_fm(fm_Via, ex_env%bse_v_matrix_MO(1, 1))
                        CALL cp_fm_to_fm(fm_Vijia, ex_env%bse_vijia_matrix_MO(1, 1))
                        CALL cp_fm_to_fm(fm_Viabc, ex_env%bse_viabc_matrix_MO(1, 1))
                     ELSE
                        CALL cp_fm_to_fm(fm_A, ex_env%bse_a_matrix_MO(1, 1))
                     END IF
                  END IF
               END IF
            END IF
            IF (nspins == 1 .AND. tddfpt_control%bse_control%do_explicit) THEN
               CALL cp_fm_release(fm_V)
               CALL cp_fm_release(fm_Vijia)
               CALL cp_fm_release(fm_Viabc)
               CALL cp_fm_struct_release(fm_struct_mixed)
               CALL cp_fm_struct_release(fm_struct_mixedtwo)
            END IF

            CALL cp_fm_release(fm_W)
            CALL cp_fm_struct_release(fm_struct_W)
         END IF
      END DO
      IF (nspins == 1 .AND. tddfpt_control%bse_control%do_explicit) CALL cp_fm_release(fm_Via)

      IF (unit_nr > 0 .AND. bse_env%bse_debug_print) THEN
         WRITE (unit_nr, '(T2,A10,T13,A16)') 'BSE|DEBUG|', 'Allocated W_ijab'
      END IF
      IF (nspins == 1 .AND. tddfpt_control%do_bse_w_only) CALL cp_fm_release(fm_A_copy)

      ! Get local row/col indices for direct diagonal access
      CALL cp_fm_get_info(matrix=fm_A, nrow_local=nrow_local_A, ncol_local=ncol_local_A, &
                          row_indices=row_indices_A, col_indices=col_indices_A)

      !Now add the energy differences (ε_a-ε_i) on the diagonal (i.e. δ_ij δ_ab) of A_ia,jb
      IF ((.NOT. tddfpt_control%do_bse)) THEN
      IF ((.NOT. tddfpt_control%bse_control%do_explicit)) THEN
      DO ii = 1, nrow_local_A
         i_row_global = row_indices_A(ii)
         DO jj = 1, ncol_local_A
            j_col_global = col_indices_A(jj)
            IF (i_row_global == j_col_global) THEN
               ! Decode spin: isp such that i_row_global in [offsets(isp)+1, offsets(isp)+n_ov(isp)]
               isp = nspins
               DO k_isp = 1, nspins - 1
                  IF (i_row_global <= offsets(k_isp) + n_ov(k_isp)) THEN
                     isp = k_isp
                     EXIT
                  END IF
               END DO
               k_ov = i_row_global - offsets(isp)
               i_occ_row = occ_of_ia(k_ov, virtual(isp))
               a_virt_row = virt_of_ia(k_ov, virtual(isp))
               eigen_diff = Eigenval(eig_offsets(isp) + a_virt_row + homo(isp)) - &
                            Eigenval(eig_offsets(isp) + i_occ_row)
               fm_A%local_data(ii, jj) = fm_A%local_data(ii, jj) + eigen_diff
            END IF
         END DO
      END DO
      END IF
      END IF

      ! GW eigenvalue stash for TDDFPT path (closed-shell only)
      IF (nspins == 1) THEN
         IF (tddfpt_control%do_bse .OR. tddfpt_control%do_bse_w_only .OR. &
             tddfpt_control%do_bse_gw_only) THEN
            sizeeigen = SIZE(Eigenval)
            ALLOCATE (ex_env%gw_eigen(sizeeigen))
            ex_env%gw_eigen(:) = Eigenval(:)
         END IF
      END IF

      CALL cp_fm_struct_release(fm_struct_A)
      DEALLOCATE (n_ov, offsets, eig_offsets)

      CALL cp_blacs_env_release(blacs_env)

      CALL timestop(handle)

   END SUBROUTINE create_A

! **************************************************************************************************
!> \brief Matrix B constructed from 3c-B-matrices (cf. subroutine screen_slabs)
!>   B_ia,jb = α * v_ia,jb - W_ib,aj
!>   α is a spin-dependent factor
!>   v_ia,jb = \sum_P B^P_ia B^P_jb (unscreened Coulomb interaction)
!>   W_ib,aj = \sum_P \bar{B}^P_ib B^P_aj (screened Coulomb interaction)
!> \param fm_S_ia ...
!> \param fm_S_bar_ia ...
!> \param fm_B ...
!> \param homo ...
!> \param virtual ...
!> \param dimen_RI ...
!> \param unit_nr ...
!> \param bse_env the BSE environment (settings)
! **************************************************************************************************
   SUBROUTINE create_B(fm_S_ia, fm_S_bar_ia, fm_B, &
                       homo, virtual, dimen_RI, unit_nr, bse_env)

      TYPE(cp_fm_type), DIMENSION(:), INTENT(IN)         :: fm_S_ia, fm_S_bar_ia
      TYPE(cp_fm_type), INTENT(INOUT)                    :: fm_B
      INTEGER, DIMENSION(:), INTENT(IN)                  :: homo, virtual
      INTEGER, INTENT(IN)                                :: dimen_RI, unit_nr
      TYPE(bse_env_type), INTENT(IN)                     :: bse_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'create_B'

      INTEGER                                            :: handle, isp, n_ov_joint, nspins
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: n_ov, offsets
      INTEGER, DIMENSION(4)                              :: reordering
      REAL(KIND=dp)                                      :: alpha, alpha_screening
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct_B, fm_struct_S_joint, &
                                                            fm_struct_W
      TYPE(cp_fm_type)                                   :: fm_S_joint, fm_W

      CALL timeset(routineN, handle)

      nspins = SIZE(homo)
      ALLOCATE (n_ov(nspins), offsets(nspins))
      CALL get_bse_spin_block_layout(homo, virtual, n_ov, offsets, n_ov_joint)

      IF (unit_nr > 0 .AND. bse_env%bse_debug_print) THEN
         WRITE (unit_nr, '(T2,A10,T13,A10)') 'BSE|DEBUG|', 'Creating B'
      END IF

      ! Coulomb prefactor: SPIN_CONFIG sector for closed shell; for open shell each spin block
      ! contributes once (alpha=1). create_A already emits the SPIN_CONFIG-ignored warning.
      SELECT CASE (bse_env%bse_spin_config)
      CASE (bse_singlet)
         alpha = 2.0_dp
      CASE (bse_triplet)
         alpha = 0.0_dp
      END SELECT
      IF (nspins > 1) alpha = 1.0_dp

      IF (bse_env%screening_method == bse_screening_alpha) THEN
         alpha_screening = bse_env%screening_factor
      ELSE
         alpha_screening = 1.0_dp
      END IF

      ! Joint B over all spin blocks: B_ia,jb = alpha*(ia|bj) - W^sigma_ib,aj (W spin-diagonal)
      NULLIFY (fm_struct_B)
      CALL cp_fm_struct_create(fm_struct_B, context=fm_S_ia(1)%matrix_struct%context, &
                               nrow_global=n_ov_joint, ncol_global=n_ov_joint, &
                               para_env=fm_S_ia(1)%matrix_struct%para_env)
      CALL cp_fm_create(fm_B, fm_struct_B, name="fm_B_iajb")
      CALL cp_fm_set_all(fm_B, 0.0_dp)

      ! Coulomb v_ia,jb = sum_P B^P_ia B^P_jb (= (ia|bj)); cross-spin blocks filled automatically.
      IF (nspins > 1) THEN
         NULLIFY (fm_struct_S_joint)
         CALL cp_fm_struct_create(fm_struct_S_joint, &
                                  context=fm_S_ia(1)%matrix_struct%context, &
                                  nrow_global=dimen_RI, ncol_global=n_ov_joint, &
                                  para_env=fm_S_ia(1)%matrix_struct%para_env)
         CALL cp_fm_create(fm_S_joint, fm_struct_S_joint, name="fm_S_ia_joint")
         CALL cp_fm_set_all(fm_S_joint, 0.0_dp)
         CALL assemble_joint_ov_slab(fm_S_ia, offsets, n_ov, dimen_RI, fm_S_joint)
         CALL parallel_gemm(transa="T", transb="N", m=n_ov_joint, n=n_ov_joint, k=dimen_RI, &
                            alpha=alpha, matrix_a=fm_S_joint, matrix_b=fm_S_joint, beta=0.0_dp, &
                            matrix_c=fm_B)
         CALL cp_fm_release(fm_S_joint)
         CALL cp_fm_struct_release(fm_struct_S_joint)
      ELSE
         CALL parallel_gemm(transa="T", transb="N", m=homo(1)*virtual(1), n=homo(1)*virtual(1), &
                            k=dimen_RI, alpha=alpha, &
                            matrix_a=fm_S_ia(1), matrix_b=fm_S_ia(1), &
                            beta=0.0_dp, matrix_c=fm_B)
      END IF

      IF (unit_nr > 0 .AND. bse_env%bse_debug_print) THEN
         WRITE (unit_nr, '(T2,A10,T13,A16)') 'BSE|DEBUG|', 'Allocated B_iajb'
      END IF

      ! W^sigma_ib,aj = sum_P barB^P_ib B^P_aj on sigma-diagonal blocks only (offsets place them).
      ! reordering [1,4,3,2] maps W_ib,ja -> B_ia,jb. For nspins=1: offsets(1)=0 (original code).
      IF (bse_env%screening_method /= bse_screening_rpa) THEN
         DO isp = 1, nspins
            NULLIFY (fm_struct_W)
            CALL cp_fm_struct_create(fm_struct_W, &
                                     context=fm_S_ia(isp)%matrix_struct%context, &
                                     nrow_global=homo(isp)*virtual(isp), &
                                     ncol_global=homo(isp)*virtual(isp), &
                                     para_env=fm_S_ia(isp)%matrix_struct%para_env)
            CALL cp_fm_create(fm_W, fm_struct_W, name="fm_W_ibaj")
            CALL cp_fm_set_all(fm_W, 0.0_dp)
            CALL parallel_gemm(transa="T", transb="N", m=homo(isp)*virtual(isp), &
                               n=homo(isp)*virtual(isp), k=dimen_RI, alpha=alpha_screening, &
                               matrix_a=fm_S_bar_ia(isp), matrix_b=fm_S_ia(isp), &
                               beta=0.0_dp, matrix_c=fm_W)
            reordering = [1, 4, 3, 2]
            CALL cp_fm_permute(fm_B, fm_W, -1.0_dp, virtual(isp), virtual(isp), virtual(isp), virtual(isp), &
                               reordering, row_offset=offsets(isp), col_offset=offsets(isp))
            CALL cp_fm_release(fm_W)
            CALL cp_fm_struct_release(fm_struct_W)
         END DO
      END IF

      CALL cp_fm_struct_release(fm_struct_B)
      DEALLOCATE (n_ov, offsets)

      CALL timestop(handle)

   END SUBROUTINE create_B

! **************************************************************************************************
!> \brief Explicit A, and B for ABBA, from the slabs the screening method contracts: the bare ones for
!>        TDHF and ALPHA screening, the W-multiplied ones otherwise
!> \param fm_S_ia ...
!> \param fm_S_ij ...
!> \param fm_S_ab ...
!> \param fm_S_bar_ia ...
!> \param fm_S_bar_ij ...
!> \param fm_A ...
!> \param fm_B created only for ABBA
!> \param do_abba ...
!> \param Eigenval ...
!> \param unit_nr ...
!> \param homo ...
!> \param virtual ...
!> \param dimen_RI ...
!> \param bse_env the BSE environment (settings)
!> \param mo_coeff ...
! **************************************************************************************************
   SUBROUTINE create_A_and_B(fm_S_ia, fm_S_ij, fm_S_ab, fm_S_bar_ia, &
                             fm_S_bar_ij, fm_A, fm_B, do_abba, Eigenval, unit_nr, &
                             homo, virtual, dimen_RI, bse_env, mo_coeff)

      TYPE(cp_fm_type), DIMENSION(:), INTENT(IN)         :: fm_S_ia, fm_S_ij, fm_S_ab, fm_S_bar_ia, &
                                                            fm_S_bar_ij
      TYPE(cp_fm_type), INTENT(INOUT)                    :: fm_A, fm_B
      LOGICAL, INTENT(IN)                                :: do_abba
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: Eigenval
      INTEGER, INTENT(IN)                                :: unit_nr
      INTEGER, DIMENSION(:), INTENT(IN)                  :: homo, virtual
      INTEGER, INTENT(IN)                                :: dimen_RI
      TYPE(bse_env_type), INTENT(IN)                     :: bse_env
      TYPE(cp_fm_type), DIMENSION(:), INTENT(IN)         :: mo_coeff

      ! RPA skips the W term; TDHF and ALPHA use the bare slabs.
      IF (bse_env%screening_method /= bse_screening_w0) THEN
         CALL create_A(fm_S_ia, fm_S_ij, fm_S_ab, fm_A, Eigenval, unit_nr, &
                       homo, virtual, dimen_RI, bse_env, fm_S_ij, mo_coeff)
         IF (do_abba) THEN
            CALL create_B(fm_S_ia, fm_S_ia, fm_B, homo, virtual, dimen_RI, unit_nr, &
                          bse_env)
         END IF
      ELSE
         CALL create_A(fm_S_ia, fm_S_bar_ij, fm_S_ab, fm_A, Eigenval, unit_nr, &
                       homo, virtual, dimen_RI, bse_env, fm_S_ij, mo_coeff)
         IF (do_abba) THEN
            CALL create_B(fm_S_ia, fm_S_bar_ia, fm_B, homo, virtual, dimen_RI, unit_nr, &
                          bse_env)
         END IF
      END IF

   END SUBROUTINE create_A_and_B

! **************************************************************************************************
!> \brief Form C = sqrt(Δ) (Δ + 2 B) sqrt(Δ) in place for RPA, where A-B = diag(Δ).
!> \param fm_C RPA coupling matrix B on entry; squared excitation matrix C on exit.
!> \param gap Positive occupied-virtual energy differences Δ.
! **************************************************************************************************
   SUBROUTINE create_hermitian_form_rpa(fm_C, gap)
      TYPE(cp_fm_type), INTENT(INOUT)                    :: fm_C
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: gap

      CHARACTER(LEN=*), PARAMETER :: routineN = 'create_hermitian_form_rpa'

      INTEGER                                            :: handle, icol, irow, ncol_local, &
                                                            nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices

      CALL timeset(routineN, handle)

      IF (MINVAL(gap) <= 0.0_dp) CPABORT("RPA requires positive occupied-virtual energy differences")
      CALL cp_fm_scale(2.0_dp, fm_C)
      CALL cp_fm_get_info(fm_C, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
      DO icol = 1, ncol_local
         DO irow = 1, nrow_local
            IF (row_indices(irow) == col_indices(icol)) THEN
               fm_C%local_data(irow, icol) = fm_C%local_data(irow, icol) + gap(row_indices(irow))
            END IF
         END DO
      END DO
      CALL cp_fm_column_scale(fm_C, SQRT(gap))
      CALL cp_fm_row_scale(fm_C, SQRT(gap))

      CALL timestop(handle)

   END SUBROUTINE create_hermitian_form_rpa

   ! **************************************************************************************************
!> \brief Construct C = U (A+B) U^T with A-B = U^T U (U upper Cholesky factor) to solve the full
!>   BSE as a hermitian problem; C is similar to (A-B)(A+B) and has eigenvalues Ω_n^2.
!>   Any factor M with A-B = M M^T works in Eq. (A7) of F. Furche, J. Chem. Phys. 114, 5982 (2001);
!>   here M = U^T; U and A+B are kept for the back-transform of Eq. (A10).
!> \param fm_A matrix A
!> \param fm_B matrix B
!> \param fm_C on exit C = U (A+B) U^T
!> \param fm_chol_A_minus_B on exit the upper Cholesky factor U of A-B, zero below the diagonal
!> \param fm_A_plus_B on exit A+B
!> \param unit_nr output unit
!> \param bse_env the BSE environment (settings)
! **************************************************************************************************
   SUBROUTINE create_hermitian_form_of_ABBA(fm_A, fm_B, fm_C, fm_chol_A_minus_B, fm_A_plus_B, unit_nr, bse_env)

      TYPE(cp_fm_type), INTENT(IN)                       :: fm_A, fm_B
      TYPE(cp_fm_type), INTENT(INOUT)                    :: fm_C, fm_chol_A_minus_B, fm_A_plus_B
      INTEGER, INTENT(IN)                                :: unit_nr
      TYPE(bse_env_type), INTENT(IN)                     :: bse_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'create_hermitian_form_of_ABBA'

      INTEGER                                            :: chol_info, dim_mat, handle
      REAL(KIND=dp), ALLOCATABLE                         :: chol_pivot(:), diag_B(:), gap(:)
      TYPE(cp_fm_type)                                   :: fm_work

      CALL timeset(routineN, handle)

      CALL cp_fm_create(fm_A_plus_B, fm_A%matrix_struct)
      CALL cp_fm_to_fm(fm_A, fm_A_plus_B)
      CALL cp_fm_scale_and_add(1.0_dp, fm_A_plus_B, 1.0_dp, fm_B)

      IF (bse_env%screening_method == bse_screening_rpa) THEN
         ! In RPA, A-B is diagonal, so its Cholesky factor is the diagonal sqrt(Δ)
         CALL cp_fm_get_info(fm_A, nrow_global=dim_mat)
         ALLOCATE (gap(dim_mat), diag_B(dim_mat))
         CALL cp_fm_get_diag(fm_A, gap)
         CALL cp_fm_get_diag(fm_B, diag_B)
         gap(:) = gap(:) - diag_B(:)
         CALL cp_fm_create(fm_C, fm_B%matrix_struct)
         CALL cp_fm_to_fm(fm_B, fm_C)
         CALL create_hermitian_form_rpa(fm_C, gap)
         ! diagonal A-B: U = diag(sqrt(Δ)), so C = sqrt(Δ) (A+B) sqrt(Δ)
         CALL cp_fm_create(fm_chol_A_minus_B, fm_A%matrix_struct)
         CALL cp_fm_set_all(fm_chol_A_minus_B, 0.0_dp, 1.0_dp)
         CALL cp_fm_column_scale(fm_chol_A_minus_B, SQRT(gap))
         IF (unit_nr > 0) THEN
            WRITE (unit_nr, '(T2,A4,T7,A,T65,F16.6)') 'BSE|', &
               'Smallest eigenvalue of A-B (eV)', MINVAL(gap)*evolt
         END IF
         DEALLOCATE (gap, diag_B)
         CALL timestop(handle)
         RETURN
      END IF

      ! Final result: C = U                    (A+B)                U^T                      EQ.I
      !                   \_/                  \___/                \_/
      !            fm_chol_A_minus_B        fm_A_plus_B      fm_chol_A_minus_B
      !                 (EQ.Ia)               (EQ.Ib)              (EQ.Ia)
      ! with the upper Cholesky factor U of A-B = U^T U (EQ.Ia) and A+B built above (EQ.Ib).
      ! Intermediate work matrix:
      ! fm_work: A-B, overwritten by its factorization, then the product U (A+B)              EQ.II
      ! A-B = U^T U; the Cholesky factorization fails when A-B is not positive definite
      CALL cp_fm_create(fm_work, fm_A%matrix_struct)
      CALL cp_fm_to_fm(fm_A, fm_work)
      CALL cp_fm_scale_and_add(1.0_dp, fm_work, -1.0_dp, fm_B)
      CALL cp_fm_cholesky_decompose(fm_work, info_out=chol_info)
      IF (chol_info /= 0) THEN
         CALL cp_abort(__LOCATION__, &
                       "Matrix (A-B) is not positive definite. "// &
                       "Hermitian diagonalization of full ABBA matrix is ill-defined.")
      END IF
      ! the factorization leaves A-B in the strict lower part; a zero there lets U enter plain GEMMs
      CALL cp_fm_create(fm_chol_A_minus_B, fm_A%matrix_struct)
      CALL cp_fm_set_all(fm_chol_A_minus_B, 0.0_dp)
      CALL cp_fm_to_fm_triangular(fm_work, fm_chol_A_minus_B, "U")

      ! each U_ii^2 is a Schur complement of A-B, so min_i U_ii^2 >= smallest eigenvalue of A-B
      CALL cp_fm_get_info(fm_A, nrow_global=dim_mat)
      ALLOCATE (chol_pivot(dim_mat))
      CALL cp_fm_get_diag(fm_chol_A_minus_B, chol_pivot)
      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T2,A4,T7,A,T65,F16.6)') 'BSE|', &
            'Upper bound to smallest eigenvalue of A-B (eV)', MINVAL(chol_pivot**2)*evolt
      END IF
      DEALLOCATE (chol_pivot)

      ! C = U (A+B) U^T by two GEMMs
      CALL cp_fm_create(fm_C, fm_A%matrix_struct)
      CALL parallel_gemm("N", "N", dim_mat, dim_mat, dim_mat, 1.0_dp, fm_chol_A_minus_B, fm_A_plus_B, 0.0_dp, fm_work)
      CALL parallel_gemm("N", "T", dim_mat, dim_mat, dim_mat, 1.0_dp, fm_work, fm_chol_A_minus_B, 0.0_dp, fm_C)
      CALL cp_fm_release(fm_work)

      IF (unit_nr > 0 .AND. bse_env%bse_debug_print) THEN
         WRITE (unit_nr, '(T2,A10,T13,A)') 'BSE|DEBUG|', 'Filled C=U (A+B) U^T with A-B=U^T U'
      END IF

      CALL timestop(handle)
   END SUBROUTINE create_hermitian_form_of_ABBA

! **************************************************************************************************
!> \brief Solving eigenvalue equation C Z^n = (Ω^n)^2 Z^n .
!>   Here, the eigenvectors Z^n relate to X^n via
!>   Eq. (A10) in F. Furche J. Chem. Phys., Vol. 114, No. 14, (2001).
!> \param fm_C ...
!> \param homo ...
!> \param virtual ...
!> \param homo_irred ...
!> \param fm_chol_A_minus_B upper Cholesky factor U of A-B = U^T U; deallocated on exit
!> \param fm_A_plus_B A+B; deallocated on exit
!> \param unit_nr ...
!> \param diag_est ...
!> \param bse_env the BSE environment (settings, and the state the post-processing reads)
!> \param mo_coeff ...
! **************************************************************************************************
   SUBROUTINE diagonalize_C(fm_C, homo, virtual, homo_irred, fm_chol_A_minus_B, fm_A_plus_B, &
                            unit_nr, diag_est, bse_env, mo_coeff)

      TYPE(cp_fm_type), INTENT(INOUT)                    :: fm_C
      INTEGER, DIMENSION(:), INTENT(IN)                  :: homo, virtual, homo_irred
      TYPE(cp_fm_type), INTENT(INOUT)                    :: fm_chol_A_minus_B, fm_A_plus_B
      INTEGER, INTENT(IN)                                :: unit_nr
      REAL(KIND=dp), INTENT(IN)                          :: diag_est
      TYPE(bse_env_type), INTENT(IN)                     :: bse_env
      TYPE(cp_fm_type), DIMENSION(:), INTENT(IN)         :: mo_coeff

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'diagonalize_C'

      INTEGER                                            :: diag_info, handle, n_ov_joint, nspins
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: Exc_ens
      TYPE(cp_fm_type)                                   :: fm_eigvec_X, fm_eigvec_Y, fm_eigvec_Z, &
                                                            fm_mat_eigvec_transform_diff, &
                                                            fm_mat_eigvec_transform_sum

      CALL timeset(routineN, handle)

      nspins = SIZE(homo)
      n_ov_joint = SUM(homo*virtual)

      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T2,A4,T7,A17,A22,ES6.0,A3)') 'BSE|', 'Diagonalizing C. ', &
            'This will take around ', diag_est, ' s.'
      END IF

      !We have now the full matrix C=U (A+B) U^T
      !Now: Diagonalize it
      CALL cp_fm_create(fm_eigvec_Z, fm_C%matrix_struct)

      ALLOCATE (Exc_ens(n_ov_joint))

      CALL choose_eigv_solver(fm_C, fm_eigvec_Z, Exc_ens, diag_info)

      IF (diag_info /= 0) THEN
         CALL cp_abort(__LOCATION__, &
                       "Diagonalization of C=U (A+B) U^T failed in BSE")
      END IF

      ! C could have negative eigenvalues, since we do not explicitly check A+B
      ! for positive definiteness (would make another O(N^6) Diagon. necessary)
      ! Instead, we include a check here
      IF (Exc_ens(1) < 0) THEN
         IF (unit_nr > 0) THEN
            CALL cp_abort(__LOCATION__, &
                          "Matrix C=U (A+B) U^T has negative eigenvalues, i.e. "// &
                          "(A+B) is not positive definite.")
         END IF
      END IF
      Exc_ens = SQRT(Exc_ens)

      ! Prepare eigenvector for interpretation of singleparticle transitions
      ! Compare: F. Furche J. Chem. Phys., Vol. 114, No. 14, (2001)
      ! We aim for the upper part of the vector (X,Y) for a direct comparison with the TDA result

      ! Following Furche, we basically use Eqs. (A10): First, we multiply
      ! the factor of A-B with eigenvectors and then the eigenvalues
      ! One has to be careful about the index structure, since the eigenvector matrix is not symmetric anymore!

      ! First, Eq. I from (A10) from Furche with (A-B)^0.5 -> U^T: (X+Y)_n = (Ω_n)^-0.5 U^T T_n
      CALL cp_fm_create(fm_mat_eigvec_transform_sum, fm_C%matrix_struct)
      CALL cp_fm_set_all(fm_mat_eigvec_transform_sum, 0.0_dp)
      CALL parallel_gemm(transa="T", transb="N", m=n_ov_joint, n=n_ov_joint, k=n_ov_joint, alpha=1.0_dp, &
                         matrix_a=fm_chol_A_minus_B, matrix_b=fm_eigvec_Z, beta=0.0_dp, &
                         matrix_c=fm_mat_eigvec_transform_sum)
      CALL cp_fm_release(fm_chol_A_minus_B)
      CALL cp_fm_release(fm_eigvec_Z)
      ! This normalizes the eigenvectors
      CALL comp_eigvec_coeff_BSE(fm_mat_eigvec_transform_sum, Exc_ens, -0.5_dp, gamma=2.0_dp, do_transpose=.TRUE.)

      ! Second, Eq. II from (A10) from Furche, (X-Y)_n = (Ω_n)^0.5 U^-1 T_n, taken from
      ! (A+B)(X+Y)_n = Ω_n (X-Y)_n, so no inverse of U is needed
      CALL cp_fm_create(fm_mat_eigvec_transform_diff, fm_C%matrix_struct)
      CALL cp_fm_set_all(fm_mat_eigvec_transform_diff, 0.0_dp)
      CALL parallel_gemm(transa="N", transb="N", m=n_ov_joint, n=n_ov_joint, k=n_ov_joint, alpha=1.0_dp, &
                         matrix_a=fm_A_plus_B, matrix_b=fm_mat_eigvec_transform_sum, beta=0.0_dp, &
                         matrix_c=fm_mat_eigvec_transform_diff)
      CALL cp_fm_release(fm_A_plus_B)

      ! This normalizes the eigenvectors; the factor Ω_n^-1 carries the normalization of (X+Y)_n
      CALL comp_eigvec_coeff_BSE(fm_mat_eigvec_transform_diff, Exc_ens, -1.0_dp, gamma=1.0_dp, do_transpose=.TRUE.)

      ! Now, we add the two equations to obtain X_n
      ! Add overwrites the first argument, therefore we copy it beforehand
      CALL cp_fm_create(fm_eigvec_X, fm_C%matrix_struct)
      CALL cp_fm_to_fm(fm_mat_eigvec_transform_sum, fm_eigvec_X)
      CALL cp_fm_scale_and_add(1.0_dp, fm_eigvec_X, 1.0_dp, fm_mat_eigvec_transform_diff)

      ! Now, we subtract the two equations to obtain Y_n
      ! Add overwrites the first argument, therefore we copy it beforehand
      CALL cp_fm_create(fm_eigvec_Y, fm_C%matrix_struct)
      CALL cp_fm_to_fm(fm_mat_eigvec_transform_sum, fm_eigvec_Y)
      CALL cp_fm_scale_and_add(1.0_dp, fm_eigvec_Y, -1.0_dp, fm_mat_eigvec_transform_diff)

      !Cleanup
      CALL cp_fm_release(fm_mat_eigvec_transform_diff)
      CALL cp_fm_release(fm_mat_eigvec_transform_sum)

      IF (nspins == 1) THEN
         CALL postprocess_bse(Exc_ens, fm_eigvec_X, bse_env, mo_coeff, &
                              homo(1), virtual(1), homo_irred(1), unit_nr, &
                              .FALSE., fm_eigvec_Y)
      ELSE
         ! Open-shell ABBA: helper forms X+Y internally and prints amplitudes (X and Y).
         CALL bse_open_shell_optical(Exc_ens, fm_eigvec_X, homo, virtual, homo_irred, &
                                     .FALSE., mo_coeff, bse_env, unit_nr, fm_eigvec_Y)
      END IF

      DEALLOCATE (Exc_ens)
      CALL cp_fm_release(fm_eigvec_X)
      CALL cp_fm_release(fm_eigvec_Y)

      CALL timestop(handle)

   END SUBROUTINE diagonalize_C

! **************************************************************************************************
!> \brief Solving hermitian eigenvalue equation A X^n = Ω^n X^n
!> \param fm_A ...
!> \param homo ...
!> \param virtual ...
!> \param homo_irred ...
!> \param unit_nr ...
!> \param diag_est ...
!> \param bse_env the BSE environment (settings, and the state the post-processing reads)
!> \param mo_coeff ...
! **************************************************************************************************
   SUBROUTINE diagonalize_A(fm_A, homo, virtual, homo_irred, &
                            unit_nr, diag_est, bse_env, mo_coeff)

      TYPE(cp_fm_type), INTENT(INOUT)                    :: fm_A
      INTEGER, DIMENSION(:), INTENT(IN)                  :: homo, virtual, homo_irred
      INTEGER, INTENT(IN)                                :: unit_nr
      REAL(KIND=dp), INTENT(IN)                          :: diag_est
      TYPE(bse_env_type), INTENT(IN)                     :: bse_env
      TYPE(cp_fm_type), DIMENSION(:), INTENT(IN)         :: mo_coeff

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'diagonalize_A'

      INTEGER                                            :: diag_info, handle, n_ov_joint, nspins
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: Exc_ens
      TYPE(cp_fm_type)                                   :: fm_eigvec

      CALL timeset(routineN, handle)

      nspins = SIZE(homo)
      n_ov_joint = SUM(homo*virtual)

      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T2,A4,T7,A17,A22,ES6.0,A3)') 'BSE|', 'Diagonalizing A. ', &
            'This will take around ', diag_est, ' s.'
      END IF

      CALL cp_fm_create(fm_eigvec, fm_A%matrix_struct)

      ALLOCATE (Exc_ens(n_ov_joint))

      CALL choose_eigv_solver(fm_A, fm_eigvec, Exc_ens, diag_info)

      IF (diag_info /= 0) THEN
         CALL cp_abort(__LOCATION__, &
                       "Diagonalization of A failed in TDA-BSE")
      END IF

      IF (nspins == 1) THEN
         CALL postprocess_bse(Exc_ens, fm_eigvec, bse_env, mo_coeff, &
                              homo(1), virtual(1), homo_irred(1), unit_nr, .TRUE.)
      ELSE
         CALL bse_open_shell_optical(Exc_ens, fm_eigvec, homo, virtual, homo_irred, &
                                     .TRUE., mo_coeff, bse_env, unit_nr)
      END IF

      CALL cp_fm_release(fm_eigvec)
      DEALLOCATE (Exc_ens)

      CALL timestop(handle)

   END SUBROUTINE diagonalize_A

! **************************************************************************************************
!> \brief Open-shell (UKS) spin-summed post-processing for the joint spin-block space: joint
!>   excitation energies, per-spin transition amplitudes, and oscillator strengths. Mirrors
!>   postprocess_bse but spin-summed; exciton descriptors and NTOs are not yet implemented (CPWARN).
!> \param Exc_ens joint excitation energies
!> \param fm_eigvec_X joint X eigenvectors (excitations)
!> \param homo per-spin reduced/active occupied counts
!> \param virtual per-spin reduced/active virtual counts
!> \param homo_irred per-spin full occupied counts (absolute-MO labels; N_e = sum)
!> \param flag_tda .TRUE. -> TDA (coeff=X), .FALSE. -> ABBA (coeff=X+Y)
!> \param mo_coeff per-spin MO coefficients
!> \param bse_env the BSE environment (settings; the AO dipoles, mos)
!> \param unit_nr ...
!> \param fm_eigvec_Y joint Y eigenvectors (deexcitations; ABBA only)
! **************************************************************************************************
   SUBROUTINE bse_open_shell_optical(Exc_ens, fm_eigvec_X, homo, virtual, homo_irred, &
                                     flag_tda, mo_coeff, bse_env, unit_nr, fm_eigvec_Y)

      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: Exc_ens
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_eigvec_X
      INTEGER, DIMENSION(:), INTENT(IN)                  :: homo, virtual, homo_irred
      LOGICAL, INTENT(IN)                                :: flag_tda
      TYPE(cp_fm_type), DIMENSION(:), INTENT(IN)         :: mo_coeff
      TYPE(bse_env_type), INTENT(IN)                     :: bse_env
      INTEGER, INTENT(IN)                                :: unit_nr
      TYPE(cp_fm_type), INTENT(IN), OPTIONAL             :: fm_eigvec_Y

      CHARACTER(LEN=*), PARAMETER :: routineN = 'bse_open_shell_optical'

      CHARACTER(LEN=10)                                  :: info_approximation, multiplet
      INTEGER                                            :: handle, idir, isp, jdir, n, n_ov_joint, &
                                                            nspins
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: n_ov_sp, offsets_sp
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: oscill_str_joint
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: pol_res_joint, trans_mom_joint
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct_dip_reord, fm_struct_sp, &
                                                            fm_struct_tmom
      TYPE(cp_fm_type)                                   :: fm_dip_reord_sp, fm_eigvec_sp, &
                                                            fm_trans_coeff
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fm_dip_ab_sp, fm_dip_ai_sp, fm_dip_ij_sp
      TYPE(cp_fm_type), DIMENSION(3)                     :: fm_trans_mom_joint

      CALL timeset(routineN, handle)

      nspins = SIZE(homo)
      ALLOCATE (n_ov_sp(nspins), offsets_sp(nspins))
      CALL get_bse_spin_block_layout(homo, virtual, n_ov_sp, offsets_sp, n_ov_joint)

      ! LEN=10 locals auto-pad short literals with spaces (avoids the L-15 short-literal trap);
      ! print_excitation_energies prints A6 of these, print_optical_properties prints them as-is.
      multiplet = "UKS"
      IF (flag_tda) THEN
         info_approximation = " -TDA- "
      ELSE
         info_approximation = "-ABBA-"
      END IF

      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T2,A4,T7,A43)') 'BSE|', 'Joint open-shell BSE excitation energies:'
      END IF
      CALL print_excitation_energies(Exc_ens, n_ov_joint, 1, flag_tda, multiplet, &
                                     info_approximation, bse_env, unit_nr)

      ! Per-spin single-particle transition amplitudes (X via =>, Y via <=).
      CALL print_transition_amplitudes(fm_eigvec_X, homo, virtual, homo_irred, &
                                       info_approximation, bse_env, unit_nr, fm_eigvec_Y)

      ! Transition coefficient for the spin-summed moment: X (TDA) or X+Y (ABBA).
      CALL cp_fm_create(fm_trans_coeff, fm_eigvec_X%matrix_struct)
      CALL cp_fm_to_fm(fm_eigvec_X, fm_trans_coeff)
      IF (PRESENT(fm_eigvec_Y)) CALL cp_fm_scale_and_add(1.0_dp, fm_trans_coeff, 1.0_dp, fm_eigvec_Y)

      ! Spin-summed transition moments: D^n_dir = sum_σ sum_{ia,σ} D^{dir,σ}_{ai} C_{ia,σ,n}
      ! with C = X (TDA) or X+Y (ABBA); explicit spin sum, factor 1.0.
      ALLOCATE (fm_dip_ai_sp(3), fm_dip_ij_sp(3), fm_dip_ab_sp(3))
      ALLOCATE (oscill_str_joint(n_ov_joint), trans_mom_joint(3, 1, n_ov_joint))
      ALLOCATE (pol_res_joint(3, 3, n_ov_joint))
      trans_mom_joint(:, :, :) = 0.0_dp
      NULLIFY (fm_struct_dip_reord, fm_struct_sp, fm_struct_tmom)
      CALL cp_fm_struct_create(fm_struct_tmom, fm_trans_coeff%matrix_struct%para_env, &
                               fm_trans_coeff%matrix_struct%context, 1, n_ov_joint)
      DO idir = 1, 3
         CALL cp_fm_create(fm_trans_mom_joint(idir), fm_struct_tmom)
         CALL cp_fm_set_all(fm_trans_mom_joint(idir), 0.0_dp)
      END DO
      DO isp = 1, nspins
         CALL get_multipoles_mo(fm_dip_ai_sp, fm_dip_ij_sp, fm_dip_ab_sp, &
                                bse_env%matrix_dipole_ao, bse_env%mos, mo_coeff(isp:isp), &
                                homo(isp), virtual(isp), fm_trans_coeff%matrix_struct%context, &
                                ispin=isp)
         NULLIFY (fm_struct_sp, fm_struct_dip_reord)
         CALL cp_fm_struct_create(fm_struct_sp, fm_trans_coeff%matrix_struct%para_env, &
                                  fm_trans_coeff%matrix_struct%context, n_ov_sp(isp), n_ov_joint)
         CALL cp_fm_create(fm_eigvec_sp, fm_struct_sp)
         CALL cp_fm_set_all(fm_eigvec_sp, 0.0_dp)
         CALL cp_fm_to_fm_submat(fm_trans_coeff, fm_eigvec_sp, n_ov_sp(isp), n_ov_joint, &
                                 offsets_sp(isp) + 1, 1, 1, 1)
         CALL cp_fm_struct_create(fm_struct_dip_reord, fm_trans_coeff%matrix_struct%para_env, &
                                  fm_trans_coeff%matrix_struct%context, 1, n_ov_sp(isp))
         DO idir = 1, 3
            CALL cp_fm_create(fm_dip_reord_sp, fm_struct_dip_reord, name="bse_dip_reord")
            CALL cp_fm_set_all(fm_dip_reord_sp, 0.0_dp)
            CALL cp_fm_permute(fm_dip_reord_sp, fm_dip_ai_sp(idir), 1.0_dp, 1, 1, 1, virtual(isp), [2, 4, 3, 1])
            CALL parallel_gemm('N', 'N', 1, n_ov_joint, n_ov_sp(isp), 1.0_dp, &
                               fm_dip_reord_sp, fm_eigvec_sp, 1.0_dp, fm_trans_mom_joint(idir))
            CALL cp_fm_release(fm_dip_reord_sp)
            CALL cp_fm_release(fm_dip_ai_sp(idir))
            CALL cp_fm_release(fm_dip_ij_sp(idir))
            CALL cp_fm_release(fm_dip_ab_sp(idir))
         END DO
         CALL cp_fm_release(fm_eigvec_sp)
         CALL cp_fm_struct_release(fm_struct_sp)
         NULLIFY (fm_struct_sp)
         CALL cp_fm_struct_release(fm_struct_dip_reord)
         NULLIFY (fm_struct_dip_reord)
      END DO
      DO idir = 1, 3
         CALL cp_fm_get_submatrix(fm_trans_mom_joint(idir), trans_mom_joint(idir, :, :))
         CALL cp_fm_release(fm_trans_mom_joint(idir))
      END DO
      CALL cp_fm_struct_release(fm_struct_tmom)
      DO n = 1, n_ov_joint
         DO idir = 1, 3
            DO jdir = 1, 3
               pol_res_joint(idir, jdir, n) = 2.0_dp*Exc_ens(n)*trans_mom_joint(idir, 1, n) &
                                              *trans_mom_joint(jdir, 1, n)
            END DO
         END DO
         oscill_str_joint(n) = 2.0_dp/3.0_dp*Exc_ens(n)*SUM(ABS(trans_mom_joint(:, 1, n))**2)
      END DO
      CALL print_optical_properties(Exc_ens, oscill_str_joint, trans_mom_joint, pol_res_joint, &
                                    n_ov_joint, 1, SUM(homo_irred), flag_tda, info_approximation, &
                                    bse_env, unit_nr, open_shell=.TRUE.)
      ! Open-shell post-processing is partial: energies, amplitudes, spin-summed oscillator strengths.
      CALL cp_warn(__LOCATION__, &
                   "Open-shell (UKS) BSE: exciton descriptors and NTO analysis are not yet "// &
                   "implemented and have been skipped.")
      CALL cp_fm_release(fm_trans_coeff)
      DEALLOCATE (fm_dip_ai_sp, fm_dip_ij_sp, fm_dip_ab_sp)
      DEALLOCATE (n_ov_sp, offsets_sp, oscill_str_joint, trans_mom_joint, pol_res_joint)

      CALL timestop(handle)

   END SUBROUTINE bse_open_shell_optical

! **************************************************************************************************
!> \brief Prints the success message (incl. energies) for full diag of BSE (TDA/full ABBA via flag)
!> \param Exc_ens ...
!> \param fm_eigvec_X ...
!> \param bse_env the BSE environment (settings; the AO multipoles and their reference point, mos, subsys)
!> \param mo_coeff ...
!> \param homo ...
!> \param virtual ...
!> \param homo_irred ...
!> \param unit_nr ...
!> \param flag_TDA ...
!> \param fm_eigvec_Y ...
! **************************************************************************************************
   SUBROUTINE postprocess_bse(Exc_ens, fm_eigvec_X, bse_env, mo_coeff, &
                              homo, virtual, homo_irred, unit_nr, &
                              flag_TDA, fm_eigvec_Y)

      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: Exc_ens
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_eigvec_X
      TYPE(bse_env_type), INTENT(IN)                     :: bse_env
      TYPE(cp_fm_type), DIMENSION(:), INTENT(IN)         :: mo_coeff
      INTEGER                                            :: homo, virtual, homo_irred, unit_nr
      LOGICAL, OPTIONAL                                  :: flag_TDA
      TYPE(cp_fm_type), INTENT(IN), OPTIONAL             :: fm_eigvec_Y

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'postprocess_bse'

      CHARACTER(LEN=10)                                  :: info_approximation, multiplet
      INTEGER                                            :: handle, i_exc, idir, n_moments_di, &
                                                            n_moments_quad
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: oscill_str, ref_point_multipole
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: polarizability_residues, trans_mom_bse
      TYPE(cp_fm_type)                                   :: fm_X_ia, fm_Y_ia
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:) :: fm_dipole_ab_trunc, fm_dipole_ai_trunc, &
         fm_dipole_ij_trunc, fm_quadpole_ab_trunc, fm_quadpole_ai_trunc, fm_quadpole_ij_trunc
      TYPE(exciton_descr_type), ALLOCATABLE, &
         DIMENSION(:)                                    :: exc_descr
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      CALL timeset(routineN, handle)

      !Prepare variables for printing
      IF (bse_env%bse_spin_config == 0) THEN
         multiplet = "Singlet"
      ELSE
         multiplet = "Triplet"
      END IF
      IF (.NOT. PRESENT(flag_TDA)) THEN
         flag_TDA = .FALSE.
      END IF
      IF (flag_TDA) THEN
         info_approximation = " -TDA- "
      ELSE
         info_approximation = "-ABBA-"
      END IF

      n_moments_di = 3
      n_moments_quad = 9
      ! Compute BSE dipoles and oscillator strengths - Keep in memory for later usage
      ! Need dipoles also for spatial expectation values, which are well-defined also for triplets
      ALLOCATE (fm_dipole_ij_trunc(n_moments_di))
      ALLOCATE (fm_dipole_ab_trunc(n_moments_di))
      ALLOCATE (fm_dipole_ai_trunc(n_moments_di))
      ALLOCATE (ref_point_multipole(3))
      ref_point_multipole(:) = bse_env%multipole_ref_point
      ! Obtain dipoles in MO basis
      CALL get_multipoles_mo(fm_dipole_ai_trunc, fm_dipole_ij_trunc, fm_dipole_ab_trunc, &
                             bse_env%matrix_dipole_ao, bse_env%mos, mo_coeff, &
                             homo, virtual, fm_eigvec_X%matrix_struct%context)
      ! Compute exciton descriptors from these multipoles
      IF (bse_env%num_print_exc_descr > 0) THEN
         ! Obtain quadrupoles in MO basis
         ALLOCATE (fm_quadpole_ij_trunc(n_moments_quad))
         ALLOCATE (fm_quadpole_ab_trunc(n_moments_quad))
         ALLOCATE (fm_quadpole_ai_trunc(n_moments_quad))
         ! the preparer builds the AO quadrupoles whenever NUM_PRINT_EXC_DESCR is nonzero
         CPASSERT(ASSOCIATED(bse_env%matrix_quadpole_ao))
         CALL get_multipoles_mo(fm_quadpole_ai_trunc, fm_quadpole_ij_trunc, fm_quadpole_ab_trunc, &
                                bse_env%matrix_quadpole_ao, bse_env%mos, mo_coeff, &
                                homo, virtual, fm_eigvec_X%matrix_struct%context)
         ! Iterate over excitation index outside of routine to make it compatible with tddft module
         ALLOCATE (exc_descr(bse_env%num_print_exc_descr))
         DO i_exc = 1, bse_env%num_print_exc_descr
            CALL reshuffle_eigvec(fm_eigvec_X, fm_X_ia, homo, virtual, i_exc, .FALSE.)
            IF (.NOT. flag_TDA) THEN
               CALL reshuffle_eigvec(fm_eigvec_Y, fm_Y_ia, homo, virtual, i_exc, .FALSE.)

               CALL get_exciton_descriptors(exc_descr, fm_X_ia, &
                                            fm_quadpole_ij_trunc, fm_quadpole_ab_trunc, &
                                            fm_quadpole_ai_trunc, &
                                            i_exc, homo, virtual, &
                                            fm_Y_ia)
            ELSE
               CALL get_exciton_descriptors(exc_descr, fm_X_ia, &
                                            fm_quadpole_ij_trunc, fm_quadpole_ab_trunc, &
                                            fm_quadpole_ai_trunc, &
                                            i_exc, homo, virtual)
            END IF
            CALL cp_fm_release(fm_X_ia)
            IF (.NOT. flag_TDA) THEN
               CALL cp_fm_release(fm_Y_ia)
            END IF
         END DO
      END IF

      IF (bse_env%bse_spin_config == 0) THEN
         CALL get_oscillator_strengths(fm_eigvec_X, Exc_ens, fm_dipole_ai_trunc, &
                                       trans_mom_bse, oscill_str, polarizability_residues, &
                                       homo, virtual, fm_eigvec_Y)
      END IF

      ! the iterative driver prints the header before its solver runs
      IF (bse_env%bse_diag_method /= bse_iterdiag) THEN
         CALL print_output_header(homo, virtual, homo_irred, flag_TDA, bse_env, unit_nr)
      END IF

      ! Prints excitation energies up to user-specified number
      CALL print_excitation_energies(Exc_ens, homo, virtual, flag_TDA, multiplet, &
                                     info_approximation, bse_env, unit_nr)

      ! Print single particle transition amplitudes, i.e. components of eigenvectors X and Y
      CALL print_transition_amplitudes(fm_eigvec_X, [homo], [virtual], [homo_irred], &
                                       info_approximation, bse_env, unit_nr, fm_eigvec_Y)

      ! Prints optical properties, if state is a singlet
      CALL print_optical_properties(Exc_ens, oscill_str, trans_mom_bse, polarizability_residues, &
                                    homo, virtual, homo_irred, flag_TDA, &
                                    info_approximation, bse_env, unit_nr)
      ! Print exciton descriptors if keyword is invoked
      IF (bse_env%num_print_exc_descr > 0) THEN
         CALL qs_subsys_get(bse_env%subsys, particle_set=particle_set)
         CALL print_exciton_descriptors(exc_descr, ref_point_multipole, unit_nr, &
                                        bse_env%num_print_exc_descr, bse_env%bse_debug_print, &
                                        bse_env%print_directional_exc_descr, &
                                        bse_env%print_directional_crosscorrelation, &
                                        'BSE|', particle_set)
      END IF

      ! Compute and print excitation wavefunctions
      IF (bse_env%do_nto_analysis) THEN
         IF (unit_nr > 0) THEN
            WRITE (unit_nr, '(T2,A4)') 'BSE|'
            WRITE (unit_nr, '(T2,A4,T7,A47)') &
               'BSE|', "Calculating Natural Transition Orbitals (NTOs)."
            WRITE (unit_nr, '(T2,A4)') 'BSE|'
         END IF
         CALL calculate_NTOs(fm_eigvec_X, fm_eigvec_Y, &
                             mo_coeff, homo, virtual, &
                             info_approximation, &
                             oscill_str, &
                             bse_env, unit_nr)
      END IF

      DO idir = 1, n_moments_di
         CALL cp_fm_release(fm_dipole_ai_trunc(idir))
         CALL cp_fm_release(fm_dipole_ij_trunc(idir))
         CALL cp_fm_release(fm_dipole_ab_trunc(idir))
      END DO
      IF (bse_env%num_print_exc_descr > 0) THEN
         DO idir = 1, n_moments_quad
            CALL cp_fm_release(fm_quadpole_ai_trunc(idir))
            CALL cp_fm_release(fm_quadpole_ij_trunc(idir))
            CALL cp_fm_release(fm_quadpole_ab_trunc(idir))
         END DO
         DEALLOCATE (fm_quadpole_ai_trunc, fm_quadpole_ij_trunc, fm_quadpole_ab_trunc)
         DEALLOCATE (exc_descr)
      END IF
      DEALLOCATE (fm_dipole_ai_trunc, fm_dipole_ij_trunc, fm_dipole_ab_trunc)
      DEALLOCATE (ref_point_multipole)
      IF (bse_env%bse_spin_config == 0) THEN
         DEALLOCATE (oscill_str, trans_mom_bse, polarizability_residues)
      END IF
      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T2,A4)') 'BSE|'
         WRITE (unit_nr, '(T2,A4)') 'BSE|'
      END IF

      CALL timestop(handle)

   END SUBROUTINE postprocess_bse

END MODULE bse_full_diag
