!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

MODULE qs_tddfpt2_bse_utils
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_copy,&
                                              dbcsr_create,&
                                              dbcsr_p_type,&
                                              dbcsr_release,&
                                              dbcsr_set,&
                                              dbcsr_type
   USE cp_dbcsr_cp2k_link,              ONLY: cp_dbcsr_alloc_block_from_nbl
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm,&
                                              copy_fm_to_dbcsr,&
                                              cp_dbcsr_sm_fm_multiply
   USE cp_fm_basic_linalg,              ONLY: cp_fm_column_scale,&
                                              cp_fm_matvec,&
                                              cp_fm_scale,&
                                              cp_fm_scale_and_add,&
                                              cp_fm_triangular_multiply
   USE cp_fm_cholesky,                  ONLY: cp_fm_cholesky_decompose
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: &
        cp_fm_copy_general, cp_fm_create, cp_fm_get_element, cp_fm_get_info, cp_fm_get_submatrix, &
        cp_fm_release, cp_fm_set_all, cp_fm_set_element, cp_fm_set_submatrix, cp_fm_to_fm, &
        cp_fm_to_fm_submat, cp_fm_type, cp_fm_vectorssum, cp_fm_write_formatted
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_get_default_unit_nr,&
                                              cp_logger_type
   USE exstates_types,                  ONLY: excited_energy_type
   USE input_constants,                 ONLY: tddfpt_kernel_stda
   USE kinds,                           ONLY: dp
   USE message_passing,                 ONLY: mp_para_env_type
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE pw_env_types,                    ONLY: pw_env_get,&
                                              pw_env_type
   USE pw_methods,                      ONLY: pw_scale,&
                                              pw_transfer
   USE pw_poisson_methods,              ONLY: pw_poisson_solve
   USE pw_poisson_types,                ONLY: pw_poisson_type
   USE pw_pool_types,                   ONLY: pw_pool_type
   USE pw_types,                        ONLY: pw_c1d_gs_type,&
                                              pw_r3d_rs_type
   USE qs_collocate_density,            ONLY: calculate_rho_elec
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_integrate_potential,          ONLY: integrate_v_rspace
   USE qs_kernel_types,                 ONLY: kernel_env_type
   USE qs_ks_types,                     ONLY: qs_ks_env_type
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
   USE qs_tddfpt2_types,                ONLY: tddfpt_ground_state_mos,&
                                              tddfpt_work_matrices
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'qs_tddfpt2_bse_utils'

   LOGICAL, PARAMETER, PRIVATE          :: debug_this_module = .FALSE.
   ! number of first derivative components (3: d/dx, d/dy, d/dz)
   INTEGER, PARAMETER, PRIVATE          :: nderivs = 3
   INTEGER, PARAMETER, PRIVATE          :: maxspins = 2

   PUBLIC:: tddfpt_apply_bse_debug, tddfpt_apply_bse, tddfpt_apply_bse_explicit
   PUBLIC:: zeroth_order_gw, get_screenedex

CONTAINS
! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param Aop_evects ...
!> \param evects ...
!> \param S_evects ...
!> \param gs_mos ...
!> \param matrix_s ...
!> \param matrix_ks ...
! **************************************************************************************************
   SUBROUTINE zeroth_order_gw(qs_env, Aop_evects, evects, S_evects, gs_mos, matrix_s, matrix_ks)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(INOUT)   :: Aop_evects
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(IN)      :: evects, S_evects
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         INTENT(IN)                                      :: gs_mos
      TYPE(dbcsr_type), INTENT(IN), POINTER              :: matrix_s
      TYPE(dbcsr_p_type), DIMENSION(:), INTENT(IN)       :: matrix_ks

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'zeroth_order_gw'

      INTEGER                                            :: handle, i, ispin, ivect, j, nactive, &
                                                            nao, nmo, nspins, nvects, occ, virt
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: gw_occ, gw_virt
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_struct_type), POINTER                   :: fmstruct, matrix_struct
      TYPE(cp_fm_type)                                   :: fms, hevec, matrixtmp, matrixtmp2, &
                                                            matrixtmp3, Sweighted_vect, &
                                                            weighted_vect
      TYPE(dbcsr_type)                                   :: matrixf
      TYPE(excited_energy_type), POINTER                 :: ex_env
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_orb

      CALL timeset(routineN, handle)

      NULLIFY (ex_env, sab_orb)
      CALL get_qs_env(qs_env, exstate_env=ex_env, sab_orb=sab_orb)

      nspins = SIZE(matrix_ks, 1)
      nspins = SIZE(evects, 1)
      nvects = SIZE(evects, 2)

      DO ispin = 1, nspins

         CPASSERT(.NOT. ASSOCIATED(gs_mos(ispin)%evals_occ_matrix))

         CALL dbcsr_create(matrixf, template=matrix_s)
         nmo = SIZE(ex_env%gw_eigen)
         CALL cp_fm_get_info(matrix=evects(ispin, 1), matrix_struct=matrix_struct, &
                             nrow_global=nao, ncol_global=nactive)
         NULLIFY (blacs_env, para_env)
         CALL get_qs_env(qs_env, para_env=para_env, blacs_env=blacs_env)

         occ = SIZE(gs_mos(ispin)%evals_occ)
         nactive = gs_mos(ispin)%nmo_active
         nmo = SIZE(ex_env%gw_eigen)
         virt = SIZE(gs_mos(ispin)%evals_virt)
         NULLIFY (fmstruct)
         CALL cp_fm_struct_create(fmstruct=fmstruct, para_env=para_env, &
                                  context=blacs_env, nrow_global=virt, ncol_global=virt)
         CALL cp_fm_create(matrixtmp, fmstruct)
         CALL cp_fm_struct_release(fmstruct)

         NULLIFY (fmstruct)
         CALL cp_fm_struct_create(fmstruct=fmstruct, para_env=para_env, &
                                  context=blacs_env, nrow_global=virt, ncol_global=nao)
         CALL cp_fm_create(matrixtmp2, fmstruct)
         CALL cp_fm_struct_release(fmstruct)

         NULLIFY (fmstruct)
         CALL cp_fm_struct_create(fmstruct=fmstruct, para_env=para_env, &
                                  context=blacs_env, nrow_global=nao, ncol_global=nao)
         CALL cp_fm_create(matrixtmp3, fmstruct)
         CALL cp_fm_create(fms, fmstruct)
         CALL cp_fm_struct_release(fmstruct)
         CALL cp_dbcsr_alloc_block_from_nbl(matrixf, sab_orb)

!--add virt eigenvalues
         CALL dbcsr_set(matrixf, 0.0_dp)
         CALL cp_fm_create(weighted_vect, gs_mos(ispin)%mos_virt%matrix_struct)
         CALL cp_fm_create(Sweighted_vect, gs_mos(ispin)%mos_virt%matrix_struct)
         CALL cp_fm_to_fm(gs_mos(ispin)%mos_virt, weighted_vect)
         CALL copy_dbcsr_to_fm(matrix_s, fms)

         ALLOCATE (gw_virt(virt))
         ALLOCATE (gw_occ(nactive))
         gw_virt(1:virt) = ex_env%gw_eigen(occ + 1:nmo)
         DO i = 1, nactive
            j = gs_mos(ispin)%index_active(i)
            gw_occ(i) = ex_env%gw_eigen(j)
         END DO

         CALL cp_fm_set_all(matrixtmp, 0.0_dp)
         DO i = 1, virt
            CALL cp_fm_set_element(matrixtmp, i, i, gw_virt(i))
         END DO
         DEALLOCATE (gw_virt)
         CALL parallel_gemm('N', 'N', nao, virt, nao, 1.0_dp, fms, weighted_vect, 0.0_dp, Sweighted_vect)
         CALL parallel_gemm('N', 'T', virt, nao, virt, 1.0_dp, matrixtmp, Sweighted_vect, 0.0_dp, matrixtmp2)
         CALL parallel_gemm('N', 'N', nao, nao, virt, 1.0_dp, Sweighted_vect, matrixtmp2, 0.0_dp, matrixtmp3)
         CALL copy_fm_to_dbcsr(matrixtmp3, matrixf)

         CALL cp_fm_release(weighted_vect)
         CALL cp_fm_release(Sweighted_vect)
         CALL cp_fm_release(fmS)
!--add occ eigenvalues
         CALL cp_fm_get_info(matrix=evects(ispin, 1), matrix_struct=matrix_struct, &
                             nrow_global=nao, ncol_global=nactive)
         CALL cp_fm_create(hevec, matrix_struct)

         DO ivect = 1, nvects
            CALL cp_dbcsr_sm_fm_multiply(matrixf, evects(ispin, ivect), &
                                         Aop_evects(ispin, ivect), ncol=nactive, &
                                         alpha=1.0_dp, beta=1.0_dp)

            CALL cp_fm_to_fm(S_evects(ispin, ivect), hevec)
            CALL cp_fm_column_scale(hevec, gw_occ)

            CALL cp_fm_scale_and_add(1.0_dp, Aop_evects(ispin, ivect), -1.0_dp, hevec)
         END DO !ivect
         DEALLOCATE (gw_occ)

         CALL cp_fm_release(matrixtmp)
         CALL cp_fm_release(matrixtmp2)
         CALL cp_fm_release(matrixtmp3)

         CALL dbcsr_release(matrixf)
         CALL cp_fm_release(hevec)
      END DO !ispin

      virt = SIZE(Aop_evects, 2)
      CALL timestop(handle)

   END SUBROUTINE zeroth_order_gw

! **************************************************************************************************
!> \brief Update action of TDDFPT operator on trial vectors by adding BSE W term.
!> \brief debug version
!> \param Aop_evects ...
!> \param evects ...
!> \param gs_mos ...
!> \param qs_env ...
! **************************************************************************************************
   SUBROUTINE tddfpt_apply_bse_debug(Aop_evects, evects, gs_mos, qs_env)

      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(INOUT)   :: Aop_evects
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(IN)      :: evects
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         INTENT(IN)                                      :: gs_mos
      TYPE(qs_environment_type), POINTER                 :: qs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'tddfpt_apply_bse_debug'

      INTEGER :: a_nao_col, a_virt_col, b_nao_col, c_virt_col, handle, i_occ_row, i_row_global, &
         ii, iounit, ispin, ivect, j_col_global, j_occ_row, jj, k_occ_col, mu_col_global, nao, &
         ncol_block, ncol_block_bse, ncol_block_cs, ncol_local, ncol_local_bse, ncol_local_cs, &
         nrow_block, nrow_block_bse, nrow_block_cs, nrow_local, nrow_local_bse, nrow_local_cs, &
         nspins, nvects, nvirt
      INTEGER, DIMENSION(2)                              :: nactive
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, col_indices_bse, &
                                                            col_indices_cs, row_indices, &
                                                            row_indices_bse, row_indices_cs
      REAL(KIND=dp)                                      :: alpha
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         POINTER                                         :: my_block, my_bse_w_matrix_MO, my_CSvirt
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_struct_type), POINTER                   :: fmstruct, matrix_struct
      TYPE(cp_fm_type)                                   :: CSvirt, fms, WXaoao, WXmat2, WXvirtao
      TYPE(cp_fm_type), POINTER                          :: bse_w_matrix_MO
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s
      TYPE(excited_energy_type), POINTER                 :: ex_env
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      nspins = SIZE(evects, 1)
      nvects = SIZE(evects, 2)
      IF (nspins > 1) THEN
         alpha = 1.0_dp
      ELSE
         alpha = 2.0_dp
      END IF
      CALL cp_fm_get_info(gs_mos(1)%mos_occ, nrow_global=nao)
      DO ispin = 1, nspins
         CALL cp_fm_get_info(evects(ispin, 1), ncol_global=nactive(ispin))
      END DO

      NULLIFY (ex_env, para_env, blacs_env, matrix_s)
      CALL get_qs_env(qs_env, exstate_env=ex_env, para_env=para_env, blacs_env=blacs_env, &
                      matrix_s=matrix_s)

      CALL cp_fm_struct_create(fmstruct=fmstruct, para_env=para_env, &
                               context=blacs_env, nrow_global=nao, ncol_global=nao)
      CALL cp_fm_create(fms, fmstruct)
      CALL cp_fm_struct_release(fmstruct)
      CALL copy_dbcsr_to_fm(matrix_s(1)%matrix, fms)

      NULLIFY (bse_w_matrix_MO)
      bse_w_matrix_MO => ex_env%bse_w_matrix_MO(1, 1)

      DO ivect = 1, nvects
         DO ispin = 1, nspins
            NULLIFY (matrix_struct, fmstruct)
            CALL cp_fm_get_info(matrix=evects(ispin, 1), matrix_struct=matrix_struct, &
                                nrow_global=nao, ncol_global=nactive(ispin))
            nvirt = SIZE(gs_mos(ispin)%evals_virt)

            CALL cp_fm_struct_create(fmstruct=fmstruct, para_env=para_env, &
                                     context=blacs_env, nrow_global=nvirt, ncol_global=nao)
            CALL cp_fm_create(CSvirt, fmstruct)
            CALL cp_fm_struct_release(fmstruct)

            CALL cp_fm_struct_create(fmstruct=fmstruct, para_env=para_env, &
                                     context=blacs_env, nrow_global=nactive(ispin)*nactive(ispin), &
                                     ncol_global=nvirt*nao)
            CALL cp_fm_create(WXvirtao, fmstruct)
            CALL cp_fm_struct_release(fmstruct)
            CALL cp_fm_set_all(WXvirtao, 0.0_dp)

            CALL cp_fm_struct_create(fmstruct=fmstruct, para_env=para_env, &
                                     context=blacs_env, nrow_global=nactive(ispin)*nactive(ispin), &
                                     ncol_global=nao*nao)
            CALL cp_fm_create(WXaoao, fmstruct)
            CALL cp_fm_struct_release(fmstruct)
            CALL cp_fm_set_all(WXaoao, 0.0_dp)

            CALL parallel_gemm('T', 'N', nvirt, nao, nao, 1.0_dp, gs_mos(ispin)%mos_virt, fms, 0.0_dp, CSvirt)
            NULLIFY (row_indices, col_indices)
            CALL cp_fm_get_info(matrix=WXvirtao, nrow_local=nrow_local, ncol_local=ncol_local, &
                                row_indices=row_indices, col_indices=col_indices, &
                                nrow_block=nrow_block, ncol_block=ncol_block, local_data=my_block)
            CALL cp_fm_get_info(matrix=CSvirt, nrow_local=nrow_local_cs, ncol_local=ncol_local_cs, &
                                row_indices=row_indices_cs, col_indices=col_indices_cs, &
                                nrow_block=nrow_block_cs, ncol_block=ncol_block_cs, local_data=my_CSvirt)
            CALL cp_fm_get_info(matrix=bse_w_matrix_MO, nrow_local=nrow_local_bse, ncol_local=ncol_local_bse, &
                                row_indices=row_indices_bse, col_indices=col_indices_bse, &
                                nrow_block=nrow_block_bse, ncol_block=ncol_block_bse, local_data=my_bse_w_matrix_MO)

            CALL cp_fm_set_all(WXvirtao, 0.0_dp)

            DO ii = 1, nrow_local
               i_row_global = row_indices(ii)
               DO jj = 1, ncol_local
                  j_col_global = col_indices(jj)

                  i_occ_row = (i_row_global - 1)/nactive(ispin) + 1
                  j_occ_row = MOD(i_row_global - 1, nactive(ispin)) + 1
                  a_virt_col = (j_col_global - 1)/nao + 1
                  b_nao_col = MOD(j_col_global - 1, nao) + 1

                  DO c_virt_col = 1, nvirt
                     mu_col_global = (a_virt_col - 1)*nvirt + c_virt_col

                     WXvirtao%local_data(i_row_global, j_col_global) = WXvirtao%local_data(i_row_global, j_col_global) + &
                                    bse_w_matrix_MO%local_data(i_row_global, mu_col_global)*CSvirt%local_data(c_virt_col, b_nao_col)

                  END DO
               END DO
            END DO

            NULLIFY (row_indices, col_indices) ! redefine indices
            CALL cp_fm_get_info(matrix=WXaoao, nrow_local=nrow_local, ncol_local=ncol_local, &
                                row_indices=row_indices, col_indices=col_indices, &
                                nrow_block=nrow_block, ncol_block=ncol_block)

            CALL cp_fm_set_all(WXaoao, 0.0_dp)
            DO ii = 1, nrow_local
               i_row_global = row_indices(ii)
               DO jj = 1, ncol_local
                  j_col_global = col_indices(jj)

                  i_occ_row = (i_row_global - 1)/nactive(ispin) + 1
                  j_occ_row = MOD(i_row_global - 1, nactive(ispin)) + 1
                  a_nao_col = (j_col_global - 1)/nao + 1
                  b_nao_col = MOD(j_col_global - 1, nao) + 1

                  DO k_occ_col = 1, nvirt
                     mu_col_global = (k_occ_col - 1)*nao + a_nao_col

                     WXaoao%local_data(i_row_global, j_col_global) = WXaoao%local_data(i_row_global, j_col_global) + &
                                            WXvirtao%local_data(i_row_global, mu_col_global)*CSvirt%local_data(k_occ_col, b_nao_col)

                  END DO
               END DO
            END DO

            CALL cp_fm_release(WXvirtao)
            CALL cp_fm_release(CSvirt)

            CALL cp_fm_struct_create(fmstruct=fmstruct, para_env=para_env, &
                                     context=blacs_env, nrow_global=nao, ncol_global=nactive(ispin))
            CALL cp_fm_create(WXmat2, fmstruct)
            CALL cp_fm_struct_release(fmstruct)
            CALL cp_fm_set_all(WXmat2, 0.0_dp)

            DO ii = 1, nrow_local
               i_row_global = row_indices(ii)
               DO jj = 1, ncol_local
                  j_col_global = col_indices(jj)

                  i_occ_row = (i_row_global - 1)/nactive(ispin) + 1
                  j_occ_row = MOD(i_row_global - 1, nactive(ispin)) + 1
                  a_nao_col = (j_col_global - 1)/nao + 1
                  b_nao_col = MOD(j_col_global - 1, nao) + 1

                  WXmat2%local_data(a_nao_col, i_occ_row) = WXmat2%local_data(a_nao_col, i_occ_row) + &
                                 WXaoao%local_data(i_row_global, j_col_global)*evects(ispin, ivect)%local_data(b_nao_col, j_occ_row)
               END DO
            END DO

            CALL cp_fm_release(WXaoao)

            IF (iounit > 0) THEN
               CALL cp_fm_write_formatted(WXmat2, iounit, "WXmat2")
            END IF

            CALL cp_fm_scale_and_add(1.0_dp, Aop_evects(ispin, ivect), -1.0_dp, WXmat2)

            CALL cp_fm_release(WXmat2)

         END DO! ispin
      END DO !ivect

      CALL cp_fm_release(fms)

      CALL timestop(handle)

   END SUBROUTINE tddfpt_apply_bse_debug

! **************************************************************************************************
!> \brief ...
!> \param Aop_evects ...
!> \param evects ...
!> \param gs_mos ...
!> \param qs_env ...
!> \param S_evects ...
! **************************************************************************************************
   SUBROUTINE tddfpt_apply_bse(Aop_evects, evects, gs_mos, qs_env, S_evects)

      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(INOUT)   :: Aop_evects
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(IN)      :: evects
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         INTENT(IN)                                      :: gs_mos
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(IN)      :: S_evects

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'tddfpt_apply_bse'

      INTEGER                                            :: handle, ispin, ivect, nao, nspins, &
                                                            nvects, nvirt
      INTEGER, DIMENSION(2)                              :: nactive
      REAL(KIND=dp)                                      :: alpha
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eigvec_entries, rho
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_struct_type), POINTER                   :: fmstruct
      TYPE(cp_fm_type)                                   :: CSvirt, evects_mo, evects_unsplit, fms, &
                                                            rhomu, rhosplit
      TYPE(cp_fm_type), POINTER                          :: bse_a_matrix_MO
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s
      TYPE(excited_energy_type), POINTER                 :: ex_env
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      nspins = SIZE(evects, 1)
      nvects = SIZE(evects, 2)
      IF (nspins > 1) THEN
         alpha = 1.0_dp
      ELSE
         alpha = 2.0_dp
      END IF
      CALL cp_fm_get_info(gs_mos(1)%mos_occ, nrow_global=nao)
      DO ispin = 1, nspins
         CALL cp_fm_get_info(evects(ispin, 1), ncol_global=nactive(ispin))
      END DO

      NULLIFY (ex_env, para_env, blacs_env, matrix_s)
      CALL get_qs_env(qs_env, exstate_env=ex_env, para_env=para_env, blacs_env=blacs_env, &
                      matrix_s=matrix_s)

      CALL cp_fm_struct_create(fmstruct=fmstruct, para_env=para_env, &
                               context=blacs_env, nrow_global=nao, ncol_global=nao)
      CALL cp_fm_create(fms, fmstruct)
      CALL cp_fm_struct_release(fmstruct)
      CALL copy_dbcsr_to_fm(matrix_s(1)%matrix, fms)

      NULLIFY (bse_a_matrix_MO)
      bse_a_matrix_MO => ex_env%bse_a_matrix_MO(1, 1)
      para_env => bse_a_matrix_MO%matrix_struct%para_env

      DO ivect = 1, nvects
         DO ispin = 1, nspins
            NULLIFY (fmstruct)
            CALL cp_fm_get_info(matrix=evects(ispin, 1), &
                                nrow_global=nao, ncol_global=nactive(ispin))
            nvirt = SIZE(gs_mos(ispin)%evals_virt)

            CALL cp_fm_struct_create(fmstruct=fmstruct, para_env=para_env, &
                                     context=blacs_env, nrow_global=nvirt, ncol_global=nao)
            CALL cp_fm_create(CSvirt, fmstruct)
            CALL cp_fm_struct_release(fmstruct)
            CALL parallel_gemm('T', 'N', nvirt, nao, nao, 1.0_dp, gs_mos(ispin)%mos_virt, &
                               fms, 0.0_dp, CSvirt)

            NULLIFY (fmstruct)
            CALL cp_fm_struct_create(fmstruct, para_env=para_env, context=blacs_env, &
                                     nrow_global=nvirt, ncol_global=nactive(ispin))
            CALL cp_fm_create(evects_mo, fmstruct)
            CALL cp_fm_struct_release(fmstruct)
            NULLIFY (fmstruct)
            CALL cp_fm_struct_create(fmstruct, para_env=para_env, context=blacs_env, &
                                     nrow_global=nvirt, ncol_global=nactive(ispin))
            CALL cp_fm_create(rhosplit, fmstruct)
            CALL cp_fm_struct_release(fmstruct)
            NULLIFY (fmstruct)
            CALL cp_fm_struct_create(fmstruct, para_env=para_env, context=blacs_env, &
                                     nrow_global=nao, ncol_global=nactive(ispin))
            CALL cp_fm_create(rhomu, fmstruct)
            CALL cp_fm_struct_release(fmstruct)
            NULLIFY (fmstruct)
            CALL cp_fm_struct_create(fmstruct, para_env=para_env, context=blacs_env, &
                                     nrow_global=nactive(ispin)*nvirt, ncol_global=1)
            CALL cp_fm_create(evects_unsplit, fmstruct)
            CALL cp_fm_struct_release(fmstruct)

!    get X_jb
            CALL parallel_gemm("T", "N", nvirt, nactive(ispin), nao, 1.0_dp, gs_mos(ispin)%mos_virt, &
                               S_evects(ispin, ivect), 0.0_dp, evects_mo)
!    rearrange X_jb
            CALL contract_bse(evects_mo, evects_unsplit, nactive(ispin), nvirt, eigvec_entries)
!    contract A_iajb X_jb
            ALLOCATE (rho(nvirt*nactive(ispin)))
            CALL cp_fm_matvec(bse_a_matrix_MO, eigvec_entries, rho, 1.0_dp, 0.0_dp)
!    rearrange rho_ia
            CALL split_bse(rho, rhosplit, nvirt)
!    get rho_imu
            CALL parallel_gemm("T", "N", nao, nactive(ispin), nvirt, 1.0_dp, CSvirt, &
                               rhosplit, 0.0_dp, rhomu)

            CALL cp_fm_scale_and_add(1.0_dp, Aop_evects(ispin, ivect), 1.0_dp, rhomu)

            CALL cp_fm_release(rhomu)
            CALL cp_fm_release(CSvirt)
            CALL cp_fm_release(evects_mo)
            CALL cp_fm_release(rhosplit)
            CALL cp_fm_release(evects_unsplit)
            DEALLOCATE (rho)
            DEALLOCATE (eigvec_entries)

         END DO! ispin
      END DO !ivect

      CALL cp_fm_release(fms)

      CALL timestop(handle)

   END SUBROUTINE tddfpt_apply_bse

! **************************************************************************************************
!> \brief ...
!> \param evects_mo ...
!> \param evects_unsplit ...
!> \param nactive ...
!> \param nvirt ...
!> \param eigvec_entries ...
! **************************************************************************************************
   SUBROUTINE contract_bse(evects_mo, evects_unsplit, nactive, nvirt, eigvec_entries)
      TYPE(cp_fm_type), INTENT(IN)                       :: evects_mo
      TYPE(cp_fm_type), INTENT(INOUT)                    :: evects_unsplit
      INTEGER                                            :: nactive, nvirt
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eigvec_entries

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'contract_bse'

      INTEGER                                            :: handle, jj

      CALL timeset(routineN, handle)

      ALLOCATE (eigvec_entries(nvirt*nactive))
      DO jj = 1, nactive
         CALL cp_fm_to_fm_submat(msource=evects_mo, mtarget=evects_unsplit, &
                                 nrow=nvirt, ncol=1, s_firstrow=1, s_firstcol=jj, &
                                 t_firstrow=(jj - 1)*nvirt + 1, t_firstcol=1)
      END DO
      CALL cp_fm_vectorssum(evects_unsplit, eigvec_entries, "R")

      CALL timestop(handle)
   END SUBROUTINE contract_bse

! **************************************************************************************************
!> \brief ...
!> \param rho ...
!> \param rhosplit ...
!> \param nvirt ...
! **************************************************************************************************
   SUBROUTINE split_bse(rho, rhosplit, nvirt)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(IN)                                      :: rho
      TYPE(cp_fm_type), INTENT(INOUT)                    :: rhosplit
      INTEGER, INTENT(IN)                                :: nvirt

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'split_bse'

      INTEGER                                            :: handle, i_occ_row, ii, j_occ_row

      CALL timeset(routineN, handle)

      CALL cp_fm_set_all(rhosplit, 0.0_dp)

      DO ii = 1, SIZE(rho)
         i_occ_row = (ii - 1)/nvirt + 1
         j_occ_row = MOD(ii - 1, nvirt) + 1
         CALL cp_fm_set_element(rhosplit, j_occ_row, i_occ_row, rho(ii))
      END DO

      CALL timestop(handle)
   END SUBROUTINE split_bse
! **************************************************************************************************
!> \brief ...
!> \param Aop_evects ...
!> \param evects ...
!> \param gs_mos ...
!> \param qs_env ...
!> \param work_matrices ...
! **************************************************************************************************
   SUBROUTINE tddfpt_apply_bse_explicit(Aop_evects, evects, gs_mos, qs_env, work_matrices)

      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(INOUT)   :: Aop_evects
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(IN)      :: evects
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         INTENT(IN)                                      :: gs_mos
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(tddfpt_work_matrices)                         :: work_matrices

      CHARACTER(LEN=*), PARAMETER :: routineN = 'tddfpt_apply_bse_explicit'

      INTEGER                                            :: handle, ispin, ivect, nao, nspins, nvects
      INTEGER, DIMENSION(2)                              :: nactive
      LOGICAL                                            :: do_sbse
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_struct_type), POINTER                   :: fmstruct
      TYPE(cp_fm_type)                                   :: DX, fm_inter, rhomu
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: fmkernel
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(excited_energy_type), POINTER                 :: ex_env
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      NULLIFY (dft_control)
      CALL get_qs_env(qs_env, dft_control=dft_control)
      do_sbse = .FALSE.
      IF (dft_control%tddfpt2_control%kernel == tddfpt_kernel_stda) do_sbse = .TRUE.

      IF (dft_control%tddfpt2_control%bse_control%do_ao) THEN

         ! AO version: W^ij = J[D^ij - 4 rho^ij], no virtual-orbital integrals
         IF (do_sbse) CPABORT("BSE DO_AO: not yet available for the sTDA kernel")
         CALL tddfpt_apply_bse_ao(Aop_evects, evects, gs_mos, qs_env)

      ELSE
         ! explicit MO version
         nspins = SIZE(evects, 1)
         nvects = SIZE(evects, 2)
         CALL cp_fm_get_info(gs_mos(1)%mos_occ, nrow_global=nao)
         DO ispin = 1, nspins
            CALL cp_fm_get_info(evects(ispin, 1), ncol_global=nactive(ispin))
         END DO

         NULLIFY (ex_env, para_env, blacs_env)
         CALL get_qs_env(qs_env, exstate_env=ex_env, para_env=para_env, blacs_env=blacs_env)

         CALL cp_fm_struct_create(fmstruct=fmstruct, para_env=para_env, &
                                  context=blacs_env, nrow_global=nao*nao, ncol_global=nao*nao)
         CALL cp_fm_create(fm_inter, fmstruct, set_zero=.TRUE.)
         CALL cp_fm_struct_release(fmstruct)
         NULLIFY (fmstruct)
         CALL cp_fm_struct_create(fmstruct=fmstruct, para_env=para_env, &
                                  context=blacs_env, nrow_global=nao, ncol_global=nao)
         CALL cp_fm_create(DX, fmstruct)
         CALL cp_fm_struct_release(fmstruct)
         CALL cp_fm_set_all(DX, 0.0_dp)

         ALLOCATE (fmkernel(nspins, nvects))
         DO ivect = 1, nvects
         DO ispin = 1, nspins
            NULLIFY (fmstruct)
            CALL cp_fm_struct_create(fmstruct, para_env=para_env, context=blacs_env, &
                                     nrow_global=nao, ncol_global=nao)
            CALL cp_fm_create(fmkernel(ispin, ivect), fmstruct)
            CALL cp_fm_struct_release(fmstruct)
            CALL cp_fm_set_all(fmkernel(ispin, ivect), 0.0_dp)
            NULLIFY (fmstruct)
            CALL cp_fm_struct_create(fmstruct, para_env=para_env, context=blacs_env, &
                                     nrow_global=nao, ncol_global=nactive(ispin))
            CALL cp_fm_create(rhomu, fmstruct)
            CALL cp_fm_struct_release(fmstruct)

            CALL parallel_gemm('N', 'T', nao, nao, nactive(ispin), 1.0_dp, evects(ispin, ivect), &
                               gs_mos(ispin)%mos_occ, 0.0_dp, DX)
            CALL contract_with_dx(fmkernel(ispin, ivect), work_matrices%screenedex, evects(ispin, ivect), DX)

            CALL parallel_gemm("N", "N", nao, nactive(ispin), nao, 1.0_dp, fmkernel(ispin, ivect), &
                               gs_mos(ispin)%mos_occ, 0.0_dp, rhomu)
            CALL cp_fm_scale_and_add(1.0_dp, Aop_evects(ispin, ivect), -1.0_dp, rhomu)

            CALL cp_fm_release(rhomu)
         END DO
         END DO

         CALL cp_fm_release(DX)
         CALL cp_fm_release(fm_inter)
         DO ispin = 1, nspins
            DO ivect = 1, nvects
               CALL cp_fm_release(fmkernel(ispin, ivect))
            END DO
         END DO
         DEALLOCATE (fmkernel)
      END IF ! ao vs. mo

      CALL timestop(handle)

   END SUBROUTINE tddfpt_apply_bse_explicit

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param work_matrices ...
!> \param gs_mos ...
!> \param kernel_env ...
! **************************************************************************************************
   SUBROUTINE get_screenedex(qs_env, work_matrices, gs_mos, kernel_env)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(tddfpt_work_matrices)                         :: work_matrices
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         INTENT(IN), POINTER                             :: gs_mos
      TYPE(kernel_env_type)                              :: kernel_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'get_screenedex'

      INTEGER :: a, b, handle, i, i_row_global, ii, ispin, j, j_col_global, jj, kk, ll, nao, &
         ncol_block, ncol_local, nmo_bse, nocc, noo, nov, nrow_block, nrow_local, nspins, nvir, nvv
      INTEGER, DIMENSION(2)                              :: nactive, nvirt
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      LOGICAL                                            :: do_sbse
      REAL(KIND=dp)                                      :: eigen_diff
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: so, sv
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_struct_type), POINTER                   :: fmstruct, st_chk
      TYPE(cp_fm_type)                                   :: fm_epsilon, fm_inter, fm_mocoeffs, &
                                                            fm_oo, fm_sco, fm_scv, fm_Vhalf, &
                                                            fm_vijia, fm_vv, fm_Wmo, fm_Wmocut
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(excited_energy_type), POINTER                 :: ex_env
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      NULLIFY (ex_env, para_env, blacs_env, matrix_s, dft_control)
      CALL get_qs_env(qs_env, exstate_env=ex_env, para_env=para_env, blacs_env=blacs_env, &
                      matrix_s=matrix_s, dft_control=dft_control)

      do_sbse = .FALSE.
      IF (dft_control%tddfpt2_control%kernel == tddfpt_kernel_stda) do_sbse = .TRUE.
      nspins = SIZE(gs_mos)
      CALL cp_fm_get_info(gs_mos(1)%mos_occ, nrow_global=nao)
      DO ispin = 1, nspins
         CALL cp_fm_get_info(gs_mos(1)%mos_occ, ncol_global=nactive(ispin))
         nvirt(ispin) = nao - nactive(ispin)
      END DO

      CALL cp_fm_struct_create(fmstruct=fmstruct, para_env=para_env, &
                               context=blacs_env, nrow_global=nactive(1)*nactive(1), ncol_global=nao*nao)
      CALL cp_fm_create(fm_Vhalf, fmstruct, set_zero=.TRUE.)
      CALL cp_fm_struct_release(fmstruct)

      CALL cp_fm_struct_create(fmstruct=fmstruct, para_env=para_env, &
                               context=blacs_env, nrow_global=nao*nao, ncol_global=nao*nao)
      CALL cp_fm_create(fm_inter, fmstruct, set_zero=.TRUE.)
      CALL cp_fm_struct_release(fmstruct)
      CALL cp_fm_struct_create(fmstruct=fmstruct, para_env=para_env, &
                               context=blacs_env, nrow_global=nactive(1)*nvirt(1), &
                               ncol_global=nactive(1)*nvirt(1))
      CALL cp_fm_create(fm_epsilon, fmstruct, set_zero=.TRUE.)
      CALL cp_fm_struct_release(fmstruct)
      CALL cp_fm_get_info(matrix=fm_epsilon, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices, &
                          nrow_block=nrow_block, ncol_block=ncol_block)
      IF (.NOT. do_sbse) THEN
         CALL cp_fm_copy_general(ex_env%bse_v_matrix_MO(1, 1), fm_epsilon, para_env)
      ELSE
         CALL cp_fm_copy_general(kernel_env%stda_kernel%bse_v_semi, fm_epsilon, para_env)
      END IF
      CALL cp_fm_scale(2.0_dp, fm_epsilon)

      DO ii = 1, nrow_local
         DO jj = 1, ncol_local
            i_row_global = row_indices(ii)
            j_col_global = col_indices(jj)
            IF (i_row_global == j_col_global) THEN
               ll = (i_row_global - 1)/nvirt(1) + 1
               kk = MOD(i_row_global - 1, nvirt(1)) + 1
               eigen_diff = gs_mos(1)%evals_virt(kk) - gs_mos(1)%evals_occ(ll)
               !  eigen_diff = ex_env%gw_eigen(ll+nactive(1)) - ex_env%gw_eigen(kk)
               fm_epsilon%local_data(ii, jj) = &
                  fm_epsilon%local_data(ii, jj) + eigen_diff
            END IF
         END DO
      END DO

      nov = nactive(1)*nvirt(1)
      noo = nactive(1)*nactive(1)
      nvv = nvirt(1)*nvirt(1)
      nocc = nactive(1)
      nvir = nvirt(1)

! invert epsilon
      CALL cp_fm_cholesky_decompose(fm_epsilon)
! add (ij|ab)
      CALL cp_fm_struct_create(fmstruct=fmstruct, para_env=para_env, &
                               context=blacs_env, nrow_global=nactive(1)*nactive(1), &
                               ncol_global=nvirt(1)*nvirt(1))
      CALL cp_fm_create(fm_Wmo, fmstruct, set_zero=.TRUE.)
      CALL cp_fm_struct_release(fmstruct)
      IF (.NOT. do_sbse) CALL cp_fm_copy_general(ex_env%bse_w_matrix_MO(1, 1), fm_wmo, &
                                                 para_env)
! add (ij|kc)eps^{-1}(ld|ab)
      CALL cp_fm_struct_create(fmstruct=fmstruct, para_env=para_env, &
                               context=blacs_env, nrow_global=nactive(1)*nvirt(1), &
                               ncol_global=nvirt(1)*nvirt(1))
      CALL cp_fm_create(fm_wmocut, fmstruct, set_zero=.TRUE.)
      CALL cp_fm_struct_release(fmstruct)

      IF (.NOT. do_sbse) THEN
         CALL cp_fm_copy_general(ex_env%bse_viabc_matrix_MO(1, 1), fm_wmocut, para_env)
      ELSE
         CALL cp_fm_copy_general(kernel_env%stda_kernel%bse_viabc_semi, fm_wmocut, &
                                 para_env)
      END IF
      CALL cp_fm_triangular_multiply(fm_epsilon, fm_wmocut, side="L", uplo_tr="U", &
                                     transpose_tr=.TRUE., invert_tr=.TRUE.)   ! U^-T B
      CALL cp_fm_triangular_multiply(fm_epsilon, fm_wmocut, side="L", uplo_tr="U", &
                                     transpose_tr=.FALSE., invert_tr=.TRUE.)   ! U^-1 U^-T B
      NULLIFY (fmstruct)
      CALL cp_fm_struct_create(fmstruct=fmstruct, para_env=para_env, context=blacs_env, &
                               nrow_global=nactive(1)*nactive(1), ncol_global=nov)
      CALL cp_fm_create(fm_vijia, fmstruct)
      CALL cp_fm_struct_release(fmstruct)
      IF (.NOT. do_sbse) THEN
         CALL cp_fm_copy_general(ex_env%bse_vijia_matrix_MO(1, 1), fm_vijia, para_env)
      ELSE
         CALL cp_fm_copy_general(kernel_env%stda_kernel%bse_vijia_semi, fm_vijia, para_env)
      END IF
      CALL parallel_gemm("N", "N", nactive(1)*nactive(1), nvv, nov, -4.0_dp, &
                         fm_vijia, fm_wmocut, 1.0_dp, fm_wmo)
      CALL cp_fm_release(fm_vijia)
      CALL cp_fm_release(fm_wmocut)
      CALL cp_fm_release(fm_epsilon)

      IF (.NOT. do_sbse) THEN
         ALLOCATE (so(nocc))
         ALLOCATE (sv(nvir))

         NULLIFY (st_chk)
         CALL cp_fm_struct_create(st_chk, para_env=para_env, context=blacs_env, &
                                  nrow_global=nao, ncol_global=nactive(1))
         CALL cp_fm_create(fm_sco, st_chk)
         CALL cp_fm_struct_release(st_chk)
         NULLIFY (st_chk)
         CALL cp_fm_struct_create(st_chk, para_env=para_env, context=blacs_env, &
                                  nrow_global=nactive(1), ncol_global=nactive(1))
         CALL cp_fm_create(fm_oo, st_chk)
         CALL cp_fm_struct_release(st_chk)

         NULLIFY (st_chk)
         CALL cp_fm_struct_create(st_chk, para_env=para_env, context=blacs_env, &
                                  nrow_global=nao, ncol_global=nvirt(1))
         CALL cp_fm_create(fm_scv, st_chk)
         CALL cp_fm_struct_release(st_chk)
         NULLIFY (st_chk)
         CALL cp_fm_struct_create(st_chk, para_env=para_env, context=blacs_env, &
                                  nrow_global=nvirt(1), ncol_global=nvirt(1))
         CALL cp_fm_create(fm_vv, st_chk)
         CALL cp_fm_struct_release(st_chk)

         CALL cp_dbcsr_sm_fm_multiply(matrix_s(1)%matrix, gs_mos(1)%mos_occ, fm_sco, ncol=nactive(1))
         CALL cp_dbcsr_sm_fm_multiply(matrix_s(1)%matrix, gs_mos(1)%mos_virt, fm_scv, ncol=nvirt(1))
         CALL cp_fm_get_info(ex_env%bse_mocoeffs(1, 1), ncol_global=nmo_bse)
         NULLIFY (fmstruct)
         CALL cp_fm_struct_create(fmstruct, para_env=para_env, context=blacs_env, &
                                  nrow_global=nao, ncol_global=nmo_bse)
         CALL cp_fm_create(fm_mocoeffs, fmstruct)
         CALL cp_fm_struct_release(fmstruct)
         CALL cp_fm_copy_general(ex_env%bse_mocoeffs(1, 1), fm_mocoeffs, para_env)

         CALL parallel_gemm("T", "N", nactive(1), nactive(1), nao, 1.0_dp, &
                            fm_mocoeffs, fm_sco, 0.0_dp, fm_oo)

         CALL parallel_gemm("T", "N", nvirt(1), nvirt(1), nao, 1.0_dp, &
                            fm_mocoeffs, fm_scv, 0.0_dp, fm_vv, &
                            a_first_col=nactive(1) + 1)
         CALL cp_fm_release(fm_mocoeffs)

         DO i = 1, nactive(1)
            CALL cp_fm_get_element(fm_oo, i, i, so(i))
         END DO
         DO a = 1, nvirt(1)
            CALL cp_fm_get_element(fm_vv, a, a, sv(a))
         END DO
         so = SIGN(1.0_dp, so)
         sv = SIGN(1.0_dp, sv)

         CALL cp_fm_get_info(fm_wmo, nrow_local=nrow_local, ncol_local=ncol_local, &
                             row_indices=row_indices, col_indices=col_indices)
         DO jj = 1, ncol_local
            a = (col_indices(jj) - 1)/nvir + 1
            b = MOD(col_indices(jj) - 1, nvir) + 1
            DO ii = 1, nrow_local
               i = (row_indices(ii) - 1)/nocc + 1
               j = MOD(row_indices(ii) - 1, nocc) + 1
               fm_wmo%local_data(ii, jj) = so(i)*so(j)*sv(a)*sv(b)*fm_wmo%local_data(ii, jj)
            END DO
         END DO
         DEALLOCATE (so, sv)

         CALL cp_fm_release(fm_sco)
         CALL cp_fm_release(fm_scv)
         CALL cp_fm_release(fm_vv)
         CALL cp_fm_release(fm_oo)

      END IF ! do_sbse

! transform W to AO
      CALL fulltransform_V(qs_env, gs_mos, nao, fm_inter, fm_Vhalf, fm_wmo, .TRUE.)
      CALL cp_fm_copy_general(fm_inter, work_matrices%screenedex, para_env)
      CALL cp_fm_release(fm_wmo)
      CALL cp_fm_release(fm_Vhalf)
      CALL cp_fm_release(fm_inter)

      CALL timestop(handle)
   END SUBROUTINE get_screenedex

! **************************************************************************************************
!> \brief Screened exchange of BSE/TDA in the AO basis, (A X)_i <- (A X)_i - Q^T sum_j W^ij X_j,
!>        with W^ij = J[D^ij - 4 rho^ij] (closed shell). All integrals are GPW Coulomb integrals.
!>        W^ij depends only on the ground state and is stored for the following Davidson steps.
!> \param Aop_evects ...
!> \param evects ...
!> \param gs_mos ...
!> \param qs_env ...
!> \note  replicated (nao x nao x npair) storage: small and medium sized molecules
! **************************************************************************************************
   SUBROUTINE tddfpt_apply_bse_ao(Aop_evects, evects, gs_mos, qs_env)

      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(INOUT)   :: Aop_evects
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(IN)      :: evects
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         INTENT(IN)                                      :: gs_mos
      TYPE(qs_environment_type), POINTER                 :: qs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'tddfpt_apply_bse_ao'

      INTEGER                                            :: handle, i, ip, ivect, j, nao, nocc
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: ax, c_occ, sc, wx, x
      TYPE(cp_fm_type)                                   :: fm_s
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(excited_energy_type), POINTER                 :: ex_env

      CALL timeset(routineN, handle)

      NULLIFY (dft_control, ex_env, matrix_s)
      CALL get_qs_env(qs_env, dft_control=dft_control, exstate_env=ex_env, matrix_s=matrix_s)
      IF (dft_control%nspins /= 1) CPABORT("BSE DO_AO: closed shell only")
      IF (dft_control%qs_control%gapw .OR. dft_control%qs_control%gapw_xc) THEN
         CPABORT("BSE DO_AO: GPW only")
      END IF

      CALL cp_fm_get_info(gs_mos(1)%mos_occ, nrow_global=nao, ncol_global=nocc)
      IF (gs_mos(1)%nmo_active /= nocc) CPABORT("BSE DO_AO: no occupied orbital window")
      IF (SIZE(gs_mos(1)%evals_virt) /= nao - nocc) THEN
         CPABORT("BSE DO_AO: all virtual orbitals required")
      END IF

      IF (.NOT. ALLOCATED(ex_env%bse_w_ao)) CALL tddfpt_bse_build_w_ao(qs_env, gs_mos, ex_env)

      ALLOCATE (ax(nao, nocc), c_occ(nao, nocc), sc(nao, nocc), wx(nao, nocc), x(nao, nocc))
      CALL cp_fm_get_submatrix(gs_mos(1)%mos_occ, c_occ)
      CALL cp_fm_create(fm_s, gs_mos(1)%mos_occ%matrix_struct, set_zero=.TRUE.)
      CALL cp_dbcsr_sm_fm_multiply(matrix_s(1)%matrix, gs_mos(1)%mos_occ, fm_s, nocc)
      CALL cp_fm_get_submatrix(fm_s, sc)
      CALL cp_fm_release(fm_s)

      DO ivect = 1, SIZE(evects, 2)
         CALL cp_fm_get_submatrix(evects(1, ivect), x)
         wx(:, :) = 0.0_dp
         ip = 0
         DO i = 1, nocc
            DO j = i, nocc
               ip = ip + 1
               wx(:, i) = wx(:, i) + MATMUL(ex_env%bse_w_ao(:, :, ip), x(:, j))
               IF (i /= j) wx(:, j) = wx(:, j) + MATMUL(ex_env%bse_w_ao(:, :, ip), x(:, i))
            END DO
         END DO
         ! Q^T = 1 - S C C^T
         wx(:, :) = wx - MATMUL(sc, MATMUL(TRANSPOSE(c_occ), wx))
         CALL cp_fm_get_submatrix(Aop_evects(1, ivect), ax)
         ax(:, :) = ax - wx
         CALL cp_fm_set_submatrix(Aop_evects(1, ivect), ax)
      END DO

      CALL timestop(handle)

   END SUBROUTINE tddfpt_apply_bse_ao

! **************************************************************************************************
!> \brief Solves F Phi - S Phi eps + 4 Q^T J[rho] C = Q^T J[D^ij] C, rho = sym(Phi C^T), for all
!>        occupied pairs by preconditioned conjugate gradients and stores W^ij = J[D^ij - 4 rho].
!>        The virtual orbitals only enter the preconditioner.
!> \param qs_env ...
!> \param gs_mos ...
!> \param ex_env ...
! **************************************************************************************************
   SUBROUTINE tddfpt_bse_build_w_ao(qs_env, gs_mos, ex_env)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         INTENT(IN)                                      :: gs_mos
      TYPE(excited_energy_type), POINTER                 :: ex_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'tddfpt_bse_build_w_ao'
      INTEGER, PARAMETER                                 :: max_iter = 100
      REAL(KIND=dp), PARAMETER                           :: eps_cg = 1.0E-9_dp

      INTEGER                                            :: handle, i, iounit, ip, iter, itmax, j, &
                                                            k, nao, nocc, npair, nvirt
      REAL(KIND=dp)                                      :: alpha, rz, rz_new
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: ap, c_occ, c_virt, dmat, fmat, jd, jr, &
                                                            p, phi, r, s, z
      TYPE(cp_fm_type)                                   :: fm_work
      TYPE(cp_fm_struct_type), POINTER                   :: fmstruct
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_ks, matrix_s

      CALL timeset(routineN, handle)

      NULLIFY (fmstruct, matrix_ks, matrix_s)
      CALL get_qs_env(qs_env, matrix_ks=matrix_ks, matrix_s=matrix_s)
      CALL cp_fm_get_info(gs_mos(1)%mos_occ, nrow_global=nao, ncol_global=nocc)
      nvirt = nao - nocc
      npair = nocc*(nocc + 1)/2

      CALL cp_fm_struct_create(fmstruct, context=gs_mos(1)%mos_occ%matrix_struct%context, &
                               para_env=gs_mos(1)%mos_occ%matrix_struct%para_env, &
                               nrow_global=nao, ncol_global=nao)
      CALL cp_fm_create(fm_work, fmstruct)
      CALL cp_fm_struct_release(fmstruct)

      ALLOCATE (ap(nao, nocc), c_occ(nao, nocc), c_virt(nao, nvirt), dmat(nao, nao), &
                fmat(nao, nao), jd(nao, nao), jr(nao, nao), p(nao, nocc), phi(nao, nocc), &
                r(nao, nocc), s(nao, nao), z(nao, nocc))
      ALLOCATE (ex_env%bse_w_ao(nao, nao, npair))
      CALL cp_fm_get_submatrix(gs_mos(1)%mos_occ, c_occ)
      CALL cp_fm_get_submatrix(gs_mos(1)%mos_virt, c_virt)
      CALL copy_dbcsr_to_fm(matrix_ks(1)%matrix, fm_work)
      CALL cp_fm_get_submatrix(fm_work, fmat)
      CALL copy_dbcsr_to_fm(matrix_s(1)%matrix, fm_work)
      CALL cp_fm_get_submatrix(fm_work, s)

      ip = 0
      itmax = 0
      DO i = 1, nocc
         DO j = i, nocc
            ip = ip + 1
            ! J[D^ij], D^ij = (C_i C_j^T + C_j C_i^T)/2
            DO k = 1, nao
               dmat(:, k) = 0.5_dp*(c_occ(:, i)*c_occ(k, j) + c_occ(:, j)*c_occ(k, i))
            END DO
            CALL bse_coulomb_ao(qs_env, dmat, fm_work, jd)

            r(:, :) = MATMUL(jd, c_occ)
            CALL project(r)
            CALL precondition(r, z)
            phi(:, :) = 0.0_dp
            p(:, :) = z
            rz = SUM(r*z)
            DO iter = 1, max_iter
               IF (MAXVAL(ABS(r)) < eps_cg) EXIT
               ! ap = F p - S p eps + 4 Q^T J[sym(p C^T)] C
               dmat(:, :) = MATMUL(p, TRANSPOSE(c_occ))
               dmat(:, :) = 0.5_dp*(dmat + TRANSPOSE(dmat))
               CALL bse_coulomb_ao(qs_env, dmat, fm_work, jr)
               ap(:, :) = MATMUL(fmat, p) + 4.0_dp*MATMUL(jr, c_occ)
               z(:, :) = MATMUL(s, p)
               DO k = 1, nocc
                  ap(:, k) = ap(:, k) - gs_mos(1)%evals_occ(k)*z(:, k)
               END DO
               CALL project(ap)
               alpha = rz/SUM(p*ap)
               phi(:, :) = phi + alpha*p
               r(:, :) = r - alpha*ap
               CALL precondition(r, z)
               rz_new = SUM(r*z)
               p(:, :) = z + (rz_new/rz)*p
               rz = rz_new
            END DO
            IF (MAXVAL(ABS(r)) >= eps_cg) CPABORT("BSE DO_AO: response equations not converged")
            itmax = MAX(itmax, iter - 1)

            dmat(:, :) = MATMUL(phi, TRANSPOSE(c_occ))
            dmat(:, :) = 0.5_dp*(dmat + TRANSPOSE(dmat))
            CALL bse_coulomb_ao(qs_env, dmat, fm_work, jr)
            ex_env%bse_w_ao(:, :, ip) = jd - 4.0_dp*jr
         END DO
      END DO
      CALL cp_fm_release(fm_work)

      logger => cp_get_default_logger()
      IF (logger%para_env%is_source()) THEN
         iounit = cp_logger_get_default_unit_nr(logger, local=.TRUE.)
         WRITE (iounit, "(T3,A,T71,I10)") "BSE DO_AO| Screened potentials built (GPW)", npair
         WRITE (iounit, "(T3,A,T71,I10)") "BSE DO_AO| Max. conjugate gradient iterations", itmax
      END IF

      CALL timestop(handle)

   CONTAINS

! **************************************************************************************************
!> \brief v <- Q^T v = v - S C C^T v
!> \param v ...
! **************************************************************************************************
      SUBROUTINE project(v)
         REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: v

         REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: cv, sc

         ALLOCATE (cv(nocc, nocc), sc(nao, nocc))
         cv(:, :) = MATMUL(TRANSPOSE(c_occ), v)
         sc(:, :) = MATMUL(s, c_occ)
         v(:, :) = v - MATMUL(sc, cv)

      END SUBROUTINE project

! **************************************************************************************************
!> \brief out = C_v (e_a - e_i)^-1 C_v^T res
!> \param res ...
!> \param out ...
! **************************************************************************************************
      SUBROUTINE precondition(res, out)
         REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: res
         REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: out

         INTEGER                                            :: ia, io
         REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: y

         ALLOCATE (y(nvirt, nocc))
         y(:, :) = MATMUL(TRANSPOSE(c_virt), res)
         DO io = 1, nocc
            DO ia = 1, nvirt
               y(ia, io) = y(ia, io)/(gs_mos(1)%evals_virt(ia) - gs_mos(1)%evals_occ(io))
            END DO
         END DO
         out(:, :) = MATMUL(c_virt, y)

      END SUBROUTINE precondition

   END SUBROUTINE tddfpt_bse_build_w_ao

! **************************************************************************************************
!> \brief GPW Coulomb matrix J_mn = sum_kl (mn|kl) D_kl of a symmetric AO density matrix
!> \param qs_env ...
!> \param dmat ...
!> \param fm_work nao x nao work matrix
!> \param jmat ...
! **************************************************************************************************
   SUBROUTINE bse_coulomb_ao(qs_env, dmat, fm_work, jmat)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: dmat
      TYPE(cp_fm_type), INTENT(INOUT)                    :: fm_work
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: jmat

      REAL(KIND=dp)                                      :: ehartree
      TYPE(dbcsr_p_type)                                 :: hmat, pmat
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s
      TYPE(pw_c1d_gs_type)                               :: rho_gspace, v_gspace
      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(pw_poisson_type), POINTER                     :: poisson_env
      TYPE(pw_pool_type), POINTER                        :: auxbas_pw_pool
      TYPE(pw_r3d_rs_type)                               :: rho_rspace, v_rspace
      TYPE(qs_ks_env_type), POINTER                      :: ks_env

      NULLIFY (auxbas_pw_pool, ks_env, matrix_s, poisson_env, pw_env)
      CALL get_qs_env(qs_env, ks_env=ks_env, matrix_s=matrix_s, pw_env=pw_env)
      CALL pw_env_get(pw_env, auxbas_pw_pool=auxbas_pw_pool, poisson_env=poisson_env)

      ALLOCATE (pmat%matrix, hmat%matrix)
      CALL dbcsr_create(pmat%matrix, template=matrix_s(1)%matrix)
      CALL dbcsr_copy(pmat%matrix, matrix_s(1)%matrix)
      CALL dbcsr_create(hmat%matrix, template=matrix_s(1)%matrix)
      CALL dbcsr_copy(hmat%matrix, matrix_s(1)%matrix)
      CALL dbcsr_set(hmat%matrix, 0.0_dp)
      CALL cp_fm_set_submatrix(fm_work, dmat)
      CALL copy_fm_to_dbcsr(fm_work, pmat%matrix, keep_sparsity=.TRUE.)

      CALL auxbas_pw_pool%create_pw(rho_rspace)
      CALL auxbas_pw_pool%create_pw(rho_gspace)
      CALL auxbas_pw_pool%create_pw(v_gspace)
      CALL auxbas_pw_pool%create_pw(v_rspace)
      CALL calculate_rho_elec(ks_env=ks_env, matrix_p=pmat%matrix, rho=rho_rspace, &
                              rho_gspace=rho_gspace)
      CALL pw_poisson_solve(poisson_env, rho_gspace, ehartree, v_gspace)
      CALL pw_transfer(v_gspace, v_rspace)
      CALL pw_scale(v_rspace, v_rspace%pw_grid%dvol)
      CALL integrate_v_rspace(qs_env=qs_env, v_rspace=v_rspace, pmat=pmat, hmat=hmat, &
                              gapw=.FALSE., calculate_forces=.FALSE.)
      CALL copy_dbcsr_to_fm(hmat%matrix, fm_work)
      CALL cp_fm_get_submatrix(fm_work, jmat)

      CALL auxbas_pw_pool%give_back_pw(rho_rspace)
      CALL auxbas_pw_pool%give_back_pw(rho_gspace)
      CALL auxbas_pw_pool%give_back_pw(v_gspace)
      CALL auxbas_pw_pool%give_back_pw(v_rspace)
      CALL dbcsr_release(pmat%matrix)
      CALL dbcsr_release(hmat%matrix)
      DEALLOCATE (pmat%matrix, hmat%matrix)

   END SUBROUTINE bse_coulomb_ao

! **************************************************************************************************
!> \brief ...
!> \param fmkernel ...
!> \param fm_inter ...
!> \param evects ...
!> \param DX ...
! **************************************************************************************************
   SUBROUTINE contract_with_dx(fmkernel, fm_inter, evects, DX)
      TYPE(cp_fm_type), INTENT(INOUT)                    :: fmkernel
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_inter, evects, DX

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'contract_with_dx'

      INTEGER                                            :: handle, nactive, nao, ncol_block, &
                                                            ncol_local, nrow_block, nrow_local, &
                                                            pp, rr
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices

      CALL timeset(routineN, handle)

      CALL cp_fm_get_info(matrix=evects, nrow_global=nao, ncol_global=nactive)
      NULLIFY (row_indices, col_indices) ! redefine indices
      CALL cp_fm_get_info(matrix=fm_inter, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices, &
                          nrow_block=nrow_block, ncol_block=ncol_block)

      DO pp = 1, nao
         DO rr = 1, nao
            CALL parallel_gemm("T", "T", nao, 1, nao, 1.0_dp, &
                               fm_inter, DX, 1.0_dp, fmkernel, &
                               a_first_row=(pp - 1)*nao + 1, &
                               a_first_col=(rr - 1)*nao + 1, &
                               b_first_row=rr, &
                               c_first_col=pp)
         END DO
      END DO

      CALL timestop(handle)
   END SUBROUTINE contract_with_dx

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param gs_mos ...
!> \param nao ...
!> \param Aoccaotwo ...
!> \param Aaoao ...
!> \param fm_wmo ...
!> \param ltrue ...
! **************************************************************************************************
   SUBROUTINE fulltransform_V(qs_env, gs_mos, nao, Aoccaotwo, Aaoao, fm_wmo, ltrue)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         INTENT(IN)                                      :: gs_mos
      INTEGER                                            :: nao
      TYPE(cp_fm_type), INTENT(INOUT)                    :: Aoccaotwo, Aaoao
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_wmo
      LOGICAL, OPTIONAL                                  :: ltrue

      INTEGER                                            :: aa, ii, ispin, kk, noo, nspins, pp, xx
      INTEGER, DIMENSION(2)                              :: nactive, nvirt
      LOGICAL                                            :: my_ltrue
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_struct_type), POINTER                   :: fmstruct
      TYPE(cp_fm_type)                                   :: Aoccao, Avirtao, CSocc, CSvirt, fms
      TYPE(cp_fm_type), POINTER                          :: bse_w_matrix_MO
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s
      TYPE(excited_energy_type), POINTER                 :: ex_env
      TYPE(mp_para_env_type), POINTER                    :: para_env

      my_ltrue = .FALSE.
      IF (PRESENT(ltrue)) my_ltrue = ltrue
      nspins = SIZE(gs_mos)
      CALL cp_fm_get_info(gs_mos(1)%mos_occ, nrow_global=nao)
      DO ispin = 1, nspins
         CALL cp_fm_get_info(gs_mos(ispin)%mos_occ, ncol_global=nactive(ispin))
         CALL cp_fm_get_info(gs_mos(ispin)%mos_virt, ncol_global=nvirt(ispin))
      END DO

      NULLIFY (ex_env, para_env, blacs_env, matrix_s)
      CALL get_qs_env(qs_env, exstate_env=ex_env, para_env=para_env, blacs_env=blacs_env, &
                      matrix_s=matrix_s)

      CALL cp_fm_struct_create(fmstruct=fmstruct, para_env=para_env, &
                               context=blacs_env, nrow_global=nao, ncol_global=nao)
      CALL cp_fm_create(fms, fmstruct)
      CALL cp_fm_struct_release(fmstruct)
      CALL copy_dbcsr_to_fm(matrix_s(1)%matrix, fms)

      NULLIFY (bse_w_matrix_MO)
      bse_w_matrix_MO => ex_env%bse_w_matrix_MO(1, 1)
      para_env => bse_w_matrix_MO%matrix_struct%para_env

      DO ispin = 1, nspins
         NULLIFY (fmstruct)
         CALL cp_fm_struct_create(fmstruct=fmstruct, para_env=para_env, &
                                  context=blacs_env, nrow_global=nvirt(ispin), ncol_global=nao)
         CALL cp_fm_create(CSvirt, fmstruct)
         CALL cp_fm_struct_release(fmstruct)

         CALL cp_fm_struct_create(fmstruct=fmstruct, para_env=para_env, &
                                  context=blacs_env, nrow_global=nactive(ispin), ncol_global=nao)
         CALL cp_fm_create(CSocc, fmstruct)
         CALL cp_fm_struct_release(fmstruct)

         CALL parallel_gemm('T', 'N', nvirt(ispin), nao, nao, 1.0_dp, gs_mos(ispin)%mos_virt, fms, 0.0_dp, CSvirt)
         CALL parallel_gemm('T', 'N', nactive(ispin), nao, nao, 1.0_dp, gs_mos(ispin)%mos_occ, fms, 0.0_dp, CSocc)

         CALL cp_fm_struct_create(fmstruct=fmstruct, para_env=para_env, &
                                  context=blacs_env, nrow_global=nactive(ispin)*nactive(ispin), &
                                  ncol_global=nvirt(ispin)*nao)
         CALL cp_fm_create(Avirtao, fmstruct, set_zero=.TRUE.)
         CALL cp_fm_struct_release(fmstruct)

         CALL cp_fm_struct_create(fmstruct=fmstruct, para_env=para_env, &
                                  context=blacs_env, nrow_global=nactive(ispin)*nao, &
                                  ncol_global=nao*nao)
         CALL cp_fm_create(Aoccao, fmstruct, set_zero=.TRUE.)
         CALL cp_fm_struct_release(fmstruct)

         CALL cp_fm_set_all(Aoccaotwo, 0.0_dp)

         noo = nactive(ispin)**2
         DO aa = 1, nvirt(ispin)
            IF (ltrue) THEN
               CALL parallel_gemm("N", "N", noo, nao, nvirt(ispin), 1.0_dp, &
                                  fm_wmo, CSvirt, 0.0_dp, Avirtao, &
                                  a_first_col=(aa - 1)*nvirt(ispin) + 1, &
                                  c_first_col=(aa - 1)*nao + 1)
            ELSE
               CALL parallel_gemm("N", "N", noo, nao, nvirt(ispin), 1.0_dp, &
                                  bse_w_matrix_MO, CSvirt, 0.0_dp, Avirtao, &
                                  a_first_col=(aa - 1)*nvirt(ispin) + 1, &
                                  c_first_col=(aa - 1)*nao + 1)
            END IF
         END DO

         DO xx = 1, nao
            DO kk = 1, nvirt(ispin)
               CALL parallel_gemm("N", "N", noo, nao, 1, 1.0_dp, &
                                  Avirtao, CSvirt, 1.0_dp, Aaoao, &
                                  a_first_col=(kk - 1)*nao + xx, &
                                  b_first_row=kk, &
                                  c_first_col=(xx - 1)*nao + 1)
            END DO
         END DO

         DO ii = 1, nactive(ispin)
            CALL parallel_gemm("T", "N", nao, nao*nao, nactive(ispin), 1.0_dp, &
                               CSocc, Aaoao, 0.0_dp, Aoccao, &
                               b_first_row=(ii - 1)*nactive(ispin) + 1, &
                               c_first_row=(ii - 1)*nao + 1)
         END DO
         DO pp = 1, nao
            DO kk = 1, nactive(ispin)
               CALL parallel_gemm("T", "N", nao, nao*nao, 1, 1.0_dp, &
                                  CSocc, Aoccao, 1.0_dp, Aoccaotwo, &
                                  a_first_row=kk, &
                                  b_first_row=(kk - 1)*nao + pp, &
                                  c_first_row=(pp - 1)*nao + 1)
            END DO
         END DO
         CALL cp_fm_release(Avirtao)
         CALL cp_fm_release(Aoccao)
         CALL cp_fm_release(CSvirt)
         CALL cp_fm_release(CSocc)

      END DO
      CALL cp_fm_release(fms)

   END SUBROUTINE fulltransform_V

END MODULE qs_tddfpt2_bse_utils
