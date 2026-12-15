!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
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
                                              cp_fm_trace,&
                                              cp_fm_triangular_multiply
   USE cp_fm_cholesky,                  ONLY: cp_fm_cholesky_decompose
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: &
        cp_fm_copy_general, cp_fm_create, cp_fm_get_element, cp_fm_get_info, cp_fm_get_submatrix, &
        cp_fm_release, cp_fm_set_all, cp_fm_set_element, cp_fm_set_submatrix, cp_fm_to_fm, &
        cp_fm_to_fm_submat, cp_fm_type, cp_fm_vectorssum
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_get_default_unit_nr,&
                                              cp_logger_type
   USE exstates_types,                  ONLY: excited_energy_type
   USE input_constants,                 ONLY: bse_ao_cg,&
                                              bse_ao_ri,&
                                              bse_ao_ri_cholesky,&
                                              bse_denominator_gw,&
                                              tddfpt_kernel_stda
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

   PUBLIC:: tddfpt_apply_bse, tddfpt_apply_bse_explicit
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
         IF (nmo < occ + virt) THEN
            CPABORT("GW energies are missing for some orbitals: remove the &BSE energy cutoffs")
         END IF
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
      TYPE(cp_fm_type)                                   :: DX, rhomu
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
         IF (ANY(dft_control%tddfpt2_control%bse_control%ao_method == &
                 [bse_ao_ri, bse_ao_ri_cholesky])) THEN
            CALL tddfpt_apply_bse_ri(Aop_evects, evects, gs_mos, qs_env)
         ELSE
            CALL tddfpt_apply_bse_ao(Aop_evects, evects, gs_mos, qs_env)
         END IF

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
      LOGICAL                                            :: do_sbse, use_gw
      REAL(KIND=dp)                                      :: eigen_diff
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: so, sv
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_struct_type), POINTER                   :: fmstruct, st_chk
      TYPE(cp_fm_type)                                   :: fm_epsilon, fm_mocoeffs, fm_oo, fm_sco, &
                                                            fm_scv, fm_Vhalf, fm_vijia, fm_vv, &
                                                            fm_Wmo, fm_Wmocut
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

      ! energies of the screening denominators
      use_gw = dft_control%tddfpt2_control%bse_control%denominator == bse_denominator_gw
      IF (use_gw) THEN
         IF (.NOT. ALLOCATED(ex_env%gw_eigen)) CPABORT("BSE: GW energies are missing")
         IF (SIZE(ex_env%gw_eigen) < nactive(1) + nvirt(1)) THEN
            CPABORT("BSE: GW energies are missing for some orbitals")
         END IF
      END IF

      DO ii = 1, nrow_local
         DO jj = 1, ncol_local
            i_row_global = row_indices(ii)
            j_col_global = col_indices(jj)
            IF (i_row_global == j_col_global) THEN
               ll = (i_row_global - 1)/nvirt(1) + 1
               kk = MOD(i_row_global - 1, nvirt(1)) + 1
               IF (use_gw) THEN
                  eigen_diff = ex_env%gw_eigen(nactive(1) + kk) - ex_env%gw_eigen(ll)
               ELSE
                  eigen_diff = gs_mos(1)%evals_virt(kk) - gs_mos(1)%evals_occ(ll)
               END IF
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
      CALL fulltransform_V(qs_env, gs_mos, nao, work_matrices%screenedex, fm_Vhalf, fm_wmo)
      CALL cp_fm_release(fm_wmo)
      CALL cp_fm_release(fm_Vhalf)

      CALL timestop(handle)
   END SUBROUTINE get_screenedex

! **************************************************************************************************
!> \brief Screened exchange of BSE/TDA with AO three-center RI factors,
!>        sig_mi = sum_P sum_jn B^P_mn x_nj Wbar^P_ji,  Wbar^P_ij = sum_Q [1+Q(0)]^-1_PQ B^Q_ij,
!>        (A x) <- (A x) - Q^T sig,  Q^T = 1 - S C C^T. No virtual orbitals and no B_ab are used here
!> \param Aop_evects ...
!> \param evects ...
!> \param gs_mos ...
!> \param qs_env ...
!> \note  work per trial vector N_RI nao^2 nocc, memory N_RI nao^2 distributed over the integral groups.
!>        With AO_METHOD RI_CHOLESKY, Wbar is built here by tddfpt_bse_ri_screening
! **************************************************************************************************
   SUBROUTINE tddfpt_apply_bse_ri(Aop_evects, evects, gs_mos, qs_env)

      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(INOUT)   :: Aop_evects
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(IN)      :: evects
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         INTENT(IN)                                      :: gs_mos
      TYPE(qs_environment_type), POINTER                 :: qs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'tddfpt_apply_bse_ri'

      INTEGER                                            :: handle, i, ip, ivect, nao, nocc, noo, &
                                                            nri, nvect
      LOGICAL                                            :: own_w
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: bx, mo_gw, rot, wbar, wp, x
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: sig
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_struct_type), POINTER                   :: fmstruct
      TYPE(cp_fm_type)                                   :: fm_cc, fm_mo, fm_rot, fm_s, fm_sc, fm_sig
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(excited_energy_type), POINTER                 :: ex_env
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      NULLIFY (blacs_env, dft_control, ex_env, fmstruct, matrix_s, para_env)
      CALL get_qs_env(qs_env, blacs_env=blacs_env, dft_control=dft_control, exstate_env=ex_env, &
                      matrix_s=matrix_s, para_env=para_env)
      IF (dft_control%nspins /= 1) CPABORT("BSE AO_METHOD RI: closed shell only")
      own_w = dft_control%tddfpt2_control%bse_control%ao_method == bse_ao_ri_cholesky
      IF (.NOT. own_w .AND. &
          dft_control%tddfpt2_control%bse_control%denominator == bse_denominator_gw) THEN
         CPABORT("BSE AO_METHOD RI: W0 of the GW step uses KS energies, use DENOMINATOR KS")
      END IF
      IF (.NOT. (ALLOCATED(ex_env%bse_ri_fm) .AND. ALLOCATED(ex_env%bse_ri_ao))) THEN
         CPABORT("BSE AO_METHOD RI needs the &BSE section in DFT%XC%WF_CORRELATION%RI_RPA%GW")
      END IF
      IF (ex_env%bse_ri_fm(1)%matrix_struct%para_env%num_pe /= para_env%num_pe) THEN
         CPABORT("BSE AO_METHOD RI: set RI_RPA%NUM_INTEG_GROUPS 1")
      END IF
      CALL cp_fm_get_info(gs_mos(1)%mos_occ, nrow_global=nao, ncol_global=nocc)
      IF (gs_mos(1)%nmo_active /= nocc) CPABORT("BSE DO_AO: no occupied orbital window")
      CALL cp_fm_get_info(ex_env%bse_ri_fm(1), nrow_global=nri, ncol_global=noo)
      IF (noo /= nocc*nocc) CPABORT("BSE AO_METHOD RI: all occupied orbitals are needed")
      CPASSERT(SIZE(ex_env%bse_ri_ao, 1) == nao)
      nvect = SIZE(evects, 2)

      ! Wbar, replicated: column (i-1)*nocc+j, symmetric in i and j
      CALL cp_fm_struct_create(fmstruct, context=blacs_env, para_env=para_env, &
                               nrow_global=nao, ncol_global=nao)
      CALL cp_fm_create(fm_s, fmstruct)
      CALL cp_fm_struct_release(fmstruct)
      CALL copy_dbcsr_to_fm(matrix_s(1)%matrix, fm_s)
      CALL cp_fm_create(fm_sc, gs_mos(1)%mos_occ%matrix_struct)
      CALL parallel_gemm("N", "N", nao, nocc, nao, 1.0_dp, fm_s, gs_mos(1)%mos_occ, 0.0_dp, fm_sc)
      CALL cp_fm_struct_create(fmstruct, context=blacs_env, para_env=para_env, &
                               nrow_global=nocc, ncol_global=nocc)
      CALL cp_fm_create(fm_rot, fmstruct)
      CALL cp_fm_create(fm_cc, fmstruct)
      CALL cp_fm_struct_release(fmstruct)
      ALLOCATE (rot(nocc, nocc), wbar(nri, noo))
      IF (own_w) THEN
         ! own screening, directly in the occupied orbitals of TDDFPT
         IF (.NOT. ALLOCATED(ex_env%bse_ri_wbar)) THEN
            CALL tddfpt_bse_ri_screening(qs_env, gs_mos, ex_env, fm_s, fm_sc, nri)
         END IF
         wbar(:, :) = ex_env%bse_ri_wbar
         rot(:, :) = 0.0_dp
         DO i = 1, nocc
            rot(i, i) = 1.0_dp
         END DO
      ELSE
         ! gather by global indices; the layout of the GW step's matrices does not matter
         CALL cp_fm_get_submatrix(ex_env%bse_ri_fm(1), wbar)

         ! rotation between the occupied orbitals of TDDFPT and of the GW step (signs, degeneracies)
         CALL cp_fm_struct_create(fmstruct, context=blacs_env, para_env=para_env, &
                                  nrow_global=nao, ncol_global=nocc)
         CALL cp_fm_create(fm_mo, fmstruct)
         CALL cp_fm_struct_release(fmstruct)
         ALLOCATE (mo_gw(nao, nocc))
         CALL cp_fm_get_submatrix(ex_env%bse_ri_fm(2), mo_gw, 1, 1, nao, nocc)
         CALL cp_fm_set_submatrix(fm_mo, mo_gw)
         DEALLOCATE (mo_gw)
         CALL parallel_gemm("T", "N", nocc, nocc, nao, 1.0_dp, fm_sc, fm_mo, 0.0_dp, fm_rot)
         CALL cp_fm_get_submatrix(fm_rot, rot)
         CALL cp_fm_release(fm_mo)
      END IF

      ! all trial vectors at once, occupied index in the orbitals of the GW step
      ALLOCATE (bx(nao, nocc*nvect), sig(nao, nocc, nvect), wp(nocc, nocc), x(nao, nocc*nvect))
      DO ivect = 1, nvect
         CALL cp_fm_get_submatrix(evects(1, ivect), sig(:, :, 1))
         x(:, (ivect - 1)*nocc + 1:ivect*nocc) = MATMUL(sig(:, :, 1), rot)
      END DO
      sig(:, :, :) = 0.0_dp

      ! the factors are local arrays, so these products are BLAS calls; the ranks share the P sum
      DO ip = 1, SIZE(ex_env%bse_ri_ao, 3)
         CALL dgemm("N", "N", nao, nocc*nvect, nao, 1.0_dp, ex_env%bse_ri_ao(1, 1, ip), nao, &
                    x(1, 1), nao, 0.0_dp, bx(1, 1), nao)
         wp(:, :) = RESHAPE(wbar(ex_env%bse_ri_first + ip - 1, :), [nocc, nocc])
         DO ivect = 1, nvect
            CALL dgemm("N", "N", nao, nocc, nocc, 1.0_dp, bx(1, (ivect - 1)*nocc + 1), nao, &
                       wp(1, 1), nocc, 1.0_dp, sig(1, 1, ivect), nao)
         END DO
      END DO
      CALL para_env%sum(sig)

      ! (A x) <- (A x) - sig' + S C (C^T sig'), sig' rotated back to the TDDFPT orbitals
      CALL cp_fm_create(fm_sig, gs_mos(1)%mos_occ%matrix_struct)
      DO ivect = 1, nvect
         x(:, 1:nocc) = MATMUL(sig(:, :, ivect), TRANSPOSE(rot))
         CALL cp_fm_set_submatrix(fm_sig, x(:, 1:nocc))
         CALL cp_fm_scale_and_add(1.0_dp, Aop_evects(1, ivect), -1.0_dp, fm_sig)
         CALL parallel_gemm("T", "N", nocc, nocc, nao, 1.0_dp, gs_mos(1)%mos_occ, fm_sig, 0.0_dp, fm_cc)
         CALL parallel_gemm("N", "N", nao, nocc, nocc, 1.0_dp, fm_sc, fm_cc, 1.0_dp, Aop_evects(1, ivect))
      END DO
      DEALLOCATE (bx, rot, sig, wbar, wp, x)

      CALL cp_fm_release(fm_cc)
      CALL cp_fm_release(fm_rot)
      CALL cp_fm_release(fm_s)
      CALL cp_fm_release(fm_sc)
      CALL cp_fm_release(fm_sig)

      CALL timestop(handle)

   END SUBROUTINE tddfpt_apply_bse_ri

! **************************************************************************************************
!> \brief Static screening of AO_METHOD RI_CHOLESKY, Wbar^P_ij = sum_Q [1+Q(0)]^-1_PQ B^Q_ij,
!>        Q_PQ(0) = 4 sum_i b^P_i^T K_i^-1 b^Q_i,  b^P_i = (1 - S C C^T) B^P C_i,  K_i = F - e_i S,
!>        F = sum_a S C_a e_a C_a^T S. Virtual orbitals enter F only
!> \param qs_env ...
!> \param gs_mos ...
!> \param ex_env holds the factors B^P_mn, receives bse_ri_wbar
!> \param fm_s overlap matrix
!> \param fm_sc S C_occ
!> \param nri number of RI functions
!> \note  work nocc (nao^3/3 + N_RI nao^2 + N_RI^2 nao). Energies are KS or GW (DENOMINATOR)
! **************************************************************************************************
   SUBROUTINE tddfpt_bse_ri_screening(qs_env, gs_mos, ex_env, fm_s, fm_sc, nri)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         INTENT(IN)                                      :: gs_mos
      TYPE(excited_energy_type), POINTER                 :: ex_env
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_s, fm_sc
      INTEGER, INTENT(IN)                                :: nri

      CHARACTER(LEN=*), PARAMETER :: routineN = 'tddfpt_bse_ri_screening'

      INTEGER                                            :: handle, i, info, iounit, ip, iq, nao, &
                                                            nlocal, nocc, noo, nvirt
      REAL(KIND=dp)                                      :: mu
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: ev_occ, ev_virt
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: b_i, b_ij, c_occ, cbc
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: bc
      TYPE(cp_fm_struct_type), POINTER                   :: fmstruct
      TYPE(cp_fm_type)                                   :: fm_b, fm_bij, fm_cb, fm_f, fm_k, fm_q, &
                                                            fm_scv, fm_scve
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      NULLIFY (dft_control, fmstruct, para_env)
      CALL get_qs_env(qs_env, dft_control=dft_control, para_env=para_env)
      CALL cp_fm_get_info(gs_mos(1)%mos_occ, nrow_global=nao, ncol_global=nocc)
      noo = nocc*nocc
      nlocal = SIZE(ex_env%bse_ri_ao, 3)

      ! energies of F and K_i
      IF (.NOT. ASSOCIATED(gs_mos(1)%mos_virt)) CPABORT("BSE RI_CHOLESKY: set TDDFPT NLUMO -1")
      CALL cp_fm_get_info(gs_mos(1)%mos_virt, ncol_global=nvirt)
      IF (nvirt /= nao - nocc) THEN
         CPABORT("BSE RI_CHOLESKY: all virtual orbitals are needed (NLUMO -1)")
      END IF
      ALLOCATE (ev_occ(nocc), ev_virt(nvirt))
      IF (dft_control%tddfpt2_control%bse_control%denominator == bse_denominator_gw) THEN
         IF (.NOT. ALLOCATED(ex_env%gw_eigen)) CPABORT("BSE DO_AO: GW energies are missing")
         IF (SIZE(ex_env%gw_eigen) < nao) CPABORT("BSE DO_AO: GW energies are missing")
         ev_occ(:) = ex_env%gw_eigen(1:nocc)
         ev_virt(:) = ex_env%gw_eigen(nocc + 1:nao)
      ELSE
         ev_occ(:) = gs_mos(1)%evals_occ(1:nocc)
         ev_virt(:) = gs_mos(1)%evals_virt(1:nvirt)
      END IF
      IF (MAXVAL(ev_occ) >= MINVAL(ev_virt)) CPABORT("BSE RI_CHOLESKY: needs a gap")
      ! K_i is positive definite for e_i < 0; otherwise the energy zero is moved into the gap
      mu = 0.0_dp
      IF (MAXVAL(ev_occ) >= 0.0_dp) mu = 0.5_dp*(MAXVAL(ev_occ) + MINVAL(ev_virt))
      ev_occ(:) = ev_occ(:) - mu
      ev_virt(:) = ev_virt(:) - mu

      CALL cp_fm_create(fm_f, fm_s%matrix_struct)
      CALL cp_fm_create(fm_k, fm_s%matrix_struct)

      ! F = sum_a S C_a e_a C_a^T S, the only use of the virtual orbitals
      CALL cp_fm_create(fm_scv, gs_mos(1)%mos_virt%matrix_struct)
      CALL cp_fm_create(fm_scve, gs_mos(1)%mos_virt%matrix_struct)
      CALL parallel_gemm("N", "N", nao, nvirt, nao, 1.0_dp, fm_s, gs_mos(1)%mos_virt, 0.0_dp, fm_scv)
      CALL cp_fm_to_fm(fm_scv, fm_scve)
      CALL cp_fm_column_scale(fm_scve, ev_virt)
      CALL parallel_gemm("N", "T", nao, nao, nvirt, 1.0_dp, fm_scve, fm_scv, 0.0_dp, fm_f)
      CALL cp_fm_release(fm_scv)
      CALL cp_fm_release(fm_scve)

      ! B^P C for the local RI functions (local arrays, BLAS), and B^P_ij = C^T B^P C
      ALLOCATE (c_occ(nao, nocc), bc(nao, nocc, nlocal), cbc(nocc, nocc), b_ij(nri, noo), &
                b_i(nao, nri))
      CALL cp_fm_get_submatrix(gs_mos(1)%mos_occ, c_occ)
      b_ij(:, :) = 0.0_dp
      DO ip = 1, nlocal
         iq = ex_env%bse_ri_first + ip - 1
         CALL dgemm("N", "N", nao, nocc, nao, 1.0_dp, ex_env%bse_ri_ao(1, 1, ip), nao, &
                    c_occ(1, 1), nao, 0.0_dp, bc(1, 1, ip), nao)
         CALL dgemm("T", "N", nocc, nocc, nao, 1.0_dp, c_occ(1, 1), nao, &
                    bc(1, 1, ip), nao, 0.0_dp, cbc(1, 1), nocc)
         b_ij(iq, :) = RESHAPE(cbc, [noo])
      END DO
      CALL para_env%sum(b_ij)

      CALL cp_fm_struct_create(fmstruct, context=fm_s%matrix_struct%context, para_env=para_env, &
                               nrow_global=nao, ncol_global=nri)
      CALL cp_fm_create(fm_b, fmstruct)
      CALL cp_fm_struct_release(fmstruct)
      CALL cp_fm_struct_create(fmstruct, context=fm_s%matrix_struct%context, para_env=para_env, &
                               nrow_global=nocc, ncol_global=nri)
      CALL cp_fm_create(fm_cb, fmstruct)
      CALL cp_fm_struct_release(fmstruct)
      CALL cp_fm_struct_create(fmstruct, context=fm_s%matrix_struct%context, para_env=para_env, &
                               nrow_global=nri, ncol_global=nri)
      CALL cp_fm_create(fm_q, fmstruct)
      CALL cp_fm_struct_release(fmstruct)

      ! 1 + Q(0), one occupied orbital at a time
      CALL cp_fm_set_all(fm_q, 0.0_dp, 1.0_dp)
      DO i = 1, nocc
         b_i(:, :) = 0.0_dp
         DO ip = 1, nlocal
            b_i(:, ex_env%bse_ri_first + ip - 1) = bc(:, i, ip)
         END DO
         CALL para_env%sum(b_i)
         CALL cp_fm_set_submatrix(fm_b, b_i)
         ! b = (1 - S C C^T) B C_i
         CALL parallel_gemm("T", "N", nocc, nri, nao, 1.0_dp, gs_mos(1)%mos_occ, fm_b, 0.0_dp, fm_cb)
         CALL parallel_gemm("N", "N", nao, nri, nocc, -1.0_dp, fm_sc, fm_cb, 1.0_dp, fm_b)
         ! K_i = F - e_i S = U^T U,  b <- U^-T b,  Q <- Q + 4 b^T b
         CALL cp_fm_to_fm(fm_f, fm_k)
         CALL cp_fm_scale_and_add(1.0_dp, fm_k, -ev_occ(i), fm_s)
         CALL cp_fm_cholesky_decompose(fm_k, info_out=info)
         IF (info /= 0) CPABORT("BSE RI_CHOLESKY: F - e_i S is not positive definite")
         CALL cp_fm_triangular_multiply(fm_k, fm_b, side="L", transpose_tr=.TRUE., invert_tr=.TRUE., &
                                        uplo_tr="U")
         CALL parallel_gemm("T", "N", nri, nri, nao, 4.0_dp, fm_b, fm_b, 1.0_dp, fm_q)
      END DO

      ! Wbar = (1+Q)^-1 B_ij by Cholesky factorization and two triangular solves
      CALL cp_fm_struct_create(fmstruct, context=fm_s%matrix_struct%context, para_env=para_env, &
                               nrow_global=nri, ncol_global=noo)
      CALL cp_fm_create(fm_bij, fmstruct)
      CALL cp_fm_struct_release(fmstruct)
      CALL cp_fm_set_submatrix(fm_bij, b_ij)
      CALL cp_fm_cholesky_decompose(fm_q, info_out=info)
      IF (info /= 0) CPABORT("BSE RI_CHOLESKY: 1 + Q(0) is not positive definite")
      CALL cp_fm_triangular_multiply(fm_q, fm_bij, side="L", transpose_tr=.TRUE., invert_tr=.TRUE., &
                                     uplo_tr="U")
      CALL cp_fm_triangular_multiply(fm_q, fm_bij, side="L", transpose_tr=.FALSE., invert_tr=.TRUE., &
                                     uplo_tr="U")
      ALLOCATE (ex_env%bse_ri_wbar(nri, noo))
      CALL cp_fm_get_submatrix(fm_bij, ex_env%bse_ri_wbar)

      logger => cp_get_default_logger()
      IF (logger%para_env%is_source()) THEN
         iounit = cp_logger_get_default_unit_nr(logger, local=.TRUE.)
         WRITE (iounit, "(T3,A,T71,I10)") "BSE DO_AO| Cholesky factorizations of F - e_i S", nocc
         WRITE (iounit, "(T3,A,T71,I10)") "BSE DO_AO| RI functions in Q(0)", nri
      END IF

      CALL cp_fm_release(fm_b)
      CALL cp_fm_release(fm_bij)
      CALL cp_fm_release(fm_cb)
      CALL cp_fm_release(fm_f)
      CALL cp_fm_release(fm_k)
      CALL cp_fm_release(fm_q)

      CALL timestop(handle)

   END SUBROUTINE tddfpt_bse_ri_screening

! **************************************************************************************************
!> \brief Screened exchange of BSE/TDA in the AO basis, (A X)_i <- (A X)_i - Q^T sum_j W^ij X_j,
!>        W^ij depends only on the ground state and is stored for the following Davidson steps
!> \param Aop_evects ...
!> \param evects ...
!> \param gs_mos ...
!> \param qs_env ...
!> \note  replicated (nao x nao x npair) storage: small molecules only
! **************************************************************************************************
   SUBROUTINE tddfpt_apply_bse_ao(Aop_evects, evects, gs_mos, qs_env)

      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(INOUT)   :: Aop_evects
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(IN)      :: evects
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         INTENT(IN)                                      :: gs_mos
      TYPE(qs_environment_type), POINTER                 :: qs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'tddfpt_apply_bse_ao'

      INTEGER                                            :: handle, i, ip, ivect, j, nao, nocc
      TYPE(cp_fm_struct_type), POINTER                   :: fmstruct
      TYPE(cp_fm_type)                                   :: fm_cw, fm_sc, fm_w, fm_wx
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(excited_energy_type), POINTER                 :: ex_env

      CALL timeset(routineN, handle)

      NULLIFY (dft_control, ex_env, matrix_s, fmstruct)
      CALL get_qs_env(qs_env, dft_control=dft_control, exstate_env=ex_env, matrix_s=matrix_s)
      IF (dft_control%nspins /= 1) CPABORT("BSE DO_AO: closed shell only")
      IF (dft_control%qs_control%gapw .OR. dft_control%qs_control%gapw_xc) THEN
         CPABORT("BSE DO_AO: GPW only")
      END IF

      CALL cp_fm_get_info(gs_mos(1)%mos_occ, nrow_global=nao, ncol_global=nocc)
      IF (gs_mos(1)%nmo_active /= nocc) CPABORT("BSE DO_AO: no occupied orbital window")

      IF (.NOT. ALLOCATED(ex_env%bse_w_ao)) THEN
         IF (dft_control%tddfpt2_control%bse_control%ao_method == bse_ao_cg) THEN
            CALL tddfpt_bse_build_w_cg(qs_env, gs_mos, ex_env)
         ELSE
            CALL tddfpt_bse_build_w_chol(qs_env, gs_mos, ex_env)
         END IF
      END IF

      CALL cp_fm_struct_create(fmstruct, context=gs_mos(1)%mos_occ%matrix_struct%context, &
                               para_env=gs_mos(1)%mos_occ%matrix_struct%para_env, &
                               nrow_global=nao, ncol_global=nao)
      CALL cp_fm_create(fm_w, fmstruct)
      CALL cp_fm_struct_release(fmstruct)
      CALL cp_fm_struct_create(fmstruct, context=gs_mos(1)%mos_occ%matrix_struct%context, &
                               para_env=gs_mos(1)%mos_occ%matrix_struct%para_env, &
                               nrow_global=nocc, ncol_global=nocc)
      CALL cp_fm_create(fm_cw, fmstruct)
      CALL cp_fm_struct_release(fmstruct)
      CALL cp_fm_create(fm_sc, gs_mos(1)%mos_occ%matrix_struct)
      CALL cp_fm_create(fm_wx, gs_mos(1)%mos_occ%matrix_struct)
      CALL cp_dbcsr_sm_fm_multiply(matrix_s(1)%matrix, gs_mos(1)%mos_occ, fm_sc, nocc)

      DO ivect = 1, SIZE(evects, 2)
         CALL cp_fm_set_all(fm_wx, 0.0_dp)
         ip = 0
         DO i = 1, nocc
            DO j = i, nocc
               ip = ip + 1
               CALL cp_fm_set_submatrix(fm_w, ex_env%bse_w_ao(:, :, ip))
               CALL parallel_gemm("N", "N", nao, 1, nao, 1.0_dp, fm_w, evects(1, ivect), &
                                  1.0_dp, fm_wx, b_first_col=j, c_first_col=i)
               IF (i /= j) THEN
                  CALL parallel_gemm("N", "N", nao, 1, nao, 1.0_dp, fm_w, evects(1, ivect), &
                                     1.0_dp, fm_wx, b_first_col=i, c_first_col=j)
               END IF
            END DO
         END DO
         ! Q^T = 1 - S C C^T
         CALL parallel_gemm("T", "N", nocc, nocc, nao, 1.0_dp, gs_mos(1)%mos_occ, fm_wx, 0.0_dp, fm_cw)
         CALL parallel_gemm("N", "N", nao, nocc, nocc, -1.0_dp, fm_sc, fm_cw, 1.0_dp, fm_wx)
         CALL cp_fm_scale_and_add(1.0_dp, Aop_evects(1, ivect), -1.0_dp, fm_wx)
      END DO

      CALL cp_fm_release(fm_cw)
      CALL cp_fm_release(fm_sc)
      CALL cp_fm_release(fm_w)
      CALL cp_fm_release(fm_wx)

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
   SUBROUTINE tddfpt_bse_build_w_cg(qs_env, gs_mos, ex_env)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         INTENT(IN)                                      :: gs_mos
      TYPE(excited_energy_type), POINTER                 :: ex_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'tddfpt_bse_build_w_cg'
      INTEGER, PARAMETER                                 :: max_iter = 100
      REAL(KIND=dp), PARAMETER                           :: eps_cg = 1.0E-8_dp

      INTEGER                                            :: handle, i, iounit, ip, iter, itmax, j, &
                                                            nao, nocc, npair, nvirt
      REAL(KIND=dp)                                      :: alpha, pap, rr, rz, rz_new
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: dmat, jmat
      TYPE(cp_fm_struct_type), POINTER                   :: fmstruct
      TYPE(cp_fm_type)                                   :: fm_ap, fm_cc, fm_d, fm_f, fm_j, fm_jd, &
                                                            fm_p, fm_phi, fm_r, fm_s, fm_sc, &
                                                            fm_scv, fm_scve, fm_sp, fm_work, fm_y, &
                                                            fm_z
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s
      TYPE(dft_control_type), POINTER                    :: dft_control

      CALL timeset(routineN, handle)

      NULLIFY (dft_control, fmstruct, matrix_s)
      CALL get_qs_env(qs_env, dft_control=dft_control, matrix_s=matrix_s)
      IF (dft_control%tddfpt2_control%bse_control%denominator == bse_denominator_gw) THEN
         CPABORT("BSE AO_METHOD CG: DENOMINATOR GW is not available")
      END IF
      CALL cp_fm_get_info(gs_mos(1)%mos_occ, nrow_global=nao, ncol_global=nocc)
      nvirt = SIZE(gs_mos(1)%evals_virt)
      IF (nvirt /= nao - nocc) CPABORT("BSE AO_METHOD CG: all virtual orbitals are needed")
      npair = nocc*(nocc + 1)/2

      CALL cp_fm_struct_create(fmstruct, context=gs_mos(1)%mos_occ%matrix_struct%context, &
                               para_env=gs_mos(1)%mos_occ%matrix_struct%para_env, &
                               nrow_global=nao, ncol_global=nao)
      CALL cp_fm_create(fm_d, fmstruct)
      CALL cp_fm_create(fm_f, fmstruct)
      CALL cp_fm_create(fm_j, fmstruct)
      CALL cp_fm_create(fm_jd, fmstruct)
      CALL cp_fm_create(fm_s, fmstruct)
      CALL cp_fm_create(fm_work, fmstruct)
      CALL cp_fm_struct_release(fmstruct)
      CALL cp_fm_struct_create(fmstruct, context=gs_mos(1)%mos_occ%matrix_struct%context, &
                               para_env=gs_mos(1)%mos_occ%matrix_struct%para_env, &
                               nrow_global=nocc, ncol_global=nocc)
      CALL cp_fm_create(fm_cc, fmstruct)
      CALL cp_fm_struct_release(fmstruct)
      CALL cp_fm_struct_create(fmstruct, context=gs_mos(1)%mos_occ%matrix_struct%context, &
                               para_env=gs_mos(1)%mos_occ%matrix_struct%para_env, &
                               nrow_global=nvirt, ncol_global=nocc)
      CALL cp_fm_create(fm_y, fmstruct)
      CALL cp_fm_struct_release(fmstruct)
      CALL cp_fm_create(fm_ap, gs_mos(1)%mos_occ%matrix_struct)
      CALL cp_fm_create(fm_p, gs_mos(1)%mos_occ%matrix_struct)
      CALL cp_fm_create(fm_phi, gs_mos(1)%mos_occ%matrix_struct)
      CALL cp_fm_create(fm_r, gs_mos(1)%mos_occ%matrix_struct)
      CALL cp_fm_create(fm_sc, gs_mos(1)%mos_occ%matrix_struct)
      CALL cp_fm_create(fm_sp, gs_mos(1)%mos_occ%matrix_struct)
      CALL cp_fm_create(fm_z, gs_mos(1)%mos_occ%matrix_struct)
      CALL cp_fm_create(fm_scv, gs_mos(1)%mos_virt%matrix_struct)
      CALL cp_fm_create(fm_scve, gs_mos(1)%mos_virt%matrix_struct)

      ALLOCATE (dmat(nao, nao), jmat(nao, nao))
      ALLOCATE (ex_env%bse_w_ao(nao, nao, npair))
      CALL copy_dbcsr_to_fm(matrix_s(1)%matrix, fm_s)
      CALL parallel_gemm("N", "N", nao, nocc, nao, 1.0_dp, fm_s, gs_mos(1)%mos_occ, 0.0_dp, fm_sc)
      ! F_v = sum_a S C_a e_a C_a^T S, the virtual part of F built from the eigenvalues
      CALL parallel_gemm("N", "N", nao, nvirt, nao, 1.0_dp, fm_s, gs_mos(1)%mos_virt, 0.0_dp, fm_scv)
      CALL cp_fm_to_fm(fm_scv, fm_scve)
      CALL cp_fm_column_scale(fm_scve, gs_mos(1)%evals_virt)
      CALL parallel_gemm("N", "T", nao, nao, nvirt, 1.0_dp, fm_scve, fm_scv, 0.0_dp, fm_f)

      ip = 0
      itmax = 0
      DO i = 1, nocc
         DO j = i, nocc
            ip = ip + 1
            ! J[D^ij], D^ij = (C_i C_j^T + C_j C_i^T)/2
            CALL parallel_gemm("N", "T", nao, nao, 1, 0.5_dp, gs_mos(1)%mos_occ, gs_mos(1)%mos_occ, &
                               0.0_dp, fm_d, a_first_col=i, b_first_col=j)
            CALL parallel_gemm("N", "T", nao, nao, 1, 0.5_dp, gs_mos(1)%mos_occ, gs_mos(1)%mos_occ, &
                               1.0_dp, fm_d, a_first_col=j, b_first_col=i)
            CALL coulomb(fm_d, fm_jd)

            CALL parallel_gemm("N", "N", nao, nocc, nao, 1.0_dp, fm_jd, gs_mos(1)%mos_occ, 0.0_dp, fm_r)
            CALL project(fm_r)
            CALL precondition(fm_r, fm_z)
            CALL cp_fm_set_all(fm_phi, 0.0_dp)
            CALL cp_fm_to_fm(fm_z, fm_p)
            CALL cp_fm_trace(fm_r, fm_z, rz)
            CALL cp_fm_trace(fm_r, fm_r, rr)
            DO iter = 1, max_iter
               IF (SQRT(rr) < eps_cg) EXIT
               ! ap = Q^T (F_v p - S p eps + 4 J[sym(p C^T)] C)
               CALL parallel_gemm("N", "T", nao, nao, nocc, 0.5_dp, fm_p, gs_mos(1)%mos_occ, &
                                  0.0_dp, fm_d)
               CALL parallel_gemm("N", "T", nao, nao, nocc, 0.5_dp, gs_mos(1)%mos_occ, fm_p, &
                                  1.0_dp, fm_d)
               CALL coulomb(fm_d, fm_j)
               CALL parallel_gemm("N", "N", nao, nocc, nao, 1.0_dp, fm_f, fm_p, 0.0_dp, fm_ap)
               CALL parallel_gemm("N", "N", nao, nocc, nao, 4.0_dp, fm_j, gs_mos(1)%mos_occ, &
                                  1.0_dp, fm_ap)
               CALL parallel_gemm("N", "N", nao, nocc, nao, 1.0_dp, fm_s, fm_p, 0.0_dp, fm_sp)
               CALL cp_fm_column_scale(fm_sp, gs_mos(1)%evals_occ(1:nocc))
               CALL cp_fm_scale_and_add(1.0_dp, fm_ap, -1.0_dp, fm_sp)
               CALL project(fm_ap)
               CALL cp_fm_trace(fm_p, fm_ap, pap)
               alpha = rz/pap
               CALL cp_fm_scale_and_add(1.0_dp, fm_phi, alpha, fm_p)
               CALL cp_fm_scale_and_add(1.0_dp, fm_r, -alpha, fm_ap)
               CALL precondition(fm_r, fm_z)
               CALL cp_fm_trace(fm_r, fm_z, rz_new)
               CALL cp_fm_trace(fm_r, fm_r, rr)
               CALL cp_fm_scale_and_add(rz_new/rz, fm_p, 1.0_dp, fm_z)
               rz = rz_new
            END DO
            IF (SQRT(rr) >= eps_cg) CPABORT("BSE DO_AO: response equations not converged")
            itmax = MAX(itmax, iter - 1)

            CALL parallel_gemm("N", "T", nao, nao, nocc, 0.5_dp, fm_phi, gs_mos(1)%mos_occ, 0.0_dp, fm_d)
            CALL parallel_gemm("N", "T", nao, nao, nocc, 0.5_dp, gs_mos(1)%mos_occ, fm_phi, 1.0_dp, fm_d)
            CALL coulomb(fm_d, fm_j)
            CALL cp_fm_scale_and_add(1.0_dp, fm_jd, -4.0_dp, fm_j)
            CALL cp_fm_get_submatrix(fm_jd, ex_env%bse_w_ao(:, :, ip))
         END DO
      END DO

      CALL cp_fm_release(fm_ap)
      CALL cp_fm_release(fm_cc)
      CALL cp_fm_release(fm_d)
      CALL cp_fm_release(fm_f)
      CALL cp_fm_release(fm_j)
      CALL cp_fm_release(fm_jd)
      CALL cp_fm_release(fm_p)
      CALL cp_fm_release(fm_phi)
      CALL cp_fm_release(fm_r)
      CALL cp_fm_release(fm_s)
      CALL cp_fm_release(fm_sc)
      CALL cp_fm_release(fm_scv)
      CALL cp_fm_release(fm_scve)
      CALL cp_fm_release(fm_sp)
      CALL cp_fm_release(fm_work)
      CALL cp_fm_release(fm_y)
      CALL cp_fm_release(fm_z)

      logger => cp_get_default_logger()
      IF (logger%para_env%is_source()) THEN
         iounit = cp_logger_get_default_unit_nr(logger, local=.TRUE.)
         WRITE (iounit, "(T3,A,T71,I10)") "BSE DO_AO| Screened potentials built (GPW)", npair
         WRITE (iounit, "(T3,A,T71,I10)") "BSE DO_AO| Max. conjugate gradient iterations", itmax
      END IF

      CALL timestop(handle)

   CONTAINS

! **************************************************************************************************
!> \brief fm_out = J[fm_in] with the GPW Poisson solver
!> \param fm_in symmetric AO matrix
!> \param fm_out ...
! **************************************************************************************************
      SUBROUTINE coulomb(fm_in, fm_out)
         TYPE(cp_fm_type), INTENT(IN)                       :: fm_in
         TYPE(cp_fm_type), INTENT(INOUT)                    :: fm_out

         CALL cp_fm_get_submatrix(fm_in, dmat)
         CALL bse_coulomb_ao(qs_env, dmat, fm_work, jmat)
         CALL cp_fm_set_submatrix(fm_out, jmat)

      END SUBROUTINE coulomb

! **************************************************************************************************
!> \brief v <- Q^T v = v - S C C^T v
!> \param v ...
! **************************************************************************************************
      SUBROUTINE project(v)
         TYPE(cp_fm_type), INTENT(INOUT)                    :: v

         CALL parallel_gemm("T", "N", nocc, nocc, nao, 1.0_dp, gs_mos(1)%mos_occ, v, 0.0_dp, fm_cc)
         CALL parallel_gemm("N", "N", nao, nocc, nocc, -1.0_dp, fm_sc, fm_cc, 1.0_dp, v)

      END SUBROUTINE project

! **************************************************************************************************
!> \brief out = C_v (e_a - e_i)^-1 C_v^T res
!> \param res ...
!> \param out ...
! **************************************************************************************************
      SUBROUTINE precondition(res, out)
         TYPE(cp_fm_type), INTENT(IN)                       :: res
         TYPE(cp_fm_type), INTENT(INOUT)                    :: out

         INTEGER                                            :: ia, io
         REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: y

         CALL parallel_gemm("T", "N", nvirt, nocc, nao, 1.0_dp, gs_mos(1)%mos_virt, res, 0.0_dp, fm_y)
         ALLOCATE (y(nvirt, nocc))
         CALL cp_fm_get_submatrix(fm_y, y)
         DO io = 1, nocc
            DO ia = 1, nvirt
               y(ia, io) = y(ia, io)/(gs_mos(1)%evals_virt(ia) - gs_mos(1)%evals_occ(io))
            END DO
         END DO
         CALL cp_fm_set_submatrix(fm_y, y)
         CALL parallel_gemm("N", "N", nao, nocc, nvirt, 1.0_dp, gs_mos(1)%mos_virt, fm_y, 0.0_dp, out)

      END SUBROUTINE precondition

   END SUBROUTINE tddfpt_bse_build_w_cg

! **************************************************************************************************
!> \brief Static screened interaction W^ij = J[D^ij - 4 rho^ij] of all occupied pairs (closed shell)
!>        by one Cholesky factorization, without iterative solver. With
!>        M_(kappa k, lambda l) = delta_kl (F_v - e_k S)_(kappa,lambda) + 4 [Q^T (.k|.l) Q]_(kappa,lambda),
!>        b^ij_(lambda l) = [Q^T (.l|ij)]_lambda,  Q = 1 - C C^T S,  M x^ij = b^ij,
!>        rho^ij = sym(x^ij C^T). F_v = sum_a (S C_a) e_a (S C_a)^T is built from the unoccupied
!>        energies; with KS energies it equals F - sum_j (S C_j) e_j (S C_j)^T.
!>        M is positive definite if all occupied energies are negative
!> \param qs_env ...
!> \param gs_mos ...
!> \param ex_env receives bse_w_ao
!> \note  M is a dense (nao*nocc)^2 matrix, nao*nocc Coulomb builds are needed
! **************************************************************************************************
   SUBROUTINE tddfpt_bse_build_w_chol(qs_env, gs_mos, ex_env)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         INTENT(IN)                                      :: gs_mos
      TYPE(excited_energy_type), POINTER                 :: ex_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'tddfpt_bse_build_w_chol'

      INTEGER                                            :: handle, i, icol, info, iounit, ip, j, k, &
                                                            l, lam, nao, no, nocc, npair, nvirt
      LOGICAL                                            :: use_gw
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: ev_occ, ev_virt
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: c_occ, cjc, col, dmat, fv, g, jmat, q, &
                                                            row, s
      TYPE(cp_fm_struct_type), POINTER                   :: fmstruct
      TYPE(cp_fm_type)                                   :: fm_cjc, fm_fv, fm_j, fm_jc, fm_m, &
                                                            fm_phi, fm_q, fm_s, fm_sc, fm_sce, &
                                                            fm_scv, fm_scve, fm_v
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_ks, matrix_s
      TYPE(dft_control_type), POINTER                    :: dft_control

      CALL timeset(routineN, handle)

      NULLIFY (dft_control, fmstruct, matrix_ks, matrix_s)
      CALL get_qs_env(qs_env, dft_control=dft_control, matrix_ks=matrix_ks, matrix_s=matrix_s)
      CALL cp_fm_get_info(gs_mos(1)%mos_occ, nrow_global=nao, ncol_global=nocc)
      npair = nocc*(nocc + 1)/2
      no = nao*nocc
      use_gw = dft_control%tddfpt2_control%bse_control%denominator == bse_denominator_gw

      ALLOCATE (ev_occ(nocc))
      IF (use_gw) THEN
         IF (.NOT. ALLOCATED(ex_env%gw_eigen)) CPABORT("BSE DO_AO: GW energies are missing")
         ev_occ(:) = ex_env%gw_eigen(1:nocc)
      ELSE
         ev_occ(:) = gs_mos(1)%evals_occ(1:nocc)
      END IF
      IF (MAXVAL(ev_occ) >= 0.0_dp) THEN
         CPABORT("BSE DO_AO: all occupied orbital energies must be negative")
      END IF

      ALLOCATE (c_occ(nao, nocc), cjc(nocc, nocc), col(no, 1), dmat(nao, nao), fv(nao, nao), &
                g(nao, nocc), jmat(nao, nao), q(nao, nao), row(1, npair), s(nao, nao))
      ALLOCATE (ex_env%bse_w_ao(nao, nao, npair))

      CALL cp_fm_struct_create(fmstruct, context=gs_mos(1)%mos_occ%matrix_struct%context, &
                               para_env=gs_mos(1)%mos_occ%matrix_struct%para_env, &
                               nrow_global=nao, ncol_global=nao)
      CALL cp_fm_create(fm_fv, fmstruct)
      CALL cp_fm_create(fm_j, fmstruct)
      CALL cp_fm_create(fm_q, fmstruct)
      CALL cp_fm_create(fm_s, fmstruct)
      CALL cp_fm_struct_release(fmstruct)
      CALL cp_fm_struct_create(fmstruct, context=gs_mos(1)%mos_occ%matrix_struct%context, &
                               para_env=gs_mos(1)%mos_occ%matrix_struct%para_env, &
                               nrow_global=nocc, ncol_global=nocc)
      CALL cp_fm_create(fm_cjc, fmstruct)
      CALL cp_fm_struct_release(fmstruct)
      CALL cp_fm_create(fm_jc, gs_mos(1)%mos_occ%matrix_struct)
      CALL cp_fm_create(fm_phi, gs_mos(1)%mos_occ%matrix_struct)
      CALL cp_fm_create(fm_sc, gs_mos(1)%mos_occ%matrix_struct)
      CALL cp_fm_create(fm_sce, gs_mos(1)%mos_occ%matrix_struct)

      CALL copy_dbcsr_to_fm(matrix_s(1)%matrix, fm_s)
      CALL cp_fm_get_submatrix(fm_s, s)
      CALL cp_fm_get_submatrix(gs_mos(1)%mos_occ, c_occ)
      CALL parallel_gemm("N", "N", nao, nocc, nao, 1.0_dp, fm_s, gs_mos(1)%mos_occ, 0.0_dp, fm_sc)

      ! F_v
      IF (use_gw) THEN
         CALL cp_fm_get_info(gs_mos(1)%mos_virt, ncol_global=nvirt)
         IF (nvirt /= nao - nocc) CPABORT("BSE DO_AO: GW energies need all virtual orbitals")
         IF (SIZE(ex_env%gw_eigen) < nao) CPABORT("BSE DO_AO: GW energies are missing")
         ALLOCATE (ev_virt(nvirt))
         ev_virt(:) = ex_env%gw_eigen(nocc + 1:nao)
         CALL cp_fm_create(fm_scv, gs_mos(1)%mos_virt%matrix_struct)
         CALL cp_fm_create(fm_scve, gs_mos(1)%mos_virt%matrix_struct)
         CALL parallel_gemm("N", "N", nao, nvirt, nao, 1.0_dp, fm_s, gs_mos(1)%mos_virt, 0.0_dp, fm_scv)
         CALL cp_fm_to_fm(fm_scv, fm_scve)
         CALL cp_fm_column_scale(fm_scve, ev_virt)
         CALL parallel_gemm("N", "T", nao, nao, nvirt, 1.0_dp, fm_scve, fm_scv, 0.0_dp, fm_fv)
         CALL cp_fm_release(fm_scv)
         CALL cp_fm_release(fm_scve)
         DEALLOCATE (ev_virt)
      ELSE
         CALL copy_dbcsr_to_fm(matrix_ks(1)%matrix, fm_fv)
         CALL cp_fm_to_fm(fm_sc, fm_sce)
         CALL cp_fm_column_scale(fm_sce, ev_occ)
         CALL parallel_gemm("N", "T", nao, nao, nocc, -1.0_dp, fm_sce, fm_sc, 1.0_dp, fm_fv)
      END IF
      CALL cp_fm_get_submatrix(fm_fv, fv)

      ! Q = 1 - C (S C)^T
      CALL cp_fm_set_all(fm_q, 0.0_dp, 1.0_dp)
      CALL parallel_gemm("N", "T", nao, nao, nocc, -1.0_dp, gs_mos(1)%mos_occ, fm_sc, 1.0_dp, fm_q)
      CALL cp_fm_get_submatrix(fm_q, q)

      CALL cp_fm_struct_create(fmstruct, context=gs_mos(1)%mos_occ%matrix_struct%context, &
                               para_env=gs_mos(1)%mos_occ%matrix_struct%para_env, &
                               nrow_global=no, ncol_global=no)
      CALL cp_fm_create(fm_m, fmstruct)
      CALL cp_fm_struct_release(fmstruct)
      CALL cp_fm_struct_create(fmstruct, context=gs_mos(1)%mos_occ%matrix_struct%context, &
                               para_env=gs_mos(1)%mos_occ%matrix_struct%para_env, &
                               nrow_global=no, ncol_global=npair)
      CALL cp_fm_create(fm_v, fmstruct)
      CALL cp_fm_struct_release(fmstruct)

      ! one Coulomb build per (lambda, l) gives one column of M and one row of the right-hand sides
      DO l = 1, nocc
         DO lam = 1, nao
            icol = (l - 1)*nao + lam
            DO k = 1, nao
               dmat(:, k) = 0.5_dp*(q(:, lam)*c_occ(k, l) + c_occ(:, l)*q(k, lam))
            END DO
            CALL bse_coulomb_ao(qs_env, dmat, fm_j, jmat)
            CALL cp_fm_set_submatrix(fm_j, jmat)
            CALL parallel_gemm("N", "N", nao, nocc, nao, 1.0_dp, fm_j, gs_mos(1)%mos_occ, 0.0_dp, fm_jc)
            CALL parallel_gemm("T", "N", nocc, nocc, nao, 1.0_dp, gs_mos(1)%mos_occ, fm_jc, 0.0_dp, fm_cjc)
            CALL cp_fm_get_submatrix(fm_cjc, cjc)
            ip = 0
            DO i = 1, nocc
               DO j = i, nocc
                  ip = ip + 1
                  row(1, ip) = cjc(i, j)
               END DO
            END DO
            CALL cp_fm_set_submatrix(fm_v, row, icol, 1, 1, npair)
            ! Q^T J C
            CALL parallel_gemm("N", "N", nao, nocc, nocc, -1.0_dp, fm_sc, fm_cjc, 1.0_dp, fm_jc)
            CALL cp_fm_get_submatrix(fm_jc, g)
            col(:, 1) = 4.0_dp*RESHAPE(g, [no])
            col((l - 1)*nao + 1:l*nao, 1) = col((l - 1)*nao + 1:l*nao, 1) + fv(:, lam) - ev_occ(l)*s(:, lam)
            CALL cp_fm_set_submatrix(fm_m, col, 1, icol, no, 1)
         END DO
      END DO

      ! M = U^T U, then U^T U x = b
      CALL cp_fm_cholesky_decompose(fm_m, info_out=info)
      IF (info /= 0) CPABORT("BSE DO_AO: response matrix not positive definite")
      CALL cp_fm_triangular_multiply(fm_m, fm_v, side="L", transpose_tr=.TRUE., invert_tr=.TRUE., &
                                     uplo_tr="U")
      CALL cp_fm_triangular_multiply(fm_m, fm_v, side="L", transpose_tr=.FALSE., invert_tr=.TRUE., &
                                     uplo_tr="U")

      ip = 0
      DO i = 1, nocc
         DO j = i, nocc
            ip = ip + 1
            CALL cp_fm_get_submatrix(fm_v, col, 1, ip, no, 1)
            g(:, :) = RESHAPE(col(:, 1), [nao, nocc])
            CALL cp_fm_set_submatrix(fm_phi, g)
            CALL parallel_gemm("N", "T", nao, nao, nocc, 1.0_dp, fm_phi, gs_mos(1)%mos_occ, 0.0_dp, fm_j)
            CALL cp_fm_get_submatrix(fm_j, jmat)
            ! D^ij - 4 rho^ij
            DO k = 1, nao
               dmat(:, k) = 0.5_dp*(c_occ(:, i)*c_occ(k, j) + c_occ(:, j)*c_occ(k, i)) &
                            - 2.0_dp*(jmat(:, k) + jmat(k, :))
            END DO
            CALL bse_coulomb_ao(qs_env, dmat, fm_j, jmat)
            ex_env%bse_w_ao(:, :, ip) = jmat
         END DO
      END DO

      logger => cp_get_default_logger()
      IF (logger%para_env%is_source()) THEN
         iounit = cp_logger_get_default_unit_nr(logger, local=.TRUE.)
         WRITE (iounit, "(T3,A,T71,I10)") "BSE DO_AO| Screened potentials built (GPW)", npair
         WRITE (iounit, "(T3,A,T71,I10)") "BSE DO_AO| Dimension of the Cholesky factorization", no
      END IF

      CALL cp_fm_release(fm_cjc)
      CALL cp_fm_release(fm_fv)
      CALL cp_fm_release(fm_j)
      CALL cp_fm_release(fm_jc)
      CALL cp_fm_release(fm_m)
      CALL cp_fm_release(fm_phi)
      CALL cp_fm_release(fm_q)
      CALL cp_fm_release(fm_s)
      CALL cp_fm_release(fm_sc)
      CALL cp_fm_release(fm_sce)
      CALL cp_fm_release(fm_v)

      CALL timestop(handle)

   END SUBROUTINE tddfpt_bse_build_w_chol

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
! **************************************************************************************************
   SUBROUTINE fulltransform_V(qs_env, gs_mos, nao, Aoccaotwo, Aaoao, fm_wmo)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         INTENT(IN)                                      :: gs_mos
      INTEGER                                            :: nao
      TYPE(cp_fm_type), INTENT(INOUT)                    :: Aoccaotwo, Aaoao
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_wmo

      INTEGER                                            :: aa, ii, ispin, kk, noo, nspins, pp, xx
      INTEGER, DIMENSION(2)                              :: nactive, nvirt
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_struct_type), POINTER                   :: fmstruct
      TYPE(cp_fm_type)                                   :: Aoccao, Avirtao, CSocc, CSvirt, fms
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s
      TYPE(excited_energy_type), POINTER                 :: ex_env
      TYPE(mp_para_env_type), POINTER                    :: para_env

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
            CALL parallel_gemm("N", "N", noo, nao, nvirt(ispin), 1.0_dp, &
                               fm_wmo, CSvirt, 0.0_dp, Avirtao, &
                               a_first_col=(aa - 1)*nvirt(ispin) + 1, &
                               c_first_col=(aa - 1)*nao + 1)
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
