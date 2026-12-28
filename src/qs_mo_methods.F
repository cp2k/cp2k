!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief collects routines that perform operations directly related to MOs
!> \note
!>      first version : most routines imported
!> \author Joost VandeVondele (2003-08)
! **************************************************************************************************
MODULE qs_mo_methods
   USE admm_types,                      ONLY: admm_type
   USE admm_utils,                      ONLY: admm_correct_for_eigenvalues,&
                                              admm_uncorrect_for_eigenvalues
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_cfm_basic_linalg,             ONLY: cp_cfm_triangular_multiply,&
                                              cp_cfm_vectorsnorm
   USE cp_cfm_cholesky,                 ONLY: cp_cfm_cholesky_decompose
   USE cp_cfm_types,                    ONLY: cp_cfm_create,&
                                              cp_cfm_release,&
                                              cp_cfm_to_cfm,&
                                              cp_cfm_type,&
                                              cp_fm_to_cfm
   USE cp_control_types,                ONLY: hairy_probes_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_copy,&
                                              dbcsr_get_info,&
                                              dbcsr_init_p,&
                                              dbcsr_multiply,&
                                              dbcsr_p_type,&
                                              dbcsr_release_p,&
                                              dbcsr_type,&
                                              dbcsr_type_no_symmetry
   USE cp_dbcsr_diag,                   ONLY: cp_dbcsr_syevd,&
                                              cp_dbcsr_syevx
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm,&
                                              copy_fm_to_dbcsr,&
                                              cp_dbcsr_m_by_n_from_template,&
                                              cp_dbcsr_sm_fm_multiply
   USE cp_fm_basic_linalg,              ONLY: cp_fm_syrk,&
                                              cp_fm_triangular_multiply
   USE cp_fm_cholesky,                  ONLY: cp_fm_cholesky_decompose
   USE cp_fm_diag,                      ONLY: choose_eigv_solver,&
                                              cp_fm_power,&
                                              cp_fm_syevx
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: &
        cp_fm_create, cp_fm_get_info, cp_fm_get_submatrix, cp_fm_init_random, cp_fm_release, &
        cp_fm_set_all, cp_fm_to_fm, cp_fm_type, cp_fm_vectorsnorm
   USE cp_log_handling,                 ONLY: cp_logger_get_default_io_unit
   USE kinds,                           ONLY: dp
   USE mathconstants,                   ONLY: z_one,&
                                              z_zero
   USE message_passing,                 ONLY: mp_para_env_type
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE physcon,                         ONLY: evolt
   USE qs_mo_occupation,                ONLY: set_mo_occupation
   USE qs_mo_types,                     ONLY: get_mo_set,&
                                              mo_set_type
   USE scf_control_types,               ONLY: scf_control_type
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'qs_mo_methods'
   REAL(KIND=dp), PARAMETER :: empty_mo_norm = 100.0_dp*EPSILON(1.0_dp)

   PUBLIC :: complete_mo_basis
   PUBLIC :: make_basis_simple, make_basis_cholesky, make_basis_sv, make_basis_sm, &
             make_basis_lowdin, calculate_subspace_eigenvalues, calculate_orthonormality, &
             calculate_magnitude, make_mo_eig, rotate_ot_orbitals_to_eigenvectors, &
             calculate_orbital_fock_elements, make_mo_set_canonical

   INTERFACE calculate_subspace_eigenvalues
      MODULE PROCEDURE subspace_eigenvalues_ks_fm
      MODULE PROCEDURE subspace_eigenvalues_ks_dbcsr
   END INTERFACE

   INTERFACE make_basis_sv
      MODULE PROCEDURE make_basis_sv_fm
      MODULE PROCEDURE make_basis_sv_dbcsr
   END INTERFACE

   INTERFACE complete_mo_basis
      MODULE PROCEDURE complete_mo_basis_real
      MODULE PROCEDURE complete_mo_basis_complex
   END INTERFACE

CONTAINS

! **************************************************************************************************
!> \brief Complete and orthonormalize virtual MOs while preserving the occupied columns.
!> \param mo_coeff Orbital coefficients, with possible trailing storage columns.
!> \param nocc Number of occupied columns to preserve.
!> \param nactive Number of orbitals to prepare, including virtual states.
!> \param matrix_s Overlap matrix, or a null pointer for the unit metric.
! **************************************************************************************************
   SUBROUTINE complete_mo_basis_real(mo_coeff, nocc, nactive, matrix_s)
      TYPE(cp_fm_type), INTENT(IN)                       :: mo_coeff
      INTEGER, INTENT(IN)                                :: nocc, nactive
      TYPE(dbcsr_type), POINTER                          :: matrix_s

      CHARACTER(LEN=*), PARAMETER :: routineN = 'complete_mo_basis_real'

      INTEGER                                            :: handle, imo, nao, pass
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: column_norm
      TYPE(cp_fm_struct_type), POINTER                   :: active_struct
      TYPE(cp_fm_type)                                   :: coeff, gram, s_coeff

      CPASSERT(nocc >= 0 .AND. nocc <= nactive)
      CPASSERT(nactive <= mo_coeff%matrix_struct%ncol_global)
      IF (nactive == nocc) RETURN

      CALL timeset(routineN, handle)
      nao = mo_coeff%matrix_struct%nrow_global
      CPASSERT(nactive <= nao)
      NULLIFY (active_struct)
      CALL cp_fm_struct_create(active_struct, template_fmstruct=mo_coeff%matrix_struct, ncol_global=nactive)
      CALL cp_fm_create(coeff, active_struct)
      CALL cp_fm_create(s_coeff, active_struct)
      CALL cp_fm_create(gram, active_struct, nrow=nactive, ncol=nactive)
      CALL cp_fm_to_fm(mo_coeff, coeff, nactive)
      ALLOCATE (column_norm(nactive))
      CALL cp_fm_vectorsnorm(coeff, column_norm)
      IF (ANY(column_norm(nocc + 1:nactive) <= empty_mo_norm)) THEN
         CALL cp_fm_init_random(s_coeff)
         DO imo = nocc + 1, nactive
            IF (column_norm(imo) > empty_mo_norm) CYCLE
            CALL cp_fm_to_fm(s_coeff, coeff, 1, source_start=imo, target_start=imo)
         END DO
      END IF
      DEALLOCATE (column_norm)

      ! Upper-triangular Cholesky orthogonalization preserves the occupied span.
      ! A second pass removes roundoff from the randomly completed complement.
      DO pass = 1, 2
         IF (ASSOCIATED(matrix_s)) THEN
            CALL cp_dbcsr_sm_fm_multiply(matrix_s, coeff, s_coeff, nactive)
         ELSE
            CALL cp_fm_to_fm(coeff, s_coeff)
         END IF
         CALL parallel_gemm('T', 'N', nactive, nactive, nao, 1.0_dp, coeff, s_coeff, 0.0_dp, gram)
         CALL cp_fm_cholesky_decompose(gram)
         CALL cp_fm_triangular_multiply(gram, coeff, side='R', invert_tr=.TRUE.)
      END DO
      CALL cp_fm_to_fm(coeff, mo_coeff, nactive - nocc, source_start=nocc + 1, target_start=nocc + 1)
      CALL cp_fm_release(gram)
      CALL cp_fm_release(s_coeff)
      CALL cp_fm_release(coeff)
      CALL cp_fm_struct_release(active_struct)
      CALL timestop(handle)
   END SUBROUTINE complete_mo_basis_real

! **************************************************************************************************
!> \brief Complete and orthonormalize virtual MOs while preserving the occupied columns.
!> \param mo_coeff Orbital coefficients, with possible trailing storage columns.
!> \param nocc Number of occupied columns to preserve.
!> \param nactive Number of orbitals to prepare, including virtual states.
!> \param matrix_s Overlap matrix.
! **************************************************************************************************
   SUBROUTINE complete_mo_basis_complex(mo_coeff, nocc, nactive, matrix_s)
      TYPE(cp_cfm_type), INTENT(IN)                      :: mo_coeff
      INTEGER, INTENT(IN)                                :: nocc, nactive
      TYPE(cp_cfm_type), INTENT(IN)                      :: matrix_s

      CHARACTER(LEN=*), PARAMETER :: routineN = 'complete_mo_basis_complex'

      INTEGER                                            :: handle, imo, nao, pass
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: column_norm
      TYPE(cp_cfm_type)                                  :: coeff, gram, s_coeff
      TYPE(cp_fm_struct_type), POINTER                   :: active_struct
      TYPE(cp_fm_type)                                   :: random_coeff

      CPASSERT(nocc >= 0 .AND. nocc <= nactive)
      CPASSERT(nactive <= mo_coeff%matrix_struct%ncol_global)
      IF (nactive == nocc) RETURN

      CALL timeset(routineN, handle)
      nao = mo_coeff%matrix_struct%nrow_global
      CPASSERT(nactive <= nao)
      NULLIFY (active_struct)
      CALL cp_fm_struct_create(active_struct, template_fmstruct=mo_coeff%matrix_struct, ncol_global=nactive)
      CALL cp_cfm_create(coeff, active_struct)
      CALL cp_cfm_create(s_coeff, active_struct)
      CALL cp_cfm_create(gram, active_struct, nrow=nactive, ncol=nactive)
      CALL cp_cfm_to_cfm(mo_coeff, coeff, nactive)
      ALLOCATE (column_norm(nactive))
      CALL cp_cfm_vectorsnorm(coeff, column_norm)
      IF (ANY(column_norm(nocc + 1:nactive) <= empty_mo_norm)) THEN
         CALL cp_fm_create(random_coeff, active_struct, set_zero=.TRUE.)
         CALL cp_fm_init_random(random_coeff)
         CALL cp_fm_to_cfm(msourcer=random_coeff, mtarget=s_coeff)
         CALL cp_fm_release(random_coeff)
         DO imo = nocc + 1, nactive
            IF (column_norm(imo) > empty_mo_norm) CYCLE
            CALL cp_cfm_to_cfm(s_coeff, coeff, 1, source_start=imo, target_start=imo)
         END DO
      END IF
      DEALLOCATE (column_norm)

      ! Upper-triangular Cholesky orthogonalization preserves the occupied span.
      ! A second pass removes roundoff from the randomly completed complement.
      DO pass = 1, 2
         CALL parallel_gemm('N', 'N', nao, nactive, nao, z_one, matrix_s, coeff, z_zero, s_coeff)
         CALL parallel_gemm('C', 'N', nactive, nactive, nao, z_one, coeff, s_coeff, z_zero, gram)
         CALL cp_cfm_cholesky_decompose(gram)
         CALL cp_cfm_triangular_multiply(gram, coeff, side='R', invert_tr=.TRUE.)
      END DO
      CALL cp_cfm_to_cfm(coeff, mo_coeff, nactive - nocc, source_start=nocc + 1, target_start=nocc + 1)
      CALL cp_cfm_release(gram)
      CALL cp_cfm_release(s_coeff)
      CALL cp_cfm_release(coeff)
      CALL cp_fm_struct_release(active_struct)
      CALL timestop(handle)
   END SUBROUTINE complete_mo_basis_complex

! **************************************************************************************************
!> \brief returns an S-orthonormal basis v (v^T S v ==1)
!> \param vmatrix ...
!> \param ncol ...
!> \param matrix_s ...
!> \par History
!>      03.2006 created [Joost VandeVondele]
! **************************************************************************************************
   SUBROUTINE make_basis_sm(vmatrix, ncol, matrix_s)
      TYPE(cp_fm_type), INTENT(IN)                       :: vmatrix
      INTEGER, INTENT(IN)                                :: ncol
      TYPE(dbcsr_type), POINTER                          :: matrix_s

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'make_basis_sm'
      REAL(KIND=dp), PARAMETER                           :: rone = 1.0_dp, rzero = 0.0_dp

      INTEGER                                            :: handle, n, ncol_global
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct_tmp
      TYPE(cp_fm_type)                                   :: overlap_vv, svmatrix

      IF (ncol == 0) RETURN

      CALL timeset(routineN, handle)

      CALL cp_fm_get_info(matrix=vmatrix, nrow_global=n, ncol_global=ncol_global)
      IF (ncol > ncol_global) CPABORT("Wrong ncol value")

      CALL cp_fm_create(svmatrix, vmatrix%matrix_struct, "SV", set_zero=.TRUE.)
      CALL cp_dbcsr_sm_fm_multiply(matrix_s, vmatrix, svmatrix, ncol)

      NULLIFY (fm_struct_tmp)
      CALL cp_fm_struct_create(fm_struct_tmp, nrow_global=ncol, ncol_global=ncol, &
                               para_env=vmatrix%matrix_struct%para_env, &
                               context=vmatrix%matrix_struct%context)
      CALL cp_fm_create(overlap_vv, fm_struct_tmp, "overlap_vv")
      CALL cp_fm_struct_release(fm_struct_tmp)

      CALL parallel_gemm('T', 'N', ncol, ncol, n, rone, vmatrix, svmatrix, rzero, overlap_vv)
      CALL cp_fm_cholesky_decompose(overlap_vv)
      CALL cp_fm_triangular_multiply(overlap_vv, vmatrix, n_cols=ncol, side='R', invert_tr=.TRUE.)

      CALL cp_fm_release(overlap_vv)
      CALL cp_fm_release(svmatrix)

      CALL timestop(handle)

   END SUBROUTINE make_basis_sm

! **************************************************************************************************
!> \brief returns an S-orthonormal basis v and the corresponding matrix S*v as well
!> \param vmatrix ...
!> \param ncol ...
!> \param svmatrix ...
!> \par History
!>      03.2006 created [Joost VandeVondele]
! **************************************************************************************************
   SUBROUTINE make_basis_sv_fm(vmatrix, ncol, svmatrix)

      TYPE(cp_fm_type), INTENT(IN)                       :: vmatrix
      INTEGER, INTENT(IN)                                :: ncol
      TYPE(cp_fm_type), INTENT(IN)                       :: svmatrix

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'make_basis_sv_fm'
      REAL(KIND=dp), PARAMETER                           :: rone = 1.0_dp, rzero = 0.0_dp

      INTEGER                                            :: handle, n, ncol_global
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct_tmp
      TYPE(cp_fm_type)                                   :: overlap_vv

      IF (ncol == 0) RETURN

      CALL timeset(routineN, handle)
      NULLIFY (fm_struct_tmp)

      CALL cp_fm_get_info(matrix=vmatrix, nrow_global=n, ncol_global=ncol_global)
      IF (ncol > ncol_global) CPABORT("Wrong ncol value")

      CALL cp_fm_struct_create(fm_struct_tmp, nrow_global=ncol, ncol_global=ncol, &
                               para_env=vmatrix%matrix_struct%para_env, &
                               context=vmatrix%matrix_struct%context)
      CALL cp_fm_create(overlap_vv, fm_struct_tmp, "overlap_vv")
      CALL cp_fm_struct_release(fm_struct_tmp)

      CALL parallel_gemm('T', 'N', ncol, ncol, n, rone, vmatrix, svmatrix, rzero, overlap_vv)
      CALL cp_fm_cholesky_decompose(overlap_vv)
      CALL cp_fm_triangular_multiply(overlap_vv, vmatrix, n_cols=ncol, side='R', invert_tr=.TRUE.)
      CALL cp_fm_triangular_multiply(overlap_vv, svmatrix, n_cols=ncol, side='R', invert_tr=.TRUE.)

      CALL cp_fm_release(overlap_vv)

      CALL timestop(handle)

   END SUBROUTINE make_basis_sv_fm

! **************************************************************************************************
!> \brief ...
!> \param vmatrix ...
!> \param ncol ...
!> \param svmatrix ...
!> \param para_env ...
!> \param blacs_env ...
! **************************************************************************************************
   SUBROUTINE make_basis_sv_dbcsr(vmatrix, ncol, svmatrix, para_env, blacs_env)

      TYPE(dbcsr_type)                                   :: vmatrix
      INTEGER, INTENT(IN)                                :: ncol
      TYPE(dbcsr_type)                                   :: svmatrix
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'make_basis_sv_dbcsr'
      REAL(KIND=dp), PARAMETER                           :: rone = 1.0_dp, rzero = 0.0_dp

      INTEGER                                            :: handle, n, ncol_global
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct_tmp
      TYPE(cp_fm_type)                                   :: fm_svmatrix, fm_vmatrix, overlap_vv

      IF (ncol == 0) RETURN

      CALL timeset(routineN, handle)

      !CALL cp_fm_get_info(matrix=vmatrix,nrow_global=n,ncol_global=ncol_global)
      CALL dbcsr_get_info(vmatrix, nfullrows_total=n, nfullcols_total=ncol_global)
      IF (ncol > ncol_global) CPABORT("Wrong ncol value")

      CALL cp_fm_struct_create(fm_struct_tmp, context=blacs_env, nrow_global=ncol, &
                               ncol_global=ncol, para_env=para_env)
      CALL cp_fm_create(overlap_vv, fm_struct_tmp, name="fm_overlap_vv")
      CALL cp_fm_struct_release(fm_struct_tmp)

      CALL cp_fm_struct_create(fm_struct_tmp, context=blacs_env, nrow_global=n, &
                               ncol_global=ncol_global, para_env=para_env)
      CALL cp_fm_create(fm_vmatrix, fm_struct_tmp, name="fm_vmatrix")
      CALL cp_fm_create(fm_svmatrix, fm_struct_tmp, name="fm_svmatrix")
      CALL cp_fm_struct_release(fm_struct_tmp)

      CALL copy_dbcsr_to_fm(vmatrix, fm_vmatrix)
      CALL copy_dbcsr_to_fm(svmatrix, fm_svmatrix)

      CALL parallel_gemm('T', 'N', ncol, ncol, n, rone, fm_vmatrix, fm_svmatrix, rzero, overlap_vv)
      CALL cp_fm_cholesky_decompose(overlap_vv)
      CALL cp_fm_triangular_multiply(overlap_vv, fm_vmatrix, n_cols=ncol, side='R', invert_tr=.TRUE.)
      CALL cp_fm_triangular_multiply(overlap_vv, fm_svmatrix, n_cols=ncol, side='R', invert_tr=.TRUE.)

      CALL copy_fm_to_dbcsr(fm_vmatrix, vmatrix)
      CALL copy_fm_to_dbcsr(fm_svmatrix, svmatrix)

      CALL cp_fm_release(overlap_vv)
      CALL cp_fm_release(fm_vmatrix)
      CALL cp_fm_release(fm_svmatrix)

      CALL timestop(handle)

   END SUBROUTINE make_basis_sv_dbcsr

! **************************************************************************************************
!> \brief return a set of S orthonormal vectors (C^T S C == 1) where
!>      the cholesky decomposed form of S is passed as an argument
!> \param vmatrix ...
!> \param ncol ...
!> \param ortho cholesky decomposed S matrix
!> \par History
!>      03.2006 created [Joost VandeVondele]
!> \note
!>      if the cholesky decomposed S matrix is not available
!>      use make_basis_sm since this is much faster than computing the
!>      cholesky decomposition of S
! **************************************************************************************************
   SUBROUTINE make_basis_cholesky(vmatrix, ncol, ortho)

      TYPE(cp_fm_type), INTENT(IN)                       :: vmatrix
      INTEGER, INTENT(IN)                                :: ncol
      TYPE(cp_fm_type), INTENT(IN)                       :: ortho

      CHARACTER(LEN=*), PARAMETER :: routineN = 'make_basis_cholesky'
      REAL(KIND=dp), PARAMETER                           :: rone = 1.0_dp, rzero = 0.0_dp

      INTEGER                                            :: handle, n, ncol_global
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct_tmp
      TYPE(cp_fm_type)                                   :: overlap_vv

      IF (ncol == 0) RETURN

      CALL timeset(routineN, handle)
      NULLIFY (fm_struct_tmp)

      CALL cp_fm_get_info(matrix=vmatrix, nrow_global=n, ncol_global=ncol_global)
      IF (ncol > ncol_global) CPABORT("Wrong ncol value")

      CALL cp_fm_struct_create(fm_struct_tmp, nrow_global=ncol, ncol_global=ncol, &
                               para_env=vmatrix%matrix_struct%para_env, &
                               context=vmatrix%matrix_struct%context)
      CALL cp_fm_create(overlap_vv, fm_struct_tmp, "overlap_vv")
      CALL cp_fm_struct_release(fm_struct_tmp)

      CALL cp_fm_triangular_multiply(ortho, vmatrix, n_cols=ncol)
      CALL cp_fm_syrk('U', 'T', n, rone, vmatrix, 1, 1, rzero, overlap_vv)
      CALL cp_fm_cholesky_decompose(overlap_vv)
      CALL cp_fm_triangular_multiply(overlap_vv, vmatrix, n_cols=ncol, side='R', invert_tr=.TRUE.)
      CALL cp_fm_triangular_multiply(ortho, vmatrix, n_cols=ncol, invert_tr=.TRUE.)

      CALL cp_fm_release(overlap_vv)

      CALL timestop(handle)

   END SUBROUTINE make_basis_cholesky

! **************************************************************************************************
!> \brief return a set of S orthonormal vectors (C^T S C == 1) where
!>      a Loedwin transformation is applied to keep the rotated vectors as close
!>      as possible to the original ones
!> \param vmatrix ...
!> \param ncol ...
!> \param matrix_s ...
!> \param
!> \par History
!>      05.2009 created [MI]
!> \note
! **************************************************************************************************
   SUBROUTINE make_basis_lowdin(vmatrix, ncol, matrix_s)

      TYPE(cp_fm_type), INTENT(IN)                       :: vmatrix
      INTEGER, INTENT(IN)                                :: ncol
      TYPE(dbcsr_type)                                   :: matrix_s

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'make_basis_lowdin'
      REAL(KIND=dp), PARAMETER                           :: rone = 1.0_dp, rzero = 0.0_dp

      INTEGER                                            :: handle, n, ncol_global, ndep
      REAL(dp)                                           :: threshold
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct_tmp
      TYPE(cp_fm_type)                                   :: csc, sc, work

      IF (ncol == 0) RETURN

      CALL timeset(routineN, handle)
      NULLIFY (fm_struct_tmp)
      threshold = 1.0E-7_dp
      CALL cp_fm_get_info(matrix=vmatrix, nrow_global=n, ncol_global=ncol_global)
      IF (ncol > ncol_global) CPABORT("Wrong ncol value")

      CALL cp_fm_create(sc, vmatrix%matrix_struct, "SC")
      CALL cp_dbcsr_sm_fm_multiply(matrix_s, vmatrix, sc, ncol)

      NULLIFY (fm_struct_tmp)
      CALL cp_fm_struct_create(fm_struct_tmp, nrow_global=ncol, ncol_global=ncol, &
                               para_env=vmatrix%matrix_struct%para_env, &
                               context=vmatrix%matrix_struct%context)
      CALL cp_fm_create(csc, fm_struct_tmp, "csc")
      CALL cp_fm_set_all(csc, 0.0_dp)
      CALL cp_fm_create(work, fm_struct_tmp, "work")
      CALL cp_fm_set_all(work, 0.0_dp)
      CALL cp_fm_struct_release(fm_struct_tmp)

      CALL parallel_gemm('T', 'N', ncol, ncol, n, rone, vmatrix, sc, rzero, csc)
      CALL cp_fm_power(csc, work, -0.5_dp, threshold, ndep)
      CALL parallel_gemm('N', 'N', n, ncol, ncol, rone, vmatrix, csc, rzero, sc)
      CALL cp_fm_to_fm(sc, vmatrix, ncol, 1, 1)

      CALL cp_fm_release(csc)
      CALL cp_fm_release(sc)
      CALL cp_fm_release(work)

      CALL timestop(handle)

   END SUBROUTINE make_basis_lowdin

! **************************************************************************************************
!> \brief given a set of vectors, return an orthogonal (C^T C == 1) set
!>      spanning the same space (notice, only for cases where S==1)
!> \param vmatrix ...
!> \param ncol ...
!> \par History
!>      03.2006 created [Joost VandeVondele]
! **************************************************************************************************
   SUBROUTINE make_basis_simple(vmatrix, ncol)

      TYPE(cp_fm_type), INTENT(IN)                       :: vmatrix
      INTEGER, INTENT(IN)                                :: ncol

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'make_basis_simple'
      REAL(KIND=dp), PARAMETER                           :: rone = 1.0_dp, rzero = 0.0_dp

      INTEGER                                            :: handle, n, ncol_global
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct_tmp
      TYPE(cp_fm_type)                                   :: overlap_vv

      IF (ncol == 0) RETURN

      CALL timeset(routineN, handle)

      NULLIFY (fm_struct_tmp)

      CALL cp_fm_get_info(matrix=vmatrix, nrow_global=n, ncol_global=ncol_global)
      IF (ncol > ncol_global) CPABORT("Wrong ncol value")

      CALL cp_fm_struct_create(fm_struct_tmp, nrow_global=ncol, ncol_global=ncol, &
                               para_env=vmatrix%matrix_struct%para_env, &
                               context=vmatrix%matrix_struct%context)
      CALL cp_fm_create(overlap_vv, fm_struct_tmp, "overlap_vv")
      CALL cp_fm_struct_release(fm_struct_tmp)

      CALL parallel_gemm('T', 'N', ncol, ncol, n, rone, vmatrix, vmatrix, rzero, overlap_vv)
      CALL cp_fm_cholesky_decompose(overlap_vv)
      CALL cp_fm_triangular_multiply(overlap_vv, vmatrix, n_cols=ncol, side='R', invert_tr=.TRUE.)

      CALL cp_fm_release(overlap_vv)

      CALL timestop(handle)

   END SUBROUTINE make_basis_simple

! **************************************************************************************************
!> \brief computes ritz values of a set of orbitals given a ks_matrix
!>      rotates the orbitals into eigenstates depending on do_rotation
!>      writes the evals to the screen depending on ionode/scr
!> \param orbitals S-orthonormal orbitals
!> \param ks_matrix Kohn-Sham matrix
!> \param evals_arg optional, filled with the evals
!> \param ionode , scr if present write to unit scr where ionode
!> \param scr ...
!> \param do_rotation optional rotate orbitals (default=.TRUE.)
!>        note that rotating the orbitals is slower
!> \param co_rotate an optional set of orbitals rotated by the same rotation matrix
!> \param co_rotate_dbcsr ...
!> \par History
!>      08.2004 documented and added do_rotation [Joost VandeVondele]
!>      09.2008 only compute eigenvalues if rotation is not needed
! **************************************************************************************************
   SUBROUTINE subspace_eigenvalues_ks_fm(orbitals, ks_matrix, evals_arg, ionode, scr, &
                                         do_rotation, co_rotate, co_rotate_dbcsr)

      TYPE(cp_fm_type), INTENT(IN)                       :: orbitals
      TYPE(dbcsr_type), POINTER                          :: ks_matrix
      REAL(KIND=dp), DIMENSION(:), OPTIONAL              :: evals_arg
      LOGICAL, INTENT(IN), OPTIONAL                      :: ionode
      INTEGER, INTENT(IN), OPTIONAL                      :: scr
      LOGICAL, INTENT(IN), OPTIONAL                      :: do_rotation
      TYPE(cp_fm_type), INTENT(IN), OPTIONAL             :: co_rotate
      TYPE(dbcsr_type), OPTIONAL, POINTER                :: co_rotate_dbcsr

      CHARACTER(LEN=*), PARAMETER :: routineN = 'subspace_eigenvalues_ks_fm'

      INTEGER                                            :: handle, i, j, n, ncol_global, nrow_global
      LOGICAL                                            :: compute_evecs, do_rotation_local
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: evals
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct_tmp
      TYPE(cp_fm_type)                                   :: e_vectors, h_block, weighted_vectors, &
                                                            weighted_vectors2

      CALL timeset(routineN, handle)

      do_rotation_local = .TRUE.
      IF (PRESENT(do_rotation)) do_rotation_local = do_rotation

      NULLIFY (fm_struct_tmp)
      CALL cp_fm_get_info(matrix=orbitals, &
                          ncol_global=ncol_global, &
                          nrow_global=nrow_global)

      IF (do_rotation_local) THEN
         compute_evecs = .TRUE.
      ELSE
         ! this would be the logical choice if syevx computing only evals were faster than syevd computing evecs and evals.
         compute_evecs = .FALSE.
         ! this is not the case, so lets compute evecs always
         compute_evecs = .TRUE.
      END IF

      IF (ncol_global > 0) THEN

         ALLOCATE (evals(ncol_global))

         CALL cp_fm_create(weighted_vectors, orbitals%matrix_struct, "weighted_vectors")
         CALL cp_fm_struct_create(fm_struct_tmp, nrow_global=ncol_global, ncol_global=ncol_global, &
                                  para_env=orbitals%matrix_struct%para_env, &
                                  context=orbitals%matrix_struct%context)
         CALL cp_fm_create(h_block, fm_struct_tmp, name="h block")
         IF (compute_evecs) THEN
            CALL cp_fm_create(e_vectors, fm_struct_tmp, name="e vectors")
         END IF
         CALL cp_fm_struct_release(fm_struct_tmp)

         ! h subblock and diag
         CALL cp_dbcsr_sm_fm_multiply(ks_matrix, orbitals, weighted_vectors, ncol_global)

         CALL parallel_gemm('T', 'N', ncol_global, ncol_global, nrow_global, 1.0_dp, &
                            orbitals, weighted_vectors, 0.0_dp, h_block)

         ! if eigenvectors are required, go for syevd, otherwise only compute eigenvalues
         IF (compute_evecs) THEN
            CALL choose_eigv_solver(h_block, e_vectors, evals)
         ELSE
            CALL cp_fm_syevx(h_block, eigenvalues=evals)
         END IF

         ! rotate the orbitals
         IF (do_rotation_local) THEN
            CALL parallel_gemm('N', 'N', nrow_global, ncol_global, ncol_global, 1.0_dp, &
                               orbitals, e_vectors, 0.0_dp, weighted_vectors)
            CALL cp_fm_to_fm(weighted_vectors, orbitals)
            IF (PRESENT(co_rotate)) THEN
               CALL parallel_gemm('N', 'N', nrow_global, ncol_global, ncol_global, 1.0_dp, &
                                  co_rotate, e_vectors, 0.0_dp, weighted_vectors)
               CALL cp_fm_to_fm(weighted_vectors, co_rotate)
            END IF
            IF (PRESENT(co_rotate_dbcsr)) THEN
               IF (ASSOCIATED(co_rotate_dbcsr)) THEN
                  CALL cp_fm_create(weighted_vectors2, orbitals%matrix_struct, "weighted_vectors")
                  CALL copy_dbcsr_to_fm(co_rotate_dbcsr, weighted_vectors2)
                  CALL parallel_gemm('N', 'N', nrow_global, ncol_global, ncol_global, 1.0_dp, &
                                     weighted_vectors2, e_vectors, 0.0_dp, weighted_vectors)
                  CALL copy_fm_to_dbcsr(weighted_vectors, co_rotate_dbcsr)
                  CALL cp_fm_release(weighted_vectors2)
               END IF
            END IF
         END IF

         ! give output
         IF (PRESENT(evals_arg)) THEN
            n = MIN(SIZE(evals_arg), SIZE(evals))
            evals_arg(1:n) = evals(1:n)
         END IF

         IF (PRESENT(ionode) .OR. PRESENT(scr)) THEN
            IF (.NOT. PRESENT(ionode)) CPABORT("IONODE?")
            IF (.NOT. PRESENT(scr)) CPABORT("SCR?")
            IF (ionode) THEN
               DO i = 1, ncol_global, 4
                  j = MIN(3, ncol_global - i)
                  SELECT CASE (j)
                  CASE (3)
                     WRITE (scr, '(1X,4F16.8)') evals(i:i + j)
                  CASE (2)
                     WRITE (scr, '(1X,3F16.8)') evals(i:i + j)
                  CASE (1)
                     WRITE (scr, '(1X,2F16.8)') evals(i:i + j)
                  CASE (0)
                     WRITE (scr, '(1X,1F16.8)') evals(i:i + j)
                  END SELECT
               END DO
            END IF
         END IF

         CALL cp_fm_release(weighted_vectors)
         CALL cp_fm_release(h_block)
         IF (compute_evecs) THEN
            CALL cp_fm_release(e_vectors)
         END IF

         DEALLOCATE (evals)

      END IF

      CALL timestop(handle)

   END SUBROUTINE subspace_eigenvalues_ks_fm

! **************************************************************************************************
!> \brief ...
!> \param orbitals ...
!> \param ks_matrix ...
!> \param evals_arg ...
!> \param ionode ...
!> \param scr ...
!> \param do_rotation ...
!> \param co_rotate ...
!> \param para_env ...
!> \param blacs_env ...
! **************************************************************************************************
   SUBROUTINE subspace_eigenvalues_ks_dbcsr(orbitals, ks_matrix, evals_arg, ionode, scr, &
                                            do_rotation, co_rotate, para_env, blacs_env)

      TYPE(dbcsr_type), POINTER                          :: orbitals, ks_matrix
      REAL(KIND=dp), DIMENSION(:), OPTIONAL              :: evals_arg
      LOGICAL, INTENT(IN), OPTIONAL                      :: ionode
      INTEGER, INTENT(IN), OPTIONAL                      :: scr
      LOGICAL, INTENT(IN), OPTIONAL                      :: do_rotation
      TYPE(dbcsr_type), OPTIONAL, POINTER                :: co_rotate
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'subspace_eigenvalues_ks_dbcsr'

      INTEGER                                            :: handle, i, j, ncol_global, nrow_global
      LOGICAL                                            :: compute_evecs, do_rotation_local
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: evals
      TYPE(dbcsr_type), POINTER                          :: e_vectors, h_block, weighted_vectors

      CALL timeset(routineN, handle)

      do_rotation_local = .TRUE.
      IF (PRESENT(do_rotation)) do_rotation_local = do_rotation

      NULLIFY (e_vectors, h_block, weighted_vectors)

      CALL dbcsr_get_info(matrix=orbitals, &
                          nfullcols_total=ncol_global, &
                          nfullrows_total=nrow_global)

      IF (do_rotation_local) THEN
         compute_evecs = .TRUE.
      ELSE
         ! this would be the logical choice if syevx computing only evals were faster than syevd computing evecs and evals.
         compute_evecs = .FALSE.
         ! this is not the case, so lets compute evecs always
         compute_evecs = .TRUE.
      END IF

      IF (ncol_global > 0) THEN

         ALLOCATE (evals(ncol_global))

         CALL dbcsr_init_p(weighted_vectors)
         CALL dbcsr_copy(weighted_vectors, orbitals, name="weighted_vectors")

         CALL dbcsr_init_p(h_block)
         CALL cp_dbcsr_m_by_n_from_template(h_block, template=orbitals, m=ncol_global, n=ncol_global, &
                                            sym=dbcsr_type_no_symmetry)

!!!!!!!!!!!!!!XXXXXXXXXXXXXXXXXXX!!!!!!!!!!!!!
         IF (compute_evecs) THEN
            CALL dbcsr_init_p(e_vectors)
            CALL cp_dbcsr_m_by_n_from_template(e_vectors, template=orbitals, m=ncol_global, n=ncol_global, &
                                               sym=dbcsr_type_no_symmetry)
         END IF

         ! h subblock and diag
         CALL dbcsr_multiply('N', 'N', 1.0_dp, ks_matrix, orbitals, &
                             0.0_dp, weighted_vectors)
         !CALL cp_dbcsr_sm_fm_multiply(ks_matrix,orbitals,weighted_vectors, ncol_global)

         CALL dbcsr_multiply('T', 'N', 1.0_dp, orbitals, weighted_vectors, 0.0_dp, h_block)
         !CALL parallel_gemm('T','N',ncol_global,ncol_global,nrow_global,1.0_dp, &
         !                orbitals,weighted_vectors,0.0_dp,h_block)

         ! if eigenvectors are required, go for syevd, otherwise only compute eigenvalues
         IF (compute_evecs) THEN
            CALL cp_dbcsr_syevd(h_block, e_vectors, evals, para_env=para_env, blacs_env=blacs_env)
         ELSE
            CALL cp_dbcsr_syevx(h_block, eigenvalues=evals, para_env=para_env, blacs_env=blacs_env)
         END IF

         ! rotate the orbitals
         IF (do_rotation_local) THEN
            CALL dbcsr_multiply('N', 'N', 1.0_dp, orbitals, e_vectors, 0.0_dp, weighted_vectors)
            !CALL parallel_gemm('N','N',nrow_global,ncol_global,ncol_global,1.0_dp, &
            !             orbitals,e_vectors,0.0_dp,weighted_vectors)
            CALL dbcsr_copy(orbitals, weighted_vectors)
            !CALL cp_fm_to_fm(weighted_vectors,orbitals)
            IF (PRESENT(co_rotate)) THEN
               IF (ASSOCIATED(co_rotate)) THEN
                  CALL dbcsr_multiply('N', 'N', 1.0_dp, co_rotate, e_vectors, 0.0_dp, weighted_vectors)
                  !CALL parallel_gemm('N','N',nrow_global,ncol_global,ncol_global,1.0_dp, &
                  !     co_rotate,e_vectors,0.0_dp,weighted_vectors)
                  CALL dbcsr_copy(co_rotate, weighted_vectors)
                  !CALL cp_fm_to_fm(weighted_vectors,co_rotate)
               END IF
            END IF
         END IF

         ! give output
         IF (PRESENT(evals_arg)) THEN
            evals_arg(:) = evals(:)
         END IF

         IF (PRESENT(ionode) .OR. PRESENT(scr)) THEN
            IF (.NOT. PRESENT(ionode)) CPABORT("IONODE?")
            IF (.NOT. PRESENT(scr)) CPABORT("SCR?")
            IF (ionode) THEN
               DO i = 1, ncol_global, 4
                  j = MIN(3, ncol_global - i)
                  SELECT CASE (j)
                  CASE (3)
                     WRITE (scr, '(1X,4F16.8)') evals(i:i + j)
                  CASE (2)
                     WRITE (scr, '(1X,3F16.8)') evals(i:i + j)
                  CASE (1)
                     WRITE (scr, '(1X,2F16.8)') evals(i:i + j)
                  CASE (0)
                     WRITE (scr, '(1X,1F16.8)') evals(i:i + j)
                  END SELECT
               END DO
            END IF
         END IF

         CALL dbcsr_release_p(weighted_vectors)
         CALL dbcsr_release_p(h_block)
         IF (compute_evecs) THEN
            CALL dbcsr_release_p(e_vectors)
         END IF

         DEALLOCATE (evals)

      END IF

      CALL timestop(handle)

   END SUBROUTINE subspace_eigenvalues_ks_dbcsr

! computes the effective orthonormality of a set of mos given an s-matrix
! orthonormality is the max deviation from unity of the C^T S C
! **************************************************************************************************
!> \brief ...
!> \param orthonormality ...
!> \param mo_array ...
!> \param matrix_s ...
! **************************************************************************************************
   SUBROUTINE calculate_orthonormality(orthonormality, mo_array, matrix_s)
      REAL(KIND=dp)                                      :: orthonormality
      TYPE(mo_set_type), DIMENSION(:), INTENT(IN)        :: mo_array
      TYPE(dbcsr_type), OPTIONAL, POINTER                :: matrix_s

      CHARACTER(LEN=*), PARAMETER :: routineN = 'calculate_orthonormality'

      INTEGER                                            :: handle, i, ispin, j, k, n, ncol_local, &
                                                            nrow_local, nspin
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: alpha, max_alpha
      TYPE(cp_fm_struct_type), POINTER                   :: tmp_fm_struct
      TYPE(cp_fm_type)                                   :: overlap, svec

      NULLIFY (tmp_fm_struct)

      CALL timeset(routineN, handle)

      nspin = SIZE(mo_array)
      max_alpha = 0.0_dp

      DO ispin = 1, nspin
         IF (PRESENT(matrix_s)) THEN
            ! get S*C
            CALL cp_fm_create(svec, mo_array(ispin)%mo_coeff%matrix_struct)
            CALL cp_fm_get_info(mo_array(ispin)%mo_coeff, &
                                nrow_global=n, ncol_global=k)
            CALL cp_dbcsr_sm_fm_multiply(matrix_s, mo_array(ispin)%mo_coeff, &
                                         svec, k)
            ! get C^T (S*C)
            CALL cp_fm_struct_create(tmp_fm_struct, nrow_global=k, ncol_global=k, &
                                     para_env=mo_array(ispin)%mo_coeff%matrix_struct%para_env, &
                                     context=mo_array(ispin)%mo_coeff%matrix_struct%context)
            CALL cp_fm_create(overlap, tmp_fm_struct)
            CALL cp_fm_struct_release(tmp_fm_struct)
            CALL parallel_gemm('T', 'N', k, k, n, 1.0_dp, mo_array(ispin)%mo_coeff, &
                               svec, 0.0_dp, overlap)
            CALL cp_fm_release(svec)
         ELSE
            ! orthogonal basis C^T C
            CALL cp_fm_get_info(mo_array(ispin)%mo_coeff, &
                                nrow_global=n, ncol_global=k)
            CALL cp_fm_struct_create(tmp_fm_struct, nrow_global=k, ncol_global=k, &
                                     para_env=mo_array(ispin)%mo_coeff%matrix_struct%para_env, &
                                     context=mo_array(ispin)%mo_coeff%matrix_struct%context)
            CALL cp_fm_create(overlap, tmp_fm_struct)
            CALL cp_fm_struct_release(tmp_fm_struct)
            CALL parallel_gemm('T', 'N', k, k, n, 1.0_dp, mo_array(ispin)%mo_coeff, &
                               mo_array(ispin)%mo_coeff, 0.0_dp, overlap)
         END IF
         CALL cp_fm_get_info(overlap, nrow_local=nrow_local, ncol_local=ncol_local, &
                             row_indices=row_indices, col_indices=col_indices)
         DO i = 1, nrow_local
            DO j = 1, ncol_local
               alpha = overlap%local_data(i, j)
               IF (row_indices(i) == col_indices(j)) alpha = alpha - 1.0_dp
               max_alpha = MAX(max_alpha, ABS(alpha))
            END DO
         END DO
         CALL cp_fm_release(overlap)
      END DO
      CALL mo_array(1)%mo_coeff%matrix_struct%para_env%max(max_alpha)
      orthonormality = max_alpha
      ! write(*,*) "max deviation from orthonormalization ",orthonormality

      CALL timestop(handle)

   END SUBROUTINE calculate_orthonormality

! computes the minimum/maximum magnitudes of C^T C. This could be useful
! to detect problems in the case of nearly singular overlap matrices.
! in this case, we expect the ratio of min/max to be large
! this routine is only similar to mo_orthonormality if S==1
! **************************************************************************************************
!> \brief ...
!> \param mo_array ...
!> \param mo_mag_min ...
!> \param mo_mag_max ...
! **************************************************************************************************
   SUBROUTINE calculate_magnitude(mo_array, mo_mag_min, mo_mag_max)
      TYPE(mo_set_type), DIMENSION(:), INTENT(IN)        :: mo_array
      REAL(KIND=dp)                                      :: mo_mag_min, mo_mag_max

      CHARACTER(LEN=*), PARAMETER :: routineN = 'calculate_magnitude'

      INTEGER                                            :: handle, ispin, k, n, nspin
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: evals
      TYPE(cp_fm_struct_type), POINTER                   :: tmp_fm_struct
      TYPE(cp_fm_type)                                   :: evecs, overlap

      NULLIFY (tmp_fm_struct)

      CALL timeset(routineN, handle)

      nspin = SIZE(mo_array)
      mo_mag_min = HUGE(0.0_dp)
      mo_mag_max = -HUGE(0.0_dp)
      DO ispin = 1, nspin
         CALL cp_fm_get_info(mo_array(ispin)%mo_coeff, &
                             nrow_global=n, ncol_global=k)
         ALLOCATE (evals(k))
         CALL cp_fm_struct_create(tmp_fm_struct, nrow_global=k, ncol_global=k, &
                                  para_env=mo_array(ispin)%mo_coeff%matrix_struct%para_env, &
                                  context=mo_array(ispin)%mo_coeff%matrix_struct%context)
         CALL cp_fm_create(overlap, tmp_fm_struct)
         CALL cp_fm_create(evecs, tmp_fm_struct)
         CALL cp_fm_struct_release(tmp_fm_struct)
         CALL parallel_gemm('T', 'N', k, k, n, 1.0_dp, mo_array(ispin)%mo_coeff, &
                            mo_array(ispin)%mo_coeff, 0.0_dp, overlap)
         CALL choose_eigv_solver(overlap, evecs, evals)
         mo_mag_min = MIN(MINVAL(evals), mo_mag_min)
         mo_mag_max = MAX(MAXVAL(evals), mo_mag_max)
         CALL cp_fm_release(overlap)
         CALL cp_fm_release(evecs)
         DEALLOCATE (evals)
      END DO
      CALL timestop(handle)

   END SUBROUTINE calculate_magnitude

! **************************************************************************************************
!> \brief Rotate the occupied OT orbitals of one spin to eigenvectors of the Kohn-Sham matrix and
!>        calculate their energies. OT determines only the space of the occupied orbitals, which this
!>        rotation does not change. The forces are calculated from the orbitals and the derivatives
!>        of the energy with respect to the orbitals: both are rotated. The copy mo_coeff_b keeps
!>        the orbitals of the SCF.
!> \param mo_set orbitals of this spin
!> \param ispin spin
!> \param matrix_ks Kohn-Sham matrix of this spin
!> \param mo_derivs derivatives of the energy with respect to the orbitals, for all spins
! **************************************************************************************************
   SUBROUTINE rotate_ot_orbitals_to_eigenvectors(mo_set, ispin, matrix_ks, mo_derivs)
      TYPE(mo_set_type), INTENT(IN)                      :: mo_set
      INTEGER, INTENT(IN)                                :: ispin
      TYPE(dbcsr_type), POINTER                          :: matrix_ks
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: mo_derivs

      TYPE(dbcsr_type), POINTER                          :: mo_coeff_deriv

      NULLIFY (mo_coeff_deriv)
      IF (ASSOCIATED(mo_derivs)) THEN
         ! ROKS has only one matrix for both spins
         IF (ispin <= SIZE(mo_derivs)) mo_coeff_deriv => mo_derivs(ispin)%matrix
      END IF
      CALL calculate_subspace_eigenvalues(mo_set%mo_coeff, matrix_ks, mo_set%eigenvalues, &
                                          co_rotate_dbcsr=mo_coeff_deriv)

   END SUBROUTINE rotate_ot_orbitals_to_eigenvectors

! **************************************************************************************************
!> \brief  Calculate KS eigenvalues starting from  OF MOS
!> \param mos ...
!> \param nspins ...
!> \param ks_rmpv ...
!> \param scf_control ...
!> \param mo_derivs ...
!> \param admm_env ...
!> \param hairy_probes ...
!> \param probe ...
!> \par History
!>         02.2013 moved from qs_scf_post_gpw
!>
! **************************************************************************************************
   SUBROUTINE make_mo_eig(mos, nspins, ks_rmpv, scf_control, mo_derivs, admm_env, &
                          hairy_probes, probe)

      TYPE(mo_set_type), DIMENSION(:), INTENT(INOUT)     :: mos
      INTEGER, INTENT(IN)                                :: nspins
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: ks_rmpv
      TYPE(scf_control_type), POINTER                    :: scf_control
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: mo_derivs
      TYPE(admm_type), OPTIONAL, POINTER                 :: admm_env
      LOGICAL, OPTIONAL                                  :: hairy_probes
      TYPE(hairy_probes_type), DIMENSION(:), OPTIONAL, &
         POINTER                                         :: probe

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'make_mo_eig'

      INTEGER                                            :: handle, homo, ispin, nmo, output_unit
      REAL(KIND=dp), DIMENSION(:), POINTER               :: mo_eigenvalues
      TYPE(cp_fm_type), POINTER                          :: mo_coeff
      TYPE(dbcsr_type), POINTER                          :: mo_coeff_deriv

      CALL timeset(routineN, handle)

      NULLIFY (mo_coeff_deriv, mo_coeff, mo_eigenvalues)
      output_unit = cp_logger_get_default_io_unit()

      DO ispin = 1, nspins
         CALL get_mo_set(mo_set=mos(ispin), mo_coeff=mo_coeff, &
                         eigenvalues=mo_eigenvalues, homo=homo, nmo=nmo)
         IF (output_unit > 0) WRITE (output_unit, *) " "
         IF (output_unit > 0) WRITE (output_unit, *) " Eigenvalues of the occupied subspace spin ", ispin
         !      IF (homo /= nmo) THEN
         !         IF (output_unit>0) WRITE(output_unit,*)" and ",nmo-homo," added MO eigenvalues"
         !      END IF
         IF (output_unit > 0) WRITE (output_unit, *) "---------------------------------------------"

         IF (scf_control%use_ot .AND. &
             .NOT. (ANY(scf_control%added_mos > 0) .AND. .NOT. scf_control%smear%do_smear)) THEN
            ! Also rotate the OT derivs, since they are needed for force calculations
            IF (ASSOCIATED(mo_derivs)) THEN
               mo_coeff_deriv => mo_derivs(ispin)%matrix
            ELSE
               mo_coeff_deriv => NULL()
            END IF

            ! If we do ADMM, we add have to modify the Kohn-Sham matrix
            IF (PRESENT(admm_env)) THEN
               CALL admm_correct_for_eigenvalues(ispin, admm_env, ks_rmpv(ispin)%matrix)
            END IF

            CALL calculate_subspace_eigenvalues(mo_coeff, ks_rmpv(ispin)%matrix, mo_eigenvalues, &
                                                scr=output_unit, ionode=output_unit > 0, do_rotation=.TRUE., &
                                                co_rotate_dbcsr=mo_coeff_deriv)

            ! If we do ADMM, we restore the original Kohn-Sham matrix
            IF (PRESENT(admm_env)) THEN
               CALL admm_uncorrect_for_eigenvalues(ispin, admm_env, ks_rmpv(ispin)%matrix)
            END IF
         ELSE
            IF (output_unit > 0) WRITE (output_unit, '(4(1X,1F16.8))') mo_eigenvalues(1:homo)
         END IF
         IF (.NOT. scf_control%diagonalization%mom) THEN
            IF (PRESENT(hairy_probes) .EQV. .TRUE.) THEN
               scf_control%smear%do_smear = .FALSE.
               CALL set_mo_occupation(mo_set=mos(ispin), &
                                      smear=scf_control%smear, &
                                      probe=probe)
            ELSE
               CALL set_mo_occupation(mo_set=mos(ispin), smear=scf_control%smear)
            END IF
         END IF
         IF (output_unit > 0) WRITE (output_unit, '(T2,A,F12.6)') &
            "Fermi Energy [eV] :", mos(ispin)%mu*evolt
      END DO

      CALL timestop(handle)

   END SUBROUTINE make_mo_eig

! **************************************************************************************************
!> \brief Orbital energies <phi_i|F|phi_i> of a set of orbitals and the largest off-diagonal Fock
!>        matrix element max_{i/=j} |<phi_i|F|phi_j>| within the set. Unlike
!>        calculate_subspace_eigenvalues, the orbitals are not rotated and the energies belong to
!>        the given orbitals. The orbitals are canonical if the off-diagonal elements vanish.
!> \param orbitals S-orthonormal orbitals (columns)
!> \param ks_matrix Kohn-Sham or Fock matrix
!> \param orbital_energies diagonal elements; filled up to MIN(SIZE, number of orbitals)
!> \param max_offdiag largest off-diagonal element in absolute value
! **************************************************************************************************
   SUBROUTINE calculate_orbital_fock_elements(orbitals, ks_matrix, orbital_energies, max_offdiag)
      TYPE(cp_fm_type), INTENT(IN)                       :: orbitals
      TYPE(dbcsr_type), POINTER                          :: ks_matrix
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: orbital_energies
      REAL(KIND=dp), INTENT(OUT)                         :: max_offdiag

      CHARACTER(LEN=*), PARAMETER :: routineN = 'calculate_orbital_fock_elements'

      INTEGER                                            :: handle, i, ncol_global, nrow_global
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: fock
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct_tmp
      TYPE(cp_fm_type)                                   :: h_block, weighted_vectors

      CALL timeset(routineN, handle)

      orbital_energies = 0.0_dp
      max_offdiag = 0.0_dp
      CALL cp_fm_get_info(matrix=orbitals, ncol_global=ncol_global, nrow_global=nrow_global)
      IF (ncol_global > 0) THEN
         NULLIFY (fm_struct_tmp)
         CALL cp_fm_create(weighted_vectors, orbitals%matrix_struct, "weighted_vectors")
         CALL cp_fm_struct_create(fm_struct_tmp, nrow_global=ncol_global, ncol_global=ncol_global, &
                                  para_env=orbitals%matrix_struct%para_env, &
                                  context=orbitals%matrix_struct%context)
         CALL cp_fm_create(h_block, fm_struct_tmp, name="h block")
         CALL cp_fm_struct_release(fm_struct_tmp)

         CALL cp_dbcsr_sm_fm_multiply(ks_matrix, orbitals, weighted_vectors, ncol_global)
         CALL parallel_gemm('T', 'N', ncol_global, ncol_global, nrow_global, 1.0_dp, &
                            orbitals, weighted_vectors, 0.0_dp, h_block)

         ALLOCATE (fock(ncol_global, ncol_global))
         CALL cp_fm_get_submatrix(h_block, fock)
         DO i = 1, MIN(ncol_global, SIZE(orbital_energies))
            orbital_energies(i) = fock(i, i)
         END DO
         DO i = 1, ncol_global
            fock(i, i) = 0.0_dp
         END DO
         max_offdiag = MAXVAL(ABS(fock))
         DEALLOCATE (fock)

         CALL cp_fm_release(weighted_vectors)
         CALL cp_fm_release(h_block)
      END IF

      CALL timestop(handle)

   END SUBROUTINE calculate_orbital_fock_elements

! **************************************************************************************************
!> \brief Rotates the orbitals of an MO set into canonical orbitals (eigenvectors of the Fock
!>        matrix in the space of the orbitals), separately within the occupied and within the
!>        unoccupied orbitals, so that the occupied space (the determinant) is unchanged.
!>        The orbitals are rotated in place: the eigenvalues, the DBCSR copy of the coefficients
!>        (if used) and the orbital derivatives (if given) are rotated consistently, C' = C U and
!>        D' = D U. For positive eps_canonical, nothing is done if no off-diagonal Fock
!>        matrix element exceeds the threshold. Zero also sorts already diagonal blocks.
!>        Requires integer occupations (0 or the maximum occupation); fractionally occupied
!>        orbitals and ROKS orbitals must not be mixed this way.
!> \param mo_set the MO set (e.g. the SCF orbitals after an OT optimization)
!> \param ks_matrix Kohn-Sham or Fock matrix
!> \param eps_canonical largest off-diagonal Fock element accepted as canonical; zero forces a Ritz rotation
!> \param rotated whether the orbitals were rotated
!> \param max_offdiag largest off-diagonal Fock matrix element before the rotation
!> \param mo_derivs derivatives of the energy with respect to the orbitals (OT), rotated as well
! **************************************************************************************************
   SUBROUTINE make_mo_set_canonical(mo_set, ks_matrix, eps_canonical, rotated, max_offdiag, mo_derivs)
      TYPE(mo_set_type), INTENT(INOUT)                   :: mo_set
      TYPE(dbcsr_type), POINTER                          :: ks_matrix
      REAL(KIND=dp), INTENT(IN)                          :: eps_canonical
      LOGICAL, INTENT(OUT)                               :: rotated
      REAL(KIND=dp), INTENT(OUT)                         :: max_offdiag
      TYPE(dbcsr_type), OPTIONAL, POINTER                :: mo_derivs

      CHARACTER(LEN=*), PARAMETER :: routineN = 'make_mo_set_canonical'
      REAL(KIND=dp), PARAMETER                           :: eps_occ = 1.0E-10_dp

      INTEGER                                            :: first, handle, i, iblock, n, nmo, nocc, &
                                                            nrow_global
      LOGICAL                                            :: do_derivs
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: energies
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct_tmp
      TYPE(cp_fm_type)                                   :: block_coeff, block_derivs, derivs

      CALL timeset(routineN, handle)

      rotated = .FALSE.
      nmo = mo_set%nmo
      IF (mo_set%use_mo_coeff_b) CALL copy_dbcsr_to_fm(mo_set%mo_coeff_b, mo_set%mo_coeff)
      ALLOCATE (energies(nmo))
      CALL calculate_orbital_fock_elements(mo_set%mo_coeff, ks_matrix, energies, max_offdiag)
      DEALLOCATE (energies)

      IF (max_offdiag > eps_canonical .OR. eps_canonical <= 0.0_dp) THEN
         DO i = 1, nmo
            IF (ABS(mo_set%occupation_numbers(i)) > eps_occ .AND. &
                ABS(mo_set%occupation_numbers(i) - mo_set%maxocc) > eps_occ) THEN
               CPABORT("Canonicalization of orbitals with fractional occupations is not possible")
            END IF
         END DO
         do_derivs = .FALSE.
         IF (PRESENT(mo_derivs)) do_derivs = ASSOCIATED(mo_derivs)
         ! occupied orbitals: those with nonzero occupation, they come first
         nocc = COUNT(mo_set%occupation_numbers(1:nmo) > eps_occ)
         CALL cp_fm_get_info(matrix=mo_set%mo_coeff, nrow_global=nrow_global)
         IF (do_derivs) THEN
            CALL cp_fm_create(derivs, mo_set%mo_coeff%matrix_struct, name="orbital derivatives")
            CALL copy_dbcsr_to_fm(mo_derivs, derivs)
         END IF
         DO iblock = 1, 2
            IF (iblock == 1) THEN
               first = 1
               n = nocc
            ELSE
               first = nocc + 1
               n = nmo - nocc
            END IF
            IF (n <= 0) CYCLE
            NULLIFY (fm_struct_tmp)
            CALL cp_fm_struct_create(fm_struct_tmp, nrow_global=nrow_global, ncol_global=n, &
                                     template_fmstruct=mo_set%mo_coeff%matrix_struct)
            CALL cp_fm_create(block_coeff, fm_struct_tmp, name="canonicalized orbitals")
            CALL cp_fm_to_fm(mo_set%mo_coeff, block_coeff, n, first, 1)
            IF (do_derivs) THEN
               CALL cp_fm_create(block_derivs, fm_struct_tmp, name="rotated orbital derivatives")
               CALL cp_fm_to_fm(derivs, block_derivs, n, first, 1)
               CALL calculate_subspace_eigenvalues(block_coeff, ks_matrix, &
                                                   evals_arg=mo_set%eigenvalues(first:first + n - 1), &
                                                   do_rotation=.TRUE., co_rotate=block_derivs)
               CALL cp_fm_to_fm(block_derivs, derivs, n, 1, first)
               CALL cp_fm_release(block_derivs)
            ELSE
               CALL calculate_subspace_eigenvalues(block_coeff, ks_matrix, &
                                                   evals_arg=mo_set%eigenvalues(first:first + n - 1), &
                                                   do_rotation=.TRUE.)
            END IF
            CALL cp_fm_struct_release(fm_struct_tmp)
            CALL cp_fm_to_fm(block_coeff, mo_set%mo_coeff, n, 1, first)
            CALL cp_fm_release(block_coeff)
         END DO
         IF (do_derivs) THEN
            CALL copy_fm_to_dbcsr(derivs, mo_derivs)
            CALL cp_fm_release(derivs)
         END IF
         IF (mo_set%use_mo_coeff_b) CALL copy_fm_to_dbcsr(mo_set%mo_coeff, mo_set%mo_coeff_b)
         rotated = .TRUE.
      END IF

      CALL timestop(handle)

   END SUBROUTINE make_mo_set_canonical

END MODULE qs_mo_methods
