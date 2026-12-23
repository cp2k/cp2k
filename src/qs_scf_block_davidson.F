!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief module that contains the algorithms to perform an iterative
!>         diagonalization by the block-Davidson approach
!>         P. Blaha, et al J. Comp. Physics, 229, (2010), 453-460
!>         Iterative diagonalization in augmented plane wave based
!>         methods in electronic structure calculations
!> \par History
!>      05.2011 created [MI]
!> \author MI
! **************************************************************************************************
MODULE qs_scf_block_davidson

   USE cp_cfm_basic_linalg,             ONLY: cp_cfm_column_scale,&
                                              cp_cfm_contract_AB_diag,&
                                              cp_cfm_gemm,&
                                              cp_cfm_scale_and_add,&
                                              cp_cfm_triangular_multiply,&
                                              cp_cfm_vectorsnorm
   USE cp_cfm_cholesky,                 ONLY: cp_cfm_cholesky_decompose
   USE cp_cfm_diag,                     ONLY: cp_cfm_geeig
   USE cp_cfm_types,                    ONLY: cp_cfm_create,&
                                              cp_cfm_get_submatrix,&
                                              cp_cfm_release,&
                                              cp_cfm_set_all,&
                                              cp_cfm_set_submatrix,&
                                              cp_cfm_to_cfm,&
                                              cp_cfm_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_add, dbcsr_copy, dbcsr_create, dbcsr_get_info, dbcsr_init_p, &
        dbcsr_iterator_blocks_left, dbcsr_iterator_next_block, dbcsr_iterator_start, &
        dbcsr_iterator_stop, dbcsr_iterator_type, dbcsr_multiply, dbcsr_release_p, dbcsr_type, &
        dbcsr_type_no_symmetry, dbcsr_type_symmetric
   USE cp_dbcsr_contrib,                ONLY: dbcsr_get_diag,&
                                              dbcsr_scale_by_vector
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm,&
                                              copy_fm_to_dbcsr,&
                                              cp_dbcsr_m_by_n_from_row_template,&
                                              cp_dbcsr_m_by_n_from_template,&
                                              cp_dbcsr_sm_fm_multiply
   USE cp_fm_basic_linalg,              ONLY: cp_fm_column_scale,&
                                              cp_fm_contract_AB_diag,&
                                              cp_fm_row_scale,&
                                              cp_fm_scale_and_add,&
                                              cp_fm_symm,&
                                              cp_fm_transpose,&
                                              cp_fm_triangular_invert,&
                                              cp_fm_uplo_to_full
   USE cp_fm_cholesky,                  ONLY: cp_fm_cholesky_decompose,&
                                              cp_fm_cholesky_restore
   USE cp_fm_diag,                      ONLY: choose_eigv_solver,&
                                              cp_fm_geeig_canon
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_diag,&
                                              cp_fm_release,&
                                              cp_fm_set_all,&
                                              cp_fm_to_fm,&
                                              cp_fm_to_fm_submat,&
                                              cp_fm_type,&
                                              cp_fm_vectorsnorm
   USE kinds,                           ONLY: dp
   USE machine,                         ONLY: m_walltime
   USE mathconstants,                   ONLY: z_one,&
                                              z_zero
   USE message_passing,                 ONLY: mp_comm_type
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE preconditioner,                  ONLY: apply_preconditioner
   USE preconditioner_types,            ONLY: preconditioner_type
   USE qs_block_davidson_types,         ONLY: davidson_type
   USE qs_mo_types,                     ONLY: get_mo_set,&
                                              mo_set_type
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'qs_scf_block_davidson'

   ! The normalised vectors of the extended space [C, Z] count as almost linearly dependent if the
   ! part of one vector that is orthogonal to the vectors before it has a squared length below this
   ! value. Then the directions in which the overlap matrix of the vectors has an eigenvalue below
   ! this value are left out.
   REAL(KIND=dp), PARAMETER, PRIVATE :: linear_dependency_threshold = 1.0E-5_dp

   PUBLIC :: generate_extended_space, generate_extended_space_c, generate_extended_space_sparse

CONTAINS

! **************************************************************************************************
!> \brief ...
!> \param bdav_env ...
!> \param mo_set ...
!> \param matrix_h ...
!> \param matrix_s ...
!> \param output_unit ...
!> \param preconditioner ...
! **************************************************************************************************
   SUBROUTINE generate_extended_space(bdav_env, mo_set, matrix_h, matrix_s, output_unit, &
                                      preconditioner)

      TYPE(davidson_type)                                :: bdav_env
      TYPE(mo_set_type), INTENT(IN)                      :: mo_set
      TYPE(dbcsr_type), POINTER                          :: matrix_h, matrix_s
      INTEGER, INTENT(IN)                                :: output_unit
      TYPE(preconditioner_type), OPTIONAL, POINTER       :: preconditioner

      CHARACTER(LEN=*), PARAMETER :: routineN = 'generate_extended_space'

      INTEGER :: handle, homo, i_first, i_last, imo, iter, j, jj, max_iter, n, nao, nmat, nmat2, &
         nmo, nmo_converged, nmo_not_converged, nset, nset_conv, nset_not_conv
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: iconv, inotconv
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: iconv_set, inotconv_set
      LOGICAL                                            :: converged, do_apply_preconditioner
      REAL(dp)                                           :: lambda, max_norm, min_norm, t1, t2
      REAL(dp), ALLOCATABLE, DIMENSION(:)                :: ritz_coeff, vnorm
      REAL(dp), DIMENSION(:), POINTER                    :: eig_not_conv, eigenvalues, evals
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct_tmp
      TYPE(cp_fm_type)                                   :: c_conv, c_notconv, c_out, h_block, h_fm, &
                                                            m_hc, m_sc, m_tmp, mt_tmp, s_block, &
                                                            s_fm, v_block, w_block
      TYPE(cp_fm_type), POINTER                          :: c_pz, c_z, mo_coeff
      TYPE(dbcsr_type), POINTER                          :: mo_coeff_b

      CALL timeset(routineN, handle)

      NULLIFY (mo_coeff, mo_coeff_b, eigenvalues)

      do_apply_preconditioner = .FALSE.
      IF (PRESENT(preconditioner)) do_apply_preconditioner = .TRUE.
      CALL get_mo_set(mo_set=mo_set, mo_coeff=mo_coeff, mo_coeff_b=mo_coeff_b, eigenvalues=eigenvalues, &
                      nao=nao, nmo=nmo, homo=homo)
      IF (do_apply_preconditioner) THEN
         max_iter = bdav_env%max_iter
      ELSE
         max_iter = 1
      END IF

      NULLIFY (c_z, c_pz)
      NULLIFY (evals, eig_not_conv)
      t1 = m_walltime()
      IF (output_unit > 0) THEN
         WRITE (output_unit, "(T15,A,T23,A,T36,A,T49,A,T60,A,/,T8,A)") &
            " Cycle ", " conv. MOS ", " B2MAX ", " B2MIN ", " Time", REPEAT("-", 60)
      END IF

      ALLOCATE (iconv(nmo))
      ALLOCATE (inotconv(nmo))
      ALLOCATE (ritz_coeff(nmo))
      ALLOCATE (vnorm(nmo))

      converged = .FALSE.
      DO iter = 1, max_iter

         ! compute Ritz values
         CALL cp_fm_create(m_hc, mo_coeff%matrix_struct, name="hc")
         CALL cp_dbcsr_sm_fm_multiply(matrix_h, mo_coeff, m_hc, nmo)
         CALL cp_fm_create(m_sc, mo_coeff%matrix_struct, name="sc")
         CALL cp_dbcsr_sm_fm_multiply(matrix_s, mo_coeff, m_sc, nmo)

         CALL cp_fm_contract_AB_diag(mo_coeff, m_hc, ritz_coeff)

         ! Check for converged eigenvectors
         c_z => bdav_env%matrix_z
         c_pz => bdav_env%matrix_pz
         CALL cp_fm_to_fm(m_sc, c_z)
         CALL cp_fm_column_scale(c_z, ritz_coeff)
         CALL cp_fm_scale_and_add(-1.0_dp, c_z, 1.0_dp, m_hc)
         CALL cp_fm_vectorsnorm(c_z, vnorm)

         nmo_converged = 0
         nmo_not_converged = 0
         max_norm = 0.0_dp
         min_norm = 1.e10_dp
         DO imo = 1, nmo
            max_norm = MAX(max_norm, vnorm(imo))
            min_norm = MIN(min_norm, vnorm(imo))
         END DO
         iconv = 0
         inotconv = 0
         DO imo = 1, nmo
            IF (vnorm(imo) <= bdav_env%eps_iter) THEN
               nmo_converged = nmo_converged + 1
               iconv(nmo_converged) = imo
            ELSE
               nmo_not_converged = nmo_not_converged + 1
               inotconv(nmo_not_converged) = imo
            END IF
         END DO

         IF (nmo_converged > 0) THEN
            ALLOCATE (iconv_set(nmo_converged, 2))
            ALLOCATE (inotconv_set(nmo_not_converged, 2))
            i_last = iconv(1)
            nset = 0
            DO j = 1, nmo_converged
               imo = iconv(j)

               IF (imo == i_last + 1) THEN
                  i_last = imo
                  iconv_set(nset, 2) = imo
               ELSE
                  i_last = imo
                  nset = nset + 1
                  iconv_set(nset, 1) = imo
                  iconv_set(nset, 2) = imo
               END IF
            END DO
            nset_conv = nset

            i_last = inotconv(1)
            nset = 0
            DO j = 1, nmo_not_converged
               imo = inotconv(j)

               IF (imo == i_last + 1) THEN
                  i_last = imo
                  inotconv_set(nset, 2) = imo
               ELSE
                  i_last = imo
                  nset = nset + 1
                  inotconv_set(nset, 1) = imo
                  inotconv_set(nset, 2) = imo
               END IF
            END DO
            nset_not_conv = nset
            CALL cp_fm_release(m_sc)
            CALL cp_fm_release(m_hc)
            NULLIFY (c_z, c_pz)
         END IF

         IF (REAL(nmo_converged, dp)/REAL(nmo, dp) > bdav_env%conv_percent) THEN
            converged = .TRUE.
            DEALLOCATE (iconv_set)
            DEALLOCATE (inotconv_set)
            t2 = m_walltime()
            IF (output_unit > 0) THEN
               WRITE (output_unit, '(T16,I5,T24,I6,T33,E12.4,2x,E12.4,T60,F8.3)') &
                  iter, nmo_converged, max_norm, min_norm, t2 - t1

               WRITE (output_unit, *) " Reached convergence in ", iter, &
                  " Davidson iterations"
            END IF

            EXIT
         END IF

         IF (nmo_converged > 0) THEN
            CALL cp_fm_struct_create(fm_struct_tmp, nrow_global=nao, ncol_global=nao, &
                                     context=mo_coeff%matrix_struct%context, &
                                     para_env=mo_coeff%matrix_struct%para_env)
            !allocate h_fm
            CALL cp_fm_create(h_fm, fm_struct_tmp, name="matrix_tmp")
            !allocate s_fm
            CALL cp_fm_create(s_fm, fm_struct_tmp, name="matrix_tmp")
            !copy matrix_h in h_fm
            CALL copy_dbcsr_to_fm(matrix_h, h_fm)
            CALL cp_fm_uplo_to_full(h_fm, s_fm)

            !copy matrix_s in s_fm
!        CALL cp_fm_set_all(s_fm,0.0_dp)
            CALL copy_dbcsr_to_fm(matrix_s, s_fm)

            !allocate c_out
            CALL cp_fm_create(c_out, fm_struct_tmp, name="matrix_tmp")
            ! set c_out to zero
            CALL cp_fm_set_all(c_out, 0.0_dp)
            CALL cp_fm_struct_release(fm_struct_tmp)

            !allocate c_conv
            CALL cp_fm_struct_create(fm_struct_tmp, nrow_global=nao, ncol_global=nmo_converged, &
                                     context=mo_coeff%matrix_struct%context, &
                                     para_env=mo_coeff%matrix_struct%para_env)
            CALL cp_fm_create(c_conv, fm_struct_tmp, name="c_conv")
            CALL cp_fm_set_all(c_conv, 0.0_dp)
            !allocate m_tmp
            CALL cp_fm_create(m_tmp, fm_struct_tmp, name="m_tmp_nxmc")
            CALL cp_fm_struct_release(fm_struct_tmp)
         END IF

         !allocate c_notconv
         CALL cp_fm_struct_create(fm_struct_tmp, nrow_global=nao, ncol_global=nmo_not_converged, &
                                  context=mo_coeff%matrix_struct%context, &
                                  para_env=mo_coeff%matrix_struct%para_env)
         CALL cp_fm_create(c_notconv, fm_struct_tmp, name="c_notconv")
         CALL cp_fm_set_all(c_notconv, 0.0_dp)
         IF (nmo_converged > 0) THEN
            CALL cp_fm_create(m_hc, fm_struct_tmp, name="m_hc")
            CALL cp_fm_create(m_sc, fm_struct_tmp, name="m_sc")
            !allocate c_z
            ALLOCATE (c_z, c_pz)
            CALL cp_fm_create(c_z, fm_struct_tmp, name="c_z")
            CALL cp_fm_create(c_pz, fm_struct_tmp, name="c_pz")
            CALL cp_fm_set_all(c_z, 0.0_dp)

            ! sum contributions to c_out
            jj = 1
            DO j = 1, nset_conv
               i_first = iconv_set(j, 1)
               i_last = iconv_set(j, 2)
               n = i_last - i_first + 1
               CALL cp_fm_to_fm_submat(mo_coeff, c_conv, nao, n, 1, i_first, 1, jj)
               jj = jj + n
            END DO
            CALL cp_fm_symm('L', 'U', nao, nmo_converged, 1.0_dp, s_fm, c_conv, 0.0_dp, m_tmp)
            CALL parallel_gemm('N', 'T', nao, nao, nmo_converged, 1.0_dp, m_tmp, m_tmp, 0.0_dp, c_out)

            ! project c_out out of H
            lambda = 100.0_dp*ABS(eigenvalues(homo))
            CALL cp_fm_scale_and_add(lambda, c_out, 1.0_dp, h_fm)
            CALL cp_fm_release(m_tmp)
            CALL cp_fm_release(h_fm)

         END IF

         !allocate m_tmp
         CALL cp_fm_create(m_tmp, fm_struct_tmp, name="m_tmp_nxm")
         CALL cp_fm_struct_release(fm_struct_tmp)
         IF (nmo_converged > 0) THEN
            ALLOCATE (eig_not_conv(nmo_not_converged))
            jj = 1
            DO j = 1, nset_not_conv
               i_first = inotconv_set(j, 1)
               i_last = inotconv_set(j, 2)
               n = i_last - i_first + 1
               CALL cp_fm_to_fm_submat(mo_coeff, c_notconv, nao, n, 1, i_first, 1, jj)
               eig_not_conv(jj:jj + n - 1) = ritz_coeff(i_first:i_last)
               jj = jj + n
            END DO
            CALL parallel_gemm('N', 'N', nao, nmo_not_converged, nao, 1.0_dp, c_out, c_notconv, 0.0_dp, m_hc)
            CALL cp_fm_symm('L', 'U', nao, nmo_not_converged, 1.0_dp, s_fm, c_notconv, 0.0_dp, m_sc)
            ! extend suspace using only the not converged vectors
            CALL cp_fm_to_fm(m_sc, m_tmp)
            CALL cp_fm_column_scale(m_tmp, eig_not_conv)
            CALL cp_fm_scale_and_add(-1.0_dp, m_tmp, 1.0_dp, m_hc)
            DEALLOCATE (eig_not_conv)
            CALL cp_fm_to_fm(m_tmp, c_z)
         ELSE
            CALL cp_fm_to_fm(mo_coeff, c_notconv)
         END IF

         !preconditioner
         IF (do_apply_preconditioner) THEN
            IF (preconditioner%in_use /= 0) THEN
               CALL apply_preconditioner(preconditioner, c_z, c_pz)
            ELSE
               CALL cp_fm_to_fm(c_z, c_pz)
            END IF
         ELSE
            CALL cp_fm_to_fm(c_z, c_pz)
         END IF
         CALL cp_fm_release(m_tmp)

         CALL cp_fm_struct_create(fm_struct_tmp, nrow_global=nmo_not_converged, ncol_global=nmo_not_converged, &
                                  context=mo_coeff%matrix_struct%context, &
                                  para_env=mo_coeff%matrix_struct%para_env)

         CALL cp_fm_create(m_tmp, fm_struct_tmp, name="m_tmp_mxm")
         CALL cp_fm_create(mt_tmp, fm_struct_tmp, name="mt_tmp_mxm")
         CALL cp_fm_struct_release(fm_struct_tmp)

         nmat = nmo_not_converged
         nmat2 = 2*nmo_not_converged
         CALL cp_fm_struct_create(fm_struct_tmp, nrow_global=nmat2, ncol_global=nmat2, &
                                  context=mo_coeff%matrix_struct%context, &
                                  para_env=mo_coeff%matrix_struct%para_env)

         CALL cp_fm_create(s_block, fm_struct_tmp, name="sb")
         CALL cp_fm_create(h_block, fm_struct_tmp, name="hb")
         CALL cp_fm_create(v_block, fm_struct_tmp, name="vb")
         CALL cp_fm_create(w_block, fm_struct_tmp, name="wb")
         ALLOCATE (evals(nmat2))

         CALL cp_fm_struct_release(fm_struct_tmp)

         ! orthogonalise the preconditioned correction vectors Z to the not converged MOs
         CALL parallel_gemm('T', 'N', nmat, nmat, nao, 1.0_dp, m_sc, c_pz, 0.0_dp, m_tmp)
         CALL parallel_gemm('N', 'N', nao, nmat, nmat, -1.0_dp, c_notconv, m_tmp, 1.0_dp, c_pz)

         ! compute CSC
         CALL parallel_gemm('T', 'N', nmat, nmat, nao, 1.0_dp, c_notconv, m_sc, 0.0_dp, m_tmp)
         CALL cp_fm_to_fm_submat(m_tmp, s_block, nmat, nmat, 1, 1, 1, 1)

         ! compute CHC
         CALL parallel_gemm('T', 'N', nmat, nmat, nao, 1.0_dp, c_notconv, m_hc, 0.0_dp, m_tmp)
         CALL cp_fm_to_fm_submat(m_tmp, h_block, nmat, nmat, 1, 1, 1, 1)

         ! compute ZSC
         CALL parallel_gemm('T', 'N', nmat, nmat, nao, 1.0_dp, c_pz, m_sc, 0.0_dp, m_tmp)
         CALL cp_fm_to_fm_submat(m_tmp, s_block, nmat, nmat, 1, 1, 1 + nmat, 1)
         CALL cp_fm_transpose(m_tmp, mt_tmp)
         CALL cp_fm_to_fm_submat(mt_tmp, s_block, nmat, nmat, 1, 1, 1, 1 + nmat)
         ! compute ZHC
         CALL parallel_gemm('T', 'N', nmat, nmat, nao, 1.0_dp, c_pz, m_hc, 0.0_dp, m_tmp)
         CALL cp_fm_to_fm_submat(m_tmp, h_block, nmat, nmat, 1, 1, 1 + nmat, 1)
         CALL cp_fm_transpose(m_tmp, mt_tmp)
         CALL cp_fm_to_fm_submat(mt_tmp, h_block, nmat, nmat, 1, 1, 1, 1 + nmat)

         CALL cp_fm_release(mt_tmp)

         ! reuse m_sc and m_hc to computr HZ and SZ
         IF (nmo_converged > 0) THEN
            CALL parallel_gemm('N', 'N', nao, nmat, nao, 1.0_dp, c_out, c_pz, 0.0_dp, m_hc)
            CALL cp_fm_symm('L', 'U', nao, nmo_not_converged, 1.0_dp, s_fm, c_pz, 0.0_dp, m_sc)

            CALL cp_fm_release(c_out)
            CALL cp_fm_release(c_conv)
            CALL cp_fm_release(s_fm)
         ELSE
            CALL cp_dbcsr_sm_fm_multiply(matrix_h, c_pz, m_hc, nmo)
            CALL cp_dbcsr_sm_fm_multiply(matrix_s, c_pz, m_sc, nmo)
         END IF

         ! compute ZSZ
         CALL parallel_gemm('T', 'N', nmat, nmat, nao, 1.0_dp, c_pz, m_sc, 0.0_dp, m_tmp)
         CALL cp_fm_to_fm_submat(m_tmp, s_block, nmat, nmat, 1, 1, 1 + nmat, 1 + nmat)
         ! compute ZHZ
         CALL parallel_gemm('T', 'N', nmat, nmat, nao, 1.0_dp, c_pz, m_hc, 0.0_dp, m_tmp)
         CALL cp_fm_to_fm_submat(m_tmp, h_block, nmat, nmat, 1, 1, 1 + nmat, 1 + nmat)

         CALL cp_fm_release(m_sc)

         ! solution of the reduced eigenvalues problem
         CALL reduce_extended_space(s_block, h_block, v_block, w_block, evals, nmat2)

         ! extract egenvectors
         CALL cp_fm_to_fm_submat(v_block, m_tmp, nmat, nmat, 1, 1, 1, 1)
         CALL parallel_gemm('N', 'N', nao, nmat, nmat, 1.0_dp, c_notconv, m_tmp, 0.0_dp, m_hc)
         CALL cp_fm_to_fm_submat(v_block, m_tmp, nmat, nmat, 1 + nmat, 1, 1, 1)
         CALL parallel_gemm('N', 'N', nao, nmat, nmat, 1.0_dp, c_pz, m_tmp, 1.0_dp, m_hc)

         CALL cp_fm_release(m_tmp)

         CALL cp_fm_release(c_notconv)
         CALL cp_fm_release(s_block)
         CALL cp_fm_release(h_block)
         CALL cp_fm_release(w_block)
         CALL cp_fm_release(v_block)

         IF (nmo_converged > 0) THEN
            CALL cp_fm_release(c_z)
            CALL cp_fm_release(c_pz)
            DEALLOCATE (c_z, c_pz)
            jj = 1
            DO j = 1, nset_not_conv
               i_first = inotconv_set(j, 1)
               i_last = inotconv_set(j, 2)
               n = i_last - i_first + 1
               CALL cp_fm_to_fm_submat(m_hc, mo_coeff, nao, n, 1, jj, 1, i_first)
               eigenvalues(i_first:i_last) = evals(jj:jj + n - 1)
               jj = jj + n
            END DO
            DEALLOCATE (iconv_set)
            DEALLOCATE (inotconv_set)
         ELSE
            CALL cp_fm_to_fm(m_hc, mo_coeff)
            eigenvalues(1:nmo) = evals(1:nmo)
         END IF
         DEALLOCATE (evals)

         CALL cp_fm_release(m_hc)

         CALL copy_fm_to_dbcsr(mo_coeff, mo_coeff_b) !fm->dbcsr

         t2 = m_walltime()
         IF (output_unit > 0) THEN
            WRITE (output_unit, '(T16,I5,T24,I6,T33,E12.4,2x,E12.4,T60,F8.3)') &
               iter, nmo_converged, max_norm, min_norm, t2 - t1
         END IF
         t1 = m_walltime()

      END DO ! iter

      DEALLOCATE (iconv)
      DEALLOCATE (inotconv)
      DEALLOCATE (ritz_coeff)
      DEALLOCATE (vnorm)

      CALL timestop(handle)
   END SUBROUTINE generate_extended_space

! **************************************************************************************************
!> \brief iterative diagonalization by the block-Davidson approach for one
!>        complex K point; complex counterpart of generate_extended_space
!> \param bdav_env Davidson settings of this channel
!> \param mos MO pair of this K point: mos(1) real part, mos(2) imaginary part
!> \param matrix_h complex Kohn-Sham matrix H(k) in full storage
!> \param matrix_s complex overlap matrix S(k) in full storage
!> \param output_unit unit for the Davidson iteration log
!> \param eps_iter convergence threshold for the residual norm of the occupied
!>        MOS of this step
!> \param eps_iter_empty threshold for the unoccupied MOS, identical to
!>        eps_iter unless the driver relaxed it with EPS_ADAPT
!> \param preconditioner complex K-point preconditioner
!> \note K-point MOs have no sparse dbcsr copy (mo_coeff_b). This routine does
!>       not update mo_coeff_b.
! **************************************************************************************************
   SUBROUTINE generate_extended_space_c(bdav_env, mos, matrix_h, matrix_s, output_unit, &
                                        eps_iter, eps_iter_empty, preconditioner)

      TYPE(davidson_type)                                :: bdav_env
      TYPE(mo_set_type), INTENT(INOUT)                   :: mos
      TYPE(cp_cfm_type), INTENT(IN)                      :: matrix_h, matrix_s
      INTEGER, INTENT(IN)                                :: output_unit
      REAL(KIND=dp), INTENT(IN)                          :: eps_iter, eps_iter_empty
      TYPE(preconditioner_type), OPTIONAL, POINTER       :: preconditioner

      CHARACTER(LEN=*), PARAMETER :: routineN = 'generate_extended_space_c'
      REAL(KIND=dp), PARAMETER                           :: eps_exhaust = 1.0E-12_dp, &
                                                            occ_tol = 1.0E-3_dp

      COMPLEX(KIND=dp)                                   :: lambda_c
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: scaling
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: colbuf, submat_buffer
      INTEGER :: handle, homo, i_first, i_last, imo, info, iter, j, jj, max_iter, n, nao, ncol_z, &
         nmat, nmat2, nmo, nmo_converged, nmo_not_converged, nset, nset_conv, nset_not_conv
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: iconv, inotconv
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: iconv_set, inotconv_set
      LOGICAL                                            :: converged, do_apply_preconditioner, &
                                                            exhausted
      REAL(KIND=dp)                                      :: eps_iter_col, lambda, max_norm, &
                                                            min_norm, t1, t2
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: ritz_coeff, vnorm, vnorm_pz
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eig_not_conv, eigenvalues, evals, &
                                                            occupation
      TYPE(cp_cfm_type)                                  :: c_conv, c_mz, c_new, c_notconv, c_out, &
                                                            c_pzo, c_pzw, c_z, h_block, h_fm, &
                                                            m_hc, m_sc, m_tmp, s_block, v_block, &
                                                            w_block
      TYPE(cp_cfm_type), POINTER                         :: cmo
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct_tmp

! an occupation below this carries no weight in the density (it sits
! beyond the thermal smearing tail) and may converge at the relaxed
! empty threshold

! empirical floor for declaring a correction vector numerically zero: the
! vectors are normalized to one, double-precision roundoff sits near 1e-16,
! and the threshold errs towards bailing out early (the fallback is an
! exact diagonalization). Not taken from any reference implementation.

      CALL timeset(routineN, handle)

      NULLIFY (eigenvalues, evals, eig_not_conv, cmo, occupation, fm_struct_tmp)

      do_apply_preconditioner = .FALSE.
      IF (PRESENT(preconditioner)) do_apply_preconditioner = .TRUE.
      CALL get_mo_set(mo_set=mos, cmo_coeff=cmo, eigenvalues=eigenvalues, &
                      occupation_numbers=occupation, nao=nao, nmo=nmo, homo=homo)
      IF (do_apply_preconditioner) THEN
         max_iter = bdav_env%max_iter
      ELSE
         max_iter = 1
      END IF

      t1 = m_walltime()
      IF (output_unit > 0) THEN
         WRITE (output_unit, "(T15,A,T23,A,T36,A,T49,A,T60,A,/,T8,A)") &
            " Cycle ", " conv. MOS ", " B2MAX ", " B2MIN ", " Time", REPEAT("-", 60)
      END IF

      ALLOCATE (iconv(nmo))
      ALLOCATE (inotconv(nmo))
      ALLOCATE (ritz_coeff(nmo))
      ALLOCATE (vnorm(nmo))

      converged = .FALSE.
      exhausted = .FALSE.
      DO iter = 1, max_iter

         ! compute Ritz values
         CALL cp_cfm_create(m_hc, cmo%matrix_struct, name="hc")
         CALL cp_cfm_gemm('N', 'N', nao, nmo, nao, z_one, matrix_h, cmo, z_zero, m_hc)
         CALL cp_cfm_create(m_sc, cmo%matrix_struct, name="sc")
         CALL cp_cfm_gemm('N', 'N', nao, nmo, nao, z_one, matrix_s, cmo, z_zero, m_sc)

         CALL cp_cfm_contract_AB_diag(cmo, m_hc, ritz_coeff)

         ! Check for converged eigenvectors: residual C_z = S*C*diag(ritz) - H*C
         CALL cp_cfm_create(c_z, cmo%matrix_struct, name="z")
         CALL cp_cfm_to_cfm(m_sc, c_z)
         IF (ALLOCATED(scaling)) DEALLOCATE (scaling)
         ALLOCATE (scaling(nmo))
         scaling(:) = CMPLX(ritz_coeff, 0.0_dp, KIND=dp)
         CALL cp_cfm_column_scale(c_z, scaling)
         CALL cp_cfm_scale_and_add(-z_one, c_z, z_one, m_hc)
         CALL cp_cfm_vectorsnorm(c_z, vnorm)

         nmo_converged = 0
         nmo_not_converged = 0
         max_norm = 0.0_dp
         min_norm = 1.e10_dp
         DO imo = 1, nmo
            max_norm = MAX(max_norm, vnorm(imo))
            min_norm = MIN(min_norm, vnorm(imo))
         END DO
         iconv = 0
         inotconv = 0
         DO imo = 1, nmo
            ! the relaxed threshold applies to the UNOCCUPIED manifold only:
            ! under smearing the MOS above the HOMO can still carry weight and
            ! leak their residual into the density, so the occupation decides,
            ! not the HOMO index
            IF (occupation(imo) < occ_tol) THEN
               eps_iter_col = eps_iter_empty
            ELSE
               eps_iter_col = eps_iter
            END IF
            IF (vnorm(imo) <= eps_iter_col) THEN
               nmo_converged = nmo_converged + 1
               iconv(nmo_converged) = imo
            ELSE
               nmo_not_converged = nmo_not_converged + 1
               inotconv(nmo_not_converged) = imo
            END IF
         END DO

         ! the iter > 1 gate below blocks the exit when EVERY column passes
         ! the entering check at iter == 1. With no unconverged column there
         ! is no correction to rotate with. The reduced problem further down
         ! would be zero-dimensional, and this head's nmo-wide residual
         ! matrices would be released for nothing by the packing block below.
         ! Reclassify all columns as unconverged so the call still performs
         ! the required one Rayleigh-Ritz rotation under the current
         ! operator: the zero-converged branch reuses the head matrices
         ! directly. At iter > 1 the same situation exits legitimately above,
         ! hence the iter guard
         IF (iter == 1 .AND. nmo_not_converged == 0) THEN
            nmo_not_converged = nmo
            nmo_converged = 0
            iconv = 0
            DO imo = 1, nmo
               inotconv(imo) = imo
            END DO
         END IF

         IF (nmo_converged > 0) THEN
            ALLOCATE (iconv_set(nmo_converged, 2))
            ALLOCATE (inotconv_set(nmo_not_converged, 2))
            i_last = iconv(1)
            nset = 0
            DO j = 1, nmo_converged
               imo = iconv(j)

               IF (imo == i_last + 1) THEN
                  i_last = imo
                  iconv_set(nset, 2) = imo
               ELSE
                  i_last = imo
                  nset = nset + 1
                  iconv_set(nset, 1) = imo
                  iconv_set(nset, 2) = imo
               END IF
            END DO
            nset_conv = nset

            i_last = inotconv(1)
            nset = 0
            DO j = 1, nmo_not_converged
               imo = inotconv(j)

               IF (imo == i_last + 1) THEN
                  i_last = imo
                  inotconv_set(nset, 2) = imo
               ELSE
                  i_last = imo
                  nset = nset + 1
                  inotconv_set(nset, 1) = imo
                  inotconv_set(nset, 2) = imo
               END IF
            END DO
            nset_not_conv = nset
            CALL cp_cfm_release(m_sc)
            CALL cp_cfm_release(m_hc)
            CALL cp_cfm_release(c_z)
         END IF

         ! the convergence check runs at the head of a cycle and probes the
         ! ENTERING MOS. Requiring iter > 1 enforces one Rayleigh-Ritz rotation
         ! under the current operator per call. Exiting on the entry check
         ! alone would return the MOS unchanged, the density unchanged, and an
         ! outer SCF convergence measure of exactly zero. The SCF then stops
         ! at whatever the previous step left, which masquerades as
         ! convergence whenever the threshold is looser than the entering
         ! residual
         IF (iter > 1 .AND. REAL(nmo_converged, dp)/REAL(nmo, dp) > bdav_env%conv_percent) THEN
            converged = .TRUE.
            DEALLOCATE (iconv_set)
            DEALLOCATE (inotconv_set)
            t2 = m_walltime()
            IF (output_unit > 0) THEN
               WRITE (output_unit, '(T16,I5,T24,I6,T33,E12.4,2x,E12.4,T60,F8.3)') &
                  iter, nmo_converged, max_norm, min_norm, t2 - t1

               WRITE (output_unit, *) " Reached convergence in ", iter, &
                  " Davidson iterations"
            END IF

            EXIT
         END IF

         ncol_z = nmo_not_converged

         IF (nmo_converged > 0) THEN
            ! dense copy of H, shifted below by the projector onto the converged space
            CALL cp_fm_struct_create(fm_struct_tmp, nrow_global=nao, ncol_global=nao, &
                                     context=cmo%matrix_struct%context, &
                                     para_env=cmo%matrix_struct%para_env)
            CALL cp_cfm_create(h_fm, fm_struct_tmp, name="hf")
            CALL cp_cfm_create(c_out, fm_struct_tmp, name="cout")
            CALL cp_fm_struct_release(fm_struct_tmp)
            CALL cp_cfm_to_cfm(matrix_h, h_fm)

            ! projector P = (S*C_conv)*(S*C_conv)^H
            CALL cp_fm_struct_create(fm_struct_tmp, nrow_global=nao, ncol_global=nmo_converged, &
                                     context=cmo%matrix_struct%context, &
                                     para_env=cmo%matrix_struct%para_env)
            CALL cp_cfm_create(c_conv, fm_struct_tmp, name="cconv")
            CALL cp_cfm_create(m_tmp, fm_struct_tmp, name="scconv")
            CALL cp_fm_struct_release(fm_struct_tmp)
            jj = 1
            DO j = 1, nset_conv
               i_first = iconv_set(j, 1)
               i_last = iconv_set(j, 2)
               n = i_last - i_first + 1
               ALLOCATE (submat_buffer(nao, n))
               CALL cp_cfm_get_submatrix(cmo, submat_buffer, start_row=1, start_col=i_first, &
                                         n_rows=nao, n_cols=n)
               CALL cp_cfm_set_submatrix(c_conv, submat_buffer, start_row=1, start_col=jj)
               DEALLOCATE (submat_buffer)
               jj = jj + n
            END DO
            CALL cp_cfm_gemm('N', 'N', nao, nmo_converged, nao, z_one, matrix_s, c_conv, &
                             z_zero, m_tmp)
            CALL cp_cfm_gemm('N', 'C', nao, nao, nmo_converged, z_one, m_tmp, m_tmp, z_zero, c_out)
            CALL cp_cfm_release(m_tmp)
            CALL cp_cfm_release(c_conv)

            ! project c_out out of H
            lambda = 100.0_dp*ABS(eigenvalues(homo))
            lambda_c = CMPLX(lambda, 0.0_dp, KIND=dp)
            CALL cp_cfm_scale_and_add(z_one, h_fm, lambda_c, c_out)
         END IF

         ! gather the not converged MOs
         CALL cp_fm_struct_create(fm_struct_tmp, nrow_global=nao, ncol_global=ncol_z, &
                                  context=cmo%matrix_struct%context, &
                                  para_env=cmo%matrix_struct%para_env)
         CALL cp_cfm_create(c_notconv, fm_struct_tmp, name="c_notconv")
         CALL cp_fm_struct_release(fm_struct_tmp)

         IF (nmo_converged > 0) THEN
            ! m_hc/m_sc/c_z are recreated with the ncol_z column count
            CALL cp_fm_struct_create(fm_struct_tmp, nrow_global=nao, ncol_global=ncol_z, &
                                     context=cmo%matrix_struct%context, &
                                     para_env=cmo%matrix_struct%para_env)
            CALL cp_cfm_create(m_hc, fm_struct_tmp, name="m_hc")
            CALL cp_cfm_create(m_sc, fm_struct_tmp, name="m_sc")
            CALL cp_cfm_create(c_z, fm_struct_tmp, name="c_z")
            CALL cp_fm_struct_release(fm_struct_tmp)

            ALLOCATE (eig_not_conv(ncol_z))
            jj = 1
            DO j = 1, nset_not_conv
               i_first = inotconv_set(j, 1)
               i_last = inotconv_set(j, 2)
               n = i_last - i_first + 1
               ALLOCATE (submat_buffer(nao, n))
               CALL cp_cfm_get_submatrix(cmo, submat_buffer, start_row=1, start_col=i_first, &
                                         n_rows=nao, n_cols=n)
               CALL cp_cfm_set_submatrix(c_notconv, submat_buffer, start_row=1, start_col=jj)
               DEALLOCATE (submat_buffer)
               eig_not_conv(jj:jj + n - 1) = ritz_coeff(i_first:i_last)
               jj = jj + n
            END DO
            ! extend the subspace using only the not converged vectors
            CALL cp_cfm_gemm('N', 'N', nao, ncol_z, nao, z_one, h_fm, c_notconv, z_zero, m_hc)
            CALL cp_cfm_gemm('N', 'N', nao, ncol_z, nao, z_one, matrix_s, c_notconv, z_zero, m_sc)
            CALL cp_cfm_to_cfm(m_sc, c_z)
            IF (ALLOCATED(scaling)) DEALLOCATE (scaling)
            ALLOCATE (scaling(ncol_z))
            scaling(:) = CMPLX(eig_not_conv, 0.0_dp, KIND=dp)
            CALL cp_cfm_column_scale(c_z, scaling)
            CALL cp_cfm_scale_and_add(-z_one, c_z, z_one, m_hc)
            DEALLOCATE (eig_not_conv)
            ! h_fm is the shifted operator H+lambda*P, still needed for the HZ block below
         ELSE
            ! nothing frozen: c_notconv is the full set and the m_hc/m_sc/c_z matrices
            ! of the Ritz step above (nmo-wide) are reused directly
            CALL cp_cfm_to_cfm(cmo, c_notconv)
         END IF

         ! preconditioner
         CALL cp_cfm_create(c_mz, c_z%matrix_struct, name="pz")
         IF (do_apply_preconditioner) THEN
            IF (preconditioner%in_use /= 0) THEN
               IF (nmo_converged == 0) THEN
                  ! every column is unconverged, so the residual set already is
                  ! the nmo-wide input the applier contract requires: apply
                  ! directly, no scattering
                  CALL apply_preconditioner(preconditioner, c_z, c_mz)
               ELSE
                  ! the complex applier works column-wise in the MO basis of
                  ! the preconditioner construction, so the unconverged
                  ! residuals are scattered into an nmo-wide zero buffer and
                  ! gathered back. The unconverged columns move per contiguous
                  ! segment of inotconv_set. The submatrix transfers end in a
                  ! collective reduction over the matrix group, and a
                  ! column-at-a-time loop would launch one per unconverged MO
                  CALL cp_cfm_create(c_pzw, cmo%matrix_struct, name="pzw")
                  CALL cp_cfm_create(c_pzo, cmo%matrix_struct, name="pzo")
                  CALL cp_cfm_set_all(c_pzw, z_zero, z_zero)
                  ALLOCATE (colbuf(nao, ncol_z))
                  jj = 1
                  DO j = 1, nset_not_conv
                     i_first = inotconv_set(j, 1)
                     i_last = inotconv_set(j, 2)
                     n = i_last - i_first + 1
                     CALL cp_cfm_get_submatrix(c_z, colbuf(:, 1:n), n_rows=nao, n_cols=n, start_col=jj)
                     CALL cp_cfm_set_submatrix(c_pzw, colbuf(:, 1:n), n_rows=nao, n_cols=n, &
                                               start_col=i_first)
                     jj = jj + n
                  END DO
                  CALL apply_preconditioner(preconditioner, c_pzw, c_pzo)
                  jj = 1
                  DO j = 1, nset_not_conv
                     i_first = inotconv_set(j, 1)
                     i_last = inotconv_set(j, 2)
                     n = i_last - i_first + 1
                     CALL cp_cfm_get_submatrix(c_pzo, colbuf(:, 1:n), n_rows=nao, n_cols=n, &
                                               start_col=i_first)
                     CALL cp_cfm_set_submatrix(c_mz, colbuf(:, 1:n), n_rows=nao, n_cols=n, start_col=jj)
                     jj = jj + n
                  END DO
                  DEALLOCATE (colbuf)
                  CALL cp_cfm_release(c_pzw)
                  CALL cp_cfm_release(c_pzo)
               END IF
            ELSE
               CALL cp_cfm_to_cfm(c_z, c_mz)
            END IF
         ELSE
            CALL cp_cfm_to_cfm(c_z, c_mz)
         END IF

         ! normalize the correction vectors, then remove their components inside
         ! the span of the current MOS, z <- z - C*(C^H*S*z): the blocked Davidson
         ! subspace expansion of Kresse and Furthmueller (1996). This keeps the
         ! reduced S block well conditioned when a MOS is already (nearly) an
         ! eigenvector and its preconditioned residual is (nearly) parallel to it.
         ! Exhaustion: either the preconditioned correction itself, or its
         ! component outside the MOS span, can vanish by symmetry (the density
         ! keeps the little-group symmetry of the kpoint), which would make the
         ! reduced overlap block singular. Stop the iteration and finish the
         ! channel by the direct diagonalization below. The scratch of the
         ! interrupted iteration is released at the single cleanup point after
         ! the loop.
         ALLOCATE (vnorm_pz(ncol_z))
         CALL cp_cfm_vectorsnorm(c_mz, vnorm_pz)
         IF (ANY(vnorm_pz < eps_exhaust)) THEN
            exhausted = .TRUE.
         ELSE
            IF (ALLOCATED(scaling)) DEALLOCATE (scaling)
            ALLOCATE (scaling(ncol_z))
            scaling(:) = CMPLX(1.0_dp/vnorm_pz, 0.0_dp, KIND=dp)
            CALL cp_cfm_column_scale(c_mz, scaling)

            ! projection coefficients C^H*S*z. c_z is reused as scratch for S*z
            CALL cp_cfm_gemm('N', 'N', nao, ncol_z, nao, z_one, matrix_s, c_mz, z_zero, c_z)
            CALL cp_fm_struct_create(fm_struct_tmp, nrow_global=nmo, ncol_global=ncol_z, &
                                     context=cmo%matrix_struct%context, &
                                     para_env=cmo%matrix_struct%para_env)
            CALL cp_cfm_create(m_tmp, fm_struct_tmp, name="proj_coef")
            CALL cp_fm_struct_release(fm_struct_tmp)
            CALL cp_cfm_gemm('C', 'N', nmo, ncol_z, nao, z_one, cmo, c_z, z_zero, m_tmp)
            CALL cp_cfm_gemm('N', 'N', nao, ncol_z, nmo, -z_one, cmo, m_tmp, z_one, c_mz)
            CALL cp_cfm_release(m_tmp)

            CALL cp_cfm_vectorsnorm(c_mz, vnorm_pz)
            IF (ANY(vnorm_pz < eps_exhaust) .OR. ncol_z > nao - nmo) THEN
               exhausted = .TRUE.
            ELSE
               IF (ALLOCATED(scaling)) DEALLOCATE (scaling)
               ALLOCATE (scaling(ncol_z))
               scaling(:) = CMPLX(1.0_dp/vnorm_pz, 0.0_dp, KIND=dp)
               CALL cp_cfm_column_scale(c_mz, scaling)
            END IF
         END IF
         IF (.NOT. exhausted .AND. ncol_z > 1) THEN
            ! Individually normalized corrections can still be nearly parallel.
            ! Use Cholesky QR on Z before forming the projected H and S.
            CALL cp_fm_struct_create(fm_struct_tmp, nrow_global=ncol_z, ncol_global=ncol_z, &
                                     context=cmo%matrix_struct%context, para_env=cmo%matrix_struct%para_env)
            CALL cp_cfm_create(m_tmp, fm_struct_tmp, name="Z^H Z")
            CALL cp_fm_struct_release(fm_struct_tmp)
            CALL cp_cfm_gemm('C', 'N', ncol_z, ncol_z, nao, z_one, c_mz, c_mz, z_zero, m_tmp)
            CALL cp_cfm_cholesky_decompose(m_tmp, info_out=info)
            CPASSERT(info >= 0)
            exhausted = info > 0
            IF (.NOT. exhausted) CALL cp_cfm_triangular_multiply(m_tmp, c_mz, side="R", invert_tr=.TRUE.)
            CALL cp_cfm_release(m_tmp)
         END IF
         DEALLOCATE (vnorm_pz)
         IF (exhausted) EXIT

         nmat = ncol_z
         nmat2 = 2*ncol_z
         CALL cp_fm_struct_create(fm_struct_tmp, nrow_global=nmat2, ncol_global=nmat2, &
                                  context=cmo%matrix_struct%context, &
                                  para_env=cmo%matrix_struct%para_env)

         CALL cp_cfm_create(s_block, fm_struct_tmp, name="sb")
         CALL cp_cfm_create(h_block, fm_struct_tmp, name="hb")
         CALL cp_cfm_create(v_block, fm_struct_tmp, name="vb")
         CALL cp_cfm_create(w_block, fm_struct_tmp, name="wb")
         ALLOCATE (evals(nmat2))
         CALL cp_fm_struct_release(fm_struct_tmp)

         ! compute CHC and CSC first, with m_hc/m_sc still holding the
         ! H*C_nc and S*C_nc products of the residual step
         CALL cp_cfm_gemm('C', 'N', nmat, nmat, nao, z_one, c_notconv, m_hc, z_zero, h_block, &
                          c_first_row=1, c_first_col=1)
         CALL cp_cfm_gemm('C', 'N', nmat, nmat, nao, z_one, c_notconv, m_sc, z_zero, s_block, &
                          c_first_row=1, c_first_col=1)

         ! compute ZSC and ZHC with m_sc/m_sc still holding S*C_nc and H*C_nc
         CALL cp_cfm_gemm('C', 'N', nmat, nmat, nao, z_one, c_mz, m_sc, z_zero, s_block, &
                          c_first_row=1 + nmat, c_first_col=1)
         ! compute ZHC
         CALL cp_cfm_gemm('C', 'N', nmat, nmat, nao, z_one, c_mz, m_hc, z_zero, h_block, &
                          c_first_row=1 + nmat, c_first_col=1)

         ! then reuse m_sc and m_hc to compute SZ and HZ (mirrors the Gamma
         ! version); with frozen converged vectors the operator is the shifted
         ! h_fm = H + lambda*P
         IF (nmo_converged > 0) THEN
            CALL cp_cfm_gemm('N', 'N', nao, ncol_z, nao, z_one, h_fm, c_mz, z_zero, m_hc)
            CALL cp_cfm_release(c_out)
            CALL cp_cfm_release(h_fm)
         ELSE
            CALL cp_cfm_gemm('N', 'N', nao, ncol_z, nao, z_one, matrix_h, c_mz, z_zero, m_hc)
         END IF
         CALL cp_cfm_gemm('N', 'N', nao, ncol_z, nao, z_one, matrix_s, c_mz, z_zero, m_sc)

         ! the opposite off-diagonal blocks are the conjugate transposes
         ! (ZSC)^H = C_nc^H*(S*Z) and (ZHC)^H = C_nc^H*(H*Z): with S and H
         ! Hermitian these are the same products read in the other direction,
         ! so the blocks complete as gemms against the just-computed S*Z and
         ! H*Z, with no gather/conjugate/scatter round trip per block (two
         ! collectives and a serial conjugation of nmat^2 elements each)
         CALL cp_cfm_gemm('C', 'N', nmat, nmat, nao, z_one, c_notconv, m_sc, z_zero, s_block, &
                          c_first_row=1, c_first_col=1 + nmat)
         CALL cp_cfm_gemm('C', 'N', nmat, nmat, nao, z_one, c_notconv, m_hc, z_zero, h_block, &
                          c_first_row=1, c_first_col=1 + nmat)

         ! compute ZSZ
         CALL cp_cfm_gemm('C', 'N', nmat, nmat, nao, z_one, c_mz, m_sc, z_zero, s_block, &
                          c_first_row=1 + nmat, c_first_col=1 + nmat)
         ! compute ZHZ
         CALL cp_cfm_gemm('C', 'N', nmat, nmat, nao, z_one, c_mz, m_hc, z_zero, h_block, &
                          c_first_row=1 + nmat, c_first_col=1 + nmat)

         CALL cp_cfm_release(m_sc)

         ! solution of the reduced generalized eigenproblem
         CALL cp_cfm_geeig(h_block, s_block, v_block, evals, w_block)

         ! new MOS: C_nc*V_11 + Z*V_21
         CALL cp_fm_struct_create(fm_struct_tmp, nrow_global=nao, ncol_global=nmat, &
                                  context=cmo%matrix_struct%context, &
                                  para_env=cmo%matrix_struct%para_env)
         CALL cp_cfm_create(c_new, fm_struct_tmp, name="c_new")
         CALL cp_fm_struct_release(fm_struct_tmp)
         CALL cp_cfm_gemm('N', 'N', nao, nmat, nmat, z_one, c_notconv, v_block, z_zero, c_new, &
                          b_first_row=1, b_first_col=1)
         CALL cp_cfm_gemm('N', 'N', nao, nmat, nmat, z_one, c_mz, v_block, z_one, c_new, &
                          b_first_row=1 + nmat, b_first_col=1)

         CALL cp_cfm_release(m_hc)
         CALL cp_cfm_release(c_mz)
         CALL cp_cfm_release(c_z)
         CALL cp_cfm_release(c_notconv)
         CALL cp_cfm_release(s_block)
         CALL cp_cfm_release(h_block)
         CALL cp_cfm_release(w_block)
         CALL cp_cfm_release(v_block)

         IF (nmo_converged > 0) THEN
            jj = 1
            DO j = 1, nset_not_conv
               i_first = inotconv_set(j, 1)
               i_last = inotconv_set(j, 2)
               n = i_last - i_first + 1
               ALLOCATE (submat_buffer(nao, n))
               CALL cp_cfm_get_submatrix(c_new, submat_buffer, start_row=1, start_col=jj, &
                                         n_rows=nao, n_cols=n)
               CALL cp_cfm_set_submatrix(cmo, submat_buffer, start_row=1, start_col=i_first)
               DEALLOCATE (submat_buffer)
               eigenvalues(i_first:i_last) = evals(jj:jj + n - 1)
               jj = jj + n
            END DO
            DEALLOCATE (iconv_set)
            DEALLOCATE (inotconv_set)
         ELSE
            CALL cp_cfm_to_cfm(c_new, cmo)
            eigenvalues(1:nmo) = evals(1:nmo)
         END IF
         DEALLOCATE (evals)
         CALL cp_cfm_release(c_new)

         t2 = m_walltime()
         IF (output_unit > 0) THEN
            WRITE (output_unit, '(T16,I5,T24,I6,T33,E12.4,2x,E12.4,T60,F8.3)') &
               iter, nmo_converged, max_norm, min_norm, t2 - t1
         END IF
         t1 = m_walltime()

      END DO ! iter

      IF (exhausted) THEN
         ! single cleanup point for the interrupted iteration: the shifted
         ! operator h_fm ends its life either here or at the HZ recompute
         ! inside the loop, its two end-of-life sites
         IF (nmo_converged > 0) THEN
            CALL cp_cfm_release(h_fm)
            CALL cp_cfm_release(c_out)
         END IF
         CALL cp_cfm_release(m_hc)
         CALL cp_cfm_release(m_sc)
         CALL cp_cfm_release(c_z)
         CALL cp_cfm_release(c_mz)
         CALL cp_cfm_release(c_notconv)
         IF (ALLOCATED(iconv_set)) DEALLOCATE (iconv_set)
         IF (ALLOCATED(inotconv_set)) DEALLOCATE (inotconv_set)

         ! the subspace expansion was exhausted (symmetry-invariant MOS span);
         ! finish this channel by a direct diagonalization of the intact
         ! operator, so that at least the rotation inside the MOS span is exact
         CALL cp_cfm_create(h_fm, matrix_h%matrix_struct, name="fb_h")
         CALL cp_cfm_create(c_out, matrix_h%matrix_struct, name="fb_s")
         CALL cp_cfm_create(c_new, matrix_h%matrix_struct, name="fb_work")
         CALL cp_cfm_to_cfm(matrix_h, h_fm)
         CALL cp_cfm_to_cfm(matrix_s, c_out)
         CALL cp_cfm_geeig(h_fm, c_out, cmo, eigenvalues, c_new)
         CALL cp_cfm_release(h_fm)
         CALL cp_cfm_release(c_out)
         CALL cp_cfm_release(c_new)
      END IF

      DEALLOCATE (iconv)
      DEALLOCATE (inotconv)
      DEALLOCATE (ritz_coeff)
      DEALLOCATE (vnorm)
      IF (ALLOCATED(scaling)) DEALLOCATE (scaling)

      CALL timestop(handle)
   END SUBROUTINE generate_extended_space_c

! **************************************************************************************************
!> \brief ...
!> \param bdav_env ...
!> \param mo_set ...
!> \param matrix_h ...
!> \param matrix_s ...
!> \param output_unit ...
!> \param preconditioner ...
! **************************************************************************************************
   SUBROUTINE generate_extended_space_sparse(bdav_env, mo_set, matrix_h, matrix_s, output_unit, &
                                             preconditioner)

      TYPE(davidson_type)                                :: bdav_env
      TYPE(mo_set_type), INTENT(IN)                      :: mo_set
      TYPE(dbcsr_type), POINTER                          :: matrix_h, matrix_s
      INTEGER, INTENT(IN)                                :: output_unit
      TYPE(preconditioner_type), OPTIONAL, POINTER       :: preconditioner

      CHARACTER(LEN=*), PARAMETER :: routineN = 'generate_extended_space_sparse'

      INTEGER :: col_offset, handle, homo, i_first, i_last, imo, iteration, j, jj, max_iter, n, &
         nao, nmat, nmat2, nmo, nmo_converged, nmo_not_converged, nset, nset_conv, nset_not_conv
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: iconv, inotconv
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: iconv_set, inotconv_set
      LOGICAL                                            :: converged, do_apply_preconditioner
      REAL(dp)                                           :: lambda, max_norm, min_norm, t1, t2
      REAL(dp), ALLOCATABLE, DIMENSION(:)                :: eig_not_conv, evals, ritz_coeff, vnorm
      REAL(dp), DIMENSION(:), POINTER                    :: eigenvalues
      REAL(dp), DIMENSION(:, :), POINTER                 :: block
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct_tmp
      TYPE(cp_fm_type)                                   :: h_block, matrix_mm_fm, matrix_mmt_fm, &
                                                            matrix_nm_fm, matrix_z_fm, mo_conv_fm, &
                                                            s_block, v_block, w_block
      TYPE(cp_fm_type), POINTER                          :: mo_coeff, mo_notconv_fm
      TYPE(dbcsr_iterator_type)                          :: iter
      TYPE(dbcsr_type), POINTER                          :: c_out, matrix_hc, matrix_mm, matrix_pz, &
                                                            matrix_sc, matrix_z, mo_coeff_b, &
                                                            mo_conv, mo_notconv, smo_conv
      TYPE(mp_comm_type)                                 :: group

      CALL timeset(routineN, handle)

      do_apply_preconditioner = .FALSE.
      IF (PRESENT(preconditioner)) do_apply_preconditioner = .TRUE.

      NULLIFY (mo_coeff, mo_coeff_b, matrix_hc, matrix_sc, matrix_z, matrix_pz, matrix_mm)
      NULLIFY (mo_notconv_fm, mo_conv, mo_notconv, smo_conv, c_out)
      NULLIFY (fm_struct_tmp)
      CALL get_mo_set(mo_set=mo_set, mo_coeff=mo_coeff, mo_coeff_b=mo_coeff_b, &
                      eigenvalues=eigenvalues, homo=homo, nao=nao, nmo=nmo)
      IF (do_apply_preconditioner) THEN
         max_iter = bdav_env%max_iter
      ELSE
         max_iter = 1
      END IF

      t1 = m_walltime()
      IF (output_unit > 0) THEN
         WRITE (output_unit, "(T15,A,T23,A,T36,A,T49,A,T60,A,/,T8,A)") &
            " Cycle ", " conv. MOS ", " B2MAX ", " B2MIN ", " Time", REPEAT("-", 60)
      END IF

      ! Allocate array for Ritz values
      ALLOCATE (ritz_coeff(nmo))
      ALLOCATE (iconv(nmo))
      ALLOCATE (inotconv(nmo))
      ALLOCATE (vnorm(nmo))

      converged = .FALSE.
      DO iteration = 1, max_iter
         NULLIFY (c_out, mo_conv, mo_notconv_fm, mo_notconv)
         ! Prepare HC and SC, using mo_coeff_b (sparse), these are still sparse
         CALL dbcsr_init_p(matrix_hc)
         CALL dbcsr_create(matrix_hc, template=mo_coeff_b, &
                           name="matrix_hc", &
                           matrix_type=dbcsr_type_no_symmetry)
         CALL dbcsr_init_p(matrix_sc)
         CALL dbcsr_create(matrix_sc, template=mo_coeff_b, &
                           name="matrix_sc", &
                           matrix_type=dbcsr_type_no_symmetry)

         CALL dbcsr_get_info(mo_coeff_b, group=group)
         CALL dbcsr_multiply('n', 'n', 1.0_dp, matrix_h, mo_coeff_b, 0.0_dp, matrix_hc)
         CALL dbcsr_multiply('n', 'n', 1.0_dp, matrix_s, mo_coeff_b, 0.0_dp, matrix_sc)

         ! compute Ritz values
         ritz_coeff = 0.0_dp
         ! Allocate Sparse matrices: nmoxnmo
         ! matrix_mm

         CALL dbcsr_init_p(matrix_mm)
         CALL cp_dbcsr_m_by_n_from_template(matrix_mm, template=matrix_s, m=nmo, n=nmo, &
                                            sym=dbcsr_type_no_symmetry)

         CALL dbcsr_multiply('t', 'n', 1.0_dp, mo_coeff_b, matrix_hc, 0.0_dp, matrix_mm)
         CALL dbcsr_get_diag(matrix_mm, ritz_coeff)
         CALL mo_coeff%matrix_struct%para_env%sum(ritz_coeff)

         ! extended subspace P Z = P [H - theta S]C  this ia another matrix of type and size as mo_coeff_b
         CALL dbcsr_init_p(matrix_z)
         CALL dbcsr_create(matrix_z, template=mo_coeff_b, &
                           name="matrix_z", &
                           matrix_type=dbcsr_type_no_symmetry)
         CALL dbcsr_copy(matrix_z, matrix_sc)
         CALL dbcsr_scale_by_vector(matrix_z, ritz_coeff, side='right')
         CALL dbcsr_add(matrix_z, matrix_hc, -1.0_dp, 1.0_dp)

         ! Compute the column norms of matrix_z.
         vnorm = 0.0_dp
         CALL dbcsr_iterator_start(iter, matrix_z)
         DO WHILE (dbcsr_iterator_blocks_left(iter))
            CALL dbcsr_iterator_next_block(iter, block=block, col_offset=col_offset)
            DO j = 1, SIZE(block, 2)
               vnorm(col_offset + j - 1) = vnorm(col_offset + j - 1) + SUM(block(:, j)**2)
            END DO
         END DO
         CALL dbcsr_iterator_stop(iter)
         CALL group%sum(vnorm)
         vnorm = SQRT(vnorm)

         ! Check for converged eigenvectors
         nmo_converged = 0
         nmo_not_converged = 0
         max_norm = 0.0_dp
         min_norm = 1.e10_dp
         DO imo = 1, nmo
            max_norm = MAX(max_norm, vnorm(imo))
            min_norm = MIN(min_norm, vnorm(imo))
         END DO
         iconv = 0
         inotconv = 0

         DO imo = 1, nmo
            IF (vnorm(imo) <= bdav_env%eps_iter) THEN
               nmo_converged = nmo_converged + 1
               iconv(nmo_converged) = imo
            ELSE
               nmo_not_converged = nmo_not_converged + 1
               inotconv(nmo_not_converged) = imo
            END IF
         END DO

         IF (nmo_converged > 0) THEN
            ALLOCATE (iconv_set(nmo_converged, 2))
            ALLOCATE (inotconv_set(nmo_not_converged, 2))
            i_last = iconv(1)
            nset = 0
            DO j = 1, nmo_converged
               imo = iconv(j)

               IF (imo == i_last + 1) THEN
                  i_last = imo
                  iconv_set(nset, 2) = imo
               ELSE
                  i_last = imo
                  nset = nset + 1
                  iconv_set(nset, 1) = imo
                  iconv_set(nset, 2) = imo
               END IF
            END DO
            nset_conv = nset

            i_last = inotconv(1)
            nset = 0
            DO j = 1, nmo_not_converged
               imo = inotconv(j)

               IF (imo == i_last + 1) THEN
                  i_last = imo
                  inotconv_set(nset, 2) = imo
               ELSE
                  i_last = imo
                  nset = nset + 1
                  inotconv_set(nset, 1) = imo
                  inotconv_set(nset, 2) = imo
               END IF
            END DO
            nset_not_conv = nset

            CALL dbcsr_release_p(matrix_hc)
            CALL dbcsr_release_p(matrix_sc)
            CALL dbcsr_release_p(matrix_z)
            CALL dbcsr_release_p(matrix_mm)
         END IF

         IF (REAL(nmo_converged, dp)/REAL(nmo, dp) > bdav_env%conv_percent) THEN
            DEALLOCATE (iconv_set)

            DEALLOCATE (inotconv_set)

            converged = .TRUE.
            t2 = m_walltime()
            IF (output_unit > 0) THEN
               WRITE (output_unit, '(T16,I5,T24,I6,T33,E12.4,2x,E12.4,T60,F8.3)') &
                  iteration, nmo_converged, max_norm, min_norm, t2 - t1

               WRITE (output_unit, *) " Reached convergence in ", iteration, &
                  " Davidson iterations"
            END IF

            EXIT
         END IF

         IF (nmo_converged > 0) THEN

            !allocate mo_conv_fm
            CALL cp_fm_struct_create(fm_struct_tmp, nrow_global=nao, ncol_global=nmo_converged, &
                                     context=mo_coeff%matrix_struct%context, &
                                     para_env=mo_coeff%matrix_struct%para_env)
            CALL cp_fm_create(mo_conv_fm, fm_struct_tmp, name="mo_conv_fm")

            CALL cp_fm_struct_release(fm_struct_tmp)

            ! extract mo_conv from mo_coeff full matrix
            jj = 1
            DO j = 1, nset_conv
               i_first = iconv_set(j, 1)
               i_last = iconv_set(j, 2)
               n = i_last - i_first + 1
               CALL cp_fm_to_fm_submat(mo_coeff, mo_conv_fm, nao, n, 1, i_first, 1, jj)
               jj = jj + n
            END DO

            ! allocate c_out sparse matrix, to project out the converged MOS
            CALL dbcsr_init_p(c_out)
            CALL dbcsr_create(c_out, template=matrix_s, &
                              name="c_out", &
                              matrix_type=dbcsr_type_symmetric)

            ! allocate mo_conv sparse
            CALL dbcsr_init_p(mo_conv)
            CALL cp_dbcsr_m_by_n_from_row_template(mo_conv, template=matrix_s, n=nmo_converged, &
                                                   sym=dbcsr_type_no_symmetry)

            CALL dbcsr_init_p(smo_conv)
            CALL cp_dbcsr_m_by_n_from_row_template(smo_conv, template=matrix_s, n=nmo_converged, &
                                                   sym=dbcsr_type_no_symmetry)

            CALL copy_fm_to_dbcsr(mo_conv_fm, mo_conv) !fm->dbcsr

            CALL dbcsr_multiply('n', 'n', 1.0_dp, matrix_s, mo_conv, 0.0_dp, smo_conv)
            CALL dbcsr_multiply('n', 't', 1.0_dp, smo_conv, smo_conv, 0.0_dp, c_out)
            ! project c_out out of H
            lambda = 100.0_dp*ABS(eigenvalues(homo))
            CALL dbcsr_add(c_out, matrix_h, lambda, 1.0_dp)

            CALL dbcsr_release_p(mo_conv)
            CALL dbcsr_release_p(smo_conv)
            CALL cp_fm_release(mo_conv_fm)

            !allocate c_notconv_fm
            CALL cp_fm_struct_create(fm_struct_tmp, nrow_global=nao, ncol_global=nmo_not_converged, &
                                     context=mo_coeff%matrix_struct%context, &
                                     para_env=mo_coeff%matrix_struct%para_env)
            ALLOCATE (mo_notconv_fm)
            CALL cp_fm_create(mo_notconv_fm, fm_struct_tmp, name="mo_notconv_fm")
            CALL cp_fm_struct_release(fm_struct_tmp)

            ! extract mo_notconv from mo_coeff full matrix
            ALLOCATE (eig_not_conv(nmo_not_converged))

            jj = 1
            DO j = 1, nset_not_conv
               i_first = inotconv_set(j, 1)
               i_last = inotconv_set(j, 2)
               n = i_last - i_first + 1
               CALL cp_fm_to_fm_submat(mo_coeff, mo_notconv_fm, nao, n, 1, i_first, 1, jj)
               eig_not_conv(jj:jj + n - 1) = ritz_coeff(i_first:i_last)
               jj = jj + n
            END DO

            ! allocate mo_conv sparse
            CALL dbcsr_init_p(mo_notconv)
            CALL cp_dbcsr_m_by_n_from_row_template(mo_notconv, template=matrix_s, n=nmo_not_converged, &
                                                   sym=dbcsr_type_no_symmetry)

            CALL dbcsr_init_p(matrix_hc)
            CALL cp_dbcsr_m_by_n_from_row_template(matrix_hc, template=matrix_s, n=nmo_not_converged, &
                                                   sym=dbcsr_type_no_symmetry)

            CALL dbcsr_init_p(matrix_sc)
            CALL cp_dbcsr_m_by_n_from_row_template(matrix_sc, template=matrix_s, n=nmo_not_converged, &
                                                   sym=dbcsr_type_no_symmetry)

            CALL dbcsr_init_p(matrix_z)
            CALL cp_dbcsr_m_by_n_from_row_template(matrix_z, template=matrix_s, n=nmo_not_converged, &
                                                   sym=dbcsr_type_no_symmetry)

            CALL copy_fm_to_dbcsr(mo_notconv_fm, mo_notconv) !fm->dbcsr

            CALL dbcsr_multiply('n', 'n', 1.0_dp, c_out, mo_notconv, 0.0_dp, matrix_hc)
            CALL dbcsr_multiply('n', 'n', 1.0_dp, matrix_s, mo_notconv, 0.0_dp, matrix_sc)

            CALL dbcsr_copy(matrix_z, matrix_sc)
            CALL dbcsr_scale_by_vector(matrix_z, eig_not_conv, side='right')
            CALL dbcsr_add(matrix_z, matrix_hc, -1.0_dp, 1.0_dp)

            DEALLOCATE (eig_not_conv)

            ! matrix_mm
            CALL dbcsr_init_p(matrix_mm)
            CALL cp_dbcsr_m_by_n_from_template(matrix_mm, template=matrix_s, m=nmo_not_converged, n=nmo_not_converged, &
                                               sym=dbcsr_type_no_symmetry)

            CALL dbcsr_multiply('t', 'n', 1.0_dp, mo_notconv, matrix_hc, 0.0_dp, matrix_mm)

         ELSE
            mo_notconv => mo_coeff_b
            mo_notconv_fm => mo_coeff
            c_out => matrix_h
         END IF

         ! allocate matrix_pz using as template matrix_z
         CALL dbcsr_init_p(matrix_pz)
         CALL dbcsr_create(matrix_pz, template=matrix_z, &
                           name="matrix_pz", &
                           matrix_type=dbcsr_type_no_symmetry)

         IF (do_apply_preconditioner) THEN
            IF (preconditioner%in_use /= 0) THEN
               CALL apply_preconditioner(preconditioner, matrix_z, matrix_pz)
            ELSE
               CALL dbcsr_copy(matrix_pz, matrix_z)
            END IF
         ELSE
            CALL dbcsr_copy(matrix_pz, matrix_z)
         END IF

         !allocate NMOxNMO  full matrices
         nmat = nmo_not_converged
         CALL cp_fm_struct_create(fm_struct_tmp, nrow_global=nmat, ncol_global=nmat, &
                                  context=mo_coeff%matrix_struct%context, &
                                  para_env=mo_coeff%matrix_struct%para_env)
         CALL cp_fm_create(matrix_mm_fm, fm_struct_tmp, name="m_tmp_mxm")
         CALL cp_fm_create(matrix_mmt_fm, fm_struct_tmp, name="mt_tmp_mxm")
         CALL cp_fm_struct_release(fm_struct_tmp)

         !allocate 2NMOx2NMO full matrices
         nmat2 = 2*nmo_not_converged
         CALL cp_fm_struct_create(fm_struct_tmp, nrow_global=nmat2, ncol_global=nmat2, &
                                  context=mo_coeff%matrix_struct%context, &
                                  para_env=mo_coeff%matrix_struct%para_env)

         CALL cp_fm_create(s_block, fm_struct_tmp, name="sb")
         CALL cp_fm_create(h_block, fm_struct_tmp, name="hb")
         CALL cp_fm_create(v_block, fm_struct_tmp, name="vb")
         CALL cp_fm_create(w_block, fm_struct_tmp, name="wb")
         ALLOCATE (evals(nmat2))
         CALL cp_fm_struct_release(fm_struct_tmp)

         ! compute CHC
         CALL copy_dbcsr_to_fm(matrix_mm, matrix_mm_fm)
         CALL cp_fm_to_fm_submat(matrix_mm_fm, h_block, nmat, nmat, 1, 1, 1, 1)

         ! compute CSC
         CALL dbcsr_multiply('t', 'n', 1.0_dp, mo_notconv, matrix_sc, 0.0_dp, matrix_mm)
         CALL copy_dbcsr_to_fm(matrix_mm, matrix_mm_fm)
         CALL cp_fm_to_fm_submat(matrix_mm_fm, s_block, nmat, nmat, 1, 1, 1, 1)

         ! orthogonalise the preconditioned correction vectors Z to the not converged MOs
         CALL dbcsr_multiply('t', 'n', 1.0_dp, matrix_sc, matrix_pz, 0.0_dp, matrix_mm)
         CALL dbcsr_multiply('n', 'n', -1.0_dp, mo_notconv, matrix_mm, 1.0_dp, matrix_pz)

         ! compute the bottom left  ZSC (top right is transpose)
         CALL dbcsr_multiply('t', 'n', 1.0_dp, matrix_pz, matrix_sc, 0.0_dp, matrix_mm)
         !  set the bottom left part of S[C,Z] block matrix  ZSC
         !copy sparse to full
         CALL copy_dbcsr_to_fm(matrix_mm, matrix_mm_fm)
         CALL cp_fm_to_fm_submat(matrix_mm_fm, s_block, nmat, nmat, 1, 1, 1 + nmat, 1)
         CALL cp_fm_transpose(matrix_mm_fm, matrix_mmt_fm)
         CALL cp_fm_to_fm_submat(matrix_mmt_fm, s_block, nmat, nmat, 1, 1, 1, 1 + nmat)

         ! compute the bottom left  ZHC (top right is transpose)
         CALL dbcsr_multiply('t', 'n', 1.0_dp, matrix_pz, matrix_hc, 0.0_dp, matrix_mm)
         ! set the bottom left part of S[C,Z] block matrix  ZHC
         CALL copy_dbcsr_to_fm(matrix_mm, matrix_mm_fm)
         CALL cp_fm_to_fm_submat(matrix_mm_fm, h_block, nmat, nmat, 1, 1, 1 + nmat, 1)
         CALL cp_fm_transpose(matrix_mm_fm, matrix_mmt_fm)
         CALL cp_fm_to_fm_submat(matrix_mmt_fm, h_block, nmat, nmat, 1, 1, 1, 1 + nmat)

         CALL cp_fm_release(matrix_mmt_fm)

         ! (reuse matrix_sc and matrix_hc to computr HZ and SZ)
         CALL dbcsr_multiply('n', 'n', 1.0_dp, c_out, matrix_pz, 0.0_dp, matrix_hc)
         CALL dbcsr_multiply('n', 'n', 1.0_dp, matrix_s, matrix_pz, 0.0_dp, matrix_sc)

         ! compute the bottom right  ZSZ
         CALL dbcsr_multiply('t', 'n', 1.0_dp, matrix_pz, matrix_sc, 0.0_dp, matrix_mm)
         ! set the bottom right part of S[C,Z] block matrix  ZSZ
         CALL copy_dbcsr_to_fm(matrix_mm, matrix_mm_fm)
         CALL cp_fm_to_fm_submat(matrix_mm_fm, s_block, nmat, nmat, 1, 1, 1 + nmat, 1 + nmat)

         ! compute the bottom right  ZHZ
         CALL dbcsr_multiply('t', 'n', 1.0_dp, matrix_pz, matrix_hc, 0.0_dp, matrix_mm)
         ! set the bottom right part of H[C,Z] block matrix  ZHZ
         CALL copy_dbcsr_to_fm(matrix_mm, matrix_mm_fm)
         CALL cp_fm_to_fm_submat(matrix_mm_fm, h_block, nmat, nmat, 1, 1, 1 + nmat, 1 + nmat)

         CALL dbcsr_release_p(matrix_mm)
         CALL dbcsr_release_p(matrix_sc)
         CALL dbcsr_release_p(matrix_hc)

         CALL reduce_extended_space(s_block, h_block, v_block, w_block, evals, nmat2)

         ! allocate two (nao x nmat) full matrix
         CALL cp_fm_struct_create(fm_struct_tmp, nrow_global=nao, ncol_global=nmat, &
                                  context=mo_coeff%matrix_struct%context, &
                                  para_env=mo_coeff%matrix_struct%para_env)
         CALL cp_fm_create(matrix_nm_fm, fm_struct_tmp, name="m_nxm")
         CALL cp_fm_create(matrix_z_fm, fm_struct_tmp, name="m_nxm")
         CALL cp_fm_struct_release(fm_struct_tmp)

         CALL copy_dbcsr_to_fm(matrix_pz, matrix_z_fm)
         ! extract egenvectors
         CALL cp_fm_to_fm_submat(v_block, matrix_mm_fm, nmat, nmat, 1, 1, 1, 1)
         CALL parallel_gemm('N', 'N', nao, nmat, nmat, 1.0_dp, mo_notconv_fm, matrix_mm_fm, 0.0_dp, matrix_nm_fm)
         CALL cp_fm_to_fm_submat(v_block, matrix_mm_fm, nmat, nmat, 1 + nmat, 1, 1, 1)
         CALL parallel_gemm('N', 'N', nao, nmat, nmat, 1.0_dp, matrix_z_fm, matrix_mm_fm, 1.0_dp, matrix_nm_fm)

         CALL dbcsr_release_p(matrix_z)
         CALL dbcsr_release_p(matrix_pz)
         CALL cp_fm_release(matrix_z_fm)
         CALL cp_fm_release(s_block)
         CALL cp_fm_release(h_block)
         CALL cp_fm_release(w_block)
         CALL cp_fm_release(v_block)
         CALL cp_fm_release(matrix_mm_fm)

         ! in case some vector are already converged only a subset of vectors are copied in the MOS
         IF (nmo_converged > 0) THEN
            jj = 1
            DO j = 1, nset_not_conv
               i_first = inotconv_set(j, 1)
               i_last = inotconv_set(j, 2)
               n = i_last - i_first + 1
               CALL cp_fm_to_fm_submat(matrix_nm_fm, mo_coeff, nao, n, 1, jj, 1, i_first)
               eigenvalues(i_first:i_last) = evals(jj:jj + n - 1)
               jj = jj + n
            END DO
            DEALLOCATE (iconv_set)
            DEALLOCATE (inotconv_set)

            CALL dbcsr_release_p(mo_notconv)
            CALL dbcsr_release_p(c_out)
            CALL cp_fm_release(mo_notconv_fm)
            DEALLOCATE (mo_notconv_fm)
         ELSE
            CALL cp_fm_to_fm(matrix_nm_fm, mo_coeff)
            eigenvalues(1:nmo) = evals(1:nmo)
         END IF
         DEALLOCATE (evals)

         CALL cp_fm_release(matrix_nm_fm)
         CALL copy_fm_to_dbcsr(mo_coeff, mo_coeff_b) !fm->dbcsr

         t2 = m_walltime()
         IF (output_unit > 0) THEN
            WRITE (output_unit, '(T16,I5,T24,I6,T33,E12.4,2x,E12.4,T60,F8.3)') &
               iteration, nmo_converged, max_norm, min_norm, t2 - t1
         END IF
         t1 = m_walltime()

      END DO ! iteration

      DEALLOCATE (ritz_coeff)
      DEALLOCATE (iconv)
      DEALLOCATE (inotconv)
      DEALLOCATE (vnorm)

      CALL timestop(handle)

   END SUBROUTINE generate_extended_space_sparse

! **************************************************************************************************

! **************************************************************************************************
!> \brief ...
!> \param s_block ...
!> \param h_block ...
!> \param v_block ...
!> \param w_block ...
!> \param evals ...
!> \param ndim ...
! **************************************************************************************************
   SUBROUTINE reduce_extended_space(s_block, h_block, v_block, w_block, evals, ndim)

      TYPE(cp_fm_type), INTENT(IN)                       :: s_block, h_block, v_block, w_block
      REAL(dp), DIMENSION(:)                             :: evals
      INTEGER                                            :: ndim

      CHARACTER(LEN=*), PARAMETER :: routineN = 'reduce_extended_space'

      INTEGER                                            :: handle, info, n_independent_vectors
      LOGICAL                                            :: use_cholesky_decomposition
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: cholesky_diagonal, inverse_norm

      CALL timeset(routineN, handle)

      ! The vectors of the extended space are normalised, so that the threshold for linear
      ! dependencies does not depend on the length of the correction vectors.
      ALLOCATE (inverse_norm(ndim))
      CALL cp_fm_get_diag(s_block, inverse_norm)
      WHERE (inverse_norm > 0.0_dp)
         inverse_norm = 1.0_dp/SQRT(inverse_norm)
      ELSE WHERE
         inverse_norm = 0.0_dp
      END WHERE
      CALL cp_fm_column_scale(s_block, inverse_norm)
      CALL cp_fm_row_scale(s_block, inverse_norm)
      CALL cp_fm_column_scale(h_block, inverse_norm)
      CALL cp_fm_row_scale(h_block, inverse_norm)

      ! A diagonal element of the Cholesky factor is the length of the part of a vector that is
      ! orthogonal to the vectors before it. This cheap test finds almost linearly dependent
      ! vectors, but not every small eigenvalue of the overlap matrix.
      CALL cp_fm_to_fm(s_block, w_block)
      CALL cp_fm_cholesky_decompose(w_block, info_out=info)
      use_cholesky_decomposition = (info == 0)
      IF (use_cholesky_decomposition) THEN
         ALLOCATE (cholesky_diagonal(ndim))
         CALL cp_fm_get_diag(w_block, cholesky_diagonal)
         use_cholesky_decomposition = (MINVAL(cholesky_diagonal)**2 > linear_dependency_threshold)
         DEALLOCATE (cholesky_diagonal)
      END IF

      IF (use_cholesky_decomposition) THEN
         CALL cp_fm_triangular_invert(w_block)
         CALL cp_fm_cholesky_restore(h_block, ndim, w_block, s_block, "MULTIPLY", pos="RIGHT")
         CALL cp_fm_cholesky_restore(s_block, ndim, w_block, h_block, "MULTIPLY", pos="LEFT", &
                                     transa="T")
         CALL choose_eigv_solver(h_block, s_block, evals)
         CALL cp_fm_cholesky_restore(s_block, ndim, w_block, v_block, "MULTIPLY")
      ELSE
         ! Linearly dependent directions are left out and get a large eigenvalue, so that they come
         ! after all wanted eigenvectors.
         CALL cp_fm_geeig_canon(h_block, s_block, v_block, evals, w_block, &
                                linear_dependency_threshold, n_independent_vectors)
         ! The first half of the eigenvectors are the new MOs.
         IF (2*n_independent_vectors < ndim) THEN
            CPABORT("Block Davidson: the MOs are linearly dependent.")
         END IF
      END IF
      ! coefficients of the eigenvectors in the vectors [C, Z] before their normalisation
      CALL cp_fm_row_scale(v_block, inverse_norm)
      DEALLOCATE (inverse_norm)

      CALL timestop(handle)

   END SUBROUTINE reduce_extended_space

END MODULE qs_scf_block_davidson
