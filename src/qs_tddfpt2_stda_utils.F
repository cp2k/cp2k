!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!
! **************************************************************************************************
!> \brief Simplified Tamm Dancoff approach (sTDA).
! **************************************************************************************************
MODULE qs_tddfpt2_stda_utils

   USE atomic_kind_types,               ONLY: atomic_kind_type,&
                                              get_atomic_kind_set
   USE cell_types,                      ONLY: cell_type,&
                                              pbc
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_control_types,                ONLY: dft_control_type,&
                                              stda_control_type,&
                                              tddfpt2_control_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_create, dbcsr_distribution_type, dbcsr_filter, dbcsr_finalize, dbcsr_get_block_p, &
        dbcsr_iterator_blocks_left, dbcsr_iterator_next_block, dbcsr_iterator_start, &
        dbcsr_iterator_stop, dbcsr_iterator_type, dbcsr_p_type, dbcsr_release, dbcsr_set, &
        dbcsr_type, dbcsr_type_antisymmetric, dbcsr_type_no_symmetry, dbcsr_type_symmetric
   USE cp_dbcsr_contrib,                ONLY: dbcsr_add_on_diag
   USE cp_dbcsr_cp2k_link,              ONLY: cp_dbcsr_alloc_block_from_nbl
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm,&
                                              copy_fm_to_dbcsr,&
                                              cp_dbcsr_plus_fm_fm_t,&
                                              cp_dbcsr_sm_fm_multiply,&
                                              dbcsr_allocate_matrix_set
   USE cp_fm_basic_linalg,              ONLY: cp_fm_row_scale,&
                                              cp_fm_schur_product
   USE cp_fm_diag,                      ONLY: choose_eigv_solver,&
                                              cp_fm_power
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: &
        cp_fm_create, cp_fm_get_info, cp_fm_get_submatrix, cp_fm_release, cp_fm_set_all, &
        cp_fm_set_submatrix, cp_fm_to_fm, cp_fm_type, cp_fm_vectorssum
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_get_default_io_unit,&
                                              cp_logger_type
   USE ewald_environment_types,         ONLY: ewald_env_create,&
                                              ewald_env_get,&
                                              ewald_env_set,&
                                              ewald_environment_type,&
                                              read_ewald_section_tb
   USE ewald_methods_tb,                ONLY: tb_ewald_overlap,&
                                              tb_spme_evaluate
   USE ewald_pw_types,                  ONLY: ewald_pw_create,&
                                              ewald_pw_type
   USE input_section_types,             ONLY: section_vals_get_subs_vals,&
                                              section_vals_type
   USE iterate_matrix,                  ONLY: matrix_sqrt_Newton_Schulz
   USE kinds,                           ONLY: dp
   USE mathconstants,                   ONLY: oorootpi
   USE message_passing,                 ONLY: mp_para_env_type
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE particle_methods,                ONLY: get_particle_set
   USE particle_types,                  ONLY: particle_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_kind_types,                   ONLY: get_qs_kind_set,&
                                              qs_kind_type
   USE qs_mo_types,                     ONLY: get_mo_set,&
                                              mo_set_type
   USE qs_neighbor_list_types,          ONLY: get_iterator_info,&
                                              neighbor_list_iterate,&
                                              neighbor_list_iterator_create,&
                                              neighbor_list_iterator_p_type,&
                                              neighbor_list_iterator_release,&
                                              neighbor_list_set_p_type
   USE qs_tddfpt2_stda_types,           ONLY: stda_env_type
   USE qs_tddfpt2_subgroups,            ONLY: tddfpt_subgroup_env_type
   USE qs_tddfpt2_types,                ONLY: tddfpt_ground_state_mos,&
                                              tddfpt_work_matrices
   USE scf_control_types,               ONLY: scf_control_type
   USE util,                            ONLY: get_limit
   USE virial_types,                    ONLY: virial_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'qs_tddfpt2_stda_utils'

   PUBLIC:: stda_init_matrices, stda_calculate_kernel, get_lowdin_x, get_lowdin_mo_coefficients, &
            setup_gamma

CONTAINS

! **************************************************************************************************
!> \brief Calculate sTDA matrices
!> \param qs_env ...
!> \param stda_kernel ...
!> \param sub_env ...
!> \param work ...
!> \param tddfpt_control ...
!> \param gs_mos ...
! **************************************************************************************************
   SUBROUTINE stda_init_matrices(qs_env, stda_kernel, sub_env, work, tddfpt_control, gs_mos)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(stda_env_type)                                :: stda_kernel
      TYPE(tddfpt_subgroup_env_type), INTENT(IN)         :: sub_env
      TYPE(tddfpt_work_matrices)                         :: work
      TYPE(tddfpt2_control_type), POINTER                :: tddfpt_control
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         POINTER                                         :: gs_mos

      CHARACTER(LEN=*), PARAMETER :: routineN = 'stda_init_matrices'

      INTEGER                                            :: handle
      LOGICAL                                            :: do_coulomb
      TYPE(cell_type), POINTER                           :: cell, cell_ref
      TYPE(ewald_environment_type), POINTER              :: ewald_env
      TYPE(ewald_pw_type), POINTER                       :: ewald_pw
      TYPE(section_vals_type), POINTER                   :: ewald_section, poisson_section, &
                                                            print_section

      CALL timeset(routineN, handle)

      do_coulomb = .NOT. tddfpt_control%rks_triplets
      IF (do_coulomb) THEN
         ! calculate exchange gamma matrix
         CALL setup_gamma(qs_env, stda_kernel, sub_env, work%gamma_exchange)
      END IF

      ! calculate S_half and Lowdin MO coefficients
      CALL get_lowdin_mo_coefficients(qs_env, sub_env, work)

      ! initialize Ewald for sTDA
      IF (tddfpt_control%stda_control%do_ewald) THEN
         NULLIFY (ewald_env, ewald_pw)
         ALLOCATE (ewald_env)
         CALL ewald_env_create(ewald_env, sub_env%para_env)
         poisson_section => section_vals_get_subs_vals(qs_env%input, "DFT%POISSON")
         CALL ewald_env_set(ewald_env, poisson_section=poisson_section)
         ewald_section => section_vals_get_subs_vals(poisson_section, "EWALD")
         print_section => section_vals_get_subs_vals(qs_env%input, "PRINT%GRID_INFORMATION")
         CALL get_qs_env(qs_env, cell=cell, cell_ref=cell_ref)
         CALL read_ewald_section_tb(ewald_env, ewald_section, cell_ref%hmat, &
                                    cell_periodic=cell%perd)
         ALLOCATE (ewald_pw)
         CALL ewald_pw_create(ewald_pw, ewald_env, cell, cell_ref, print_section=print_section)
         work%ewald_env => ewald_env
         work%ewald_pw => ewald_pw
      END IF

      ! initialize sBSE integrals
      IF (tddfpt_control%do_bse) THEN
         IF (tddfpt_control%bse_control%debug_mo_screening) THEN
            IF (.NOT. tddfpt_control%bse_control%do_explicit) THEN
               CPABORT("DEBUG_MO_SCREENING requires DO_EXPLICIT")
            END IF
            ! reference route: bare exchange in the kernel, screening with MO integrals
            CALL init_sbse_integrals(qs_env, stda_kernel, work)
            CALL sbse_integrals(qs_env, stda_kernel, gs_mos, work)
         ELSE
            CALL sbse_screened_gamma(qs_env, stda_kernel, gs_mos, work, &
                                     do_sternheimer=tddfpt_control%bse_control%do_ao)
         END IF
      END IF

      CALL timestop(handle)

   END SUBROUTINE stda_init_matrices
! **************************************************************************************************
!> \brief Calculate sTDA exchange-type contributions
!> \param qs_env ...
!> \param stda_env ...
!> \param sub_env ...
!> \param gamma_matrix sTDA exchange-type contributions
!> \param ndim ...
!> \note  Note the specific sTDA notation exchange-type integrals (ia|jb) refer to Coulomb interaction
! **************************************************************************************************
   SUBROUTINE setup_gamma(qs_env, stda_env, sub_env, gamma_matrix, ndim)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(stda_env_type)                                :: stda_env
      TYPE(tddfpt_subgroup_env_type), INTENT(IN)         :: sub_env
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: gamma_matrix
      INTEGER, INTENT(IN), OPTIONAL                      :: ndim

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'setup_gamma'
      REAL(KIND=dp), PARAMETER                           :: eps_dr = 1.0E-06_dp, rsmooth = 1.0_dp

      INTEGER                                            :: handle, i, iatom, icol, ikind, imat, &
                                                            irow, jatom, jkind, natom, nmat
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: row_blk_sizes
      LOGICAL                                            :: found
      REAL(KIND=dp)                                      :: dfcut, dgb, dr, eta, fcut, r, rcut, &
                                                            rcuta, rcutb, x
      REAL(KIND=dp), DIMENSION(3)                        :: rij
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: dgblock, gblock
      TYPE(dbcsr_distribution_type), POINTER             :: dbcsr_dist
      TYPE(neighbor_list_iterator_p_type), &
         DIMENSION(:), POINTER                           :: nl_iterator
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: n_list

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env=qs_env, natom=natom)
      dbcsr_dist => sub_env%dbcsr_dist
      ! Using the overlap list here can have a considerable effect on the number of
      ! terms calculated. This makes gamma also dependent on EPS_DEFAULT -> Overlap
      n_list => sub_env%sab_orb

      IF (PRESENT(ndim)) THEN
         nmat = ndim
      ELSE
         nmat = 1
      END IF
      CPASSERT(nmat == 1 .OR. nmat == 4)
      CPASSERT(.NOT. ASSOCIATED(gamma_matrix))
      CALL dbcsr_allocate_matrix_set(gamma_matrix, nmat)

      ALLOCATE (row_blk_sizes(natom))
      row_blk_sizes(1:natom) = 1
      DO imat = 1, nmat
         ALLOCATE (gamma_matrix(imat)%matrix)
      END DO

      CALL dbcsr_create(gamma_matrix(1)%matrix, name="gamma", dist=dbcsr_dist, &
                        matrix_type=dbcsr_type_symmetric, row_blk_size=row_blk_sizes, &
                        col_blk_size=row_blk_sizes)
      DO imat = 2, nmat
         CALL dbcsr_create(gamma_matrix(imat)%matrix, name="dgamma", dist=dbcsr_dist, &
                           matrix_type=dbcsr_type_antisymmetric, row_blk_size=row_blk_sizes, &
                           col_blk_size=row_blk_sizes)
      END DO

      DEALLOCATE (row_blk_sizes)

      ! setup the matrices using the neighbor list
      DO imat = 1, nmat
         CALL cp_dbcsr_alloc_block_from_nbl(gamma_matrix(imat)%matrix, n_list)
         CALL dbcsr_set(gamma_matrix(imat)%matrix, 0.0_dp)
      END DO

      NULLIFY (nl_iterator)
      CALL neighbor_list_iterator_create(nl_iterator, n_list)
      DO WHILE (neighbor_list_iterate(nl_iterator) == 0)
         CALL get_iterator_info(nl_iterator, ikind=ikind, jkind=jkind, &
                                iatom=iatom, jatom=jatom, r=rij)

         dr = SQRT(SUM(rij(:)**2)) ! interatomic distance

         eta = (stda_env%kind_param_set(ikind)%kind_param%hardness_param + &
                stda_env%kind_param_set(jkind)%kind_param%hardness_param)/2.0_dp

         icol = MAX(iatom, jatom)
         irow = MIN(iatom, jatom)

         NULLIFY (gblock)
         CALL dbcsr_get_block_p(matrix=gamma_matrix(1)%matrix, &
                                row=irow, col=icol, BLOCK=gblock, found=found)
         CPASSERT(found)

         ! get rcuta and rcutb
         rcuta = stda_env%kind_param_set(ikind)%kind_param%rcut
         rcutb = stda_env%kind_param_set(jkind)%kind_param%rcut
         rcut = rcuta + rcutb

         !>   Computes the short-range gamma parameter from
         !>   Nataga-Mishimoto-Ohno-Klopman formula equivalently as it is done for xTB
         IF (dr < eps_dr) THEN
            ! on site terms
            gblock(:, :) = gblock(:, :) + eta
         ELSE IF (dr > rcut) THEN
            ! do nothing
         ELSE
            IF (dr < rcut - rsmooth) THEN
               fcut = 1.0_dp
            ELSE
               r = dr - (rcut - rsmooth)
               x = r/rsmooth
               fcut = -6._dp*x**5 + 15._dp*x**4 - 10._dp*x**3 + 1._dp
            END IF
            gblock(:, :) = gblock(:, :) + &
                           fcut*(1._dp/(dr**(stda_env%alpha_param) + eta**(-stda_env%alpha_param))) &
                           **(1._dp/stda_env%alpha_param) - fcut/dr
         END IF

         IF (nmat > 1) THEN
            !>   Computes the short-range gamma parameter from
            !>   Nataga-Mishimoto-Ohno-Klopman formula equivalently as it is done for xTB
            !>   Derivatives
            IF (dr < eps_dr .OR. dr > rcut) THEN
               ! on site terms or beyond cutoff
               dgb = 0.0_dp
            ELSE
               IF (dr < rcut - rsmooth) THEN
                  fcut = 1.0_dp
                  dfcut = 0.0_dp
               ELSE
                  r = dr - (rcut - rsmooth)
                  x = r/rsmooth
                  fcut = -6._dp*x**5 + 15._dp*x**4 - 10._dp*x**3 + 1._dp
                  dfcut = -30._dp*x**4 + 60._dp*x**3 - 30._dp*x**2
                  dfcut = dfcut/rsmooth
               END IF
               dgb = dfcut*(1._dp/(dr**(stda_env%alpha_param) + eta**(-stda_env%alpha_param))) &
                     **(1._dp/stda_env%alpha_param)
               dgb = dgb - dfcut/dr + fcut/dr**2
               dgb = dgb - fcut*(1._dp/(dr**(stda_env%alpha_param) + eta**(-stda_env%alpha_param))) &
                     **(1._dp/stda_env%alpha_param + 1._dp)*dr**(stda_env%alpha_param - 1._dp)
            END IF
            DO imat = 2, nmat
               NULLIFY (dgblock)
               CALL dbcsr_get_block_p(matrix=gamma_matrix(imat)%matrix, &
                                      row=irow, col=icol, BLOCK=dgblock, found=found)
               IF (found) THEN
                  IF (dr > eps_dr) THEN
                     i = imat - 1
                     IF (irow == iatom) THEN
                        dgblock(:, :) = dgblock(:, :) + dgb*rij(i)/dr
                     ELSE
                        dgblock(:, :) = dgblock(:, :) - dgb*rij(i)/dr
                     END IF
                  END IF
               END IF
            END DO
         END IF

      END DO

      CALL neighbor_list_iterator_release(nl_iterator)

      DO imat = 1, nmat
         CALL dbcsr_finalize(gamma_matrix(imat)%matrix)
      END DO

      CALL timestop(handle)

   END SUBROUTINE setup_gamma

! **************************************************************************************************
!> \brief Calculate Lowdin MO coefficients
!> \param qs_env ...
!> \param sub_env ...
!> \param work ...
! **************************************************************************************************
   SUBROUTINE get_lowdin_mo_coefficients(qs_env, sub_env, work)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(tddfpt_subgroup_env_type), INTENT(IN)         :: sub_env
      TYPE(tddfpt_work_matrices)                         :: work

      CHARACTER(LEN=*), PARAMETER :: routineN = 'get_lowdin_mo_coefficients'

      INTEGER                                            :: handle, i, iounit, ispin, j, &
                                                            max_iter_lanczos, nactive, ndep, nsgf, &
                                                            nspins, order_lanczos
      LOGICAL                                            :: converged
      REAL(KIND=dp)                                      :: eps_lanczos, sij, threshold
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: slam
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         POINTER                                         :: local_data
      TYPE(cp_fm_struct_type), POINTER                   :: fmstruct
      TYPE(cp_fm_type)                                   :: fm_s_half, fm_work1
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrixkp_s
      TYPE(dbcsr_type)                                   :: sm_hinv
      TYPE(dbcsr_type), POINTER                          :: sm_h, sm_s
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(scf_control_type), POINTER                    :: scf_control

      CALL timeset(routineN, handle)

      NULLIFY (logger) !get output_unit
      logger => cp_get_default_logger()
      iounit = cp_logger_get_default_io_unit(logger)

      ! Calculate S^1/2 matrix
      IF (iounit > 0) THEN
         WRITE (iounit, "(1X,A)") "", &
            "-------------------------------------------------------------------------------", &
            "-                             Create Matrix SQRT(S)                           -", &
            "-------------------------------------------------------------------------------"
      END IF

      IF (sub_env%is_split) THEN
         CPABORT('SPLIT')
      ELSE
         CALL get_qs_env(qs_env=qs_env, matrix_s_kp=matrixkp_s)
         CPASSERT(ASSOCIATED(matrixkp_s))
         CPWARN_IF(SIZE(matrixkp_s, 2) > 1, "not implemented for k-points.")
         sm_s => matrixkp_s(1, 1)%matrix
      END IF
      sm_h => work%shalf

      CALL dbcsr_create(sm_hinv, template=sm_s)
      CALL dbcsr_add_on_diag(sm_h, 1.0_dp)
      threshold = 1.0e-8_dp
      order_lanczos = 3
      eps_lanczos = 1.0e-4_dp
      max_iter_lanczos = 40
      CALL matrix_sqrt_Newton_Schulz(sm_h, sm_hinv, sm_s, &
                                     threshold, order_lanczos, eps_lanczos, max_iter_lanczos, &
                                     converged=converged)
      CALL dbcsr_release(sm_hinv)
      !
      NULLIFY (qs_kind_set)
      CALL get_qs_env(qs_env=qs_env, qs_kind_set=qs_kind_set)
      ! Get the total number of contracted spherical Gaussian basis functions
      CALL get_qs_kind_set(qs_kind_set, nsgf=nsgf)
      !
      IF (.NOT. converged) THEN
         IF (iounit > 0) THEN
            WRITE (iounit, "(T3,A)") "STDA| Newton-Schulz iteration did not converge"
            WRITE (iounit, "(T3,A)") "STDA| Calculate SQRT(S) from diagonalization"
         END IF
         CALL get_qs_env(qs_env=qs_env, scf_control=scf_control)
         ! Provide full size work matrices
         CALL cp_fm_struct_create(fmstruct=fmstruct, &
                                  para_env=sub_env%para_env, &
                                  context=sub_env%blacs_env, &
                                  nrow_global=nsgf, &
                                  ncol_global=nsgf)
         CALL cp_fm_create(matrix=fm_s_half, matrix_struct=fmstruct, name="S^(1/2) MATRIX")
         CALL cp_fm_create(matrix=fm_work1, matrix_struct=fmstruct, name="TMP MATRIX")
         CALL cp_fm_struct_release(fmstruct=fmstruct)
         CALL copy_dbcsr_to_fm(sm_s, fm_s_half)
         CALL cp_fm_power(fm_s_half, fm_work1, 0.5_dp, scf_control%eps_eigval, ndep)
         IF (ndep /= 0) THEN
            CALL cp_warn(__LOCATION__, &
                         "Overlap matrix exhibits linear dependencies. At least some "// &
                         "eigenvalues have been quenched.")
         END IF
         CALL copy_fm_to_dbcsr(fm_s_half, sm_h)
         CALL cp_fm_release(fm_s_half)
         CALL cp_fm_release(fm_work1)
         IF (iounit > 0) WRITE (iounit, *)
      END IF

      nspins = SIZE(sub_env%mos_occ)

      DO ispin = 1, nspins
         CALL cp_fm_get_info(work%ctransformed(ispin), ncol_global=nactive)
         CALL cp_dbcsr_sm_fm_multiply(work%shalf, sub_env%mos_active(ispin), &
                                      work%ctransformed(ispin), nactive, alpha=1.0_dp, beta=0.0_dp)
      END DO

      ! for Lowdin forces
      CALL cp_fm_create(matrix=fm_work1, matrix_struct=work%S_eigenvectors%matrix_struct, name="TMP MATRIX")
      CALL copy_dbcsr_to_fm(sm_s, fm_work1)
      CALL choose_eigv_solver(fm_work1, work%S_eigenvectors, work%S_eigenvalues)
      CALL cp_fm_release(fm_work1)
      !
      ALLOCATE (slam(nsgf, 1))
      DO i = 1, nsgf
         IF (work%S_eigenvalues(i) > 0._dp) THEN
            slam(i, 1) = SQRT(work%S_eigenvalues(i))
         ELSE
            CPABORT("S matrix not positive definit")
         END IF
      END DO
      DO i = 1, nsgf
         CALL cp_fm_set_submatrix(work%slambda, slam, 1, i, nsgf, 1, 1.0_dp, 0.0_dp)
      END DO
      DO i = 1, nsgf
         CALL cp_fm_set_submatrix(work%slambda, slam, i, 1, 1, nsgf, 1.0_dp, 1.0_dp, .TRUE.)
      END DO
      CALL cp_fm_get_info(work%slambda, local_data=local_data)
      DO i = 1, SIZE(local_data, 2)
         DO j = 1, SIZE(local_data, 1)
            sij = local_data(j, i)
            IF (sij > 0.0_dp) sij = 1.0_dp/sij
            local_data(j, i) = sij
         END DO
      END DO
      DEALLOCATE (slam)

      CALL timestop(handle)

   END SUBROUTINE get_lowdin_mo_coefficients

! **************************************************************************************************
!> \brief Calculate Lowdin transformed Davidson trial vector X
!>        shalf (dbcsr), xvec, xt (fm) are defined in the same sub_env
!> \param shalf ...
!> \param xvec ...
!> \param xt ...
! **************************************************************************************************
   SUBROUTINE get_lowdin_x(shalf, xvec, xt)

      TYPE(dbcsr_type), INTENT(IN)                       :: shalf
      TYPE(cp_fm_type), DIMENSION(:), INTENT(IN)         :: xvec
      TYPE(cp_fm_type), DIMENSION(:), INTENT(INOUT)      :: xt

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'get_lowdin_x'

      INTEGER                                            :: handle, ispin, nactive, nspins

      CALL timeset(routineN, handle)

      nspins = SIZE(xvec)

      ! Build Lowdin transformed tilde(X)= S^1/2 X for each spin
      DO ispin = 1, nspins
         CALL cp_fm_get_info(xt(ispin), ncol_global=nactive)
         CALL cp_dbcsr_sm_fm_multiply(shalf, xvec(ispin), &
                                      xt(ispin), nactive, alpha=1.0_dp, beta=0.0_dp)
      END DO

      CALL timestop(handle)

   END SUBROUTINE get_lowdin_x

! **************************************************************************************************
!> \brief ...Calculate the sTDA kernel contribution by contracting the Lowdin MO coefficients --
!>           transition charges with the Coulomb-type or exchange-type integrals
!> \param qs_env ...
!> \param stda_control ...
!> \param stda_env ...
!> \param sub_env ...
!> \param work ...
!> \param is_rks_triplets ...
!> \param X ...
!> \param res ... vector AX with A being the sTDA matrix and X the Davidson trial vector of the
!>                eigenvalue problem A*X = omega*X
! **************************************************************************************************
   SUBROUTINE stda_calculate_kernel(qs_env, stda_control, stda_env, sub_env, &
                                    work, is_rks_triplets, X, res)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(stda_control_type)                            :: stda_control
      TYPE(stda_env_type)                                :: stda_env
      TYPE(tddfpt_subgroup_env_type)                     :: sub_env
      TYPE(tddfpt_work_matrices)                         :: work
      LOGICAL, INTENT(IN)                                :: is_rks_triplets
      TYPE(cp_fm_type), DIMENSION(:), INTENT(IN)         :: X
      TYPE(cp_fm_type), DIMENSION(:), INTENT(INOUT)      :: res

      CHARACTER(LEN=*), PARAMETER :: routineN = 'stda_calculate_kernel'
      REAL(KIND=dp), PARAMETER                           :: eps_dr = 1.0E-06_dp

      INTEGER                                            :: ewald_type, handle, ia, iatom, ikind, &
                                                            is, ispin, jatom, jkind, jspin, natom, &
                                                            nsgf, nspins
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: first_sgf, kind_of, last_sgf
      INTEGER, DIMENSION(2)                              :: nactive, nlim
      LOGICAL                                            :: calculate_forces, do_coulomb, do_ewald, &
                                                            do_exchange, do_sbse, use_virial
      REAL(KIND=dp)                                      :: alpha, bp, dr, eta, gabr, hfx, rbeta, &
                                                            spinfac
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: tcharge, tv
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: gtcharge
      REAL(KIND=dp), DIMENSION(3)                        :: rij
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: gab, pblock
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_fm_struct_type), POINTER                   :: fmstruct, fmstructjspin
      TYPE(cp_fm_type)                                   :: cvec, cvecjspin
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: xtransformed
      TYPE(cp_fm_type), POINTER                          :: ct, ctjspin
      TYPE(dbcsr_iterator_type)                          :: iter
      TYPE(dbcsr_type)                                   :: pdens
      TYPE(dbcsr_type), POINTER                          :: tempmat
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(ewald_environment_type), POINTER              :: ewald_env
      TYPE(ewald_pw_type), POINTER                       :: ewald_pw
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: n_list
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(virial_type), POINTER                         :: virial

      CALL timeset(routineN, handle)

      nactive(:) = stda_env%nactive(:)
      nspins = SIZE(X)
      spinfac = 2.0_dp
      IF (nspins == 2) spinfac = 1.0_dp

      IF (nspins == 1 .AND. is_rks_triplets) THEN
         do_coulomb = .FALSE.
      ELSE
         do_coulomb = .TRUE.
      END IF
      do_ewald = stda_control%do_ewald
      do_exchange = stda_control%do_exchange
      NULLIFY (dft_control)
      CALL get_qs_env(qs_env, dft_control=dft_control)
      do_sbse = dft_control%tddfpt2_control%do_bse

      para_env => sub_env%para_env

      CALL get_qs_env(qs_env, natom=natom, cell=cell, &
                      particle_set=particle_set, qs_kind_set=qs_kind_set)
      ALLOCATE (first_sgf(natom))
      ALLOCATE (last_sgf(natom))
      CALL get_particle_set(particle_set, qs_kind_set, first_sgf=first_sgf, last_sgf=last_sgf)

      ! calculate Loewdin transformed Davidson trial vector tilde(X)=S^1/2*X
      ! and tilde(tilde(X))=S^1/2_A*tilde(X)_A
      ALLOCATE (xtransformed(nspins))
      DO ispin = 1, nspins
         NULLIFY (fmstruct)
         ct => work%ctransformed(ispin)
         CALL cp_fm_get_info(ct, matrix_struct=fmstruct)
         CALL cp_fm_create(matrix=xtransformed(ispin), matrix_struct=fmstruct, name="XTRANSFORMED")
      END DO
      CALL get_lowdin_x(work%shalf, X, xtransformed)

      ALLOCATE (tcharge(natom), gtcharge(natom, 1))

      DO ispin = 1, nspins
         CALL cp_fm_set_all(res(ispin), 0.0_dp)
      END DO

      DO ispin = 1, nspins
         ct => work%ctransformed(ispin)
         CALL cp_fm_get_info(ct, matrix_struct=fmstruct, nrow_global=nsgf)
         ALLOCATE (tv(nsgf))
         CALL cp_fm_create(cvec, fmstruct)
         !
         ! *** Coulomb contribution
         !
         IF (do_coulomb) THEN
            tcharge(:) = 0.0_dp
            DO jspin = 1, nspins
               ctjspin => work%ctransformed(jspin)
               CALL cp_fm_get_info(ctjspin, matrix_struct=fmstructjspin)
               CALL cp_fm_get_info(ctjspin, matrix_struct=fmstructjspin, nrow_global=nsgf)
               CALL cp_fm_create(cvecjspin, fmstructjspin)
               ! CV(mu,j) = CT(mu,j)*XT(mu,j)
               CALL cp_fm_schur_product(ctjspin, xtransformed(jspin), cvecjspin)
               ! TV(mu) = SUM_j CV(mu,j)
               CALL cp_fm_vectorssum(cvecjspin, tv, "R")
               ! contract charges
               ! TC(a) = SUM_(mu of a) TV(mu)
               DO ia = 1, natom
                  DO is = first_sgf(ia), last_sgf(ia)
                     tcharge(ia) = tcharge(ia) + tv(is)
                  END DO
               END DO
               CALL cp_fm_release(cvecjspin)
            END DO !jspin
            ! Apply tcharge*gab -> gtcharge
            ! gT(b) = SUM_a g(a,b)*TC(a)
            ! gab = work%gamma_exchange(1)%matrix
            gtcharge = 0.0_dp
            ! short range contribution
            tempmat => work%gamma_exchange(1)%matrix
            CALL dbcsr_iterator_start(iter, tempmat)
            DO WHILE (dbcsr_iterator_blocks_left(iter))
               CALL dbcsr_iterator_next_block(iter, iatom, jatom, gab)
               gtcharge(iatom, 1) = gtcharge(iatom, 1) + gab(1, 1)*tcharge(jatom)
               IF (iatom /= jatom) THEN
                  gtcharge(jatom, 1) = gtcharge(jatom, 1) + gab(1, 1)*tcharge(iatom)
               END IF
            END DO
            CALL dbcsr_iterator_stop(iter)
            ! Ewald long range contribution
            IF (do_ewald) THEN
               ewald_env => work%ewald_env
               ewald_pw => work%ewald_pw
               CALL ewald_env_get(ewald_env, alpha=alpha, ewald_type=ewald_type)
               CALL get_qs_env(qs_env=qs_env, virial=virial)
               use_virial = .FALSE.
               calculate_forces = .FALSE.
               n_list => sub_env%sab_orb
               CALL tb_ewald_overlap(gtcharge, tcharge, alpha, n_list, virial, use_virial)
               CALL tb_spme_evaluate(ewald_env, ewald_pw, particle_set, cell, &
                                     gtcharge, tcharge, calculate_forces, virial, use_virial)
               ! add self charge interaction contribution
               IF (para_env%is_source()) THEN
                  gtcharge(:, 1) = gtcharge(:, 1) - 2._dp*alpha*oorootpi*tcharge(:)
               END IF
            ELSE
               nlim = get_limit(natom, para_env%num_pe, para_env%mepos)
               DO iatom = nlim(1), nlim(2)
                  DO jatom = 1, iatom - 1
                     rij = particle_set(iatom)%r - particle_set(jatom)%r
                     rij = pbc(rij, cell)
                     dr = SQRT(SUM(rij(:)**2))
                     IF (dr > 1.e-6_dp) THEN
                        gtcharge(iatom, 1) = gtcharge(iatom, 1) + tcharge(jatom)/dr
                        gtcharge(jatom, 1) = gtcharge(jatom, 1) + tcharge(iatom)/dr
                     END IF
                  END DO
               END DO
            END IF
            CALL para_env%sum(gtcharge)
            ! expand charges
            ! TV(mu) = TC(a of mu)
            tv(1:nsgf) = 0.0_dp
            DO ia = 1, natom
               DO is = first_sgf(ia), last_sgf(ia)
                  tv(is) = gtcharge(ia, 1)
               END DO
            END DO
            ! CV(mu,i) = TV(mu)*CV(mu,i)
            ct => work%ctransformed(ispin)
            CALL cp_fm_to_fm(ct, cvec)
            CALL cp_fm_row_scale(cvec, tv)
            ! rho(nu,i) = rho(nu,i) + Shalf(nu,mu)*CV(mu,i)
            CALL cp_dbcsr_sm_fm_multiply(work%shalf, cvec, res(ispin), nactive(ispin), spinfac, 1.0_dp)
         END IF
         !
         ! *** Exchange contribution
         !
         IF (do_exchange .OR. do_sbse) THEN ! option to explicitly switch off exchange
            ! (exchange contributes also if hfx_fraction=0)
            CALL get_qs_env(qs_env=qs_env, atomic_kind_set=atomic_kind_set)
            CALL get_atomic_kind_set(atomic_kind_set=atomic_kind_set, kind_of=kind_of)
            !
            tempmat => work%shalf
            CALL dbcsr_create(pdens, template=tempmat, matrix_type=dbcsr_type_no_symmetry)
            ! P(nu,mu) = SUM_j XT(nu,j)*CT(mu,j)
            ct => work%ctransformed(ispin)
            CALL dbcsr_set(pdens, 0.0_dp)
            CALL cp_dbcsr_plus_fm_fm_t(pdens, xtransformed(ispin), ct, nactive(ispin), &
                                       1.0_dp, keep_sparsity=.FALSE.)
            CALL dbcsr_filter(pdens, stda_env%eps_td_filter)
            ! Apply PP*gab -> PP; gab = gamma_coulomb
            ! P(nu,mu) = P(nu,mu)*g(a of nu,b of mu)
            bp = stda_env%beta_param
            IF (.NOT. do_sbse) THEN
               hfx = stda_env%hfx_fraction
            ELSE
               hfx = 1.0_dp
            END IF
            CALL dbcsr_iterator_start(iter, pdens)
            DO WHILE (dbcsr_iterator_blocks_left(iter))
               CALL dbcsr_iterator_next_block(iter, iatom, jatom, pblock)
               rij = particle_set(iatom)%r - particle_set(jatom)%r
               rij = pbc(rij, cell)
               dr = SQRT(SUM(rij(:)**2))
               ikind = kind_of(iatom)
               jkind = kind_of(jatom)
               eta = (stda_env%kind_param_set(ikind)%kind_param%hardness_param + &
                      stda_env%kind_param_set(jkind)%kind_param%hardness_param)/2.0_dp
               rbeta = dr**bp
               IF (hfx > 0.0_dp) THEN
                  gabr = (1._dp/(rbeta + (hfx*eta)**(-bp)))**(1._dp/bp)
               ELSE
                  IF (dr < eps_dr) THEN
                     gabr = 0.0_dp
                  ELSE
                     gabr = 1._dp/dr
                  END IF
               END IF
               ! sBSE: screened instead of bare interaction
               IF (ALLOCATED(stda_env%bse_w_atom)) gabr = stda_env%bse_w_atom(iatom, jatom)
               pblock = gabr*pblock
            END DO
            CALL dbcsr_iterator_stop(iter)
            ! CV(mu,i) = P(nu,mu)*CT(mu,i)
            CALL cp_dbcsr_sm_fm_multiply(pdens, ct, cvec, nactive(ispin), 1.0_dp, 0.0_dp)
            ! rho(nu,i) = rho(nu,i) + ShalfP(nu,mu)*CV(mu,i)
            CALL cp_dbcsr_sm_fm_multiply(work%shalf, cvec, res(ispin), nactive(ispin), -1.0_dp, 1.0_dp)
            !
            CALL dbcsr_release(pdens)
            DEALLOCATE (kind_of)
         END IF
         !
         CALL cp_fm_release(cvec)
         DEALLOCATE (tv)
      END DO

      CALL cp_fm_release(xtransformed)
      DEALLOCATE (tcharge, gtcharge)
      DEALLOCATE (first_sgf, last_sgf)

      CALL timestop(handle)

   END SUBROUTINE stda_calculate_kernel
! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param stda_kernel ...
!> \param work ...
! **************************************************************************************************
   SUBROUTINE init_sbse_integrals(qs_env, stda_kernel, work)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(stda_env_type)                                :: stda_kernel
      TYPE(tddfpt_work_matrices)                         :: work

      CHARACTER(LEN=*), PARAMETER :: routineN = 'init_sbse_integrals'

      INTEGER                                            :: handle, ispin, nao, noo, nspins, nvo, nvv
      INTEGER, DIMENSION(2)                              :: nactive, nvirt
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_struct_type), POINTER                   :: fmstruct
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      NULLIFY (mos, blacs_env, para_env)
      CALL get_qs_env(qs_env, mos=mos, blacs_env=blacs_env, para_env=para_env)
      nspins = SIZE(mos)
      DO ispin = 1, nspins
         CALL get_mo_set(mos(ispin), homo=nactive(ispin), nao=nao)
         nvirt(ispin) = nao - nactive(ispin)
         nvo = nvirt(ispin)*nactive(ispin)
         noo = nactive(ispin)*nactive(ispin)
         nvv = nvirt(ispin)*nvirt(ispin)

         NULLIFY (fmstruct)
         CALL cp_fm_struct_create(fmstruct=fmstruct, para_env=para_env, &
                                  context=blacs_env, nrow_global=nvo, ncol_global=nvo)
         ALLOCATE (stda_kernel%bse_v_semi)
         CALL cp_fm_create(stda_kernel%bse_v_semi, fmstruct, set_zero=.TRUE.)
         CALL cp_fm_struct_release(fmstruct)

         NULLIFY (fmstruct)
         CALL cp_fm_struct_create(fmstruct=fmstruct, para_env=para_env, &
                                  context=blacs_env, nrow_global=noo, ncol_global=nvo)
         ALLOCATE (stda_kernel%bse_vijia_semi)
         CALL cp_fm_create(stda_kernel%bse_vijia_semi, fmstruct, set_zero=.TRUE.)
         CALL cp_fm_struct_release(fmstruct)

         NULLIFY (fmstruct)
         CALL cp_fm_struct_create(fmstruct=fmstruct, para_env=para_env, &
                                  context=blacs_env, nrow_global=nvo, ncol_global=nvv)
         ALLOCATE (stda_kernel%bse_viabc_semi)
         CALL cp_fm_create(stda_kernel%bse_viabc_semi, fmstruct, set_zero=.TRUE.)
         CALL cp_fm_struct_release(fmstruct)

         NULLIFY (work%ctransformedvirt)
         ALLOCATE (work%ctransformedvirt(nspins))
         NULLIFY (fmstruct)
         CALL cp_fm_struct_create(fmstruct=fmstruct, para_env=para_env, &
                                  context=blacs_env, nrow_global=nao, ncol_global=nvirt(ispin))
         CALL cp_fm_create(work%ctransformedvirt(ispin), fmstruct)
         CALL cp_fm_struct_release(fmstruct)
      END DO

      CALL timestop(handle)
   END SUBROUTINE init_sbse_integrals

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param stda_kernel ...
!> \param gs_mos ...
!> \param work ...
! **************************************************************************************************
   SUBROUTINE sbse_integrals(qs_env, stda_kernel, gs_mos, work)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(stda_env_type)                                :: stda_kernel
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         POINTER                                         :: gs_mos
      TYPE(tddfpt_work_matrices)                         :: work

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'sbse_integrals'

      INTEGER                                            :: handle, iatom, ikind, ispin, jatom, &
                                                            jkind, nao, natom, nbas, noo, nov, &
                                                            nspins, nvv
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: first_sgf, kind_of, last_sgf
      INTEGER, DIMENSION(2)                              :: nactive, nvirt
      REAL(KIND=dp)                                      :: bp, dr, eta, rbeta
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: gam
      REAL(KIND=dp), DIMENSION(3)                        :: rij
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_type)                                   :: fm_gam, q_oo, q_ov, q_vv, t_oo, t_ov
      TYPE(cp_fm_type), POINTER                          :: ct, ctvirt
      TYPE(dbcsr_iterator_type)                          :: iter
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s
      TYPE(dbcsr_type), POINTER                          :: sm_h, tempmat
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL timeset(routineN, handle)

      nspins = SIZE(gs_mos)

      DO ispin = 1, nspins
         NULLIFY (cell, blacs_env, para_env, matrix_s, particle_set, qs_kind_set)
         CALL get_qs_env(qs_env, matrix_s=matrix_s, particle_set=particle_set, &
                         qs_kind_set=qs_kind_set, cell=cell)
         CALL cp_fm_get_info(gs_mos(ispin)%mos_occ, nrow_global=nao, ncol_global=nactive(ispin), &
                             context=blacs_env, para_env=para_env)
         CALL cp_fm_get_info(gs_mos(ispin)%mos_virt, ncol_global=nvirt(ispin))
         natom = SIZE(particle_set)
         noo = nactive(ispin)*nactive(ispin)
         nov = nactive(ispin)*nvirt(ispin)
         nvv = nvirt(ispin)*nvirt(ispin)

         ALLOCATE (first_sgf(natom), last_sgf(natom))
         CALL get_particle_set(particle_set, qs_kind_set, &
                               first_sgf=first_sgf, last_sgf=last_sgf)

         ! --- C' = S^(1/2) C
         sm_h => work%shalf
         ct => work%ctransformed(ispin)
         CALL cp_fm_get_info(work%ctransformed(ispin), ncol_global=nactive(ispin))
         CALL cp_dbcsr_sm_fm_multiply(work%shalf, gs_mos(ispin)%mos_virt, &
                                      work%ctransformedvirt(ispin), nvirt(ispin), alpha=1.0_dp, beta=0.0_dp)
         ctvirt => work%ctransformedvirt(ispin)

         ! --- charges q(pq, A)
         CALL new_fm(q_oo, nactive(ispin)*nactive(ispin), natom, para_env, blacs_env)
         CALL new_fm(q_ov, nactive(ispin)*nvirt(ispin), natom, para_env, blacs_env)
         CALL new_fm(q_vv, nvirt(ispin)*nvirt(ispin), natom, para_env, blacs_env)
         DO iatom = 1, natom
            nbas = last_sgf(iatom) - first_sgf(iatom) + 1
            CALL atom_charges(ct, ct, nactive(ispin), nactive(ispin), q_oo, iatom, nbas, &
                              para_env, blacs_env, first_sgf)
            CALL atom_charges(ct, ctvirt, nactive(ispin), nvirt(ispin), q_ov, iatom, nbas, &
                              para_env, blacs_env, first_sgf)
            CALL atom_charges(ctvirt, ctvirt, nvirt(ispin), nvirt(ispin), q_vv, iatom, nbas, &
                              para_env, blacs_env, first_sgf)
         END DO

         ! get gamma (no scaling, implying alpha and beta of sTDA K)
         ALLOCATE (gam(natom, natom))
         gam = 0.0_dp
         CALL get_qs_env(qs_env=qs_env, atomic_kind_set=atomic_kind_set)
         CALL get_atomic_kind_set(atomic_kind_set=atomic_kind_set, kind_of=kind_of)
         bp = stda_kernel%beta_param
         tempmat => work%gamma_exchange(1)%matrix
         CALL dbcsr_iterator_start(iter, tempmat)
         DO WHILE (dbcsr_iterator_blocks_left(iter))
            CALL dbcsr_iterator_next_block(iter, iatom, jatom)
            rij = particle_set(iatom)%r - particle_set(jatom)%r
            rij = pbc(rij, cell)
            dr = SQRT(SUM(rij(:)**2))
            ikind = kind_of(iatom)
            jkind = kind_of(jatom)
            eta = (stda_kernel%kind_param_set(ikind)%kind_param%hardness_param + &
                   stda_kernel%kind_param_set(jkind)%kind_param%hardness_param)/2.0_dp
            rbeta = dr**bp
            gam(iatom, jatom) = (1._dp/(rbeta + (eta)**(-bp)))**(1._dp/bp)
            gam(jatom, iatom) = gam(iatom, jatom)
            !   IF (dr < eps_dr) THEN
            !      gam(iatom,jatom) = 0.0_dp
            !   END IF
         END DO
         CALL dbcsr_iterator_stop(iter)
         CALL para_env%sum(gam)
         DEALLOCATE (kind_of)
         CALL new_fm(fm_gam, natom, natom, para_env, blacs_env)
         CALL cp_fm_set_submatrix(fm_gam, gam)

         ! --- integrals
         CALL new_fm(t_oo, noo, natom, para_env, blacs_env)
         CALL new_fm(t_ov, nov, natom, para_env, blacs_env)
         CALL parallel_gemm("N", "N", noo, natom, natom, 1.0_dp, q_oo, fm_gam, 0.0_dp, t_oo)
         CALL parallel_gemm("N", "N", nov, natom, natom, 1.0_dp, q_ov, fm_gam, 0.0_dp, t_ov)

         CALL cp_fm_release(fm_gam)

         ! (ij|kc)
         CALL parallel_gemm("N", "T", noo, nov, natom, 1.0_dp, t_oo, q_ov, &
                            0.0_dp, stda_kernel%bse_vijia_semi)
         ! (kc|ab)
         CALL parallel_gemm("N", "T", nov, nvv, natom, 1.0_dp, t_ov, q_vv, &
                            0.0_dp, stda_kernel%bse_viabc_semi)
         ! 2(ia|jb), same convention as bse_v_matrix_MO
         CALL parallel_gemm("N", "T", nov, nov, natom, 2.0_dp, t_ov, q_ov, &
                            0.0_dp, stda_kernel%bse_v_semi)

         CALL cp_fm_release(q_oo); CALL cp_fm_release(q_ov); CALL cp_fm_release(q_vv)
         DEALLOCATE (gam); CALL cp_fm_release(t_oo); CALL cp_fm_release(t_ov)
         DEALLOCATE (first_sgf, last_sgf)
      END DO ! ispin
      CALL timestop(handle)

   END SUBROUTINE sbse_integrals

! **************************************************************************************************
!> \brief ...
!> \param fm ...
!> \param nrow ...
!> \param ncol ...
!> \param para_env ...
!> \param blacs_env ...
! **************************************************************************************************
   SUBROUTINE new_fm(fm, nrow, ncol, para_env, blacs_env)
      TYPE(cp_fm_type), INTENT(OUT)                      :: fm
      INTEGER, INTENT(IN)                                :: nrow, ncol
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env

      TYPE(cp_fm_struct_type), POINTER                   :: str

      CALL cp_fm_struct_create(str, context=blacs_env, para_env=para_env, &
                               nrow_global=nrow, ncol_global=ncol)
      CALL cp_fm_create(fm, str)
      CALL cp_fm_struct_release(str)
   END SUBROUTINE new_fm

! **************************************************************************************************
!> \brief ...
!> \param X ...
!> \param Y ...
!> \param n ...
!> \param m ...
!> \param q ...
!> \param iatom ...
!> \param nbas ...
!> \param para_env ...
!> \param blacs_env ...
!> \param first_sgf ...
! **************************************************************************************************
   SUBROUTINE atom_charges(X, Y, n, m, q, iatom, nbas, para_env, blacs_env, first_sgf)
      TYPE(cp_fm_type), INTENT(IN)                       :: X, Y
      INTEGER, INTENT(IN)                                :: n, m
      TYPE(cp_fm_type), INTENT(IN)                       :: q
      INTEGER, INTENT(IN)                                :: iatom, nbas
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: first_sgf

      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: buf, col
      TYPE(cp_fm_type)                                   :: tmp

      CALL new_fm(tmp, n, m, para_env, blacs_env)
      CALL parallel_gemm("T", "N", n, m, nbas, 1.0_dp, X, Y, 0.0_dp, tmp, &
                         a_first_row=first_sgf(iatom), b_first_row=first_sgf(iatom))
      ALLOCATE (buf(n, m), col(n*m, 1))
      CALL cp_fm_get_submatrix(tmp, buf)
      col(:, 1) = RESHAPE(TRANSPOSE(buf), [n*m])
      CALL cp_fm_set_submatrix(q, col, start_row=1, start_col=iatom, &
                               n_rows=n*m, n_cols=1)
      DEALLOCATE (buf, col)
      CALL cp_fm_release(tmp)
   END SUBROUTINE atom_charges

! **************************************************************************************************

! **************************************************************************************************
!> \brief Atom-resolved static screened interaction of sBSE, W = (1 + 4 gamma Pi)^-1 gamma with
!>        Pi_AB = sum_ia q_ia^A q_ia^B / (e_a - e_i), KS orbital energies
!> \param qs_env ...
!> \param stda_kernel ...
!> \param gs_mos ...
!> \param work ...
!> \param do_sternheimer ...
! **************************************************************************************************
   SUBROUTINE sbse_screened_gamma(qs_env, stda_kernel, gs_mos, work, do_sternheimer)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(stda_env_type)                                :: stda_kernel
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         POINTER                                         :: gs_mos
      TYPE(tddfpt_work_matrices)                         :: work
      LOGICAL, INTENT(IN)                                :: do_sternheimer

      CHARACTER(LEN=*), PARAMETER :: routineN = 'sbse_screened_gamma'

      INTEGER                                            :: a, handle, i, iatom, ikind, info, &
                                                            iounit, jatom, jkind, nact, nao, &
                                                            natom, nocc, nvirt
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: first_sgf, ipiv, kind_of, last_sgf
      REAL(KIND=dp)                                      :: bp, dr, eta
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: co, cv, gam, lhs, pimat, q, w
      REAL(KIND=dp), DIMENSION(3)                        :: rij
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_fm_type)                                   :: fm_cv
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL timeset(routineN, handle)

      IF (SIZE(gs_mos) /= 1) CPABORT("sBSE: closed shell only")

      NULLIFY (atomic_kind_set, cell, particle_set, qs_kind_set)
      CALL get_qs_env(qs_env, particle_set=particle_set, qs_kind_set=qs_kind_set, cell=cell, &
                      atomic_kind_set=atomic_kind_set)
      CALL get_atomic_kind_set(atomic_kind_set=atomic_kind_set, kind_of=kind_of)
      natom = SIZE(particle_set)
      ALLOCATE (first_sgf(natom), last_sgf(natom))
      CALL get_particle_set(particle_set, qs_kind_set, first_sgf=first_sgf, last_sgf=last_sgf)

      ! Loewdin coefficients S^(1/2) C of occupied and virtual orbitals
      CALL cp_fm_get_info(gs_mos(1)%mos_occ, nrow_global=nao, ncol_global=nocc)
      CALL cp_fm_get_info(gs_mos(1)%mos_virt, ncol_global=nvirt)
      CALL cp_fm_get_info(work%ctransformed(1), ncol_global=nact)
      IF (nact /= nocc) CPABORT("sBSE: all occupied orbitals must be active")
      ALLOCATE (co(nao, nocc), pimat(natom, natom))
      CALL cp_fm_get_submatrix(work%ctransformed(1), co)

      IF (do_sternheimer) THEN
         ! no virtual orbitals: linear response of the occupied ones
         CALL sbse_pi_sternheimer(qs_env, work, gs_mos, co, first_sgf, last_sgf, pimat)
      ELSE
         ALLOCATE (cv(nao, nvirt))
         CALL cp_fm_create(fm_cv, gs_mos(1)%mos_virt%matrix_struct)
         CALL cp_dbcsr_sm_fm_multiply(work%shalf, gs_mos(1)%mos_virt, fm_cv, nvirt, &
                                      alpha=1.0_dp, beta=0.0_dp)
         CALL cp_fm_get_submatrix(fm_cv, cv)
         CALL cp_fm_release(fm_cv)

         ! Pi_AB, one occupied orbital at a time
         ALLOCATE (q(nvirt, natom))
         pimat(:, :) = 0.0_dp
         DO i = 1, nocc
            DO iatom = 1, natom
               DO a = 1, nvirt
                  q(a, iatom) = DOT_PRODUCT(co(first_sgf(iatom):last_sgf(iatom), i), &
                                            cv(first_sgf(iatom):last_sgf(iatom), a))
               END DO
            END DO
            DO a = 1, nvirt
               q(a, :) = q(a, :)/SQRT(gs_mos(1)%evals_virt(a) - gs_mos(1)%evals_occ(i))
            END DO
            pimat(:, :) = pimat + MATMUL(TRANSPOSE(q), q)
         END DO
      END IF

      ! gamma_AB with the same formula as the bare term of stda_calculate_kernel
      ALLOCATE (gam(natom, natom), lhs(natom, natom), w(natom, natom), ipiv(natom))
      bp = stda_kernel%beta_param
      DO iatom = 1, natom
         DO jatom = 1, natom
            rij = particle_set(iatom)%r - particle_set(jatom)%r
            rij = pbc(rij, cell)
            dr = SQRT(SUM(rij(:)**2))
            ikind = kind_of(iatom)
            jkind = kind_of(jatom)
            eta = (stda_kernel%kind_param_set(ikind)%kind_param%hardness_param + &
                   stda_kernel%kind_param_set(jkind)%kind_param%hardness_param)/2.0_dp
            gam(iatom, jatom) = (1._dp/(dr**bp + eta**(-bp)))**(1._dp/bp)
         END DO
      END DO

      ! (1 + 4 gamma Pi) W = gamma
      lhs(:, :) = 4.0_dp*MATMUL(gam, pimat)
      DO iatom = 1, natom
         lhs(iatom, iatom) = lhs(iatom, iatom) + 1.0_dp
      END DO
      w(:, :) = gam
      CALL dgesv(natom, natom, lhs, natom, ipiv, w, natom, info)
      IF (info /= 0) CPABORT("sBSE: could not solve for the screened interaction")

      IF (ALLOCATED(stda_kernel%bse_w_atom)) DEALLOCATE (stda_kernel%bse_w_atom)
      ALLOCATE (stda_kernel%bse_w_atom(natom, natom))
      stda_kernel%bse_w_atom(:, :) = 0.5_dp*(w + TRANSPOSE(w))

      iounit = cp_logger_get_default_io_unit()
      IF (iounit > 0) WRITE (iounit, "(T2,A)") "sBSE| Atomic-charge screened interaction W built"

      CALL timestop(handle)

   END SUBROUTINE sbse_screened_gamma

! **************************************************************************************************
!> \brief Pi_AB of sBSE without virtual orbitals. In the Loewdin basis, solve for every occupied i
!>        Q (F - e_i) Q x_i^B = Q P^B c_i with Q = 1 - C C^T (occupied C), then
!>        Pi_AB = sum_i c_i^T P^A x_i^B, P^A projecting on the basis functions of atom A
!> \param qs_env ...
!> \param work ...
!> \param gs_mos occupied orbitals and their energies; the virtual ones are not touched
!> \param co Loewdin coefficients S^(1/2) C of the occupied orbitals
!> \param first_sgf ...
!> \param last_sgf ...
!> \param pimat ...
! **************************************************************************************************
   SUBROUTINE sbse_pi_sternheimer(qs_env, work, gs_mos, co, first_sgf, last_sgf, pimat)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(tddfpt_work_matrices)                         :: work
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         POINTER                                         :: gs_mos
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: co
      INTEGER, DIMENSION(:), INTENT(IN)                  :: first_sgf, last_sgf
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: pimat

      CHARACTER(LEN=*), PARAMETER :: routineN = 'sbse_pi_sternheimer'
      REAL(KIND=dp), PARAMETER                           :: eps_cg = 1.0E-10_dp

      INTEGER                                            :: handle, i, iatom, info, iounit, iter, &
                                                            max_iter, maxit_used, mu, nao, natom, &
                                                            nocc, nu
      REAL(KIND=dp)                                      :: ei, pap, residual, rznew, step
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: diag, pocc, rz
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: ap, fmat, h0, p, qmat, r, shi, x, z
      TYPE(cp_fm_struct_type), POINTER                   :: fmstruct
      TYPE(cp_fm_type)                                   :: fm_work
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_ks
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      nao = SIZE(co, 1)
      nocc = SIZE(co, 2)
      natom = SIZE(first_sgf)
      NULLIFY (matrix_ks, fmstruct)
      CALL get_qs_env(qs_env, matrix_ks=matrix_ks)
      para_env => gs_mos(1)%mos_occ%matrix_struct%para_env

      ! replicated S^(1/2) and KS matrix
      CALL cp_fm_struct_create(fmstruct, context=gs_mos(1)%mos_occ%matrix_struct%context, &
                               para_env=para_env, nrow_global=nao, ncol_global=nao)
      CALL cp_fm_create(fm_work, fmstruct)
      CALL cp_fm_struct_release(fmstruct)
      ALLOCATE (shi(nao, nao), fmat(nao, nao))
      CALL copy_dbcsr_to_fm(work%shalf, fm_work)
      CALL cp_fm_get_submatrix(fm_work, shi)
      CALL copy_dbcsr_to_fm(matrix_ks(1)%matrix, fm_work)
      CALL cp_fm_get_submatrix(fm_work, fmat)
      CALL cp_fm_release(fm_work)

      ! F' = S^(-1/2) F S^(-1/2)
      CALL dpotrf("U", nao, shi, nao, info)
      IF (info /= 0) CPABORT("sBSE Sternheimer: S^(1/2) is not positive definite")
      CALL dpotri("U", nao, shi, nao, info)
      IF (info /= 0) CPABORT("sBSE Sternheimer: could not invert S^(1/2)")
      DO nu = 1, nao
         DO mu = nu + 1, nao
            shi(mu, nu) = shi(nu, mu)
         END DO
      END DO
      fmat(:, :) = MATMUL(shi, MATMUL(fmat, shi))

      ! the orbitals and their energies have to be eigenpairs of this KS matrix
      ALLOCATE (ap(nao, nocc))
      ap(:, :) = MATMUL(fmat, co)
      DO i = 1, nocc
         ap(:, i) = ap(:, i) - gs_mos(1)%evals_occ(i)*co(:, i)
      END DO
      residual = MAXVAL(ABS(ap))
      DEALLOCATE (ap)
      IF (residual > 1.0E-3_dp) CPABORT("sBSE Sternheimer: KS matrix and orbitals do not match")

      ! H0 = Q F' Q
      ALLOCATE (qmat(nao, nao), h0(nao, nao), pocc(nao))
      qmat(:, :) = -MATMUL(co, TRANSPOSE(co))
      DO mu = 1, nao
         pocc(mu) = -qmat(mu, mu)
         qmat(mu, mu) = qmat(mu, mu) + 1.0_dp
      END DO
      h0(:, :) = MATMUL(qmat, MATMUL(fmat, qmat))
      DEALLOCATE (qmat, fmat, shi)

      ALLOCATE (x(nao, natom), r(nao, natom), z(nao, natom), p(nao, natom), ap(nao, natom))
      ALLOCATE (diag(nao), rz(natom))
      pimat(:, :) = 0.0_dp
      max_iter = 10*nao
      maxit_used = 0
      DO i = para_env%mepos + 1, nocc, para_env%num_pe
         ei = gs_mos(1)%evals_occ(i)
         ! right-hand sides Q P^B c_i, one column per atom
         r(:, :) = 0.0_dp
         DO iatom = 1, natom
            r(first_sgf(iatom):last_sgf(iatom), iatom) = co(first_sgf(iatom):last_sgf(iatom), i)
         END DO
         r(:, :) = r - MATMUL(co, MATMUL(TRANSPOSE(co), r))
         ! operator H0 - e_i + (1 + e_i) C C^T : positive definite, equal to 1 on the occupied space
         DO mu = 1, nao
            diag(mu) = MAX(h0(mu, mu) - ei + (1.0_dp + ei)*pocc(mu), 0.1_dp)
         END DO
         ! preconditioned conjugate gradients, all atoms at once
         x(:, :) = 0.0_dp
         DO iatom = 1, natom
            z(:, iatom) = r(:, iatom)/diag(:)
            rz(iatom) = DOT_PRODUCT(r(:, iatom), z(:, iatom))
         END DO
         p(:, :) = z
         DO iter = 1, max_iter
            IF (MAXVAL(ABS(r)) < eps_cg) EXIT
            ap(:, :) = MATMUL(h0, p) - ei*p + (1.0_dp + ei)*MATMUL(co, MATMUL(TRANSPOSE(co), p))
            DO iatom = 1, natom
               IF (MAXVAL(ABS(r(:, iatom))) < eps_cg) CYCLE
               pap = DOT_PRODUCT(p(:, iatom), ap(:, iatom))
               IF (pap <= 0.0_dp) CPABORT("sBSE Sternheimer: operator not positive definite")
               step = rz(iatom)/pap
               x(:, iatom) = x(:, iatom) + step*p(:, iatom)
               r(:, iatom) = r(:, iatom) - step*ap(:, iatom)
               z(:, iatom) = r(:, iatom)/diag(:)
               rznew = DOT_PRODUCT(r(:, iatom), z(:, iatom))
               p(:, iatom) = z(:, iatom) + (rznew/rz(iatom))*p(:, iatom)
               rz(iatom) = rznew
            END DO
         END DO
         IF (MAXVAL(ABS(r)) >= eps_cg) CPABORT("sBSE Sternheimer: CG not converged")
         maxit_used = MAX(maxit_used, iter - 1)
         DO iatom = 1, natom
            DO mu = first_sgf(iatom), last_sgf(iatom)
               pimat(iatom, :) = pimat(iatom, :) + co(mu, i)*x(mu, :)
            END DO
         END DO
      END DO
      CALL para_env%sum(pimat)
      CALL para_env%max(maxit_used)
      pimat = 0.5_dp*(pimat + TRANSPOSE(pimat))

      iounit = cp_logger_get_default_io_unit()
      IF (iounit > 0) THEN
         WRITE (iounit, "(T2,A,I6,A,ES10.2)") &
            "sBSE| Sternheimer Pi built, max CG iterations", maxit_used, ", KS residual", residual
      END IF

      CALL timestop(handle)

   END SUBROUTINE sbse_pi_sternheimer

END MODULE qs_tddfpt2_stda_utils
