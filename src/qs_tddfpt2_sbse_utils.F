!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!
! **************************************************************************************************
!> \brief Simplified Bethe-Salpeter equation (sBSE).
! **************************************************************************************************
MODULE qs_tddfpt2_sbse_utils

   USE atomic_kind_types,               ONLY: atomic_kind_type,&
                                              get_atomic_kind_set
   USE cell_types,                      ONLY: cell_type,&
                                              pbc
   USE cp_dbcsr_api,                    ONLY: dbcsr_iterator_blocks_left,&
                                              dbcsr_iterator_next_block,&
                                              dbcsr_iterator_start,&
                                              dbcsr_iterator_stop,&
                                              dbcsr_iterator_type,&
                                              dbcsr_p_type,&
                                              dbcsr_type
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm
   USE cp_fm_basic_linalg,              ONLY: cp_fm_column_scale,&
                                              cp_fm_row_scale,&
                                              cp_fm_scale_and_add,&
                                              cp_fm_schur_product,&
                                              cp_fm_triangular_multiply
   USE cp_fm_cholesky,                  ONLY: cp_fm_cholesky_decompose
   USE cp_fm_diag,                      ONLY: cp_fm_power
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_info,&
                                              cp_fm_get_submatrix,&
                                              cp_fm_release,&
                                              cp_fm_set_all,&
                                              cp_fm_set_submatrix,&
                                              cp_fm_to_fm,&
                                              cp_fm_type
   USE cp_log_handling,                 ONLY: cp_logger_get_default_io_unit
   USE exstates_types,                  ONLY: excited_energy_type
   USE kinds,                           ONLY: dp
   USE message_passing,                 ONLY: mp_para_env_type
   USE minimax_exp,                     ONLY: get_exp_minimax_coeff
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE particle_methods,                ONLY: get_particle_set
   USE particle_types,                  ONLY: particle_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_kind_types,                   ONLY: qs_kind_type
   USE qs_tddfpt2_stda_types,           ONLY: stda_env_type
   USE qs_tddfpt2_types,                ONLY: tddfpt_ground_state_mos,&
                                              tddfpt_work_matrices
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'qs_tddfpt2_sbse_utils'

   PUBLIC::  release_sbse_integrals, sbse_screened_gamma

CONTAINS

! **************************************************************************************************
!> \brief ...
!> \param stda_kernel ...
!> \param work_matrices ...
! **************************************************************************************************
   SUBROUTINE release_sbse_integrals(stda_kernel, work_matrices)
      TYPE(stda_env_type)                                :: stda_kernel
      TYPE(tddfpt_work_matrices)                         :: work_matrices

      CHARACTER(LEN=*), PARAMETER :: routineN = 'release_sbse_integrals'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      IF (ASSOCIATED(stda_kernel%bse_v_semi)) THEN
         CALL cp_fm_release(stda_kernel%bse_v_semi)
         DEALLOCATE (stda_kernel%bse_v_semi)
      END IF
      IF (ASSOCIATED(stda_kernel%bse_vijia_semi)) THEN
         CALL cp_fm_release(stda_kernel%bse_vijia_semi)
         DEALLOCATE (stda_kernel%bse_vijia_semi)
      END IF
      IF (ASSOCIATED(stda_kernel%bse_viabc_semi)) THEN
         CALL cp_fm_release(stda_kernel%bse_viabc_semi)
         DEALLOCATE (stda_kernel%bse_viabc_semi)
      END IF

      IF (ASSOCIATED(work_matrices%ctransformedvirt)) THEN
         CALL cp_fm_release(work_matrices%ctransformedvirt)
         NULLIFY (work_matrices%ctransformedvirt)
      END IF

      CALL timestop(handle)
   END SUBROUTINE release_sbse_integrals
! **************************************************************************************************
!> \brief Atom-resolved static screened interaction of sBSE, W = (1 + 4 gamma Pi)^-1 gamma with
!>        Pi_AB = sum_ia q_ia^A q_ia^B / (e_a - e_i), KS orbital energies
!> \param qs_env ...
!> \param stda_kernel ...
!> \param gs_mos ...
!> \param work ...
!> \param use_gw ...
!> \param do_laplace ...
!> \param do_cholesky ...
!> \param do_cholesky_ao ...
! **************************************************************************************************
   SUBROUTINE sbse_screened_gamma(qs_env, stda_kernel, gs_mos, work, use_gw, do_laplace, &
                                  do_cholesky, do_cholesky_ao)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(stda_env_type)                                :: stda_kernel
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         POINTER                                         :: gs_mos
      TYPE(tddfpt_work_matrices)                         :: work
      LOGICAL, INTENT(IN)                                :: use_gw, do_laplace, do_cholesky, &
                                                            do_cholesky_ao

      CHARACTER(LEN=*), PARAMETER :: routineN = 'sbse_screened_gamma'

      INTEGER                                            :: handle, iatom, ikind, info, iounit, &
                                                            jatom, jkind, nact, nao, natom, nocc, &
                                                            nvirt
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: first_sgf, ipiv, kind_of, last_sgf
      REAL(KIND=dp)                                      :: bp, dr, eta, rbeta
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: co, gam, lhs, pimat, w
      REAL(KIND=dp), DIMENSION(3)                        :: rij
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_fm_struct_type), POINTER                   :: fmstruct
      TYPE(cp_fm_type)                                   :: fm_gam, fm_lhs, fm_pi
      TYPE(dbcsr_iterator_type)                          :: iter
      TYPE(dbcsr_type), POINTER                          :: tempmat
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL timeset(routineN, handle)

      IF (SIZE(gs_mos) /= 1) CPABORT("sBSE: closed shell only")

      NULLIFY (atomic_kind_set, cell, particle_set, qs_kind_set, para_env)
      CALL get_qs_env(qs_env, particle_set=particle_set, qs_kind_set=qs_kind_set, cell=cell, &
                      atomic_kind_set=atomic_kind_set, para_env=para_env)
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

      CALL cp_fm_struct_create(fmstruct, context=gs_mos(1)%mos_occ%matrix_struct%context, &
                               para_env=gs_mos(1)%mos_occ%matrix_struct%para_env, &
                               nrow_global=natom, ncol_global=natom)
      CALL cp_fm_create(fm_pi, fmstruct, set_zero=.TRUE.)
      CALL cp_fm_create(fm_gam, fmstruct)
      CALL cp_fm_create(fm_lhs, fmstruct)
      CALL cp_fm_struct_release(fmstruct)

      IF (do_laplace .AND. do_cholesky) CPABORT("sBSE: choose SBSE_LAPLACE or SBSE_CHOLESKY")
      IF (do_cholesky_ao) THEN
         CALL sbse_pi_cholesky_ao(qs_env, work, gs_mos, co, first_sgf, last_sgf, use_gw, fm_pi)
      ELSE IF (do_cholesky) THEN
         CALL sbse_pi_cholesky(qs_env, work, gs_mos, co, first_sgf, last_sgf, use_gw, fm_pi)
      ELSE IF (do_laplace) THEN
         CALL sbse_pi_laplace(qs_env, work, gs_mos, co, first_sgf, last_sgf, use_gw, fm_pi)
      ELSE
         CALL sbse_pi_sum(qs_env, work, gs_mos, co, first_sgf, last_sgf, use_gw, fm_pi)
      END IF

      ! gamma_AB with the same formula as the bare term of stda_calculate_kernel
      ALLOCATE (gam(natom, natom))
      gam = 0.0_dp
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

      ! (1 + 4 gamma Pi) W = gamma
      ALLOCATE (lhs(natom, natom), w(natom, natom), ipiv(natom))
      CALL cp_fm_set_submatrix(fm_gam, gam)
      CALL parallel_gemm("N", "N", natom, natom, natom, 4.0_dp, fm_gam, fm_pi, 0.0_dp, fm_lhs)
      CALL cp_fm_get_submatrix(fm_lhs, lhs)
      DO iatom = 1, natom
         lhs(iatom, iatom) = lhs(iatom, iatom) + 1.0_dp
      END DO
      w(:, :) = gam
      CALL dgesv(natom, natom, lhs, natom, ipiv, w, natom, info)
      IF (info /= 0) CPABORT("sBSE: could not solve for the screened interaction")

      IF (ALLOCATED(stda_kernel%bse_w_atom)) DEALLOCATE (stda_kernel%bse_w_atom)
      ALLOCATE (stda_kernel%bse_w_atom(natom, natom))
      stda_kernel%bse_w_atom(:, :) = 0.5_dp*(w + TRANSPOSE(w))

      CALL cp_fm_release(fm_pi)
      CALL cp_fm_release(fm_gam)
      CALL cp_fm_release(fm_lhs)

      iounit = cp_logger_get_default_io_unit()
      IF (iounit > 0) WRITE (iounit, "(T2,A)") "sBSE| Atomic-charge screened interaction W built"

      CALL timestop(handle)

   END SUBROUTINE sbse_screened_gamma

! **************************************************************************************************
!> \brief Pi_AB as the direct sum over occupied and virtual orbitals in the Loewdin basis
!> \param qs_env ...
!> \param work ...
!> \param gs_mos ...
!> \param co S^(1/2) C of the occupied orbitals
!> \param first_sgf ...
!> \param last_sgf ...
!> \param use_gw GW instead of KS energies in the denominators
!> \param fm_pi natom x natom, zero on entry
! **************************************************************************************************
   SUBROUTINE sbse_pi_sum(qs_env, work, gs_mos, co, first_sgf, last_sgf, use_gw, fm_pi)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(tddfpt_work_matrices)                         :: work
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         POINTER                                         :: gs_mos
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: co
      INTEGER, DIMENSION(:), INTENT(IN)                  :: first_sgf, last_sgf
      LOGICAL, INTENT(IN)                                :: use_gw
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_pi

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'sbse_pi_sum'

      INTEGER                                            :: a, handle, i, nao, natom, nocc, nvirt
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: ev_occ, ev_virt, scal
      TYPE(cp_fm_struct_type), POINTER                   :: fmstruct
      TYPE(cp_fm_type)                                   :: fm_atom, fm_b, fm_cv, fm_q, fm_shalf
      TYPE(excited_energy_type), POINTER                 :: ex_env

      CALL timeset(routineN, handle)

      nao = SIZE(co, 1)
      nocc = SIZE(co, 2)
      natom = SIZE(first_sgf)
      CALL cp_fm_get_info(gs_mos(1)%mos_virt, ncol_global=nvirt)

      ALLOCATE (ev_occ(nocc), ev_virt(nvirt), scal(nvirt))
      IF (use_gw) THEN
         NULLIFY (ex_env)
         CALL get_qs_env(qs_env, exstate_env=ex_env)
         IF (.NOT. ALLOCATED(ex_env%gw_eigen)) CPABORT("sBSE: GW energies are missing")
         IF (SIZE(ex_env%gw_eigen) < nocc + nvirt) THEN
            CPABORT("sBSE: GW energies are missing for some orbitals")
         END IF
         DO i = 1, nocc
            ev_occ(i) = ex_env%gw_eigen(i)
         END DO
         ev_virt(:) = ex_env%gw_eigen(nocc + 1:nocc + nvirt)
      ELSE
         ev_occ(:) = gs_mos(1)%evals_occ(1:nocc)
         ev_virt(:) = gs_mos(1)%evals_virt(1:nvirt)
      END IF
      IF (MINVAL(ev_virt) <= MAXVAL(ev_occ)) CPABORT("sBSE: the system needs a gap")

      CALL cp_fm_struct_create(fmstruct, context=gs_mos(1)%mos_occ%matrix_struct%context, &
                               para_env=gs_mos(1)%mos_occ%matrix_struct%para_env, &
                               nrow_global=nao, ncol_global=nao)
      CALL cp_fm_create(fm_shalf, fmstruct)
      CALL cp_fm_struct_release(fmstruct)
      CALL copy_dbcsr_to_fm(work%shalf, fm_shalf)

      ! S^(1/2) C of the virtual orbitals
      CALL cp_fm_struct_create(fmstruct, context=gs_mos(1)%mos_occ%matrix_struct%context, &
                               para_env=gs_mos(1)%mos_occ%matrix_struct%para_env, &
                               nrow_global=nao, ncol_global=nvirt)
      CALL cp_fm_create(fm_cv, fmstruct)
      CALL cp_fm_struct_release(fmstruct)
      CALL parallel_gemm("N", "N", nao, nvirt, nao, 1.0_dp, fm_shalf, gs_mos(1)%mos_virt, 0.0_dp, fm_cv)
      CALL cp_fm_release(fm_shalf)

      CALL sbse_atom_matrix(gs_mos, nao, first_sgf, last_sgf, fm_atom)
      CALL cp_fm_create(fm_b, fm_atom%matrix_struct)
      CALL cp_fm_struct_create(fmstruct, context=gs_mos(1)%mos_occ%matrix_struct%context, &
                               para_env=gs_mos(1)%mos_occ%matrix_struct%para_env, &
                               nrow_global=nvirt, ncol_global=natom)
      CALL cp_fm_create(fm_q, fmstruct)
      CALL cp_fm_struct_release(fmstruct)

      DO i = 1, nocc
         ! B(mu,A) = (S^(1/2) C)_mu,i for mu on atom A, q(a,A) = q_ia^A
         CALL cp_fm_to_fm(fm_atom, fm_b)
         CALL cp_fm_row_scale(fm_b, co(:, i))
         CALL parallel_gemm("T", "N", nvirt, natom, nao, 1.0_dp, fm_cv, fm_b, 0.0_dp, fm_q)
         DO a = 1, nvirt
            scal(a) = 1.0_dp/SQRT(ev_virt(a) - ev_occ(i))
         END DO
         CALL cp_fm_row_scale(fm_q, scal)
         CALL parallel_gemm("T", "N", natom, natom, nvirt, 1.0_dp, fm_q, fm_q, 1.0_dp, fm_pi)
      END DO

      CALL cp_fm_release(fm_atom)
      CALL cp_fm_release(fm_b)
      CALL cp_fm_release(fm_cv)
      CALL cp_fm_release(fm_q)

      CALL timestop(handle)

   END SUBROUTINE sbse_pi_sum

! **************************************************************************************************
!> \brief Pi_AB from a Laplace transform, without virtual orbitals (KS energies).
!>        1/(e_a - e_i) = sum_k w_k EXP(-(e_a - e_i) t_k),  H = S^(-1/2) F S^(-1/2) (KS) or
!>        H = sum_p c_p e_p^GW c_p^T with c_p = S^(1/2) C_p (GW),
!>        P = (S^(1/2) C)(S^(1/2) C)^T,  Q = 1 - P,  mu in the middle of the gap,
!>        Xo(t) = EXP(-t P (mu - H) P) - Q,  Xv(t) = EXP(-t Q (H - mu) Q) - P,
!>        Pi_AB = sum_k w_k sum_(mu in A) sum_(nu in B) Xo(t_k)_(mu,nu) Xv(t_k)_(mu,nu)
!> \param qs_env ...
!> \param work provides S^(1/2)
!> \param gs_mos for KS energies only the occupied orbitals and the LUMO energy are used
!> \param co S^(1/2) C of the occupied orbitals
!> \param first_sgf ...
!> \param last_sgf ...
!> \param use_gw GW instead of KS energies
!> \param fm_pi natom x natom
! **************************************************************************************************
   SUBROUTINE sbse_pi_laplace(qs_env, work, gs_mos, co, first_sgf, last_sgf, use_gw, fm_pi)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(tddfpt_work_matrices)                         :: work
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         POINTER                                         :: gs_mos
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: co
      INTEGER, DIMENSION(:), INTENT(IN)                  :: first_sgf, last_sgf
      LOGICAL, INTENT(IN)                                :: use_gw
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_pi

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'sbse_pi_laplace'
      INTEGER, PARAMETER                                 :: max_points = 20
      REAL(KIND=dp), PARAMETER                           :: eps_quad = 1.0E-7_dp

      INTEGER                                            :: handle, i, iounit, ipoint, n_dependent, &
                                                            nao, natom, nocc, npoints
      REAL(KIND=dp)                                      :: de_max, de_min, ehomo, elumo, glb, gub, &
                                                            mu, quad_error, radius, ratio, rho, &
                                                            tk, wk
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: aw, ev_occ, ev_virt
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: hrep
      TYPE(cp_fm_struct_type), POINTER                   :: fmstruct
      TYPE(cp_fm_type)                                   :: fm_ao, fm_atom, fm_av, fm_cmat, fm_co, &
                                                            fm_ham, fm_one, fm_p, fm_q, fm_sum, &
                                                            fm_tmp, fm_x, fm_xo, fm_xv, fm_za
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_ks, matrix_s

      CALL timeset(routineN, handle)

      nao = SIZE(co, 1)
      nocc = SIZE(co, 2)
      natom = SIZE(first_sgf)
      IF (use_gw) THEN
         CALL sbse_orbital_energies(qs_env, gs_mos, nao, use_gw, ev_occ, ev_virt)
         ehomo = MAXVAL(ev_occ)
         elumo = MINVAL(ev_virt)
      ELSE
         IF (SIZE(gs_mos(1)%evals_virt) < 1) THEN
            CPABORT("sBSE Laplace: the LUMO energy is needed, set NLUMO")
         END IF
         ehomo = MAXVAL(gs_mos(1)%evals_occ)
         elumo = MINVAL(gs_mos(1)%evals_virt)
      END IF
      de_min = elumo - ehomo
      IF (de_min <= 0.0_dp) CPABORT("sBSE Laplace: the system needs a gap")
      mu = 0.5_dp*(ehomo + elumo)

      NULLIFY (matrix_ks, matrix_s, fmstruct)
      CALL get_qs_env(qs_env, matrix_ks=matrix_ks, matrix_s=matrix_s)

      CALL cp_fm_struct_create(fmstruct, context=gs_mos(1)%mos_occ%matrix_struct%context, &
                               para_env=gs_mos(1)%mos_occ%matrix_struct%para_env, &
                               nrow_global=nao, ncol_global=nao)
      CALL cp_fm_create(fm_ao, fmstruct)
      CALL cp_fm_create(fm_av, fmstruct)
      CALL cp_fm_create(fm_cmat, fmstruct)
      CALL cp_fm_create(fm_ham, fmstruct)
      CALL cp_fm_create(fm_one, fmstruct)
      CALL cp_fm_create(fm_p, fmstruct)
      CALL cp_fm_create(fm_q, fmstruct)
      CALL cp_fm_create(fm_sum, fmstruct, set_zero=.TRUE.)
      CALL cp_fm_create(fm_tmp, fmstruct)
      CALL cp_fm_create(fm_x, fmstruct)
      CALL cp_fm_create(fm_xo, fmstruct)
      CALL cp_fm_create(fm_xv, fmstruct)
      CALL cp_fm_struct_release(fmstruct)
      CALL cp_fm_set_all(fm_one, 0.0_dp, 1.0_dp)

      IF (use_gw) THEN
         ! H = sum_p c_p e_p^GW c_p^T in the Loewdin basis, all orbitals
         CALL cp_fm_set_all(fm_ham, 0.0_dp)
         CALL sbse_add_mo_hamiltonian(work, gs_mos(1)%mos_occ, ev_occ, fm_ham)
         CALL sbse_add_mo_hamiltonian(work, gs_mos(1)%mos_virt, ev_virt, fm_ham)
      ELSE
         ! H = S^(-1/2) F S^(-1/2)
         CALL copy_dbcsr_to_fm(matrix_s(1)%matrix, fm_x)
         CALL cp_fm_power(fm_x, fm_tmp, -0.5_dp, 1.0E-10_dp, n_dependent)
         IF (n_dependent > 0) CPABORT("sBSE Laplace: the overlap matrix is singular")
         CALL copy_dbcsr_to_fm(matrix_ks(1)%matrix, fm_cmat)
         CALL parallel_gemm("N", "N", nao, nao, nao, 1.0_dp, fm_cmat, fm_x, 0.0_dp, fm_tmp)
         CALL parallel_gemm("N", "N", nao, nao, nao, 1.0_dp, fm_x, fm_tmp, 0.0_dp, fm_ham)
      END IF

      ! Gershgorin bounds of the spectrum of H
      ALLOCATE (hrep(nao, nao))
      CALL cp_fm_get_submatrix(fm_ham, hrep)
      glb = HUGE(1.0_dp)
      gub = -HUGE(1.0_dp)
      DO i = 1, nao
         radius = SUM(ABS(hrep(:, i))) - ABS(hrep(i, i))
         glb = MIN(glb, hrep(i, i) - radius)
         gub = MAX(gub, hrep(i, i) + radius)
      END DO
      DEALLOCATE (hrep)
      de_max = gub - glb
      rho = MAX(ABS(gub - mu), ABS(glb - mu))

      ! P and Q = 1 - P
      CALL cp_fm_struct_create(fmstruct, context=gs_mos(1)%mos_occ%matrix_struct%context, &
                               para_env=gs_mos(1)%mos_occ%matrix_struct%para_env, &
                               nrow_global=nao, ncol_global=nocc)
      CALL cp_fm_create(fm_co, fmstruct)
      CALL cp_fm_struct_release(fmstruct)
      CALL cp_fm_set_submatrix(fm_co, co)
      CALL parallel_gemm("N", "T", nao, nao, nocc, 1.0_dp, fm_co, fm_co, 0.0_dp, fm_p)
      CALL cp_fm_release(fm_co)
      CALL cp_fm_to_fm(fm_one, fm_q)
      CALL cp_fm_scale_and_add(1.0_dp, fm_q, -1.0_dp, fm_p)

      ! Ao = P (mu - H) P and Av = Q (H - mu) Q
      CALL cp_fm_scale_and_add(1.0_dp, fm_ham, -mu, fm_one)
      CALL parallel_gemm("N", "N", nao, nao, nao, -1.0_dp, fm_ham, fm_p, 0.0_dp, fm_tmp)
      CALL parallel_gemm("N", "N", nao, nao, nao, 1.0_dp, fm_p, fm_tmp, 0.0_dp, fm_ao)
      CALL parallel_gemm("N", "N", nao, nao, nao, 1.0_dp, fm_ham, fm_q, 0.0_dp, fm_tmp)
      CALL parallel_gemm("N", "N", nao, nao, nao, 1.0_dp, fm_q, fm_tmp, 0.0_dp, fm_av)

      ! minimax quadrature of 1/x on [1, ratio], x = (e_a - e_i)/de_min
      ratio = de_max/de_min
      DO npoints = 6, max_points
         ALLOCATE (aw(2*npoints))
         CALL get_exp_minimax_coeff(npoints, ratio, aw, mm_error=quad_error)
         IF (quad_error < eps_quad .OR. npoints == max_points) EXIT
         DEALLOCATE (aw)
      END DO

      DO ipoint = 1, npoints
         tk = aw(ipoint)/de_min
         wk = aw(npoints + ipoint)/de_min
         CALL sbse_exponential(fm_ao, tk, rho, fm_xo, fm_cmat, fm_tmp)
         CALL cp_fm_scale_and_add(1.0_dp, fm_xo, -1.0_dp, fm_q)
         CALL sbse_exponential(fm_av, tk, rho, fm_xv, fm_cmat, fm_tmp)
         CALL cp_fm_scale_and_add(1.0_dp, fm_xv, -1.0_dp, fm_p)
         ! element-wise product, summed over the quadrature points
         CALL cp_fm_schur_product(fm_xo, fm_xv, fm_tmp)
         CALL cp_fm_scale_and_add(1.0_dp, fm_sum, wk, fm_tmp)
      END DO

      ! contraction to atom pairs: Pi = L^T Z L
      CALL sbse_atom_matrix(gs_mos, nao, first_sgf, last_sgf, fm_atom)
      CALL cp_fm_create(fm_za, fm_atom%matrix_struct)
      CALL parallel_gemm("N", "N", nao, natom, nao, 1.0_dp, fm_sum, fm_atom, 0.0_dp, fm_za)
      CALL parallel_gemm("T", "N", natom, natom, nao, 1.0_dp, fm_atom, fm_za, 0.0_dp, fm_pi)

      iounit = cp_logger_get_default_io_unit()
      IF (iounit > 0) THEN
         WRITE (iounit, "(T2,A,I3,A,F9.1,A,ES9.2)") "sBSE| Laplace Pi ("//MERGE("GW", "KS", use_gw)//" energies) with", npoints, &
            " points, ratio", ratio, ", quadrature error", quad_error
      END IF

      DEALLOCATE (aw)
      CALL cp_fm_release(fm_ao)
      CALL cp_fm_release(fm_atom)
      CALL cp_fm_release(fm_av)
      CALL cp_fm_release(fm_cmat)
      CALL cp_fm_release(fm_ham)
      CALL cp_fm_release(fm_one)
      CALL cp_fm_release(fm_p)
      CALL cp_fm_release(fm_q)
      CALL cp_fm_release(fm_sum)
      CALL cp_fm_release(fm_tmp)
      CALL cp_fm_release(fm_x)
      CALL cp_fm_release(fm_xo)
      CALL cp_fm_release(fm_xv)
      CALL cp_fm_release(fm_za)

      CALL timestop(handle)

   END SUBROUTINE sbse_pi_laplace

! **************************************************************************************************
!> \brief Pi_AB without forming q_ia. In the Loewdin basis, for every occupied i,
!>        K_i = H_v - e_i 1,  b_i^A = Q P^A c_i,  c_i = S^(1/2) C_i,
!>        K_i = U^T U,  U^T y_i^A = b_i^A,  Pi_AB = sum_i y_i^A . y_i^B
!>        with P = (S^(1/2) C)(S^(1/2) C)^T, Q = 1 - P, c_a = S^(1/2) C_a and
!>        H_v = sum_a c_a e_a c_a^T (KS or GW energies), so K_i has e_a - e_i on the unoccupied and -e_i on
!>        the occupied space
!> \param qs_env ...
!> \param work provides S^(1/2)
!> \param gs_mos virtual orbitals enter H_v only
!> \param co S^(1/2) C of the occupied orbitals
!> \param first_sgf ...
!> \param last_sgf ...
!> \param use_gw GW instead of KS energies in H_v and K_i
!> \param fm_pi natom x natom, zero on entry
! **************************************************************************************************
   SUBROUTINE sbse_pi_cholesky(qs_env, work, gs_mos, co, first_sgf, last_sgf, use_gw, fm_pi)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(tddfpt_work_matrices)                         :: work
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         POINTER                                         :: gs_mos
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: co
      INTEGER, DIMENSION(:), INTENT(IN)                  :: first_sgf, last_sgf
      LOGICAL, INTENT(IN)                                :: use_gw
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_pi

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'sbse_pi_cholesky'

      INTEGER                                            :: handle, i, info, iounit, nao, natom, nocc
      REAL(KIND=dp)                                      :: mu
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: ev_occ, ev_virt
      TYPE(cp_fm_struct_type), POINTER                   :: fmstruct
      TYPE(cp_fm_type)                                   :: fm_atom, fm_b, fm_co, fm_h0, fm_k, &
                                                            fm_one, fm_p, fm_y

      CALL timeset(routineN, handle)

      nao = SIZE(co, 1)
      nocc = SIZE(co, 2)
      natom = SIZE(first_sgf)

      CALL sbse_orbital_energies(qs_env, gs_mos, nao, use_gw, ev_occ, ev_virt)
      ! K_i is positive definite for e_i < 0; otherwise the energy zero is moved into the gap
      mu = 0.0_dp
      IF (MAXVAL(ev_occ) >= 0.0_dp) mu = 0.5_dp*(MAXVAL(ev_occ) + MINVAL(ev_virt))
      ev_occ(:) = ev_occ(:) - mu
      ev_virt(:) = ev_virt(:) - mu

      NULLIFY (fmstruct)
      CALL cp_fm_struct_create(fmstruct, context=gs_mos(1)%mos_occ%matrix_struct%context, &
                               para_env=gs_mos(1)%mos_occ%matrix_struct%para_env, &
                               nrow_global=nao, ncol_global=nao)
      CALL cp_fm_create(fm_h0, fmstruct)
      CALL cp_fm_create(fm_k, fmstruct)
      CALL cp_fm_create(fm_one, fmstruct)
      CALL cp_fm_create(fm_p, fmstruct)
      CALL cp_fm_struct_release(fmstruct)
      CALL cp_fm_set_all(fm_one, 0.0_dp, 1.0_dp)

      ! H_v = sum_a c_a e_a c_a^T, the only use of the virtual orbitals
      CALL cp_fm_set_all(fm_h0, 0.0_dp)
      CALL sbse_add_mo_hamiltonian(work, gs_mos(1)%mos_virt, ev_virt, fm_h0)

      ! P = sum_i c_i c_i^T
      CALL cp_fm_struct_create(fmstruct, context=gs_mos(1)%mos_occ%matrix_struct%context, &
                               para_env=gs_mos(1)%mos_occ%matrix_struct%para_env, &
                               nrow_global=nao, ncol_global=nocc)
      CALL cp_fm_create(fm_co, fmstruct)
      CALL cp_fm_struct_release(fmstruct)
      CALL cp_fm_set_submatrix(fm_co, co)
      CALL parallel_gemm("N", "T", nao, nao, nocc, 1.0_dp, fm_co, fm_co, 0.0_dp, fm_p)
      CALL cp_fm_release(fm_co)

      CALL sbse_atom_matrix(gs_mos, nao, first_sgf, last_sgf, fm_atom)
      CALL cp_fm_create(fm_b, fm_atom%matrix_struct)
      CALL cp_fm_create(fm_y, fm_atom%matrix_struct)

      DO i = 1, nocc
         ! b = Q P^A c_i, one column per atom
         CALL cp_fm_to_fm(fm_atom, fm_b)
         CALL cp_fm_row_scale(fm_b, co(:, i))
         CALL cp_fm_to_fm(fm_b, fm_y)
         CALL parallel_gemm("N", "N", nao, natom, nao, -1.0_dp, fm_p, fm_b, 1.0_dp, fm_y)
         ! K_i = H_v - e_i 1
         CALL cp_fm_to_fm(fm_h0, fm_k)
         CALL cp_fm_scale_and_add(1.0_dp, fm_k, -ev_occ(i), fm_one)
         CALL cp_fm_cholesky_decompose(fm_k, info_out=info)
         IF (info /= 0) THEN
            CPABORT("sBSE Cholesky: operator not positive definite, the system needs a gap")
         END IF
         ! U^T y = b
         CALL cp_fm_triangular_multiply(fm_k, fm_y, side="L", transpose_tr=.TRUE., invert_tr=.TRUE., &
                                        uplo_tr="U")
         CALL parallel_gemm("T", "N", natom, natom, nao, 1.0_dp, fm_y, fm_y, 1.0_dp, fm_pi)
      END DO

      iounit = cp_logger_get_default_io_unit()
      IF (iounit > 0) THEN
         WRITE (iounit, "(T2,A,A,A)") "sBSE| Pi built by Cholesky without q_ia (", &
            MERGE("GW", "KS", use_gw), " energies)"
      END IF

      CALL cp_fm_release(fm_atom)
      CALL cp_fm_release(fm_b)
      CALL cp_fm_release(fm_h0)
      CALL cp_fm_release(fm_k)
      CALL cp_fm_release(fm_one)
      CALL cp_fm_release(fm_p)
      CALL cp_fm_release(fm_y)

      CALL timestop(handle)

   END SUBROUTINE sbse_pi_cholesky

! **************************************************************************************************
!> \brief Pi_AB from the AO-indexed charges, without forming q_ia. For every occupied i and atom A
!>        q_(i mu)^A = sum_(kappa in A) S^(1/2)_(mu,kappa) (S^(1/2) C_i)_kappa,
!>        b_i^A = q_i^A - S C (C^T q_i^A),   K_i = F_v - e_i S = U^T U,   U^T y_i^A = b_i^A,
!>        Pi_AB = sum_i y_i^A . y_i^B,       F_v = sum_a S C_a e_a C_a^T S.
!>        b_i^A has no occupied component, so b^T K_i^-1 b = sum_a q_ia^A q_ia^B / (e_a - e_i).
!>        The virtual orbitals enter F_v only
!> \param qs_env ...
!> \param work provides S^(1/2)
!> \param gs_mos ...
!> \param co S^(1/2) C of the occupied orbitals
!> \param first_sgf ...
!> \param last_sgf ...
!> \param use_gw GW instead of KS energies in F_v and K_i
!> \param fm_pi natom x natom, zero on entry
! **************************************************************************************************
   SUBROUTINE sbse_pi_cholesky_ao(qs_env, work, gs_mos, co, first_sgf, last_sgf, use_gw, fm_pi)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(tddfpt_work_matrices)                         :: work
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         POINTER                                         :: gs_mos
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: co
      INTEGER, DIMENSION(:), INTENT(IN)                  :: first_sgf, last_sgf
      LOGICAL, INTENT(IN)                                :: use_gw
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_pi

      CHARACTER(LEN=*), PARAMETER :: routineN = 'sbse_pi_cholesky_ao'

      INTEGER                                            :: handle, i, info, iounit, nao, natom, &
                                                            nocc, nvirt
      REAL(KIND=dp)                                      :: mu
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: ev_occ, ev_virt
      TYPE(cp_fm_struct_type), POINTER                   :: fmstruct
      TYPE(cp_fm_type)                                   :: fm_atom, fm_b, fm_cq, fm_f, fm_k, fm_q, &
                                                            fm_s, fm_sc, fm_scv, fm_scve, fm_shalf
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s
      TYPE(excited_energy_type), POINTER                 :: ex_env

      CALL timeset(routineN, handle)

      nao = SIZE(co, 1)
      nocc = SIZE(co, 2)
      natom = SIZE(first_sgf)
      CALL cp_fm_get_info(gs_mos(1)%mos_virt, ncol_global=nvirt)
      IF (nvirt /= nao - nocc) THEN
         CPABORT("sBSE Cholesky AO: all virtual orbitals are needed (NLUMO -1)")
      END IF

      ! energies of F_v and K_i
      ALLOCATE (ev_occ(nocc), ev_virt(nvirt))
      IF (use_gw) THEN
         NULLIFY (ex_env)
         CALL get_qs_env(qs_env, exstate_env=ex_env)
         IF (.NOT. ALLOCATED(ex_env%gw_eigen)) CPABORT("sBSE: GW energies are missing")
         IF (SIZE(ex_env%gw_eigen) < nao) THEN
            CPABORT("sBSE: GW energies are missing for some orbitals")
         END IF
         ev_occ(:) = ex_env%gw_eigen(1:nocc)
         ev_virt(:) = ex_env%gw_eigen(nocc + 1:nao)
      ELSE
         ev_occ(:) = gs_mos(1)%evals_occ(1:nocc)
         ev_virt(:) = gs_mos(1)%evals_virt(1:nvirt)
      END IF
      IF (MINVAL(ev_virt) <= MAXVAL(ev_occ)) CPABORT("sBSE: the system needs a gap")
      ! K_i is positive definite for e_i < 0; otherwise the energy zero is moved into the gap
      mu = 0.0_dp
      IF (MAXVAL(ev_occ) >= 0.0_dp) mu = 0.5_dp*(MAXVAL(ev_occ) + MINVAL(ev_virt))
      ev_occ(:) = ev_occ(:) - mu
      ev_virt(:) = ev_virt(:) - mu

      NULLIFY (matrix_s, fmstruct)
      CALL get_qs_env(qs_env, matrix_s=matrix_s)
      CALL cp_fm_struct_create(fmstruct, context=gs_mos(1)%mos_occ%matrix_struct%context, &
                               para_env=gs_mos(1)%mos_occ%matrix_struct%para_env, &
                               nrow_global=nao, ncol_global=nao)
      CALL cp_fm_create(fm_f, fmstruct)
      CALL cp_fm_create(fm_k, fmstruct)
      CALL cp_fm_create(fm_s, fmstruct)
      CALL cp_fm_create(fm_shalf, fmstruct)
      CALL cp_fm_struct_release(fmstruct)
      CALL copy_dbcsr_to_fm(matrix_s(1)%matrix, fm_s)
      CALL copy_dbcsr_to_fm(work%shalf, fm_shalf)

      ! S C
      CALL cp_fm_create(fm_sc, gs_mos(1)%mos_occ%matrix_struct)
      CALL parallel_gemm("N", "N", nao, nocc, nao, 1.0_dp, fm_s, gs_mos(1)%mos_occ, 0.0_dp, fm_sc)

      ! F_v = sum_a S C_a e_a C_a^T S, the only use of the virtual orbitals
      CALL cp_fm_create(fm_scv, gs_mos(1)%mos_virt%matrix_struct)
      CALL cp_fm_create(fm_scve, gs_mos(1)%mos_virt%matrix_struct)
      CALL parallel_gemm("N", "N", nao, nvirt, nao, 1.0_dp, fm_s, gs_mos(1)%mos_virt, 0.0_dp, fm_scv)
      CALL cp_fm_to_fm(fm_scv, fm_scve)
      CALL cp_fm_column_scale(fm_scve, ev_virt)
      CALL parallel_gemm("N", "T", nao, nao, nvirt, 1.0_dp, fm_scve, fm_scv, 0.0_dp, fm_f)
      CALL cp_fm_release(fm_scv)
      CALL cp_fm_release(fm_scve)

      CALL sbse_atom_matrix(gs_mos, nao, first_sgf, last_sgf, fm_atom)
      CALL cp_fm_create(fm_b, fm_atom%matrix_struct)
      CALL cp_fm_create(fm_q, fm_atom%matrix_struct)
      CALL cp_fm_struct_create(fmstruct, context=gs_mos(1)%mos_occ%matrix_struct%context, &
                               para_env=gs_mos(1)%mos_occ%matrix_struct%para_env, &
                               nrow_global=nocc, ncol_global=natom)
      CALL cp_fm_create(fm_cq, fmstruct)
      CALL cp_fm_struct_release(fmstruct)

      DO i = 1, nocc
         ! q(mu,A) = q_(i mu)^A
         CALL cp_fm_to_fm(fm_atom, fm_b)
         CALL cp_fm_row_scale(fm_b, co(:, i))
         CALL parallel_gemm("N", "N", nao, natom, nao, 1.0_dp, fm_shalf, fm_b, 0.0_dp, fm_q)
         ! b = q - S C (C^T q)
         CALL parallel_gemm("T", "N", nocc, natom, nao, 1.0_dp, gs_mos(1)%mos_occ, fm_q, 0.0_dp, fm_cq)
         CALL parallel_gemm("N", "N", nao, natom, nocc, -1.0_dp, fm_sc, fm_cq, 1.0_dp, fm_q)
         ! K_i = F_v - e_i S = U^T U,  U^T y = b,  Pi <- Pi + y^T y
         CALL cp_fm_to_fm(fm_f, fm_k)
         CALL cp_fm_scale_and_add(1.0_dp, fm_k, -ev_occ(i), fm_s)
         CALL cp_fm_cholesky_decompose(fm_k, info_out=info)
         IF (info /= 0) THEN
            CPABORT("sBSE Cholesky AO: F - e_i S is not positive definite")
         END IF
         CALL cp_fm_triangular_multiply(fm_k, fm_q, side="L", transpose_tr=.TRUE., invert_tr=.TRUE., &
                                        uplo_tr="U")
         CALL parallel_gemm("T", "N", natom, natom, nao, 1.0_dp, fm_q, fm_q, 1.0_dp, fm_pi)
      END DO

      iounit = cp_logger_get_default_io_unit()
      IF (iounit > 0) THEN
         WRITE (iounit, "(T2,A,A,A)") "sBSE| Pi from q_(i mu) by Cholesky factorizations (", &
            MERGE("GW", "KS", use_gw), " energies)"
      END IF

      CALL cp_fm_release(fm_atom)
      CALL cp_fm_release(fm_b)
      CALL cp_fm_release(fm_cq)
      CALL cp_fm_release(fm_f)
      CALL cp_fm_release(fm_k)
      CALL cp_fm_release(fm_q)
      CALL cp_fm_release(fm_s)
      CALL cp_fm_release(fm_sc)
      CALL cp_fm_release(fm_shalf)

      CALL timestop(handle)

   END SUBROUTINE sbse_pi_cholesky_ao

! **************************************************************************************************
!> \brief Occupied and virtual orbital energies, KS or GW
!> \param qs_env ...
!> \param gs_mos all virtual orbitals are required
!> \param nao ...
!> \param use_gw ...
!> \param ev_occ allocated here
!> \param ev_virt allocated here
! **************************************************************************************************
   SUBROUTINE sbse_orbital_energies(qs_env, gs_mos, nao, use_gw, ev_occ, ev_virt)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         POINTER                                         :: gs_mos
      INTEGER, INTENT(IN)                                :: nao
      LOGICAL, INTENT(IN)                                :: use_gw
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: ev_occ, ev_virt

      INTEGER                                            :: nocc, nvirt
      TYPE(excited_energy_type), POINTER                 :: ex_env

      CALL cp_fm_get_info(gs_mos(1)%mos_occ, ncol_global=nocc)
      CALL cp_fm_get_info(gs_mos(1)%mos_virt, ncol_global=nvirt)
      IF (nvirt /= nao - nocc) CPABORT("sBSE: all virtual orbitals are needed (NLUMO -1)")
      ALLOCATE (ev_occ(nocc), ev_virt(nvirt))
      IF (use_gw) THEN
         NULLIFY (ex_env)
         CALL get_qs_env(qs_env, exstate_env=ex_env)
         IF (.NOT. ALLOCATED(ex_env%gw_eigen)) CPABORT("sBSE: GW energies are missing")
         IF (SIZE(ex_env%gw_eigen) < nao) THEN
            CPABORT("sBSE: GW energies are missing for some orbitals")
         END IF
         ev_occ(:) = ex_env%gw_eigen(1:nocc)
         ev_virt(:) = ex_env%gw_eigen(nocc + 1:nao)
      ELSE
         ev_occ(:) = gs_mos(1)%evals_occ(1:nocc)
         ev_virt(:) = gs_mos(1)%evals_virt(1:nvirt)
      END IF
      IF (MINVAL(ev_virt) <= MAXVAL(ev_occ)) CPABORT("sBSE: the system needs a gap")

   END SUBROUTINE sbse_orbital_energies

! **************************************************************************************************
!> \brief ham <- ham + sum_p c_p e_p c_p^T with c_p = S^(1/2) C_p
!> \param work provides S^(1/2)
!> \param mos C_p
!> \param ev e_p
!> \param fm_ham nao x nao
! **************************************************************************************************
   SUBROUTINE sbse_add_mo_hamiltonian(work, mos, ev, fm_ham)
      TYPE(tddfpt_work_matrices)                         :: work
      TYPE(cp_fm_type), INTENT(IN)                       :: mos
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: ev
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_ham

      INTEGER                                            :: nao, nmo
      TYPE(cp_fm_type)                                   :: fm_c, fm_ce, fm_shalf

      CALL cp_fm_get_info(mos, nrow_global=nao, ncol_global=nmo)
      CALL cp_fm_create(fm_shalf, fm_ham%matrix_struct)
      CALL copy_dbcsr_to_fm(work%shalf, fm_shalf)
      CALL cp_fm_create(fm_c, mos%matrix_struct)
      CALL cp_fm_create(fm_ce, mos%matrix_struct)
      CALL parallel_gemm("N", "N", nao, nmo, nao, 1.0_dp, fm_shalf, mos, 0.0_dp, fm_c)
      CALL cp_fm_to_fm(fm_c, fm_ce)
      CALL cp_fm_column_scale(fm_ce, ev)
      CALL parallel_gemm("N", "T", nao, nao, nmo, 1.0_dp, fm_ce, fm_c, 1.0_dp, fm_ham)
      CALL cp_fm_release(fm_shalf)
      CALL cp_fm_release(fm_c)
      CALL cp_fm_release(fm_ce)

   END SUBROUTINE sbse_add_mo_hamiltonian

! **************************************************************************************************
!> \brief EXP(-t A) for a positive semidefinite A by scaling, Taylor series and squaring
!> \param amat A
!> \param tk t
!> \param rho upper bound of the norm of A
!> \param expm the result
!> \param cmat work matrix
!> \param tmp work matrix
! **************************************************************************************************
   SUBROUTINE sbse_exponential(amat, tk, rho, expm, cmat, tmp)
      TYPE(cp_fm_type), INTENT(IN)                       :: amat
      REAL(KIND=dp), INTENT(IN)                          :: tk, rho
      TYPE(cp_fm_type), INTENT(IN)                       :: expm, cmat, tmp

      INTEGER, PARAMETER                                 :: order = 10

      INTEGER                                            :: j, m, n, nsq

      CALL cp_fm_get_info(amat, nrow_global=n)
      nsq = 0
      DO WHILE (tk*rho/2.0_dp**nsq > 0.5_dp)
         nsq = nsq + 1
      END DO
      CALL cp_fm_to_fm(amat, cmat)
      CALL cp_fm_scale_and_add(-tk/2.0_dp**nsq, cmat)

      ! Horner scheme 1 + C (1 + C/2 (1 + C/3 (...)))
      CALL cp_fm_set_all(expm, 0.0_dp, 1.0_dp)
      DO m = order, 1, -1
         CALL parallel_gemm("N", "N", n, n, n, 1.0_dp/REAL(m, dp), cmat, expm, 0.0_dp, tmp)
         CALL cp_fm_set_all(expm, 0.0_dp, 1.0_dp)
         CALL cp_fm_scale_and_add(1.0_dp, expm, 1.0_dp, tmp)
      END DO
      DO j = 1, nsq
         CALL parallel_gemm("N", "N", n, n, n, 1.0_dp, expm, expm, 0.0_dp, tmp)
         CALL cp_fm_to_fm(tmp, expm)
      END DO

   END SUBROUTINE sbse_exponential

! **************************************************************************************************
!> \brief L(mu,A) = 1 if basis function mu belongs to atom A, else 0
!> \param gs_mos provides the parallel environment
!> \param nao ...
!> \param first_sgf ...
!> \param last_sgf ...
!> \param fm_atom created here, to be released by the caller
! **************************************************************************************************
   SUBROUTINE sbse_atom_matrix(gs_mos, nao, first_sgf, last_sgf, fm_atom)
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         POINTER                                         :: gs_mos
      INTEGER, INTENT(IN)                                :: nao
      INTEGER, DIMENSION(:), INTENT(IN)                  :: first_sgf, last_sgf
      TYPE(cp_fm_type), INTENT(OUT)                      :: fm_atom

      INTEGER                                            :: iatom, icol, irow, mu, ncol_local, &
                                                            nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         POINTER                                         :: local_data
      TYPE(cp_fm_struct_type), POINTER                   :: fmstruct

      NULLIFY (fmstruct)
      CALL cp_fm_struct_create(fmstruct, context=gs_mos(1)%mos_occ%matrix_struct%context, &
                               para_env=gs_mos(1)%mos_occ%matrix_struct%para_env, &
                               nrow_global=nao, ncol_global=SIZE(first_sgf))
      CALL cp_fm_create(fm_atom, fmstruct, set_zero=.TRUE.)
      CALL cp_fm_struct_release(fmstruct)

      CALL cp_fm_get_info(fm_atom, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices, local_data=local_data)
      DO icol = 1, ncol_local
         iatom = col_indices(icol)
         DO irow = 1, nrow_local
            mu = row_indices(irow)
            IF (mu >= first_sgf(iatom) .AND. mu <= last_sgf(iatom)) local_data(irow, icol) = 1.0_dp
         END DO
      END DO

   END SUBROUTINE sbse_atom_matrix

! **************************************************************************************************

END MODULE qs_tddfpt2_sbse_utils
