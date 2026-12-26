!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
MODULE qs_mixing_utils
   USE bibliography,                    ONLY: Sundararaman2017,&
                                              cite_reference
   USE cell_types,                      ONLY: cell_type
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_create, dbcsr_get_block_p, dbcsr_get_info, dbcsr_get_num_blocks, &
        dbcsr_iterator_blocks_left, dbcsr_iterator_next_block, dbcsr_iterator_start, &
        dbcsr_iterator_stop, dbcsr_iterator_type, dbcsr_p_type, dbcsr_set, dbcsr_type, &
        dbcsr_type_symmetric
   USE cp_dbcsr_cp2k_link,              ONLY: cp_dbcsr_alloc_block_from_nbl,&
                                              dbcsr_nbl_pattern_type
   USE cp_dbcsr_operations,             ONLY: dbcsr_allocate_matrix_set
   USE distribution_1d_types,           ONLY: distribution_1d_type
   USE hfx_types,                       ONLY: hfx_type
   USE input_cp2k_hfx,                  ONLY: ri_mo
   USE kinds,                           ONLY: dp
   USE kpoint_lattice_fft,              ONLY: regular_kpoint_grid
   USE kpoint_transform,                ONLY: kp_transform_plan_create,&
                                              kp_transform_plan_type
   USE kpoint_types,                    ONLY: get_kpoint_info,&
                                              kpoint_grid_shape,&
                                              kpoint_type
   USE mathconstants,                   ONLY: sqrt2,&
                                              twopi,&
                                              z_zero
   USE message_passing,                 ONLY: mp_para_env_type
   USE pw_types,                        ONLY: pw_c1d_gs_type
   USE qs_charge_mixing,                ONLY: broyden_vector_mixing
   USE qs_density_mixing_types,         ONLY: &
        broyden_mixing_nr, cp_1d_z_p_type, density_matrix_blocks_type, gspace_mixing_nr, &
        mixing_storage_type, mixing_vector_history_release, modified_broyden_mixing_nr, &
        multisecant_mixing_nr, new_pulay_mixing_nr, pulay_mixing_nr
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_ks_types,                     ONLY: qs_ks_env_type
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
   USE qs_rho_atom_types,               ONLY: rho_atom_type
   USE qs_rho_types,                    ONLY: qs_rho_get,&
                                              qs_rho_type
   USE qs_scf_methods,                  ONLY: cp_sm_mix
   USE qs_upf_inverse_scf,              ONLY: qs_upf_inverse_scf_active
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'qs_mixing_utils'
   INTEGER, PARAMETER, PRIVATE          :: max_dftb_scc_vars = 1, &
                                           max_xtb_scc_vars = 28

   PUBLIC :: mixing_allocate, mixing_init, density_to_mixing_vector, mixing_vector_to_density, &
             charge_mixing_init, self_consistency_check, broyden_density_matrix

CONTAINS

! **************************************************************************************************
!> \brief ...
!> \param rho_ao ...
!> \param p_delta ...
!> \param para_env ...
!> \param p_out ...
!> \param delta ...
! **************************************************************************************************
   SUBROUTINE self_consistency_check(rho_ao, p_delta, para_env, p_out, delta)
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rho_ao, p_delta
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: p_out
      REAL(KIND=dp), INTENT(INOUT)                       :: delta

      CHARACTER(LEN=*), PARAMETER :: routineN = 'self_consistency_check'

      INTEGER                                            :: handle, ic, ispin, nimg, nspins
      REAL(KIND=dp)                                      :: tmp
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_q, p_in

      CALL timeset(routineN, handle)

      NULLIFY (matrix_q, p_in)

      CPASSERT(ASSOCIATED(p_out))
      NULLIFY (matrix_q, p_in)
      p_in => rho_ao
      matrix_q => p_delta
      nspins = SIZE(p_in, 1)
      nimg = SIZE(p_in, 2)

      ! Compute the difference (p_out - p_in)and check convergence
      delta = 0.0_dp
      DO ispin = 1, nspins
         DO ic = 1, nimg
            CALL dbcsr_set(matrix_q(ispin, ic)%matrix, 0.0_dp)
            CALL cp_sm_mix(m1=p_out(ispin, ic)%matrix, m2=p_in(ispin, ic)%matrix, &
                           p_mix=1.0_dp, delta=tmp, para_env=para_env, &
                           m3=matrix_q(ispin, ic)%matrix)
            delta = MAX(tmp, delta)
         END DO
      END DO
      CALL timestop(handle)

   END SUBROUTINE self_consistency_check

! **************************************************************************************************
!> \brief Mix a symmetric Gamma density in the same charge and magnetization coordinates as at k-points.
!> \param density Current density, replaced with the mixed density on return.
!> \param delta Unmixed output minus input in the fixed SCF sparsity pattern.
!> \param store Broyden history and damping parameters.
!> \param method Standard or modified Broyden.
!> \param iteration Current SCF iteration.
!> \param para_env Communicator over the distributed matrix blocks.
! **************************************************************************************************
   SUBROUTINE broyden_density_matrix(density, delta, store, method, iteration, para_env)
      TYPE(dbcsr_p_type), INTENT(INOUT)                  :: density(:, :)
      TYPE(dbcsr_p_type), INTENT(IN)                     :: delta(:, :)
      TYPE(mixing_storage_type), POINTER                 :: store
      INTEGER, INTENT(IN)                                :: method, iteration
      TYPE(mp_para_env_type), POINTER                    :: para_env

      COMPLEX(dp), ALLOCATABLE                           :: input(:), trial(:)
      INTEGER                                            :: col, first, last, n, nspin, offset, &
                                                            pass, row, spin
      LOGICAL                                            :: found
      REAL(dp)                                           :: scale
      REAL(dp), ALLOCATABLE                              :: alpha(:)
      REAL(dp), DIMENSION(:, :), POINTER                 :: block, p, dp_block
      TYPE(dbcsr_iterator_type)                          :: iter

      nspin = SIZE(density, 1)
      CPASSERT(SIZE(density, 2) == 1 .AND. (nspin == 1 .OR. nspin == 2))
      ! Use one fixed ordering on each rank, including ranks without blocks.
      n = 0
      CALL dbcsr_iterator_start(iter, delta(1, 1)%matrix)
      DO WHILE (dbcsr_iterator_blocks_left(iter))
         CALL dbcsr_iterator_next_block(iter, row, col, block)
         n = n + SIZE(block)
      END DO
      CALL dbcsr_iterator_stop(iter)
      ALLOCATE (input(n*nspin), trial(n*nspin), alpha(n*nspin))
      alpha = store%alpha
      IF (nspin == 2 .AND. store%alpha_mag >= 0.0_dp) alpha(n + 1:) = store%alpha_mag
      DO pass = 1, 2
         offset = 0
         CALL dbcsr_iterator_start(iter, delta(1, 1)%matrix)
         DO WHILE (dbcsr_iterator_blocks_left(iter))
            CALL dbcsr_iterator_next_block(iter, row, col, block)
            ! Off-diagonal blocks occur twice in the full Frobenius product.
            scale = MERGE(1.0_dp, SQRT(2.0_dp), row == col)
            DO spin = 1, nspin
               first = offset + (spin - 1)*n + 1
               last = first + SIZE(block) - 1
               CALL dbcsr_get_block_p(density(spin, 1)%matrix, row, col, p, found)
               CPASSERT(found)
               IF (pass == 1) THEN
                  CALL dbcsr_get_block_p(delta(spin, 1)%matrix, row, col, dp_block, found)
                  CPASSERT(found)
                  input(first:last) = scale*RESHAPE(p, [SIZE(block)])
                  trial(first:last) = input(first:last) + scale*RESHAPE(dp_block, [SIZE(block)])
               ELSE
                  p(:, :) = RESHAPE(REAL(trial(first:last), dp)/scale, SHAPE(p))
               END IF
            END DO
            offset = offset + SIZE(block)
         END DO
         CALL dbcsr_iterator_stop(iter)
         IF (pass == 1) THEN
            IF (nspin == 2) THEN
               CALL spin_transform(input)
               CALL spin_transform(trial)
            END IF
            CALL broyden_vector_mixing(method, store, input, trial, para_env, iteration, alpha)
            IF (nspin == 2) CALL spin_transform(trial)
         END IF
      END DO
   CONTAINS
! **************************************************************************************************
!> \brief The orthonormal spin-to-charge and magnetization transform is its own inverse.
!> \param values Two consecutive spin or charge and magnetization vectors.
! **************************************************************************************************
      SUBROUTINE spin_transform(values)
         COMPLEX(dp), INTENT(INOUT)                         :: values(:)

         COMPLEX(dp)                                        :: up
         INTEGER                                            :: i

         DO i = 1, n
            up = values(i)
            values(i) = (up + values(i + n))/SQRT(2.0_dp)
            values(i + n) = (up - values(i + n))/SQRT(2.0_dp)
         END DO
      END SUBROUTINE spin_transform
   END SUBROUTINE broyden_density_matrix

! **************************************************************************************************
!> \brief  allocation needed when density mixing is used
!> \param qs_env ...
!> \param mixing_method ...
!> \param p_mix_new ...
!> \param p_delta ...
!> \param nspins ...
!> \param mixing_store ...
!> \par History
!>      05.2009 created [MI]
!>      08.2014 kpoints [JGH]
!>      02.2015 changed input to make g-space mixing available in linear scaling SCF [Patrick Seewald]
!>      02.2019 charge mixing [JGH]
!> \author fawzi
! **************************************************************************************************
   SUBROUTINE mixing_allocate(qs_env, mixing_method, p_mix_new, p_delta, nspins, mixing_store)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      INTEGER                                            :: mixing_method
      TYPE(dbcsr_p_type), DIMENSION(:, :), OPTIONAL, &
         POINTER                                         :: p_mix_new, p_delta
      INTEGER, INTENT(IN)                                :: nspins
      TYPE(mixing_storage_type), POINTER                 :: mixing_store

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'mixing_allocate'

      INTEGER                                            :: handle, i, ia, iat, ic, ikind, ispin, &
                                                            max_shell, na, natom, nbuffer, nel, &
                                                            nimg, nkind
      LOGICAL                                            :: charge_mixing, do_kpoints
      TYPE(cell_type), POINTER                           :: cell
      TYPE(dbcsr_nbl_pattern_type)                       :: pattern
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s
      TYPE(dbcsr_type), POINTER                          :: refmatrix
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(distribution_1d_type), POINTER                :: distribution_1d
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_orb
      TYPE(rho_atom_type), DIMENSION(:), POINTER         :: rho_atom

      CALL timeset(routineN, handle)

      NULLIFY (matrix_s, dft_control, sab_orb, refmatrix, rho_atom, kpoints)
      CALL get_qs_env(qs_env, &
                      matrix_s_kp=matrix_s, &
                      dft_control=dft_control, &
                      kpoints=kpoints, &
                      do_kpoints=do_kpoints)
      ! The new density matrix is copied to rho_ao and needs the same blocks (see qs_rho_rebuild).
      ! With k-points and Hartree-Fock exchange, atom pairs without overlap have blocks, too.
      IF (do_kpoints) THEN
         CALL get_kpoint_info(kpoints, sab_nl=sab_orb)
      ELSE
         NULLIFY (kpoints)
         CALL get_qs_env(qs_env, sab_orb=sab_orb)
      END IF

      charge_mixing = dft_control%qs_control%dftb .OR. dft_control%qs_control%xtb &
                      .OR. dft_control%qs_control%semi_empirical
      refmatrix => matrix_s(1, 1)%matrix
      nimg = dft_control%nimages

      !   *** allocate p_mix_new ***
      IF (PRESENT(p_mix_new)) THEN
         IF (.NOT. ASSOCIATED(p_mix_new)) THEN
            CALL dbcsr_allocate_matrix_set(p_mix_new, nspins, nimg)
            DO i = 1, nspins
               DO ic = 1, nimg
                  ALLOCATE (p_mix_new(i, ic)%matrix)
                  CALL dbcsr_create(matrix=p_mix_new(i, ic)%matrix, template=refmatrix, &
                                    name="SCF DENSITY", matrix_type=dbcsr_type_symmetric)
                  CALL cp_dbcsr_alloc_block_from_nbl(p_mix_new(i, ic)%matrix, sab_orb, pattern)
               END DO
            END DO
         END IF
      END IF

      !   *** allocate p_delta ***
      IF (PRESENT(p_delta)) THEN
         IF (mixing_method >= gspace_mixing_nr) THEN
            IF (.NOT. ASSOCIATED(p_delta)) THEN
               CALL dbcsr_allocate_matrix_set(p_delta, nspins, nimg)
               DO i = 1, nspins
                  DO ic = 1, nimg
                     ALLOCATE (p_delta(i, ic)%matrix)
                     CALL dbcsr_create(matrix=p_delta(i, ic)%matrix, template=refmatrix, &
                                       name="SCF DENSITY", matrix_type=dbcsr_type_symmetric)
                     CALL cp_dbcsr_alloc_block_from_nbl(p_delta(i, ic)%matrix, sab_orb, pattern)
                  END DO
               END DO
            END IF
            CPASSERT(ASSOCIATED(mixing_store))
         END IF
      END IF

      IF (charge_mixing) THEN
         !   *** allocate buffer for TB SCC variable mixing ***
         IF (mixing_method >= gspace_mixing_nr) THEN
            CPASSERT(.NOT. mixing_store%gmix_p)
            IF (dft_control%qs_control%dftb) THEN
               max_shell = max_dftb_scc_vars
            ELSE IF (dft_control%qs_control%xtb) THEN
               max_shell = max_xtb_scc_vars
            ELSE
               CPABORT('UNKNOWN METHOD')
            END IF
            nbuffer = mixing_store%nbuffer
            mixing_store%ncall = 0
            CALL get_qs_env(qs_env, local_particles=distribution_1d)
            nkind = SIZE(distribution_1d%n_el)
            na = SUM(distribution_1d%n_el(:))
            IF (ASSOCIATED(mixing_store%atlist)) DEALLOCATE (mixing_store%atlist)
            ALLOCATE (mixing_store%atlist(na))
            mixing_store%nat_local = na
            mixing_store%max_shell = max_shell
            ia = 0
            DO ikind = 1, nkind
               nel = distribution_1d%n_el(ikind)
               DO iat = 1, nel
                  ia = ia + 1
                  mixing_store%atlist(ia) = distribution_1d%list(ikind)%array(iat)
               END DO
            END DO
            IF (ASSOCIATED(mixing_store%acharge)) DEALLOCATE (mixing_store%acharge)
            ALLOCATE (mixing_store%acharge(na, max_shell, nbuffer))
            IF (ASSOCIATED(mixing_store%dacharge)) DEALLOCATE (mixing_store%dacharge)
            ALLOCATE (mixing_store%dacharge(na, max_shell, nbuffer))
         END IF
         IF (mixing_method == pulay_mixing_nr .OR. mixing_method == new_pulay_mixing_nr) THEN
            IF (ASSOCIATED(mixing_store%pulay_matrix)) DEALLOCATE (mixing_store%pulay_matrix)
            ALLOCATE (mixing_store%pulay_matrix(nbuffer, nbuffer, nspins))
            mixing_store%pulay_matrix = 0.0_dp
         ELSE IF (mixing_method == broyden_mixing_nr .OR. mixing_method == modified_broyden_mixing_nr) THEN
            IF (ASSOCIATED(mixing_store%abroy)) DEALLOCATE (mixing_store%abroy)
            ALLOCATE (mixing_store%abroy(nbuffer, nbuffer))
            mixing_store%abroy = 0.0_dp
            IF (ASSOCIATED(mixing_store%wbroy)) DEALLOCATE (mixing_store%wbroy)
            ALLOCATE (mixing_store%wbroy(nbuffer))
            mixing_store%wbroy = 0.0_dp
            IF (ASSOCIATED(mixing_store%dfbroy)) DEALLOCATE (mixing_store%dfbroy)
            ALLOCATE (mixing_store%dfbroy(na, max_shell, nbuffer))
            mixing_store%dfbroy = 0.0_dp
            IF (ASSOCIATED(mixing_store%ubroy)) DEALLOCATE (mixing_store%ubroy)
            ALLOCATE (mixing_store%ubroy(na, max_shell, nbuffer))
            mixing_store%ubroy = 0.0_dp
         ELSE IF (mixing_method == multisecant_mixing_nr) THEN
            CPABORT("multisecant_mixing not available")
         END IF
      ELSE
         !   *** allocate buffer for gspace mixing ***
         IF (mixing_method >= gspace_mixing_nr) THEN
            ! Mix the density matrix with the same coefficients as the density on the grid.
            IF (PRESENT(p_mix_new)) THEN
               IF (exchange_from_density_matrix(qs_env)) THEN
                  IF (.NOT. ALLOCATED(mixing_store%p_blocks)) ALLOCATE (mixing_store%p_blocks)
                  CALL get_qs_env(qs_env, cell=cell)
                  CALL density_matrix_blocks_create(mixing_store%p_blocks, p_mix_new(1, 1)%matrix, cell%deth, &
                                                    nimg, sab_orb, kpoints)
               END IF
            END IF
            nbuffer = mixing_store%nbuffer
            mixing_store%ncall = 0
            mixing_store%ncall_p = 0
            IF (.NOT. ASSOCIATED(mixing_store%rhoin)) THEN
               ALLOCATE (mixing_store%rhoin(nspins))
               DO ispin = 1, nspins
                  NULLIFY (mixing_store%rhoin(ispin)%cc)
               END DO
            END IF

            IF (mixing_store%gmix_p .AND. dft_control%qs_control%gapw) THEN
               CALL get_qs_env(qs_env=qs_env, rho_atom_set=rho_atom)
               natom = SIZE(rho_atom)
               IF (.NOT. ASSOCIATED(mixing_store%paw)) THEN
                  ALLOCATE (mixing_store%paw(natom))
                  mixing_store%paw = .FALSE.
                  ALLOCATE (mixing_store%cpc_h_in(natom, nspins))
                  ALLOCATE (mixing_store%cpc_s_in(natom, nspins))
                  DO ispin = 1, nspins
                     DO iat = 1, natom
                        NULLIFY (mixing_store%cpc_h_in(iat, ispin)%r_coef)
                        NULLIFY (mixing_store%cpc_s_in(iat, ispin)%r_coef)
                     END DO
                  END DO
               END IF
            END IF
         END IF

         !   *** allocare res_buffer if needed
         IF (mixing_method >= pulay_mixing_nr) THEN
            IF (.NOT. ASSOCIATED(mixing_store%res_buffer)) THEN
               ALLOCATE (mixing_store%res_buffer(nbuffer, nspins))
               DO ispin = 1, nspins
                  DO i = 1, nbuffer
                     NULLIFY (mixing_store%res_buffer(i, ispin)%cc)
                  END DO
               END DO
            END IF
         END IF

         !   *** allocate pulay
         IF (mixing_method == pulay_mixing_nr .OR. mixing_method == new_pulay_mixing_nr) THEN
            IF (.NOT. ASSOCIATED(mixing_store%pulay_matrix)) THEN
               ALLOCATE (mixing_store%pulay_matrix(nbuffer, nbuffer, nspins))
            END IF

            IF (.NOT. ASSOCIATED(mixing_store%rhoin_buffer)) THEN
               ALLOCATE (mixing_store%rhoin_buffer(nbuffer, nspins))
               DO ispin = 1, nspins
                  DO i = 1, nbuffer
                     NULLIFY (mixing_store%rhoin_buffer(i, ispin)%cc)
                  END DO
               END DO
            END IF
            IF (mixing_store%gmix_p) THEN
               IF (dft_control%qs_control%gapw) THEN
                  IF (.NOT. ASSOCIATED(mixing_store%cpc_h_in_buffer)) THEN
                     ALLOCATE (mixing_store%cpc_h_in_buffer(nbuffer, natom, nspins))
                     ALLOCATE (mixing_store%cpc_s_in_buffer(nbuffer, natom, nspins))
                     ALLOCATE (mixing_store%cpc_h_res_buffer(nbuffer, natom, nspins))
                     ALLOCATE (mixing_store%cpc_s_res_buffer(nbuffer, natom, nspins))
                     DO ispin = 1, nspins
                        DO iat = 1, natom
                           DO i = 1, nbuffer
                              NULLIFY (mixing_store%cpc_h_in_buffer(i, iat, ispin)%r_coef)
                              NULLIFY (mixing_store%cpc_s_in_buffer(i, iat, ispin)%r_coef)
                              NULLIFY (mixing_store%cpc_h_res_buffer(i, iat, ispin)%r_coef)
                              NULLIFY (mixing_store%cpc_s_res_buffer(i, iat, ispin)%r_coef)
                           END DO
                        END DO
                     END DO
                  END IF
               END IF
            END IF

         END IF
         !   *** allocate broyden buffer ***
         IF (mixing_method == broyden_mixing_nr .OR. mixing_method == modified_broyden_mixing_nr) THEN
            IF (.NOT. ASSOCIATED(mixing_store%rhoin_old)) THEN
               ALLOCATE (mixing_store%rhoin_old(nspins))
               DO ispin = 1, nspins
                  NULLIFY (mixing_store%rhoin_old(ispin)%cc)
               END DO
            END IF
            IF (.NOT. ASSOCIATED(mixing_store%drho_buffer)) THEN
               ALLOCATE (mixing_store%drho_buffer(nbuffer, nspins))
               ALLOCATE (mixing_store%last_res(nspins))
               DO ispin = 1, nspins
                  DO i = 1, nbuffer
                     NULLIFY (mixing_store%drho_buffer(i, ispin)%cc)
                  END DO
                  NULLIFY (mixing_store%last_res(ispin)%cc)
               END DO
            END IF
            IF (mixing_method == modified_broyden_mixing_nr) THEN
               IF (.NOT. ASSOCIATED(mixing_store%weight)) THEN
                  ALLOCATE (mixing_store%weight(nbuffer, nspins))
               END IF
               mixing_store%weight = 0.0_dp
            END IF
            IF (mixing_store%gmix_p) THEN

               IF (dft_control%qs_control%gapw) THEN
                  IF (.NOT. ASSOCIATED(mixing_store%cpc_h_old)) THEN
                     ALLOCATE (mixing_store%cpc_h_old(natom, nspins))
                     ALLOCATE (mixing_store%cpc_s_old(natom, nspins))
                     DO ispin = 1, nspins
                        DO iat = 1, natom
                           NULLIFY (mixing_store%cpc_h_old(iat, ispin)%r_coef)
                           NULLIFY (mixing_store%cpc_s_old(iat, ispin)%r_coef)
                        END DO
                     END DO
                  END IF
                  IF (.NOT. ASSOCIATED(mixing_store%dcpc_h_in)) THEN
                     ALLOCATE (mixing_store%dcpc_h_in(nbuffer, natom, nspins))
                     ALLOCATE (mixing_store%dcpc_s_in(nbuffer, natom, nspins))
                     ALLOCATE (mixing_store%cpc_h_lastres(natom, nspins))
                     ALLOCATE (mixing_store%cpc_s_lastres(natom, nspins))
                     DO ispin = 1, nspins
                        DO iat = 1, natom
                           DO i = 1, nbuffer
                              NULLIFY (mixing_store%dcpc_h_in(i, iat, ispin)%r_coef)
                              NULLIFY (mixing_store%dcpc_s_in(i, iat, ispin)%r_coef)
                           END DO
                           NULLIFY (mixing_store%cpc_h_lastres(iat, ispin)%r_coef)
                           NULLIFY (mixing_store%cpc_s_lastres(iat, ispin)%r_coef)
                        END DO
                     END DO
                  END IF
               END IF
            END IF
         END IF

         !   *** allocate multisecant buffer ***
         IF (mixing_method == multisecant_mixing_nr) THEN
            IF (.NOT. ASSOCIATED(mixing_store%rhoin_buffer)) THEN
               ALLOCATE (mixing_store%rhoin_buffer(nbuffer, nspins))
               DO ispin = 1, nspins
                  DO i = 1, nbuffer
                     NULLIFY (mixing_store%rhoin_buffer(i, ispin)%cc)
                  END DO
               END DO
            END IF
         END IF

      END IF

      CALL timestop(handle)

   END SUBROUTINE mixing_allocate

! **************************************************************************************************
!> \brief Allocate or resize a mixing vector, optionally clearing its contents.
!> \param buffer Vector or array of vectors.
!> \param n Local vector length, including any auxiliary coordinates.
!> \param clear Whether to clear the vector; Pulay retains history across SCF runs.
! **************************************************************************************************
   ELEMENTAL SUBROUTINE mixing_buffer_allocate(buffer, n, clear)
      TYPE(cp_1d_z_p_type), INTENT(INOUT)                :: buffer
      INTEGER, INTENT(IN)                                :: n
      LOGICAL, INTENT(IN)                                :: clear

      IF (ASSOCIATED(buffer%cc)) THEN
         IF (SIZE(buffer%cc) /= n) DEALLOCATE (buffer%cc)
      END IF
      IF (.NOT. ASSOCIATED(buffer%cc)) ALLOCATE (buffer%cc(n))
      IF (clear) buffer%cc = z_zero
   END SUBROUTINE mixing_buffer_allocate

! **************************************************************************************************
!> \brief Is the Hartree-Fock exchange computed from the density matrix? ADMM with orbitals and
!>        RI_FLAVOR MO compute it from the orbitals, the inverse UPF reconstruction from its own matrix.
!> \param qs_env ...
!> \return ...
! **************************************************************************************************
   LOGICAL FUNCTION exchange_from_density_matrix(qs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env

      INTEGER                                            :: irep
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(hfx_type), DIMENSION(:, :), POINTER           :: x_data
      TYPE(qs_ks_env_type), POINTER                      :: ks_env

      CALL get_qs_env(qs_env, dft_control=dft_control, ks_env=ks_env, x_data=x_data)
      exchange_from_density_matrix = ASSOCIATED(x_data) .AND. .NOT. dft_control%do_admm_mo
      IF (.NOT. exchange_from_density_matrix) RETURN
      exchange_from_density_matrix = .NOT. qs_upf_inverse_scf_active(ks_env)
      DO irep = 1, SIZE(x_data, 1)
         IF (.NOT. x_data(irep, 1)%do_hfx_ri) CYCLE
         IF (x_data(irep, 1)%ri_data%input_flavor == ri_mo) exchange_from_density_matrix = .FALSE.
      END DO
   END FUNCTION exchange_from_density_matrix

! **************************************************************************************************
!> \brief List the blocks of the density matrix P_μν(R) and their positions in the mixing vector.
!>        On a regular N1 x N2 x N3 k-point mesh with offset k_0, the density matrix is periodic,
!>
!>            P_μν(R + T) = exp(2πi k_0·T) P_μν(R)   for   T = (n1*N1, n2*N2, n3*N3).
!>
!>        The factor is 1 or -1 for the usual meshes, and equal blocks get the same position.
!> \param p_blocks ...
!> \param matrix_p Density matrix of the first cell R.
!> \param volume Volume of the cell.
!> \param nimages Number of cells R.
!> \param sab_nl Neighbor list of the density matrix.
!> \param kpoints Not associated without k-points.
! **************************************************************************************************
   SUBROUTINE density_matrix_blocks_create(p_blocks, matrix_p, volume, nimages, sab_nl, kpoints)
      TYPE(density_matrix_blocks_type), INTENT(OUT)      :: p_blocks
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix_p
      REAL(KIND=dp), INTENT(IN)                          :: volume
      INTEGER, INTENT(IN)                                :: nimages
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(kpoint_type), POINTER                         :: kpoints

      REAL(KIND=dp), PARAMETER                           :: phase_tolerance = 1.0E-8_dp

      INTEGER                                            :: cell(3), col, folded_cell(3), i, image, &
                                                            n, nblock, nkp_grid(3), row
      INTEGER, ALLOCATABLE                               :: mesh_cell(:), mesh_cell_position(:)
      INTEGER, DIMENSION(:), POINTER                     :: col_size, row_size
      LOGICAL                                            :: periodic
      REAL(KIND=dp)                                      :: k_offset(3)
      REAL(KIND=dp), ALLOCATABLE                         :: phase(:)
      TYPE(dbcsr_iterator_type)                          :: iter
      TYPE(kp_transform_plan_type)                       :: plan

      ! Cell of the k-point mesh and phase factor of every cell R
      ALLOCATE (mesh_cell(nimages), source=[(image, image=1, nimages)])
      ALLOCATE (phase(nimages), source=1.0_dp)
      IF (ASSOCIATED(kpoints)) THEN
         nkp_grid = kpoint_grid_shape(kpoints)
         periodic = regular_kpoint_grid(kpoints%xkp, nkp_grid, k_offset=k_offset, allow_incomplete=.TRUE.)
         ! The phase factors are real if 2*k_0*N is an integer
         IF (periodic) periodic = ALL(ABS(2*k_offset*nkp_grid - ANINT(2*k_offset*nkp_grid)) < phase_tolerance)
         IF (periodic) THEN
            DO image = 1, nimages
               cell = kpoints%index_to_cell(:, image)
               folded_cell = MODULO(cell, nkp_grid)
               mesh_cell(image) = 1 + folded_cell(1) + nkp_grid(1)*(folded_cell(2) + nkp_grid(2)*folded_cell(3))
               phase(image) = ANINT(COS(twopi*DOT_PRODUCT(k_offset, cell - folded_cell)))
            END DO
         END IF
         ! Blocks sorted by atom pair, then by cell
         CALL kp_transform_plan_create(plan, sab_nl, kpoints%cell_to_index, nimages, group_entries=.TRUE.)
         CALL MOVE_ALLOC(plan%row, p_blocks%row)
         CALL MOVE_ALLOC(plan%col, p_blocks%col)
         CALL MOVE_ALLOC(plan%image, p_blocks%image)
      ELSE
         nblock = dbcsr_get_num_blocks(matrix_p)
         ALLOCATE (p_blocks%row(nblock), p_blocks%col(nblock))
         ALLOCATE (p_blocks%image(nblock), source=1)
         i = 0
         CALL dbcsr_iterator_start(iter, matrix_p)
         DO WHILE (dbcsr_iterator_blocks_left(iter))
            i = i + 1
            CALL dbcsr_iterator_next_block(iter, p_blocks%row(i), p_blocks%col(i))
         END DO
         CALL dbcsr_iterator_stop(iter)
      END IF

      nblock = SIZE(p_blocks%row)
      ALLOCATE (p_blocks%position(nblock), p_blocks%weight(nblock))
      ALLOCATE (mesh_cell_position(MAXVAL(mesh_cell)), source=0)
      CALL dbcsr_get_info(matrix_p, row_blk_size=row_size, col_blk_size=col_size)
      n = 0
      DO i = 1, nblock
         row = p_blocks%row(i)
         col = p_blocks%col(i)
         IF (i > 1) THEN
            IF (row /= p_blocks%row(i - 1) .OR. col /= p_blocks%col(i - 1)) mesh_cell_position(:) = 0
         END IF
         image = p_blocks%image(i)
         ! First block of this atom pair in this cell of the k-point mesh
         IF (mesh_cell_position(mesh_cell(image)) == 0) THEN
            mesh_cell_position(mesh_cell(image)) = n + 1
            n = n + row_size(row)*col_size(col)
         END IF
         p_blocks%position(i) = mesh_cell_position(mesh_cell(image))
         ! Off-diagonal blocks occur twice in the full matrix. The factor 1/SQRT(volume) is a choice:
         ! then the norms of the density matrix and of rho(G) depend on the volume in the same way.
         p_blocks%weight(i) = phase(image)*MERGE(1.0_dp, sqrt2, row == col)/SQRT(volume)
      END DO
      p_blocks%n_complex = (n + 1)/2
   END SUBROUTINE density_matrix_blocks_create

! **************************************************************************************************
!> \brief Copy the density matrix of one spin to its part of the mixing vector or back.
!> \param p_blocks ...
!> \param rho_ao Density matrix of all cells.
!> \param p_vector One complex number holds two matrix elements.
!> \param to_matrix Copy the mixing vector to the density matrix.
! **************************************************************************************************
   SUBROUTINE copy_density_matrix(p_blocks, rho_ao, p_vector, to_matrix)
      TYPE(density_matrix_blocks_type), INTENT(IN)       :: p_blocks
      TYPE(dbcsr_p_type), INTENT(IN)                     :: rho_ao(:)
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: p_vector(:)
      LOGICAL, INTENT(IN)                                :: to_matrix

      INTEGER                                            :: i
      LOGICAL                                            :: found
      REAL(KIND=dp), ALLOCATABLE, TARGET                 :: p(:)
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block, p_block

      ALLOCATE (p(2*p_blocks%n_complex), source=0.0_dp)
      IF (to_matrix) THEN
         p(1::2) = REAL(p_vector, dp)
         p(2::2) = AIMAG(p_vector)
      END IF
      ! Backwards: of several equal blocks, the one with the lowest cell index is copied last.
      ! An atomic guess is zero in all other cells.
      DO i = SIZE(p_blocks%row), 1, -1
         CALL dbcsr_get_block_p(rho_ao(p_blocks%image(i))%matrix, p_blocks%row(i), p_blocks%col(i), block, found)
         ! The initial guess can lack blocks
         IF (.NOT. found .AND. .NOT. to_matrix) CYCLE
         CPASSERT(found)
         p_block(1:SIZE(block, 1), 1:SIZE(block, 2)) => p(p_blocks%position(i):)
         IF (to_matrix) THEN
            block(:, :) = p_block/p_blocks%weight(i)
         ELSE
            p_block(:, :) = p_blocks%weight(i)*block
         END IF
      END DO
      IF (.NOT. to_matrix) p_vector(:) = CMPLX(p(1::2), p(2::2), dp)
   END SUBROUTINE copy_density_matrix

! **************************************************************************************************
!> \brief Set up the mixing vectors: density on the grid, density matrix, auxiliary coordinates.
!>        With the density on the grid alone, they point to rho_g.
!> \param mixing_store Owns the longer mixing vectors.
!> \param rho ...
!> \param vectors Vectors passed to the existing mixing algorithms.
!> \param para_env ...
!> \param auxiliary Replicated density coordinates in electrons, scaled to Fourier-density units.
! **************************************************************************************************
   SUBROUTINE density_to_mixing_vector(mixing_store, rho, vectors, para_env, auxiliary)
      TYPE(mixing_storage_type), POINTER                 :: mixing_store
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(cp_1d_z_p_type), ALLOCATABLE, INTENT(OUT)     :: vectors(:)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: auxiliary(:, :)

      INTEGER                                            :: ispin, n_grid, n_matrix, nspin
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rho_ao_kp
      TYPE(pw_c1d_gs_type), DIMENSION(:), POINTER        :: rho_g

      CALL qs_rho_get(rho, rho_ao_kp=rho_ao_kp, rho_g=rho_g)
      nspin = SIZE(rho_g)
      IF (mixing_store%naux > 0) THEN
         CPASSERT(PRESENT(auxiliary))
         CPASSERT(SIZE(auxiliary, 1) == mixing_store%naux)
         CPASSERT(SIZE(auxiliary, 2) == nspin)
      END IF
      ALLOCATE (vectors(nspin))
      DO ispin = 1, nspin
         vectors(ispin)%cc => rho_g(ispin)%array
      END DO
      IF (.NOT. ALLOCATED(mixing_store%mixing_vector)) RETURN

      n_grid = SIZE(rho_g(1)%array)
      n_matrix = 0
      IF (ALLOCATED(mixing_store%p_blocks)) n_matrix = mixing_store%p_blocks%n_complex
      DO ispin = 1, nspin
         vectors(ispin)%cc => mixing_store%mixing_vector(:, ispin)
         vectors(ispin)%cc(:n_grid) = rho_g(ispin)%array
         IF (n_matrix > 0) THEN
            CALL copy_density_matrix(mixing_store%p_blocks, rho_ao_kp(ispin, :), &
                                     vectors(ispin)%cc(n_grid + 1:n_grid + n_matrix), to_matrix=.FALSE.)
         END IF
         IF (mixing_store%naux > 0 .AND. para_env%mepos == 0) THEN
            vectors(ispin)%cc(n_grid + n_matrix + 1:) = auxiliary(:, ispin)/rho_g(ispin)%pw_grid%vol
         END IF
      END DO
   END SUBROUTINE density_to_mixing_vector

! **************************************************************************************************
!> \brief Copy the mixed density on the grid, density matrix and auxiliary coordinates back.
!> \param mixing_store ...
!> \param vectors Mixing vectors set up by density_to_mixing_vector.
!> \param rho ...
!> \param para_env ...
!> \param auxiliary ...
! **************************************************************************************************
   SUBROUTINE mixing_vector_to_density(mixing_store, vectors, rho, para_env, auxiliary)
      TYPE(mixing_storage_type), POINTER                 :: mixing_store
      TYPE(cp_1d_z_p_type), INTENT(IN)                   :: vectors(:)
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(mp_para_env_type), POINTER                    :: para_env
      REAL(KIND=dp), INTENT(INOUT), OPTIONAL             :: auxiliary(:, :)

      INTEGER                                            :: ispin, n_grid, n_matrix
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rho_ao_kp
      TYPE(pw_c1d_gs_type), DIMENSION(:), POINTER        :: rho_g

      IF (ALLOCATED(mixing_store%mixing_vector)) THEN
         CALL qs_rho_get(rho, rho_ao_kp=rho_ao_kp, rho_g=rho_g)
         n_grid = SIZE(rho_g(1)%array)
         n_matrix = 0
         IF (ALLOCATED(mixing_store%p_blocks)) n_matrix = mixing_store%p_blocks%n_complex
         DO ispin = 1, SIZE(vectors)
            rho_g(ispin)%array = vectors(ispin)%cc(:n_grid)
            IF (n_matrix > 0) THEN
               CALL copy_density_matrix(mixing_store%p_blocks, rho_ao_kp(ispin, :), &
                                        vectors(ispin)%cc(n_grid + 1:n_grid + n_matrix), to_matrix=.TRUE.)
            END IF
            IF (mixing_store%naux > 0 .AND. para_env%mepos == 0) THEN
               auxiliary(:, ispin) = REAL(vectors(ispin)%cc(n_grid + n_matrix + 1:), dp)*rho_g(ispin)%pw_grid%vol
            END IF
         END DO
      END IF
      IF (mixing_store%naux > 0) CALL para_env%bcast(auxiliary, 0)
   END SUBROUTINE mixing_vector_to_density

! **************************************************************************************************
!> \brief  initialiation needed when gspace mixing is used
!> \param mixing_method ...
!> \param rho ...
!> \param mixing_store ...
!> \param para_env ...
!> \param rho_atom ...
!> \param auxiliary Replicated real density coordinates, included once in the mixing metric.
!> \par History
!>      05.2009 created [MI]
!> \author MI
! **************************************************************************************************
   SUBROUTINE mixing_init(mixing_method, rho, mixing_store, para_env, rho_atom, auxiliary)
      INTEGER, INTENT(IN)                                :: mixing_method
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(mixing_storage_type), POINTER                 :: mixing_store
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(rho_atom_type), DIMENSION(:), OPTIONAL, &
         POINTER                                         :: rho_atom
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: auxiliary(:, :)

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'mixing_init'

      INTEGER                                            :: handle, iat, ib, icoef1, icoef2, ig, &
                                                            ig1, ispin, n1, n2, natom, nbuffer, &
                                                            ncoef_h1, ncoef_h2, ncoef_s1, &
                                                            ncoef_s2, ng, nimg, nspin, nvec
      REAL(dp)                                           :: bconst, beta, cpc_h_tmp, cpc_s_tmp, &
                                                            fdamp, g2max, g2min, kmin, qk, qkappa, &
                                                            qm
      REAL(dp), DIMENSION(:), POINTER                    :: g2
      REAL(dp), DIMENSION(:, :), POINTER                 :: g_vec
      TYPE(cp_1d_z_p_type), ALLOCATABLE                  :: density(:)
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rho_ao_kp
      TYPE(pw_c1d_gs_type), DIMENSION(:), POINTER        :: rho_g

      CALL timeset(routineN, handle)

      CALL mixing_vector_history_release(mixing_store)
      NULLIFY (g2, g_vec, rho_ao_kp, rho_g)
      CALL qs_rho_get(rho, rho_ao_kp=rho_ao_kp, rho_g=rho_g)

      nspin = SIZE(rho_g)
      ng = SIZE(rho_g(1)%pw_grid%gsq, 1)
      nimg = SIZE(rho_ao_kp, 2)
      IF (PRESENT(auxiliary) .OR. mixing_store%naux > 0 .OR. ALLOCATED(mixing_store%p_blocks)) THEN
         mixing_store%ncall = 0
         mixing_store%ncall_p = 0
      END IF
      mixing_store%naux = 0
      IF (PRESENT(auxiliary)) mixing_store%naux = SIZE(auxiliary, 1)
      nvec = ng
      IF (ALLOCATED(mixing_store%p_blocks)) nvec = nvec + mixing_store%p_blocks%n_complex
      IF (para_env%mepos == 0) nvec = nvec + mixing_store%naux
      IF (ALLOCATED(mixing_store%mixing_vector)) DEALLOCATE (mixing_store%mixing_vector)
      IF (nvec > ng) ALLOCATE (mixing_store%mixing_vector(nvec, nspin))
      CALL density_to_mixing_vector(mixing_store, rho, density, para_env, auxiliary)
      mixing_store%ig_max = ng
      g2 => rho_g(1)%pw_grid%gsq
      g_vec => rho_g(1)%pw_grid%g

      IF (mixing_store%max_gvec_exp > 0._dp) THEN
         DO ig = 1, ng
            IF (g2(ig) > mixing_store%max_g2) THEN
               mixing_store%ig_max = ig
               EXIT
            END IF
         END DO
      END IF

      IF (ASSOCIATED(mixing_store%kerker_factor)) DEALLOCATE (mixing_store%kerker_factor)
      ALLOCATE (mixing_store%kerker_factor(nvec))
      IF (ASSOCIATED(mixing_store%kerker_factor_mag)) DEALLOCATE (mixing_store%kerker_factor_mag)
      ALLOCATE (mixing_store%kerker_factor_mag(nvec))
      IF (ASSOCIATED(mixing_store%special_metric)) DEALLOCATE (mixing_store%special_metric)
      ALLOCATE (mixing_store%special_metric(nvec))
      beta = mixing_store%beta
      kmin = 0.1_dp
      mixing_store%kerker_factor = 1.0_dp
      mixing_store%kerker_factor_mag = 1.0_dp
      mixing_store%special_metric = 1.0_dp
      ig1 = 1

      IF (.NOT. (mixing_method == new_pulay_mixing_nr)) THEN
         IF (rho_g(1)%pw_grid%have_g0) ig1 = 2
         DO ig = ig1, mixing_store%ig_max
            mixing_store%kerker_factor(ig) = MAX(g2(ig)/(g2(ig) + beta*beta), kmin)
            IF (mixing_store%beta_mag > 1.0E-10_dp) THEN
               mixing_store%kerker_factor_mag(ig) = MAX(g2(ig)/(g2(ig) + mixing_store%beta_mag*mixing_store%beta_mag), kmin)
            ELSE
               ! beta_mag ~ 0 means no Kerker screening on the magnetization channel
               mixing_store%kerker_factor_mag(ig) = 1.0_dp
            END IF
            mixing_store%special_metric(ig) = &
               1.0_dp + 50.0_dp/8.0_dp*( &
               1.0_dp + COS(g_vec(1, ig)) + COS(g_vec(2, ig)) + COS(g_vec(3, ig)) + &
               COS(g_vec(1, ig))*COS(g_vec(2, ig)) + &
               COS(g_vec(2, ig))*COS(g_vec(3, ig)) + &
               COS(g_vec(1, ig))*COS(g_vec(3, ig)) + &
               COS(g_vec(1, ig))*COS(g_vec(2, ig))*COS(g_vec(3, ig)))
         END DO
      ELSE
         CALL cite_reference(Sundararaman2017)
         qkappa = mixing_store%qkappa
         qk = mixing_store%qk
         qm = mixing_store%qm
         IF (rho_g(1)%pw_grid%have_g0) ig1 = 1
         DO ig = ig1, mixing_store%ig_max
            mixing_store%kerker_factor(ig) = (g2(ig) + qkappa*qkappa)/(g2(ig) + qkappa*qkappa + qk*qk)
            mixing_store%special_metric(ig) = (g2(ig) + qkappa*qkappa + qm*qm)/(g2(ig) + qkappa*qkappa)
         END DO
      END IF
      nbuffer = mixing_store%nbuffer
      CALL mixing_buffer_allocate(mixing_store%rhoin, nvec, .FALSE.)
      IF (ASSOCIATED(mixing_store%rhoin_buffer)) CALL mixing_buffer_allocate(mixing_store%rhoin_buffer, nvec, .FALSE.)
      IF (ASSOCIATED(mixing_store%res_buffer)) CALL mixing_buffer_allocate(mixing_store%res_buffer, nvec, .FALSE.)
      DO ispin = 1, nspin
         mixing_store%rhoin(ispin)%cc = density(ispin)%cc
      END DO
      IF (nspin == 2) THEN
         mixing_store%rhoin(1)%cc = density(1)%cc + density(2)%cc
         mixing_store%rhoin(2)%cc = density(1)%cc - density(2)%cc
      END IF
      IF (ASSOCIATED(mixing_store%rhoin_buffer)) THEN
         DO ispin = 1, nspin
            mixing_store%rhoin_buffer(1, ispin)%cc = mixing_store%rhoin(ispin)%cc
         END DO
      END IF

      IF (mixing_store%gmix_p) THEN
         IF (PRESENT(rho_atom)) THEN
            natom = SIZE(rho_atom)
            DO ispin = 1, nspin
               DO iat = 1, natom
                  IF (ASSOCIATED(rho_atom(iat)%cpc_s(ispin)%r_coef)) THEN
                     mixing_store%paw(iat) = .TRUE.
                     n1 = SIZE(rho_atom(iat)%cpc_s(ispin)%r_coef, 1)
                     n2 = SIZE(rho_atom(iat)%cpc_s(ispin)%r_coef, 2)
                     IF (ASSOCIATED(mixing_store%cpc_s_in)) THEN
                        IF (.NOT. ASSOCIATED(mixing_store%cpc_s_in(iat, ispin)%r_coef)) THEN
                           ALLOCATE (mixing_store%cpc_s_in(iat, ispin)%r_coef(n1, n2))
                           ALLOCATE (mixing_store%cpc_h_in(iat, ispin)%r_coef(n1, n2))
                        END IF
                        mixing_store%cpc_h_in(iat, ispin)%r_coef = rho_atom(iat)%cpc_h(ispin)%r_coef
                        mixing_store%cpc_s_in(iat, ispin)%r_coef = rho_atom(iat)%cpc_s(ispin)%r_coef
                     END IF
                  END IF
               END DO
            END DO
            IF (nspin == 2 .AND. ASSOCIATED(mixing_store%cpc_s_in)) THEN
               DO iat = 1, natom
                  IF (mixing_store%paw(iat)) THEN
                     CPASSERT(ASSOCIATED(mixing_store%cpc_h_in(iat, 1)%r_coef))
                     CPASSERT(ASSOCIATED(mixing_store%cpc_h_in(iat, 2)%r_coef))
                     CPASSERT(ASSOCIATED(mixing_store%cpc_s_in(iat, 1)%r_coef))
                     CPASSERT(ASSOCIATED(mixing_store%cpc_s_in(iat, 2)%r_coef))

                     ncoef_h1 = SIZE(mixing_store%cpc_h_in(iat, 1)%r_coef, 1)
                     ncoef_h2 = SIZE(mixing_store%cpc_h_in(iat, 1)%r_coef, 2)
                     ncoef_s1 = SIZE(mixing_store%cpc_s_in(iat, 1)%r_coef, 1)
                     ncoef_s2 = SIZE(mixing_store%cpc_s_in(iat, 1)%r_coef, 2)
                     CPASSERT(ncoef_h1 == SIZE(mixing_store%cpc_h_in(iat, 2)%r_coef, 1))
                     CPASSERT(ncoef_h2 == SIZE(mixing_store%cpc_h_in(iat, 2)%r_coef, 2))
                     CPASSERT(ncoef_s1 == SIZE(mixing_store%cpc_s_in(iat, 2)%r_coef, 1))
                     CPASSERT(ncoef_s2 == SIZE(mixing_store%cpc_s_in(iat, 2)%r_coef, 2))

                     DO icoef2 = 1, ncoef_h2
                        DO icoef1 = 1, ncoef_h1
                           cpc_h_tmp = mixing_store%cpc_h_in(iat, 1)%r_coef(icoef1, icoef2)
                           mixing_store%cpc_h_in(iat, 1)%r_coef(icoef1, icoef2) = &
                              cpc_h_tmp + mixing_store%cpc_h_in(iat, 2)%r_coef(icoef1, icoef2)
                           mixing_store%cpc_h_in(iat, 2)%r_coef(icoef1, icoef2) = &
                              cpc_h_tmp - mixing_store%cpc_h_in(iat, 2)%r_coef(icoef1, icoef2)
                        END DO
                     END DO

                     DO icoef2 = 1, ncoef_s2
                        DO icoef1 = 1, ncoef_s1
                           cpc_s_tmp = mixing_store%cpc_s_in(iat, 1)%r_coef(icoef1, icoef2)
                           mixing_store%cpc_s_in(iat, 1)%r_coef(icoef1, icoef2) = &
                              cpc_s_tmp + mixing_store%cpc_s_in(iat, 2)%r_coef(icoef1, icoef2)
                           mixing_store%cpc_s_in(iat, 2)%r_coef(icoef1, icoef2) = &
                              cpc_s_tmp - mixing_store%cpc_s_in(iat, 2)%r_coef(icoef1, icoef2)
                        END DO
                     END DO
                  END IF
               END DO
            END IF
         END IF
      END IF

      IF (mixing_method == gspace_mixing_nr) THEN
      ELSE IF (mixing_method == pulay_mixing_nr .OR. mixing_method == new_pulay_mixing_nr) THEN
         IF (mixing_store%gmix_p .AND. PRESENT(rho_atom)) THEN
            DO ispin = 1, nspin
               DO iat = 1, natom
                  IF (mixing_store%paw(iat)) THEN
                     n1 = SIZE(rho_atom(iat)%cpc_s(ispin)%r_coef, 1)
                     n2 = SIZE(rho_atom(iat)%cpc_s(ispin)%r_coef, 2)
                     IF (.NOT. ASSOCIATED(mixing_store%cpc_h_in_buffer(1, iat, ispin)%r_coef)) THEN
                        DO ib = 1, nbuffer
                           ALLOCATE (mixing_store%cpc_s_in_buffer(ib, iat, ispin)%r_coef(n1, n2))
                           ALLOCATE (mixing_store%cpc_h_in_buffer(ib, iat, ispin)%r_coef(n1, n2))
                           ALLOCATE (mixing_store%cpc_s_res_buffer(ib, iat, ispin)%r_coef(n1, n2))
                           ALLOCATE (mixing_store%cpc_h_res_buffer(ib, iat, ispin)%r_coef(n1, n2))
                        END DO
                     END IF
                     DO ib = 1, nbuffer
                        mixing_store%cpc_h_in_buffer(ib, iat, ispin)%r_coef = 0.0_dp
                        mixing_store%cpc_s_in_buffer(ib, iat, ispin)%r_coef = 0.0_dp
                        mixing_store%cpc_h_res_buffer(ib, iat, ispin)%r_coef = 0.0_dp
                        mixing_store%cpc_s_res_buffer(ib, iat, ispin)%r_coef = 0.0_dp
                     END DO
                  END IF
               END DO
            END DO
         END IF
      ELSE IF (mixing_method == broyden_mixing_nr .OR. mixing_method == modified_broyden_mixing_nr) THEN
         CALL mixing_buffer_allocate(mixing_store%rhoin_old, nvec, .TRUE.)
         CALL mixing_buffer_allocate(mixing_store%drho_buffer, nvec, .TRUE.)
         CALL mixing_buffer_allocate(mixing_store%last_res, nvec, .TRUE.)
         IF (mixing_store%gmix_p) THEN
            IF (PRESENT(rho_atom)) THEN
               DO ispin = 1, nspin
                  DO iat = 1, natom
                     IF (mixing_store%paw(iat)) THEN
                        n1 = SIZE(rho_atom(iat)%cpc_s(ispin)%r_coef, 1)
                        n2 = SIZE(rho_atom(iat)%cpc_s(ispin)%r_coef, 2)
                        IF (.NOT. ASSOCIATED(mixing_store%cpc_s_old(iat, ispin)%r_coef)) THEN
                           ALLOCATE (mixing_store%cpc_s_old(iat, ispin)%r_coef(n1, n2))
                           ALLOCATE (mixing_store%cpc_h_old(iat, ispin)%r_coef(n1, n2))
                        END IF
                        mixing_store%cpc_h_old(iat, ispin)%r_coef = 0.0_dp
                        mixing_store%cpc_s_old(iat, ispin)%r_coef = 0.0_dp
                        IF (.NOT. ASSOCIATED(mixing_store%dcpc_s_in(1, iat, ispin)%r_coef)) THEN
                           DO ib = 1, nbuffer
                              ALLOCATE (mixing_store%dcpc_h_in(ib, iat, ispin)%r_coef(n1, n2))
                              ALLOCATE (mixing_store%dcpc_s_in(ib, iat, ispin)%r_coef(n1, n2))
                           END DO
                           ALLOCATE (mixing_store%cpc_h_lastres(iat, ispin)%r_coef(n1, n2))
                           ALLOCATE (mixing_store%cpc_s_lastres(iat, ispin)%r_coef(n1, n2))
                        END IF
                        DO ib = 1, nbuffer
                           mixing_store%dcpc_h_in(ib, iat, ispin)%r_coef = 0.0_dp
                           mixing_store%dcpc_s_in(ib, iat, ispin)%r_coef = 0.0_dp
                        END DO
                        mixing_store%cpc_h_lastres(iat, ispin)%r_coef = 0.0_dp
                        mixing_store%cpc_s_lastres(iat, ispin)%r_coef = 0.0_dp
                     END IF
                  END DO
               END DO
            END IF
         END IF

         ! History vectors may survive a change of metric, their overlaps do not.
         IF (ALLOCATED(mixing_store%broyden_gram)) DEALLOCATE (mixing_store%broyden_gram)
         IF (ASSOCIATED(mixing_store%p_metric)) DEALLOCATE (mixing_store%p_metric)
         ALLOCATE (mixing_store%p_metric(nvec))
         mixing_store%p_metric = 1.0_dp
         bconst = mixing_store%bconst
         g2min = 1.E30_dp
         DO ig = 1, ng
            IF (g2(ig) > 1.E-10_dp) g2min = MIN(g2min, g2(ig))
         END DO
         g2max = -1.E30_dp
         DO ig = 1, ng
            g2max = MAX(g2max, g2(ig))
         END DO
         CALL para_env%min(g2min)
         CALL para_env%max(g2max)
         ! fdamp/g2 varies between (bconst-1) and 0
         ! i.e. p_metric varies between bconst and 1
         ! fdamp = (bconst-1.0_dp)*g2min
         fdamp = (bconst - 1.0_dp)*g2min*g2max/(g2max - g2min*bconst)
         DO ig = 1, ng
            mixing_store%p_metric(ig) = (g2(ig) + fdamp)/MAX(g2(ig), 1.E-10_dp)
         END DO
         IF (rho_g(1)%pw_grid%have_g0) mixing_store%p_metric(1) = bconst
         ! Keep the original G cutoff; auxiliary coordinates have unit metric.
         IF (nvec > ng) mixing_store%p_metric(mixing_store%ig_max + 1:ng) = 0.0_dp
      END IF

      IF (nvec > ng) mixing_store%ig_max = nvec
      CALL timestop(handle)

   END SUBROUTINE mixing_init

! **************************************************************************************************
!> \brief initialiation needed when charge mixing is used
!> \param mixing_store ...
!> \par History
!>      02.2019 created [JGH]
!> \author JGH
! **************************************************************************************************
   ELEMENTAL SUBROUTINE charge_mixing_init(mixing_store)
      TYPE(mixing_storage_type), INTENT(INOUT)           :: mixing_store

      mixing_store%ncall = 0
      mixing_store%tb_scc_mixer_error = 0.0_dp
      mixing_store%tb_scc_mixer_step = 0
      IF (ASSOCIATED(mixing_store%acharge)) mixing_store%acharge = 0.0_dp
      IF (ASSOCIATED(mixing_store%dacharge)) mixing_store%dacharge = 0.0_dp

   END SUBROUTINE charge_mixing_init

END MODULE qs_mixing_utils
