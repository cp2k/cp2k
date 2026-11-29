!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Routines to compute the Coulomb integral V_(alpha beta)(k) for a k-point k using lattice
!>        summation in real space. These integrals are e.g. needed in periodic RI for RPA, GW
!> \par History
!>       2018.05 created [Jan Wilhelm]
!> \author Jan Wilhelm
! **************************************************************************************************
MODULE kpoint_coulomb_2c
   USE atomic_kind_types,               ONLY: atomic_kind_type,&
                                              get_atomic_kind_set
   USE basis_set_types,                 ONLY: gto_basis_set_type
   USE cell_types,                      ONLY: cell_type,&
                                              get_cell,&
                                              pbc
   USE constants_operator,              ONLY: operator_coulomb
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_create, dbcsr_init_p, dbcsr_iterator_blocks_left, dbcsr_iterator_next_block, &
        dbcsr_iterator_start, dbcsr_iterator_stop, dbcsr_iterator_type, dbcsr_p_type, &
        dbcsr_release_p, dbcsr_set, dbcsr_type, dbcsr_type_no_symmetry
   USE cp_dbcsr_contrib,                ONLY: dbcsr_reserve_all_blocks
   USE cp_fm_types,                     ONLY: cp_fm_get_info,&
                                              cp_fm_type
   USE gamma,                           ONLY: init_md_ftable
   USE generic_shg_integrals,           ONLY: int_operators_r12_ab_shg
   USE generic_shg_integrals_init,      ONLY: contraction_matrix_shg
   USE kinds,                           ONLY: dp,&
                                              dp_size
   USE kpoint_types,                    ONLY: get_kpoint_info,&
                                              kpoint_type
   USE mathconstants,                   ONLY: fourpi,&
                                              gaussi,&
                                              pi,&
                                              twopi,&
                                              z_one,&
                                              z_zero
   USE mathlib,                         ONLY: gauss_legendre,&
                                              vector_product
   USE message_passing,                 ONLY: mp_para_env_type
   USE orbital_pointers,                ONLY: indco,&
                                              ncoset
   USE particle_types,                  ONLY: particle_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              qs_kind_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'kpoint_coulomb_2c'

   PUBLIC :: build_2c_coulomb_matrix_kp, build_2c_coulomb_matrix_kp_dense, &
             add_ewald_reciprocal, add_ewald_reciprocal_fm, add_ewald_reciprocal_2d_fm

! **************************************************************************************************

   TYPE two_d_util_type
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)  :: block
   END TYPE two_d_util_type

   ! Conservative Gaussian-tail cutoff heuristics of the reciprocal Ewald sum.
   REAL(KIND=dp), PARAMETER :: ewald_tail_exponent = 50.0_dp, ewald_lmax_margin = 4.0_dp

CONTAINS

! **************************************************************************************************
!> \brief ...
!> \param matrix_v_kp ...
!> \param kpoints ...
!> \param basis_type ...
!> \param cell ...
!> \param particle_set ...
!> \param qs_kind_set ...
!> \param atomic_kind_set ...
!> \param size_lattice_sum ...
!> \param operator_type ...
!> \param ikp_start ...
!> \param ikp_end ...
!> \param omega range-separation parameter ω (1/bohr) of the operators erf(ωr)/r and
!>        erfc(ωr)/r (operator_verf, operator_verfc); not used by the other operators
! **************************************************************************************************
   SUBROUTINE build_2c_coulomb_matrix_kp(matrix_v_kp, kpoints, basis_type, cell, particle_set, qs_kind_set, &
                                         atomic_kind_set, size_lattice_sum, operator_type, ikp_start, ikp_end, &
                                         omega)

      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_v_kp
      TYPE(kpoint_type), POINTER                         :: kpoints
      CHARACTER(LEN=*), INTENT(IN)                       :: basis_type
      TYPE(cell_type), POINTER                           :: cell
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      INTEGER                                            :: size_lattice_sum, operator_type, &
                                                            ikp_start, ikp_end
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: omega

      CHARACTER(LEN=*), PARAMETER :: routineN = 'build_2c_coulomb_matrix_kp'

      INTEGER                                            :: handle
      TYPE(dbcsr_type), POINTER                          :: matrix_v_L_tmp

      CALL timeset(routineN, handle)

      CALL allocate_tmp(matrix_v_L_tmp, matrix_v_kp, ikp_start)

      CALL lattice_sum(matrix_v_kp, kpoints, basis_type, cell, particle_set, &
                       qs_kind_set, atomic_kind_set, size_lattice_sum, matrix_v_L_tmp, &
                       operator_type, ikp_start, ikp_end, omega)

      CALL deallocate_tmp(matrix_v_L_tmp)

      CALL timestop(handle)

   END SUBROUTINE build_2c_coulomb_matrix_kp

! **************************************************************************************************
!> \brief ...
!> \param matrix_v_kp ...
!> \param kpoints ...
!> \param basis_type ...
!> \param cell ...
!> \param particle_set ...
!> \param qs_kind_set ...
!> \param atomic_kind_set ...
!> \param size_lattice_sum ...
!> \param matrix_v_L_tmp ...
!> \param operator_type ...
!> \param ikp_start ...
!> \param ikp_end ...
!> \param omega range-separation parameter for the erf/erfc operators
! **************************************************************************************************
   SUBROUTINE lattice_sum(matrix_v_kp, kpoints, basis_type, cell, particle_set, &
                          qs_kind_set, atomic_kind_set, size_lattice_sum, matrix_v_L_tmp, &
                          operator_type, ikp_start, ikp_end, omega)

      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_v_kp
      TYPE(kpoint_type), POINTER                         :: kpoints
      CHARACTER(LEN=*), INTENT(IN)                       :: basis_type
      TYPE(cell_type), POINTER                           :: cell
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      INTEGER                                            :: size_lattice_sum
      TYPE(dbcsr_type), POINTER                          :: matrix_v_L_tmp
      INTEGER                                            :: operator_type, ikp_start, ikp_end
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: omega

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'lattice_sum'

      INTEGER :: factor, handle, handle2, i_block, i_x, i_x_inner, i_x_outer, ik, j_y, j_y_inner, &
         j_y_outer, k_z, k_z_inner, k_z_outer, x_max, x_min, y_max, y_min, z_max, z_min
      INTEGER, DIMENSION(3)                              :: nkp_grid
      REAL(KIND=dp)                                      :: coskl, sinkl
      REAL(KIND=dp), DIMENSION(3)                        :: vec_L, vec_s
      REAL(KIND=dp), DIMENSION(3, 3)                     :: hmat
      TYPE(two_d_util_type), ALLOCATABLE, DIMENSION(:)   :: blocks_v_L, blocks_v_L_store
      TYPE(two_d_util_type), ALLOCATABLE, &
         DIMENSION(:, :, :)                              :: blocks_v_kp

      CALL timeset(routineN, handle)

      CALL get_factor_and_xyz_min_max(cell, kpoints, size_lattice_sum, factor, hmat, &
                                      x_min, x_max, y_min, y_max, z_min, z_max, nkp_grid)

      CALL allocate_blocks_v_kp(blocks_v_kp, matrix_v_kp, ikp_start, ikp_end)
      CALL allocate_blocks_v_L(blocks_v_L, matrix_v_L_tmp)
      CALL allocate_blocks_v_L(blocks_v_L_store, matrix_v_L_tmp)

      DO i_x_inner = 0, 2*nkp_grid(1) - 1
         DO j_y_inner = 0, 2*nkp_grid(2) - 1
            DO k_z_inner = 0, 2*nkp_grid(3) - 1

               DO i_x_outer = x_min, x_max + nkp_grid(1), 2*nkp_grid(1)
                  DO j_y_outer = y_min, y_max + nkp_grid(2), 2*nkp_grid(2)
                     DO k_z_outer = z_min, z_max + nkp_grid(3), 2*nkp_grid(3)

                        i_x = i_x_inner + i_x_outer
                        j_y = j_y_inner + j_y_outer
                        k_z = k_z_inner + k_z_outer

                        IF (i_x > x_max .OR. i_x < x_min .OR. &
                            j_y > y_max .OR. j_y < y_min .OR. &
                            k_z > z_max .OR. k_z < z_min) CYCLE

                        vec_s = [REAL(i_x, dp), REAL(j_y, dp), REAL(k_z, dp)]

                        vec_L = MATMUL(hmat, vec_s)

                        ! Compute (P 0 | Q vec_L) and store it in matrix_v_L_tmp
                        CALL compute_v_transl(matrix_v_L_tmp, blocks_v_L, vec_L, particle_set, &
                                              qs_kind_set, atomic_kind_set, basis_type, cell, &
                                              operator_type, omega)

!$OMP PARALLEL DO DEFAULT(NONE) &
!$OMP             SHARED(blocks_v_L, blocks_v_L_store) &
!$OMP             PRIVATE(i_block)
                        DO i_block = 1, SIZE(blocks_v_L)
                           blocks_v_L_store(i_block)%block(:, :) = blocks_v_L_store(i_block)%block(:, :) &
                                                                   + blocks_v_L(i_block)%block(:, :)
                        END DO
!$OMP END PARALLEL DO

                     END DO
                  END DO
               END DO

               CALL timeset(routineN//"_R_to_k", handle2)

               ! add exp(iq*vec_L) * (P 0 | Q vec_L) to V_PQ(q)
               DO ik = ikp_start, ikp_end

                  ! coskl and sinkl are identical for all i_x_outer, j_y_outer, k_z_outer
                  coskl = COS(twopi*DOT_PRODUCT(vec_s(1:3), kpoints%xkp(1:3, ik)))
                  sinkl = SIN(twopi*DOT_PRODUCT(vec_s(1:3), kpoints%xkp(1:3, ik)))

                  DO i_block = 1, SIZE(blocks_v_L)

                     blocks_v_kp(ik, 1, i_block)%block(:, :) = blocks_v_kp(ik, 1, i_block)%block(:, :) &
                                                               + coskl*blocks_v_L_store(i_block)%block(:, :)
                     blocks_v_kp(ik, 2, i_block)%block(:, :) = blocks_v_kp(ik, 2, i_block)%block(:, :) &
                                                               + sinkl*blocks_v_L_store(i_block)%block(:, :)

                  END DO

               END DO

               DO i_block = 1, SIZE(blocks_v_L)

                  blocks_v_L_store(i_block)%block(:, :) = 0.0_dp

               END DO

               CALL timestop(handle2)

            END DO
         END DO
      END DO

      CALL set_blocks_to_matrix_v_kp(matrix_v_kp, blocks_v_kp, ikp_start, ikp_end)

      CALL deallocate_blocks_v_kp(blocks_v_kp)
      CALL deallocate_blocks_v_L(blocks_v_L)
      CALL deallocate_blocks_v_L(blocks_v_L_store)

      CALL timestop(handle)

   END SUBROUTINE lattice_sum

! **************************************************************************************************
!> \brief ...
!> \param matrix_v_kp ...
!> \param blocks_v_kp ...
!> \param ikp_start ...
!> \param ikp_end ...
! **************************************************************************************************
   SUBROUTINE set_blocks_to_matrix_v_kp(matrix_v_kp, blocks_v_kp, ikp_start, ikp_end)

      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_v_kp
      TYPE(two_d_util_type), ALLOCATABLE, &
         DIMENSION(:, :, :)                              :: blocks_v_kp
      INTEGER                                            :: ikp_start, ikp_end

      CHARACTER(LEN=*), PARAMETER :: routineN = 'set_blocks_to_matrix_v_kp'

      INTEGER                                            :: col, handle, i_block, i_real_im, ik, row
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: data_block
      TYPE(dbcsr_iterator_type)                          :: iter

      CALL timeset(routineN, handle)

      DO ik = ikp_start, ikp_end

         DO i_real_im = 1, 2

            i_block = 1

            CALL dbcsr_iterator_start(iter, matrix_v_kp(ik, i_real_im)%matrix)

            DO WHILE (dbcsr_iterator_blocks_left(iter))

               CALL dbcsr_iterator_next_block(iter, row, col, data_block)

               data_block(:, :) = blocks_v_kp(ik, i_real_im, i_block)%block(:, :)

               i_block = i_block + 1

            END DO

            CALL dbcsr_iterator_stop(iter)

         END DO

      END DO

      CALL timestop(handle)

   END SUBROUTINE set_blocks_to_matrix_v_kp

! **************************************************************************************************
!> \brief ...
!> \param matrix_v_L_tmp ...
!> \param blocks_v_L ...
!> \param vec_L ...
!> \param particle_set ...
!> \param qs_kind_set ...
!> \param atomic_kind_set ...
!> \param basis_type ...
!> \param cell ...
!> \param operator_type ...
!> \param omega range-separation parameter for the erf/erfc operators
! **************************************************************************************************
   SUBROUTINE compute_v_transl(matrix_v_L_tmp, blocks_v_L, vec_L, particle_set, &
                               qs_kind_set, atomic_kind_set, basis_type, cell, operator_type, omega)

      TYPE(dbcsr_type), POINTER                          :: matrix_v_L_tmp
      TYPE(two_d_util_type), ALLOCATABLE, DIMENSION(:)   :: blocks_v_L
      REAL(KIND=dp), DIMENSION(3)                        :: vec_L
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      CHARACTER(LEN=*), INTENT(IN)                       :: basis_type
      TYPE(cell_type), POINTER                           :: cell
      INTEGER                                            :: operator_type
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: omega

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'compute_v_transl'

      INTEGER                                            :: col, handle, i_block, kind_a, kind_b, row
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: kind_of
      REAL(dp), DIMENSION(3)                             :: ra, rab_L, rb
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: data_block
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: contr_a, contr_b
      TYPE(dbcsr_iterator_type)                          :: iter
      TYPE(gto_basis_set_type), POINTER                  :: basis_set_a, basis_set_b

      CALL timeset(routineN, handle)

      NULLIFY (basis_set_a, basis_set_b, data_block)

      CALL get_atomic_kind_set(atomic_kind_set, kind_of=kind_of)

      CALL dbcsr_set(matrix_v_L_tmp, 0.0_dp)

      i_block = 1

      CALL dbcsr_iterator_start(iter, matrix_v_L_tmp)

      DO WHILE (dbcsr_iterator_blocks_left(iter))

         CALL dbcsr_iterator_next_block(iter, row, col, data_block)

         kind_a = kind_of(row)
         kind_b = kind_of(col)

         CALL get_qs_kind(qs_kind=qs_kind_set(kind_a), basis_set=basis_set_a, basis_type=basis_type)
         CALL get_qs_kind(qs_kind=qs_kind_set(kind_b), basis_set=basis_set_b, basis_type=basis_type)

         ra(1:3) = pbc(particle_set(row)%r(1:3), cell)
         rb(1:3) = pbc(particle_set(col)%r(1:3), cell)

         rab_L(1:3) = rb(1:3) - ra(1:3) + vec_L(1:3)

         CALL contraction_matrix_shg(basis_set_a, contr_a)
         CALL contraction_matrix_shg(basis_set_b, contr_b)

         blocks_v_L(i_block)%block = 0.0_dp

         CALL int_operators_r12_ab_shg(operator_type, blocks_v_L(i_block)%block, rab=rab_L, &
                                       fba=basis_set_a, fbb=basis_set_b, scona_shg=contr_a, sconb_shg=contr_b, &
                                       omega=omega, calculate_forces=.FALSE.)

         i_block = i_block + 1

         DEALLOCATE (contr_a, contr_b)

      END DO

      CALL dbcsr_iterator_stop(iter)

      DEALLOCATE (kind_of)

      CALL timestop(handle)

   END SUBROUTINE compute_v_transl

! **************************************************************************************************
!> \brief ...
!> \param blocks_v_kp ...
! **************************************************************************************************
   SUBROUTINE deallocate_blocks_v_kp(blocks_v_kp)
      TYPE(two_d_util_type), ALLOCATABLE, &
         DIMENSION(:, :, :)                              :: blocks_v_kp

      CHARACTER(LEN=*), PARAMETER :: routineN = 'deallocate_blocks_v_kp'

      INTEGER                                            :: handle, i_block, i_real_img, ik

      CALL timeset(routineN, handle)

      DO ik = LBOUND(blocks_v_kp, 1), UBOUND(blocks_v_kp, 1)
         DO i_real_img = 1, SIZE(blocks_v_kp, 2)
            DO i_block = 1, SIZE(blocks_v_kp, 3)
               DEALLOCATE (blocks_v_kp(ik, i_real_img, i_block)%block)
            END DO
         END DO
      END DO

      DEALLOCATE (blocks_v_kp)

      CALL timestop(handle)

   END SUBROUTINE deallocate_blocks_v_kp

! **************************************************************************************************
!> \brief ...
!> \param blocks_v_L ...
! **************************************************************************************************
   SUBROUTINE deallocate_blocks_v_L(blocks_v_L)
      TYPE(two_d_util_type), ALLOCATABLE, DIMENSION(:)   :: blocks_v_L

      CHARACTER(LEN=*), PARAMETER :: routineN = 'deallocate_blocks_v_L'

      INTEGER                                            :: handle, i_block

      CALL timeset(routineN, handle)

      DO i_block = 1, SIZE(blocks_v_L, 1)
         DEALLOCATE (blocks_v_L(i_block)%block)
      END DO

      DEALLOCATE (blocks_v_L)

      CALL timestop(handle)

   END SUBROUTINE deallocate_blocks_v_L

! **************************************************************************************************
!> \brief ...
!> \param blocks_v_L ...
!> \param matrix_v_L_tmp ...
! **************************************************************************************************
   SUBROUTINE allocate_blocks_v_L(blocks_v_L, matrix_v_L_tmp)
      TYPE(two_d_util_type), ALLOCATABLE, DIMENSION(:)   :: blocks_v_L
      TYPE(dbcsr_type), POINTER                          :: matrix_v_L_tmp

      CHARACTER(LEN=*), PARAMETER :: routineN = 'allocate_blocks_v_L'

      INTEGER                                            :: col, handle, i_block, nblocks, row
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: data_block
      TYPE(dbcsr_iterator_type)                          :: iter

      CALL timeset(routineN, handle)

      nblocks = 0

      CALL dbcsr_iterator_start(iter, matrix_v_L_tmp)

      DO WHILE (dbcsr_iterator_blocks_left(iter))

         CALL dbcsr_iterator_next_block(iter, row, col, data_block)

         nblocks = nblocks + 1

      END DO

      CALL dbcsr_iterator_stop(iter)

      ALLOCATE (blocks_v_L(nblocks))

      i_block = 1

      CALL dbcsr_iterator_start(iter, matrix_v_L_tmp)

      DO WHILE (dbcsr_iterator_blocks_left(iter))

         CALL dbcsr_iterator_next_block(iter, row, col, data_block)

         ALLOCATE (blocks_v_L(i_block)%block(SIZE(data_block, 1), SIZE(data_block, 2)))
         blocks_v_L(i_block)%block = 0.0_dp

         i_block = i_block + 1

      END DO

      CALL dbcsr_iterator_stop(iter)

      CALL timestop(handle)

   END SUBROUTINE allocate_blocks_v_L

! **************************************************************************************************
!> \brief ...
!> \param blocks_v_kp ...
!> \param matrix_v_kp ...
!> \param ikp_start ...
!> \param ikp_end ...
! **************************************************************************************************
   SUBROUTINE allocate_blocks_v_kp(blocks_v_kp, matrix_v_kp, ikp_start, ikp_end)
      TYPE(two_d_util_type), ALLOCATABLE, &
         DIMENSION(:, :, :)                              :: blocks_v_kp
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_v_kp
      INTEGER                                            :: ikp_start, ikp_end

      CHARACTER(LEN=*), PARAMETER :: routineN = 'allocate_blocks_v_kp'

      INTEGER                                            :: col, handle, i_block, i_real_img, ik, &
                                                            nblocks, row
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: data_block
      TYPE(dbcsr_iterator_type)                          :: iter

      CALL timeset(routineN, handle)

      nblocks = 0

      CALL dbcsr_iterator_start(iter, matrix_v_kp(ikp_start, 1)%matrix)

      DO WHILE (dbcsr_iterator_blocks_left(iter))

         CALL dbcsr_iterator_next_block(iter, row, col, data_block)

         nblocks = nblocks + 1

      END DO

      CALL dbcsr_iterator_stop(iter)

      ALLOCATE (blocks_v_kp(ikp_start:ikp_end, SIZE(matrix_v_kp, 2), nblocks))

      DO ik = ikp_start, ikp_end

         DO i_real_img = 1, SIZE(matrix_v_kp, 2)

            i_block = 1

            CALL dbcsr_iterator_start(iter, matrix_v_kp(ik, i_real_img)%matrix)

            DO WHILE (dbcsr_iterator_blocks_left(iter))

               CALL dbcsr_iterator_next_block(iter, row, col, data_block)

               ALLOCATE (blocks_v_kp(ik, i_real_img, i_block)%block(SIZE(data_block, 1), &
                                                                    SIZE(data_block, 2)))
               blocks_v_kp(ik, i_real_img, i_block)%block = 0.0_dp

               i_block = i_block + 1

            END DO

            CALL dbcsr_iterator_stop(iter)

         END DO

      END DO

      CALL timestop(handle)

   END SUBROUTINE allocate_blocks_v_kp

! **************************************************************************************************
!> \brief ...
!> \param cell ...
!> \param kpoints ...
!> \param size_lattice_sum ...
!> \param factor ...
!> \param hmat ...
!> \param x_min ...
!> \param x_max ...
!> \param y_min ...
!> \param y_max ...
!> \param z_min ...
!> \param z_max ...
!> \param nkp_grid ...
! **************************************************************************************************
   SUBROUTINE get_factor_and_xyz_min_max(cell, kpoints, size_lattice_sum, factor, hmat, &
                                         x_min, x_max, y_min, y_max, z_min, z_max, nkp_grid)

      TYPE(cell_type), POINTER                           :: cell
      TYPE(kpoint_type), POINTER                         :: kpoints
      INTEGER                                            :: size_lattice_sum, factor
      REAL(KIND=dp), DIMENSION(3, 3)                     :: hmat
      INTEGER                                            :: x_min, x_max, y_min, y_max, z_min, z_max
      INTEGER, DIMENSION(3)                              :: nkp_grid

      CHARACTER(LEN=*), PARAMETER :: routineN = 'get_factor_and_xyz_min_max'

      INTEGER                                            :: handle, nkp
      INTEGER, DIMENSION(3)                              :: periodic

      CALL timeset(routineN, handle)

      CALL get_kpoint_info(kpoints, nkp_grid=nkp_grid, nkp=nkp)
      CALL get_cell(cell=cell, h=hmat, periodic=periodic)

      IF (periodic(1) == 0) THEN
         CPASSERT(nkp_grid(1) == 1)
      END IF
      IF (periodic(2) == 0) THEN
         CPASSERT(nkp_grid(2) == 1)
      END IF
      IF (periodic(3) == 0) THEN
         CPASSERT(nkp_grid(3) == 1)
      END IF

      IF (MODULO(nkp_grid(1), 2) == 1) THEN
         factor = 3**(size_lattice_sum - 1)
      ELSE IF (MODULO(nkp_grid(1), 2) == 0) THEN
         factor = 2**(size_lattice_sum - 1)
      END IF

      IF (MODULO(nkp_grid(1), 2) == 1) THEN
         x_min = -(factor*nkp_grid(1) - 1)/2
         x_max = (factor*nkp_grid(1) - 1)/2
      ELSE IF (MODULO(nkp_grid(1), 2) == 0) THEN
         x_min = -factor*nkp_grid(1)/2
         x_max = factor*nkp_grid(1)/2 - 1
      END IF
      IF (periodic(1) == 0) THEN
         x_min = 0
         x_max = 0
      END IF

      IF (MODULO(nkp_grid(2), 2) == 1) THEN
         y_min = -(factor*nkp_grid(2) - 1)/2
         y_max = (factor*nkp_grid(2) - 1)/2
      ELSE IF (MODULO(nkp_grid(2), 2) == 0) THEN
         y_min = -factor*nkp_grid(2)/2
         y_max = factor*nkp_grid(2)/2 - 1
      END IF
      IF (periodic(2) == 0) THEN
         y_min = 0
         y_max = 0
      END IF

      IF (MODULO(nkp_grid(3), 2) == 1) THEN
         z_min = -(factor*nkp_grid(3) - 1)/2
         z_max = (factor*nkp_grid(3) - 1)/2
      ELSE IF (MODULO(nkp_grid(3), 2) == 0) THEN
         z_min = -factor*nkp_grid(3)/2
         z_max = factor*nkp_grid(3)/2 - 1
      END IF
      IF (periodic(3) == 0) THEN
         z_min = 0
         z_max = 0
      END IF

      CALL timestop(handle)

   END SUBROUTINE get_factor_and_xyz_min_max

! **************************************************************************************************
!> \brief ...
!> \param matrix_v_L_tmp ...
!> \param matrix_v_kp ...
!> \param ikp_start ...
! **************************************************************************************************
   SUBROUTINE allocate_tmp(matrix_v_L_tmp, matrix_v_kp, ikp_start)

      TYPE(dbcsr_type), POINTER                          :: matrix_v_L_tmp
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_v_kp
      INTEGER                                            :: ikp_start

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'allocate_tmp'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      NULLIFY (matrix_v_L_tmp)
      CALL dbcsr_init_p(matrix_v_L_tmp)
      CALL dbcsr_create(matrix=matrix_v_L_tmp, &
                        template=matrix_v_kp(ikp_start, 1)%matrix, &
                        matrix_type=dbcsr_type_no_symmetry)
      CALL dbcsr_reserve_all_blocks(matrix_v_L_tmp)
      CALL dbcsr_set(matrix_v_L_tmp, 0.0_dp)

      CALL timestop(handle)

   END SUBROUTINE allocate_tmp

! **************************************************************************************************
!> \brief ...
!> \param matrix_v_L_tmp ...
! **************************************************************************************************
   SUBROUTINE deallocate_tmp(matrix_v_L_tmp)

      TYPE(dbcsr_type), POINTER                          :: matrix_v_L_tmp

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'deallocate_tmp'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      CALL dbcsr_release_p(matrix_v_L_tmp)

      CALL timestop(handle)

   END SUBROUTINE deallocate_tmp

! **************************************************************************************************
!> \brief Dense 2-center Coulomb matrix V_PQ(k) from a direct real-space lattice sum
!> \param V_k ...
!> \param qs_env ...
!> \param kpoints ...
!> \param size_lattice_sum ...
!> \param basis_type ...
!> \param ikp_start ...
!> \param ikp_end ...
! **************************************************************************************************
   SUBROUTINE build_2c_coulomb_matrix_kp_dense(V_k, qs_env, kpoints, size_lattice_sum, &
                                               basis_type, ikp_start, ikp_end)
      COMPLEX(KIND=dp), DIMENSION(:, :, :)               :: V_k
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      INTEGER                                            :: size_lattice_sum
      CHARACTER(LEN=*), INTENT(IN)                       :: basis_type
      INTEGER                                            :: ikp_start, ikp_end

      CHARACTER(LEN=*), PARAMETER :: routineN = 'build_2c_coulomb_matrix_kp_dense'

      INTEGER                                            :: factor, handle, x_max, x_min, y_max, &
                                                            y_min, z_max, z_min
      INTEGER, DIMENSION(3)                              :: nkp_grid
      REAL(KIND=dp), DIMENSION(3, 3)                     :: hmat
      TYPE(cell_type), POINTER                           :: cell

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env=qs_env, cell=cell)

      CALL get_factor_and_xyz_min_max(cell, kpoints, size_lattice_sum, factor, hmat, &
                                      x_min, x_max, y_min, y_max, z_min, z_max, nkp_grid)

      CALL lattice_sum_dense(V_k, qs_env, kpoints, basis_type, &
                             x_min, x_max, y_min, y_max, z_min, z_max, ikp_start, ikp_end)

      CALL timestop(handle)

   END SUBROUTINE build_2c_coulomb_matrix_kp_dense

! **************************************************************************************************
!> \brief Adds sum_L exp(ik*L) (P 0 | Q L) to the dense V_PQ(k) for the lattice vectors L within
!>        the given bounds
!> \param V_k ...
!> \param qs_env ...
!> \param kpoints ...
!> \param basis_type ...
!> \param x_min ...
!> \param x_max ...
!> \param y_min ...
!> \param y_max ...
!> \param z_min ...
!> \param z_max ...
!> \param ikp_start ...
!> \param ikp_end ...
!> \par On the k mesh, exp(ik*L) depends on L only modulo 2N (N: mesh size). If every k*N is an
!>      integer (half-integer, shifted mesh), exp(ik*L) changes by +1 (-1) when L moves by N, so L
!>      modulo N suffices. The cells are grouped into such classes, each cell with its sign, and only
!>      occupied classes are kept. With more k points than classes, each rank sums the cells of
!>      its own classes, a transpose gives each rank its columns Q of all classes, the phase sum is one
!>      GEMM per column, and a second transpose brings V_PQ(k) to the owners of k. Communication:
!>      n_bf^2 (N_class + 2 N_k)/N_rank per rank. With fewer k points than classes (e.g. a long direct
!>      sum at a single k), the cells are distributed over all ranks, each rank adds its cells directly
!>      to all k and the N_k matrices are summed.
! **************************************************************************************************
   SUBROUTINE lattice_sum_dense(V_k, qs_env, kpoints, basis_type, &
                                x_min, x_max, y_min, y_max, z_min, z_max, ikp_start, ikp_end)
      COMPLEX(KIND=dp), DIMENSION(:, :, :)               :: V_k
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      CHARACTER(LEN=*), INTENT(IN)                       :: basis_type
      INTEGER, INTENT(IN)                                :: x_min, x_max, y_min, y_max, z_min, &
                                                            z_max, ikp_start, ikp_end

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'lattice_sum_dense'
      REAL(KIND=dp), PARAMETER :: batch_bytes = 64.0_dp*1024.0_dp**2, &
         chunk_bytes = 256.0_dp*1024.0_dp**2, complex_bytes = 2.0_dp*dp_size, fold_eps = 1.0E-8_dp

      COMPLEX(KIND=dp)                                   :: phase
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: recv_complex, send_complex
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: V_part, V_q_cols
      INTEGER :: first_k, handle, handle2, i_cell, i_class, i_own, i_rank, i_x, i_x_inner, &
         i_x_outer, idim, ik, j_y, j_y_inner, j_y_outer, k_z, k_z_inner, k_z_outer, last_k, &
         n_atom, n_batch, n_bf, n_block, n_cells, n_chunk, n_class, n_cols, n_k, num_pe, pos, q_col
      INTEGER, ALLOCATABLE, DIMENSION(:) :: bf_end_from_atom, bf_start_from_atom, class_first, &
         col_first, n_own, recv_counts, recv_displs, send_counts, send_displs
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: cell_s
      INTEGER, DIMENSION(3)                              :: fold_sign, nkp_grid, period
      REAL(KIND=dp)                                      :: arg
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: cell_sign, k_times_n, recv_real, &
                                                            send_real
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: class_ref, cos_phase, im_part, re_part, &
                                                            sin_phase
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: V_cols, V_L, V_own
      REAL(KIND=dp), DIMENSION(3)                        :: vec_L
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(cell_type), POINTER                           :: cell
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env=qs_env, &
                      para_env=para_env, &
                      particle_set=particle_set, &
                      cell=cell, &
                      qs_kind_set=qs_kind_set, &
                      atomic_kind_set=atomic_kind_set)

      CALL get_kpoint_info(kpoints, nkp_grid=nkp_grid)

      CALL get_basis_sizes(qs_env, n_atom, basis_type, bf_start_from_atom, bf_end_from_atom, n_bf)

      ALLOCATE (k_times_n(ikp_end - ikp_start + 1))
      DO idim = 1, 3
         k_times_n(:) = kpoints%xkp(idim, ikp_start:ikp_end)*REAL(nkp_grid(idim), dp)
         period(idim) = 2*nkp_grid(idim)
         fold_sign(idim) = 1
         IF (ALL(ABS(k_times_n - ANINT(k_times_n)) < fold_eps)) THEN
            period(idim) = nkp_grid(idim)
         ELSE IF (ALL(ABS(k_times_n - ANINT(k_times_n - 0.5_dp) - 0.5_dp) < fold_eps)) THEN
            period(idim) = nkp_grid(idim)
            fold_sign(idim) = -1
         END IF
      END DO
      DEALLOCATE (k_times_n)

      ! Cells within the bounds, ordered by their class L mod period; classes without a cell are skipped.
      ! A class has the phase of its reference vector [x_min, y_min, z_min] + (L mod period).
      n_cells = (x_max - x_min + 1)*(y_max - y_min + 1)*(z_max - z_min + 1)
      ALLOCATE (cell_s(3, n_cells), cell_sign(n_cells), class_first(n_cells + 1), &
                class_ref(3, n_cells))
      n_cells = 0
      n_class = 0
      DO i_x_inner = 0, period(1) - 1
         DO j_y_inner = 0, period(2) - 1
            DO k_z_inner = 0, period(3) - 1
               i_cell = n_cells
               DO i_x_outer = x_min, x_max, period(1)
                  DO j_y_outer = y_min, y_max, period(2)
                     DO k_z_outer = z_min, z_max, period(3)
                        i_x = i_x_inner + i_x_outer
                        j_y = j_y_inner + j_y_outer
                        k_z = k_z_inner + k_z_outer
                        IF (i_x > x_max .OR. j_y > y_max .OR. k_z > z_max) CYCLE
                        n_cells = n_cells + 1
                        cell_s(:, n_cells) = [i_x, j_y, k_z]
                        cell_sign(n_cells) = REAL(fold_sign(1)**((i_x_outer - x_min)/period(1))* &
                                                  fold_sign(2)**((j_y_outer - y_min)/period(2))* &
                                                  fold_sign(3)**((k_z_outer - z_min)/period(3)), dp)
                     END DO
                  END DO
               END DO
               IF (n_cells > i_cell) THEN
                  n_class = n_class + 1
                  class_first(n_class) = i_cell + 1
                  class_ref(:, n_class) = REAL([i_x_inner + x_min, j_y_inner + y_min, k_z_inner + z_min], dp)
               END IF
            END DO
         END DO
      END DO
      class_first(n_class + 1) = n_cells + 1

      ! batch_bytes bounds the memory of the summed V_L of one batch [bytes].
      IF (ikp_end - ikp_start + 1 < n_class) THEN
         ! Fewer k points than classes: sum each own cell directly into all k, reduce N_k matrices.
         n_batch = MAX(1, MIN(ikp_end - ikp_start + 1, INT(batch_bytes/(complex_bytes*REAL(n_bf, dp)**2))))
         ALLOCATE (V_L(n_bf, 1, n_bf), V_part(n_bf, n_bf, n_batch))
         DO first_k = ikp_start, ikp_end, n_batch
            last_k = MIN(ikp_end, first_k + n_batch - 1)
            V_part(:, :, :) = z_zero
            DO i_cell = 1, n_cells
               IF (MODULO(i_cell, para_env%num_pe) /= para_env%mepos) CYCLE
               V_L(:, :, :) = 0.0_dp
               vec_L = MATMUL(cell%hmat, REAL(cell_s(:, i_cell), dp))
               CALL add_V_L(V_L(:, 1, :), 1.0_dp, vec_L, n_atom, bf_start_from_atom, bf_end_from_atom, &
                            particle_set, qs_kind_set, atomic_kind_set, basis_type, cell)
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
!$OMP             SHARED(V_part, V_L, kpoints, cell_s, i_cell, first_k, last_k) PRIVATE(ik, arg, phase)
               DO ik = first_k, last_k
                  arg = twopi*DOT_PRODUCT(REAL(cell_s(:, i_cell), dp), kpoints%xkp(1:3, ik))
                  phase = EXP(CMPLX(0.0_dp, arg, KIND=dp))
                  V_part(:, :, ik - first_k + 1) = V_part(:, :, ik - first_k + 1) + phase*V_L(:, 1, :)
               END DO
!$OMP END PARALLEL DO
            END DO
            CALL para_env%sum(V_part(:, :, 1:last_k - first_k + 1))
            DO ik = first_k, last_k
               IF (MODULO(ik, para_env%num_pe) /= para_env%mepos) CYCLE
               V_k(:, :, (ik - 1)/para_env%num_pe + 1) = V_k(:, :, (ik - 1)/para_env%num_pe + 1) + &
                                                         V_part(:, :, ik - first_k + 1)
            END DO
         END DO
         DEALLOCATE (V_L, V_part, cell_s, cell_sign, class_first, class_ref)
         CALL timestop(handle)
         RETURN
      END IF

      ! Rank r owns the classes r + 1, r + 1 + num_pe, ... and the columns col_first(r):col_first(r + 1) - 1.
      num_pe = para_env%num_pe
      ALLOCATE (col_first(0:num_pe), n_own(0:num_pe - 1))
      DO i_rank = 0, num_pe
         col_first(i_rank) = (i_rank*n_bf)/num_pe + 1
      END DO
      DO i_rank = 0, num_pe - 1
         n_own(i_rank) = (n_class - i_rank + num_pe - 1)/num_pe
      END DO
      n_cols = col_first(para_env%mepos + 1) - col_first(para_env%mepos)
      ALLOCATE (V_own(n_bf, n_bf, n_own(para_env%mepos)), source=0.0_dp)
      DO i_own = 1, n_own(para_env%mepos)
         i_class = para_env%mepos + 1 + (i_own - 1)*num_pe
         DO i_cell = class_first(i_class), class_first(i_class + 1) - 1
            vec_L = MATMUL(cell%hmat, REAL(cell_s(:, i_cell), dp))
            CALL add_V_L(V_own(:, :, i_own), cell_sign(i_cell), vec_L, n_atom, &
                         bf_start_from_atom, bf_end_from_atom, particle_set, qs_kind_set, &
                         atomic_kind_set, basis_type, cell)
         END DO
      END DO

      CALL timeset(routineN//"_R_to_k", handle2)
      ! Transpose: each rank receives its columns Q of (P 0 | Q L_class) for all classes.
      ALLOCATE (send_counts(0:num_pe - 1), send_displs(0:num_pe - 1), &
                recv_counts(0:num_pe - 1), recv_displs(0:num_pe - 1))
      DO i_rank = 0, num_pe - 1
         send_counts(i_rank) = n_bf*(col_first(i_rank + 1) - col_first(i_rank))*n_own(para_env%mepos)
         recv_counts(i_rank) = n_bf*n_cols*n_own(i_rank)
      END DO
      send_displs(0) = 0
      recv_displs(0) = 0
      DO i_rank = 1, num_pe - 1
         send_displs(i_rank) = send_displs(i_rank - 1) + send_counts(i_rank - 1)
         recv_displs(i_rank) = recv_displs(i_rank - 1) + recv_counts(i_rank - 1)
      END DO
      ALLOCATE (send_real(SUM(send_counts)), recv_real(SUM(recv_counts)))
      pos = 0
      DO i_rank = 0, num_pe - 1
         n_block = n_bf*(col_first(i_rank + 1) - col_first(i_rank))
         DO i_own = 1, n_own(para_env%mepos)
            send_real(pos + 1:pos + n_block) = &
               RESHAPE(V_own(:, col_first(i_rank):col_first(i_rank + 1) - 1, i_own), [n_block])
            pos = pos + n_block
         END DO
      END DO
      DEALLOCATE (V_own)
      CALL para_env%alltoall(send_real, send_counts, send_displs, recv_real, recv_counts, recv_displs)
      DEALLOCATE (send_real)
      ! V_cols(P, class, Q): the classes of one column Q form the GEMM operand of that column.
      ALLOCATE (V_cols(n_bf, n_class, n_cols))
      pos = 0
      DO i_rank = 0, num_pe - 1
         DO i_own = 1, n_own(i_rank)
            V_cols(:, i_rank + 1 + (i_own - 1)*num_pe, :) = RESHAPE(recv_real(pos + 1:pos + n_bf*n_cols), [n_bf, n_cols])
            pos = pos + n_bf*n_cols
         END DO
      END DO
      DEALLOCATE (recv_real)

      ! Phase sum for chunks of k points; the chunk size is the same on all ranks.
      n_chunk = INT(MIN(REAL(ikp_end - ikp_start + 1, dp), &
                        chunk_bytes/(complex_bytes*REAL(n_bf, dp)*REAL((n_bf + num_pe - 1)/num_pe, dp)), &
                        chunk_bytes/(complex_bytes*REAL(n_class, dp))))
      n_chunk = MAX(1, n_chunk)
      ALLOCATE (cos_phase(n_class, n_chunk), sin_phase(n_class, n_chunk), V_q_cols(n_bf, n_chunk, n_cols))
      DO first_k = ikp_start, ikp_end, n_chunk
         last_k = MIN(ikp_end, first_k + n_chunk - 1)
         n_k = last_k - first_k + 1
         DO ik = first_k, last_k
            DO i_class = 1, n_class
               phase = EXP(CMPLX(0.0_dp, twopi*DOT_PRODUCT(class_ref(:, i_class), kpoints%xkp(1:3, ik)), KIND=dp))
               cos_phase(i_class, ik - first_k + 1) = REAL(phase, KIND=dp)
               sin_phase(i_class, ik - first_k + 1) = AIMAG(phase)
            END DO
         END DO
!$OMP PARALLEL DEFAULT(NONE) &
!$OMP          SHARED(V_cols, cos_phase, sin_phase, V_q_cols, n_bf, n_class, n_cols, n_k) &
!$OMP          PRIVATE(q_col, re_part, im_part)
         ALLOCATE (re_part(n_bf, n_k), im_part(n_bf, n_k))
!$OMP DO SCHEDULE(STATIC)
         DO q_col = 1, n_cols
            CALL dgemm('N', 'N', n_bf, n_k, n_class, 1.0_dp, V_cols(:, :, q_col), n_bf, &
                       cos_phase, n_class, 0.0_dp, re_part, n_bf)
            CALL dgemm('N', 'N', n_bf, n_k, n_class, 1.0_dp, V_cols(:, :, q_col), n_bf, &
                       sin_phase, n_class, 0.0_dp, im_part, n_bf)
            V_q_cols(:, 1:n_k, q_col) = CMPLX(re_part, im_part, KIND=dp)
         END DO
!$OMP END DO
         DEALLOCATE (re_part, im_part)
!$OMP END PARALLEL

         ! Second transpose: the owner of k receives V_PQ(k) for the columns of every rank.
         DO i_rank = 0, num_pe - 1
            send_counts(i_rank) = n_bf*n_cols*COUNT([(MODULO(ik, num_pe) == i_rank, ik=first_k, last_k)])
            recv_counts(i_rank) = n_bf*(col_first(i_rank + 1) - col_first(i_rank))* &
                                  COUNT([(MODULO(ik, num_pe) == para_env%mepos, ik=first_k, last_k)])
         END DO
         DO i_rank = 1, num_pe - 1
            send_displs(i_rank) = send_displs(i_rank - 1) + send_counts(i_rank - 1)
            recv_displs(i_rank) = recv_displs(i_rank - 1) + recv_counts(i_rank - 1)
         END DO
         ALLOCATE (send_complex(SUM(send_counts)), recv_complex(SUM(recv_counts)))
         pos = 0
         DO i_rank = 0, num_pe - 1
            DO ik = first_k, last_k
               IF (MODULO(ik, num_pe) /= i_rank) CYCLE
               send_complex(pos + 1:pos + n_bf*n_cols) = RESHAPE(V_q_cols(:, ik - first_k + 1, :), [n_bf*n_cols])
               pos = pos + n_bf*n_cols
            END DO
         END DO
         CALL para_env%alltoall(send_complex, send_counts, send_displs, recv_complex, recv_counts, recv_displs)
         pos = 0
         DO i_rank = 0, num_pe - 1
            n_block = n_bf*(col_first(i_rank + 1) - col_first(i_rank))
            DO ik = first_k, last_k
               IF (MODULO(ik, num_pe) /= para_env%mepos) CYCLE
               V_k(:, col_first(i_rank):col_first(i_rank + 1) - 1, (ik - 1)/num_pe + 1) = &
                  V_k(:, col_first(i_rank):col_first(i_rank + 1) - 1, (ik - 1)/num_pe + 1) + &
                  RESHAPE(recv_complex(pos + 1:pos + n_block), [n_bf, col_first(i_rank + 1) - col_first(i_rank)])
               pos = pos + n_block
            END DO
         END DO
         DEALLOCATE (send_complex, recv_complex)
      END DO
      CALL timestop(handle2)

      DEALLOCATE (V_cols, V_q_cols, cos_phase, sin_phase, col_first, n_own, send_counts, send_displs, &
                  recv_counts, recv_displs, cell_s, cell_sign, class_first, class_ref)

      CALL timestop(handle)

   END SUBROUTINE lattice_sum_dense

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param n_atom ...
!> \param basis_type ...
!> \param bf_start_from_atom ...
!> \param bf_end_from_atom ...
!> \param n_bf ...
! **************************************************************************************************
   SUBROUTINE get_basis_sizes(qs_env, n_atom, basis_type, bf_start_from_atom, bf_end_from_atom, n_bf)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      INTEGER                                            :: n_atom
      CHARACTER(LEN=*), INTENT(IN)                       :: basis_type
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: bf_start_from_atom, bf_end_from_atom
      INTEGER                                            :: n_bf

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'get_basis_sizes'

      INTEGER                                            :: handle, iatom, ikind, n_kind, nsgf
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: kind_of
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(gto_basis_set_type), POINTER                  :: basis_set_a
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env=qs_env, particle_set=particle_set, &
                      qs_kind_set=qs_kind_set, atomic_kind_set=atomic_kind_set)
      CALL get_atomic_kind_set(atomic_kind_set, kind_of=kind_of)

      n_atom = SIZE(particle_set)
      n_kind = SIZE(qs_kind_set)

      DO ikind = 1, n_kind
         CALL get_qs_kind(qs_kind=qs_kind_set(ikind), basis_set=basis_set_a, &
                          basis_type=basis_type)
         CPASSERT(ASSOCIATED(basis_set_a))
      END DO

      ALLOCATE (bf_start_from_atom(n_atom), bf_end_from_atom(n_atom))

      n_bf = 0
      DO iatom = 1, n_atom
         bf_start_from_atom(iatom) = n_bf + 1
         ikind = kind_of(iatom)
         CALL get_qs_kind(qs_kind=qs_kind_set(ikind), nsgf=nsgf, basis_type=basis_type)
         n_bf = n_bf + nsgf
         bf_end_from_atom(iatom) = n_bf
      END DO

      CALL timestop(handle)

   END SUBROUTINE get_basis_sizes

! **************************************************************************************************
!> \brief Adds factor*(P 0 | Q vec_L) to V_L
!> \param V_L ...
!> \param factor ...
!> \param vec_L ...
!> \param n_atom ...
!> \param bf_start_from_atom ...
!> \param bf_end_from_atom ...
!> \param particle_set ...
!> \param qs_kind_set ...
!> \param atomic_kind_set ...
!> \param basis_type ...
!> \param cell ...
! **************************************************************************************************
   SUBROUTINE add_V_L(V_L, factor, vec_L, n_atom, bf_start_from_atom, bf_end_from_atom, &
                      particle_set, qs_kind_set, atomic_kind_set, basis_type, cell)

      REAL(KIND=dp), DIMENSION(:, :)                     :: V_L
      REAL(KIND=dp), INTENT(IN)                          :: factor
      REAL(KIND=dp), DIMENSION(3)                        :: vec_L
      INTEGER                                            :: n_atom
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: bf_start_from_atom, bf_end_from_atom
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      CHARACTER(LEN=*), INTENT(IN)                       :: basis_type
      TYPE(cell_type), POINTER                           :: cell

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'add_V_L'

      INTEGER                                            :: a_1, a_2, atom_a, atom_b, b_1, b_2, &
                                                            handle, kind_a, kind_b
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: kind_of
      REAL(dp), DIMENSION(3)                             :: ra, rab_L, rb
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: V_L_ab
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: contr_a, contr_b
      TYPE(gto_basis_set_type), POINTER                  :: basis_set_a, basis_set_b

      CALL timeset(routineN, handle)

      CALL get_atomic_kind_set(atomic_kind_set, kind_of=kind_of)

      ! fgamma tabulates F_n(t) on first use, which is not thread safe.
      CALL init_md_ftable(2*basis_lmax(qs_kind_set, basis_type))

      ! Each atom pair owns its block of V_L.
!$OMP PARALLEL DO DEFAULT(NONE) COLLAPSE(2) SCHEDULE(DYNAMIC) &
!$OMP             SHARED(V_L, factor, vec_L, n_atom, bf_start_from_atom, bf_end_from_atom, particle_set, &
!$OMP                    qs_kind_set, basis_type, cell, kind_of) &
!$OMP             PRIVATE(atom_a, atom_b, kind_a, kind_b, basis_set_a, basis_set_b, ra, rb, rab_L, &
!$OMP                     contr_a, contr_b, a_1, a_2, b_1, b_2, V_L_ab)
      DO atom_a = 1, n_atom

         DO atom_b = 1, n_atom

            kind_a = kind_of(atom_a)
            kind_b = kind_of(atom_b)

            CALL get_qs_kind(qs_kind=qs_kind_set(kind_a), basis_set=basis_set_a, &
                             basis_type=basis_type)
            CALL get_qs_kind(qs_kind=qs_kind_set(kind_b), basis_set=basis_set_b, &
                             basis_type=basis_type)

            ra(1:3) = pbc(particle_set(atom_a)%r(1:3), cell)
            rb(1:3) = pbc(particle_set(atom_b)%r(1:3), cell)

            rab_L(1:3) = rb(1:3) - ra(1:3) + vec_L(1:3)

            CALL contraction_matrix_shg(basis_set_a, contr_a)
            CALL contraction_matrix_shg(basis_set_b, contr_b)

            a_1 = bf_start_from_atom(atom_a)
            a_2 = bf_end_from_atom(atom_a)
            b_1 = bf_start_from_atom(atom_b)
            b_2 = bf_end_from_atom(atom_b)

            ALLOCATE (V_L_ab(a_2 - a_1 + 1, b_2 - b_1 + 1))

            CALL int_operators_r12_ab_shg(operator_coulomb, V_L_ab, rab=rab_L, &
                                          fba=basis_set_a, fbb=basis_set_b, &
                                          scona_shg=contr_a, sconb_shg=contr_b, &
                                          calculate_forces=.FALSE.)

            V_L(a_1:a_2, b_1:b_2) = V_L(a_1:a_2, b_1:b_2) + factor*V_L_ab(:, :)

            DEALLOCATE (contr_a, contr_b, V_L_ab)

         END DO

      END DO
!$OMP END PARALLEL DO

      DEALLOCATE (kind_of)

      CALL timestop(handle)

   END SUBROUTINE add_V_L

! **************************************************************************************************
!> \brief Adds the reciprocal Ewald part sum_L exp(ik*L) (P 0 | erf(omega r)/r | Q L) to the dense
!>        V_PQ(k) of the owned k points. If V_k holds the erfc(omega r)/r lattice sum on entry, it
!>        holds the Coulomb matrix on exit.
!> \param V_k ...
!> \param qs_env ...
!> \param local_q Fractional q coordinates in the local order of V_k.
!> \param basis_type ...
!> \param omega range-separation parameter of the Ewald splitting
! **************************************************************************************************
   SUBROUTINE add_ewald_reciprocal(V_k, qs_env, local_q, basis_type, omega)
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: V_k(:, :, :)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      REAL(KIND=dp), INTENT(IN)                          :: local_q(:, :)
      CHARACTER(LEN=*), INTENT(IN)                       :: basis_type
      REAL(KIND=dp), INTENT(IN)                          :: omega

      CHARACTER(LEN=*), PARAMETER :: routineN = 'add_ewald_reciprocal'
      INTEGER, PARAMETER                                 :: n_block = 128

      COMPLEX(KIND=dp), ALLOCATABLE                      :: fourier_basis(:, :), scaled_basis(:, :)
      INTEGER                                            :: bounds(3), handle, idim, ikp_local, ix, &
                                                            iy, iz, n_atom, n_bf, n_col
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: bf_end, bf_start
      REAL(KIND=dp)                                      :: cutoff, p(3), p2, prefactor, q(3), &
                                                            reciprocal(3, 3)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(particle_type), POINTER                       :: particles(:)
      TYPE(qs_kind_type), POINTER                        :: qs_kinds(:)

      CALL timeset(routineN, handle)
      CPASSERT(SIZE(local_q, 1) == 3)
      CPASSERT(SIZE(local_q, 2) == SIZE(V_k, 3))
      IF (SIZE(local_q, 2) == 0) THEN
         CALL timestop(handle)
         RETURN
      END IF

      CALL get_qs_env(qs_env, cell=cell, particle_set=particles, qs_kind_set=qs_kinds)
      CALL get_basis_sizes(qs_env, n_atom, basis_type, bf_start, bf_end, n_bf)
      IF (COUNT(cell%perd /= 0) == 2) THEN
         CALL add_ewald_reciprocal_2d(V_k, qs_env, local_q, basis_type, omega, bf_start, bf_end)
      ELSE
         CPASSERT(COUNT(cell%perd /= 0) == 3)
         reciprocal = twopi*TRANSPOSE(cell%h_inv)
         cutoff = 2.0_dp*omega*SQRT(ewald_tail_exponent + ewald_lmax_margin*basis_lmax(qs_kinds, basis_type))
         ! Each thread handles its own k points of this rank and adds n_block momenta p per GEMM.
!$OMP PARALLEL DEFAULT(NONE) &
!$OMP          SHARED(V_k, local_q, cell, reciprocal, cutoff, omega, &
!$OMP                 particles, qs_kinds, basis_type, bf_start, bf_end, n_bf) &
!$OMP          PRIVATE(ikp_local, q, idim, bounds, ix, iy, iz, p, p2, prefactor, n_col, &
!$OMP                  fourier_basis, scaled_basis)
         ALLOCATE (fourier_basis(n_bf, n_block), scaled_basis(n_bf, n_block))
!$OMP DO SCHEDULE(DYNAMIC)
         DO ikp_local = 1, SIZE(local_q, 2)
            q = local_q(:, ikp_local)
            DO idim = 1, 3
               bounds(idim) = CEILING(cutoff*NORM2(cell%hmat(:, idim))/twopi + ABS(q(idim)))
            END DO
            n_col = 0
            DO ix = -bounds(1), bounds(1)
               DO iy = -bounds(2), bounds(2)
                  DO iz = -bounds(3), bounds(3)
                     p = MATMUL(reciprocal, q + REAL([ix, iy, iz], dp))
                     p2 = SUM(p*p)
                     IF (p2 > cutoff**2) CYCLE
                     n_col = n_col + 1
                     CALL gaussian_basis_fourier(p, particles, qs_kinds, cell, basis_type, &
                                                 bf_start, bf_end, fourier_basis(:, n_col))
                     IF (p2 <= 0.0_dp) THEN
                        prefactor = -pi/(cell%deth*omega**2)
                     ELSE
                        prefactor = fourpi*EXP(-p2/(4.0_dp*omega**2))/(cell%deth*p2)
                     END IF
                     scaled_basis(:, n_col) = prefactor*fourier_basis(:, n_col)
                     IF (n_col == n_block) THEN
                        CALL zgemm('N', 'C', n_bf, n_bf, n_col, z_one, scaled_basis, n_bf, &
                                   fourier_basis, n_bf, z_one, V_k(:, :, ikp_local), n_bf)
                        n_col = 0
                     END IF
                  END DO
               END DO
            END DO
            CALL zgemm('N', 'C', n_bf, n_bf, n_col, z_one, scaled_basis, n_bf, &
                       fourier_basis, n_bf, z_one, V_k(:, :, ikp_local), n_bf)
         END DO
!$OMP END DO
         DEALLOCATE (fourier_basis, scaled_basis)
!$OMP END PARALLEL
      END IF

      CALL timestop(handle)

   END SUBROUTINE add_ewald_reciprocal

! **************************************************************************************************
!> \brief Reciprocal 2D Ewald Coulomb matrix for any pair of periodic cell axes.
!> The momentum perpendicular to their plane is integrated continuously.
!> \param V_k ...
!> \param qs_env ...
!> \param local_q Fractional q coordinates in the local order of V_k.
!> \param basis_type ...
!> \param omega ...
!> \param bf_start ...
!> \param bf_end ...
! **************************************************************************************************
   SUBROUTINE add_ewald_reciprocal_2d(V_k, qs_env, local_q, basis_type, omega, bf_start, bf_end)
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: V_k(:, :, :)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      REAL(KIND=dp), INTENT(IN)                          :: local_q(:, :)
      CHARACTER(LEN=*), INTENT(IN)                       :: basis_type
      REAL(KIND=dp), INTENT(IN)                          :: omega
      INTEGER, INTENT(IN)                                :: bf_start(:), bf_end(:)

      INTEGER, PARAMETER                                 :: n_kz = 192

      COMPLEX(KIND=dp), ALLOCATABLE                      :: f_minus(:), f_plus(:), f_zero(:), &
                                                            left(:, :), right(:, :)
      INTEGER                                            :: free_axis, i_col, ikp_local, inode, ix, &
                                                            iy, n_bf, nx, ny, periodic_axis(2)
      REAL(KIND=dp)                                      :: a1(3), a2(3), area, b1(3), b2(3), &
                                                            cutoff, factor, kz, nodes(n_kz), &
                                                            normal(3), p(3), pnorm, q(3), weight, &
                                                            weights(n_kz)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(particle_type), POINTER                       :: particles(:)
      TYPE(qs_kind_type), POINTER                        :: qs_kinds(:)

      CALL get_qs_env(qs_env, cell=cell, &
                      particle_set=particles, qs_kind_set=qs_kinds)
      CPASSERT(COUNT(cell%perd /= 0) == 2)
      periodic_axis = PACK([1, 2, 3], cell%perd /= 0)
      free_axis = FINDLOC(cell%perd, 0, DIM=1)
      a1 = cell%hmat(:, periodic_axis(1))
      a2 = cell%hmat(:, periodic_axis(2))
      normal = vector_product(a1, a2)
      area = NORM2(normal)
      CPASSERT(area > 0.0_dp)
      normal = normal/area
      b1 = twopi*vector_product(a2, normal)/area
      b2 = twopi*vector_product(normal, a1)/area
      n_bf = SIZE(V_k, 1)
      cutoff = 2.0_dp*omega*SQRT(ewald_tail_exponent + ewald_lmax_margin*basis_lmax(qs_kinds, basis_type))
      ! Legendre nodes and weights on [0, cutoff] for the free momentum.
      CALL gauss_legendre(n_kz, nodes, weights)
      nodes(:) = 0.5_dp*cutoff*(nodes + 1.0_dp)
      weights(:) = 0.5_dp*cutoff*weights
      ! Each thread handles its own k points of this rank and adds all terms of one momentum p
      ! as SUM_i left_i right_i^H in one GEMM.
!$OMP PARALLEL DEFAULT(NONE) &
!$OMP          SHARED(V_k, local_q, free_axis, periodic_axis, cutoff, &
!$OMP                 a1, a2, b1, b2, normal, area, omega, nodes, weights, particles, qs_kinds, cell, basis_type, &
!$OMP                 bf_start, bf_end, n_bf) &
!$OMP          PRIVATE(ikp_local, q, nx, ny, ix, iy, p, pnorm, factor, inode, kz, weight, i_col, &
!$OMP                  f_zero, f_plus, f_minus, left, right)
      ALLOCATE (f_zero(n_bf), f_plus(n_bf), f_minus(n_bf), left(n_bf, 4*n_kz + 1), right(n_bf, 4*n_kz + 1))
!$OMP DO SCHEDULE(DYNAMIC)
      DO ikp_local = 1, SIZE(local_q, 2)
         q = local_q(:, ikp_local)
         IF (ABS(q(free_axis)) > 0.0_dp) THEN
            CPABORT('2D reciprocal transfer has a nonzero nonperiodic component')
         END IF
         nx = CEILING(cutoff*NORM2(a1)/twopi + ABS(q(periodic_axis(1))))
         ny = CEILING(cutoff*NORM2(a2)/twopi + ABS(q(periodic_axis(2))))
         DO ix = -nx, nx
            DO iy = -ny, ny
               p = b1*(q(periodic_axis(1)) + REAL(ix, dp)) + &
                   b2*(q(periodic_axis(2)) + REAL(iy, dp))
               pnorm = NORM2(p)
               IF (pnorm > cutoff) CYCLE
               CALL gaussian_basis_fourier(p, particles, qs_kinds, cell, basis_type, &
                                           bf_start, bf_end, f_zero)
               IF (pnorm <= 0.0_dp) THEN
                  ! As in 3D, the singular 2π/(A p) of p = 0 is left to the Γ correction and
                  ! only the regular remainder of 2π erfc(p/(2ω))/(A p) is kept.
                  factor = -2.0_dp*SQRT(pi)/(area*omega)
               ELSE
                  factor = twopi*ERFC(pnorm/(2.0_dp*omega))/(area*pnorm)
               END IF
               left(:, 1) = factor*f_zero
               right(:, 1) = f_zero
               DO inode = 1, n_kz
                  kz = nodes(inode)
                  CALL gaussian_basis_fourier(p + kz*normal, particles, qs_kinds, cell, &
                                              basis_type, bf_start, bf_end, f_plus)
                  CALL gaussian_basis_fourier(p - kz*normal, particles, qs_kinds, cell, &
                                              basis_type, bf_start, bf_end, f_minus)
                  weight = 2.0_dp*weights(inode)* &
                           EXP(-(pnorm**2 + kz**2)/(4.0_dp*omega**2))/ &
                           (area*(pnorm**2 + kz**2))
                  ! Expand the even-in-kz residual before the outer products.
                  ! Direct subtraction of three large matrices loses precision
                  ! near q=0, where their common denominator is small.
                  ! With d_+- = f_+- - f_0: f_0 (d_+ + d_-)^H + (d_+ + d_-) f_0^H + d_+ d_+^H + d_- d_-^H.
                  i_col = 4*inode - 2
                  right(:, i_col + 2) = f_plus - f_zero
                  right(:, i_col + 3) = f_minus - f_zero
                  right(:, i_col) = right(:, i_col + 2) + right(:, i_col + 3)
                  right(:, i_col + 1) = f_zero
                  left(:, i_col) = weight*f_zero
                  left(:, i_col + 1) = weight*right(:, i_col)
                  left(:, i_col + 2) = weight*right(:, i_col + 2)
                  left(:, i_col + 3) = weight*right(:, i_col + 3)
               END DO
               CALL zgemm('N', 'C', n_bf, n_bf, 4*n_kz + 1, z_one, left, n_bf, right, n_bf, &
                          z_one, V_k(:, :, ikp_local), n_bf)
            END DO
         END DO
      END DO
!$OMP END DO
      DEALLOCATE (f_zero, f_plus, f_minus, left, right)
!$OMP END PARALLEL
   END SUBROUTINE add_ewald_reciprocal_2d

! **************************************************************************************************
!> \brief Adds the reciprocal-space part of the 3D Ewald sum at q = 0 to the local block of a
!>        distributed matrix (no communication), with the G = 0 Fourier coefficient of 1/r omitted:
!>          V_PQ(0) <- V_PQ(0) + (4π/Ω) Σ_{G≠0} e^(−G²/4ω²)/G² ρ_P(G) ρ_Q(G)*
!>                             − π/(Ω ω²) c_P c_Q
!>        with Ω the cell volume, ρ_P(G) the Fourier transform of φ_P and c_P = ρ_P(0). With
!>        Σ_L (P0|erfc(ωr)/r|QL) on entry, the result is the periodic Coulomb matrix without G = 0.
!> \param fm_V distributed n_bf x n_bf matrix V_PQ of the basis `basis_type`, updated in place
!> \param qs_env QS environment, for cell, particles and the basis
!> \param basis_type basis of the matrix, e.g. "RI_AUX"
!> \param omega Ewald splitting parameter ω (1/bohr)
!> \param n_wave number of reciprocal lattice vectors summed (G = 0 and both ±G counted)
! **************************************************************************************************
   SUBROUTINE add_ewald_reciprocal_fm(fm_V, qs_env, basis_type, omega, n_wave)
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_V
      TYPE(qs_environment_type), POINTER                 :: qs_env
      CHARACTER(LEN=*), INTENT(IN)                       :: basis_type
      REAL(KIND=dp), INTENT(IN)                          :: omega
      INTEGER, INTENT(OUT)                               :: n_wave

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'add_ewald_reciprocal_fm'
      INTEGER, PARAMETER                                 :: n_block = 128

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: fourier
      INTEGER                                            :: handle, i_atom, idim, ix, iy, iz, &
                                                            n_atom, n_bf, n_col, ncol_local, &
                                                            nrow_local
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: bf_end, bf_start
      INTEGER, DIMENSION(3)                              :: bounds
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      LOGICAL, ALLOCATABLE, DIMENSION(:)                 :: atom_needed
      REAL(KIND=dp)                                      :: cutoff, p2
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: prefactor
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: cols_ri, p_batch, rows_ri
      REAL(KIND=dp), DIMENSION(3, 3)                     :: reciprocal
      TYPE(cell_type), POINTER                           :: cell
      TYPE(particle_type), DIMENSION(:), POINTER         :: particles
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kinds

      CALL timeset(routineN, handle)

      NULLIFY (cell, particles, qs_kinds)
      CALL get_qs_env(qs_env, cell=cell, particle_set=particles, qs_kind_set=qs_kinds)
      CPASSERT(COUNT(cell%perd /= 0) == 3)
      CALL get_basis_sizes(qs_env, n_atom, basis_type, bf_start, bf_end, n_bf)
      CALL cp_fm_get_info(fm_V, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)

      ! Only the atoms carrying a local row or column need their ρ(G).
      ALLOCATE (atom_needed(n_atom))
      atom_needed(:) = .FALSE.
      DO i_atom = 1, n_atom
         IF (ANY(row_indices(1:nrow_local) >= bf_start(i_atom) .AND. &
                 row_indices(1:nrow_local) <= bf_end(i_atom))) atom_needed(i_atom) = .TRUE.
         IF (ANY(col_indices(1:ncol_local) >= bf_start(i_atom) .AND. &
                 col_indices(1:ncol_local) <= bf_end(i_atom))) atom_needed(i_atom) = .TRUE.
      END DO

      ! b_i = 2π (h⁻¹)ᵀ columns; |G| ≤ cutoff with |n_i| ≤ cutoff |a_i|/2π from n_i = G·a_i/2π.
      reciprocal = twopi*TRANSPOSE(cell%h_inv)
      cutoff = 2.0_dp*omega*SQRT(ewald_tail_exponent + ewald_lmax_margin*basis_lmax(qs_kinds, basis_type))
      DO idim = 1, 3
         bounds(idim) = CEILING(cutoff*NORM2(cell%hmat(:, idim))/twopi)
      END DO

      ! Batches of n_block wave vectors: ρ(G) for all needed basis functions, then the local
      ! rank-2n_block update  V_loc += [Re ρ_rows, Im ρ_rows] diag(w) [Re ρ_cols, Im ρ_cols]ᵀ.
      ALLOCATE (fourier(n_bf, n_block), p_batch(3, n_block), prefactor(n_block))
      ALLOCATE (rows_ri(nrow_local, 2*n_block), cols_ri(ncol_local, 2*n_block))
      n_wave = 0
      n_col = 0
      DO ix = -bounds(1), bounds(1)
         DO iy = -bounds(2), bounds(2)
            DO iz = -bounds(3), bounds(3)
               p_batch(:, n_col + 1) = MATMUL(reciprocal, REAL([ix, iy, iz], dp))
               p2 = SUM(p_batch(:, n_col + 1)**2)
               IF (p2 > cutoff**2) CYCLE
               n_col = n_col + 1
               n_wave = n_wave + 1
               IF (p2 <= 0.0_dp) THEN
                  ! G = 0: the finite remainder −π/(Ω ω²) of the erf part, its 4π/G² omitted.
                  prefactor(n_col) = -pi/(cell%deth*omega**2)
               ELSE
                  ! G ≠ 0: (4π/Ω) exp(−G²/4ω²)/G².
                  prefactor(n_col) = fourpi*EXP(-p2/(4.0_dp*omega**2))/(cell%deth*p2)
               END IF
               IF (n_col == n_block) THEN
                  CALL ewald_flush_batch(n_col)
                  n_col = 0
               END IF
            END DO
         END DO
      END DO
      IF (n_col > 0) CALL ewald_flush_batch(n_col)

      DEALLOCATE (fourier, p_batch, prefactor, rows_ri, cols_ri, atom_needed, bf_start, bf_end)

      CALL timestop(handle)

   CONTAINS

! **************************************************************************************************
!> \brief ρ(G) of the batch for the needed atoms and the local update of fm_V with it,
!>          V_PQ += Σ_i w_i Re(ρ_P(G_i) ρ_Q(G_i)*),   w_i = prefactor(i),
!>        as one local dgemm of inner dimension 2n.
!> \param n number of wave vectors G_i in the batch (columns 1..n of p_batch and prefactor)
! **************************************************************************************************
      SUBROUTINE ewald_flush_batch(n)
         INTEGER, INTENT(IN)                                :: n

         INTEGER                                            :: i, j

!$OMP PARALLEL DO DEFAULT(NONE) SHARED(n, p_batch, particles, qs_kinds, cell, basis_type, bf_start, &
!$OMP                                  bf_end, fourier, atom_needed) PRIVATE(i)
         DO i = 1, n
            CALL gaussian_basis_fourier(p_batch(:, i), particles, qs_kinds, cell, basis_type, &
                                        bf_start, bf_end, fourier(:, i), atom_mask=atom_needed)
         END DO
!$OMP END PARALLEL DO
         ! rows_ri(:, i) = w_i Re ρ_row(G_i), rows_ri(:, n + i) = w_i Im ρ_row(G_i); cols without w.
         DO i = 1, n
            DO j = 1, nrow_local
               rows_ri(j, i) = prefactor(i)*REAL(fourier(row_indices(j), i), dp)
               rows_ri(j, n + i) = prefactor(i)*AIMAG(fourier(row_indices(j), i))
            END DO
            DO j = 1, ncol_local
               cols_ri(j, i) = REAL(fourier(col_indices(j), i), dp)
               cols_ri(j, n + i) = AIMAG(fourier(col_indices(j), i))
            END DO
         END DO
         ! Re(ρ_P ρ_Q*) = Re ρ_P Re ρ_Q + Im ρ_P Im ρ_Q, accumulated into the local block.
         IF (nrow_local > 0 .AND. ncol_local > 0) THEN
            CALL dgemm('N', 'T', nrow_local, ncol_local, 2*n, 1.0_dp, rows_ri, nrow_local, &
                       cols_ri, ncol_local, 1.0_dp, fm_V%local_data, SIZE(fm_V%local_data, 1))
         END IF

      END SUBROUTINE ewald_flush_batch

   END SUBROUTINE add_ewald_reciprocal_fm

! **************************************************************************************************
!> \brief Adds the reciprocal half of the 2D Ewald sum at q = 0 to the local block of a
!>        distributed real matrix, with the singular G = 0 term omitted:
!>          V_PQ(0) <- V_PQ(0) + Re Σ_p [ F_p ρ_P(p) ρ_Q(p)* + Σ_i w_i(p) R_PQ(p, k_i) ]
!>          R_PQ(p,k) = [f_0 (d_+ + d_−)ᴴ + (d_+ + d_−) f_0ᴴ + d_+ d_+ᴴ + d_− d_−ᴴ]_PQ
!>        with F_p = 2π erfc(p/2ω)/(A p), F_0 = −2√π/(A ω), f_0 = ρ(p), d_± = ρ(p ± k n̂) − ρ(p),
!>        p the in-plane reciprocal vectors and k_i the Gauss-Legendre nodes of the free momentum k_z.
!> \param fm_V distributed n_bf x n_bf matrix V_PQ of the basis `basis_type`, updated in place
!> \param qs_env QS environment, for cell, particles and the basis
!> \param basis_type basis of the matrix, e.g. "RI_AUX"
!> \param omega Ewald splitting parameter ω (1/bohr)
!> \param n_wave number of in-plane reciprocal vectors p summed (half plane plus p = 0)
! **************************************************************************************************
   SUBROUTINE add_ewald_reciprocal_2d_fm(fm_V, qs_env, basis_type, omega, n_wave)
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_V
      TYPE(qs_environment_type), POINTER                 :: qs_env
      CHARACTER(LEN=*), INTENT(IN)                       :: basis_type
      REAL(KIND=dp), INTENT(IN)                          :: omega
      INTEGER, INTENT(OUT)                               :: n_wave

      CHARACTER(LEN=*), PARAMETER :: routineN = 'add_ewald_reciprocal_2d_fm'
      ! Gauss-Legendre nodes in k_z on [0, cutoff]; the smooth residual integrand converges
      ! exponentially with their number
      INTEGER, PARAMETER                                 :: n_kz = 64

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: f_minus, f_plus, f_zero
      INTEGER                                            :: free_axis, handle, i_atom, inode, ix, &
                                                            iy, n_atom, n_bf, n_term, &
                                                            ncol_local, nrow_local, nx, ny
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: bf_end, bf_start
      INTEGER, DIMENSION(2)                              :: periodic_axis
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      LOGICAL, ALLOCATABLE, DIMENSION(:)                 :: atom_needed
      REAL(KIND=dp)                                      :: area, cutoff, factor, kz, pnorm, &
                                                            symmetry, weight
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: cols_ri, rows_ri
      REAL(KIND=dp), DIMENSION(3)                        :: a1, a2, b1, b2, normal, p
      REAL(KIND=dp), DIMENSION(n_kz)                     :: nodes, weights
      TYPE(cell_type), POINTER                           :: cell
      TYPE(particle_type), DIMENSION(:), POINTER         :: particles
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kinds

      CALL timeset(routineN, handle)

      NULLIFY (cell, particles, qs_kinds)
      CALL get_qs_env(qs_env, cell=cell, particle_set=particles, qs_kind_set=qs_kinds)
      CPASSERT(COUNT(cell%perd /= 0) == 2)
      CALL get_basis_sizes(qs_env, n_atom, basis_type, bf_start, bf_end, n_bf)
      CALL cp_fm_get_info(fm_V, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)

      ! Atoms whose functions appear in this rank's local rows or columns: only their ρ is needed.
      ALLOCATE (atom_needed(n_atom))
      atom_needed(:) = .FALSE.
      DO i_atom = 1, n_atom
         IF (ANY(row_indices(1:nrow_local) >= bf_start(i_atom) .AND. &
                 row_indices(1:nrow_local) <= bf_end(i_atom))) atom_needed(i_atom) = .TRUE.
         IF (ANY(col_indices(1:ncol_local) >= bf_start(i_atom) .AND. &
                 col_indices(1:ncol_local) <= bf_end(i_atom))) atom_needed(i_atom) = .TRUE.
      END DO

      ! In-plane lattice vectors a_1, a_2, unit normal n̂, layer area A and the in-plane
      ! reciprocal vectors b_i with b_i·a_j = 2π δ_ij.
      periodic_axis = PACK([1, 2, 3], cell%perd /= 0)
      free_axis = FINDLOC(cell%perd, 0, DIM=1)
      CPASSERT(free_axis > 0)
      a1 = cell%hmat(:, periodic_axis(1))
      a2 = cell%hmat(:, periodic_axis(2))
      normal = vector_product(a1, a2)
      area = NORM2(normal)
      CPASSERT(area > 0.0_dp)
      normal = normal/area
      b1 = twopi*vector_product(a2, normal)/area
      b2 = twopi*vector_product(normal, a1)/area

      ! Same Gaussian-tail cutoff as the other reciprocal Ewald sums; Gauss-Legendre on [0, cutoff]
      ! for the free momentum k_z.
      cutoff = 2.0_dp*omega*SQRT(ewald_tail_exponent + ewald_lmax_margin*basis_lmax(qs_kinds, basis_type))
      CALL gauss_legendre(n_kz, nodes, weights)
      nodes(:) = 0.5_dp*cutoff*(nodes + 1.0_dp)
      weights(:) = 0.5_dp*cutoff*weights
      nx = CEILING(cutoff*NORM2(a1)/twopi)
      ny = CEILING(cutoff*NORM2(a2)/twopi)

      ! Per p: 1 head term plus 4 residual terms per k_z node, two real columns each.
      n_term = 1 + 4*n_kz
      ALLOCATE (f_zero(n_bf), f_plus(n_bf), f_minus(n_bf))
      ALLOCATE (rows_ri(nrow_local, 2*n_term), cols_ri(ncol_local, 2*n_term))

      n_wave = 0
      DO iy = 0, ny
         DO ix = -nx, nx
            ! half plane plus the origin: (iy > 0) or (iy = 0 and ix >= 0)
            IF (iy == 0 .AND. ix < 0) CYCLE
            p = b1*REAL(ix, dp) + b2*REAL(iy, dp)
            pnorm = NORM2(p)
            IF (pnorm > cutoff) CYCLE
            n_wave = n_wave + 1
            ! weight 2 for ±p, 1 for p = 0
            symmetry = 2.0_dp
            IF (ix == 0 .AND. iy == 0) symmetry = 1.0_dp

            CALL gaussian_basis_fourier(p, particles, qs_kinds, cell, basis_type, &
                                        bf_start, bf_end, f_zero, atom_mask=atom_needed)
            ! Head at k_z = 0: F_p ρ(p) ρ(p)ᴴ; at p = 0 only the finite part −2√π/(Aω) c cᵀ.
            IF (pnorm <= 0.0_dp) THEN
               factor = -2.0_dp*SQRT(pi)/(area*omega)
            ELSE
               factor = twopi*ERFC(pnorm/(2.0_dp*omega))/(area*pnorm)
            END IF
            CALL add_term(1, symmetry*factor, f_zero, f_zero)

            ! Every node fills its own four column pairs 4i−2 .. 4i+1 of rows_ri/cols_ri, so the
            ! nodes are split over threads; f_± are private work vectors.
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(static) &
!$OMP          PRIVATE(inode, kz, weight, f_plus, f_minus) &
!$OMP          SHARED(nodes, weights, p, normal, particles, qs_kinds, cell, basis_type, &
!$OMP                 bf_start, bf_end, atom_needed, symmetry, pnorm, omega, area, f_zero)
            DO inode = 1, n_kz
               kz = nodes(inode)
               CALL gaussian_basis_fourier(p + kz*normal, particles, qs_kinds, cell, basis_type, &
                                           bf_start, bf_end, f_plus, atom_mask=atom_needed)
               CALL gaussian_basis_fourier(p - kz*normal, particles, qs_kinds, cell, basis_type, &
                                           bf_start, bf_end, f_minus, atom_mask=atom_needed)
               ! w_i(p) = 2 w^GL_i e^(−(p² + k_i²)/4ω²) / (A (p² + k_i²))
               weight = symmetry*2.0_dp*weights(inode)* &
                        EXP(-(pnorm**2 + kz**2)/(4.0_dp*omega**2))/(area*(pnorm**2 + kz**2))
               ! d_± = ρ(p ± k n̂) − ρ(p), expanded before the outer products (the three large
               ! matrices f_± f_±ᴴ − f_0 f_0ᴴ would cancel badly near p = 0)
               f_plus(:) = f_plus - f_zero
               f_minus(:) = f_minus - f_zero
               ! f_0 (d_+ + d_−)ᴴ + (d_+ + d_−) f_0ᴴ + d_+ d_+ᴴ + d_− d_−ᴴ
               CALL add_term(4*inode - 2, weight, f_zero, f_plus + f_minus)
               CALL add_term(4*inode - 1, weight, f_plus + f_minus, f_zero)
               CALL add_term(4*inode, weight, f_plus, f_plus)
               CALL add_term(4*inode + 1, weight, f_minus, f_minus)
            END DO
!$OMP END PARALLEL DO

            ! V_loc += Σ_terms Re(a bᴴ) = rows_ri cols_riᵀ
            IF (nrow_local > 0 .AND. ncol_local > 0) THEN
               CALL dgemm('N', 'T', nrow_local, ncol_local, 2*n_term, 1.0_dp, rows_ri, nrow_local, &
                          cols_ri, ncol_local, 1.0_dp, fm_V%local_data, SIZE(fm_V%local_data, 1))
            END IF
         END DO
      END DO

      DEALLOCATE (f_zero, f_plus, f_minus, rows_ri, cols_ri, atom_needed, bf_start, bf_end)

      CALL timestop(handle)

   CONTAINS

! **************************************************************************************************
!> \brief Store the rank-one term scale · a bᴴ as the two real column pairs (Re, Im) of term i.
!>        rows_ri(:, 2i−1) = s Re a,  rows_ri(:, 2i) = s Im a   (local rows P)
!>        cols_ri(:, 2i−1) = Re b,    cols_ri(:, 2i) = Im b     (local columns Q)
!>        so that the dgemm rows_ri cols_riᵀ adds s Re(a_P b_Q*) for every stored term.
!> \param i_term index i of the term (1 = head, 4·node − 2 .. 4·node + 1 = residual)
!> \param scale real prefactor s
!> \param a left vector (full length, only local rows read)
!> \param b right vector (full length, only local columns read)
! **************************************************************************************************
      SUBROUTINE add_term(i_term, scale, a, b)
         INTEGER, INTENT(IN)                                :: i_term
         REAL(KIND=dp), INTENT(IN)                          :: scale
         COMPLEX(KIND=dp), DIMENSION(:), INTENT(IN)         :: a, b

         INTEGER                                            :: j

         DO j = 1, nrow_local
            rows_ri(j, 2*i_term - 1) = scale*REAL(a(row_indices(j)), dp)
            rows_ri(j, 2*i_term) = scale*AIMAG(a(row_indices(j)))
         END DO
         DO j = 1, ncol_local
            cols_ri(j, 2*i_term - 1) = REAL(b(col_indices(j)), dp)
            cols_ri(j, 2*i_term) = AIMAG(b(col_indices(j)))
         END DO
      END SUBROUTINE add_term

   END SUBROUTINE add_ewald_reciprocal_2d_fm

! **************************************************************************************************
!> \brief Largest angular momentum of a basis type over all kinds.
!> \param qs_kinds ...
!> \param basis_type ...
!> \return ...
! **************************************************************************************************
   FUNCTION basis_lmax(qs_kinds, basis_type) RESULT(lmax)
      TYPE(qs_kind_type), POINTER                        :: qs_kinds(:)
      CHARACTER(LEN=*), INTENT(IN)                       :: basis_type
      INTEGER                                            :: lmax

      INTEGER                                            :: ikind
      TYPE(gto_basis_set_type), POINTER                  :: basis

      lmax = 0
      DO ikind = 1, SIZE(qs_kinds)
         CALL get_qs_kind(qs_kinds(ikind), basis_set=basis, basis_type=basis_type)
         lmax = MAX(lmax, MAXVAL(basis%lmax))
      END DO
   END FUNCTION basis_lmax

! **************************************************************************************************
!> \brief ...
!> \param p ...
!> \param particles ...
!> \param qs_kinds ...
!> \param cell ...
!> \param basis_type ...
!> \param bf_start ...
!> \param bf_end ...
!> \param values ...
!> \param atom_mask (optional) evaluate only the functions of the atoms flagged .TRUE.; the
!>        others are left at zero
! **************************************************************************************************
   SUBROUTINE gaussian_basis_fourier(p, particles, qs_kinds, cell, basis_type, &
                                     bf_start, bf_end, values, atom_mask)
      REAL(KIND=dp), INTENT(IN)                          :: p(3)
      TYPE(particle_type), POINTER                       :: particles(:)
      TYPE(qs_kind_type), POINTER                        :: qs_kinds(:)
      TYPE(cell_type), POINTER                           :: cell
      CHARACTER(LEN=*), INTENT(IN)                       :: basis_type
      INTEGER, INTENT(IN)                                :: bf_start(:), bf_end(:)
      COMPLEX(KIND=dp), INTENT(OUT)                      :: values(:)
      LOGICAL, INTENT(IN), OPTIONAL                      :: atom_mask(:)

      COMPLEX(KIND=dp)                                   :: phase
      COMPLEX(KIND=dp), ALLOCATABLE                      :: moments(:, :), primitive(:)
      INTEGER                                            :: iatom, ico, idim, ikind, il, ipgf, iset, &
                                                            isgf, lmax, ncart, offset
      REAL(KIND=dp)                                      :: alpha, centre(3)
      TYPE(gto_basis_set_type), POINTER                  :: basis

      values = z_zero
      DO iatom = 1, SIZE(particles)
         IF (PRESENT(atom_mask)) THEN
            IF (.NOT. atom_mask(iatom)) CYCLE
         END IF
         ikind = particles(iatom)%atomic_kind%kind_number
         CALL get_qs_kind(qs_kinds(ikind), basis_set=basis, basis_type=basis_type)
         centre = pbc(particles(iatom)%r, cell)
         phase = EXP(gaussi*SUM(p*centre))
         CPASSERT(bf_end(iatom) - bf_start(iatom) + 1 == basis%nsgf)
         DO iset = 1, basis%nset
            lmax = basis%lmax(iset)
            ncart = ncoset(lmax)
            ALLOCATE (moments(0:lmax, 3), primitive(ncart*basis%npgf(iset)))
            primitive = z_zero
            DO ipgf = 1, basis%npgf(iset)
               alpha = basis%zet(ipgf, iset)
               DO idim = 1, 3
                  moments(0, idim) = SQRT(pi/alpha)*EXP(-p(idim)**2/(4.0_dp*alpha))
                  IF (lmax > 0) moments(1, idim) = gaussi*p(idim)*moments(0, idim)/(2.0_dp*alpha)
                  DO il = 2, lmax
                     moments(il, idim) = (gaussi*p(idim)*moments(il - 1, idim) + &
                                          REAL(il - 1, dp)*moments(il - 2, idim))/(2.0_dp*alpha)
                  END DO
               END DO
               DO ico = ncoset(basis%lmin(iset) - 1) + 1, ncart
                  primitive((ipgf - 1)*ncart + ico) = &
                     moments(indco(1, ico), 1)*moments(indco(2, ico), 2)*moments(indco(3, ico), 3)
               END DO
            END DO
            offset = basis%first_sgf(1, iset)
            DO isgf = offset, offset + basis%nsgf_set(iset) - 1
               values(bf_start(iatom) + isgf - 1) = &
                  phase*SUM(basis%sphi(1:SIZE(primitive), isgf)*primitive)
            END DO
            DEALLOCATE (moments, primitive)
         END DO
      END DO
   END SUBROUTINE gaussian_basis_fourier

END MODULE kpoint_coulomb_2c
