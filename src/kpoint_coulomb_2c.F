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
   USE ISO_C_BINDING,                   ONLY: C_ASSOCIATED,&
                                              C_LOC,&
                                              C_NULL_PTR,&
                                              C_PTR,&
                                              C_SIZE_T
   USE atomic_kind_types,               ONLY: atomic_kind_type,&
                                              get_atomic_kind_set
   USE basis_set_types,                 ONLY: gto_basis_set_type
   USE cell_types,                      ONLY: cell_type,&
                                              get_cell,&
                                              pbc
   USE constants_operator,              ONLY: operator_coulomb
   USE cp_array_utils,                  ONLY: cp_2d_r_p_type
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
                                              dp_size,&
                                              int_8
   USE kpoint_types,                    ONLY: get_kpoint_info,&
                                              kpoint_type
   USE local_gemm_api,                  ONLY: LOCAL_GEMM_PU_GPU,&
                                              local_gemm_ctxt_type,&
                                              local_gemm_ewald_available
   USE mathconstants,                   ONLY: euler,&
                                              fourpi,&
                                              gaussi,&
                                              pi,&
                                              twopi,&
                                              z_one,&
                                              z_zero
   USE mathlib,                         ONLY: expint,&
                                              gauss_legendre,&
                                              vector_product
   USE message_passing,                 ONLY: mp_para_env_type
   USE offload_api,                     ONLY: offload_activate_chosen_device,&
                                              offload_device_d2h,&
                                              offload_device_free,&
                                              offload_device_h2d,&
                                              offload_device_malloc,&
                                              offload_device_zero,&
                                              offload_mem_info
   USE omp_lib,                         ONLY: omp_in_parallel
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
             add_ewald_reciprocal, ewald_reciprocal_forces_stress

   INTERFACE add_ewald_reciprocal
      MODULE PROCEDURE add_ewald_dense, add_ewald_reciprocal_fm
   END INTERFACE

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
      INTEGER, DIMENSION(3)                              :: extent, hi, lo, periodic

      CALL timeset(routineN, handle)

      CALL get_kpoint_info(kpoints, nkp_grid=nkp_grid, nkp=nkp)
      CALL get_cell(cell=cell, h=hmat, periodic=periodic)

      CPASSERT(ALL(periodic /= 0 .OR. nkp_grid == 1))
      ! SIZE_LATTICE_SUM uses the first mesh dimension to scale the image box in all directions.
      factor = (2 + MODULO(nkp_grid(1), 2))**(size_lattice_sum - 1)
      extent = factor*nkp_grid
      lo = -((extent - MODULO(nkp_grid, 2))/2)*periodic
      hi = ((extent - 1)/2)*periodic
      x_min = lo(1)
      x_max = hi(1)
      y_min = lo(2)
      y_max = hi(2)
      z_min = lo(3)
      z_max = hi(3)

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
!> \param without_q_plus_G_zero leave out the finite term -π/(Ω ω²) of q + G = 0 (default: kept)
!> \param contraction Atom-local reference-to-optimized basis transformations.
! **************************************************************************************************
   SUBROUTINE add_ewald_dense(V_k, qs_env, local_q, basis_type, omega, without_q_plus_G_zero, contraction)
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: V_k(:, :, :)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      REAL(KIND=dp), INTENT(IN)                          :: local_q(:, :)
      CHARACTER(LEN=*), INTENT(IN)                       :: basis_type
      REAL(KIND=dp), INTENT(IN)                          :: omega
      LOGICAL, INTENT(IN), OPTIONAL                      :: without_q_plus_G_zero
      TYPE(cp_2d_r_p_type), INTENT(IN), OPTIONAL         :: contraction(:)

      CPASSERT(SIZE(local_q, 1) == 3 .AND. SIZE(local_q, 2) == SIZE(V_k, 3))
      IF (SIZE(V_k, 3) == 0) RETURN
      CALL sum_ewald_reciprocal(qs_env, basis_type, omega, local_q, V_k=V_k, &
                                without_q_plus_G_zero=without_q_plus_G_zero, contraction=contraction)
   END SUBROUTINE add_ewald_dense

! **************************************************************************************************
!> \brief Add the reciprocal Gamma matrix directly to the locally owned rows and columns.
!> \param fm_V distributed matrix
!> \param qs_env QS environment
!> \param basis_type basis of the matrix
!> \param omega Ewald parameter
! **************************************************************************************************
   SUBROUTINE add_ewald_reciprocal_fm(fm_V, qs_env, basis_type, omega)
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_V
      TYPE(qs_environment_type), POINTER                 :: qs_env
      CHARACTER(LEN=*), INTENT(IN)                       :: basis_type
      REAL(KIND=dp), INTENT(IN)                          :: omega

      REAL(KIND=dp), PARAMETER                           :: gamma_q(3, 1) = 0.0_dp

      CALL sum_ewald_reciprocal(qs_env, basis_type, omega, gamma_q, fm_V=fm_V)
   END SUBROUTINE add_ewald_reciprocal_fm

! **************************************************************************************************
!> \brief Reciprocal Coulomb sum in one, two or three periodic directions. Split each Fourier
!>        product into the analytic charge term and the even residual in the free directions.
!>        The wire uses E1(p^2/(4 omega^2))/L and the slab uses 2 pi erfc(p/(2 omega))/(A p).
!>        Each q owner updates its dense matrix. At Gamma an FM owner updates just its local block.
!> \param qs_env QS environment
!> \param basis_type basis for the matrix
!> \param omega Ewald parameter
!> \param local_q fractional wave vectors (one zero vector for an FM matrix)
!> \param V_k locally owned complex matrices
!> \param fm_V distributed real matrix at Gamma
!> \param without_q_plus_G_zero leave out the term of q + G = 0 (3D only, default: kept)
!> \param contraction Atom-local reference-to-optimized basis transformations.
! **************************************************************************************************
   SUBROUTINE sum_ewald_reciprocal(qs_env, basis_type, omega, local_q, V_k, fm_V, &
                                   without_q_plus_G_zero, contraction)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      CHARACTER(LEN=*), INTENT(IN)                       :: basis_type
      REAL(KIND=dp), INTENT(IN)                          :: omega, local_q(:, :)
      COMPLEX(KIND=dp), INTENT(INOUT), OPTIONAL, TARGET  :: V_k(:, :, :)
      TYPE(cp_fm_type), INTENT(IN), OPTIONAL             :: fm_V
      LOGICAL, INTENT(IN), OPTIONAL                      :: without_q_plus_G_zero
      TYPE(cp_2d_r_p_type), OPTIONAL, INTENT(IN)         :: contraction(:)

      TYPE atom_transform
         COMPLEX(KIND=dp), ALLOCATABLE :: U(:, :)
      END TYPE atom_transform
      TYPE column_pairs
         COMPLEX(KIND=dp), ALLOCATABLE :: ref_left(:, :), ref_right(:, :)
         COMPLEX(KIND=dp), ALLOCATABLE :: left(:, :), right(:, :)
         REAL(KIND=dp), ALLOCATABLE    :: rows(:, :), cols(:, :), delta(:, :)
      END TYPE column_pairs

      CHARACTER(LEN=*), PARAMETER :: routineN = 'sum_ewald_reciprocal'
      TYPE(atom_transform), ALLOCATABLE :: transforms(:)
      INTEGER :: axis(3), handle, i, iq, lmax, natom, nb, nc, ndim, nr, nangle, nrad, batch_size
      INTEGER, ALLOCATABLE :: bf_start(:), bf_end(:)
      INTEGER, DIMENSION(:), POINTER :: row_indices, col_indices
      LOGICAL, ALLOCATABLE :: atom_needed(:)
      LOGICAL :: paired_q(SIZE(local_q, 2))
      LOGICAL :: distributed, parallel_terms, q_plus_G_zero_kept
      TYPE(local_gemm_ctxt_type) :: gemm_ctx
      TYPE(C_PTR) :: accumulator
      INTEGER(KIND=C_SIZE_T) :: column_bytes, matrix_bytes, panel_bytes
      INTEGER(KIND=int_8) :: available, total
      REAL(KIND=dp) :: a(3, 3), b(3, 3), normal(3), tangent(3), origin(3), low(3), high(3), &
                       angle, coord(3), cutoff, measure, span
      REAL(KIND=dp), ALLOCATABLE :: directions(:, :), nodes(:), weights(:)
      TYPE(cell_type), POINTER :: cell
      TYPE(particle_type), POINTER :: particles(:)
      TYPE(qs_kind_type), POINTER :: qs_kinds(:)

      CALL timeset(routineN, handle)
      CPASSERT(omega > 0.0_dp)
      CALL get_qs_env(qs_env, cell=cell, particle_set=particles, qs_kind_set=qs_kinds)
      CALL get_basis_sizes(qs_env, natom, basis_type, bf_start, bf_end, nb)
      ndim = COUNT(cell%perd /= 0)
      CPASSERT(ndim >= 1 .AND. ndim <= 3)
      axis(1:ndim) = PACK([1, 2, 3], cell%perd /= 0)
      a = 0.0_dp
      a(:, 1:ndim) = cell%hmat(:, axis(1:ndim))
      b = 0.0_dp
      distributed = PRESENT(fm_V)
      q_plus_G_zero_kept = .TRUE.
      IF (PRESENT(without_q_plus_G_zero)) q_plus_G_zero_kept = .NOT. without_q_plus_G_zero
      CPASSERT(q_plus_G_zero_kept .OR. ndim == 3)
      nr = nb
      nc = nb
      IF (distributed) THEN
         CALL cp_fm_get_info(fm_V, nrow_local=nr, ncol_local=nc, row_indices=row_indices, col_indices=col_indices)
         IF (nr == 0 .OR. nc == 0) THEN
            CALL timestop(handle)
            RETURN
         END IF
         ALLOCATE (atom_needed(SIZE(particles)))
         DO i = 1, natom
            atom_needed(i) = ANY(row_indices(1:nr) >= bf_start(i) .AND. row_indices(1:nr) <= bf_end(i)) .OR. &
                             ANY(col_indices(1:nc) >= bf_start(i) .AND. col_indices(1:nc) <= bf_end(i))
         END DO
      ELSE IF (PRESENT(contraction)) THEN
         ALLOCATE (transforms(natom))
         nr = 0
         DO i = 1, natom
            CPASSERT(SIZE(contraction(i)%array, 1) == bf_end(i) - bf_start(i) + 1)
            ALLOCATE (transforms(i)%U, SOURCE=CMPLX(contraction(i)%array, 0.0_dp, KIND=dp))
            nr = nr + SIZE(contraction(i)%array, 2)
         END DO
         nc = nr
         CPASSERT(SIZE(V_k, 1) == nr .AND. SIZE(V_k, 2) == nc)
      END IF
      lmax = basis_lmax(qs_kinds, basis_type)
      cutoff = 2.0_dp*omega*SQRT(ewald_tail_exponent + ewald_lmax_margin*REAL(lmax, dp))
      batch_size = MERGE(64, 192, distributed)
      IF (ndim == 3) THEN
         measure = cell%deth
         b = twopi*TRANSPOSE(cell%h_inv)
         batch_size = 128
         nrad = 0
         nangle = 0
      ELSE IF (ndim == 2) THEN
         normal = vector_product(a(:, 1), a(:, 2))
         measure = NORM2(normal)
         CPASSERT(measure > 0.0_dp)
         normal = normal/measure
         b(:, 1) = twopi*vector_product(a(:, 2), normal)/measure
         b(:, 2) = twopi*vector_product(normal, a(:, 1))/measure
         nrad = batch_size
         nangle = 1
         ALLOCATE (directions(3, 1))
         directions(:, 1) = normal
      ELSE
         measure = NORM2(a(:, 1))
         CPASSERT(measure > 0.0_dp)
         normal = a(:, 1)/measure
         b(:, 1) = twopi*normal/measure
         tangent = 0.0_dp
         tangent(MINLOC(ABS(normal), DIM=1)) = 1.0_dp
         tangent = vector_product(normal, tangent)
         tangent = tangent/NORM2(tangent)
         ! On a transverse ring the phase oscillates by up to k times the transverse diameter.
         origin = particles(1)%r
         low = 0.0_dp
         high = 0.0_dp
         DO i = 1, SIZE(particles)
            coord = particles(i)%r - origin
            coord = coord - DOT_PRODUCT(coord, normal)*normal
            low = MIN(low, coord)
            high = MAX(high, coord)
         END DO
         span = NORM2(high - low)
         nangle = MAX(16, CEILING(cutoff*span) + lmax + 16)
         nrad = MAX(96, CEILING(cutoff*span) + 2*lmax + 32)
         ALLOCATE (directions(3, nangle))
         DO i = 1, nangle
            angle = pi*REAL(i - 1, dp)/REAL(nangle, dp)
            directions(:, i) = COS(angle)*tangent + SIN(angle)*vector_product(normal, tangent)
         END DO
      END IF
      IF (ndim < 3) THEN
         ALLOCATE (nodes(nrad), weights(nrad))
         CALL gauss_legendre(nrad, nodes, weights)
         nodes(:) = 0.5_dp*(nodes + 1.0_dp)
         weights(:) = 0.5_dp*weights
      END IF

      ! A dense 3D batch may contain just one local q point. Parallelize its G vectors
      ! as at Gamma, without starting an outer OpenMP team for a single iteration.
      parallel_terms = distributed .OR. (ndim == 3 .AND. SIZE(local_q, 2) == 1)
      accumulator = C_NULL_PTR
      paired_q = .FALSE.
      ! Only exact half-grid transfers map the reciprocal lattice onto itself under p -> -p.
      IF (ndim == 3 .AND. ALLOCATED(transforms)) paired_q = ALL(2*local_q == ANINT(2*local_q), DIM=1)
      IF (ndim == 3 .AND. ALLOCATED(transforms) .AND. PRESENT(V_k) .AND. nr >= 512 .AND. &
          SIZE(local_q, 2) > 0 .AND. .NOT. omp_in_parallel()) THEN
         IF (local_gemm_ewald_available() .AND. IS_CONTIGUOUS(V_k)) THEN
            column_bytes = INT(nr, C_SIZE_T)*dp_size
            ! A batch of only self-conjugate q points needs just the real increment.
            matrix_bytes = column_bytes*nr
            IF (.NOT. ALL(paired_q)) matrix_bytes = 2*matrix_bytes
            panel_bytes = 2*column_bytes*batch_size
            CALL offload_activate_chosen_device()
            CALL offload_mem_info(available, total)
            IF (matrix_bytes + 2*panel_bytes <= available/2) THEN
               accumulator = offload_device_malloc(matrix_bytes)
            END IF
         END IF
      END IF
      ! One owner of the device matrix. Parallelize Fourier columns within a q point.
      IF (C_ASSOCIATED(accumulator)) THEN
         CALL gemm_ctx%create(LOCAL_GEMM_PU_GPU, timing=.FALSE.)
         parallel_terms = .TRUE.
         DO iq = 1, SIZE(local_q, 2)
            CALL accumulate_q(iq)
         END DO
         CALL gemm_ctx%destroy()
         CALL offload_device_free(accumulator)
         CALL timestop(handle)
         RETURN
      END IF
      IF (parallel_terms) THEN
         CALL accumulate_q(1)
      ELSE
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) SHARED(local_q) PRIVATE(iq)
         DO iq = 1, SIZE(local_q, 2)
            CALL accumulate_q(iq)
         END DO
!$OMP END PARALLEL DO
      END IF
      CALL timestop(handle)

   CONTAINS

! **************************************************************************************************
!> \brief Accumulate the reciprocal Ewald contribution for one local q point.
!> \param iq index in local_q
! **************************************************************************************************
      RECURSIVE SUBROUTINE accumulate_q(iq)
         INTEGER, INTENT(IN)                                :: iq

         COMPLEX(KIND=dp), ALLOCATABLE                      :: f0(:), minus(:), plus(:)
         INTEGER                                            :: count_nodes, first, ia, ir, ix, iy, &
                                                               iz, j, n(3), nt, slot
         LOGICAL                                            :: paired
         REAL(KIND=dp)                                      :: factors(128), head, k, p(3), p2, &
                                                               pnorm, q(3), scale, sym, t, umax, &
                                                               w, waves(3, 128)
         TYPE(column_pairs), TARGET                         :: pairs

         IF (ANY(ABS(local_q(:, iq)) > 0.0_dp .AND. cell%perd == 0)) THEN
            CPABORT("Transfer along a nonperiodic direction")
         END IF
         q = 0.0_dp
         q(1:ndim) = local_q(axis(1:ndim), iq)
         paired = paired_q(iq)
         n = CEILING(cutoff*NORM2(a, DIM=1)/twopi + ABS(q))
         nt = MERGE(batch_size, 4*batch_size + 1, ndim == 3)
         IF (distributed) THEN
            ALLOCATE (pairs%rows(nr, 2*nt), pairs%cols(nc, 2*nt))
         ELSE
            ALLOCATE (pairs%right(nr, nt))
            IF (paired) THEN
               ALLOCATE (pairs%rows(nr, 2*nt), pairs%cols(nr, 2*nt))
               IF (.NOT. C_ASSOCIATED(accumulator)) ALLOCATE (pairs%delta(nr, MIN(nr, 2*nt)))
            ELSE
               ALLOCATE (pairs%left(nr, nt))
            END IF
            IF (ALLOCATED(transforms)) THEN
               ALLOCATE (pairs%ref_right(nb, nt))
               IF (ndim < 3) ALLOCATE (pairs%ref_left(nb, nt))
            END IF
         END IF
         ALLOCATE (f0(nb), plus(nb), minus(nb))
         IF (ndim == 3) THEN
            IF (paired .AND. C_ASSOCIATED(accumulator)) THEN
               CALL offload_device_zero(accumulator, column_bytes*nr)
            ELSE IF (C_ASSOCIATED(accumulator)) THEN
               CALL offload_device_h2d(accumulator, C_LOC(V_k(1, 1, iq)), matrix_bytes)
            END IF
            ! Collect the G vectors inside the sphere and update the matrix in panels.
            nt = 0
            DO ix = -n(1), n(1)
               DO iy = -n(2), n(2)
                  DO iz = -n(3), n(3)
                     IF (paired) THEN
                        IF (ix + q(1) < 0.0_dp) CYCLE
                        IF (ix + q(1) == 0.0_dp) THEN
                           IF (iy + q(2) < 0.0_dp) CYCLE
                           IF (iy + q(2) == 0.0_dp .AND. iz + q(3) < 0.0_dp) CYCLE
                        END IF
                     END IF
                     p = MATMUL(b, q + REAL([ix, iy, iz], dp))
                     p2 = DOT_PRODUCT(p, p)
                     IF (p2 <= cutoff**2 .AND. (p2 > 0.0_dp .OR. q_plus_G_zero_kept)) THEN
                        nt = nt + 1
                        waves(:, nt) = p
                        IF (p2 <= 0.0_dp) THEN
                           factors(nt) = -pi/(measure*omega**2)
                        ELSE
                           factors(nt) = fourpi*EXP(-p2/(4.0_dp*omega**2))/(measure*p2)
                           IF (paired) factors(nt) = 2.0_dp*factors(nt)
                        END IF
                     END IF
                     IF (nt < batch_size .AND. ANY([ix, iy, iz] /= n)) CYCLE
                     IF (nt == 0) CYCLE
!$OMP PARALLEL DO IF(parallel_terms) DEFAULT(NONE) SHARED(nt, waves, factors, particles, qs_kinds, cell, &
!$OMP           basis_type, bf_start, bf_end, atom_needed, pairs) PRIVATE(j, plus)
                     DO j = 1, nt
                        CALL gaussian_basis_fourier(waves(:, j), particles, qs_kinds, cell, basis_type, &
                                                    bf_start, bf_end, plus, atom_needed)
                        CALL add_term(pairs, j, factors(j), plus, plus)
                     END DO
!$OMP END PARALLEL DO
                     CALL ewald_flush_batch(pairs, nt, iq, factors)
                     nt = 0
                  END DO
               END DO
            END DO
            IF (paired .AND. C_ASSOCIATED(accumulator)) THEN
               ! Reuse a panel for the real increment. The input may have a nonzero imaginary part.
               DO first = 1, nr, SIZE(pairs%rows, 2)
                  nt = MIN(SIZE(pairs%rows, 2), nr - first + 1)
                  CALL offload_device_d2h(C_LOC(pairs%rows(1, 1)), accumulator, &
                                          column_bytes*(first - 1), column_bytes*nt)
                  DO j = 1, nt
                     V_k(:, first + j - 1, iq) = V_k(:, first + j - 1, iq) + pairs%rows(:, j)
                  END DO
               END DO
            ELSE IF (C_ASSOCIATED(accumulator)) THEN
               CALL offload_device_d2h(C_LOC(V_k(1, 1, iq)), accumulator, 0_C_SIZE_T, matrix_bytes)
            END IF
            RETURN
         END IF
         DO iy = -n(2), n(2)
            DO ix = -n(1), n(1)
               ! At Gamma the conjugate wave gives the same real matrix contribution.
               IF (distributed .AND. (iy < 0 .OR. (iy == 0 .AND. ix < 0))) CYCLE
               p = b(:, 1)*(q(1) + REAL(ix, dp)) + b(:, 2)*(q(2) + REAL(iy, dp))
               pnorm = NORM2(p)
               IF (pnorm > cutoff) CYCLE
               sym = 1.0_dp
               IF (distributed .AND. pnorm > 0.0_dp) sym = 2.0_dp
               p2 = pnorm**2
               IF (ndim == 2) THEN
                  IF (pnorm <= 0.0_dp) THEN
                     head = -2.0_dp*SQRT(pi)/(measure*omega)
                  ELSE
                     head = twopi*ERFC(pnorm/(2.0_dp*omega))/(measure*pnorm)
                  END IF
               ELSE
                  ! Subtract -2 log(2 |sin(q L/2)|)/L in the charged channel only.
                  IF (pnorm <= 0.0_dp) THEN
                     head = (2.0_dp*LOG(2.0_dp*omega*measure) - euler)/measure
                  ELSE
                     head = expint(1, p2/(4.0_dp*omega**2))/measure
                  END IF
               END IF
               CALL gaussian_basis_fourier(p, particles, qs_kinds, cell, basis_type, bf_start, bf_end, f0, atom_needed)
               scale = 1.0_dp
               umax = 0.0_dp
               IF (ndim == 1) THEN
                  ! k = scale sinh(u) resolves the radial denominator near the origin.
                  scale = MAX(pnorm, cutoff/(64.0_dp*REAL(nrad, dp)))
                  umax = ASINH(cutoff/scale)
               END IF
               DO first = 1, nangle*nrad, batch_size
                  count_nodes = MIN(batch_size, nangle*nrad - first + 1)
                  nt = 4*count_nodes
                  IF (first == 1) THEN
                     nt = nt + 1
                     CALL add_term(pairs, nt, sym*head, f0, f0)
                  END IF
!$OMP PARALLEL DO IF(distributed) DEFAULT(NONE) SCHEDULE(STATIC) &
!$OMP    SHARED(count_nodes, first, nrad, nodes, weights, directions, p, p2, ndim, measure, omega, &
!$OMP           cutoff, sym, scale, umax, nangle, particles, qs_kinds, cell, basis_type, bf_start, &
!$OMP           bf_end, atom_needed, f0, pairs) PRIVATE(ir, ia, j, k, w, t, slot, plus, minus)
                  DO j = 1, count_nodes
                     ir = MODULO(first + j - 2, nrad) + 1
                     ia = (first + j - 2)/nrad + 1
                     IF (ndim == 2) THEN
                        k = cutoff*nodes(ir)
                        w = 2.0_dp*sym*cutoff*weights(ir)/(measure*(p2 + k*k))
                     ELSE
                        t = umax*nodes(ir)
                        k = scale*SINH(t)
                        w = sym*weights(ir)*umax*scale*COSH(t)*k/((p2 + k*k)*measure*REAL(nangle, dp))
                     END IF
                     w = w*EXP(-(p2 + k*k)/(4.0_dp*omega**2))
                     CALL gaussian_basis_fourier(p + k*directions(:, ia), particles, qs_kinds, cell, basis_type, &
                                                 bf_start, bf_end, plus, atom_needed)
                     CALL gaussian_basis_fourier(p - k*directions(:, ia), particles, qs_kinds, cell, basis_type, &
                                                 bf_start, bf_end, minus, atom_needed)
                     ! Expand the paired residual about f0 before forming outer products.
                     plus(:) = plus - f0
                     minus(:) = minus - f0
                     slot = 4*j - 3
                     CALL add_term(pairs, slot + 2, w, plus, plus)
                     CALL add_term(pairs, slot + 3, w, minus, minus)
                     plus(:) = plus + minus
                     CALL add_term(pairs, slot, w, f0, plus)
                     CALL add_term(pairs, slot + 1, w, plus, f0)
                  END DO
!$OMP END PARALLEL DO
                  CALL ewald_flush_batch(pairs, nt, iq)
               END DO
            END DO
         END DO

      END SUBROUTINE accumulate_q

! **************************************************************************************************
!> \brief Store one weighted outer product in the panels for the selected matrix layout.
!> \param pairs batch of column pairs
!> \param j term index
!> \param weight factor multiplying the product
!> \param x left vector
!> \param y conjugate right vector
! **************************************************************************************************
      PURE SUBROUTINE add_term(pairs, j, weight, x, y)
         TYPE(column_pairs), INTENT(INOUT)                  :: pairs
         INTEGER, INTENT(IN)                                :: j
         REAL(KIND=dp), INTENT(IN)                          :: weight
         COMPLEX(KIND=dp), INTENT(IN)                       :: x(:), y(:)

         IF (distributed) THEN
            pairs%rows(:, 2*j - 1) = weight*REAL(x(row_indices(1:nr)), dp)
            pairs%rows(:, 2*j) = weight*AIMAG(x(row_indices(1:nr)))
            pairs%cols(:, 2*j - 1) = REAL(y(col_indices(1:nc)), dp)
            pairs%cols(:, 2*j) = AIMAG(y(col_indices(1:nc)))
         ELSE IF (ALLOCATED(pairs%ref_right)) THEN
            pairs%ref_right(:, j) = y
            IF (ALLOCATED(pairs%ref_left)) pairs%ref_left(:, j) = weight*x
         ELSE
            pairs%left(:, j) = CMPLX(weight*REAL(x, dp), weight*AIMAG(x), KIND=dp)
            pairs%right(:, j) = y
         END IF
      END SUBROUTINE add_term

! **************************************************************************************************
!> \brief Project a panel of Fourier vectors before forming their outer products.
!> \param ref Reference basis vectors, one per column
!> \param opt Contracted vectors in atom order
!> \param nt Number of columns in the current panel
! **************************************************************************************************
      SUBROUTINE contract_panel(ref, opt, nt)
         COMPLEX(KIND=dp), INTENT(IN)                       :: ref(nb, *)
         COMPLEX(KIND=dp), INTENT(OUT)                      :: opt(nr, *)
         INTEGER, INTENT(IN)                                :: nt

         INTEGER                                            :: atom, first, nopt, nref

         first = 1
         DO atom = 1, natom
            nref = SIZE(transforms(atom)%U, 1)
            nopt = SIZE(transforms(atom)%U, 2)
            CALL zgemm('T', 'N', nopt, nt, nref, z_one, transforms(atom)%U, nref, &
                       ref(bf_start(atom), 1), nb, z_zero, opt(first, 1), nr)
            first = first + nopt
         END DO
      END SUBROUTINE contract_panel

! **************************************************************************************************
!> \brief Apply the n assembled rank-one terms to the selected matrix.
!> \param pairs column panels
!> \param nt number of terms
!> \param iq owned matrix
!> \param factors In 3D both factors use the same Fourier vector, up to this weight.
! **************************************************************************************************
      SUBROUTINE ewald_flush_batch(pairs, nt, iq, factors)
         TYPE(column_pairs), INTENT(INOUT)                  :: pairs
         INTEGER, INTENT(IN)                                :: nt, iq
         REAL(KIND=dp), INTENT(IN), OPTIONAL                :: factors(:)

         INTEGER                                            :: first, j, last, width

         IF (distributed) THEN
            CALL dgemm('N', 'T', nr, nc, 2*nt, 1.0_dp, pairs%rows, nr, pairs%cols, nc, &
                       1.0_dp, fm_V%local_data, SIZE(fm_V%local_data, 1))
         ELSE
            IF (ALLOCATED(transforms)) THEN
               CALL contract_panel(pairs%ref_right, pairs%right, nt)
               IF (paired_q(iq)) THEN
                  ! Re(F F^H) = Re(F) Re(F)^T + Im(F) Im(F)^T. Leave Im(V) untouched.
                  DO j = 1, nt
                     pairs%rows(:, 2*j - 1) = REAL(pairs%right(:, j), dp)
                     pairs%rows(:, 2*j) = AIMAG(pairs%right(:, j))
                     pairs%cols(:, 2*j - 1:2*j) = factors(j)*pairs%rows(:, 2*j - 1:2*j)
                  END DO
                  IF (C_ASSOCIATED(accumulator)) THEN
                     CALL gemm_ctx%gemm('N', 'T', nr, nr, 2*nt, 1.0_dp, pairs%cols, nr, pairs%rows, nr, &
                                        1.0_dp, accumulator, nr)
                  ELSE
                     ! Form only the upper block triangle. Mirror the real increment, leaving the
                     ! input matrix untouched except for the addition on each side.
                     DO first = 1, nr, SIZE(pairs%delta, 2)
                        width = MIN(SIZE(pairs%delta, 2), nr - first + 1)
                        last = first + width - 1
                        CALL dgemm('N', 'T', last, width, 2*nt, 1.0_dp, pairs%cols, nr, pairs%rows(first, 1), nr, &
                                   0.0_dp, pairs%delta, nr)
                        V_k(:last, first:last, iq) = V_k(:last, first:last, iq) + pairs%delta(:last, :width)
                        DO j = 1, first - 1
                           V_k(first:last, j, iq) = V_k(first:last, j, iq) + pairs%delta(j, :width)
                        END DO
                     END DO
                  END IF
                  RETURN
               END IF
               IF (PRESENT(factors)) THEN
                  DO j = 1, nt
                     pairs%left(:, j) = factors(j)*pairs%right(:, j)
                  END DO
               ELSE
                  CALL contract_panel(pairs%ref_left, pairs%left, nt)
               END IF
            END IF
            IF (C_ASSOCIATED(accumulator)) THEN
               CALL gemm_ctx%gemm('N', 'C', nr, nr, nt, z_one, pairs%left, nr, pairs%right, nr, &
                                  z_one, accumulator, nr)
            ELSE
               CALL zgemm('N', 'C', nr, nr, nt, z_one, pairs%left, nr, pairs%right, nr, &
                          z_one, V_k(:, :, iq), nr)
            END IF
         END IF
      END SUBROUTINE ewald_flush_batch

   END SUBROUTINE sum_ewald_reciprocal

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
!> \brief Fourier transforms f_μ(p) = ∫ exp(i p·r) ϕ_μ(r - R_A) dr of the basis functions ϕ_μ of
!>        all atoms A at the wave vector p
!> \param p wave vector p (Cartesian)
!> \param particles atoms, positions R_A
!> \param qs_kinds kinds with the basis sets
!> \param cell cell, R_A is folded into it
!> \param basis_type basis set of μ
!> \param bf_start first basis function of every atom in values
!> \param bf_end last basis function of every atom in values
!> \param values f_μ(p)
!> \param atom_mask (optional) evaluate only the functions of the atoms flagged .TRUE.; the
!>        others are left at zero
!> \param gradient_p (optional) df_μ(p)/dp at fixed phase exp(i p·R_A), indexed
!>        (μ, Cartesian direction)
! **************************************************************************************************
   SUBROUTINE gaussian_basis_fourier(p, particles, qs_kinds, cell, basis_type, &
                                     bf_start, bf_end, values, atom_mask, gradient_p)
      REAL(KIND=dp), INTENT(IN)                          :: p(3)
      TYPE(particle_type), POINTER                       :: particles(:)
      TYPE(qs_kind_type), POINTER                        :: qs_kinds(:)
      TYPE(cell_type), POINTER                           :: cell
      CHARACTER(LEN=*), INTENT(IN)                       :: basis_type
      INTEGER, INTENT(IN)                                :: bf_start(:), bf_end(:)
      COMPLEX(KIND=dp), INTENT(OUT)                      :: values(:)
      LOGICAL, INTENT(IN), OPTIONAL                      :: atom_mask(:)
      COMPLEX(KIND=dp), INTENT(OUT), OPTIONAL            :: gradient_p(:, :)

      COMPLEX(KIND=dp)                                   :: phase
      COMPLEX(KIND=dp), ALLOCATABLE                      :: moments(:, :), primitive(:), &
                                                            primitive_p(:, :)
      INTEGER                                            :: iatom, ico, idim, ikind, il, ipgf, iset, &
                                                            isgf, jatom, lmax, ncart, offset
      REAL(KIND=dp)                                      :: alpha, centre(3)
      TYPE(gto_basis_set_type), POINTER                  :: basis
      INTEGER                                            :: first(SIZE(qs_kinds))

      values = z_zero
      IF (PRESENT(gradient_p)) gradient_p = z_zero
      first = 0
      DO iatom = 1, SIZE(particles)
         IF (PRESENT(atom_mask)) THEN
            IF (.NOT. atom_mask(iatom)) CYCLE
         END IF
         ikind = particles(iatom)%atomic_kind%kind_number
         IF (PRESENT(gradient_p)) THEN
            centre = pbc(particles(iatom)%r, cell)
            phase = EXP(gaussi*SUM(p*centre))
         ELSE
            ! Keep the unphased transform in the first active atom of each kind.
            IF (first(ikind) /= 0) CYCLE
            first(ikind) = iatom
            phase = z_one
         END IF
         CALL get_qs_kind(qs_kinds(ikind), basis_set=basis, basis_type=basis_type)
         CPASSERT(bf_end(iatom) - bf_start(iatom) + 1 == basis%nsgf)
         DO iset = 1, basis%nset
            lmax = basis%lmax(iset)
            ncart = ncoset(lmax)
            ALLOCATE (moments(0:lmax + 1, 3), primitive(ncart*basis%npgf(iset)))
            primitive = z_zero
            IF (PRESENT(gradient_p)) THEN
               ALLOCATE (primitive_p(ncart*basis%npgf(iset), 3))
               primitive_p = z_zero
            END IF
            DO ipgf = 1, basis%npgf(iset)
               alpha = basis%zet(ipgf, iset)
               DO idim = 1, 3
                  moments(0, idim) = SQRT(pi/alpha)*EXP(-p(idim)**2/(4.0_dp*alpha))
                  moments(1, idim) = gaussi*p(idim)*moments(0, idim)/(2.0_dp*alpha)
                  DO il = 2, lmax + 1
                     moments(il, idim) = (gaussi*p(idim)*moments(il - 1, idim) + &
                                          REAL(il - 1, dp)*moments(il - 2, idim))/(2.0_dp*alpha)
                  END DO
               END DO
               DO ico = ncoset(basis%lmin(iset) - 1) + 1, ncart
                  primitive((ipgf - 1)*ncart + ico) = &
                     moments(indco(1, ico), 1)*moments(indco(2, ico), 2)*moments(indco(3, ico), 3)
                  IF (PRESENT(gradient_p)) THEN
                     ! d m_l(p)/dp = i m_(l+1)(p), at fixed phase exp(i p·R)
                     primitive_p((ipgf - 1)*ncart + ico, 1) = &
                        gaussi*moments(indco(1, ico) + 1, 1)*moments(indco(2, ico), 2)* &
                        moments(indco(3, ico), 3)
                     primitive_p((ipgf - 1)*ncart + ico, 2) = &
                        gaussi*moments(indco(1, ico), 1)*moments(indco(2, ico) + 1, 2)* &
                        moments(indco(3, ico), 3)
                     primitive_p((ipgf - 1)*ncart + ico, 3) = &
                        gaussi*moments(indco(1, ico), 1)*moments(indco(2, ico), 2)* &
                        moments(indco(3, ico) + 1, 3)
                  END IF
               END DO
            END DO
            offset = basis%first_sgf(1, iset)
            DO isgf = offset, offset + basis%nsgf_set(iset) - 1
               values(bf_start(iatom) + isgf - 1) = &
                  phase*SUM(basis%sphi(1:SIZE(primitive), isgf)*primitive)
               IF (PRESENT(gradient_p)) THEN
                  DO idim = 1, 3
                     gradient_p(bf_start(iatom) + isgf - 1, idim) = &
                        phase*SUM(basis%sphi(1:SIZE(primitive), isgf)*primitive_p(:, idim))
                  END DO
               END IF
            END DO
            DEALLOCATE (moments, primitive)
            IF (PRESENT(gradient_p)) DEALLOCATE (primitive_p)
         END DO
      END DO

      IF (PRESENT(gradient_p)) RETURN
      ! Traverse backwards so each representative receives its own phase last.
      DO iatom = SIZE(particles), 1, -1
         IF (PRESENT(atom_mask)) THEN
            IF (.NOT. atom_mask(iatom)) CYCLE
         END IF
         jatom = first(particles(iatom)%atomic_kind%kind_number)
         centre = pbc(particles(iatom)%r, cell)
         phase = EXP(gaussi*SUM(p*centre))
         values(bf_start(iatom):bf_end(iatom)) = phase*values(bf_start(jatom):bf_end(jatom))
      END DO
   END SUBROUTINE gaussian_basis_fourier

! **************************************************************************************************
!> \brief Adds the derivative with respect to the atomic positions R_A of
!>
!>          E = Σ_q w_q Tr[Γ(q) V_rec(q)]
!>
!>        for the reciprocal Ewald part V_rec(q) of add_ewald_reciprocal (3D):
!>
!>          V_rec(q) = Σ_p c(p) f(p) f(p)^H,   c(p) = 4π exp(-p²/(4ω²)) / (Ω p²),
!>          f_P(p) = ∫ exp(i p·r) φ_P(r - R_P) dr,   p = q + G,
!>
!>        Ω the cell volume, f_P the Fourier transform of basis function P on the atom at R_P
!>        (gaussian_basis_fourier), G the reciprocal lattice vectors.
!>        With df_P/dR_A = i p f_P for P on atom A, the derivative is
!>
!>          dE/dR_A = -2 Σ_q w_q Σ_p c(p) p Im Σ_(P on A) (Γ f)_P* f_P.
!>
!> \param gamma_k Hermitian Γ(q) of the k points owned_k of this rank
!> \param qs_env QS environment: cell, atoms, basis sets
!> \param kpoints k-point mesh, q = kpoints%xkp
!> \param basis_type basis set of the functions P
!> \param omega Ewald splitting parameter ω
!> \param owned_k index in kpoints of every k point of gamma_k; indices above kpoints%nkp are
!>        skipped
!> \param weights w_q of the k points owned_k
!> \param dE_dR dE/dR_A, indexed (Cartesian direction, atom), this rank's contribution is added
!> \param virial adds -dE/dε (CP2K convention of pv_virial): with p -> (1 - εᵀ) p at fixed p·R
!>        and the volume factor, -dE/dε_ij = δ_ij E + Σ p_i dE_p/dp_j
!> \param without_q_plus_G_zero leave out the term of q + G = 0, as in add_ewald_reciprocal
! **************************************************************************************************
   SUBROUTINE ewald_reciprocal_forces_stress(gamma_k, qs_env, kpoints, basis_type, omega, owned_k, &
                                             weights, dE_dR, virial, without_q_plus_G_zero)
      COMPLEX(KIND=dp), INTENT(IN)                       :: gamma_k(:, :, :)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      CHARACTER(LEN=*), INTENT(IN)                       :: basis_type
      REAL(KIND=dp), INTENT(IN)                          :: omega
      INTEGER, INTENT(IN)                                :: owned_k(:)
      REAL(KIND=dp), INTENT(IN)                          :: weights(:)
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :)
      REAL(KIND=dp), INTENT(INOUT), OPTIONAL             :: virial(3, 3)
      LOGICAL, INTENT(IN), OPTIONAL                      :: without_q_plus_G_zero

      CHARACTER(LEN=*), PARAMETER :: routineN = 'ewald_reciprocal_forces_stress'
      INTEGER, PARAMETER                                 :: batch_size = 128

      COMPLEX(KIND=dp), ALLOCATABLE                      :: fourier_basis(:, :), fourier_p(:, :, :), &
                                                            gamma_f(:, :)
      INTEGER                                            :: bounds(3), first, handle, iatom, idim, &
                                                            ikp, ikp_local, ix, iy, iz, j, n_atom, &
                                                            n_batch, n_bf, n_waves
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: bf_end, bf_start
      REAL(KIND=dp)                                      :: cutoff, energy_p, p(3), p2, prefactor, &
                                                            q(3), reciprocal(3, 3), &
                                                            virial_sum(3, 3)
      REAL(KIND=dp), ALLOCATABLE                         :: dE_dR_sum(:, :), dE_dR_thread(:, :), &
                                                            waves(:, :)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(particle_type), POINTER                       :: particles(:)
      TYPE(qs_kind_type), POINTER                        :: qs_kinds(:)

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, cell=cell, particle_set=particles, qs_kind_set=qs_kinds)
      CALL get_basis_sizes(qs_env, n_atom, basis_type, bf_start, bf_end, n_bf)
      CPASSERT(COUNT(cell%perd /= 0) == 3)
      reciprocal = twopi*TRANSPOSE(cell%h_inv)
      cutoff = 2.0_dp*omega*SQRT(ewald_tail_exponent + &
                                 ewald_lmax_margin*basis_lmax(qs_kinds, basis_type))
      ALLOCATE (fourier_basis(n_bf, batch_size), fourier_p(n_bf, 3, batch_size), &
                gamma_f(n_bf, batch_size), dE_dR_sum(3, n_atom))
      dE_dR_sum(:, :) = 0.0_dp
      virial_sum(:, :) = 0.0_dp
      CPASSERT(SIZE(owned_k) == SIZE(gamma_k, 3) .AND. SIZE(weights) == SIZE(gamma_k, 3))
      DO ikp_local = 1, SIZE(owned_k)
         ikp = owned_k(ikp_local)
         IF (ikp > kpoints%nkp) CYCLE
         IF (weights(ikp_local) == 0.0_dp) CYCLE
         q = kpoints%xkp(:, ikp)
         DO idim = 1, 3
            bounds(idim) = CEILING(cutoff*NORM2(cell%hmat(:, idim))/twopi + ABS(q(idim)))
         END DO
         ! wave vectors p = q + G below the cutoff
         ALLOCATE (waves(3, PRODUCT(2*bounds + 1)))
         n_waves = 0
         DO ix = -bounds(1), bounds(1)
            DO iy = -bounds(2), bounds(2)
               DO iz = -bounds(3), bounds(3)
                  p = MATMUL(reciprocal, q + REAL([ix, iy, iz], dp))
                  IF (SUM(p*p) > cutoff**2) CYCLE
                  IF (SUM(p*p) <= 0.0_dp .AND. PRESENT(without_q_plus_G_zero)) THEN
                     IF (without_q_plus_G_zero) CYCLE
                  END IF
                  n_waves = n_waves + 1
                  waves(:, n_waves) = p
               END DO
            END DO
         END DO
         ! batches of wave vectors: f(p) and df/dp of the batch, Γ f with one GEMM
         DO first = 1, n_waves, batch_size
            n_batch = MIN(batch_size, n_waves - first + 1)
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) &
!$OMP    SHARED(n_batch, first, waves, particles, qs_kinds, cell, basis_type, bf_start, bf_end, &
!$OMP           fourier_basis, fourier_p) PRIVATE(j)
            DO j = 1, n_batch
               CALL gaussian_basis_fourier(waves(:, first + j - 1), particles, qs_kinds, cell, &
                                           basis_type, bf_start, bf_end, fourier_basis(:, j), &
                                           gradient_p=fourier_p(:, :, j))
            END DO
!$OMP END PARALLEL DO
            CALL ZGEMM("N", "N", n_bf, n_batch, n_bf, z_one, gamma_k(:, :, ikp_local), n_bf, &
                       fourier_basis, n_bf, z_zero, gamma_f, n_bf)
!$OMP PARALLEL DEFAULT(NONE) REDUCTION(+: virial_sum) &
!$OMP    SHARED(n_batch, first, waves, weights, ikp_local, cell, omega, fourier_basis, &
!$OMP           fourier_p, gamma_f, n_atom, bf_start, bf_end, dE_dR_sum) &
!$OMP    PRIVATE(j, p, p2, prefactor, energy_p, idim, iatom, dE_dR_thread)
            ALLOCATE (dE_dR_thread(3, n_atom))
            dE_dR_thread(:, :) = 0.0_dp
!$OMP DO SCHEDULE(STATIC)
            DO j = 1, n_batch
               p = waves(:, first + j - 1)
               p2 = SUM(p*p)
               IF (p2 <= 0.0_dp) THEN
                  ! constant times 1/Ω: only the volume factor of the strain derivative
                  energy_p = -weights(ikp_local)*pi/(cell%deth*omega**2)* &
                             REAL(DOT_PRODUCT(fourier_basis(:, j), gamma_f(:, j)), dp)
                  DO idim = 1, 3
                     virial_sum(idim, idim) = virial_sum(idim, idim) + energy_p
                  END DO
                  CYCLE
               END IF
               prefactor = fourpi*EXP(-p2/(4.0_dp*omega**2))/(cell%deth*p2)
               energy_p = weights(ikp_local)*prefactor* &
                          REAL(DOT_PRODUCT(fourier_basis(:, j), gamma_f(:, j)), dp)
               DO idim = 1, 3
                  virial_sum(idim, idim) = virial_sum(idim, idim) + energy_p
                  ! d(c f^H Γ f)/dp_j = dc/dp_j f^H Γ f + 2 c Re[(Γ f)^H df/dp_j]
                  virial_sum(:, idim) = virial_sum(:, idim) + p(:)*( &
                                        -energy_p*p(idim)*(0.5_dp/omega**2 + 2.0_dp/p2) + &
                                        2.0_dp*weights(ikp_local)*prefactor* &
                                        REAL(DOT_PRODUCT(gamma_f(:, j), fourier_p(:, idim, j)), dp))
               END DO
               DO iatom = 1, n_atom
                  dE_dR_thread(:, iatom) = dE_dR_thread(:, iatom) - &
                                           2.0_dp*weights(ikp_local)*prefactor*p* &
                                           AIMAG(DOT_PRODUCT( &
                                                 gamma_f(bf_start(iatom):bf_end(iatom), j), &
                                                 fourier_basis(bf_start(iatom):bf_end(iatom), j)))
               END DO
            END DO
!$OMP END DO
!$OMP CRITICAL(ewald_reciprocal_force_sum)
            dE_dR_sum(:, :) = dE_dR_sum + dE_dR_thread
!$OMP END CRITICAL(ewald_reciprocal_force_sum)
            DEALLOCATE (dE_dR_thread)
!$OMP END PARALLEL
         END DO
         DEALLOCATE (waves)
      END DO
      dE_dR(:, :) = dE_dR + dE_dR_sum
      IF (PRESENT(virial)) virial(:, :) = virial + virial_sum
      DEALLOCATE (fourier_basis, gamma_f, fourier_p, dE_dR_sum)

      CALL timestop(handle)

   END SUBROUTINE ewald_reciprocal_forces_stress

END MODULE kpoint_coulomb_2c
