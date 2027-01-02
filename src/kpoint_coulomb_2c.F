!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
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
                                              C_INT,&
                                              C_NULL_PTR,&
                                              C_PTR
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
                                              local_gemm_ewald_available,&
                                              local_zfactor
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
                                              offload_buffer_d2h,&
                                              offload_buffer_type,&
                                              offload_create_buffer,&
                                              offload_device_synchronize,&
                                              offload_free_buffer,&
                                              offload_get_buffer_device_pointer,&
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
             add_ewald_reciprocal, basis_fourier_transforms, ewald_reciprocal_forces_stress, &
             slab_reciprocal_vectors

   INTERFACE add_ewald_reciprocal
      MODULE PROCEDURE add_ewald_dense, add_ewald_reciprocal_fm
   END INTERFACE

! **************************************************************************************************

   TYPE two_d_util_type
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)  :: block
   END TYPE two_d_util_type

   TYPE atom_transform
      COMPLEX(KIND=dp), ALLOCATABLE :: U(:, :)
   END TYPE atom_transform

   TYPE fourier_kind_type
      TYPE(gto_basis_set_type), POINTER :: basis => NULL()
      INTEGER, ALLOCATABLE :: first(:)
      REAL(KIND=dp), ALLOCATABLE :: centre(:, :)
      ! shells of the basis set: l, first function, exponents α_i, c_i (π/α_i)^(3/2) (2α_i)^(-l)
      INTEGER :: lmax = 0
      INTEGER, ALLOCATABLE :: shell_l(:), shell_first(:), shell_npgf(:)
      REAL(KIND=dp), ALLOCATABLE :: shell_exponent(:, :), shell_coefficient(:, :)
      ! solid harmonics, indexed (Cartesian function of l, m, l)
      REAL(KIND=dp), ALLOCATABLE :: harmonics(:, :, :)
   END TYPE fourier_kind_type

   INTEGER, PARAMETER :: ewald_batch_size = 128
   ! Batch sizes of the 1D and 2D sums (dense and distributed Γ(q)); the slab quadrature has
   ! ewald_batch_dense radial nodes
   INTEGER, PARAMETER :: ewald_batch_dense = 192, ewald_batch_fm = 64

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
!> \param without_q_plus_G_zero omit the finite charge term at q + G = 0 (default: kept)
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
!> \brief Fourier transforms f_μ(K) = ∫ exp(i K·r) ϕ_μ(r - R_A) dr of the basis functions of all
!>        atoms at the wave vectors K, contracted atom by atom with Uᵀ if contraction is present.
!> \param qs_env particles, kinds and cell
!> \param basis_type basis of the functions μ
!> \param K_vectors K, indexed (Cartesian direction, K)
!> \param values f_μ(K), indexed (μ, K)
!> \param contraction atom-local reference-to-optimized basis transformations
!> \param gradient_K df_μ(K)/dK at fixed phase exp(i K·R_A), indexed (μ, Cartesian direction, K)
!> \param exponent_of_factor β if the caller multiplies f_μ(K) with exp(-K²/(4β)): Gaussians of f_μ whose
!>        product with this factor is negligible are left out
! **************************************************************************************************
   SUBROUTINE basis_fourier_transforms(qs_env, basis_type, K_vectors, values, contraction, gradient_K, &
                                       exponent_of_factor)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      CHARACTER(LEN=*), INTENT(IN)                       :: basis_type
      REAL(KIND=dp), INTENT(IN)                          :: K_vectors(:, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: values(:, :)
      TYPE(cp_2d_r_p_type), INTENT(IN), OPTIONAL         :: contraction(:)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT), &
         OPTIONAL                                        :: gradient_K(:, :, :)
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: exponent_of_factor

      COMPLEX(KIND=dp), ALLOCATABLE                      :: gradient_opt(:, :), gradient_ref(:, :), &
                                                            values_ref(:, :)
      INTEGER                                            :: i_K, lmax, n_atom, n_bf, n_K, n_opt
      INTEGER, ALLOCATABLE                               :: bf_end(:), bf_start(:)
      TYPE(atom_transform), ALLOCATABLE                  :: transforms(:)
      TYPE(fourier_kind_type), ALLOCATABLE               :: kinds(:)

      CALL get_basis_sizes(qs_env, n_atom, basis_type, bf_start, bf_end, n_bf)
      CALL init_fourier_kinds(qs_env, basis_type, bf_start, bf_end, kinds, lmax)
      n_K = SIZE(K_vectors, 2)
      ALLOCATE (values_ref(n_bf, n_K))
      IF (PRESENT(gradient_K)) THEN
         ! columns (Cartesian direction, K), so that the contraction acts on one block of wave vectors
         ALLOCATE (gradient_ref(n_bf, 3*n_K))
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) SHARED(K_vectors, kinds, values_ref, gradient_ref, n_K) &
!$OMP    SHARED(exponent_of_factor) &
!$OMP    PRIVATE(i_K)
         DO i_K = 1, n_K
            CALL gaussian_basis_fourier(K_vectors(:, i_K), kinds, values_ref(:, i_K), &
                                        gradient_ref(:, 3*i_K - 2:3*i_K), exponent_of_factor)
         END DO
!$OMP END PARALLEL DO
      ELSE
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) SHARED(K_vectors, kinds, values_ref, n_K) &
!$OMP    SHARED(exponent_of_factor) &
!$OMP    PRIVATE(i_K)
         DO i_K = 1, n_K
            CALL gaussian_basis_fourier(K_vectors(:, i_K), kinds, values_ref(:, i_K), &
                                        exponent_of_factor=exponent_of_factor)
         END DO
!$OMP END PARALLEL DO
      END IF
      IF (PRESENT(contraction)) THEN
         CALL init_atom_transforms(contraction, bf_start, bf_end, transforms, n_opt)
         ALLOCATE (values(n_opt, n_K))
         CALL transform_panel(transforms, n_K, values_ref, values, expand=.FALSE.)
         IF (PRESENT(gradient_K)) THEN
            ALLOCATE (gradient_opt(n_opt, 3*n_K))
            CALL transform_panel(transforms, 3*n_K, gradient_ref, gradient_opt, expand=.FALSE.)
            ALLOCATE (gradient_K(n_opt, 3, n_K), SOURCE=RESHAPE(gradient_opt, [n_opt, 3, n_K]))
         END IF
      ELSE
         CALL MOVE_ALLOC(values_ref, values)
         IF (PRESENT(gradient_K)) ALLOCATE (gradient_K(n_bf, 3, n_K), SOURCE=RESHAPE(gradient_ref, [n_bf, 3, n_K]))
      END IF
   END SUBROUTINE basis_fourier_transforms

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
!> \param without_q_plus_G_zero omit the finite charge term at q + G = 0 (2D and 3D)
!> \param contraction Atom-local reference-to-optimized basis transformations.
! **************************************************************************************************
   SUBROUTINE sum_ewald_reciprocal(qs_env, basis_type, omega, local_q, V_k, fm_V, &
                                   without_q_plus_G_zero, contraction)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      CHARACTER(LEN=*), INTENT(IN)                       :: basis_type
      REAL(KIND=dp), INTENT(IN)                          :: omega, local_q(:, :)
      COMPLEX(KIND=dp), INTENT(INOUT), OPTIONAL          :: V_k(:, :, :)
      TYPE(cp_fm_type), INTENT(IN), OPTIONAL             :: fm_V
      LOGICAL, INTENT(IN), OPTIONAL                      :: without_q_plus_G_zero
      TYPE(cp_2d_r_p_type), OPTIONAL, INTENT(IN)         :: contraction(:)

      TYPE column_pairs
         COMPLEX(KIND=dp), ALLOCATABLE :: ref_left(:, :), ref_right(:, :)
         COMPLEX(KIND=dp), ALLOCATABLE :: left(:, :), right(:, :)
         REAL(KIND=dp), ALLOCATABLE    :: rows(:, :), cols(:, :), delta(:, :)
         REAL(KIND=dp) :: beta
      END TYPE column_pairs

      CHARACTER(LEN=*), PARAMETER :: routineN = 'sum_ewald_reciprocal'
      TYPE(atom_transform), ALLOCATABLE :: transforms(:)
      TYPE(fourier_kind_type), ALLOCATABLE :: kinds(:)
      INTEGER :: axis(3), first, handle, i, iq, last, lmax, n_opt, natom, nb, nc, ndim, nr, nangle, nrad, batch_size
      INTEGER, ALLOCATABLE :: bf_start(:), bf_end(:)
      INTEGER, DIMENSION(:), POINTER :: row_indices, col_indices
      LOGICAL, ALLOCATABLE :: atom_needed(:)
      LOGICAL :: paired_q(SIZE(local_q, 2))
      LOGICAL :: distributed, parallel_terms
      TYPE(local_gemm_ctxt_type) :: gemm_ctx
      TYPE(C_PTR) :: accumulator
      TYPE(offload_buffer_type) :: buffer
      INTEGER(KIND=int_8) :: elements, panel_bytes
      INTEGER(KIND=int_8) :: available, total
      REAL(KIND=dp) :: a(3, 3), b(3, 3), cutoff, measure
      REAL(KIND=dp), ALLOCATABLE :: directions(:, :), nodes(:), weights(:)
      TYPE(cell_type), POINTER :: cell
      TYPE(particle_type), POINTER :: particles(:)

      CALL timeset(routineN, handle)
      CPASSERT(omega > 0.0_dp)
      CALL get_qs_env(qs_env, cell=cell, particle_set=particles)
      CALL get_basis_sizes(qs_env, natom, basis_type, bf_start, bf_end, nb)
      ndim = COUNT(cell%perd /= 0)
      CPASSERT(ndim >= 1 .AND. ndim <= 3)
      axis(1:ndim) = PACK([1, 2, 3], cell%perd /= 0)
      a = 0.0_dp
      a(:, 1:ndim) = cell%hmat(:, axis(1:ndim))
      b = 0.0_dp
      distributed = PRESENT(fm_V)
      IF (PRESENT(without_q_plus_G_zero)) THEN
         CPASSERT(.NOT. without_q_plus_G_zero .OR. ndim >= 2)
      END IF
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
         CALL init_atom_transforms(contraction, bf_start, bf_end, transforms, nr)
         nc = nr
         CPASSERT(SIZE(V_k, 1) == nr .AND. SIZE(V_k, 2) == nc)
      END IF
      CALL init_fourier_kinds(qs_env, basis_type, bf_start, bf_end, kinds, lmax, atom_needed)
      cutoff = 2.0_dp*omega*SQRT(ewald_tail_exponent + ewald_lmax_margin*REAL(lmax, dp))
      batch_size = MERGE(ewald_batch_fm, ewald_batch_dense, distributed)
      IF (ndim == 3) THEN
         batch_size = ewald_batch_size
         nrad = 0
         nangle = 0
      ELSE
         CALL low_dimensional_ewald_quadrature(ndim, a, particles, cutoff, lmax, batch_size, b, &
                                               measure, directions, nodes, weights)
         nrad = SIZE(nodes)
         nangle = SIZE(directions, 2)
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
            ! The shared buffer counts real elements and allocates both host and device storage.
            elements = INT(nr, int_8)*nr
            IF (.NOT. ALL(paired_q)) elements = 2*elements
            IF (elements <= HUGE(0_C_INT)) THEN
               panel_bytes = 2_int_8*nr*batch_size*dp_size
               CALL offload_activate_chosen_device()
               CALL offload_mem_info(available, total)
               IF (2*elements*dp_size + 2*panel_bytes <= available/2) THEN
                  CALL offload_create_buffer(INT(elements), buffer)
                  CALL offload_get_buffer_device_pointer(buffer, accumulator)
               END IF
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
         CALL offload_free_buffer(buffer)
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
         INTEGER                                            :: count_nodes, first, g(3), ix, iy, j, &
                                                               n(3), nt, slot
         LOGICAL                                            :: paired
         REAL(KIND=dp)                                      :: factors(ewald_batch_size), head, &
                                                               p(3), pnorm, q(3), sym, w, &
                                                               waves(3, ewald_batch_size)
         REAL(KIND=dp), ALLOCATABLE                         :: node_weights(:), offsets(:, :)
         TYPE(column_pairs)                                 :: pairs

         IF (ANY(ABS(local_q(:, iq)) > 0.0_dp .AND. cell%perd == 0)) THEN
            CPABORT("Transfer along a nonperiodic direction")
         END IF
         q = 0.0_dp
         q(1:ndim) = local_q(axis(1:ndim), iq)
         paired = paired_q(iq)
         pairs%beta = 0.0_dp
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
         ALLOCATE (plus(nb))
         IF (ndim == 3) THEN
            g = 0
            DO
               CALL next_ewald_batch(cell, q, omega, cutoff, without_q_plus_G_zero, g, waves, factors, nt)
               IF (nt == 0) EXIT
               IF (paired) THEN
                  ! Keep one of each opposite pair only in the forward sum.
                  slot = 0
                  DO j = 1, nt
                     p = waves(:, j)
                     IF (p(1) < 0.0_dp) CYCLE
                     IF (p(1) == 0.0_dp) THEN
                        IF (p(2) < 0.0_dp) CYCLE
                        IF (p(2) == 0.0_dp .AND. p(3) < 0.0_dp) CYCLE
                     END IF
                     slot = slot + 1
                     waves(:, slot) = p
                     factors(slot) = factors(j)
                     IF (ANY(p /= 0.0_dp)) factors(slot) = 2.0_dp*factors(slot)
                  END DO
                  nt = slot
                  IF (nt == 0) CYCLE
               END IF
!$OMP PARALLEL DO IF(parallel_terms) DEFAULT(NONE) SHARED(nt, waves, factors, kinds, pairs) &
!$OMP    PRIVATE(j, plus)
               DO j = 1, nt
                  CALL gaussian_basis_fourier(waves(:, j), kinds, plus)
                  CALL add_term(pairs, j, factors(j), plus, plus)
               END DO
!$OMP END PARALLEL DO
               CALL ewald_flush_batch(pairs, nt, iq, factors)
            END DO
            IF (pairs%beta > 0.0_dp) THEN
               CALL offload_buffer_d2h(buffer, MERGE(nr*nr, INT(elements), paired))
               CALL offload_device_synchronize()
               DO j = 1, nr
                  IF (paired) THEN
                     first = (j - 1)*nr + 1
                     V_k(:, j, iq) = V_k(:, j, iq) + buffer%host_buffer(first:first + nr - 1)
                  ELSE
                     first = 2*(j - 1)*nr + 1
                     V_k(:, j, iq) = V_k(:, j, iq) + CMPLX(buffer%host_buffer(first:first + 2*nr - 2:2), &
                                                           buffer%host_buffer(first + 1:first + 2*nr - 1:2), KIND=dp)
                  END IF
               END DO
            END IF
            RETURN
         END IF

         ALLOCATE (f0(nb), minus(nb), offsets(3, nangle*nrad), node_weights(nangle*nrad))
         n = CEILING(cutoff*NORM2(a, DIM=1)/twopi + ABS(q))
         DO iy = -n(2), n(2)
            DO ix = -n(1), n(1)
               ! At Gamma the conjugate wave gives the same real matrix contribution.
               IF (distributed .AND. (iy < 0 .OR. (iy == 0 .AND. ix < 0))) CYCLE
               p = b(:, 1)*(q(1) + REAL(ix, dp)) + b(:, 2)*(q(2) + REAL(iy, dp))
               pnorm = NORM2(p)
               IF (pnorm > cutoff) CYCLE
               sym = 1.0_dp
               IF (distributed .AND. pnorm > 0.0_dp) sym = 2.0_dp
               CALL low_dimensional_ewald_terms(ndim, p, measure, omega, cutoff, nodes, weights, &
                                                directions, head, offsets, node_weights, &
                                                without_q_plus_G_zero=without_q_plus_G_zero)
               CALL gaussian_basis_fourier(p, kinds, f0)
               DO first = 1, nangle*nrad, batch_size
                  count_nodes = MIN(batch_size, nangle*nrad - first + 1)
                  nt = 4*count_nodes
                  IF (first == 1) THEN
                     nt = nt + 1
                     CALL add_term(pairs, nt, sym*head, f0, f0)
                  END IF
!$OMP PARALLEL DO IF(distributed) DEFAULT(NONE) SCHEDULE(STATIC) &
!$OMP    SHARED(count_nodes, first, offsets, node_weights, p, sym, kinds, f0, pairs) &
!$OMP    PRIVATE(j, w, slot, plus, minus)
                  DO j = 1, count_nodes
                     w = sym*node_weights(first + j - 1)
                     CALL gaussian_basis_fourier(p + offsets(:, first + j - 1), kinds, plus)
                     CALL gaussian_basis_fourier(p - offsets(:, first + j - 1), kinds, minus)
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
               CALL transform_panel(transforms, nt, pairs%ref_right, pairs%right, expand=.FALSE.)
               IF (paired_q(iq)) THEN
                  ! Re(F F^H) = Re(F) Re(F)^T + Im(F) Im(F)^T. Leave Im(V) untouched.
                  DO j = 1, nt
                     pairs%rows(:, 2*j - 1) = REAL(pairs%right(:, j), dp)
                     pairs%rows(:, 2*j) = AIMAG(pairs%right(:, j))
                     pairs%cols(:, 2*j - 1:2*j) = factors(j)*pairs%rows(:, 2*j - 1:2*j)
                  END DO
                  IF (C_ASSOCIATED(accumulator)) THEN
                     CALL gemm_ctx%gemm('N', 'T', nr, nr, 2*nt, 1.0_dp, pairs%cols, nr, pairs%rows, nr, &
                                        pairs%beta, accumulator, nr)
                     pairs%beta = 1.0_dp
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
                  CALL transform_panel(transforms, nt, pairs%ref_left, pairs%left, expand=.FALSE.)
               END IF
            END IF
            IF (C_ASSOCIATED(accumulator)) THEN
               CALL gemm_ctx%gemm('N', 'C', nr, nr, nt, z_one, pairs%left, nr, pairs%right, nr, &
                                  CMPLX(pairs%beta, 0.0_dp, KIND=dp), accumulator, nr)
               pairs%beta = 1.0_dp
            ELSE
               CALL zgemm('N', 'C', nr, nr, nt, z_one, pairs%left, nr, pairs%right, nr, &
                          z_one, V_k(:, :, iq), nr)
            END IF
         END IF
      END SUBROUTINE ewald_flush_batch

   END SUBROUTINE sum_ewald_reciprocal

! **************************************************************************************************
!> \brief Dual lattice in the slab plane, independent of the nonperiodic lattice vector.
!> \param a1 first periodic lattice vector
!> \param a2 second periodic lattice vector
!> \param b1 first reciprocal vector
!> \param b2 second reciprocal vector
!> \param normal unit normal to the slab
!> \param area area of the periodic cell
! **************************************************************************************************
   SUBROUTINE slab_reciprocal_vectors(a1, a2, b1, b2, normal, area)
      REAL(KIND=dp), INTENT(IN)                          :: a1(3), a2(3)
      REAL(KIND=dp), INTENT(OUT)                         :: b1(3), b2(3), normal(3), area

      normal = vector_product(a1, a2)
      area = NORM2(normal)
      CPASSERT(area > 0.0_dp)
      normal = normal/area
      b1 = twopi*vector_product(a2, normal)/area
      b2 = twopi*vector_product(normal, a1)/area
   END SUBROUTINE slab_reciprocal_vectors

! **************************************************************************************************
!> \brief Reciprocal vectors and quadrature of the free directions for the reciprocal Coulomb sum
!>        of a slab or wire (sum_ewald_reciprocal, ewald_reciprocal_forces_stress).
!> \param ndim number of periodic directions, 1 or 2
!> \param a periodic lattice vectors in the first ndim columns
!> \param particles atoms; the wire quadrature depends on the transverse size of the system
!> \param cutoff radius of the sum over p + k
!> \param lmax largest angular momentum of the basis
!> \param slab_nodes number of radial nodes of the slab
!> \param b reciprocal vectors of the periodic directions in the first ndim columns
!> \param measure area A of the slab, length L of the wire
!> \param directions unit vectors of the free directions: the normal of the slab, or directions
!>        perpendicular to the wire, indexed (Cartesian, direction)
!> \param nodes Gauss-Legendre nodes on [0, 1]
!> \param weights Gauss-Legendre weights on [0, 1]
! **************************************************************************************************
   SUBROUTINE low_dimensional_ewald_quadrature(ndim, a, particles, cutoff, lmax, slab_nodes, b, &
                                               measure, directions, nodes, weights)
      INTEGER, INTENT(IN)                                :: ndim
      REAL(KIND=dp), INTENT(IN)                          :: a(3, 3)
      TYPE(particle_type), INTENT(IN)                    :: particles(:)
      REAL(KIND=dp), INTENT(IN)                          :: cutoff
      INTEGER, INTENT(IN)                                :: lmax, slab_nodes
      REAL(KIND=dp), INTENT(OUT)                         :: b(3, 3), measure
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: directions(:, :), nodes(:), weights(:)

      INTEGER                                            :: i, nangle, nrad
      REAL(KIND=dp)                                      :: angle, coord(3), high(3), low(3), &
                                                            normal(3), origin(3), span, tangent(3)

      b = 0.0_dp
      IF (ndim == 2) THEN
         CALL slab_reciprocal_vectors(a(:, 1), a(:, 2), b(:, 1), b(:, 2), normal, measure)
         nrad = slab_nodes
         ALLOCATE (directions(3, 1))
         directions(:, 1) = normal
      ELSE
         CPASSERT(ndim == 1)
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
      ALLOCATE (nodes(nrad), weights(nrad))
      CALL gauss_legendre(nrad, nodes, weights)
      nodes(:) = 0.5_dp*(nodes + 1.0_dp)
      weights(:) = 0.5_dp*weights

   END SUBROUTINE low_dimensional_ewald_quadrature

! **************************************************************************************************
!> \brief Terms of one in-plane (slab) or axial (wire) vector p = q + G of the reciprocal Coulomb
!>        sum of a slab or wire:
!>
!>          head f(p) f(p)ᴴ + Σ_i w_i [f(p + κ_i) f(p + κ_i)ᴴ + f(p - κ_i) f(p - κ_i)ᴴ - 2 f(p) f(p)ᴴ]
!>
!>        with the Fourier transforms f of the basis functions and the vectors κ_i of the
!>        quadrature of the free directions (low_dimensional_ewald_quadrature).
!> \param ndim number of periodic directions, 1 or 2
!> \param p q + G
!> \param measure area A of the slab, length L of the wire
!> \param omega Ewald parameter
!> \param cutoff radius of the sum over p + κ
!> \param nodes Gauss-Legendre nodes on [0, 1]
!> \param weights Gauss-Legendre weights on [0, 1]
!> \param directions unit vectors of the free directions
!> \param head coefficient of f(p) f(p)ᴴ
!> \param offsets κ_i, indexed (Cartesian, i); i runs over the nodes of each direction in turn
!> \param node_weights w_i
!> \param head_derivatives d head/d|p|² and d head/d ln A (slab) or d head/d ln L (wire)
!> \param node_weight_derivatives d w_i/d|p|²; the w_i are proportional to 1/A or 1/L
!> \param without_q_plus_G_zero omit only the constant slab head at p = 0, retaining the normal integral
! **************************************************************************************************
   SUBROUTINE low_dimensional_ewald_terms(ndim, p, measure, omega, cutoff, nodes, weights, &
                                          directions, head, offsets, node_weights, head_derivatives, &
                                          node_weight_derivatives, without_q_plus_G_zero)
      INTEGER, INTENT(IN)                                :: ndim
      REAL(KIND=dp), INTENT(IN)                          :: p(3), measure, omega, cutoff, nodes(:), &
                                                            weights(:), directions(:, :)
      REAL(KIND=dp), INTENT(OUT)                         :: head, offsets(:, :), node_weights(:)
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: head_derivatives(2), &
                                                            node_weight_derivatives(:)
      LOGICAL, INTENT(IN), OPTIONAL                      :: without_q_plus_G_zero

      INTEGER                                            :: ia, ir, nangle, nrad
      REAL(KIND=dp)                                      :: k, p2, pnorm, scale, t, umax, w

      nrad = SIZE(nodes)
      nangle = SIZE(directions, 2)
      pnorm = NORM2(p)
      p2 = pnorm**2
      IF (PRESENT(head_derivatives)) head_derivatives(:) = 0.0_dp
      IF (ndim == 2) THEN
         IF (pnorm <= 0.0_dp) THEN
            head = -2.0_dp*SQRT(pi)/(measure*omega)
            IF (PRESENT(without_q_plus_G_zero)) THEN
               IF (without_q_plus_G_zero) head = 0.0_dp
            END IF
         ELSE
            head = twopi*ERFC(pnorm/(2.0_dp*omega))/(measure*pnorm)
            IF (PRESENT(head_derivatives)) head_derivatives(1) = -0.5_dp*head/p2 - &
                                                                 SQRT(pi)*EXP(-p2/(4.0_dp*omega**2))/(measure*omega*p2)
         END IF
      ELSE
         ! Subtract -2 log(2 |sin(q L/2)|)/L in the charged channel only.
         IF (pnorm <= 0.0_dp) THEN
            head = (2.0_dp*LOG(2.0_dp*omega*measure) - euler)/measure
            IF (PRESENT(head_derivatives)) head_derivatives(2) = 2.0_dp/measure
         ELSE
            head = expint(1, p2/(4.0_dp*omega**2))/measure
            IF (PRESENT(head_derivatives)) head_derivatives(1) = -EXP(-p2/(4.0_dp*omega**2))/(measure*p2)
         END IF
      END IF
      IF (PRESENT(head_derivatives)) head_derivatives(2) = head_derivatives(2) - head
      scale = 1.0_dp
      umax = 0.0_dp
      IF (ndim == 1) THEN
         ! k = scale sinh(u) resolves the radial denominator near the origin.
         scale = MAX(pnorm, cutoff/(64.0_dp*REAL(nrad, dp)))
         umax = ASINH(cutoff/scale)
      END IF
      DO ia = 1, nangle
         DO ir = 1, nrad
            IF (ndim == 2) THEN
               k = cutoff*nodes(ir)
               w = 2.0_dp*cutoff*weights(ir)/(measure*(p2 + k*k))
            ELSE
               t = umax*nodes(ir)
               k = scale*SINH(t)
               w = weights(ir)*umax*scale*COSH(t)*k/((p2 + k*k)*measure*REAL(nangle, dp))
            END IF
            node_weights((ia - 1)*nrad + ir) = w*EXP(-(p2 + k*k)/(4.0_dp*omega**2))
            offsets(:, (ia - 1)*nrad + ir) = k*directions(:, ia)
            ! the change of the wire nodes with |p| only moves points of the same integral
            IF (PRESENT(node_weight_derivatives)) node_weight_derivatives((ia - 1)*nrad + ir) = &
               -node_weights((ia - 1)*nrad + ir)*(0.25_dp/omega**2 + 1.0_dp/(p2 + k*k))
         END DO
      END DO

   END SUBROUTINE low_dimensional_ewald_terms

! **************************************************************************************************
!> \brief Collect the next panel of p = q + G in the 3D Ewald sphere, in the same order for
!>        the Coulomb matrix and its derivatives. An empty panel marks the end of the sum.
!> \param cell periodic cell
!> \param q fractional wave vector
!> \param omega Ewald parameter
!> \param cutoff radius of the sphere
!> \param without_q_plus_G_zero omit the zero mode
!> \param g next reciprocal lattice index, counted from the lower corner starting at zero
!> \param waves Cartesian wave vectors
!> \param factors coefficients of the Fourier outer products
!> \param nt number of wave vectors in the panel
! **************************************************************************************************
   PURE SUBROUTINE next_ewald_batch(cell, q, omega, cutoff, without_q_plus_G_zero, g, waves, factors, nt)
      TYPE(cell_type), INTENT(IN)                        :: cell
      REAL(KIND=dp), INTENT(IN)                          :: q(3), omega, cutoff
      LOGICAL, INTENT(IN), OPTIONAL                      :: without_q_plus_G_zero
      INTEGER, INTENT(INOUT)                             :: g(3)
      REAL(KIND=dp), INTENT(OUT)                         :: waves(3, ewald_batch_size), &
                                                            factors(ewald_batch_size)
      INTEGER, INTENT(OUT)                               :: nt

      INTEGER                                            :: idim, n(3)
      LOGICAL                                            :: skip_zero
      REAL(KIND=dp)                                      :: b(3, 3), p(3), p2

      skip_zero = .FALSE.
      IF (PRESENT(without_q_plus_G_zero)) skip_zero = without_q_plus_G_zero
      b = twopi*TRANSPOSE(cell%h_inv)
      n = CEILING(cutoff*NORM2(cell%hmat, DIM=1)/twopi + ABS(q))
      nt = 0
      DO WHILE (g(1) <= 2*n(1) .AND. nt < ewald_batch_size)
         p = MATMUL(b, q + REAL(g - n, dp))
         ! Advance before screening so the next call resumes at the first untested G.
         DO idim = 3, 1, -1
            g(idim) = g(idim) + 1
            IF (g(idim) <= 2*n(idim) .OR. idim == 1) EXIT
            g(idim) = 0
         END DO
         p2 = DOT_PRODUCT(p, p)
         IF (p2 > cutoff**2 .OR. (skip_zero .AND. p2 <= 0.0_dp)) CYCLE
         nt = nt + 1
         waves(:, nt) = p
         IF (p2 <= 0.0_dp) THEN
            factors(nt) = -pi/(cell%deth*omega**2)
         ELSE
            factors(nt) = fourpi*EXP(-p2/(4.0_dp*omega**2))/(cell%deth*p2)
         END IF
      END DO
   END SUBROUTINE next_ewald_batch

! **************************************************************************************************
!> \brief Convert the real atom blocks to complex once for all Fourier panels.
!> \param contraction Atom-local basis transformations
!> \param bf_start First reference function of each atom
!> \param bf_end Last reference function of each atom
!> \param transforms Complex atom blocks
!> \param n_opt Total number of contracted functions
! **************************************************************************************************
   SUBROUTINE init_atom_transforms(contraction, bf_start, bf_end, transforms, n_opt)
      TYPE(cp_2d_r_p_type), INTENT(IN)                   :: contraction(:)
      INTEGER, INTENT(IN)                                :: bf_start(:), bf_end(:)
      TYPE(atom_transform), ALLOCATABLE, INTENT(OUT)     :: transforms(:)
      INTEGER, INTENT(OUT)                               :: n_opt

      INTEGER                                            :: i

      CPASSERT(SIZE(contraction) == SIZE(bf_start))
      ALLOCATE (transforms(SIZE(contraction)))
      n_opt = 0
      DO i = 1, SIZE(contraction)
         CPASSERT(SIZE(contraction(i)%array, 1) == bf_end(i) - bf_start(i) + 1)
         ! no ALLOCATE with SOURCE=CMPLX(...) here: internal compiler error of ifort 2021.13
         ALLOCATE (transforms(i)%U(SIZE(contraction(i)%array, 1), SIZE(contraction(i)%array, 2)))
         transforms(i)%U(:, :) = CMPLX(contraction(i)%array, 0.0_dp, KIND=dp)
         n_opt = n_opt + SIZE(contraction(i)%array, 2)
      END DO
   END SUBROUTINE init_atom_transforms

! **************************************************************************************************
!> \brief Apply Uᵀ or U to a panel of Fourier vectors, one atom block at a time.
!> \param transforms Complex atom blocks in basis order
!> \param nt Number of columns in the current panel
!> \param input Input vectors
!> \param output Transformed vectors
!> \param expand Apply U instead of Uᵀ
! **************************************************************************************************
   SUBROUTINE transform_panel(transforms, nt, input, output, expand)
      TYPE(atom_transform), INTENT(IN)                   :: transforms(:)
      INTEGER, INTENT(IN)                                :: nt
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(IN)          :: input(:, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(INOUT)       :: output(:, :)
      LOGICAL, INTENT(IN)                                :: expand

      INTEGER                                            :: i, iopt, iref, nopt, nref

      iref = 1
      iopt = 1
      DO i = 1, SIZE(transforms)
         nref = SIZE(transforms(i)%U, 1)
         nopt = SIZE(transforms(i)%U, 2)
         IF (nopt == 0) THEN
            IF (expand) output(iref:iref + nref - 1, 1:nt) = z_zero
         ELSE IF (expand) THEN
            CALL zgemm('N', 'N', nref, nt, nopt, z_one, transforms(i)%U, nref, &
                       input(iopt, 1), SIZE(input, 1), z_zero, output(iref, 1), SIZE(output, 1))
         ELSE
            CALL zgemm('T', 'N', nopt, nt, nref, z_one, transforms(i)%U, nref, &
                       input(iref, 1), SIZE(input, 1), z_zero, output(iopt, 1), SIZE(output, 1))
         END IF
         iref = iref + nref
         iopt = iopt + nopt
      END DO
   END SUBROUTINE transform_panel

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
!> \brief Group the required atom blocks by kind and fold their centres once per Ewald sum.
!> \param qs_env particles, kinds and cell
!> \param basis_type basis used for the Fourier transforms
!> \param bf_start first basis function of each atom
!> \param bf_end last basis function of each atom
!> \param kinds basis, output offsets and centres of the selected atoms
!> \param lmax largest angular momentum over all kinds, including masked ones
!> \param atom_mask atoms contributing to the local matrix rows or columns
! **************************************************************************************************
   SUBROUTINE init_fourier_kinds(qs_env, basis_type, bf_start, bf_end, kinds, lmax, atom_mask)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      CHARACTER(LEN=*), INTENT(IN)                       :: basis_type
      INTEGER, INTENT(IN)                                :: bf_start(:), bf_end(:)
      TYPE(fourier_kind_type), ALLOCATABLE, INTENT(OUT)  :: kinds(:)
      INTEGER, INTENT(OUT)                               :: lmax
      LOGICAL, INTENT(IN), OPTIONAL                      :: atom_mask(:)

      INTEGER                                            :: i, iatom, ikind, n
      TYPE(atomic_kind_type), POINTER                    :: atomic_kinds(:)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(gto_basis_set_type), POINTER                  :: basis
      TYPE(particle_type), POINTER                       :: particles(:)
      TYPE(qs_kind_type), POINTER                        :: qs_kinds(:)

      CALL get_qs_env(qs_env, cell=cell, particle_set=particles, qs_kind_set=qs_kinds, &
                      atomic_kind_set=atomic_kinds)
      ALLOCATE (kinds(SIZE(qs_kinds)))
      lmax = 0
      DO ikind = 1, SIZE(kinds)
         CALL get_qs_kind(qs_kinds(ikind), basis_set=basis, basis_type=basis_type)
         lmax = MAX(lmax, MAXVAL(basis%lmax))
         ASSOCIATE (KIND => kinds(ikind), atoms => atomic_kinds(ikind))
            n = atoms%natom
            IF (n > 0 .AND. PRESENT(atom_mask)) n = COUNT(atom_mask(atoms%atom_list))
            IF (n == 0 .OR. basis%nsgf == 0) CYCLE
            kind%basis => basis
            CALL solid_harmonics_and_radial_parts(KIND)
            ALLOCATE (kind%first(n), kind%centre(3, n))
            n = 0
            DO i = 1, atoms%natom
               iatom = atoms%atom_list(i)
               IF (PRESENT(atom_mask)) THEN
                  IF (.NOT. atom_mask(iatom)) CYCLE
               END IF
               CPASSERT(bf_end(iatom) - bf_start(iatom) + 1 == basis%nsgf)
               n = n + 1
               kind%first(n) = bf_start(iatom)
               kind%centre(:, n) = pbc(particles(iatom)%r, cell)
            END DO
         END ASSOCIATE
      END DO
   END SUBROUTINE init_fourier_kinds

! **************************************************************************************************
!> \brief Fourier transforms f_μ(p) = ∫ exp(i p·r) ϕ_μ(r - R_A) dr for all selected atoms. With the
!>        solid harmonics S_lm and ϕ_μ(r) = S_lm(r) Σ_i c_i exp(-α_i r²),
!>
!>          f_μ(p) = exp(i p·R_A) i^l S_lm(p) F(p²),
!>          F(p²)  = Σ_i c_i (π/α_i)^(3/2) (2α_i)^(-l) exp(-p²/(4α_i)).
!> \param p wave vector p (Cartesian)
!> \param kinds atom blocks grouped by basis
!> \param values f_μ(p), zero for masked atoms
!> \param gradient_p df_μ(p)/dp at fixed phase exp(i p·R_A), indexed (μ, Cartesian direction)
!> \param exponent_of_factor β of a factor exp(-p²/(4β)) of the caller
! **************************************************************************************************
   SUBROUTINE gaussian_basis_fourier(p, kinds, values, gradient_p, exponent_of_factor)
      REAL(KIND=dp), INTENT(IN)                          :: p(3)
      TYPE(fourier_kind_type), INTENT(IN)                :: kinds(:)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(OUT)          :: values(:)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(OUT), &
         OPTIONAL                                        :: gradient_p(:, :)
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: exponent_of_factor

      COMPLEX(KIND=dp), PARAMETER :: i_power_l(0:3) = [z_one, gaussi, -z_one, -gaussi]
      REAL(KIND=dp), PARAMETER                           :: p2_max_per_exponent = 200.0_dp

      COMPLEX(KIND=dp)                                   :: phase
      INTEGER                                            :: first, iatom, idim, ikind, ipgf, isgf, &
                                                            ishell, l, m, offset
      REAL(KIND=dp)                                      :: p2, p2_factor, radial, &
                                                            radial_derivative, term

      ! exp(-p²/4α) < 2E-22 for p² > 200 α, with the factor of the caller exp(-p²/4α - p²/4β)
      p2 = SUM(p**2)
      p2_factor = 0.0_dp
      IF (PRESENT(exponent_of_factor)) p2_factor = p2/exponent_of_factor
      values(:) = z_zero
      IF (PRESENT(gradient_p)) gradient_p(:, :) = z_zero
      DO ikind = 1, SIZE(kinds)
         ASSOCIATE (KIND => kinds(ikind))
            IF (.NOT. ASSOCIATED(kind%basis)) CYCLE
            ! the functions of the first selected atom, without its phase
            first = kind%first(1) - 1
            BLOCK
               REAL(KIND=dp) :: harmonics(2*kind%lmax + 1, 0:kind%lmax), &
                                harmonics_gradient(2*kind%lmax + 1, 3, 0:kind%lmax)
               IF (PRESENT(gradient_p)) THEN
                  CALL solid_harmonics_at_p(p, kind%lmax, kind%harmonics, harmonics, harmonics_gradient)
               ELSE
                  CALL solid_harmonics_at_p(p, kind%lmax, kind%harmonics, harmonics)
               END IF
               DO ishell = 1, SIZE(kind%shell_l)
                  l = kind%shell_l(ishell)
                  radial = 0.0_dp
                  radial_derivative = 0.0_dp
                  DO ipgf = 1, kind%shell_npgf(ishell)
                     ASSOCIATE (alpha => kind%shell_exponent(ipgf, ishell))
                        IF (p2 > (p2_max_per_exponent - p2_factor)*alpha) CYCLE
                        term = kind%shell_coefficient(ipgf, ishell)*EXP(-p2/(4.0_dp*alpha))
                        radial = radial + term
                        ! ∂F/∂p_j = p_j Σ_i (-1/(2α_i)) (...)
                        radial_derivative = radial_derivative - term/(2.0_dp*alpha)
                     END ASSOCIATE
                  END DO
                  IF (radial == 0.0_dp .AND. radial_derivative == 0.0_dp) CYCLE
                  offset = first + kind%shell_first(ishell) - 1
                  phase = i_power_l(MODULO(l, 4))
                  DO m = 1, 2*l + 1
                     values(offset + m) = phase*radial*harmonics(m, l)
                  END DO
                  IF (PRESENT(gradient_p)) THEN
                     DO idim = 1, 3
                        DO m = 1, 2*l + 1
                           gradient_p(offset + m, idim) = phase*(radial*harmonics_gradient(m, idim, l) + &
                                                                 radial_derivative*p(idim)*harmonics(m, l))
                        END DO
                     END DO
                  END IF
               END DO
            END BLOCK
            ! Apply the phase to the source block last. Strain derivatives hold p·R fixed.
            DO iatom = SIZE(kind%first), 1, -1
               offset = kind%first(iatom) - 1
               phase = EXP(gaussi*SUM(p*kind%centre(:, iatom)))
               DO isgf = 1, kind%basis%nsgf
                  values(offset + isgf) = phase*values(first + isgf)
               END DO
               IF (PRESENT(gradient_p)) THEN
                  DO idim = 1, 3
                     DO isgf = 1, kind%basis%nsgf
                        gradient_p(offset + isgf, idim) = phase*gradient_p(first + isgf, idim)
                     END DO
                  END DO
               END IF
            END DO
         END ASSOCIATE
      END DO

   END SUBROUTINE gaussian_basis_fourier

! **************************************************************************************************
!> \brief Solid harmonics S_lm(p) = Σ_c C_cm^l p_x^(c_x) p_y^(c_y) p_z^(c_z) and dS_lm(p)/dp.
!> \param p wave vector p (Cartesian)
!> \param lmax largest l
!> \param coefficients C_cm^l, indexed (Cartesian function c of l, m, l)
!> \param harmonics S_lm(p), indexed (m, l)
!> \param harmonics_gradient dS_lm(p)/dp, indexed (m, Cartesian direction, l)
! **************************************************************************************************
   PURE SUBROUTINE solid_harmonics_at_p(p, lmax, coefficients, harmonics, harmonics_gradient)
      REAL(KIND=dp), INTENT(IN)                          :: p(3)
      INTEGER, INTENT(IN)                                :: lmax
      REAL(KIND=dp), INTENT(IN)                          :: coefficients(:, :, 0:)
      REAL(KIND=dp), INTENT(OUT)                         :: harmonics(:, 0:)
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: harmonics_gradient(:, :, 0:)

      INTEGER                                            :: c(3), ico, idim, l, m
      REAL(KIND=dp)                                      :: monomial, monomial_gradient(3), &
                                                            power(-1:lmax, 3)

      ! power(-1) is multiplied by zero
      power(-1, :) = 0.0_dp
      power(0, :) = 1.0_dp
      DO l = 1, lmax
         power(l, :) = p*power(l - 1, :)
      END DO
      harmonics(:, :) = 0.0_dp
      IF (PRESENT(harmonics_gradient)) harmonics_gradient(:, :, :) = 0.0_dp
      DO l = 0, lmax
         DO ico = 1, ncoset(l) - ncoset(l - 1)
            c(:) = indco(:, ncoset(l - 1) + ico)
            monomial = power(c(1), 1)*power(c(2), 2)*power(c(3), 3)
            DO m = 1, 2*l + 1
               harmonics(m, l) = harmonics(m, l) + coefficients(ico, m, l)*monomial
            END DO
            IF (.NOT. PRESENT(harmonics_gradient)) CYCLE
            monomial_gradient(1) = c(1)*power(c(1) - 1, 1)*power(c(2), 2)*power(c(3), 3)
            monomial_gradient(2) = c(2)*power(c(1), 1)*power(c(2) - 1, 2)*power(c(3), 3)
            monomial_gradient(3) = c(3)*power(c(1), 1)*power(c(2), 2)*power(c(3) - 1, 3)
            DO idim = 1, 3
               DO m = 1, 2*l + 1
                  harmonics_gradient(m, idim, l) = harmonics_gradient(m, idim, l) + &
                                                   coefficients(ico, m, l)*monomial_gradient(idim)
               END DO
            END DO
         END DO
      END DO

   END SUBROUTINE solid_harmonics_at_p

! **************************************************************************************************
!> \brief Solid harmonics S_lm and radial parts of all shells of one basis set from the coefficients
!>        sphi of its Cartesian functions: sphi = C_cm^l c_i for the primitive i of a shell.
!> \param kind basis set, its shells and solid harmonics
! **************************************************************************************************
   SUBROUTINE solid_harmonics_and_radial_parts(kind)
      TYPE(fourier_kind_type), INTENT(INOUT)             :: kind

      INTEGER                                            :: first_co, ipgf, iset, isgf, ishell, l, &
                                                            last_co, maxpgf, n_co, n_shell, shell
      REAL(KIND=dp)                                      :: alpha
      LOGICAL :: harmonics_known(0:MAXVAL(kind%basis%lmax))

      ASSOCIATE (basis => kind%basis)
         kind%lmax = MAXVAL(basis%lmax)
         n_shell = SUM(basis%nshell(1:basis%nset))
         maxpgf = MAXVAL(basis%npgf(1:basis%nset))
         ALLOCATE (kind%shell_l(n_shell), kind%shell_first(n_shell), kind%shell_npgf(n_shell), &
                   kind%shell_exponent(maxpgf, n_shell))
         ALLOCATE (kind%shell_coefficient(maxpgf, n_shell), SOURCE=0.0_dp)
         ALLOCATE (kind%harmonics(ncoset(kind%lmax) - ncoset(kind%lmax - 1), 2*kind%lmax + 1, 0:kind%lmax), &
                   SOURCE=0.0_dp)
         harmonics_known(:) = .FALSE.
         ishell = 0
         DO iset = 1, basis%nset
            DO shell = 1, basis%nshell(iset)
               ishell = ishell + 1
               l = basis%l(shell, iset)
               isgf = basis%first_sgf(shell, iset)
               n_co = ncoset(l) - ncoset(l - 1)
               kind%shell_l(ishell) = l
               kind%shell_first(ishell) = isgf
               kind%shell_npgf(ishell) = basis%npgf(iset)
               DO ipgf = 1, basis%npgf(iset)
                  alpha = basis%zet(ipgf, iset)
                  first_co = (ipgf - 1)*ncoset(basis%lmax(iset)) + ncoset(l - 1) + 1
                  last_co = first_co + n_co - 1
                  kind%shell_exponent(ipgf, ishell) = alpha
                  ASSOCIATE (sphi => basis%sphi(first_co:last_co, isgf:isgf + 2*l))
                     IF (.NOT. harmonics_known(l) .AND. ANY(sphi /= 0.0_dp)) THEN
                        kind%harmonics(1:n_co, 1:2*l + 1, l) = sphi
                        harmonics_known(l) = .TRUE.
                     END IF
                     IF (.NOT. harmonics_known(l)) CYCLE
                     kind%shell_coefficient(ipgf, ishell) = &
                        SUM(sphi*kind%harmonics(1:n_co, 1:2*l + 1, l))/ &
                        SUM(kind%harmonics(1:n_co, 1:2*l + 1, l)**2)* &
                        (pi/alpha)**1.5_dp/(2.0_dp*alpha)**l
                  END ASSOCIATE
               END DO
            END DO
         END DO
      END ASSOCIATE

   END SUBROUTINE solid_harmonics_and_radial_parts

! **************************************************************************************************
!> \brief Adds the derivative with respect to the atomic positions R_A of
!>
!>          E = Σ_q w_q Tr[Γ(q) V_rec(q)]
!>
!>        for the reciprocal Ewald part V_rec(q) of add_ewald_reciprocal. In every periodicity
!>        V_rec(q) is a sum of terms c(p) f(p) f(p)^H, with the Fourier transform
!>        f_P(p) = ∫ exp(i p·r) φ_P(r - R_P) dr of basis function P on the atom at R_P
!>        (gaussian_basis_fourier):
!>
!>          3D:  p = q + G,  c(p) = 4π exp(-p²/(4ω²)) / (Ω p²), Ω the cell volume;
!>          slab, wire: the terms of low_dimensional_ewald_terms, p = q + G ± κ_i.
!>
!>        With df_P/dR_A = i p f_P for P on atom A, the derivative is
!>
!>          dE/dR_A = -2 Σ_q w_q Σ_p c(p) p Im Σ_(P on A) (Γ f)_P* f_P.
!>
!>        With a fixed atom-local contraction U, evaluate (U Γ Uᵀ) f as U [Γ (Uᵀ f)].
!> \param gamma_k Hermitian Γ(q) of the k points owned_k of this rank, in the contracted basis
!>        when contraction is present
!> \param qs_env QS environment: cell, atoms, basis sets
!> \param kpoints k-point mesh, q = kpoints%xkp
!> \param basis_type basis set of the functions P
!> \param omega Ewald splitting parameter ω
!> \param owned_k index in kpoints of every k point of gamma_k; indices above kpoints%nkp are
!>        skipped
!> \param weights w_q of the k points owned_k
!> \param dE_dR dE/dR_A, indexed (Cartesian direction, atom), this rank's contribution is added
!> \param virial adds -dE/dε (CP2K convention of pv_virial) for the periodic directions i, j:
!>        with p -> (1 - εᵀ) p at fixed p·R and c(p) ∝ 1/Ω (1/A, 1/L),
!>        -dE/dε_ij = -δ_ij Σ_p dc/d ln Ω f^H Γ f + Σ_p p_i dE_p/dp_j
!> \param without_q_plus_G_zero leave out the term of q + G = 0, as in add_ewald_reciprocal
!> \param contraction Atom-local reference-to-optimized basis transformations
! **************************************************************************************************
   SUBROUTINE ewald_reciprocal_forces_stress(gamma_k, qs_env, kpoints, basis_type, omega, owned_k, &
                                             weights, dE_dR, virial, without_q_plus_G_zero, contraction)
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
      TYPE(cp_2d_r_p_type), INTENT(IN), OPTIONAL         :: contraction(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'ewald_reciprocal_forces_stress'

      INTEGER                                            :: axis(3), first, g(3), handle, ikp, &
                                                            ikp_local, ix, iy, j, lmax, n(3), &
                                                            n_atom, n_batch, n_bf, n_nodes, n_opt, &
                                                            ndim
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: bf_end, bf_start
      LOGICAL                                            :: strained(3)
      REAL(KIND=dp) :: a(3, 3), b(3, 3), cutoff, factor_derivatives(2, ewald_batch_size), &
         factors(ewald_batch_size), head, head_derivatives(2), measure, p(3), p2, q(3), &
         virial_sum(3, 3), waves(3, ewald_batch_size)
      REAL(KIND=dp), ALLOCATABLE :: directions(:, :), node_weight_derivatives(:), node_weights(:), &
         nodes(:), offsets(:, :), term_derivatives(:, :), term_factors(:), term_waves(:, :), &
         weights_radial(:)
      REAL(KIND=dp)                                      :: dE_dR_sum(3, SIZE(dE_dR, 2))
      TYPE(atom_transform), ALLOCATABLE                  :: transforms(:)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(fourier_kind_type), ALLOCATABLE               :: kinds(:)
      TYPE(local_zfactor)                                :: factor
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(particle_type), POINTER                       :: particles(:)

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, cell=cell, particle_set=particles, para_env=para_env)
      CALL get_basis_sizes(qs_env, n_atom, basis_type, bf_start, bf_end, n_bf)
      ndim = COUNT(cell%perd /= 0)
      strained(:) = cell%perd /= 0
      CALL init_fourier_kinds(qs_env, basis_type, bf_start, bf_end, kinds, lmax)
      cutoff = 2.0_dp*omega*SQRT(ewald_tail_exponent + ewald_lmax_margin*lmax)
      n_opt = n_bf
      IF (PRESENT(contraction)) THEN
         CALL init_atom_transforms(contraction, bf_start, bf_end, transforms, n_opt)
      END IF
      CPASSERT(SIZE(gamma_k, 1) == n_opt .AND. SIZE(gamma_k, 2) == n_opt)
      IF (ndim < 3) THEN
         IF (PRESENT(without_q_plus_G_zero)) THEN
            CPASSERT(.NOT. without_q_plus_G_zero .OR. ndim == 2)
         END IF
         axis(1:ndim) = PACK([1, 2, 3], cell%perd /= 0)
         a = 0.0_dp
         a(:, 1:ndim) = cell%hmat(:, axis(1:ndim))
         CALL low_dimensional_ewald_quadrature(ndim, a, particles, cutoff, lmax, ewald_batch_dense, &
                                               b, measure, directions, nodes, weights_radial)
         n_nodes = SIZE(nodes)*SIZE(directions, 2)
         ALLOCATE (offsets(3, n_nodes), node_weights(n_nodes), node_weight_derivatives(n_nodes), &
                   term_waves(3, 2*n_nodes + 1), term_factors(2*n_nodes + 1), &
                   term_derivatives(2, 2*n_nodes + 1))
      END IF
      dE_dR_sum(:, :) = 0.0_dp
      virial_sum(:, :) = 0.0_dp
      CPASSERT(SIZE(owned_k) == SIZE(gamma_k, 3) .AND. SIZE(weights) == SIZE(gamma_k, 3))
      DO ikp_local = 1, SIZE(owned_k)
         ikp = owned_k(ikp_local)
         IF (ikp > kpoints%nkp) CYCLE
         IF (weights(ikp_local) == 0.0_dp) CYCLE
         IF (ndim == 3) THEN
            ! Small cells have too few waves per k point to amortize the upload.
            IF (n_opt >= 1024) CALL factor%upload(gamma_k(:, :, ikp_local), para_env%num_pe)
            g = 0
            DO
               CALL next_ewald_batch(cell, kpoints%xkp(:, ikp), omega, cutoff, without_q_plus_G_zero, &
                                     g, waves, factors, n_batch)
               IF (n_batch == 0) EXIT
               ! c(p) = 4π exp(-p²/(4ω²))/(Ω p²)
               DO j = 1, n_batch
                  p2 = DOT_PRODUCT(waves(:, j), waves(:, j))
                  factor_derivatives(1, j) = 0.0_dp
                  IF (p2 > 0.0_dp) factor_derivatives(1, j) = -factors(j)*(0.25_dp/omega**2 + 1.0_dp/p2)
                  factor_derivatives(2, j) = -factors(j)
               END DO
               CALL add_ewald_batch_forces_stress(gamma_k(:, :, ikp_local), weights(ikp_local), &
                                                  waves(:, 1:n_batch), factors(1:n_batch), &
                                                  kinds, transforms, bf_start, bf_end, &
                                                  dE_dR_sum, strained, &
                                                  factor_derivatives(:, 1:n_batch), virial_sum, factor)
            END DO
            CALL factor%release()
         ELSE
            q = 0.0_dp
            q(1:ndim) = kpoints%xkp(axis(1:ndim), ikp)
            n = CEILING(cutoff*NORM2(a, DIM=1)/twopi + ABS(q))
            DO iy = -n(2), n(2)
               DO ix = -n(1), n(1)
                  p = b(:, 1)*(q(1) + REAL(ix, dp)) + b(:, 2)*(q(2) + REAL(iy, dp))
                  IF (NORM2(p) > cutoff) CYCLE
                  CALL low_dimensional_ewald_terms(ndim, p, measure, omega, cutoff, nodes, &
                                                   weights_radial, directions, head, offsets, &
                                                   node_weights, head_derivatives, node_weight_derivatives, &
                                                   without_q_plus_G_zero)
                  term_waves(:, 1) = p
                  term_factors(1) = head - 2.0_dp*SUM(node_weights)
                  term_derivatives(1, 1) = head_derivatives(1) - 2.0_dp*SUM(node_weight_derivatives)
                  term_derivatives(2, 1) = head_derivatives(2) + 2.0_dp*SUM(node_weights)
                  term_waves(:, 2:n_nodes + 1) = SPREAD(p, 2, n_nodes) + offsets
                  term_waves(:, n_nodes + 2:) = SPREAD(p, 2, n_nodes) - offsets
                  term_factors(2:n_nodes + 1) = node_weights
                  term_factors(n_nodes + 2:) = node_weights
                  term_derivatives(1, 2:n_nodes + 1) = node_weight_derivatives
                  term_derivatives(1, n_nodes + 2:) = node_weight_derivatives
                  term_derivatives(2, 2:n_nodes + 1) = -node_weights
                  term_derivatives(2, n_nodes + 2:) = -node_weights
                  DO first = 1, 2*n_nodes + 1, ewald_batch_size
                     n_batch = MIN(ewald_batch_size, 2*n_nodes + 2 - first)
                     CALL add_ewald_batch_forces_stress(gamma_k(:, :, ikp_local), weights(ikp_local), &
                                                        term_waves(:, first:first + n_batch - 1), &
                                                        term_factors(first:first + n_batch - 1), &
                                                        kinds, transforms, bf_start, bf_end, &
                                                        dE_dR_sum, strained, &
                                                        term_derivatives(:, first:first + n_batch - 1), &
                                                        virial_sum, factor)
                  END DO
               END DO
            END DO
         END IF
      END DO
      dE_dR(:, :) = dE_dR + dE_dR_sum
      IF (PRESENT(virial)) virial(:, :) = virial + virial_sum

      CALL timestop(handle)

   END SUBROUTINE ewald_reciprocal_forces_stress

! **************************************************************************************************
!> \brief Forces and strain derivative of one batch of terms c(p) f(p) f(p)^H of the reciprocal
!>        Ewald sum (ewald_reciprocal_forces_stress).
!> \param gamma Hermitian Γ(q), in the contracted basis when transforms is allocated
!> \param weight w_q
!> \param waves wave vectors p of the batch, indexed (Cartesian, term)
!> \param factors c(p)
!> \param kinds atom blocks grouped by basis (init_fourier_kinds)
!> \param transforms atom-local contraction, unallocated without one
!> \param bf_start first basis function of each atom
!> \param bf_end last basis function of each atom
!> \param dE_dR_sum dE/dR_A, indexed (Cartesian direction, atom), added to
!> \param strained periodic directions, the components ij of virial_sum with both strained
!> \param factor_derivatives dc/d|p_per|² and dc/d ln Ω of each term, with the component p_per of
!>        p along the periodic directions and the volume Ω (area A, length L)
!> \param virial_sum -dE/dε, added to
!> \param factor optional device copy of gamma for all batches of this k point
! **************************************************************************************************
   SUBROUTINE add_ewald_batch_forces_stress(gamma, weight, waves, factors, kinds, transforms, &
                                            bf_start, bf_end, dE_dR_sum, strained, &
                                            factor_derivatives, virial_sum, factor)
      COMPLEX(KIND=dp), INTENT(IN)                       :: gamma(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: weight, waves(:, :), factors(:)
      TYPE(fourier_kind_type), INTENT(IN)                :: kinds(:)
      TYPE(atom_transform), ALLOCATABLE, INTENT(IN)      :: transforms(:)
      INTEGER, INTENT(IN)                                :: bf_start(:), bf_end(:)
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR_sum(:, :)
      LOGICAL, INTENT(IN)                                :: strained(3)
      REAL(KIND=dp), INTENT(IN)                          :: factor_derivatives(:, :)
      REAL(KIND=dp), INTENT(INOUT)                       :: virial_sum(3, 3)
      TYPE(local_zfactor), INTENT(INOUT)                 :: factor

      COMPLEX(KIND=dp), ALLOCATABLE                      :: f_opt(:, :), fourier_basis(:, :), &
                                                            fourier_p(:, :, :), gamma_f(:, :), &
                                                            gamma_f_opt(:, :)
      INTEGER                                            :: iatom, idim, j, n_batch, n_bf, n_opt
      REAL(KIND=dp) :: batch_virial(3, 3), energy_p, p(3), p_per(3), prefactor, &
         batch_dE_dR(3, SIZE(dE_dR_sum, 2))

      n_batch = SIZE(waves, 2)
      n_bf = bf_end(SIZE(bf_end))
      n_opt = SIZE(gamma, 1)
      ALLOCATE (fourier_basis(n_bf, n_batch), fourier_p(n_bf, 3, n_batch), gamma_f(n_bf, n_batch))
      batch_dE_dR(:, :) = 0.0_dp
      batch_virial(:, :) = 0.0_dp
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) &
!$OMP    SHARED(n_batch, waves, kinds, fourier_basis, fourier_p) PRIVATE(j)
      DO j = 1, n_batch
         CALL gaussian_basis_fourier(waves(:, j), kinds, fourier_basis(:, j), &
                                     gradient_p=fourier_p(:, :, j))
      END DO
!$OMP END PARALLEL DO
      IF (ALLOCATED(transforms)) THEN
         ALLOCATE (f_opt(n_opt, n_batch), gamma_f_opt(n_opt, n_batch))
         CALL transform_panel(transforms, n_batch, fourier_basis, f_opt, expand=.FALSE.)
         CALL factor%multiply(gamma, f_opt, gamma_f_opt)
         CALL transform_panel(transforms, n_batch, gamma_f_opt, gamma_f, expand=.TRUE.)
      ELSE
         CALL factor%multiply(gamma, fourier_basis, gamma_f)
      END IF
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) REDUCTION(+:batch_virial, batch_dE_dR) &
!$OMP    SHARED(n_batch, waves, factors, factor_derivatives, weight, fourier_basis, fourier_p, &
!$OMP           gamma_f, bf_start, bf_end, strained) &
!$OMP    PRIVATE(j, p, p_per, prefactor, energy_p, idim, iatom)
      DO j = 1, n_batch
         p = waves(:, j)
         p_per(:) = MERGE(p, 0.0_dp, strained)
         prefactor = weight*factors(j)
         energy_p = weight*REAL(DOT_PRODUCT(fourier_basis(:, j), gamma_f(:, j)), dp)
         DO idim = 1, 3
            IF (strained(idim)) batch_virial(idim, idim) = batch_virial(idim, idim) - &
                                                           factor_derivatives(2, j)*energy_p
         END DO
         DO idim = 1, 3
            IF (.NOT. strained(idim)) CYCLE
            ! d(c f^H Γ f)/dp_j = 2 p_j dc/d|p_per|² f^H Γ f + 2 c Re[(Γ f)^H df/dp_j]
            batch_virial(:, idim) = batch_virial(:, idim) + p_per(:)*( &
                                    2.0_dp*p(idim)*factor_derivatives(1, j)*energy_p + &
                                    2.0_dp*prefactor*REAL(DOT_PRODUCT(gamma_f(:, j), fourier_p(:, idim, j)), dp))
         END DO
         IF (DOT_PRODUCT(p, p) <= 0.0_dp) CYCLE
         DO iatom = 1, SIZE(bf_start)
            batch_dE_dR(:, iatom) = batch_dE_dR(:, iatom) - 2.0_dp*prefactor*p* &
                                    AIMAG(DOT_PRODUCT(gamma_f(bf_start(iatom):bf_end(iatom), j), &
                                                      fourier_basis(bf_start(iatom):bf_end(iatom), j)))
         END DO
      END DO
!$OMP END PARALLEL DO
      dE_dR_sum(:, :) = dE_dR_sum + batch_dE_dR
      virial_sum(:, :) = virial_sum + batch_virial

   END SUBROUTINE add_ewald_batch_forces_stress

END MODULE kpoint_coulomb_2c
