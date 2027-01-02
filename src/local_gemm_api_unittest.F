!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!
PROGRAM local_gemm_api_unittest
   USE input_constants,                 ONLY: do_dgemm_blas,&
                                              do_dgemm_spla
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE local_gemm_api,                  ONLY: local_dmatrix,&
                                              local_gemm_pool_type,&
                                              local_gemm_set_library,&
                                              local_zmatrix
   USE message_passing,                 ONLY: mp_comm_type,&
                                              mp_world_finalize,&
                                              mp_world_init
   USE offload_api,                     ONLY: offload_get_device_count,&
                                              offload_set_chosen_device

   IMPLICIT NONE

   TYPE(mp_comm_type) :: comm
   TYPE(local_gemm_pool_type) :: pool
   INTEGER :: devices

   CALL mp_world_init(comm)
   devices = offload_get_device_count()
   IF (devices > 0) CALL offload_set_chosen_device(MOD(comm%mepos, devices))

   ! A prepared BLAS context does not imply device storage.
   CALL local_gemm_set_library(do_dgemm_blas)
   CALL pool%prepare(2)
   IF (pool%is_resident()) ERROR STOP "BLAS pool is resident"
   CALL check_products(pool)

   ! Exercise the same products with resident buffers when supported.
   CALL local_gemm_set_library(do_dgemm_spla)
   CALL pool%prepare_matrices(2, comm%num_pe, [6_int_8, 4_int_8, 8_int_8], [2, 1, 1], resident_workers=1)
   IF (SIZE(pool%worker) /= MERGE(1, 2, pool%is_resident())) ERROR STOP "Wrong worker count"
   CALL check_products(pool)

   ! A buffer larger than the offload interface can represent must force fallback.
   CALL pool%prepare_matrices(2, comm%num_pe, [HUGE(0_int_8)], [1], resident_workers=1)
   IF (pool%is_resident() .OR. SIZE(pool%worker) /= 2) ERROR STOP "Expected host fallback"
   CALL check_products(pool)
   CALL pool%release()
   CALL pool%prepare_host(1)
   IF (pool%is_resident() .OR. SIZE(pool%worker) /= 1) ERROR STOP "Explicit host preparation"
   CALL check_products(pool)
   CALL pool%release()
   IF (pool%is_resident() .OR. ALLOCATED(pool%worker)) ERROR STOP "Pool was not released"
   CALL mp_world_finalize()

CONTAINS

! **************************************************************************************************
!> \brief Compare panel and matrix overloads with the corresponding dense products.
!> \param contexts prepared pool
! **************************************************************************************************
   SUBROUTINE check_products(contexts)
      TYPE(local_gemm_pool_type), INTENT(INOUT)          :: contexts

      COMPLEX(KIND=dp), PARAMETER                        :: alpha = (0.5_dp, -1.0_dp), &
                                                            beta = (-0.5_dp, 0.25_dp)
      REAL(KIND=dp), PARAMETER                           :: tol = 1.0E-12_dp

      COMPLEX(KIND=dp)                                   :: expected(2, 2), panel(2, 2), &
                                                            z_product(2, 2)
      COMPLEX(KIND=dp), TARGET                           :: z(2, 2)
      REAL(KIND=dp)                                      :: ref(2, 2)
      REAL(KIND=dp), TARGET                              :: a(3, 2), b(3, 2), c(2, 2)
      TYPE(local_dmatrix)                                :: left, product, right
      TYPE(local_zmatrix)                                :: factor

      a = RESHAPE([1.0_dp, 2.0_dp, -1.0_dp, 3.0_dp, 1.0_dp, 4.0_dp], SHAPE(a))
      b = a + 1.0_dp
      c = 2.0_dp
      ref = 0.5_dp*MATMUL(TRANSPOSE(a), b) - c
      CALL left%create(contexts, a)
      CALL left%upload(a)
      CALL contexts%worker(1)%gemm('T', 'N', 2, 2, 3, 0.5_dp, left, b, -1.0_dp, c)
      IF (.NOT. ALL(ABS(c - ref) < tol)) ERROR STOP "Real panel product"

      c = 2.0_dp
      CALL right%create(contexts, b)
      CALL right%upload(b)
      CALL product%create(contexts, c)
      CALL product%upload(c)
      CALL contexts%worker(1)%gemm('T', 'N', 2, 2, 3, 0.5_dp, left, right, -1.0_dp, product)
      CALL product%download(c)
      IF (.NOT. ALL(ABS(c - ref) < tol)) ERROR STOP "Real matrix product"
      ! Use the same submatrix offsets as the tiled matrix interface.
      ref = MATMUL(TRANSPOSE(a(2:, :)), b(2:, :))
      CALL contexts%worker(1)%gemm('T', 'N', 2, 2, 2, 1.0_dp, left, right, 0.0_dp, product, &
                                   factor_row=2, multiplier_row=2)
      CALL product%download(c)
      IF (.NOT. ALL(ABS(c - ref) < tol)) ERROR STOP "Matrix product with row offsets"
      CALL product%free()
      CALL right%free()
      CALL left%free()

      z = CMPLX(a(:2, :), b(2:, :), KIND=dp)
      panel = TRANSPOSE(z)
      CALL factor%create(contexts, z)
      CALL factor%upload(z)
      CALL contexts%worker(1)%gemm('N', 'N', 2, 2, 2, (1.0_dp, 0.0_dp), factor, panel, (0.0_dp, 0.0_dp), z_product)
      IF (.NOT. ALL(ABS(z_product - MATMUL(z, panel)) < tol)) ERROR STOP "Complex panel product"
      expected = alpha*MATMUL(CONJG(TRANSPOSE(z)), panel) + beta*z_product
      CALL contexts%worker(1)%gemm('C', 'N', 2, 2, 2, alpha, factor, panel, beta, z_product)
      IF (.NOT. ALL(ABS(z_product - expected) < tol)) ERROR STOP "Reused complex factor"
      CALL factor%free()
   END SUBROUTINE check_products
END PROGRAM local_gemm_api_unittest
