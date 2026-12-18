/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2026 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: BSD-3-Clause                                     */
/*----------------------------------------------------------------------------*/
#ifndef OFFLOAD_BLAS_H
#define OFFLOAD_BLAS_H

#include "offload_runtime.h"

#include <stdio.h>
#include <stdlib.h>

#if defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP)
#if defined(__OFFLOAD_CUDA)
#include <cublas_v2.h>
typedef cublasHandle_t offload_blasHandle;
typedef cublasOperation_t offload_blasOperation;
typedef cublasStatus_t offload_blasStatus;
#define OFFLOAD_BLAS_SUCCESS CUBLAS_STATUS_SUCCESS
#define OFFLOAD_BLAS_OP_N CUBLAS_OP_N
#define OFFLOAD_BLAS_OP_T CUBLAS_OP_T
#else
#include <hipblas/hipblas.h>
typedef hipblasHandle_t offload_blasHandle;
typedef hipblasOperation_t offload_blasOperation;
typedef hipblasStatus_t offload_blasStatus;
#define OFFLOAD_BLAS_SUCCESS HIPBLAS_STATUS_SUCCESS
#define OFFLOAD_BLAS_OP_N HIPBLAS_OP_N
#define OFFLOAD_BLAS_OP_T HIPBLAS_OP_T
#endif

#define OFFLOAD_BLAS_CHECK(cmd)                                                \
  do {                                                                         \
    const offload_blasStatus status = (cmd);                                   \
    if (status != OFFLOAD_BLAS_SUCCESS) {                                      \
      fprintf(stderr, "ERROR: %s failed (status %d) at %s:%d\n", #cmd,         \
              (int)status, __FILE__, __LINE__);                                \
      abort();                                                                 \
    }                                                                          \
  } while (0)

static inline void offload_blasCreate(offload_blasHandle *handle) {
#if defined(__OFFLOAD_CUDA)
  OFFLOAD_BLAS_CHECK(cublasCreate(handle));
#else
  OFFLOAD_BLAS_CHECK(hipblasCreate(handle));
#endif
}

static inline void offload_blasSetStream(offload_blasHandle handle,
                                         offloadStream_t stream) {
#if defined(__OFFLOAD_CUDA)
  OFFLOAD_BLAS_CHECK(cublasSetStream(handle, stream));
#else
  OFFLOAD_BLAS_CHECK(hipblasSetStream(handle, stream));
#endif
}

static inline void offload_blasDestroy(offload_blasHandle handle) {
#if defined(__OFFLOAD_CUDA)
  OFFLOAD_BLAS_CHECK(cublasDestroy(handle));
#else
  OFFLOAD_BLAS_CHECK(hipblasDestroy(handle));
#endif
}

// Column-major matrices on the device, with alpha and beta on the host.
static inline void offload_blasDgemm(offload_blasHandle handle,
                                     offload_blasOperation transa,
                                     offload_blasOperation transb, int m, int n,
                                     int k, const double *alpha,
                                     const double *a, int lda, const double *b,
                                     int ldb, const double *beta, double *c,
                                     int ldc) {
#if defined(__OFFLOAD_CUDA)
  OFFLOAD_BLAS_CHECK(cublasDgemm(handle, transa, transb, m, n, k, alpha, a, lda,
                                 b, ldb, beta, c, ldc));
#else
  OFFLOAD_BLAS_CHECK(hipblasDgemm(handle, transa, transb, m, n, k, alpha, a,
                                  lda, b, ldb, beta, c, ldc));
#endif
}

// Strides count elements, not bytes. A zero input stride reuses one matrix.
static inline void offload_blasDgemmStridedBatched(
    offload_blasHandle handle, offload_blasOperation transa,
    offload_blasOperation transb, int m, int n, int k, const double *alpha,
    const double *a, int lda, long long stride_a, const double *b, int ldb,
    long long stride_b, const double *beta, double *c, int ldc,
    long long stride_c, int count) {
#if defined(__OFFLOAD_CUDA)
  OFFLOAD_BLAS_CHECK(cublasDgemmStridedBatched(
      handle, transa, transb, m, n, k, alpha, a, lda, stride_a, b, ldb,
      stride_b, beta, c, ldc, stride_c, count));
#else
  OFFLOAD_BLAS_CHECK(hipblasDgemmStridedBatched(
      handle, transa, transb, m, n, k, alpha, a, lda, stride_a, b, ldb,
      stride_b, beta, c, ldc, stride_c, count));
#endif
}

#endif // defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP)
#endif // OFFLOAD_BLAS_H
