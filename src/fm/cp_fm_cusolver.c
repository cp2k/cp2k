/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2026 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: GPL-2.0-or-later                                 */
/*----------------------------------------------------------------------------*/

#if defined(__CUSOLVER) || defined(__CUSOLVERMP)

#include "../base/cp_assert.h"
#include "../offload/offload_library.h"
#include <cuComplex.h>
#include <cuda_runtime.h>
#include <cusolverDn.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if defined(__CUSOLVERMP)
#include <cusolverMp.h>
#include <mpi.h>
#if defined(__CUSOLVERMP_NCCL)
#include <nccl.h>
#else
#include <cal.h>
#endif
#endif

/*******************************************************************************
 * \brief Run given CUDA command and upon failure abort with a nice message.
 * \author Ole Schuett
 ******************************************************************************/
#define CUDA_CHECK(cmd)                                                        \
  do {                                                                         \
    cudaError_t status = cmd;                                                  \
    if (status != cudaSuccess) {                                               \
      fprintf(stderr, "ERROR: %s %s %d\n", cudaGetErrorString(status),         \
              __FILE__, __LINE__);                                             \
      abort();                                                                 \
    }                                                                          \
  } while (0)

#if defined(__CUSOLVERMP_NCCL)
/*******************************************************************************
 * \brief Run given NCCL command and upon failure abort with a nice message.
 * \author Jiri Vyskocil
 ******************************************************************************/
#define NCCL_CHECK(cmd)                                                        \
  do {                                                                         \
    ncclResult_t status = cmd;                                                 \
    if (status != ncclSuccess) {                                               \
      fprintf(stderr, "ERROR: %s %s %d\n", ncclGetErrorString(status),         \
              __FILE__, __LINE__);                                             \
      abort();                                                                 \
    }                                                                          \
  } while (0)

/*******************************************************************************
 * \brief Check that the selected CUDA device is visible to this MPI rank.
 ******************************************************************************/
static void check_nccl_device_visibility(MPI_Comm comm,
                                         const int local_device) {
  int device_count = 0;
  CUDA_CHECK(cudaGetDeviceCount(&device_count));

  int rank;
  MPI_Comm_rank(comm, &rank);

  if (device_count <= 0) {
    fprintf(stderr,
            "ERROR: cuSOLVERMp with NCCL requires at least one visible GPU. "
            "No CUDA device is visible to MPI rank %d.\n",
            rank);
    MPI_Abort(comm, EXIT_FAILURE);
  }

  if (local_device < 0 || local_device >= device_count) {
    fprintf(stderr,
            "ERROR: cuSOLVERMp with NCCL selected invalid CUDA device %d on "
            "MPI rank %d; %d CUDA device(s) are visible to this rank.\n",
            local_device, rank, device_count);
    MPI_Abort(comm, EXIT_FAILURE);
  }
}

#elif defined(__CUSOLVERMP)
/*******************************************************************************
 * \brief Decode given cal error.
 * \author Ole Schuett
 ******************************************************************************/
static char *calGetErrorString(calError_t status) {
  switch (status) {
  case CAL_OK:
    return "CAL_OK";
  case CAL_ERROR:
    return "CAL_ERROR";
  case CAL_ERROR_INVALID_PARAMETER:
    return "CAL_ERROR_INVALID_PARAMETER";
  case CAL_ERROR_INTERNAL:
    return "CAL_ERROR_INTERNAL";
  case CAL_ERROR_CUDA:
    return "CAL_ERROR_CUDA";
  case CAL_ERROR_UCC:
    return "CAL_ERROR_UCC";
  case CAL_ERROR_NOT_SUPPORTED:
    return "CAL_ERROR_NOT_SUPPORTED";
  case CAL_ERROR_INPROGRESS:
    return "CAL_ERROR_INPROGRESS";
  default:
    return "CAL UNKNOWN ERROR";
  }
}

/*******************************************************************************
 * \brief Run given cal command and upon failure abort with a nice message.
 * \author Ole Schuett
 ******************************************************************************/
#define CAL_CHECK(cmd)                                                         \
  do {                                                                         \
    calError_t status = cmd;                                                   \
    if (status != CAL_OK) {                                                    \
      fprintf(stderr, "ERROR: %s %s %d\n", calGetErrorString(status),          \
              __FILE__, __LINE__);                                             \
      abort();                                                                 \
    }                                                                          \
  } while (0)

/*******************************************************************************
 * \brief Callback for cal library to initiate an allgather operation.
 * \author Ole Schuett
 ******************************************************************************/
static calError_t allgather(void *src_buf, void *recv_buf, size_t size,
                            void *data, void **req) {
  const MPI_Comm comm = *(MPI_Comm *)data;
  MPI_Request *request = malloc(sizeof(MPI_Request));
  *req = request;
  const int status = MPI_Iallgather(src_buf, size, MPI_BYTE, recv_buf, size,
                                    MPI_BYTE, comm, request);
  return (status == MPI_SUCCESS) ? CAL_OK : CAL_ERROR;
}

/*******************************************************************************
 * \brief Callback for cal library to test if a request has completed.
 * \author Ole Schuett
 ******************************************************************************/
static calError_t req_test(void *req) {
  MPI_Request *request = (MPI_Request *)(req);
  int completed;
  const int status = MPI_Test(request, &completed, MPI_STATUS_IGNORE);
  if (status != MPI_SUCCESS) {
    return CAL_ERROR;
  }
  return completed ? CAL_OK : CAL_ERROR_INPROGRESS;
}

/*******************************************************************************
 * \brief Callback for cal library to free a request.
 * \author Ole Schuett
 ******************************************************************************/
static calError_t req_free(void *req) {
  free(req);
  return CAL_OK;
}
#endif /* __CUSOLVERMP_NCCL */

/*******************************************************************************
 * \brief Decode given cusolver error.
 * \author Ole Schuett
 ******************************************************************************/
static char *cusolverGetErrorString(cusolverStatus_t status) {
  switch (status) {
  case CUSOLVER_STATUS_SUCCESS:
    return "CUSOLVER_STATUS_SUCCESS";
  case CUSOLVER_STATUS_NOT_INITIALIZED:
    return "CUSOLVER_STATUS_NOT_INITIALIZED";
  case CUSOLVER_STATUS_ALLOC_FAILED:
    return "CUSOLVER_STATUS_ALLOC_FAILED";
  case CUSOLVER_STATUS_INVALID_VALUE:
    return "CUSOLVER_STATUS_INVALID_VALUE";
  case CUSOLVER_STATUS_ARCH_MISMATCH:
    return "CUSOLVER_STATUS_ARCH_MISMATCH";
  case CUSOLVER_STATUS_MAPPING_ERROR:
    return "CUSOLVER_STATUS_MAPPING_ERROR";
  case CUSOLVER_STATUS_EXECUTION_FAILED:
    return "CUSOLVER_STATUS_EXECUTION_FAILED";
  case CUSOLVER_STATUS_INTERNAL_ERROR:
    return "CUSOLVER_STATUS_INTERNAL_ERROR";
  case CUSOLVER_STATUS_MATRIX_TYPE_NOT_SUPPORTED:
    return "CUSOLVER_STATUS_MATRIX_TYPE_NOT_SUPPORTED";
  case CUSOLVER_STATUS_NOT_SUPPORTED:
    return "CUSOLVER_STATUS_NOT_SUPPORTED";
  case CUSOLVER_STATUS_ZERO_PIVOT:
    return "CUSOLVER_STATUS_ZERO_PIVOT";
  case CUSOLVER_STATUS_INVALID_LICENSE:
    return "CUSOLVER_STATUS_INVALID_LICENSE";
  case CUSOLVER_STATUS_IRS_PARAMS_NOT_INITIALIZED:
    return "CUSOLVER_STATUS_IRS_PARAMS_NOT_INITIALIZED";
  case CUSOLVER_STATUS_IRS_PARAMS_INVALID:
    return "CUSOLVER_STATUS_IRS_PARAMS_INVALID";
  case CUSOLVER_STATUS_IRS_PARAMS_INVALID_PREC:
    return "CUSOLVER_STATUS_IRS_PARAMS_INVALID_PREC";
  case CUSOLVER_STATUS_IRS_PARAMS_INVALID_REFINE:
    return "CUSOLVER_STATUS_IRS_PARAMS_INVALID_REFINE";
  case CUSOLVER_STATUS_IRS_PARAMS_INVALID_MAXITER:
    return "CUSOLVER_STATUS_IRS_PARAMS_INVALID_MAXITER";
  case CUSOLVER_STATUS_IRS_INTERNAL_ERROR:
    return "CUSOLVER_STATUS_IRS_INTERNAL_ERROR";
  case CUSOLVER_STATUS_IRS_NOT_SUPPORTED:
    return "CUSOLVER_STATUS_IRS_NOT_SUPPORTED";
  case CUSOLVER_STATUS_IRS_OUT_OF_RANGE:
    return "CUSOLVER_STATUS_IRS_OUT_OF_RANGE";
  case CUSOLVER_STATUS_IRS_NRHS_NOT_SUPPORTED_FOR_REFINE_GMRES:
    return "CUSOLVER_STATUS_IRS_NRHS_NOT_SUPPORTED_FOR_REFINE_GMRES";
  case CUSOLVER_STATUS_IRS_INFOS_NOT_INITIALIZED:
    return "CUSOLVER_STATUS_IRS_INFOS_NOT_INITIALIZED";
  case CUSOLVER_STATUS_IRS_INFOS_NOT_DESTROYED:
    return "CUSOLVER_STATUS_IRS_INFOS_NOT_DESTROYED";
  case CUSOLVER_STATUS_IRS_MATRIX_SINGULAR:
    return "CUSOLVER_STATUS_IRS_MATRIX_SINGULAR";
  case CUSOLVER_STATUS_INVALID_WORKSPACE:
    return "CUSOLVER_STATUS_INVALID_WORKSPACE";
  default:
    return "CUSOLVER UNKNOWN ERROR";
  }
}

/*******************************************************************************
 * \brief Run given cusolver command and upon failure abort with a nice message.
 * \author Ole Schuett
 ******************************************************************************/
#define CUSOLVER_CHECK(cmd)                                                    \
  do {                                                                         \
    cusolverStatus_t status = cmd;                                             \
    if (status != CUSOLVER_STATUS_SUCCESS) {                                   \
      fprintf(stderr, "ERROR: %s %s %d\n", cusolverGetErrorString(status),     \
              __FILE__, __LINE__);                                             \
      abort();                                                                 \
    }                                                                          \
  } while (0)

/*******************************************************************************
 * \brief cuSOLVER execution resources owned by a BLACS environment.
 ******************************************************************************/
typedef struct {
  int device, nprow, npcol;
  cudaStream_t stream;
  cusolverDnHandle_t dense;
#if defined(__CUSOLVERMP)
  MPI_Comm comm;
  cusolverMpHandle_t handle;
  cusolverMpGrid_t grid;
#if defined(__CUSOLVERMP_NCCL)
  ncclComm_t nccl_comm;
#else
  cal_comm_t cal_comm;
#endif
#endif
} cp_fm_cusolver_context;

/*******************************************************************************
 * \brief Check once per solve communicator that each rank has its own device.
 * CUDA ordinals can differ between processes even for the same physical GPU.
 ******************************************************************************/
int cp_fm_cusolver_devices_ok(int fortran_comm) {
#if defined(__CUSOLVERMP)
  MPI_Comm comm = MPI_Comm_f2c(fortran_comm);
  const int device = offload_get_chosen_device();
  int ok = (device >= 0), ranks;
  MPI_Comm_size(comm, &ranks);
  if (ranks == 1)
    return ok;
  MPI_Comm node;
  MPI_Comm_split_type(comm, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &node);
  int nlocal, rank;
  MPI_Comm_size(node, &nlocal);
  MPI_Comm_rank(node, &rank);
  if (nlocal > 1) {
    struct cudaDeviceProp prop = {0};
    if (ok)
      CUDA_CHECK(cudaGetDeviceProperties(&prop, device));
    cudaUUID_t *ids = malloc(nlocal * sizeof(*ids));
    cp_assert(ids);
    MPI_Allgather(&prop.uuid, sizeof(*ids), MPI_BYTE, ids, sizeof(*ids),
                  MPI_BYTE, node);
    for (int i = 0; i < rank; ++i) {
      if (memcmp(&ids[i], &prop.uuid, sizeof(*ids)) == 0)
        ok = 0;
    }
    free(ids);
  }
  MPI_Comm_free(&node);
  MPI_Allreduce(MPI_IN_PLACE, &ok, 1, MPI_INT, MPI_MIN, comm);
  return ok;
#else
  (void)fortran_comm;
  return offload_get_chosen_device() >= 0;
#endif
}

void cp_fm_cusolver_context_destroy(void **context);

/*******************************************************************************
 * \brief Lazily initialize the execution resources for a BLACS environment.
 ******************************************************************************/
static cp_fm_cusolver_context *get_context(void **context,
                                           const int fortran_comm,
                                           const int nprow, const int npcol,
                                           const int local) {
  const int device = offload_get_chosen_device();
#if defined(__CUSOLVERMP)
  MPI_Comm comm = MPI_Comm_f2c(fortran_comm);
#else
  (void)fortran_comm;
  cp_assert(local);
#endif
  cp_fm_cusolver_context *ctx = *context;
  if (ctx && (ctx->dense != NULL) != local) {
    cp_fm_cusolver_context_destroy(context);
    ctx = NULL;
  }
#if defined(__CUSOLVERMP_NCCL)
  if (!ctx && !local) {
    check_nccl_device_visibility(comm, device);
  }
#endif
  offload_activate_chosen_device();
  if (ctx) {
#if defined(__CUSOLVERMP)
    int comparison;
    MPI_Comm_compare(comm, ctx->comm, &comparison);
    cp_assert(comparison == MPI_IDENT || comparison == MPI_CONGRUENT);
#endif
    cp_assert(ctx->device == device && ctx->nprow == nprow &&
              ctx->npcol == npcol);
    return ctx;
  }

  ctx = calloc(1, sizeof(*ctx));
  cp_assert(ctx);
#if defined(__CUSOLVERMP)
  MPI_Comm_dup(comm, &ctx->comm);
#endif
  ctx->device = device;
  ctx->nprow = nprow;
  ctx->npcol = npcol;
  CUDA_CHECK(cudaStreamCreate(&ctx->stream));
  if (local) {
    CUSOLVER_CHECK(cusolverDnCreate(&ctx->dense));
    CUSOLVER_CHECK(cusolverDnSetStream(ctx->dense, ctx->stream));
    *context = ctx;
    return ctx;
  }
#if defined(__CUSOLVERMP)
  int rank, nranks;
  MPI_Comm_rank(ctx->comm, &rank);
  MPI_Comm_size(ctx->comm, &nranks);

#if defined(__CUSOLVERMP_NCCL)
  ncclUniqueId nccl_id;
  if (rank == 0) {
    NCCL_CHECK(ncclGetUniqueId(&nccl_id));
  }
  MPI_Bcast(&nccl_id, sizeof(nccl_id), MPI_BYTE, 0, ctx->comm);
  NCCL_CHECK(ncclCommInitRank(&ctx->nccl_comm, nranks, nccl_id, rank));
#else
  cal_comm_create_params_t params;
  params.allgather = &allgather;
  params.req_test = &req_test;
  params.req_free = &req_free;
  params.data = &ctx->comm;
  params.rank = rank;
  params.nranks = nranks;
  params.local_device = device;
  CAL_CHECK(cal_comm_create(params, &ctx->cal_comm));
#endif

  CUSOLVER_CHECK(cusolverMpCreate(&ctx->handle, device, ctx->stream));
#if defined(__CUSOLVERMP_NCCL)
  CUSOLVER_CHECK(cusolverMpCreateDeviceGrid(ctx->handle, &ctx->grid,
                                            ctx->nccl_comm, nprow, npcol,
                                            CUSOLVERMP_GRID_MAPPING_ROW_MAJOR));
#else
  CUSOLVER_CHECK(cusolverMpCreateDeviceGrid(ctx->handle, &ctx->grid,
                                            ctx->cal_comm, nprow, npcol,
                                            CUSOLVERMP_GRID_MAPPING_ROW_MAJOR));
#endif
#endif
  *context = ctx;
  return ctx;
}

/*******************************************************************************
 * \brief Release execution resources before their BLACS environment is freed.
 ******************************************************************************/
void cp_fm_cusolver_context_destroy(void **context) {
  cp_fm_cusolver_context *ctx = *context;
  if (!ctx) {
    return;
  }

  int device;
  CUDA_CHECK(cudaGetDevice(&device));
  CUDA_CHECK(cudaSetDevice(ctx->device));
  if (ctx->dense) {
    CUSOLVER_CHECK(cusolverDnDestroy(ctx->dense));
#if defined(__CUSOLVERMP)
  } else {
    CUSOLVER_CHECK(cusolverMpDestroyGrid(ctx->grid));
    CUSOLVER_CHECK(cusolverMpDestroy(ctx->handle));
#if defined(__CUSOLVERMP_NCCL)
    NCCL_CHECK(ncclCommDestroy(ctx->nccl_comm));
#else
    CAL_CHECK(cal_comm_destroy(ctx->cal_comm));
#endif
#endif
  }
  CUDA_CHECK(cudaStreamDestroy(ctx->stream));
#if defined(__CUSOLVERMP)
  MPI_Comm_free(&ctx->comm);
#endif
  free(ctx);
  *context = NULL;
  CUDA_CHECK(cudaSetDevice(device));
}

/*******************************************************************************
 * \brief Solve on a single device, overwriting A with its eigenvectors.
 ******************************************************************************/
static void solve_local(cusolverDnHandle_t h, int n, int lda, int nev, void *a,
                        void *b, double *w, int *info, cudaDataType_t dtype,
                        size_t elem, void **work, int *found) {
  const cusolverEigMode_t job = CUSOLVER_EIG_MODE_VECTOR;
  const int subset = b && nev > 0 && nev < n;
  int lwork = 0;
#define DN(r, z, ...)                                                          \
  (dtype == CUDA_R_64F ? cusolverDn##r(__VA_ARGS__)                            \
                       : cusolverDn##z(__VA_ARGS__))
  if (subset) {
    CUSOLVER_CHECK(DN(Dsygvdx_bufferSize, Zhegvdx_bufferSize, h,
                      CUSOLVER_EIG_TYPE_1, job, CUSOLVER_EIG_RANGE_I,
                      CUBLAS_FILL_MODE_UPPER, n, a, lda, b, lda, 0., 0., 1, nev,
                      found, w, &lwork));
  } else if (b) {
    CUSOLVER_CHECK(DN(Dsygvd_bufferSize, Zhegvd_bufferSize, h,
                      CUSOLVER_EIG_TYPE_1, job, CUBLAS_FILL_MODE_UPPER, n, a,
                      lda, b, lda, w, &lwork));
  } else {
    CUSOLVER_CHECK(DN(Dsyevd_bufferSize, Zheevd_bufferSize, h, job,
                      CUBLAS_FILL_MODE_UPPER, n, a, lda, w, &lwork));
  }
  cp_assert(lwork > 0);
  CUDA_CHECK(cudaMalloc(work, (size_t)lwork * elem));
  if (subset) {
    CUSOLVER_CHECK(DN(Dsygvdx, Zhegvdx, h, CUSOLVER_EIG_TYPE_1, job,
                      CUSOLVER_EIG_RANGE_I, CUBLAS_FILL_MODE_UPPER, n, a, lda,
                      b, lda, 0., 0., 1, nev, found, w, *work, lwork, info));
  } else if (b) {
    CUSOLVER_CHECK(DN(Dsygvd, Zhegvd, h, CUSOLVER_EIG_TYPE_1, job,
                      CUBLAS_FILL_MODE_UPPER, n, a, lda, b, lda, w, *work,
                      lwork, info));
  } else {
    CUSOLVER_CHECK(DN(Dsyevd, Zheevd, h, job, CUBLAS_FILL_MODE_UPPER, n, a, lda,
                      w, *work, lwork, info));
  }
#undef DN
}

/*******************************************************************************
 * \brief Keep the dense workspace limit and the Fortran triangle adapter in
 * agreement, including large singleton problems that use cuSOLVERMp.
 ******************************************************************************/
int cp_fm_cusolver_uses_dense(int n, int nprow, int npcol) {
  // The typed dense routines query 32-bit workspace sizes.
  return nprow == 1 && npcol == 1 && n <= 16384;
}

#if defined(__CUSOLVERMP)
/* The distributed HEGVD solver reads the lower triangle. Skip the upper-right
 * rectangle, respecting the independent host and device leading dimensions. */
static void copy_hegvd_input(cuDoubleComplex *dst, size_t dst_ld,
                             const cuDoubleComplex *src, size_t src_ld,
                             size_t rows, size_t cols, size_t top_rows,
                             size_t left_cols, cudaStream_t stream) {
  if (left_cols > 0) {
    CUDA_CHECK(cudaMemcpy2DAsync(dst, dst_ld * sizeof(*dst), src,
                                 src_ld * sizeof(*src), rows * sizeof(*src),
                                 left_cols, cudaMemcpyHostToDevice, stream));
  }
  if (cols > left_cols && rows > top_rows) {
    CUDA_CHECK(cudaMemcpy2DAsync(
        dst + left_cols * dst_ld + top_rows, dst_ld * sizeof(*dst),
        src + left_cols * src_ld + top_rows, src_ld * sizeof(*src),
        (rows - top_rows) * sizeof(*src), cols - left_cols,
        cudaMemcpyHostToDevice, stream));
  }
}
#endif

#if defined(__CUSOLVERMP)
/*******************************************************************************
 * \brief Reserve scratch space collectively before entering the next Mp call.
 * Free memory is a snapshot. Check the actual allocations on every rank too.
 ******************************************************************************/
static int reserve_workspace(int comm, void **device, size_t bytes, void **host,
                             size_t host_bytes) {
  size_t available, total;
  CUDA_CHECK(cudaMemGetInfo(&available, &total));
  int ok = available >= bytes;
  if (ok) {
    cudaError_t allocation = cudaMalloc(device, bytes);
    if (allocation == cudaSuccess && host)
      allocation = cudaMallocHost(host, host_bytes);
    if (allocation == cudaErrorMemoryAllocation) {
      (void)cudaGetLastError();
      ok = 0;
    } else {
      CUDA_CHECK(allocation);
    }
  }
  MPI_Allreduce(MPI_IN_PLACE, &ok, 1, MPI_INT, MPI_MIN, MPI_Comm_f2c(comm));
  return ok;
}
#endif

/*******************************************************************************
 * \brief Solve a standard or type-1 generalized FP64 eigenproblem. Matrices
 * share a block distribution; output on the host may have a different stride.
 * The native Mp generalized solver expects lower triangles prepared by the
 * Fortran adapter. All dense and standard solves read upper triangles.
 ******************************************************************************/
void cp_fm_cusolver_solve(void **context, int fortran_comm, const int desc[9],
                          int nprow, int npcol, int myprow, int mypcol,
                          const void *a, const void *b, int ldb, void *z,
                          int ldz, double *w, int nev, int is_complex,
                          int *retry) {
  const int n = desc[2], mb = desc[4], nb = desc[5];
  const int generalized = ldb >= 0;
  const int local = cp_fm_cusolver_uses_dense(n, nprow, npcol);
  const cudaDataType_t dtype = is_complex ? CUDA_C_64F : CUDA_R_64F;
  cp_fm_cusolver_context *ctx =
      get_context(context, fortran_comm, nprow, npcol, local);
  const int rsrc = desc[6], csrc = desc[7], lda = desc[8];
  cp_assert(n > 0 && desc[3] == n && nev >= 0 && nev <= n);
  cp_assert(mb > 0 && nb > 0 && rsrc == csrc);
  int rows = n, cols = n, zcols = generalized ? nev : n;
#if defined(__CUSOLVERMP)
  cusolverMpMatrixDescriptor_t layout = NULL;
  if (!local) {
    rows = cusolverMpNUMROC(n, mb, myprow, rsrc, nprow);
    cols = cusolverMpNUMROC(n, nb, mypcol, csrc, npcol);
    zcols = generalized ? cusolverMpNUMROC(nev, nb, mypcol, csrc, npcol) : cols;
    CUSOLVER_CHECK(cusolverMpCreateMatrixDesc(&layout, ctx->grid, dtype, n, n,
                                              mb, nb, rsrc, csrc, lda));
  }
#else
  cp_assert(local && myprow == 0 && mypcol == 0);
#endif
  cp_assert(lda >= 1 && lda >= rows && ldz >= rows && cols >= 0);
  cp_assert(!generalized || ldb >= rows);
  const size_t elem =
      dtype == CUDA_C_64F ? sizeof(cuDoubleComplex) : sizeof(double);
  cp_assert((size_t)cols <= SIZE_MAX / elem / lda);
  const size_t bytes = (size_t)lda * cols * elem;

  // One allocation for A, Z, optional B, W and info. Each matrix starts at
  // a cudaMalloc-aligned address, even on a rank with no local columns.
  const size_t align = 256;
  cp_assert(bytes <= SIZE_MAX - align);
  const size_t pitch = bytes ? (bytes + align - 1) / align * align : align;
  const size_t wbytes = (size_t)n * sizeof(double);
  const int nmats = 1 + !local + generalized;
  cp_assert(pitch <= (SIZE_MAX - wbytes - sizeof(int)) / nmats);
  unsigned char *storage = NULL;
  const size_t storage_bytes = nmats * pitch + wbytes + sizeof(int);
  void *dwork = NULL, *hwork = NULL;
#if defined(__CUSOLVERMP)
  if (*retry) {
    cp_assert(!local && !generalized && !is_complex);
    if (!reserve_workspace(fortran_comm, (void **)&storage, storage_bytes, NULL,
                           0))
      goto cleanup;
  } else
#endif
    CUDA_CHECK(cudaMalloc((void **)&storage, storage_bytes));
  void *a_dev = storage, *z_dev = local ? storage : storage + pitch;
  void *b_dev = generalized ? storage + (nmats - 1) * pitch : NULL;
  double *w_dev = (double *)(storage + nmats * pitch);
  int *info_dev = (int *)(w_dev + n);

#if defined(__CUSOLVERMP)
  if (bytes && rows > 0 && is_complex && generalized && !local) {
    const int top_rows = cusolverMpNUMROC(n / 2, mb, myprow, rsrc, nprow);
    const int left_cols = cusolverMpNUMROC(n / 2, nb, mypcol, csrc, npcol);
    copy_hegvd_input(a_dev, lda, a, lda, rows, cols, top_rows, left_cols,
                     ctx->stream);
    copy_hegvd_input(b_dev, lda, b, ldb, rows, cols, top_rows, left_cols,
                     ctx->stream);
  } else
#endif
      if (bytes && rows > 0) {
    CUDA_CHECK(
        cudaMemcpyAsync(a_dev, a, bytes, cudaMemcpyHostToDevice, ctx->stream));
    if (generalized) {
      CUDA_CHECK(cudaMemcpy2DAsync(b_dev, lda * elem, b, ldb * elem,
                                   rows * elem, cols, cudaMemcpyHostToDevice,
                                   ctx->stream));
    }
  }

  // Older cuSOLVERMp versions need valid matrix pointers for the standard
  // query.
  int found = nev;
  if (local) {
    solve_local(ctx->dense, n, lda, nev, a_dev, b_dev, w_dev, info_dev, dtype,
                elem, &dwork, &found);
#if defined(__CUSOLVERMP)
  } else {
    size_t dsize, hsize;
    if (generalized) {
      CUSOLVER_CHECK(cusolverMpSygvd_bufferSize(
          ctx->handle, CUSOLVER_EIG_TYPE_1, CUSOLVER_EIG_MODE_VECTOR,
          CUBLAS_FILL_MODE_LOWER, n, 1, 1, layout, 1, 1, layout, 1, 1, layout,
          dtype, &dsize, &hsize));
    } else {
      CUSOLVER_CHECK(cusolverMpSyevd_bufferSize(
          ctx->handle, "V", CUBLAS_FILL_MODE_UPPER, n, a_dev, 1, 1, layout,
          w_dev, z_dev, 1, 1, layout, dtype, &dsize, &hsize));
    }
    if (*retry) {
      if (!reserve_workspace(fortran_comm, &dwork, dsize ? dsize : 1, &hwork,
                             hsize ? hsize : 1)) {
        CUDA_CHECK(cudaStreamSynchronize(ctx->stream));
        goto cleanup;
      }
    } else {
      CUDA_CHECK(cudaMalloc(&dwork, dsize ? dsize : 1));
      CUDA_CHECK(cudaMallocHost(&hwork, hsize ? hsize : 1));
    }

#if defined(__CUSOLVERMP_NCCL)
    // Finish pending MPI point-to-point transfers (such as pdtradd/pztradd)
    // before entering a blocking NCCL-backed cuSOLVERMp collective.
    MPI_Barrier(ctx->comm);
#endif
    if (generalized) {
      CUSOLVER_CHECK(cusolverMpSygvd(
          ctx->handle, CUSOLVER_EIG_TYPE_1, CUSOLVER_EIG_MODE_VECTOR,
          CUBLAS_FILL_MODE_LOWER, n, a_dev, 1, 1, layout, b_dev, 1, 1, layout,
          w_dev, z_dev, 1, 1, layout, dtype, dwork, dsize, hwork, hsize,
          info_dev));
    } else {
      CUSOLVER_CHECK(cusolverMpSyevd(ctx->handle, "V", CUBLAS_FILL_MODE_UPPER,
                                     n, a_dev, 1, 1, layout, w_dev, z_dev, 1, 1,
                                     layout, dtype, dwork, dsize, hwork, hsize,
                                     info_dev));
    }

    CUDA_CHECK(cudaStreamSynchronize(ctx->stream));
#if !defined(__CUSOLVERMP_NCCL)
    CAL_CHECK(cal_stream_sync(ctx->cal_comm, ctx->stream));
#else
    MPI_Barrier(ctx->comm);
#endif
#endif
  }
  int info = -1;
  CUDA_CHECK(cudaMemcpyAsync(&info, info_dev, sizeof(info),
                             cudaMemcpyDeviceToHost, ctx->stream));
  // The generalized interface returns only the requested local columns.
  if (rows > 0 && zcols > 0) {
    CUDA_CHECK(cudaMemcpy2DAsync(z, ldz * elem, z_dev, lda * elem, rows * elem,
                                 zcols, cudaMemcpyDeviceToHost, ctx->stream));
  }
  if (nev > 0) {
    CUDA_CHECK(cudaMemcpyAsync(w, w_dev, nev * sizeof(double),
                               cudaMemcpyDeviceToHost, ctx->stream));
  }
  CUDA_CHECK(cudaStreamSynchronize(ctx->stream));
  if (info != 0 || found != nev) {
    fprintf(stderr,
            "ERROR: cuSOLVER %s failed: info = %d, requested %d, found %d\n",
            generalized ? "generalized solve" : "standard solve", info, nev,
            found);
    abort();
  }

  *retry = 0;
#if defined(__CUSOLVERMP)
cleanup:
#endif
  if (hwork)
    CUDA_CHECK(cudaFreeHost(hwork));
  if (dwork)
    CUDA_CHECK(cudaFree(dwork));
  if (storage)
    CUDA_CHECK(cudaFree(storage));
#if defined(__CUSOLVERMP)
  if (layout)
    CUSOLVER_CHECK(cusolverMpDestroyMatrixDesc(layout));
#endif
}

#endif

// EOF
