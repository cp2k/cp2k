/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2026 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: GPL-2.0-or-later                                 */
/*----------------------------------------------------------------------------*/

#if defined(__CUSOLVERMP)

#include "../base/cp_assert.h"
#include "../offload/offload_library.h"
#include <cuComplex.h>
#include <cuda_runtime.h>
#include <cusolverMp.h>
#include <math.h>
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if defined(__CUSOLVERMP_NCCL)
#include <nccl.h>
#else
#include <cal.h>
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

#else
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
 * \brief cuSOLVERMp execution resources owned by a BLACS environment.
 ******************************************************************************/
typedef struct {
  MPI_Comm comm;
  int device, nprow, npcol;
  cudaStream_t stream;
  cusolverMpHandle_t handle;
  cusolverMpGrid_t grid;
#if defined(__CUSOLVERMP_NCCL)
  ncclComm_t nccl_comm;
#else
  cal_comm_t cal_comm;
#endif
} cp_fm_cusolver_context;

/*******************************************************************************
 * \brief Lazily initialize the execution resources for a BLACS environment.
 ******************************************************************************/
static cp_fm_cusolver_context *get_context(void **context,
                                           const int fortran_comm,
                                           const int nprow, const int npcol) {
  const int device = offload_get_chosen_device();
  MPI_Comm comm = MPI_Comm_f2c(fortran_comm);
  cp_fm_cusolver_context *ctx = *context;
#if defined(__CUSOLVERMP_NCCL)
  if (!ctx) {
    check_nccl_device_visibility(comm, device);
  }
#endif
  offload_activate_chosen_device();
  if (ctx) {
    int comparison;
    MPI_Comm_compare(comm, ctx->comm, &comparison);
    cp_assert(comparison == MPI_IDENT || comparison == MPI_CONGRUENT);
    cp_assert(ctx->device == device && ctx->nprow == nprow &&
              ctx->npcol == npcol);
    return ctx;
  }

  ctx = calloc(1, sizeof(*ctx));
  cp_assert(ctx);
  MPI_Comm_dup(comm, &ctx->comm);
  ctx->device = device;
  ctx->nprow = nprow;
  ctx->npcol = npcol;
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

  CUDA_CHECK(cudaStreamCreate(&ctx->stream));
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
  CUSOLVER_CHECK(cusolverMpDestroyGrid(ctx->grid));
  CUSOLVER_CHECK(cusolverMpDestroy(ctx->handle));
  CUDA_CHECK(cudaStreamDestroy(ctx->stream));
#if defined(__CUSOLVERMP_NCCL)
  NCCL_CHECK(ncclCommDestroy(ctx->nccl_comm));
#else
  CAL_CHECK(cal_comm_destroy(ctx->cal_comm));
#endif
  MPI_Comm_free(&ctx->comm);
  free(ctx);
  *context = NULL;
  CUDA_CHECK(cudaSetDevice(device));
}

/*******************************************************************************
 * \brief Driver routine to diagonalize a matrix with the cuSOLVERMp library.
 * \author Ole Schuett
 ******************************************************************************/
void cp_fm_diag_cusolver(void **context, const int fortran_comm,
                         const int matrix_desc[9], const int nprow,
                         const int npcol, const int myprow, const int mypcol,
                         const void *matrix, void *eigenvectors, const int ldZ,
                         double *eigenvalues, const int neig,
                         const int is_complex) {

  cp_fm_cusolver_context *ctx =
      get_context(context, fortran_comm, nprow, npcol);
  const MPI_Comm comm = ctx->comm;
  const cudaStream_t stream = ctx->stream;
  const cusolverMpHandle_t cusolvermp_handle = ctx->handle;
  const cusolverMpGrid_t grid = ctx->grid;

  const int n = matrix_desc[2];
  const int mb = matrix_desc[4];
  const int nb = matrix_desc[5];
  const int rsrc = matrix_desc[6];
  const int csrc = matrix_desc[7];
  const int ldA = matrix_desc[8];
  cp_assert(rsrc == csrc);
  cp_assert(ldA >= 1);

  const int np = cusolverMpNUMROC(n, mb, myprow, rsrc, nprow);
  const int nq = cusolverMpNUMROC(n, nb, mypcol, csrc, npcol);
  cp_assert(ldA >= np && ldZ >= np);
  cp_assert(neig >= 0 && neig <= n);

  const cublasFillMode_t fill_mode = CUBLAS_FILL_MODE_UPPER;
  const cudaDataType_t data_type = is_complex ? CUDA_C_64F : CUDA_R_64F;
  const size_t elem_size = is_complex ? sizeof(cuDoubleComplex) : sizeof(double);

  cusolverMpMatrixDescriptor_t cusolvermp_matrix_desc = NULL;
  CUSOLVER_CHECK(cusolverMpCreateMatrixDesc(
      &cusolvermp_matrix_desc, grid, data_type, n, n, mb, nb, rsrc, csrc, ldA));

  // Upload input matrix.
  const size_t matrix_local_size = (size_t)ldA * nq * elem_size;
  const size_t alloc_size = matrix_local_size ? matrix_local_size : elem_size;
  void *matrix_dev = NULL;
  CUDA_CHECK(cudaMalloc(&matrix_dev, alloc_size));
  if (matrix_local_size) {
    CUDA_CHECK(cudaMemcpyAsync(matrix_dev, matrix, matrix_local_size,
                               cudaMemcpyHostToDevice, stream));
  }

  // Allocate result buffers.
  int *info_dev = NULL;
  CUDA_CHECK(cudaMalloc((void **)&info_dev, sizeof(int)));

  void *eigenvectors_dev = NULL;
  CUDA_CHECK(cudaMalloc(&eigenvectors_dev, alloc_size));

  double *eigenvalues_dev = NULL;
  CUDA_CHECK(cudaMalloc((void **)&eigenvalues_dev, n * sizeof(double)));

  // Older cuSOLVERMp versions need valid matrix pointers for the query.
  size_t work_dev_size, work_host_size;
  CUSOLVER_CHECK(cusolverMpSyevd_bufferSize(
      cusolvermp_handle, "V", fill_mode, n, matrix_dev, 1, 1,
      cusolvermp_matrix_desc, eigenvalues_dev, eigenvectors_dev, 1, 1,
      cusolvermp_matrix_desc, data_type, &work_dev_size, &work_host_size));
  void *work_dev = NULL, *work_host = NULL;
  CUDA_CHECK(cudaMalloc(&work_dev, work_dev_size ? work_dev_size : 1));
  CUDA_CHECK(cudaMallocHost(&work_host, work_host_size ? work_host_size : 1));

  // Call solver.
  CUSOLVER_CHECK(
      cusolverMpSyevd(cusolvermp_handle, "V", fill_mode, n, matrix_dev, 1, 1,
                      cusolvermp_matrix_desc, eigenvalues_dev, eigenvectors_dev,
                      1, 1, cusolvermp_matrix_desc, data_type, work_dev,
                      work_dev_size, work_host, work_host_size, info_dev));

  // Wait for solver to finish.
  CUDA_CHECK(cudaStreamSynchronize(stream));
#if !defined(__CUSOLVERMP_NCCL)
  CAL_CHECK(cal_stream_sync(ctx->cal_comm, stream));
#endif

  // Check info.
  int info = -1;
  CUDA_CHECK(cudaMemcpy(&info, info_dev, sizeof(int), cudaMemcpyDeviceToHost));
  cp_assert(info == 0);

  // Download results.
  if (np > 0 && nq > 0) {
    if (ldZ == ldA) {
      CUDA_CHECK(cudaMemcpyAsync(eigenvectors, eigenvectors_dev,
                                 matrix_local_size, cudaMemcpyDeviceToHost,
                                 stream));
    } else {
      CUDA_CHECK(cudaMemcpy2DAsync(eigenvectors, ldZ * elem_size,
                                   eigenvectors_dev, ldA * elem_size,
                                   np * elem_size, nq, cudaMemcpyDeviceToHost,
                                   stream));
    }
  }
  if (neig > 0) {
    CUDA_CHECK(cudaMemcpyAsync(eigenvalues, eigenvalues_dev,
                               neig * sizeof(double), cudaMemcpyDeviceToHost,
                               stream));
  }

  // Wait for download to finish.
  CUDA_CHECK(cudaStreamSynchronize(stream));

  // Free buffers.
  CUDA_CHECK(cudaFree(matrix_dev));
  CUDA_CHECK(cudaFree(info_dev));
  CUDA_CHECK(cudaFree(eigenvectors_dev));
  CUDA_CHECK(cudaFree(eigenvalues_dev));
  CUDA_CHECK(cudaFree(work_dev));
  CUDA_CHECK(cudaFreeHost(work_host));

  // Destroy matrix descriptor.
  CUSOLVER_CHECK(cusolverMpDestroyMatrixDesc(cusolvermp_matrix_desc));

  // Sync MPI ranks to include load imbalance in total timings.
  MPI_Barrier(comm);
}

/*******************************************************************************
 * \brief Driver routine to solve A*x = lambda*B*x with cuSOLVERMp sygvd.
 * \author Jiri Vyskocil
 ******************************************************************************/
void cp_fm_diag_cusolver_sygvd(void **context, const int fortran_comm,
                               const int a_matrix_desc[9],
                               const int b_matrix_desc[9], const int nprow,
                               const int npcol, const int myprow,
                               const int mypcol, const int n, const int nmo,
                               const double *aMatrix, const double *bMatrix,
                               double *eigenvectors, double *eigenvalues) {

  cp_assert(nmo >= 0 && nmo <= n);
  cp_fm_cusolver_context *ctx =
      get_context(context, fortran_comm, nprow, npcol);
  const MPI_Comm comm = ctx->comm;
  const cudaStream_t stream = ctx->stream;
  const cusolverMpHandle_t cusolvermp_handle = ctx->handle;
  const cusolverMpGrid_t grid = ctx->grid;

  // Matrix descriptors for A, B, and Z
  const int mb_a = a_matrix_desc[4];
  const int nb_a = a_matrix_desc[5];
  const int rsrc_a = a_matrix_desc[6];
  const int csrc_a = a_matrix_desc[7];
  const int ldA = a_matrix_desc[8];

  const int mb_b = b_matrix_desc[4];
  const int nb_b = b_matrix_desc[5];
  const int rsrc_b = b_matrix_desc[6];
  const int csrc_b = b_matrix_desc[7];
  const int ldB = b_matrix_desc[8];

  // Ensure consistency in block sizes, sources, and leading dimensions
  cp_assert(mb_a == mb_b && nb_a == nb_b);
  cp_assert(rsrc_a == rsrc_b && csrc_a == csrc_b);
  cp_assert(ldA == ldB);

  const int np_a = cusolverMpNUMROC(n, mb_a, myprow, rsrc_a, nprow);
  const int nq_a = cusolverMpNUMROC(n, nb_a, mypcol, csrc_a, npcol);

  const cublasFillMode_t uplo = CUBLAS_FILL_MODE_LOWER;
  const cusolverEigType_t itype = CUSOLVER_EIG_TYPE_1;
  const cusolverEigMode_t jobz = CUSOLVER_EIG_MODE_VECTOR;
  const cudaDataType_t data_type = CUDA_R_64F;

  // Create matrix descriptors
  cusolverMpMatrixDescriptor_t descrA = NULL;
  cusolverMpMatrixDescriptor_t descrB = NULL;
  cusolverMpMatrixDescriptor_t descrZ = NULL;

  // Create matrix descriptors using ldA as local leading dimension (LLD)
  // Note: We use ldA for all matrices. The assertion above verifies ldA == ldB.
  CUSOLVER_CHECK(cusolverMpCreateMatrixDesc(&descrA, grid, data_type, n, n,
                                            mb_a, nb_a, rsrc_a, csrc_a, ldA));
  CUSOLVER_CHECK(cusolverMpCreateMatrixDesc(&descrB, grid, data_type, n, n,
                                            mb_b, nb_b, rsrc_b, csrc_b, ldA));
  CUSOLVER_CHECK(cusolverMpCreateMatrixDesc(&descrZ, grid, data_type, n, n,
                                            mb_a, nb_a, rsrc_a, csrc_a, ldA));

  // Allocate device memory for matrices
  double *dev_A = NULL, *dev_B = NULL;
  size_t matrix_local_size = ldA * nq_a * sizeof(double);
  CUDA_CHECK(cudaMalloc((void **)&dev_A, matrix_local_size));
  CUDA_CHECK(cudaMalloc((void **)&dev_B, matrix_local_size));

  // Copy matrices from host to device
  CUDA_CHECK(cudaMemcpyAsync(dev_A, aMatrix, matrix_local_size,
                             cudaMemcpyHostToDevice, stream));
  CUDA_CHECK(cudaMemcpyAsync(dev_B, bMatrix, matrix_local_size,
                             cudaMemcpyHostToDevice, stream));

  // Allocate device memory for eigenvalues and eigenvectors
  double *dev_Z = NULL, *eigenvalues_dev = NULL;
  CUDA_CHECK(cudaMalloc((void **)&dev_Z, matrix_local_size));
  CUDA_CHECK(cudaMalloc((void **)&eigenvalues_dev, n * sizeof(double)));

  // Query workspace size
  size_t work_dev_size = 0, work_host_size = 0;
  const int64_t ia = 1, ja = 1, ib = 1, jb = 1, iz = 1, jz = 1;
  const int64_t m = (int64_t)n;

  cusolverStatus_t status_bufsize = cusolverMpSygvd_bufferSize(
      cusolvermp_handle, itype, jobz, uplo, m, ia, ja, descrA, ib, jb, descrB,
      iz, jz, descrZ, data_type, &work_dev_size, &work_host_size);
  if (status_bufsize != CUSOLVER_STATUS_SUCCESS) {
    fprintf(stderr, "ERROR: cusolverMpSygvd_bufferSize failed with status=%d\n",
            (int)status_bufsize);
    abort();
  }

  void *work_dev = NULL, *work_host = NULL;
  CUDA_CHECK(cudaMalloc(&work_dev, work_dev_size));
  CUDA_CHECK(cudaMallocHost(&work_host, work_host_size));

  // Allocate and initialize device memory for info
  int *info_dev = NULL;
  CUDA_CHECK(cudaMalloc((void **)&info_dev, sizeof(int)));
  CUDA_CHECK(cudaMemset(info_dev, 0, sizeof(int)));

  // Call cusolverMpSygvd
  cusolverStatus_t status_sygvd = cusolverMpSygvd(
      cusolvermp_handle, itype, jobz, uplo, m, dev_A, ia, ja, descrA, dev_B, ib,
      jb, descrB, eigenvalues_dev, dev_Z, iz, jz, descrZ, data_type, work_dev,
      work_dev_size, work_host, work_host_size, info_dev);
  if (status_sygvd != CUSOLVER_STATUS_SUCCESS) {
    fprintf(stderr, "ERROR: cusolverMpSygvd failed with status=%d\n",
            (int)status_sygvd);
    abort();
  }

  // Wait for computation to finish
  CUDA_CHECK(cudaStreamSynchronize(stream));
#if !defined(__CUSOLVERMP_NCCL)
  CAL_CHECK(cal_stream_sync(ctx->cal_comm, stream));
#endif

  // Check info
  int info;
  CUDA_CHECK(cudaMemcpy(&info, info_dev, sizeof(int), cudaMemcpyDeviceToHost));
  if (info != 0) {
    fprintf(stderr, "ERROR: cusolverMpSygvd failed with info = %d\n", info);
    abort();
  }

  // The requested eigenvectors occupy a contiguous prefix of the local columns.
  const int nq_eigenvectors =
      cusolverMpNUMROC(nmo, nb_a, mypcol, csrc_a, npcol);
  const size_t eigenvectors_local_size =
      (size_t)ldA * nq_eigenvectors * sizeof(double);
  if (eigenvectors_local_size > 0) {
    CUDA_CHECK(cudaMemcpyAsync(eigenvectors, dev_Z, eigenvectors_local_size,
                               cudaMemcpyDeviceToHost, stream));
  }
  if (nmo > 0) {
    CUDA_CHECK(cudaMemcpyAsync(eigenvalues, eigenvalues_dev,
                               nmo * sizeof(double), cudaMemcpyDeviceToHost,
                               stream));
  }

  // Wait for copy to finish
  CUDA_CHECK(cudaStreamSynchronize(stream));

  // Clean up resources
  CUDA_CHECK(cudaFree(dev_A));
  CUDA_CHECK(cudaFree(dev_B));
  CUDA_CHECK(cudaFree(dev_Z));
  CUDA_CHECK(cudaFree(eigenvalues_dev));
  CUDA_CHECK(cudaFree(info_dev));
  CUDA_CHECK(cudaFree(work_dev));
  CUDA_CHECK(cudaFreeHost(work_host));
  CUSOLVER_CHECK(cusolverMpDestroyMatrixDesc(descrA));
  CUSOLVER_CHECK(cusolverMpDestroyMatrixDesc(descrB));
  CUSOLVER_CHECK(cusolverMpDestroyMatrixDesc(descrZ));

  MPI_Barrier(comm); // Synchronize MPI ranks
}

/* The solver reads the lower triangle. Skip the upper-right rectangle while
 * keeping the original leading dimension and block-cyclic layout on device. */
static void copy_hegvd_input(cuDoubleComplex *dst, const cuDoubleComplex *src,
                             size_t rows, size_t cols, size_t top_rows,
                             size_t left_cols, cudaStream_t stream) {
  const size_t pitch = rows * sizeof(*src);
  if (left_cols > 0) {
    CUDA_CHECK(cudaMemcpyAsync(dst, src, left_cols * pitch,
                               cudaMemcpyHostToDevice, stream));
  }
  if (cols > left_cols && rows > top_rows) {
    const size_t offset = left_cols * rows + top_rows;
    CUDA_CHECK(cudaMemcpy2DAsync(dst + offset, pitch, src + offset, pitch,
                                 (rows - top_rows) * sizeof(*src),
                                 cols - left_cols, cudaMemcpyHostToDevice,
                                 stream));
  }
}

/*******************************************************************************
 * \brief Driver routine to solve A*x = lambda*B*x with cuSOLVERMp hegvd.
 ******************************************************************************/
void cp_cfm_diag_cusolver_hegvd(
    void **context, const int fortran_comm, const int a_matrix_desc[9],
    const int b_matrix_desc[9], const int nprow, const int npcol,
    const int myprow, const int mypcol, const int n, const int nmo,
    const cuDoubleComplex *aMatrix, const cuDoubleComplex *bMatrix,
    cuDoubleComplex *eigenvectors, double *eigenvalues) {

  cp_assert(nmo >= 0 && nmo <= n);
  cp_fm_cusolver_context *ctx =
      get_context(context, fortran_comm, nprow, npcol);
  const MPI_Comm comm = ctx->comm;
  const cudaStream_t stream = ctx->stream;
  const cusolverMpHandle_t cusolvermp_handle = ctx->handle;
  const cusolverMpGrid_t grid = ctx->grid;

  const int mb_a = a_matrix_desc[4];
  const int nb_a = a_matrix_desc[5];
  const int rsrc_a = a_matrix_desc[6];
  const int csrc_a = a_matrix_desc[7];
  const int ldA = a_matrix_desc[8];

  const int mb_b = b_matrix_desc[4];
  const int nb_b = b_matrix_desc[5];
  const int rsrc_b = b_matrix_desc[6];
  const int csrc_b = b_matrix_desc[7];
  const int ldB = b_matrix_desc[8];

  cp_assert(mb_a == mb_b && nb_a == nb_b);
  cp_assert(rsrc_a == rsrc_b && csrc_a == csrc_b);
  cp_assert(ldA == ldB);

  const int np_a = cusolverMpNUMROC(n, mb_a, myprow, rsrc_a, nprow);
  const int nq_a = cusolverMpNUMROC(n, nb_a, mypcol, csrc_a, npcol);
  cp_assert(np_a == ldA);

  const cublasFillMode_t uplo = CUBLAS_FILL_MODE_LOWER;
  const cusolverEigType_t itype = CUSOLVER_EIG_TYPE_1;
  const cusolverEigMode_t jobz = CUSOLVER_EIG_MODE_VECTOR;
  const cudaDataType_t data_type = CUDA_C_64F;

  cusolverMpMatrixDescriptor_t descrA = NULL;
  cusolverMpMatrixDescriptor_t descrB = NULL;
  cusolverMpMatrixDescriptor_t descrZ = NULL;

  CUSOLVER_CHECK(cusolverMpCreateMatrixDesc(&descrA, grid, data_type, n, n,
                                            mb_a, nb_a, rsrc_a, csrc_a, ldA));
  CUSOLVER_CHECK(cusolverMpCreateMatrixDesc(&descrB, grid, data_type, n, n,
                                            mb_b, nb_b, rsrc_b, csrc_b, ldA));
  CUSOLVER_CHECK(cusolverMpCreateMatrixDesc(&descrZ, grid, data_type, n, n,
                                            mb_a, nb_a, rsrc_a, csrc_a, ldA));

  cuDoubleComplex *dev_A = NULL, *dev_B = NULL;
  const size_t matrix_local_size = (size_t)ldA * nq_a * sizeof(*dev_A);
  CUDA_CHECK(cudaMalloc((void **)&dev_A, matrix_local_size));
  CUDA_CHECK(cudaMalloc((void **)&dev_B, matrix_local_size));

  const int top_rows = cusolverMpNUMROC(n / 2, mb_a, myprow, rsrc_a, nprow);
  const int left_cols = cusolverMpNUMROC(n / 2, nb_a, mypcol, csrc_a, npcol);
  copy_hegvd_input(dev_A, aMatrix, ldA, nq_a, top_rows, left_cols, stream);
  copy_hegvd_input(dev_B, bMatrix, ldB, nq_a, top_rows, left_cols, stream);

  cuDoubleComplex *dev_Z = NULL;
  double *eigenvalues_dev = NULL;
  CUDA_CHECK(cudaMalloc((void **)&dev_Z, matrix_local_size));
  CUDA_CHECK(cudaMalloc((void **)&eigenvalues_dev, n * sizeof(double)));

  size_t work_dev_size = 0, work_host_size = 0;
  const int64_t ia = 1, ja = 1, ib = 1, jb = 1, iz = 1, jz = 1;
  const int64_t m = (int64_t)n;

  cusolverStatus_t status_bufsize = cusolverMpSygvd_bufferSize(
      cusolvermp_handle, itype, jobz, uplo, m, ia, ja, descrA, ib, jb, descrB,
      iz, jz, descrZ, data_type, &work_dev_size, &work_host_size);
  if (status_bufsize != CUSOLVER_STATUS_SUCCESS) {
    fprintf(stderr, "ERROR: cusolverMpSygvd_bufferSize failed with status=%d\n",
            (int)status_bufsize);
    abort();
  }

  void *work_dev = NULL, *work_host = NULL;
  CUDA_CHECK(cudaMalloc(&work_dev, work_dev_size));
  CUDA_CHECK(cudaMallocHost(&work_host, work_host_size));

  int *info_dev = NULL;
  CUDA_CHECK(cudaMalloc((void **)&info_dev, sizeof(int)));
  CUDA_CHECK(cudaMemset(info_dev, 0, sizeof(int)));

  cusolverStatus_t status_sygvd = cusolverMpSygvd(
      cusolvermp_handle, itype, jobz, uplo, m, dev_A, ia, ja, descrA, dev_B, ib,
      jb, descrB, eigenvalues_dev, dev_Z, iz, jz, descrZ, data_type, work_dev,
      work_dev_size, work_host, work_host_size, info_dev);
  if (status_sygvd != CUSOLVER_STATUS_SUCCESS) {
    fprintf(stderr, "ERROR: cusolverMpSygvd failed with status=%d\n",
            (int)status_sygvd);
    abort();
  }

  CUDA_CHECK(cudaStreamSynchronize(stream));
#if !defined(__CUSOLVERMP_NCCL)
  CAL_CHECK(cal_stream_sync(ctx->cal_comm, stream));
#endif

  int info;
  CUDA_CHECK(cudaMemcpy(&info, info_dev, sizeof(int), cudaMemcpyDeviceToHost));
  if (info != 0) {
    fprintf(stderr, "ERROR: cusolverMpSygvd failed with info = %d\n", info);
    abort();
  }

  // The requested eigenvectors occupy a contiguous prefix of the local columns.
  const int nq_eigenvectors =
      cusolverMpNUMROC(nmo, nb_a, mypcol, csrc_a, npcol);
  const size_t eigenvectors_local_size =
      (size_t)ldA * nq_eigenvectors * sizeof(cuDoubleComplex);
  if (eigenvectors_local_size > 0) {
    CUDA_CHECK(cudaMemcpyAsync(eigenvectors, dev_Z, eigenvectors_local_size,
                               cudaMemcpyDeviceToHost, stream));
  }
  if (nmo > 0) {
    CUDA_CHECK(cudaMemcpyAsync(eigenvalues, eigenvalues_dev,
                               nmo * sizeof(double), cudaMemcpyDeviceToHost,
                               stream));
  }

  CUDA_CHECK(cudaStreamSynchronize(stream));

  CUDA_CHECK(cudaFree(dev_A));
  CUDA_CHECK(cudaFree(dev_B));
  CUDA_CHECK(cudaFree(dev_Z));
  CUDA_CHECK(cudaFree(eigenvalues_dev));
  CUDA_CHECK(cudaFree(info_dev));
  CUDA_CHECK(cudaFree(work_dev));
  CUDA_CHECK(cudaFreeHost(work_host));
  CUSOLVER_CHECK(cusolverMpDestroyMatrixDesc(descrA));
  CUSOLVER_CHECK(cusolverMpDestroyMatrixDesc(descrB));
  CUSOLVER_CHECK(cusolverMpDestroyMatrixDesc(descrZ));

  MPI_Barrier(comm);
}
#endif

// EOF
