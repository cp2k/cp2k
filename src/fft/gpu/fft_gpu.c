/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2026 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: BSD-3-Clause                                     */
/*----------------------------------------------------------------------------*/
#include "fft_gpu.h"
#include "../../mpiwrap/cp_mpi.h"
#include "../../offload/offload_runtime.h"
#include "../fft_key.h"
#include "../fft_utils.h"

#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
#include "../../offload/offload_fft.h"
#include "../../offload/offload_library.h"
#include "fft_gpu_kernels.h"
#include <nccl.h>
#ifdef __LIBXC
#include <xc.h>
#endif
#endif

#include "../../base/cp_assert.h"
#include <omp.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
/*******************************************************************************
 * \brief Static variables for retaining objects that are expensive to create.
 * \author Ole Schuett
 ******************************************************************************/
typedef struct {
  fft_key_t key;
  offload_fftHandle *plan;
  int owner;   // thread id while the plan is checked out, -1 if available
  int creator; // thread that created the plan and owns its stream
} cache_entry;

#define FFT_GPU_CACHE_SIZE 64
static cache_entry cache[FFT_GPU_CACHE_SIZE];
static int cache_oldest_entry = 0; // used for FIFO eviction
static omp_lock_t cache_lock;

typedef struct {
  double *dev_buffer_1, *dev_buffer_2;
  char *host_pinned_buf;
  size_t host_pinned_size;
  int *dev_map, *dev_yzp;
  size_t buffer_size, map_size, yzp_size;
  offloadStream_t dev_stream;
  bool initialized;
} gpu_thread_data;

static int number_of_gpu_threads = 1;
static gpu_thread_data *gpu_data = NULL;
static bool is_initialized = false;

#define GPU_THREAD_ID omp_get_thread_num()
#define buffer_dev_1 (gpu_data[GPU_THREAD_ID].dev_buffer_1)
#define buffer_dev_2 (gpu_data[GPU_THREAD_ID].dev_buffer_2)
#define ghatmap_dev (gpu_data[GPU_THREAD_ID].dev_map)
#define yzp_dev (gpu_data[GPU_THREAD_ID].dev_yzp)
#define allocated_yzp_size (gpu_data[GPU_THREAD_ID].yzp_size)
#define allocated_buffer_size (gpu_data[GPU_THREAD_ID].buffer_size)
#define allocated_map_size (gpu_data[GPU_THREAD_ID].map_size)
#define stream (gpu_data[GPU_THREAD_ID].dev_stream)

/*******************************************************************************
 * \brief Initialize the per-thread GPU FFT data.
 * \param data Per-thread GPU data to initialize.
 ******************************************************************************/
static void init_thread_data(gpu_thread_data *data) {
  offload_activate_chosen_device();
  data->buffer_size = 1;
  data->map_size = 1;
  data->yzp_size = 1;
  data->host_pinned_size = 64 * 1024 * 1024;
  offloadMallocHost((void **)&data->host_pinned_buf, data->host_pinned_size);
  offloadMalloc((void **)&data->dev_buffer_1, data->buffer_size);
  offloadMalloc((void **)&data->dev_buffer_2, data->buffer_size);
  offloadMalloc((void **)&data->dev_map, data->map_size);
  offloadMalloc((void **)&data->dev_yzp, data->yzp_size);
  offloadStreamCreate(&data->dev_stream);
  data->initialized = true;
}

static gpu_thread_data *ensure_thread_data(void) {
  offload_activate_chosen_device();
  gpu_thread_data *data = &gpu_data[GPU_THREAD_ID];
  cp_assert(data->initialized);
  return data;
}
#endif

/*******************************************************************************
 * \brief Initializes the fft_gpu library.
 * \author Ole Schuett
 ******************************************************************************/
void fft_gpu_init(void) {
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
  if (is_initialized) {
    return;
  }
  number_of_gpu_threads = omp_get_max_threads();
  if (number_of_gpu_threads < 1)
    number_of_gpu_threads = 1;
  memset(cache, 0, sizeof(cache));
  cache_oldest_entry = 0;
  for (int i = 0; i < FFT_GPU_CACHE_SIZE; i++) {
    cache[i].owner = -1;
    cache[i].creator = -1;
  }
  omp_init_lock(&cache_lock);
  gpu_data = calloc(number_of_gpu_threads, sizeof(gpu_thread_data));
  for (int thread_id = 0; thread_id < number_of_gpu_threads; thread_id++) {
    init_thread_data(&gpu_data[thread_id]);
  }
  is_initialized = true;
#else
// Nothing to initialize
#endif
}

/*******************************************************************************
 * \brief Releases resources held by the fft_gpu library.
 * \author Ole Schuett
 ******************************************************************************/
void fft_gpu_finalize(void) {
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
  if (!is_initialized) {
    return;
  }
  for (int i = 0; i < FFT_GPU_CACHE_SIZE; i++) {
    cache_entry *entry = &cache[i];
    if (entry->plan != NULL) {
      offload_fftDestroy(*entry->plan);
      free(entry->plan);
    }
  }
  for (int thread_id = 0; thread_id < number_of_gpu_threads; thread_id++) {
    gpu_thread_data *data = &gpu_data[thread_id];
    if (data->initialized) {
      offload_activate_chosen_device();
      offloadFree(data->dev_buffer_1);
      offloadFree(data->dev_buffer_2);
      offloadFree(data->dev_map);
      offloadFree(data->dev_yzp);
      if (data->host_pinned_buf)
        offloadFreeHost(data->host_pinned_buf);
      offloadStreamDestroy(data->dev_stream);
    }
  }
  free(gpu_data);
  gpu_data = NULL;
  omp_destroy_lock(&cache_lock);
  is_initialized = false;
#else
// Nothing to finalize
#endif
}

/*******************************************************************************
 * \brief Checks size of device buffers and re-allocates them if necessary.
 * \param requested_buffer_size Requested device buffer size in elements.
 * \param requested_map_size Requested index-map size in elements.
 * \author Ole Schuett
 ******************************************************************************/
void ensure_memory_sizes(const size_t requested_buffer_size,
                         const size_t requested_map_size) {
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
  cp_assert(is_initialized);
  ensure_thread_data();
  if (requested_buffer_size > allocated_buffer_size) {
    offloadFree(buffer_dev_1);
    offloadFree(buffer_dev_2);
    offloadMalloc((void **)&buffer_dev_1, requested_buffer_size);
    offloadMalloc((void **)&buffer_dev_2, requested_buffer_size);
    allocated_buffer_size = requested_buffer_size;
  }
  if (requested_map_size > allocated_map_size) {
    offloadFree(ghatmap_dev);
    offloadMalloc((void **)&ghatmap_dev, requested_map_size);
    allocated_map_size = requested_map_size;
  }
#else
  (void)requested_buffer_size;
  (void)requested_map_size;
#endif
}

/*******************************************************************************
 * \brief Allocate buffer of type double.
 * \param length Number of elements.
 * \param buffer Buffer pointer.
 * \author Frederick Stein
 ******************************************************************************/
void fft_gpu_allocate_double(const int length, double **buffer) {
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
  cp_assert(is_initialized);
  offload_host_malloc((void **)buffer, length * sizeof(double));
#else
  cp_assert(0 && "FFT backend was compiled without GPU support!");
  (void)length;
  (void)buffer;
#endif
}

/*******************************************************************************
 * \brief Allocate buffer of type double complex.
 * \param length Number of elements.
 * \param buffer Buffer pointer.
 * \author Frederick Stein
 ******************************************************************************/
void fft_gpu_allocate_complex(const int length, double complex **buffer) {
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
  cp_assert(is_initialized);
  offload_host_malloc((void **)buffer, length * sizeof(double complex));
#else
  cp_assert(0 && "FFT backend was compiled without GPU support!");
  (void)length;
  (void)buffer;
#endif
}

/*******************************************************************************
 * \brief Allocate buffer of type double.
 * \param buffer Buffer pointer.
 * \author Frederick Stein
 ******************************************************************************/
void fft_gpu_free_double(double *buffer) {
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
  cp_assert(is_initialized);
  offload_host_free(buffer);
#else
  cp_assert(0 && "FFT backend was compiled without GPU support!");
  (void)buffer;
#endif
}

/*******************************************************************************
 * \brief Allocate buffer of type double complex.
 * \param buffer Buffer pointer.
 * \author Frederick Stein
 ******************************************************************************/
void fft_gpu_free_complex(double complex *buffer) {
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
  cp_assert(is_initialized);
  offload_host_free(buffer);
#else
  cp_assert(0 && "FFT backend was compiled without GPU support!");
  (void)buffer;
#endif
}

#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
/*******************************************************************************
 * \brief Fetches an fft plan from the cache. Returns NULL if not found.
 * \param key Encoded FFT key.
 * \author Ole Schuett
 ******************************************************************************/
static offload_fftHandle *lookup_plan_from_cache(const fft_key_t key) {
  cp_assert(is_initialized);
  ensure_thread_data();
  const int thread_id = GPU_THREAD_ID;
  omp_set_lock(&cache_lock);
  offload_fftHandle *plan = NULL;
  for (int i = 0; i < FFT_GPU_CACHE_SIZE; i++) {
    const int *x = cache[i].key;
    if (memcmp(key, x, sizeof(fft_key_t)) == 0 && cache[i].owner == -1 &&
        cache[i].creator == thread_id) {
      cache[i].owner = thread_id;
      plan = cache[i].plan;
      break;
    }
  }
  omp_unset_lock(&cache_lock);
  return plan;
}

/*******************************************************************************
 * \brief Adds an fft plan to the cache. Assumes ownership of plan's memory.
 * \param key Encoded FFT key.
 * \param plan FFT plan handle.
 * \author Ole Schuett
 ******************************************************************************/
static void add_plan_to_cache(const fft_key_t key, offload_fftHandle *plan) {
  ensure_thread_data();
  const int thread_id = GPU_THREAD_ID;
  omp_set_lock(&cache_lock);
  int i = cache_oldest_entry;
  for (int attempt = 0; attempt < FFT_GPU_CACHE_SIZE && cache[i].owner != -1;
       attempt++) {
    i = (i + 1) % FFT_GPU_CACHE_SIZE;
  }
  if (cache[i].owner != -1) {
    omp_unset_lock(&cache_lock);
    return; // All entries are checked out; do not cache this plan.
  }
  cache_oldest_entry = (i + 1) % FFT_GPU_CACHE_SIZE;
  if (cache[i].plan != NULL) {
    offload_fftDestroy(*cache[i].plan);
    free(cache[i].plan);
  }
  memcpy(cache[i].key, key, sizeof(fft_key_t));
  cache[i].plan = plan;
  cache[i].owner = thread_id;
  cache[i].creator = thread_id;
  omp_unset_lock(&cache_lock);
}

/*******************************************************************************
 * \brief Returns an owned plan to the cache, or frees it if it was uncached.
 * \param plan FFT plan handle.
 * \author Frederick Stein
 ******************************************************************************/
static void return_plan_to_cache(offload_fftHandle *plan) {
  const int thread_id = GPU_THREAD_ID;
  omp_set_lock(&cache_lock);
  for (int i = 0; i < FFT_GPU_CACHE_SIZE; i++) {
    if (cache[i].plan == plan && cache[i].owner == thread_id) {
      cache[i].owner = -1;
      omp_unset_lock(&cache_lock);
      return;
    }
  }
  omp_unset_lock(&cache_lock);
  offload_fftDestroy(*plan);
  free(plan);
}

/*******************************************************************************
 * \brief   Performs a scaled double precision complex 1D-FFT many times on
 *          the GPU.
 *          Input/output are DEVICE pointers (data_in, date_out).
 * \param direction FFT direction (forward or backward).
 * \param n Transform length.
 * \param m Number of transforms.
 * \param transpose_in Whether the input array uses the transposed layout.
 * \param transpose_out Whether the output array uses the transposed layout.
 * \param leading_dimension_in Leading dimension of the input array.
 * \param leading_dimension_out Leading dimension of the output array.
 * \param inplace Whether the transform is performed in-place.
 * \author  Andreas Gloess, Ole Schuett
 ******************************************************************************/
static void fft_gpu_register_1d(const int direction, const int n, const int m,
                                const bool transpose_in,
                                const bool transpose_out,
                                const int leading_dimension_in,
                                const int leading_dimension_out,
                                const bool inplace) {
  fft_key_t key;
  get_key_1d(direction == OFFLOAD_FFT_FORWARD, n, m, transpose_in,
             transpose_out, leading_dimension_in, leading_dimension_out,
             fft_team_size(), inplace, key);

  offload_fftHandle *plan = lookup_plan_from_cache(key);
  if (plan == NULL) {
    int rank, number_of_threads, number_of_ffts, istride, ostride, idist, odist;
    bool dir, inpl;
    int fft_size, inembed, onembed;
    fetch_data_from_key_nd(key, &rank, &fft_size, &number_of_ffts,
                           &number_of_threads, &dir, &inpl, &inembed, &onembed,
                           &idist, &odist, &istride, &ostride);
    plan = malloc(sizeof(offload_fftHandle));
    offload_fftPlanMany(plan, 1, &fft_size, &inembed, istride, idist, &onembed,
                        ostride, odist, OFFLOAD_FFT_Z2Z, number_of_ffts);
    offload_fftSetStream(*plan, stream);
    add_plan_to_cache(key, plan);
  }
  return_plan_to_cache(plan);
}

/*******************************************************************************
 * \brief   Performs a scaled double precision complex 1D-FFT many times on
 *          the GPU.
 *          Input/output are DEVICE pointers (data_in, date_out).
 * \param direction FFT direction (forward or backward).
 * \param n Transform length.
 * \param m Number of transforms.
 * \param transpose_in Whether the input array uses the transposed layout.
 * \param transpose_out Whether the output array uses the transposed layout.
 * \param leading_dimension_in Leading dimension of the input array.
 * \param leading_dimension_out Leading dimension of the output array.
 * \param inplace Whether the transform is performed in-place.
 * \author  Andreas Gloess, Ole Schuett
 ******************************************************************************/
static void fft_gpu_register_r2c_1d(const int direction, const int n,
                                    const int m, const bool transpose_in,
                                    const bool transpose_out,
                                    const int leading_dimension_in,
                                    const int leading_dimension_out,
                                    const bool inplace) {
  fft_key_t key;
  get_key_1d_r2c(direction == OFFLOAD_FFT_FORWARD, n, m, transpose_in,
                 transpose_out, leading_dimension_in, leading_dimension_out,
                 fft_team_size(), inplace, key);

  offload_fftHandle *plan = lookup_plan_from_cache(key);
  if (plan == NULL) {
    int rank, number_of_threads, number_of_ffts, istride, ostride, idist, odist;
    bool dir, inpl;
    int fft_size, inembed, onembed;
    fetch_data_from_key_nd(key, &rank, &fft_size, &number_of_ffts,
                           &number_of_threads, &dir, &inpl, &inembed, &onembed,
                           &idist, &odist, &istride, &ostride);
    plan = malloc(sizeof(offload_fftHandle));
    if (direction == OFFLOAD_FFT_FORWARD) {
      offload_fftPlanMany(plan, 1, &fft_size, &inembed, istride, idist,
                          &onembed, ostride, odist, OFFLOAD_FFT_D2Z,
                          number_of_ffts);
    } else {
      offload_fftPlanMany(plan, 1, &fft_size, &inembed, istride, idist,
                          &onembed, ostride, odist, OFFLOAD_FFT_Z2D,
                          number_of_ffts);
    }
    offload_fftSetStream(*plan, stream);
    add_plan_to_cache(key, plan);
  }
  return_plan_to_cache(plan);
}

/*******************************************************************************
 * \brief   Performs a scaled double precision complex 1D-FFT many times on
 *          the GPU.
 *          Input/output are DEVICE pointers (data_in, date_out).
 * \param direction FFT direction (forward or backward).
 * \param n Transform length.
 * \param m Number of transforms.
 * \param transpose_in Whether the input array uses the transposed layout.
 * \param transpose_out Whether the output array uses the transposed layout.
 * \param inplace Whether the transform is performed in-place.
 * \author  Andreas Gloess, Ole Schuett
 ******************************************************************************/
static void fft_gpu_register_2d(const int direction, const int n[2],
                                const int m, const bool transpose_in,
                                const bool transpose_out, const bool inplace) {
  fft_key_t key;
  get_key_2d(direction == OFFLOAD_FFT_FORWARD, n, m, transpose_in,
             transpose_out, transpose_in ? m : n[0] * n[1],
             transpose_out ? m : n[0] * n[1], fft_team_size(), inplace, key);

  offload_fftHandle *plan = lookup_plan_from_cache(key);
  if (plan == NULL) {
    int rank, number_of_threads, number_of_ffts, istride, ostride, idist, odist;
    bool dir, inpl;
    int fft_size[2], inembed[2], onembed[2];
    fetch_data_from_key_nd(key, &rank, fft_size, &number_of_ffts,
                           &number_of_threads, &dir, &inpl, inembed, onembed,
                           &idist, &odist, &istride, &ostride);
    plan = malloc(sizeof(offload_fftHandle));
    offload_fftPlanMany(plan, 2, fft_size, inembed, istride, idist, onembed,
                        ostride, odist, OFFLOAD_FFT_Z2Z, number_of_ffts);
    offload_fftSetStream(*plan, stream);
    add_plan_to_cache(key, plan);
  }
  return_plan_to_cache(plan);
}

/*******************************************************************************
 * \brief   Performs a scaled double precision complex R2C/C2R-2D-FFT many times
 * on the GPU. Input/output are DEVICE pointers (data_in, date_out).
 * \param direction FFT direction (forward or backward).
 * \param n Transform length.
 * \param m Number of transforms.
 * \param transpose_in Whether the input array uses the transposed layout.
 * \param transpose_out Whether the output array uses the transposed layout.
 * \param inplace Whether the transform is performed in-place.
 * \author  Andreas Gloess, Ole Schuett
 ******************************************************************************/
static void fft_gpu_register_r2c_2d(const int direction, const int n[2],
                                    const int m, const bool transpose_in,
                                    const bool transpose_out,
                                    const bool inplace) {
  fft_key_t key;
  get_key_2d_r2c(
      direction == OFFLOAD_FFT_FORWARD, n, m, transpose_in, transpose_out,
      transpose_in ? m
                   : n[0] * (direction == OFFLOAD_FFT_FORWARD
                                 ? (inplace ? 2 * (n[1] / 2 + 1) : n[1])
                                 : n[1] / 2 + 1),
      transpose_out ? m
                    : n[0] * (direction == OFFLOAD_FFT_FORWARD
                                  ? n[1] / 2 + 1
                                  : (inplace ? 2 * (n[1] / 2 + 1) : n[1])),
      fft_team_size(), inplace, key);

  offload_fftHandle *plan = lookup_plan_from_cache(key);
  if (plan == NULL) {
    int rank, number_of_threads, number_of_ffts, istride, ostride, idist, odist;
    bool dir, inpl;
    int fft_size[2], inembed[2], onembed[2];
    fetch_data_from_key_nd(key, &rank, fft_size, &number_of_ffts,
                           &number_of_threads, &dir, &inpl, inembed, onembed,
                           &idist, &odist, &istride, &ostride);
    plan = malloc(sizeof(offload_fftHandle));
    offload_fftPlanMany(plan, 2, fft_size, inembed, istride, idist, onembed,
                        ostride, odist, dir ? OFFLOAD_FFT_D2Z : OFFLOAD_FFT_Z2D,
                        number_of_ffts);
    offload_fftSetStream(*plan, stream);
    add_plan_to_cache(key, plan);
  }
  return_plan_to_cache(plan);
}

/*******************************************************************************
 * \brief   Performs a scaled double precision complex 3D-FFT on the GPU.
 *          Input/output is a DEVICE pointer (data).
 * \param direction FFT direction (forward or backward).
 * \param nx Transform size along x.
 * \param ny Transform size along y.
 * \param nz Transform size along z.
 * \param number_of_ffts Number of independent (batched) transforms.
 * \param transpose_in Whether the input array uses the transposed layout.
 * \param transpose_out Whether the output array uses the transposed layout.
 * \param inplace Whether the transform is performed in-place.
 * \author  Andreas Gloess, Ole Schuett
 ******************************************************************************/
static void fft_gpu_register_3d(const int direction, const int nx, const int ny,
                                const int nz, const int number_of_ffts,
                                const bool transpose_in,
                                const bool transpose_out, const bool inplace) {
  fft_key_t key;
  get_key_3d(direction == OFFLOAD_FFT_FORWARD, (const int[]){nx, ny, nz},
             number_of_ffts, transpose_in, transpose_out, fft_team_size(),
             inplace, key);

  offload_fftHandle *plan = lookup_plan_from_cache(key);
  if (plan == NULL) {
    int rank, threads, nffts, istride, ostride, idist, odist;
    bool dir, inpl;
    int fft_size[3], inembed[3], onembed[3];
    fetch_data_from_key_nd(key, &rank, fft_size, &nffts, &threads, &dir, &inpl,
                           inembed, onembed, &idist, &odist, &istride,
                           &ostride);
    plan = malloc(sizeof(offload_fftHandle));
    offload_fftPlanMany(plan, rank, fft_size, inembed, istride, idist, onembed,
                        ostride, odist, OFFLOAD_FFT_Z2Z, nffts);
    offload_fftSetStream(*plan, stream);
    add_plan_to_cache(key, plan);
  }
  return_plan_to_cache(plan);
}

/*******************************************************************************
 * \brief   Performs a scaled double precision complex 3D-FFT on the GPU.
 *          Input/output is a DEVICE pointer (data).
 * \param direction FFT direction (forward or backward).
 * \param nx Transform size along x.
 * \param ny Transform size along y.
 * \param nz Transform size along z.
 * \param number_of_ffts Number of independent (batched) transforms.
 * \param transpose_in Whether the input array uses the transposed layout.
 * \param transpose_out Whether the output array uses the transposed layout.
 * \param inplace Whether the transform is performed in-place.
 * \author  Andreas Gloess, Ole Schuett
 ******************************************************************************/
static void fft_gpu_register_r2c_3d(const int direction, const int nx,
                                    const int ny, const int nz,
                                    const int number_of_ffts,
                                    const bool transpose_in,
                                    const bool transpose_out,
                                    const bool inplace) {
  fft_key_t key;
  get_key_3d_r2c(direction == OFFLOAD_FFT_FORWARD, (const int[]){nx, ny, nz},
                 number_of_ffts, transpose_in, transpose_out, fft_team_size(),
                 inplace, key);

  offload_fftHandle *plan = lookup_plan_from_cache(key);
  if (plan == NULL) {
    int rank, threads, nffts, istride, ostride, idist, odist;
    bool dir, inpl;
    int fft_size[3], inembed[3], onembed[3];
    fetch_data_from_key_nd(key, &rank, fft_size, &nffts, &threads, &dir, &inpl,
                           inembed, onembed, &idist, &odist, &istride,
                           &ostride);
    plan = malloc(sizeof(offload_fftHandle));
    offload_fftPlanMany(
        plan, rank, fft_size, inembed, istride, idist, onembed, ostride, odist,
        direction == OFFLOAD_FFT_FORWARD ? OFFLOAD_FFT_D2Z : OFFLOAD_FFT_Z2D,
        nffts);
    offload_fftSetStream(*plan, stream);
    add_plan_to_cache(key, plan);
  }
  return_plan_to_cache(plan);
}

/*******************************************************************************
 * \brief   Performs a scaled double precision complex 1D-FFT many times on
 *          the GPU.
 *          Input/output are DEVICE pointers (data_in, date_out).
 * \param direction FFT direction (forward or backward).
 * \param n Transform length.
 * \param m Number of transforms.
 * \param transpose_in Whether the input array uses the transposed layout.
 * \param transpose_out Whether the output array uses the transposed layout.
 * \param leading_dimension_in Leading dimension of the input array.
 * \param leading_dimension_out Leading dimension of the output array.
 * \param data_in Input data buffer.
 * \param data_out Output data buffer.
 * \author  Andreas Gloess, Ole Schuett
 ******************************************************************************/
static void fft_gpu_1d(const int direction, const int n, const int m,
                       const bool transpose_in, const bool transpose_out,
                       const int leading_dimension_in,
                       const int leading_dimension_out, const double *data_in,
                       double *data_out) {
  fft_key_t key;
  get_key_1d(direction == OFFLOAD_FFT_FORWARD, n, m, transpose_in,
             transpose_out, leading_dimension_in, leading_dimension_out,
             fft_team_size(), data_in == data_out, key);
  offload_fftHandle *plan = lookup_plan_from_cache(key);

  if (plan == NULL) {
    int rank, number_of_threads, number_of_ffts, istride, ostride, idist, odist;
    bool dir, inplace;
    int fft_size, inembed, onembed;
    fetch_data_from_key_nd(key, &rank, &fft_size, &number_of_ffts,
                           &number_of_threads, &dir, &inplace, &inembed,
                           &onembed, &idist, &odist, &istride, &ostride);
    plan = malloc(sizeof(offload_fftHandle));
    offload_fftPlanMany(plan, 1, &fft_size, &inembed, istride, idist, &onembed,
                        ostride, odist, OFFLOAD_FFT_Z2Z, number_of_ffts);
    offload_fftSetStream(*plan, stream);
    add_plan_to_cache(key, plan);
  }

  offload_fftExecZ2Z(*plan, data_in, data_out, direction);
  return_plan_to_cache(plan);
}

/*******************************************************************************
 * \brief   Performs a scaled double precision complex 1D-FFT many times on
 *          the GPU.
 *          Input/output are DEVICE pointers (data_in, date_out).
 * \param direction FFT direction (forward or backward).
 * \param n Transform length.
 * \param m Number of transforms.
 * \param transpose_in Whether the input array uses the transposed layout.
 * \param transpose_out Whether the output array uses the transposed layout.
 * \param leading_dimension_in Leading dimension of the input array.
 * \param leading_dimension_out Leading dimension of the output array.
 * \param data_in Input data buffer.
 * \param data_out Output data buffer.
 * \author  Andreas Gloess, Ole Schuett
 ******************************************************************************/
static void fft_gpu_r2c_1d(const int direction, const int n, const int m,
                           const bool transpose_in, const bool transpose_out,
                           const int leading_dimension_in,
                           const int leading_dimension_out,
                           const double *data_in, double *data_out) {
  fft_key_t key;
  get_key_1d_r2c(direction == OFFLOAD_FFT_FORWARD, n, m, transpose_in,
                 transpose_out, leading_dimension_in, leading_dimension_out,
                 fft_team_size(), data_in == data_out, key);
  offload_fftHandle *plan = lookup_plan_from_cache(key);

  if (plan == NULL) {
    int rank, number_of_threads, number_of_ffts, istride, ostride, idist, odist;
    bool dir, inplace;
    int fft_size, inembed, onembed;
    fetch_data_from_key_nd(key, &rank, &fft_size, &number_of_ffts,
                           &number_of_threads, &dir, &inplace, &inembed,
                           &onembed, &idist, &odist, &istride, &ostride);
    plan = malloc(sizeof(offload_fftHandle));
    offload_fftPlanMany(plan, 1, &fft_size, &inembed, istride, idist, &onembed,
                        ostride, odist, dir ? OFFLOAD_FFT_D2Z : OFFLOAD_FFT_Z2D,
                        number_of_ffts);
    offload_fftSetStream(*plan, stream);
    add_plan_to_cache(key, plan);
  }

  if (direction == OFFLOAD_FFT_FORWARD) {
    offload_fftExecD2Z(*plan, data_in, data_out);
  } else {
    offload_fftExecZ2D(*plan, data_in, data_out);
  }
  return_plan_to_cache(plan);
}

/*******************************************************************************
 * \brief   Performs a scaled double precision complex 1D-FFT many times on
 *          the GPU.
 *          Input/output are DEVICE pointers (data_in, date_out).
 * \param direction FFT direction (forward or backward).
 * \param n Transform length.
 * \param m Number of transforms.
 * \param transpose_in Whether the input array uses the transposed layout.
 * \param transpose_out Whether the output array uses the transposed layout.
 * \param data_in Input data buffer.
 * \param data_out Output data buffer.
 * \author  Andreas Gloess, Ole Schuett
 ******************************************************************************/
static void fft_gpu_2d(const int direction, const int n[2], const int m,
                       const bool transpose_in, const bool transpose_out,
                       const double *data_in, double *data_out) {
  fft_key_t key;
  get_key_2d(direction == OFFLOAD_FFT_FORWARD, n, m, transpose_in,
             transpose_out, transpose_in ? m : n[0] * n[1],
             transpose_out ? m : n[0] * n[1], fft_team_size(),
             data_in == data_out, key);
  offload_fftHandle *plan = lookup_plan_from_cache(key);

  if (plan == NULL) {
    int rank, number_of_threads, number_of_ffts, istride, ostride, idist, odist;
    bool dir, inplace;
    int fft_size[2], inembed[2], onembed[2];
    fetch_data_from_key_nd(key, &rank, fft_size, &number_of_ffts,
                           &number_of_threads, &dir, &inplace, inembed, onembed,
                           &idist, &odist, &istride, &ostride);
    plan = malloc(sizeof(offload_fftHandle));
    offload_fftPlanMany(plan, 2, fft_size, inembed, istride, idist, onembed,
                        ostride, odist, OFFLOAD_FFT_Z2Z, number_of_ffts);
    offload_fftSetStream(*plan, stream);
    add_plan_to_cache(key, plan);
  }

  offload_fftExecZ2Z(*plan, data_in, data_out, direction);
  return_plan_to_cache(plan);
}

/*******************************************************************************
 * \brief   Performs a scaled double precision complex R2C/C2R-2D-FFT many times
 * on the GPU. Input/output are DEVICE pointers (data_in, date_out).
 * \param direction FFT direction (forward or backward).
 * \param n Transform length.
 * \param m Number of transforms.
 * \param transpose_in Whether the input array uses the transposed layout.
 * \param transpose_out Whether the output array uses the transposed layout.
 * \param data_in Input data buffer.
 * \param data_out Output data buffer.
 * \author  Andreas Gloess, Ole Schuett
 ******************************************************************************/
static void fft_gpu_r2c_2d(const int direction, const int n[2], const int m,
                           const bool transpose_in, const bool transpose_out,
                           const double *data_in, double *data_out) {
  fft_key_t key;
  get_key_2d_r2c(
      direction == OFFLOAD_FFT_FORWARD, n, m, transpose_in, transpose_out,
      transpose_in
          ? m
          : n[0] * (direction == OFFLOAD_FFT_FORWARD
                        ? (data_in == data_out ? 2 * (n[1] / 2 + 1) : n[1])
                        : n[1] / 2 + 1),
      transpose_out
          ? m
          : n[0] * (direction == OFFLOAD_FFT_FORWARD
                        ? n[1] / 2 + 1
                        : (data_in == data_out ? 2 * (n[1] / 2 + 1) : n[1])),
      fft_team_size(), data_in == data_out, key);
  offload_fftHandle *plan = lookup_plan_from_cache(key);

  if (plan == NULL) {
    int rank, number_of_threads, number_of_ffts, istride, ostride, idist, odist;
    bool dir, inplace;
    int fft_size[2], inembed[2], onembed[2];
    fetch_data_from_key_nd(key, &rank, fft_size, &number_of_ffts,
                           &number_of_threads, &dir, &inplace, inembed, onembed,
                           &idist, &odist, &istride, &ostride);
    plan = malloc(sizeof(offload_fftHandle));
    offload_fftPlanMany(plan, 2, fft_size, inembed, istride, idist, onembed,
                        ostride, odist, dir ? OFFLOAD_FFT_D2Z : OFFLOAD_FFT_Z2D,
                        number_of_ffts);
    offload_fftSetStream(*plan, stream);
    add_plan_to_cache(key, plan);
  }

  if (direction == OFFLOAD_FFT_FORWARD) {
    offload_fftExecD2Z(*plan, data_in, data_out);
  } else {
    offload_fftExecZ2D(*plan, data_in, data_out);
  }
  return_plan_to_cache(plan);
}

/*******************************************************************************
 * \brief   Performs a scaled double precision complex 3D-FFT on the GPU.
 *          Input/output is a DEVICE pointer (data).
 * \param direction FFT direction (forward or backward).
 * \param nx Transform size along x.
 * \param ny Transform size along y.
 * \param nz Transform size along z.
 * \param number_of_ffts Number of independent (batched) transforms.
 * \param transpose_in Whether the input array uses the transposed layout.
 * \param transpose_out Whether the output array uses the transposed layout.
 * \param data_in Input data buffer.
 * \param data_out Output data buffer.
 * \author  Andreas Gloess, Ole Schuett
 ******************************************************************************/
static void fft_gpu_3d(const int direction, const int nx, const int ny,
                       const int nz, const int number_of_ffts,
                       const bool transpose_in, const bool transpose_out,
                       double *data_in, double *data_out) {
  fft_key_t key;
  get_key_3d(direction == OFFLOAD_FFT_FORWARD, (const int[]){nx, ny, nz},
             number_of_ffts, transpose_in, transpose_out, fft_team_size(),
             data_in == data_out, key);
  offload_fftHandle *plan = lookup_plan_from_cache(key);

  if (plan == NULL) {
    int rank, threads, nffts, istride, ostride, idist, odist;
    bool dir, inpl;
    int fft_size[3], inembed[3], onembed[3];
    fetch_data_from_key_nd(key, &rank, fft_size, &nffts, &threads, &dir, &inpl,
                           inembed, onembed, &idist, &odist, &istride,
                           &ostride);
    plan = malloc(sizeof(offload_fftHandle));
    offload_fftPlanMany(plan, rank, fft_size, inembed, istride, idist, onembed,
                        ostride, odist, OFFLOAD_FFT_Z2Z, nffts);
    offload_fftSetStream(*plan, stream);
    add_plan_to_cache(key, plan);
  }

  offload_fftExecZ2Z(*plan, data_in, data_out, direction);
  return_plan_to_cache(plan);
}

/*******************************************************************************
 * \brief   Performs a scaled double precision complex 3D-FFT on the GPU.
 *          Input/output is a DEVICE pointer (data).
 * \param direction FFT direction (forward or backward).
 * \param nx Transform size along x.
 * \param ny Transform size along y.
 * \param nz Transform size along z.
 * \param number_of_ffts Number of independent (batched) transforms.
 * \param transpose_in Whether the input array uses the transposed layout.
 * \param transpose_out Whether the output array uses the transposed layout.
 * \param data_in Input data buffer.
 * \param data_out Output data buffer.
 * \author  Andreas Gloess, Ole Schuett
 ******************************************************************************/
static void fft_gpu_r2c_3d(const int direction, const int nx, const int ny,
                           const int nz, const int number_of_ffts,
                           const bool transpose_in, const bool transpose_out,
                           const double *data_in, double *data_out) {
  fft_key_t key;
  get_key_3d_r2c(direction == OFFLOAD_FFT_FORWARD, (const int[]){nx, ny, nz},
                 number_of_ffts, transpose_in, transpose_out, fft_team_size(),
                 data_in == data_out, key);
  offload_fftHandle *plan = lookup_plan_from_cache(key);

  if (plan == NULL) {
    int rank, threads, nffts, istride, ostride, idist, odist;
    bool dir, inpl;
    int fft_size[3], inembed[3], onembed[3];
    fetch_data_from_key_nd(key, &rank, fft_size, &nffts, &threads, &dir, &inpl,
                           inembed, onembed, &idist, &odist, &istride,
                           &ostride);
    plan = malloc(sizeof(offload_fftHandle));
    offload_fftPlanMany(
        plan, rank, fft_size, inembed, istride, idist, onembed, ostride, odist,
        direction == OFFLOAD_FFT_FORWARD ? OFFLOAD_FFT_D2Z : OFFLOAD_FFT_Z2D,
        nffts);
    offload_fftSetStream(*plan, stream);
    add_plan_to_cache(key, plan);
  }

  if (direction == OFFLOAD_FFT_FORWARD) {
    offload_fftExecD2Z(*plan, data_in, data_out);
  } else {
    offload_fftExecZ2D(*plan, data_in, data_out);
  }
  return_plan_to_cache(plan);
}
#endif

/*******************************************************************************
 * \brief   Performs a (double precision complex) 3D-FFT on the GPU.
 * \param dir FFT direction (forward or backward).
 * \param npts Transform grid dimensions.
 * \param inplace Whether the transform is performed in-place.
 * \param number_of_ffts Number of independent (batched) transforms.
 * \param transpose_in Whether the input array uses the transposed layout.
 * \param transpose_out Whether the output array uses the transposed layout.
 * \author  Andreas Gloess, Ole Schuett
 ******************************************************************************/
void fft_gpu_register_3d_local(const bool dir, const int *npts,
                               const bool inplace, const int number_of_ffts,
                               const bool transpose_in,
                               const bool transpose_out) {
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
  // Check inputs.
  if (npts[0] == 0 || npts[1] == 0 || npts[2] == 0 || number_of_ffts == 0) {
    return; // Nothing to do.
  }
  // Run FFT on the device.
  fft_gpu_register_3d(dir ? OFFLOAD_FFT_FORWARD : OFFLOAD_FFT_INVERSE, npts[0],
                      npts[1], npts[2], number_of_ffts, transpose_in,
                      transpose_out, inplace);
#else
  (void)dir;
  (void)npts;
  (void)inplace;
  (void)number_of_ffts;
  (void)transpose_in;
  (void)transpose_out;
#endif
}

/*******************************************************************************
 * \brief   Performs a 3D-R2C/C2R-FFT, on the GPU.
 * \param dir FFT direction (forward or backward).
 * \param npts Transform grid dimensions.
 * \param inplace Whether the transform is performed in-place.
 * \param number_of_ffts Number of independent (batched) transforms.
 * \param transpose_in Whether the input array uses the transposed layout.
 * \param transpose_out Whether the output array uses the transposed layout.
 * \author  Andreas Gloess, Ole Schuett
 ******************************************************************************/
void fft_gpu_register_3d_r2c_local(const bool dir, const int *npts,
                                   const bool inplace, const int number_of_ffts,
                                   const bool transpose_in,
                                   const bool transpose_out) {
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
  // Check inputs.
  if (npts[0] == 0 || npts[1] == 0 || npts[2] == 0 || number_of_ffts == 0) {
    return; // Nothing to do.
  }

  // Run FFT on the device.
  fft_gpu_register_r2c_3d(dir ? OFFLOAD_FFT_FORWARD : OFFLOAD_FFT_INVERSE,
                          npts[0], npts[1], npts[2], number_of_ffts,
                          transpose_in, transpose_out, inplace);
#else
  (void)dir;
  (void)npts;
  (void)inplace;
  (void)number_of_ffts;
  (void)transpose_in;
  (void)transpose_out;
#endif
}

/*******************************************************************************
 * \brief   Performs a (double precision complex) 1D-FFT on the GPU.
 * \param dir FFT direction (forward or backward).
 * \param n Transform length.
 * \param m Number of transforms.
 * \param transpose_in Whether the input array uses the transposed layout.
 * \param transpose_out Whether the output array uses the transposed layout.
 * \param leading_dimension_in Leading dimension of the input array.
 * \param leading_dimension_out Leading dimension of the output array.
 * \param inplace Whether the transform is performed in-place.
 * \author  Andreas Gloess, Ole Schuett
 ******************************************************************************/
void fft_gpu_register_1d_local(const bool dir, const int n, const int m,
                               const bool transpose_in,
                               const bool transpose_out,
                               const int leading_dimension_in,
                               const int leading_dimension_out,
                               const bool inplace) {
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
  // Check inputs.
  if (n == 0 || m == 0) {
    return; // Nothing to do.
  }

  // Run FFT on the device.
  fft_gpu_register_1d(dir ? OFFLOAD_FFT_FORWARD : OFFLOAD_FFT_INVERSE, n, m,
                      transpose_in, transpose_out, leading_dimension_in,
                      leading_dimension_out, inplace);
#else
  (void)dir;
  (void)n;
  (void)m;
  (void)transpose_in;
  (void)transpose_out;
  (void)leading_dimension_in;
  (void)leading_dimension_out;
  (void)inplace;
#endif
}

/*******************************************************************************
 * \brief   Performs a (double precision complex) 1D-FFT on the GPU.
 * \param dir FFT direction (forward or backward).
 * \param n Transform length.
 * \param m Number of transforms.
 * \param transpose_in Whether the input array uses the transposed layout.
 * \param transpose_out Whether the output array uses the transposed layout.
 * \param leading_dimension_in Leading dimension of the input array.
 * \param leading_dimension_out Leading dimension of the output array.
 * \param inplace Whether the transform is performed in-place.
 * \author  Andreas Gloess, Ole Schuett
 ******************************************************************************/
void fft_gpu_register_1d_r2c_local(const bool dir, const int n, const int m,
                                   const bool transpose_in,
                                   const bool transpose_out,
                                   const int leading_dimension_in,
                                   const int leading_dimension_out,
                                   const bool inplace) {
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
  // Check inputs.
  const int nrpts = n * m;
  if (nrpts == 0) {
    return;
  }

  // Run FFT on the device.
  fft_gpu_register_r2c_1d(dir ? OFFLOAD_FFT_FORWARD : OFFLOAD_FFT_INVERSE, n, m,
                          transpose_in, transpose_out, leading_dimension_in,
                          leading_dimension_out, inplace);
#else
  (void)dir;
  (void)n;
  (void)m;
  (void)transpose_in;
  (void)transpose_out;
  (void)leading_dimension_in;
  (void)leading_dimension_out;
  (void)inplace;
#endif
}

/*******************************************************************************
 * \brief   Performs a (double precision complex) 2D-FFT on the GPU.
 * \param dir FFT direction (forward or backward).
 * \param n Transform length.
 * \param m Number of transforms.
 * \param transpose_in Whether the input array uses the transposed layout.
 * \param transpose_out Whether the output array uses the transposed layout.
 * \param inplace Whether the transform is performed in-place.
 * \author  Frederick Stein
 ******************************************************************************/
void fft_gpu_register_2d_local(const bool dir, const int n[2], const int m,
                               const bool transpose_in,
                               const bool transpose_out, const bool inplace) {
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
  // Check inputs.
  const int nrpts = n[0] * n[1] * m;
  if (nrpts == 0) {
    return;
  }

  // Run FFT on the device.
  fft_gpu_register_2d(dir ? OFFLOAD_FFT_FORWARD : OFFLOAD_FFT_INVERSE, n, m,
                      transpose_in, transpose_out, inplace);
#else
  (void)dir;
  (void)n;
  (void)m;
  (void)transpose_in;
  (void)transpose_out;
  (void)inplace;
#endif
}

/*******************************************************************************
 * \brief   Performs a (double precision complex) R2C/C2R2D-FFT on the GPU.
 * \param dir FFT direction (forward or backward).
 * \param n Transform length.
 * \param m Number of transforms.
 * \param transpose_in Whether the input array uses the transposed layout.
 * \param transpose_out Whether the output array uses the transposed layout.
 * \param inplace Whether the transform is performed in-place.
 * \author  Andreas Gloess, Ole Schuett
 ******************************************************************************/
void fft_gpu_register_2d_r2c_local(const bool dir, const int n[2], const int m,
                                   const bool transpose_in,
                                   const bool transpose_out,
                                   const bool inplace) {
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
  // Check inputs.
  if (n[0] == 0 || n[1] == 0 || m == 0) {
    return;
  }

  // Run FFT on the device.
  fft_gpu_register_r2c_2d(dir ? OFFLOAD_FFT_FORWARD : OFFLOAD_FFT_INVERSE, n, m,
                          transpose_in, transpose_out, inplace);
#else
  (void)dir;
  (void)n;
  (void)m;
  (void)transpose_in;
  (void)transpose_out;
  (void)inplace;
#endif
}

/*******************************************************************************
 * \brief   Performs a (double precision complex) FFT, followed by a (double
 *          precision complex) gather, on the GPU.
 * \param din Input data buffer.
 * \param zout Output complex data.
 * \param ghatmap Index map for reciprocal-space points.
 * \param npts Transform grid dimensions.
 * \param ngpts Number of grid points.
 * \param scale Scaling factor.
 * \author  Andreas Gloess, Ole Schuett
 ******************************************************************************/
void fft_gpu_cfffg(const double *din, double *zout, const int *ghatmap,
                   const int *npts, const int ngpts, const double scale) {
  // Check inputs.
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
  const int nrpts = npts[0] * npts[1] * npts[2];
  cp_assert(ngpts <= nrpts);
  if (nrpts == 0 || ngpts == 0) {
    return; // Nothing to do.
  }

  // Allocate device memory.
  offload_activate_chosen_device();
  const size_t buffer_size = 2 * sizeof(double) * nrpts;
  const size_t map_size = sizeof(int) * ngpts;
  ensure_memory_sizes(buffer_size, map_size);

  // Upload REAL input and convert to COMPLEX on device.
  offloadMemcpyAsyncHtoD(buffer_dev_1, din, buffer_size / 2, stream);
  fft_gpu_launch_real_to_complex(buffer_dev_1, buffer_dev_2, nrpts, stream);

  // Run FFT on the device.
  fft_gpu_3d(OFFLOAD_FFT_FORWARD, npts[2], npts[1], npts[0], 1, false, false,
             buffer_dev_2, buffer_dev_2);

  // Upload map and run gather on the device.
  offloadMemcpyAsyncHtoD(ghatmap_dev, ghatmap, map_size, stream);
  fft_gpu_launch_gather(buffer_dev_1, buffer_dev_2, scale, ngpts, ghatmap_dev,
                        stream);

  // Download COMPLEX results to host.
  offloadMemcpyAsyncDtoH(zout, buffer_dev_1, 2 * sizeof(double) * ngpts,
                         stream);
  offloadStreamSynchronize(stream);
#else
  (void)din;
  (void)zout;
  (void)ghatmap;
  (void)npts;
  (void)ngpts;
  (void)scale;
#endif
}

/*******************************************************************************
 * \brief   Performs a (double precision complex) scatter, followed by a
 *          (double precision complex) FFT, on the GPU.
 * \param zin Input complex data.
 * \param dout Output data buffer.
 * \param ghatmap Index map for reciprocal-space points.
 * \param npts Transform grid dimensions.
 * \param ngpts Number of grid points.
 * \param nmaps Number of index maps.
 * \param scale Scaling factor.
 * \author  Andreas Gloess, Ole Schuett
 ******************************************************************************/
void fft_gpu_sfffc(const double *zin, double *dout, const int *ghatmap,
                   const int *npts, const int ngpts, const int nmaps,
                   const double scale) {
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
  // Check inputs.
  const int nrpts = npts[0] * npts[1] * npts[2];
  cp_assert(ngpts <= nrpts);
  if (nrpts == 0 || ngpts == 0) {
    return; // Nothing to do.
  }

  // Allocate device memory.
  offload_activate_chosen_device();
  const size_t buffer_size = 2 * sizeof(double) * nrpts;
  const size_t map_size = sizeof(int) * nmaps * ngpts;
  ensure_memory_sizes(buffer_size, map_size);

  // Upload COMPLEX inputs to device.
  offloadMemcpyAsyncHtoD(buffer_dev_1, zin, 2 * sizeof(double) * ngpts, stream);

  // Upload map and run scatter on the device.
  offloadMemcpyAsyncHtoD(ghatmap_dev, ghatmap, map_size, stream);
  offloadMemsetAsync(buffer_dev_2, 0, buffer_size, stream);
  fft_gpu_launch_scatter(buffer_dev_2, buffer_dev_1, scale, ngpts, nmaps,
                         ghatmap_dev, stream);

  // Run FFT on the device.
  fft_gpu_3d(OFFLOAD_FFT_INVERSE, npts[2], npts[1], npts[0], 1, false, false,
             buffer_dev_2, buffer_dev_2);

  // Convert COMPLEX results to REAL and download to host.
  fft_gpu_launch_complex_to_real(buffer_dev_2, buffer_dev_1, nrpts, stream);
  offloadMemcpyAsyncDtoH(dout, buffer_dev_1, buffer_size / 2, stream);
  offloadStreamSynchronize(stream);
#else
  (void)zin;
  (void)dout;
  (void)ghatmap;
  (void)npts;
  (void)ngpts;
  (void)nmaps;
  (void)scale;
#endif
}

/*******************************************************************************
 * \brief   Performs a (double precision complex) 3D-FFT on the GPU.
 * \param zin Input complex data.
 * \param zout Output complex data.
 * \param dir FFT direction (forward or backward).
 * \param npts Transform grid dimensions.
 * \param number_of_ffts Number of independent (batched) transforms.
 * \param transpose_in Whether the input array uses the transposed layout.
 * \param transpose_out Whether the output array uses the transposed layout.
 * \author  Andreas Gloess, Ole Schuett
 ******************************************************************************/
void fft_gpu_3d_local(const double *zin, double *zout, const bool dir,
                      const int *npts, const int number_of_ffts,
                      const bool transpose_in, const bool transpose_out) {
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
  // Check inputs.
  if (npts[0] == 0 || npts[1] == 0 || npts[2] == 0 || number_of_ffts == 0) {
    return; // Nothing to do.
  }

  // Allocate device memory.
  offload_activate_chosen_device();
  const size_t volume = (size_t)npts[0] * npts[1] * npts[2];
  const size_t buffer_size = 2 * sizeof(double) * volume * number_of_ffts;
  ensure_memory_sizes(buffer_size, 0);

  // Upload COMPLEX inputs to device.
  offloadMemcpyAsyncHtoD(buffer_dev_1, zin, buffer_size, stream);

  // Run FFT on the device.
  fft_gpu_3d(dir ? OFFLOAD_FFT_FORWARD : OFFLOAD_FFT_INVERSE, npts[0], npts[1],
             npts[2], number_of_ffts, transpose_in, transpose_out, buffer_dev_1,
             zin != zout ? buffer_dev_2 : buffer_dev_1);

  // Download to host
  offloadMemcpyAsyncDtoH(zout, zin != zout ? buffer_dev_2 : buffer_dev_1,
                         buffer_size, stream);
  offloadStreamSynchronize(stream);
#else
  (void)zin;
  (void)zout;
  (void)dir;
  (void)npts;
  (void)number_of_ffts;
  (void)transpose_in;
  (void)transpose_out;
#endif
}

/*******************************************************************************
 * \brief   Performs a 3D-R2C/C2R-FFT, on the GPU.
 * \param zin Input complex data.
 * \param zout Output complex data.
 * \param dir FFT direction (forward or backward).
 * \param npts Transform grid dimensions.
 * \param number_of_ffts Number of independent (batched) transforms.
 * \param transpose_in Whether the input array uses the transposed layout.
 * \param transpose_out Whether the output array uses the transposed layout.
 * \author  Andreas Gloess, Ole Schuett
 ******************************************************************************/
void fft_gpu_3d_r2c_local(const double *zin, double *zout, const bool dir,
                          const int *npts, const int number_of_ffts,
                          const bool transpose_in, const bool transpose_out) {
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
  // Check inputs.
  if (npts[0] == 0 || npts[1] == 0 || npts[2] == 0 || number_of_ffts == 0) {
    return; // Nothing to do.
  }

  // Allocate device memory. cuFFT halves the last dimension, and the
  // transform is done out-of-place so that neither side needs padding.
  offload_activate_chosen_device();
  const size_t real_size = sizeof(double) * npts[0] * npts[1] *
                           (zin != zout ? npts[2] : 2 * (npts[2] / 2 + 1)) *
                           number_of_ffts;
  const size_t complex_size = sizeof(double) * 2 * npts[0] * npts[1] *
                              (npts[2] / 2 + 1) * number_of_ffts;
  ensure_memory_sizes(complex_size > real_size ? complex_size : real_size, 0);

  // Upload inputs to device.
  offloadMemcpyAsyncHtoD(buffer_dev_1, zin, dir ? real_size : complex_size,
                         stream);

  // Run FFT on the device.
  fft_gpu_r2c_3d(dir ? OFFLOAD_FFT_FORWARD : OFFLOAD_FFT_INVERSE, npts[0],
                 npts[1], npts[2], number_of_ffts, transpose_in, transpose_out,
                 buffer_dev_1, zin != zout ? buffer_dev_2 : buffer_dev_1);

  // Download to host
  offloadMemcpyAsyncDtoH(zout, zin != zout ? buffer_dev_2 : buffer_dev_1,
                         dir ? complex_size : real_size, stream);
  offloadStreamSynchronize(stream);
#else
  (void)zin;
  (void)zout;
  (void)dir;
  (void)npts;
  (void)number_of_ffts;
  (void)transpose_in;
  (void)transpose_out;
#endif
}

/*******************************************************************************
 * \brief   Performs a (double to complex double) blow-up and a (double
 *          precision complex) 2D-FFT on the GPU.
 * \param din Input data buffer.
 * \param zout Output complex data.
 * \param npts Transform grid dimensions.
 * \author  Andreas Gloess, Ole Schuett
 ******************************************************************************/
void fft_gpu_cff(const double *din, double *zout, const int *npts) {
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
  // Check inputs.
  const int nrpts = npts[0] * npts[1] * npts[2];
  if (nrpts == 0) {
    return; // Nothing to do.
  }

  // Allocate device memory.
  offload_activate_chosen_device();
  const size_t buffer_size = 2 * sizeof(double) * nrpts;
  ensure_memory_sizes(buffer_size, 0);

  // Upload REAL input and convert to COMPLEX on device.
  offloadMemcpyAsyncHtoD(buffer_dev_1, din, buffer_size / 2, stream);
  fft_gpu_launch_real_to_complex(buffer_dev_1, buffer_dev_2, nrpts, stream);

  // Run FFT on the device.
  // NOTE: Could use 2D-FFT, but CUDA does them C-shaped which is not optimal.
  fft_gpu_1d(OFFLOAD_FFT_FORWARD, npts[2], npts[0] * npts[1], true, false,
             npts[0] * npts[1], npts[2], buffer_dev_2, buffer_dev_1);
  fft_gpu_1d(OFFLOAD_FFT_FORWARD, npts[1], npts[0] * npts[2], true, false,
             npts[0] * npts[2], npts[1], buffer_dev_1, buffer_dev_2);

  // Download COMPLEX results to host.
  offloadMemcpyAsyncDtoH(zout, buffer_dev_2, buffer_size, stream);
  offloadStreamSynchronize(stream);
#else
  (void)din;
  (void)zout;
  (void)npts;
#endif
}

/*******************************************************************************
 * \brief   Performs a (double precision complex) 2D-FFT and a (double complex
 *          to double) shrink-down on the GPU.
 * \param zin Input complex data.
 * \param dout Output data buffer.
 * \param npts Transform grid dimensions.
 * \author  Andreas Gloess, Ole Schuett
 ******************************************************************************/
void fft_gpu_ffc(const double *zin, double *dout, const int *npts) {
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
  // Check inputs.
  const int nrpts = npts[0] * npts[1] * npts[2];
  if (nrpts == 0) {
    return; // Nothing to do.
  }

  // Allocate device memory.
  offload_activate_chosen_device();
  const size_t buffer_size = 2 * sizeof(double) * nrpts;
  ensure_memory_sizes(buffer_size, 0);

  // Upload COMPLEX input to device.
  offloadMemcpyAsyncHtoD(buffer_dev_1, zin, buffer_size, stream);

  // Run FFT on the device.
  // NOTE: Could use 2D-FFT, but CUDA does them C-shaped which is not optimal.
  fft_gpu_1d(OFFLOAD_FFT_INVERSE, npts[1], npts[0] * npts[2], false, true,
             npts[1], npts[0] * npts[2], buffer_dev_1, buffer_dev_2);
  fft_gpu_1d(OFFLOAD_FFT_INVERSE, npts[2], npts[0] * npts[1], false, true,
             npts[2], npts[0] * npts[1], buffer_dev_2, buffer_dev_1);
  fft_gpu_launch_complex_to_real(buffer_dev_1, buffer_dev_2, nrpts, stream);

  // Download REAL results to host.
  offloadMemcpyAsyncDtoH(dout, buffer_dev_2, buffer_size / 2, stream);
  offloadStreamSynchronize(stream);
#else
  (void)zin;
  (void)dout;
  (void)npts;
#endif
}

/*******************************************************************************
 * \brief   Performs a (double to complex double) blow-up and a (double
 *          precision complex) 1D-FFT on the GPU.
 * \param din Input data buffer.
 * \param zout Output complex data.
 * \param npts Transform grid dimensions.
 * \author  Andreas Gloess, Ole Schuett
 ******************************************************************************/
void fft_gpu_cf(const double *din, double *zout, const int *npts) {
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
  // Check inputs.
  const int nrpts = npts[0] * npts[1] * npts[2];
  if (nrpts == 0) {
    return; // Nothing to do.
  }

  // Allocate device memory.
  offload_activate_chosen_device();
  const size_t buffer_size = 2 * sizeof(double) * nrpts;
  ensure_memory_sizes(buffer_size, 0);

  // Upload REAL input and convert to COMPLEX on device.
  offloadMemcpyAsyncHtoD(buffer_dev_1, din, buffer_size / 2, stream);
  fft_gpu_launch_real_to_complex(buffer_dev_1, buffer_dev_2, nrpts, stream);

  // Run FFT on the device.
  fft_gpu_1d(OFFLOAD_FFT_FORWARD, npts[2], npts[0] * npts[1], true, false,
             npts[0] * npts[1], npts[2], buffer_dev_2, buffer_dev_1);

  // Download COMPLEX results from device.
  offloadMemcpyAsyncDtoH(zout, buffer_dev_1, buffer_size, stream);
  offloadStreamSynchronize(stream);
#else
  (void)din;
  (void)zout;
  (void)npts;
#endif
}

/*******************************************************************************
 * \brief   Performs a (double precision complex) 1D-FFT and a (double complex
 *          to double) shrink-down on the GPU.
 * \param zin Input complex data.
 * \param dout Output data buffer.
 * \param npts Transform grid dimensions.
 * \author  Andreas Gloess, Ole Schuett
 ******************************************************************************/
void fft_gpu_fc(const double *zin, double *dout, const int *npts) {
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
  // Check inputs.
  const int nrpts = npts[0] * npts[1] * npts[2];
  if (nrpts == 0) {
    return; // Nothing to do.
  }

  // Allocate device memory.
  offload_activate_chosen_device();
  const size_t buffer_size = 2 * sizeof(double) * nrpts;
  ensure_memory_sizes(buffer_size, 0);

  // Upload COMPLEX input to device.
  offloadMemcpyAsyncHtoD(buffer_dev_1, zin, buffer_size, stream);

  // Run FFT on the device.
  fft_gpu_1d(OFFLOAD_FFT_INVERSE, npts[2], npts[0] * npts[1], false, true,
             npts[2], npts[0] * npts[1], buffer_dev_1, buffer_dev_2);

  // Convert COMPLEX results to REAL and download to host.
  fft_gpu_launch_complex_to_real(buffer_dev_2, buffer_dev_1, nrpts, stream);
  offloadMemcpyAsyncDtoH(dout, buffer_dev_1, buffer_size / 2, stream);
  offloadStreamSynchronize(stream);
#else
  (void)zin;
  (void)dout;
  (void)npts;
#endif
}

/*******************************************************************************
 * \brief   Performs a (double precision complex) 1D-FFT on the GPU.
 * \param zin Input complex data.
 * \param zout Output complex data.
 * \param dir FFT direction (forward or backward).
 * \param n Transform length.
 * \param m Number of transforms.
 * \param transpose_in Whether the input array uses the transposed layout.
 * \param transpose_out Whether the output array uses the transposed layout.
 * \param leading_dimension_in Leading dimension of the input array.
 * \param leading_dimension_out Leading dimension of the output array.
 * \author  Andreas Gloess, Ole Schuett
 ******************************************************************************/
void fft_gpu_1d_local(const double *zin, double *zout, const bool dir,
                      const int n, const int m, const bool transpose_in,
                      const bool transpose_out, const int leading_dimension_in,
                      const int leading_dimension_out) {
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
  // Check inputs.
  if (n == 0 || m == 0) {
    return; // Nothing to do.
  }

  // Allocate device memory.
  offload_activate_chosen_device();
  const size_t input_elements =
      transpose_in ? (size_t)(n - 1) * leading_dimension_in + m
                   : (size_t)(m - 1) * leading_dimension_in + n;
  const size_t output_elements =
      transpose_out ? (size_t)(n - 1) * leading_dimension_out + m
                    : (size_t)(m - 1) * leading_dimension_out + n;
  const size_t input_size = 2 * sizeof(double) * input_elements;
  const size_t output_size = 2 * sizeof(double) * output_elements;
  ensure_memory_sizes(imax(input_size, output_size), 0);

  // Upload COMPLEX input to device.
  offloadMemcpyAsyncHtoD(buffer_dev_1, zin, input_size, stream);

  // Run FFT on the device.
  double *output_dev = zin != zout ? buffer_dev_2 : buffer_dev_1;
  fft_gpu_1d(dir ? OFFLOAD_FFT_FORWARD : OFFLOAD_FFT_INVERSE, n, m,
             transpose_in, transpose_out, leading_dimension_in,
             leading_dimension_out, buffer_dev_1, output_dev);

  // Download only the valid (strided) results so that padding between
  // transforms in the host array is left untouched.
  const size_t element_size = 2 * sizeof(double);
  const size_t width = (size_t)(transpose_out ? m : n) * element_size;
  const size_t height = (size_t)(transpose_out ? n : m);
  const size_t pitch = (size_t)leading_dimension_out * element_size;
  offloadMemcpy2DAsync(zout, pitch, output_dev, pitch, width, height, stream);
  offloadStreamSynchronize(stream);
#else
  (void)zin;
  (void)zout;
  (void)dir;
  (void)n;
  (void)m;
  (void)transpose_in;
  (void)transpose_out;
  (void)leading_dimension_in;
  (void)leading_dimension_out;
#endif
}

/*******************************************************************************
 * \brief   Performs a (double precision complex) 1D-FFT on the GPU.
 * \param zin Input complex data.
 * \param zout Output complex data.
 * \param dir FFT direction (forward or backward).
 * \param n Transform length.
 * \param m Number of transforms.
 * \param transpose_in Whether the input array uses the transposed layout.
 * \param transpose_out Whether the output array uses the transposed layout.
 * \param leading_dimension_in Leading dimension of the input array.
 * \param leading_dimension_out Leading dimension of the output array.
 * \author  Andreas Gloess, Ole Schuett
 ******************************************************************************/
void fft_gpu_1d_r2c_local(const double *zin, double *zout, const bool dir,
                          const int n, const int m, const bool transpose_in,
                          const bool transpose_out,
                          const int leading_dimension_in,
                          const int leading_dimension_out) {
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
  // Check inputs.
  if (n == 0 || m == 0) {
    return;
  }

  // Allocate device memory.
  offload_activate_chosen_device();
  const size_t input_size =
      sizeof(double) * leading_dimension_in *
      (transpose_in ? (zin != zout && dir ? n : 2 * (n / 2 + 1))
                    : (dir ? m : 2 * m));
  const size_t output_size =
      sizeof(double) * leading_dimension_out *
      (transpose_out ? (zin != zout && !dir ? n : 2 * (n / 2 + 1))
                     : (!dir ? m : 2 * m));
  ensure_memory_sizes(imax(input_size, output_size), 0);

  // Upload COMPLEX input to device.
  offloadMemcpyAsyncHtoD(buffer_dev_1, zin, input_size, stream);

  // Run FFT on the device.
  fft_gpu_r2c_1d(dir ? OFFLOAD_FFT_FORWARD : OFFLOAD_FFT_INVERSE, n, m,
                 transpose_in, transpose_out, leading_dimension_in,
                 leading_dimension_out, buffer_dev_1,
                 zin != zout ? buffer_dev_2 : buffer_dev_1);

  // Download COMPLEX results from device.
  offloadMemcpyAsyncDtoH(zout, zin != zout ? buffer_dev_2 : buffer_dev_1,
                         output_size, stream);
  offloadStreamSynchronize(stream);
#else
  (void)zin;
  (void)zout;
  (void)dir;
  (void)n;
  (void)m;
  (void)transpose_in;
  (void)transpose_out;
  (void)leading_dimension_in;
  (void)leading_dimension_out;
#endif
}

/*******************************************************************************
 * \brief   Performs a (double precision complex) 2D-FFT on the GPU.
 * \param zin Input complex data.
 * \param zout Output complex data.
 * \param dir FFT direction (forward or backward).
 * \param n Transform length.
 * \param m Number of transforms.
 * \param transpose_in Whether the input array uses the transposed layout.
 * \param transpose_out Whether the output array uses the transposed layout.
 * \author  Frederick Stein
 ******************************************************************************/
void fft_gpu_2d_local(const double *zin, double *zout, const bool dir,
                      const int n[2], const int m, const bool transpose_in,
                      const bool transpose_out) {
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
  // Check inputs.
  if (n[0] == 0 || n[1] == 0 || m == 0) {
    return;
  }

  // Allocate device memory.
  offload_activate_chosen_device();
  const size_t buffer_size = 2 * sizeof(double) * n[0] * n[1] * m;
  ensure_memory_sizes(buffer_size, 0);

  // Upload COMPLEX input to device.
  offloadMemcpyAsyncHtoD(buffer_dev_1, zin, buffer_size, stream);

  // Run FFT on the device.
  fft_gpu_2d(dir ? OFFLOAD_FFT_FORWARD : OFFLOAD_FFT_INVERSE, n, m,
             transpose_in, transpose_out, buffer_dev_1,
             zin != zout ? buffer_dev_2 : buffer_dev_1);

  // Download COMPLEX results from device.
  offloadMemcpyAsyncDtoH(zout, zin != zout ? buffer_dev_2 : buffer_dev_1,
                         buffer_size, stream);
  offloadStreamSynchronize(stream);
#else
  (void)zin;
  (void)zout;
  (void)dir;
  (void)n;
  (void)m;
  (void)transpose_in;
  (void)transpose_out;
#endif
}

/*******************************************************************************
 * \brief   Performs a (double precision complex) R2C/C2R2D-FFT on the GPU.
 * \param zin Input complex data.
 * \param zout Output complex data.
 * \param dir FFT direction (forward or backward).
 * \param n Transform length.
 * \param m Number of transforms.
 * \param transpose_in Whether the input array uses the transposed layout.
 * \param transpose_out Whether the output array uses the transposed layout.
 * \author  Andreas Gloess, Ole Schuett
 ******************************************************************************/
void fft_gpu_2d_r2c_local(const double *zin, double *zout, const bool dir,
                          const int n[2], const int m, const bool transpose_in,
                          const bool transpose_out) {
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
  // Check inputs.
  if (n[0] == 0 || n[1] == 0 || m == 0) {
    return;
  }

  // Allocate device memory.
  offload_activate_chosen_device();
  const int input_size = sizeof(double) * n[0] *
                         (zin != zout && dir ? n[1] : 2 * (n[1] / 2 + 1)) * m;
  const int output_size = sizeof(double) * n[0] *
                          (zin != zout && !dir ? n[1] : 2 * (n[1] / 2 + 1)) * m;
  ensure_memory_sizes(imax(input_size, output_size), 0);

  // Upload COMPLEX input to device.
  offloadMemcpyAsyncHtoD(buffer_dev_1, zin, input_size, stream);

  // Run FFT on the device.
  fft_gpu_r2c_2d(dir ? OFFLOAD_FFT_FORWARD : OFFLOAD_FFT_INVERSE, n, m,
                 transpose_in, transpose_out, buffer_dev_1,
                 zin != zout ? buffer_dev_2 : buffer_dev_1);

  // Download COMPLEX results from device.
  offloadMemcpyAsyncDtoH(zout, zin != zout ? buffer_dev_2 : buffer_dev_1,
                         output_size, stream);
  offloadStreamSynchronize(stream);
#else
  (void)zin;
  (void)zout;
  (void)dir;
  (void)n;
  (void)m;
  (void)transpose_in;
  (void)transpose_out;
#endif
}

/*******************************************************************************
 * \brief   Performs a (double precision complex) 1D-FFT, followed by a (double
 *          precision complex) gather, on the GPU.
 * \param zin Input complex data.
 * \param zout Output complex data.
 * \param ghatmap Index map for reciprocal-space points.
 * \param npts Transform grid dimensions.
 * \param mmax Maximum Miller index.
 * \param ngpts Number of grid points.
 * \param scale Scaling factor.
 * \author  Andreas Gloess, Ole Schuett
 ******************************************************************************/
void fft_gpu_fg(const double *zin, double *zout, const int *ghatmap,
                const int *npts, const int mmax, const int ngpts,
                const double scale) {
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
  // Check inputs.
  const int nrpts = npts[0] * mmax;
  cp_assert(ngpts <= nrpts);
  if (nrpts == 0 || ngpts == 0) {
    return; // Nothing to do.
  }

  // Allocate device memory.
  offload_activate_chosen_device();
  const size_t buffer_size = 2 * sizeof(double) * nrpts;
  const size_t map_size = sizeof(int) * ngpts;
  ensure_memory_sizes(buffer_size, map_size);

  // Upload COMPLEX inputs to device.
  offloadMemcpyAsyncHtoD(buffer_dev_1, zin, buffer_size, stream);

  // Run FFT on the device.
  fft_gpu_1d(OFFLOAD_FFT_FORWARD, npts[0], mmax, true, false, mmax, npts[0],
             buffer_dev_1, buffer_dev_2);

  // Upload map and run gather on the device.
  offloadMemcpyAsyncHtoD(ghatmap_dev, ghatmap, map_size, stream);
  fft_gpu_launch_gather(buffer_dev_1, buffer_dev_2, scale, ngpts, ghatmap_dev,
                        stream);

  // Download COMPLEX results from device.
  offloadMemcpyAsyncDtoH(zout, buffer_dev_1, 2 * sizeof(double) * ngpts,
                         stream);
  offloadStreamSynchronize(stream);
#else
  (void)zin;
  (void)zout;
  (void)ghatmap;
  (void)npts;
  (void)mmax;
  (void)ngpts;
  (void)scale;
#endif
}

/*******************************************************************************
 * \brief   Performs a (double precision complex) scatter, followed by a
 *          (double precision complex) 1D-FFT, on the GPU.
 * \param zin Input complex data.
 * \param zout Output complex data.
 * \param ghatmap Index map for reciprocal-space points.
 * \param npts Transform grid dimensions.
 * \param mmax Maximum Miller index.
 * \param ngpts Number of grid points.
 * \param nmaps Number of index maps.
 * \param scale Scaling factor.
 * \author  Andreas Gloess, Ole Schuett
 ******************************************************************************/
void fft_gpu_sf(const double *zin, double *zout, const int *ghatmap,
                const int *npts, const int mmax, const int ngpts,
                const int nmaps, const double scale) {
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
  // Check inputs.
  const int nrpts = npts[0] * mmax;
  cp_assert(ngpts <= nrpts);
  if (nrpts == 0 || ngpts == 0) {
    return; // Nothing to do.
  }

  // Allocate device memory.
  offload_activate_chosen_device();
  const size_t buffer_size = 2 * sizeof(double) * nrpts;
  const size_t map_size = sizeof(int) * nmaps * ngpts;
  ensure_memory_sizes(buffer_size, map_size);

  // Upload COMPLEX inputs to device.
  offloadMemcpyAsyncHtoD(buffer_dev_1, zin, 2 * sizeof(double) * ngpts, stream);

  // Upload map and run scatter on the device.
  offloadMemcpyAsyncHtoD(ghatmap_dev, ghatmap, map_size, stream);
  offloadMemsetAsync(buffer_dev_2, 0, buffer_size, stream);
  fft_gpu_launch_scatter(buffer_dev_2, buffer_dev_1, scale, ngpts, nmaps,
                         ghatmap_dev, stream);

  // Run FFT on the device.
  fft_gpu_1d(OFFLOAD_FFT_INVERSE, npts[0], mmax, false, true, npts[0], mmax,
             buffer_dev_2, buffer_dev_1);

  // Download COMPLEX results from device.
  offloadMemcpyAsyncDtoH(zout, buffer_dev_1, buffer_size, stream);
  offloadStreamSynchronize(stream);
#else
  (void)zin;
  (void)zout;
  (void)ghatmap;
  (void)npts;
  (void)mmax;
  (void)ngpts;
  (void)nmaps;
  (void)scale;
#endif
}

#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)

#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT) && defined(__parallel)
typedef struct {
  int fcomm;
  ncclComm_t ncomm;
  int np;
} fft_nccl_cache_entry;

#define FFT_NCCL_CACHE_MAX 16
static fft_nccl_cache_entry fft_nccl_cache[FFT_NCCL_CACHE_MAX];
static int fft_nccl_cache_count = 0;

static ncclComm_t fft_get_nccl_comm(const int fcomm) {
  for (int i = 0; i < fft_nccl_cache_count; i++) {
    if (fft_nccl_cache[i].fcomm == fcomm) {
      return fft_nccl_cache[i].ncomm;
    }
  }
  MPI_Comm comm = MPI_Comm_f2c(fcomm);
  int rank = 0, size = 1;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &size);
  ncclUniqueId id;
  if (rank == 0) {
    cp_assert(ncclGetUniqueId(&id) == ncclSuccess);
  }
  MPI_Bcast(&id, sizeof(id), MPI_BYTE, 0, comm);
  ncclComm_t ncomm;
  cp_assert(ncclCommInitRank(&ncomm, size, id, rank) == ncclSuccess);
  if (fft_nccl_cache_count < FFT_NCCL_CACHE_MAX) {
    fft_nccl_cache[fft_nccl_cache_count].fcomm = fcomm;
    fft_nccl_cache[fft_nccl_cache_count].ncomm = ncomm;
    fft_nccl_cache[fft_nccl_cache_count].np = size;
    fft_nccl_cache_count++;
  }
  return ncomm;
}

static void fft_nccl_alltoallv_z(const double *sendbuf, const int *scount,
                                 const int *sdispl, double *recvbuf,
                                 const int *rcount, const int *rdispl,
                                 const int np, const int fcomm,
                                 offloadStream_t s) {
  ncclComm_t ncomm = fft_get_nccl_comm(fcomm);
  cp_assert(ncclGroupStart() == ncclSuccess);
  for (int p = 0; p < np; p++) {
    if (scount[p] > 0) {
      cp_assert(ncclSend(sendbuf + 2 * (size_t)sdispl[p], 2 * (size_t)scount[p],
                         ncclDouble, p, ncomm, s) == ncclSuccess);
    }
    if (rcount[p] > 0) {
      cp_assert(ncclRecv(recvbuf + 2 * (size_t)rdispl[p], 2 * (size_t)rcount[p],
                         ncclDouble, p, ncomm, s) == ncclSuccess);
    }
  }
  cp_assert(ncclGroupEnd() == ncclSuccess);
}
#endif

#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
// Fast chunked pinned H2D/D2H + parallel OMP memcpy to avoid catastrophic
// pageable D2H bottleneck
static void fft_omp_memcpy(void *dst, const void *src, const size_t bytes) {
  if (bytes < 4 * 1024 * 1024) {
    memcpy(dst, src, bytes);
    return;
  }
  const int nthr = omp_get_max_threads();
  const size_t chunk = (bytes + (size_t)nthr - 1) / (size_t)nthr;
#pragma omp parallel for schedule(static, 1)
  for (int t = 0; t < nthr; t++) {
    const size_t off = (size_t)t * chunk;
    if (off < bytes) {
      const size_t len = (off + chunk <= bytes) ? chunk : (bytes - off);
      memcpy((char *)dst + off, (const char *)src + off, len);
    }
  }
}

static void fft_h2d_fast(void *dst_dev, const void *src_host,
                         const size_t bytes, offloadStream_t s) {
  if (bytes == 0)
    return;
  if (bytes < 1024 * 1024) {
    offloadMemcpyAsyncHtoD(dst_dev, src_host, bytes, s);
    return;
  }
  gpu_thread_data *td = &gpu_data[GPU_THREAD_ID];
  const size_t chunk_max = td->host_pinned_size;
  for (size_t off = 0; off < bytes; off += chunk_max) {
    const size_t len = (off + chunk_max <= bytes) ? chunk_max : (bytes - off);
    fft_omp_memcpy(td->host_pinned_buf, (const char *)src_host + off, len);
    offloadMemcpyAsyncHtoD((char *)dst_dev + off, td->host_pinned_buf, len, s);
    offloadStreamSynchronize(s);
  }
}

static void fft_d2h_fast(void *dst_host, const void *src_dev,
                         const size_t bytes, offloadStream_t s) {
  if (bytes == 0)
    return;
  if (bytes < 1024 * 1024) {
    offloadMemcpyAsyncDtoH(dst_host, src_dev, bytes, s);
    offloadStreamSynchronize(s);
    return;
  }
  gpu_thread_data *td = &gpu_data[GPU_THREAD_ID];
  const size_t chunk_max = td->host_pinned_size;
  for (size_t off = 0; off < bytes; off += chunk_max) {
    const size_t len = (off + chunk_max <= bytes) ? chunk_max : (bytes - off);
    offloadMemcpyAsyncDtoH(td->host_pinned_buf, (const char *)src_dev + off,
                           len, s);
    offloadStreamSynchronize(s);
    fft_omp_memcpy((char *)dst_host + off, td->host_pinned_buf, len);
  }
}

// Persistent GPU cache for ghatmap (avoids 210 MB H2D upload on every FFT
// call!)
typedef struct {
  const int *host_ptr;
  size_t bytes;
  int *dev_ptr;
} ghatmap_cache_entry;

#define GHATMAP_CACHE_MAX 16
static ghatmap_cache_entry ghatmap_cache[GHATMAP_CACHE_MAX];
static int ghatmap_cache_count = 0;

static const int *fft_get_cached_ghatmap(const int *host_ptr,
                                         const size_t bytes,
                                         offloadStream_t s) {
  for (int i = 0; i < ghatmap_cache_count; i++) {
    if (ghatmap_cache[i].host_ptr == host_ptr &&
        ghatmap_cache[i].bytes == bytes) {
      return ghatmap_cache[i].dev_ptr;
    }
  }
  if (ghatmap_cache_count < GHATMAP_CACHE_MAX) {
    int *dptr = NULL;
    offloadMalloc((void **)&dptr, bytes);
    fft_h2d_fast(dptr, host_ptr, bytes, s);
    ghatmap_cache[ghatmap_cache_count].host_ptr = host_ptr;
    ghatmap_cache[ghatmap_cache_count].bytes = bytes;
    ghatmap_cache[ghatmap_cache_count].dev_ptr = dptr;
    ghatmap_cache_count++;
    return dptr;
  }
  fft_h2d_fast(ghatmap_dev, host_ptr, bytes, s);
  return ghatmap_dev;
}
#endif

static void ensure_yzp_size(const size_t requested_yzp_size) {
  cp_assert(is_initialized);
  ensure_thread_data();
  if (requested_yzp_size > allocated_yzp_size) {
    offloadFree(yzp_dev);
    offloadMalloc((void **)&yzp_dev, requested_yzp_size);
    allocated_yzp_size = requested_yzp_size;
  }
}

typedef struct {
  const int *host_yzp;
  const int *host_nray;
  size_t yzp_ints;
  int np;
  int *dev_ptr;
} yzp_cache_entry_t;

#define YZP_CACHE_MAX 16
static yzp_cache_entry_t yzp_cache[YZP_CACHE_MAX];
static int yzp_cache_count = 0;

static const int *fft_get_cached_yzp(const int *yzp, const int *nray,
                                     const size_t yzp_ints, const int np,
                                     offloadStream_t s) {
  for (int i = 0; i < yzp_cache_count; i++) {
    if (yzp_cache[i].host_yzp == yzp && yzp_cache[i].host_nray == nray &&
        yzp_cache[i].yzp_ints == yzp_ints && yzp_cache[i].np == np) {
      return yzp_cache[i].dev_ptr;
    }
  }
  const size_t total_bytes = sizeof(int) * (yzp_ints + (size_t)np);
  if (yzp_cache_count < YZP_CACHE_MAX) {
    int *dptr = NULL;
    offloadMalloc((void **)&dptr, total_bytes);
    offloadMemcpyAsyncHtoD(dptr, yzp, sizeof(int) * yzp_ints, s);
    offloadMemcpyAsyncHtoD(dptr + yzp_ints, nray, sizeof(int) * (size_t)np, s);
    yzp_cache[yzp_cache_count].host_yzp = yzp;
    yzp_cache[yzp_cache_count].host_nray = nray;
    yzp_cache[yzp_cache_count].yzp_ints = yzp_ints;
    yzp_cache[yzp_cache_count].np = np;
    yzp_cache[yzp_cache_count].dev_ptr = dptr;
    yzp_cache_count++;
    return dptr;
  }
  ensure_yzp_size(total_bytes);
  offloadMemcpyAsyncHtoD(yzp_dev, yzp, sizeof(int) * yzp_ints, s);
  offloadMemcpyAsyncHtoD(yzp_dev + yzp_ints, nray, sizeof(int) * (size_t)np, s);
  return yzp_dev;
}

typedef struct {
  const int *host_ptr;
  size_t bytes;
  int *dev_ptr;
} gidx_cache_entry_t;

#define GIDX_CACHE_MAX 16
static gidx_cache_entry_t gidx_cache[GIDX_CACHE_MAX];
static int gidx_cache_count = 0;

static const int *fft_get_cached_gidx(const int *host_ptr, const size_t bytes,
                                      offloadStream_t s) {
  for (int i = 0; i < gidx_cache_count; i++) {
    if (gidx_cache[i].host_ptr == host_ptr && gidx_cache[i].bytes == bytes) {
      return gidx_cache[i].dev_ptr;
    }
  }
  if (gidx_cache_count < GIDX_CACHE_MAX) {
    int *dptr = NULL;
    offloadMalloc((void **)&dptr, bytes);
    fft_h2d_fast(dptr, host_ptr, bytes, s);
    gidx_cache[gidx_cache_count].host_ptr = host_ptr;
    gidx_cache[gidx_cache_count].bytes = bytes;
    gidx_cache[gidx_cache_count].dev_ptr = dptr;
    gidx_cache_count++;
    return dptr;
  }
  int *dptr = gidx_cache[0].dev_ptr;
  if (bytes > gidx_cache[0].bytes) {
    offloadFree(dptr);
    offloadMalloc((void **)&dptr, bytes);
    gidx_cache[0].dev_ptr = dptr;
  }
  fft_h2d_fast(dptr, host_ptr, bytes, s);
  gidx_cache[0].host_ptr = host_ptr;
  gidx_cache[0].bytes = bytes;
  return dptr;
}
#endif

/*******************************************************************************
 * rief GPU-resident distributed 3D forward FFT (tf_type=200) using
 *        GPU pack + CUDA-aware MPI_Alltoallv over NVLink.
 ******************************************************************************/
void fft_gpu_r3dc1d_200_c(const double *din, double *zout, const int *ghatmap,
                          const int *npts_loc, const int *npts_glob,
                          const int mmax, const int ngpts, const double scale,
                          const int *yzp, const int *nray, const int nm,
                          const int np, const int *scount, const int *sdispl,
                          const int *rcount, const int *rdispl,
                          const int fcomm) {
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT) && defined(__parallel)
  const int nx_loc = npts_loc[0];
  const int ny = npts_loc[1];
  const int nz = npts_loc[2];
  const int nx_glob = npts_glob[0];
  const size_t nrpts_loc = (size_t)nx_loc * (size_t)ny * (size_t)nz;
  const size_t nrpts_rr = (size_t)nm * (size_t)nx_loc * (size_t)np;
  const size_t nrpts_s = (size_t)mmax * (size_t)nx_glob;
  size_t max_elems = nrpts_loc;
  if (nrpts_rr > max_elems)
    max_elems = nrpts_rr;
  if (nrpts_s > max_elems)
    max_elems = nrpts_s;
  if (max_elems == 0)
    return;

  offload_activate_chosen_device();
  const size_t buf_bytes = 2 * sizeof(double) * max_elems;
  const size_t map_bytes =
      (ngpts > 0) ? (sizeof(int) * (size_t)ngpts) : sizeof(int);
  const size_t yzp_ints = 2 * (size_t)nm * (size_t)np;
  const size_t yzp_bytes = sizeof(int) * (yzp_ints + (size_t)np);
  ensure_memory_sizes(buf_bytes, map_bytes);
  ensure_yzp_size(yzp_bytes);

  static int prof_cnt = 0;
  int do_prof = 0;
  int my_rk = 0;
  if (do_prof) {
    MPI_Comm_rank(MPI_Comm_f2c(fcomm), &my_rk);
    do_prof = (my_rk == 0);
  }
  double t0 = 0, t1 = 0, t2 = 0, t3 = 0, t4 = 0, t5 = 0, t6 = 0;
  if (do_prof) {
    offloadStreamSynchronize(stream);
    t0 = omp_get_wtime();
  }

  // 1. H2D real + real->complex + 2D FFT along z, y (result in buffer_dev_2:
  // (ny, nz, nx_loc))
  if (nrpts_loc > 0) {
    fft_h2d_fast(buffer_dev_1, din, sizeof(double) * nrpts_loc, stream);
    if (do_prof) {
      offloadStreamSynchronize(stream);
      t1 = omp_get_wtime();
    }
    fft_gpu_launch_real_to_complex(buffer_dev_1, buffer_dev_2, (int)nrpts_loc,
                                   stream);
    fft_gpu_1d(OFFLOAD_FFT_FORWARD, nz, nx_loc * ny, true, false, nx_loc * ny,
               nz, buffer_dev_2, buffer_dev_1);
    fft_gpu_1d(OFFLOAD_FFT_FORWARD, ny, nx_loc * nz, true, false, nx_loc * nz,
               ny, buffer_dev_1, buffer_dev_2);
    if (do_prof) {
      offloadStreamSynchronize(stream);
      t2 = omp_get_wtime();
    }
  }

  // 2. GPU pack (buffer_dev_2 -> buffer_dev_1)
  offloadMemcpyAsyncHtoD(yzp_dev, yzp, sizeof(int) * yzp_ints, stream);
  offloadMemcpyAsyncHtoD(yzp_dev + yzp_ints, nray, sizeof(int) * (size_t)np,
                         stream);
  if (nrpts_rr > 0) {
    fft_gpu_launch_yz_to_x_pack(buffer_dev_2, buffer_dev_1, yzp_dev,
                                yzp_dev + yzp_ints, ny, nz, nx_loc, nm, np,
                                stream);
  }
  if (do_prof) {
    offloadStreamSynchronize(stream);
    t3 = omp_get_wtime();
  }
  // 3. Async NCCL Alltoallv directly over NVLink on the same CUDA stream!
  fft_nccl_alltoallv_z(buffer_dev_1, scount, sdispl, buffer_dev_2, rcount,
                       rdispl, np, fcomm, stream);
  if (do_prof) {
    offloadStreamSynchronize(stream);
    t4 = omp_get_wtime();
  }

  // 4. 1D FFT along x + gather + D2H active G-vectors
  if (nx_glob > 0 && ngpts > 0) {
    fft_gpu_1d(OFFLOAD_FFT_FORWARD, nx_glob, mmax, true, false, mmax, nx_glob,
               buffer_dev_2, buffer_dev_1);
    const int *d_gmap =
        fft_get_cached_ghatmap(ghatmap, sizeof(int) * (size_t)ngpts, stream);
    fft_gpu_launch_gather(buffer_dev_2, buffer_dev_1, scale, ngpts, d_gmap,
                          stream);
    if (do_prof) {
      offloadStreamSynchronize(stream);
      t5 = omp_get_wtime();
    }
    fft_d2h_fast(zout, buffer_dev_2, 2 * sizeof(double) * (size_t)ngpts,
                 stream);
    if (do_prof) {
      t6 = omp_get_wtime();
      fprintf(stderr,
              "[FFT_PROF #%d] nloc=(%d,%d,%d) mmax=%d ngpts=%d | H2D=%.1fms "
              "2DFFT=%.1fms Pack=%.1fms NCCL=%.1fms XFFT+Gath=%.1fms "
              "D2H=%.1fms TOTAL=%.1fms\n",
              prof_cnt++, nx_loc, ny, nz, mmax, ngpts, (t1 - t0) * 1e3,
              (t2 - t1) * 1e3, (t3 - t2) * 1e3, (t4 - t3) * 1e3,
              (t5 - t4) * 1e3, (t6 - t5) * 1e3, (t6 - t0) * 1e3);
      fflush(stderr);
    }
  }
#else
  (void)din;
  (void)zout;
  (void)ghatmap;
  (void)npts_loc;
  (void)npts_glob;
  (void)mmax;
  (void)ngpts;
  (void)scale;
  (void)yzp;
  (void)nray;
  (void)nm;
  (void)np;
  (void)scount;
  (void)sdispl;
  (void)rcount;
  (void)rdispl;
  (void)fcomm;
#endif
}

/*******************************************************************************
 * rief GPU-resident distributed 3D backward FFT (tf_type=200) using
 *        CUDA-aware MPI_Alltoallv over NVLink + GPU unpack.
 ******************************************************************************/
void fft_gpu_c1dr3d_200_c(const double *zin, double *dout, const int *ghatmap,
                          const int *npts_loc, const int *npts_glob,
                          const int mmax, const int ngpts, const int nmaps,
                          const double scale, const int *yzp, const int *nray,
                          const int nm, const int np, const int *scount,
                          const int *sdispl, const int *rcount,
                          const int *rdispl, const int fcomm) {
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT) && defined(__parallel)
  const int nx_loc = npts_loc[0];
  const int ny = npts_loc[1];
  const int nz = npts_loc[2];
  const int nx_glob = npts_glob[0];
  const size_t nrpts_loc = (size_t)nx_loc * (size_t)ny * (size_t)nz;
  const size_t nrpts_rr = (size_t)nm * (size_t)nx_loc * (size_t)np;
  const size_t nrpts_s = (size_t)mmax * (size_t)nx_glob;
  size_t max_elems = nrpts_loc;
  if (nrpts_rr > max_elems)
    max_elems = nrpts_rr;
  if (nrpts_s > max_elems)
    max_elems = nrpts_s;
  if (max_elems == 0)
    return;

  offload_activate_chosen_device();
  const size_t buf_bytes = 2 * sizeof(double) * max_elems;
  const size_t map_bytes =
      (ngpts > 0) ? (sizeof(int) * (size_t)nmaps * (size_t)ngpts) : sizeof(int);
  const size_t yzp_ints = 2 * (size_t)nm * (size_t)np;
  const size_t yzp_bytes = sizeof(int) * (yzp_ints + (size_t)np);
  ensure_memory_sizes(buf_bytes, map_bytes);
  ensure_yzp_size(yzp_bytes);

  // 1. H2D active G-vectors + scatter + 1D FFT along x (result in buffer_dev_1:
  // (mmax, nx_glob))
  if (nx_glob > 0 && ngpts > 0) {
    fft_h2d_fast(buffer_dev_1, zin, 2 * sizeof(double) * (size_t)ngpts, stream);
    const int *d_gmap = fft_get_cached_ghatmap(
        ghatmap, sizeof(int) * (size_t)nmaps * (size_t)ngpts, stream);
    offloadMemsetAsync(buffer_dev_2, 0, 2 * sizeof(double) * nrpts_s, stream);
    fft_gpu_launch_scatter(buffer_dev_2, buffer_dev_1, scale, ngpts, nmaps,
                           d_gmap, stream);
    fft_gpu_1d(OFFLOAD_FFT_INVERSE, nx_glob, mmax, false, true, nx_glob, mmax,
               buffer_dev_2, buffer_dev_1);
  }
  // 2. Async NCCL Alltoallv directly over NVLink on the same CUDA stream!
  fft_nccl_alltoallv_z(buffer_dev_1, scount, sdispl, buffer_dev_2, rcount,
                       rdispl, np, fcomm, stream);

  // 3. Zero buffer_dev_1 + GPU unpack (buffer_dev_2 -> buffer_dev_1) + 2D FFT
  // along y, z + complex->real + D2H
  if (nrpts_loc > 0) {
    offloadMemcpyAsyncHtoD(yzp_dev, yzp, sizeof(int) * yzp_ints, stream);
    offloadMemcpyAsyncHtoD(yzp_dev + yzp_ints, nray, sizeof(int) * (size_t)np,
                           stream);
    offloadMemsetAsync(buffer_dev_1, 0, 2 * sizeof(double) * nrpts_loc, stream);
    if (nrpts_rr > 0) {
      fft_gpu_launch_x_to_yz_unpack(buffer_dev_2, buffer_dev_1, yzp_dev,
                                    yzp_dev + yzp_ints, ny, nz, nx_loc, nm, np,
                                    stream);
    }
    fft_gpu_1d(OFFLOAD_FFT_INVERSE, ny, nx_loc * nz, false, true, ny,
               nx_loc * nz, buffer_dev_1, buffer_dev_2);
    fft_gpu_1d(OFFLOAD_FFT_INVERSE, nz, nx_loc * ny, false, true, nz,
               nx_loc * ny, buffer_dev_2, buffer_dev_1);
    fft_gpu_launch_complex_to_real(buffer_dev_1, buffer_dev_2, (int)nrpts_loc,
                                   stream);
    fft_d2h_fast(dout, buffer_dev_2, sizeof(double) * nrpts_loc, stream);
  }
#else
  (void)zin;
  (void)dout;
  (void)ghatmap;
  (void)npts_loc;
  (void)npts_glob;
  (void)mmax;
  (void)ngpts;
  (void)nmaps;
  (void)scale;
  (void)yzp;
  (void)nray;
  (void)nm;
  (void)np;
  (void)scount;
  (void)sdispl;
  (void)rcount;
  (void)rdispl;
  (void)fcomm;
#endif
}

#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT) && defined(__parallel)
// Persistent GPU cache for pw_grid%g (3 * ngpts doubles) and dev_accum_g
static const double *cached_gvec_host = NULL;
static size_t cached_gvec_bytes = 0;
static double *cached_gvec_dev = NULL;

static const double *fft_get_cached_gvec(const double *host_gvec,
                                         const size_t bytes,
                                         offloadStream_t s) {
  if (cached_gvec_host == host_gvec && cached_gvec_bytes == bytes &&
      cached_gvec_dev != NULL) {
    return cached_gvec_dev;
  }
  if (bytes > cached_gvec_bytes || cached_gvec_dev == NULL) {
    if (cached_gvec_dev != NULL)
      offloadFree(cached_gvec_dev);
    offloadMalloc((void **)&cached_gvec_dev, bytes);
    cached_gvec_bytes = bytes;
  }
  fft_h2d_fast(cached_gvec_dev, host_gvec, bytes, s);
  cached_gvec_host = host_gvec;
  return cached_gvec_dev;
}

static double *dev_accum_g = NULL;
static size_t dev_accum_g_bytes = 0;

static double *fft_ensure_accum_g(const size_t bytes) {
  if (bytes > dev_accum_g_bytes || dev_accum_g == NULL) {
    if (dev_accum_g != NULL)
      offloadFree(dev_accum_g);
    offloadMalloc((void **)&dev_accum_g, bytes);
    dev_accum_g_bytes = bytes;
  }
  return dev_accum_g;
}

/*******************************************************************************
 * rief GPU-resident xc_pw_divergence (tf_type=200):
 *        Eliminates 3 x 840MB D2H + 1 x 840MB H2D G-space PCIe transfers!
 ******************************************************************************/
void fft_gpu_xc_pw_divergence_200_c(
    const double *din0, const double *din1, const double *din2, double *dout,
    const double *g_vec, const int *ghatmap, const int *npts_loc,
    const int *npts_glob, const int mmax, const int ngpts, const int nmaps,
    const double fwd_scale, const int *yzp, const int *nray, const int nm,
    const int np, const int *f_scount, const int *f_sdispl, const int *f_rcount,
    const int *f_rdispl, const int *b_scount, const int *b_sdispl,
    const int *b_rcount, const int *b_rdispl, const int fcomm) {
  const int nx_loc = npts_loc[0];
  const int ny = npts_loc[1];
  const int nz = npts_loc[2];
  const int nx_glob = npts_glob[0];
  const size_t nrpts_loc = (size_t)nx_loc * (size_t)ny * (size_t)nz;
  const size_t nrpts_rr = (size_t)nm * (size_t)nx_loc * (size_t)np;
  const size_t nrpts_s = (size_t)mmax * (size_t)nx_glob;
  size_t max_elems = nrpts_loc;
  if (nrpts_rr > max_elems)
    max_elems = nrpts_rr;
  if (nrpts_s > max_elems)
    max_elems = nrpts_s;
  if (max_elems == 0)
    return;

  offload_activate_chosen_device();
  const size_t buf_bytes = 2 * sizeof(double) * max_elems;
  const size_t map_bytes =
      (ngpts > 0) ? (sizeof(int) * (size_t)nmaps * (size_t)ngpts) : sizeof(int);
  const size_t yzp_ints = 2 * (size_t)nm * (size_t)np;
  ensure_memory_sizes(buf_bytes, map_bytes);
  const int *d_yzp_c = fft_get_cached_yzp(yzp, nray, yzp_ints, np, stream);

  const int *d_gmap_fwd =
      (ngpts > 0)
          ? fft_get_cached_ghatmap(ghatmap, sizeof(int) * (size_t)ngpts, stream)
          : ghatmap_dev;
  const double *d_gvec =
      (ngpts > 0) ? fft_get_cached_gvec(
                        g_vec, 3 * sizeof(double) * (size_t)ngpts, stream)
                  : NULL;
  double *d_acc = (ngpts > 0)
                      ? fft_ensure_accum_g(2 * sizeof(double) * (size_t)ngpts)
                      : NULL;
  if (ngpts > 0) {
    offloadMemsetAsync(d_acc, 0, 2 * sizeof(double) * (size_t)ngpts, stream);
  }

  const double *dins[3] = {din0, din1, din2};
  for (int idir = 0; idir < 3; idir++) {
    if (nrpts_loc > 0) {
      fft_h2d_fast(buffer_dev_1, dins[idir], sizeof(double) * nrpts_loc,
                   stream);
      fft_gpu_launch_real_to_complex(buffer_dev_1, buffer_dev_2, (int)nrpts_loc,
                                     stream);
      fft_gpu_1d(OFFLOAD_FFT_FORWARD, nz, nx_loc * ny, true, false, nx_loc * ny,
                 nz, buffer_dev_2, buffer_dev_1);
      fft_gpu_1d(OFFLOAD_FFT_FORWARD, ny, nx_loc * nz, true, false, nx_loc * nz,
                 ny, buffer_dev_1, buffer_dev_2);
    }
    if (nrpts_rr > 0) {
      fft_gpu_launch_yz_to_x_pack(buffer_dev_2, buffer_dev_1, d_yzp_c,
                                  d_yzp_c + yzp_ints, ny, nz, nx_loc, nm, np,
                                  stream);
    }
    fft_nccl_alltoallv_z(buffer_dev_1, f_scount, f_sdispl, buffer_dev_2,
                         f_rcount, f_rdispl, np, fcomm, stream);
    if (nx_glob > 0 && ngpts > 0) {
      fft_gpu_1d(OFFLOAD_FFT_FORWARD, nx_glob, mmax, true, false, mmax, nx_glob,
                 buffer_dev_2, buffer_dev_1);
      fft_gpu_launch_gather(buffer_dev_2, buffer_dev_1, fwd_scale, ngpts,
                            d_gmap_fwd, stream);
      // Accumulate d_acc += i * g[idir] * buffer_dev_2 directly on GPU!
      fft_gpu_launch_acc_ig(buffer_dev_2, d_acc, d_gvec, idir, ngpts, stream);
    }
  }

  // Backward 3D FFT directly from d_acc on GPU -> dout (real space)!
  if (nx_glob > 0 && ngpts > 0) {
    const int *d_gmap_bwd = fft_get_cached_ghatmap(
        ghatmap, sizeof(int) * (size_t)nmaps * (size_t)ngpts, stream);
    offloadMemsetAsync(buffer_dev_2, 0, 2 * sizeof(double) * nrpts_s, stream);
    fft_gpu_launch_scatter(buffer_dev_2, d_acc, 1.0, ngpts, nmaps, d_gmap_bwd,
                           stream);
    fft_gpu_1d(OFFLOAD_FFT_INVERSE, nx_glob, mmax, false, true, nx_glob, mmax,
               buffer_dev_2, buffer_dev_1);
  }
  fft_nccl_alltoallv_z(buffer_dev_1, b_scount, b_sdispl, buffer_dev_2, b_rcount,
                       b_rdispl, np, fcomm, stream);
  if (nrpts_loc > 0) {
    offloadMemsetAsync(buffer_dev_1, 0, 2 * sizeof(double) * nrpts_loc, stream);
    if (nrpts_rr > 0) {
      fft_gpu_launch_x_to_yz_unpack(buffer_dev_2, buffer_dev_1, d_yzp_c,
                                    d_yzp_c + yzp_ints, ny, nz, nx_loc, nm, np,
                                    stream);
    }
    fft_gpu_1d(OFFLOAD_FFT_INVERSE, ny, nx_loc * nz, false, true, ny,
               nx_loc * nz, buffer_dev_1, buffer_dev_2);
    fft_gpu_1d(OFFLOAD_FFT_INVERSE, nz, nx_loc * ny, false, true, nz,
               nx_loc * ny, buffer_dev_2, buffer_dev_1);
    fft_gpu_launch_complex_to_real(buffer_dev_1, buffer_dev_2, (int)nrpts_loc,
                                   stream);
    fft_d2h_fast(dout, buffer_dev_2, sizeof(double) * nrpts_loc, stream);
  }
}

/*******************************************************************************
 * rief GPU-resident xc_pw_gradient (tf_type=200):
 *        Uploads pw_g ONCE (instead of 3x), computes i*g[idir]*pw_g on GPU!
 ******************************************************************************/
void fft_gpu_xc_pw_gradient_200_c(
    const double *zin, double *dout0, double *dout1, double *dout2,
    const double *g_vec, const int *ghatmap, const int *npts_loc,
    const int *npts_glob, const int mmax, const int ngpts, const int nmaps,
    const int *yzp, const int *nray, const int nm, const int np,
    const int *b_scount, const int *b_sdispl, const int *b_rcount,
    const int *b_rdispl, const int fcomm) {
  const int nx_loc = npts_loc[0];
  const int ny = npts_loc[1];
  const int nz = npts_loc[2];
  const int nx_glob = npts_glob[0];
  const size_t nrpts_loc = (size_t)nx_loc * (size_t)ny * (size_t)nz;
  const size_t nrpts_rr = (size_t)nm * (size_t)nx_loc * (size_t)np;
  const size_t nrpts_s = (size_t)mmax * (size_t)nx_glob;
  size_t max_elems = nrpts_loc;
  if (nrpts_rr > max_elems)
    max_elems = nrpts_rr;
  if (nrpts_s > max_elems)
    max_elems = nrpts_s;
  if (max_elems == 0)
    return;

  offload_activate_chosen_device();
  const size_t buf_bytes = 2 * sizeof(double) * max_elems;
  const size_t map_bytes =
      (ngpts > 0) ? (sizeof(int) * (size_t)nmaps * (size_t)ngpts) : sizeof(int);
  const size_t yzp_ints = 2 * (size_t)nm * (size_t)np;
  ensure_memory_sizes(buf_bytes, map_bytes);
  const int *d_yzp_c = fft_get_cached_yzp(yzp, nray, yzp_ints, np, stream);

  const int *d_gmap_bwd =
      (ngpts > 0)
          ? fft_get_cached_ghatmap(
                ghatmap, sizeof(int) * (size_t)nmaps * (size_t)ngpts, stream)
          : ghatmap_dev;
  const double *d_gvec =
      (ngpts > 0) ? fft_get_cached_gvec(
                        g_vec, 3 * sizeof(double) * (size_t)ngpts, stream)
                  : NULL;
  double *d_in_g = (ngpts > 0)
                       ? fft_ensure_accum_g(2 * sizeof(double) * (size_t)ngpts)
                       : NULL;
  if (ngpts > 0) {
    fft_h2d_fast(d_in_g, zin, 2 * sizeof(double) * (size_t)ngpts, stream);
  }

  double *douts[3] = {dout0, dout1, dout2};
  for (int idir = 0; idir < 3; idir++) {
    if (nx_glob > 0 && ngpts > 0) {
      fft_gpu_launch_mul_ig(d_in_g, buffer_dev_1, d_gvec, idir, ngpts, stream);
      offloadMemsetAsync(buffer_dev_2, 0, 2 * sizeof(double) * nrpts_s, stream);
      fft_gpu_launch_scatter(buffer_dev_2, buffer_dev_1, 1.0, ngpts, nmaps,
                             d_gmap_bwd, stream);
      fft_gpu_1d(OFFLOAD_FFT_INVERSE, nx_glob, mmax, false, true, nx_glob, mmax,
                 buffer_dev_2, buffer_dev_1);
    }
    fft_nccl_alltoallv_z(buffer_dev_1, b_scount, b_sdispl, buffer_dev_2,
                         b_rcount, b_rdispl, np, fcomm, stream);
    if (nrpts_loc > 0) {
      offloadMemsetAsync(buffer_dev_1, 0, 2 * sizeof(double) * nrpts_loc,
                         stream);
      if (nrpts_rr > 0) {
        fft_gpu_launch_x_to_yz_unpack(buffer_dev_2, buffer_dev_1, d_yzp_c,
                                      d_yzp_c + yzp_ints, ny, nz, nx_loc, nm,
                                      np, stream);
      }
      fft_gpu_1d(OFFLOAD_FFT_INVERSE, ny, nx_loc * nz, false, true, ny,
                 nx_loc * nz, buffer_dev_1, buffer_dev_2);
      fft_gpu_1d(OFFLOAD_FFT_INVERSE, nz, nx_loc * ny, false, true, nz,
                 nx_loc * ny, buffer_dev_2, buffer_dev_1);
      fft_gpu_launch_complex_to_real(buffer_dev_1, buffer_dev_2, (int)nrpts_loc,
                                     stream);
      fft_d2h_fast(douts[idir], buffer_dev_2, sizeof(double) * nrpts_loc,
                   stream);
    }
  }
}

#if defined(__LIBXC) && !defined(__NO_OFFLOAD_LIBXC)
typedef struct {
  int func_id;
  int fam; // 0=LDA, 1=GGA, 2=MGGA
  double eps_rho;
  double eps_tau;
  xc_func_type func;
} xc_gpu_func_cache_entry_t;

#define XC_GPU_FUNC_CACHE_MAX 16
static xc_gpu_func_cache_entry_t xc_gpu_func_cache[XC_GPU_FUNC_CACHE_MAX];
static int xc_gpu_func_cache_n = 0;

static xc_func_type *xc_gpu_get_cached_func(const int func_id, const int fam,
                                            const double eps_rho,
                                            const double eps_tau) {
  for (int i = 0; i < xc_gpu_func_cache_n; i++) {
    if (xc_gpu_func_cache[i].func_id == func_id &&
        xc_gpu_func_cache[i].eps_rho == eps_rho &&
        (fam < 2 || xc_gpu_func_cache[i].eps_tau == eps_tau)) {
      return &xc_gpu_func_cache[i].func;
    }
  }
  int slot = xc_gpu_func_cache_n;
  if (slot >= XC_GPU_FUNC_CACHE_MAX) {
    slot = 0;
    xc_func_end(&xc_gpu_func_cache[slot].func);
  } else {
    xc_gpu_func_cache_n++;
  }
  xc_gpu_func_cache[slot].func_id = func_id;
  xc_gpu_func_cache[slot].fam = fam;
  xc_gpu_func_cache[slot].eps_rho = eps_rho;
  xc_gpu_func_cache[slot].eps_tau = eps_tau;
  int rc = xc_func_init_flags(&xc_gpu_func_cache[slot].func, func_id,
                              XC_UNPOLARIZED, XC_FLAGS_ON_DEVICE);
  if (rc != 0) {
    fprintf(stderr, "[CP2K GPU XC] xc_func_init failed for id=%d rc=%d\n",
            func_id, rc);
    return NULL;
  }
  xc_func_set_dens_threshold(&xc_gpu_func_cache[slot].func, eps_rho);
  if (fam == 2) {
    xc_func_set_tau_threshold(&xc_gpu_func_cache[slot].func, eps_tau);
  }
  return &xc_gpu_func_cache[slot].func;
}

static double *xc_gpu_pool_dev = NULL;
static size_t xc_gpu_pool_bytes = 0;
static double *xc_gpu_chunk_dev = NULL;
static size_t xc_gpu_chunk_bytes = 0;

static void xc_gpu_ensure_pools(const size_t main_bytes,
                                const size_t chunk_bytes) {
  if (main_bytes > xc_gpu_pool_bytes) {
    if (xc_gpu_pool_dev != NULL)
      offloadFree(xc_gpu_pool_dev);
    offloadMalloc((void **)&xc_gpu_pool_dev, main_bytes);
    xc_gpu_pool_bytes = main_bytes;
  }
  if (chunk_bytes > xc_gpu_chunk_bytes) {
    if (xc_gpu_chunk_dev != NULL)
      offloadFree(xc_gpu_chunk_dev);
    offloadMalloc((void **)&xc_gpu_chunk_dev, chunk_bytes);
    xc_gpu_chunk_bytes = chunk_bytes;
  }
}

void fft_gpu_xc_mgga_fused_200_c(
    const double *rho_r, const double *rho_g, const double *tau_r,
    double *vxc_rho_out, double *vxc_tau_out, double *exc_local_out,
    const int compute_virial, double *virial6_out, const int nfuncs,
    const int *func_ids, const int *func_fams, const double *func_scales,
    const int has_grad, const int has_tau, const double rho_cutoff,
    const double drho_cutoff, const double tau_cutoff, const double scale_fwd,
    const int *npts_loc, const int *npts_glob, const int nm, const int mmax,
    const int np, const int ngpts, const int nmaps, const int *ghatmap,
    const double *g_vec, const int *yzp, const int *nray, const int *f_scount,
    const int *f_sdispl, const int *f_rcount, const int *f_rdispl,
    const int *b_scount, const int *b_sdispl, const int *b_rcount,
    const int *b_rdispl, const int fcomm) {
  const int nx_loc = npts_loc[0];
  const int ny = npts_loc[1];
  const int nz = npts_loc[2];
  const int nx_glob = npts_glob[0];
  const size_t nrpts_loc = (size_t)nx_loc * (size_t)ny * (size_t)nz;
  const size_t nrpts_rr = (size_t)nm * (size_t)nx_loc * (size_t)np;
  const size_t nrpts_s = (size_t)mmax * (size_t)nx_glob;
  size_t max_elems = nrpts_loc;
  if (nrpts_rr > max_elems)
    max_elems = nrpts_rr;
  if (nrpts_s > max_elems)
    max_elems = nrpts_s;

  *exc_local_out = 0.0;
  if (compute_virial && virial6_out != NULL) {
    for (int k = 0; k < 6; k++)
      virial6_out[k] = 0.0;
  }
  if (max_elems == 0)
    return;

  offload_activate_chosen_device();
  const size_t buf_bytes = 2 * sizeof(double) * max_elems;
  const size_t map_bytes =
      (ngpts > 0) ? (sizeof(int) * (size_t)nmaps * (size_t)ngpts) : sizeof(int);
  const size_t yzp_ints = 2 * (size_t)nm * (size_t)np;
  const size_t yzp_bytes = sizeof(int) * (yzp_ints + (size_t)np);
  ensure_memory_sizes(buf_bytes, map_bytes);
  ensure_yzp_size(yzp_bytes);

  const int n_arrays = 2 + (has_grad ? 4 : 0) + (has_tau ? 2 : 0);
  const size_t main_bytes =
      (nrpts_loc > 0) ? ((size_t)n_arrays * sizeof(double) * nrpts_loc)
                      : sizeof(double);
  const size_t chunk_sz = 4194304; // 4M points = 32 MB per chunk buffer
  const size_t chunk_eff =
      (nrpts_loc > 0 && nrpts_loc < chunk_sz) ? nrpts_loc : chunk_sz;
  const size_t chunk_bytes = (8 * chunk_eff + 8) * sizeof(double);
  xc_gpu_ensure_pools(main_bytes, chunk_bytes);

  // Partition main GPU pool
  double *p_cur = xc_gpu_pool_dev;
  double *d_rho = p_cur;
  p_cur += nrpts_loc;
  double *d_vrho = p_cur;
  p_cur += nrpts_loc;
  double *d_drho[3] = {NULL, NULL, NULL};
  double *d_vsigma = NULL;
  if (has_grad) {
    d_drho[0] = p_cur;
    p_cur += nrpts_loc;
    d_drho[1] = p_cur;
    p_cur += nrpts_loc;
    d_drho[2] = p_cur;
    p_cur += nrpts_loc;
    d_vsigma = p_cur;
    p_cur += nrpts_loc;
  }
  double *d_tau = NULL;
  double *d_vtau = NULL;
  if (has_tau) {
    d_tau = p_cur;
    p_cur += nrpts_loc;
    d_vtau = p_cur;
    p_cur += nrpts_loc;
  }

  // Partition chunk scratch pool
  double *c_cur = xc_gpu_chunk_dev;
  double *d_c_sigma = c_cur;
  c_cur += chunk_eff;
  double *d_c_tau_p = c_cur;
  c_cur += chunk_eff;
  double *d_c_lapl = c_cur;
  c_cur += chunk_eff;
  double *d_c_zk = c_cur;
  c_cur += chunk_eff;
  double *d_c_vrho = c_cur;
  c_cur += chunk_eff;
  double *d_c_vsig = c_cur;
  c_cur += chunk_eff;
  double *d_c_vlapl = c_cur;
  c_cur += chunk_eff;
  double *d_c_vtau = c_cur;
  c_cur += chunk_eff;
  double *d_exc_sum = c_cur;

  const int *d_gmap = NULL;
  const double *d_gvec = NULL;
  double *d_acc_g = NULL;

  if (has_grad) {
    offloadMemcpyAsyncHtoD(yzp_dev, yzp, sizeof(int) * yzp_ints, stream);
    offloadMemcpyAsyncHtoD(yzp_dev + yzp_ints, nray, sizeof(int) * (size_t)np,
                           stream);
    d_gmap =
        (ngpts > 0)
            ? fft_get_cached_ghatmap(
                  ghatmap, sizeof(int) * (size_t)nmaps * (size_t)ngpts, stream)
            : ghatmap_dev;
    d_gvec = (ngpts > 0)
                 ? fft_get_cached_gvec(
                       g_vec, 3 * sizeof(double) * (size_t)ngpts, stream)
                 : NULL;
    d_acc_g = (ngpts > 0)
                  ? fft_ensure_accum_g(2 * sizeof(double) * (size_t)ngpts)
                  : NULL;

    // Stage A: GPU-resident gradient drho[0..2] from rho_g (ZERO D2H)
    if (ngpts > 0) {
      fft_h2d_fast(d_acc_g, rho_g, 2 * sizeof(double) * (size_t)ngpts, stream);
    }
    for (int idir = 0; idir < 3; idir++) {
      if (nx_glob > 0 && ngpts > 0) {
        fft_gpu_launch_mul_ig(d_acc_g, buffer_dev_1, d_gvec, idir, ngpts,
                              stream);
        offloadMemsetAsync(buffer_dev_2, 0, 2 * sizeof(double) * nrpts_s,
                           stream);
        fft_gpu_launch_scatter(buffer_dev_2, buffer_dev_1, 1.0, ngpts, nmaps,
                               d_gmap, stream);
        fft_gpu_1d(OFFLOAD_FFT_INVERSE, nx_glob, mmax, false, true, nx_glob,
                   mmax, buffer_dev_2, buffer_dev_1);
      }
      fft_nccl_alltoallv_z(buffer_dev_1, b_scount, b_sdispl, buffer_dev_2,
                           b_rcount, b_rdispl, np, fcomm, stream);
      if (nrpts_loc > 0) {
        offloadMemsetAsync(buffer_dev_1, 0, 2 * sizeof(double) * nrpts_loc,
                           stream);
        if (nrpts_rr > 0) {
          fft_gpu_launch_x_to_yz_unpack(buffer_dev_2, buffer_dev_1, yzp_dev,
                                        yzp_dev + yzp_ints, ny, nz, nx_loc, nm,
                                        np, stream);
        }
        fft_gpu_1d(OFFLOAD_FFT_INVERSE, ny, nx_loc * nz, false, true, ny,
                   nx_loc * nz, buffer_dev_1, buffer_dev_2);
        fft_gpu_1d(OFFLOAD_FFT_INVERSE, nz, nx_loc * ny, false, true, nz,
                   nx_loc * ny, buffer_dev_2, buffer_dev_1);
        fft_gpu_launch_complex_to_real(buffer_dev_1, d_drho[idir],
                                       (int)nrpts_loc, stream);
      }
    }
  }

  // Stage B: Upload rho_r (and tau_r if MGGA) once, zero accumulators
  if (nrpts_loc > 0) {
    fft_h2d_fast(d_rho, rho_r, sizeof(double) * nrpts_loc, stream);
    offloadMemsetAsync(d_vrho, 0, sizeof(double) * nrpts_loc, stream);
    if (has_grad) {
      offloadMemsetAsync(d_vsigma, 0, sizeof(double) * nrpts_loc, stream);
    }
    if (has_tau) {
      fft_h2d_fast(d_tau, tau_r, sizeof(double) * nrpts_loc, stream);
      offloadMemsetAsync(d_vtau, 0, sizeof(double) * nrpts_loc, stream);
      offloadMemsetAsync(d_c_lapl, 0, sizeof(double) * chunk_eff, stream);
    }
    offloadMemsetAsync(d_exc_sum, 0, sizeof(double), stream);
  }
  offloadStreamSynchronize(stream);

  // Stage C: Chunked CUDA LibXC on default stream (0) — zero PCIe traffic!
  if (nrpts_loc > 0) {
    xc_func_type *funcs[XC_GPU_FUNC_CACHE_MAX];
    for (int f = 0; f < nfuncs; f++) {
      funcs[f] = xc_gpu_get_cached_func(func_ids[f], func_fams[f], rho_cutoff,
                                        tau_cutoff);
    }
    for (size_t off = 0; off < nrpts_loc; off += chunk_eff) {
      const size_t nb =
          (off + chunk_eff <= nrpts_loc) ? chunk_eff : (nrpts_loc - off);
      fft_gpu_launch_xc_prep_chunk(
          d_rho + off, has_grad ? (d_drho[0] + off) : NULL,
          has_grad ? (d_drho[1] + off) : NULL,
          has_grad ? (d_drho[2] + off) : NULL, has_tau ? (d_tau + off) : NULL,
          d_c_sigma, d_c_tau_p, has_grad, has_tau, rho_cutoff, tau_cutoff,
          (int)nb, NULL);

      for (int f = 0; f < nfuncs; f++) {
        const int fam = func_fams[f];
        if (fam == 2) {
          xc_mgga_exc_vxc(funcs[f], nb, d_rho + off, d_c_sigma, d_c_lapl,
                          d_c_tau_p, d_c_zk, d_c_vrho, d_c_vsig, d_c_vlapl,
                          d_c_vtau);
        } else if (fam == 1) {
          xc_gga_exc_vxc(funcs[f], nb, d_rho + off, d_c_sigma, d_c_zk, d_c_vrho,
                         d_c_vsig);
        } else {
          xc_lda_exc_vxc(funcs[f], nb, d_rho + off, d_c_zk, d_c_vrho);
        }
        fft_gpu_launch_xc_accum_chunk(
            d_rho + off, d_c_sigma, has_tau ? (d_tau + off) : NULL, d_c_zk,
            d_c_vrho, d_c_vsig, d_c_vtau, d_vrho + off,
            has_grad ? (d_vsigma + off) : NULL, has_tau ? (d_vtau + off) : NULL,
            d_exc_sum, fam, func_scales[f], rho_cutoff, tau_cutoff, (int)nb,
            NULL);
      }
    }
    offloadStreamSynchronize(NULL);
  }

  double *d_vir6 = d_exc_sum + 1;
  // Stage D: GPU-resident (-2 * vsigma * drho) + optional virial + divergence
  // added into d_vrho
  if (has_grad) {
    if (compute_virial) {
      offloadMemsetAsync(d_vir6, 0, 6 * sizeof(double), stream);
    }
    if (nrpts_loc > 0) {
      fft_gpu_launch_xc_scale_drho(d_drho[0], d_drho[1], d_drho[2], d_vsigma,
                                   drho_cutoff, compute_virial ? d_vir6 : NULL,
                                   (int)nrpts_loc, stream);
    }
    if (ngpts > 0) {
      offloadMemsetAsync(d_acc_g, 0, 2 * sizeof(double) * (size_t)ngpts,
                         stream);
    }
    for (int idir = 0; idir < 3; idir++) {
      if (nrpts_loc > 0) {
        fft_gpu_launch_real_to_complex(d_drho[idir], buffer_dev_1,
                                       (int)nrpts_loc, stream);
        fft_gpu_1d(OFFLOAD_FFT_FORWARD, nz, nx_loc * ny, true, false,
                   nx_loc * ny, nz, buffer_dev_1, buffer_dev_2);
        fft_gpu_1d(OFFLOAD_FFT_FORWARD, ny, nx_loc * nz, true, false,
                   nx_loc * nz, ny, buffer_dev_2, buffer_dev_1);
        if (nrpts_rr > 0) {
          fft_gpu_launch_yz_to_x_pack(buffer_dev_1, buffer_dev_2, yzp_dev,
                                      yzp_dev + yzp_ints, ny, nz, nx_loc, nm,
                                      np, stream);
        }
      }
      fft_nccl_alltoallv_z(buffer_dev_2, f_scount, f_sdispl, buffer_dev_1,
                           f_rcount, f_rdispl, np, fcomm, stream);
      if (nx_glob > 0 && ngpts > 0) {
        fft_gpu_1d(OFFLOAD_FFT_FORWARD, nx_glob, mmax, true, false, mmax,
                   nx_glob, buffer_dev_1, buffer_dev_2);
        fft_gpu_launch_gather(buffer_dev_1, buffer_dev_2, scale_fwd, ngpts,
                              d_gmap, stream);
        fft_gpu_launch_acc_ig(buffer_dev_1, d_acc_g, d_gvec, idir, ngpts,
                              stream);
      }
    }
    if (nx_glob > 0 && ngpts > 0) {
      offloadMemsetAsync(buffer_dev_2, 0, 2 * sizeof(double) * nrpts_s, stream);
      fft_gpu_launch_scatter(buffer_dev_2, d_acc_g, 1.0, ngpts, nmaps, d_gmap,
                             stream);
      fft_gpu_1d(OFFLOAD_FFT_INVERSE, nx_glob, mmax, false, true, nx_glob, mmax,
                 buffer_dev_2, buffer_dev_1);
    }
    fft_nccl_alltoallv_z(buffer_dev_1, b_scount, b_sdispl, buffer_dev_2,
                         b_rcount, b_rdispl, np, fcomm, stream);
    if (nrpts_loc > 0) {
      offloadMemsetAsync(buffer_dev_1, 0, 2 * sizeof(double) * nrpts_loc,
                         stream);
      if (nrpts_rr > 0) {
        fft_gpu_launch_x_to_yz_unpack(buffer_dev_2, buffer_dev_1, yzp_dev,
                                      yzp_dev + yzp_ints, ny, nz, nx_loc, nm,
                                      np, stream);
      }
      fft_gpu_1d(OFFLOAD_FFT_INVERSE, ny, nx_loc * nz, false, true, ny,
                 nx_loc * nz, buffer_dev_1, buffer_dev_2);
      fft_gpu_1d(OFFLOAD_FFT_INVERSE, nz, nx_loc * ny, false, true, nz,
                 nx_loc * ny, buffer_dev_2, buffer_dev_1);
      fft_gpu_launch_add_complex_real_to_real(buffer_dev_1, d_vrho,
                                              (int)nrpts_loc, stream);
    }
  }

  // Stage E: Final D2H — ONLY vxc_rho, vxc_tau (if MGGA), and 8-byte exc_local!
  if (nrpts_loc > 0) {
    fft_d2h_fast(vxc_rho_out, d_vrho, sizeof(double) * nrpts_loc, stream);
    if (has_tau) {
      fft_d2h_fast(vxc_tau_out, d_vtau, sizeof(double) * nrpts_loc, stream);
    }
    offloadMemcpyAsyncDtoH(exc_local_out, d_exc_sum, sizeof(double), stream);
    if (compute_virial && has_grad && virial6_out != NULL) {
      offloadMemcpyAsyncDtoH(virial6_out, d_vir6, 6 * sizeof(double), stream);
    }
  }
  offloadStreamSynchronize(stream);
}

void fft_gpu_xc_mgga_fused_gspace_200_c(
    const double *rho_g, const double *tau_g, double *vxc_rho_g_out,
    double *vxc_tau_g_out, double *exc_local_out, const int compute_virial,
    double *virial6_out, const int ng_coarse, const int *gidx, const int nfuncs,
    const int *func_ids, const int *func_fams, const double *func_scales,
    const int has_grad, const int has_tau, const double rho_cutoff,
    const double drho_cutoff, const double tau_cutoff, const double scale_fwd,
    const int *npts_loc, const int *npts_glob, const int nm, const int mmax,
    const int np, const int ngpts, const int nmaps, const int *ghatmap,
    const double *g_vec, const int *yzp, const int *nray, const int *f_scount,
    const int *f_sdispl, const int *f_rcount, const int *f_rdispl,
    const int *b_scount, const int *b_sdispl, const int *b_rcount,
    const int *b_rdispl, const int fcomm) {
  const int nx_loc = npts_loc[0];
  const int ny = npts_loc[1];
  const int nz = npts_loc[2];
  const int nx_glob = npts_glob[0];
  const size_t nrpts_loc = (size_t)nx_loc * (size_t)ny * (size_t)nz;
  const size_t nrpts_rr = (size_t)nm * (size_t)nx_loc * (size_t)np;
  const size_t nrpts_s = (size_t)mmax * (size_t)nx_glob;
  size_t max_elems = nrpts_loc;
  if (nrpts_rr > max_elems)
    max_elems = nrpts_rr;
  if (nrpts_s > max_elems)
    max_elems = nrpts_s;

  *exc_local_out = 0.0;
  if (compute_virial && virial6_out != NULL) {
    for (int k = 0; k < 6; k++)
      virial6_out[k] = 0.0;
  }
  if (max_elems == 0)
    return;

  static int prof_init = 0, do_prof = 0, prof_cnt = 0;
  if (!prof_init) {
    const char *env = getenv("CP2K_GPU_XC_PROFILE");
    do_prof = (env != NULL && env[0] == 1) ? 1 : 0;
    prof_init = 1;
  }
  double t0 = 0, t1 = 0, t2 = 0, t3 = 0, t4 = 0, t5 = 0, t6 = 0;
  if (do_prof)
    t0 = omp_get_wtime();

  offload_activate_chosen_device();
  const size_t buf_bytes = 2 * sizeof(double) * max_elems;
  const size_t map_bytes =
      (ngpts > 0) ? (sizeof(int) * (size_t)nmaps * (size_t)ngpts) : sizeof(int);
  const size_t yzp_ints = 2 * (size_t)nm * (size_t)np;
  ensure_memory_sizes(buf_bytes, map_bytes);

  const int n_arrays = 2 + (has_grad ? 4 : 0) + (has_tau ? 2 : 0);
  const size_t main_bytes =
      (nrpts_loc > 0) ? ((size_t)n_arrays * sizeof(double) * nrpts_loc)
                      : sizeof(double);
  const size_t chunk_sz = 4194304;
  const size_t chunk_eff =
      (nrpts_loc > 0 && nrpts_loc < chunk_sz) ? nrpts_loc : chunk_sz;
  const size_t chunk_bytes = (8 * chunk_eff + 16) * sizeof(double);
  xc_gpu_ensure_pools(main_bytes, chunk_bytes);

  double *p_cur = xc_gpu_pool_dev;
  double *d_rho = p_cur;
  p_cur += nrpts_loc;
  double *d_vrho = p_cur;
  p_cur += nrpts_loc;
  double *d_drho[3] = {NULL, NULL, NULL};
  double *d_vsigma = NULL;
  if (has_grad) {
    d_drho[0] = p_cur;
    p_cur += nrpts_loc;
    d_drho[1] = p_cur;
    p_cur += nrpts_loc;
    d_drho[2] = p_cur;
    p_cur += nrpts_loc;
    d_vsigma = p_cur;
    p_cur += nrpts_loc;
  }
  double *d_tau = NULL;
  double *d_vtau = NULL;
  if (has_tau) {
    d_tau = p_cur;
    p_cur += nrpts_loc;
    d_vtau = p_cur;
    p_cur += nrpts_loc;
  }

  double *c_cur = xc_gpu_chunk_dev;
  double *d_c_sigma = c_cur;
  c_cur += chunk_eff;
  double *d_c_tau_p = c_cur;
  c_cur += chunk_eff;
  double *d_c_lapl = c_cur;
  c_cur += chunk_eff;
  double *d_c_zk = c_cur;
  c_cur += chunk_eff;
  double *d_c_vrho = c_cur;
  c_cur += chunk_eff;
  double *d_c_vsig = c_cur;
  c_cur += chunk_eff;
  double *d_c_vlapl = c_cur;
  c_cur += chunk_eff;
  double *d_c_vtau = c_cur;
  c_cur += chunk_eff;
  double *d_exc_sum = c_cur;
  double *d_vir6 = c_cur + 1;

  const int *d_yzp = fft_get_cached_yzp(yzp, nray, yzp_ints, np, stream);
  const int *d_gmap =
      (ngpts > 0)
          ? fft_get_cached_ghatmap(
                ghatmap, sizeof(int) * (size_t)nmaps * (size_t)ngpts, stream)
          : ghatmap_dev;
  const double *d_gvec =
      (ngpts > 0) ? fft_get_cached_gvec(
                        g_vec, 3 * sizeof(double) * (size_t)ngpts, stream)
                  : NULL;
  double *d_acc_g = (ngpts > 0)
                        ? fft_ensure_accum_g(2 * sizeof(double) * (size_t)ngpts)
                        : NULL;
  const int use_coarse = (ng_coarse > 0 && gidx != NULL) ? 1 : 0;
  const int *d_gidx =
      use_coarse
          ? fft_get_cached_gidx(gidx, sizeof(int) * (size_t)ng_coarse, stream)
          : NULL;

  // Stage A1: Upload rho_g (600 Ry coarse if use_coarse -> 8x less PCIe!) ->
  // d_rho + d_drho[0..2]
  if (ngpts > 0) {
    if (use_coarse) {
      offloadMemsetAsync(d_acc_g, 0, 2 * sizeof(double) * (size_t)ngpts,
                         stream);
      fft_h2d_fast(buffer_dev_1, rho_g, 2 * sizeof(double) * (size_t)ng_coarse,
                   stream);
      fft_gpu_launch_gidx_scatter(d_acc_g, buffer_dev_1, d_gidx, ng_coarse,
                                  stream);
    } else {
      fft_h2d_fast(d_acc_g, rho_g, 2 * sizeof(double) * (size_t)ngpts, stream);
    }
  }
  if (nx_glob > 0 && ngpts > 0) {
    offloadMemsetAsync(buffer_dev_2, 0, 2 * sizeof(double) * nrpts_s, stream);
    fft_gpu_launch_scatter(buffer_dev_2, d_acc_g, 1.0, ngpts, nmaps, d_gmap,
                           stream);
    fft_gpu_1d(OFFLOAD_FFT_INVERSE, nx_glob, mmax, false, true, nx_glob, mmax,
               buffer_dev_2, buffer_dev_1);
  }
  fft_nccl_alltoallv_z(buffer_dev_1, b_scount, b_sdispl, buffer_dev_2, b_rcount,
                       b_rdispl, np, fcomm, stream);
  if (nrpts_loc > 0) {
    offloadMemsetAsync(buffer_dev_1, 0, 2 * sizeof(double) * nrpts_loc, stream);
    if (nrpts_rr > 0) {
      fft_gpu_launch_x_to_yz_unpack(buffer_dev_2, buffer_dev_1, d_yzp,
                                    d_yzp + yzp_ints, ny, nz, nx_loc, nm, np,
                                    stream);
    }
    fft_gpu_1d(OFFLOAD_FFT_INVERSE, ny, nx_loc * nz, false, true, ny,
               nx_loc * nz, buffer_dev_1, buffer_dev_2);
    fft_gpu_1d(OFFLOAD_FFT_INVERSE, nz, nx_loc * ny, false, true, nz,
               nx_loc * ny, buffer_dev_2, buffer_dev_1);
    fft_gpu_launch_complex_to_real(buffer_dev_1, d_rho, (int)nrpts_loc, stream);
  }

  if (has_grad) {
    for (int idir = 0; idir < 3; idir++) {
      if (nx_glob > 0 && ngpts > 0) {
        fft_gpu_launch_mul_ig(d_acc_g, buffer_dev_1, d_gvec, idir, ngpts,
                              stream);
        offloadMemsetAsync(buffer_dev_2, 0, 2 * sizeof(double) * nrpts_s,
                           stream);
        fft_gpu_launch_scatter(buffer_dev_2, buffer_dev_1, 1.0, ngpts, nmaps,
                               d_gmap, stream);
        fft_gpu_1d(OFFLOAD_FFT_INVERSE, nx_glob, mmax, false, true, nx_glob,
                   mmax, buffer_dev_2, buffer_dev_1);
      }
      fft_nccl_alltoallv_z(buffer_dev_1, b_scount, b_sdispl, buffer_dev_2,
                           b_rcount, b_rdispl, np, fcomm, stream);
      if (nrpts_loc > 0) {
        offloadMemsetAsync(buffer_dev_1, 0, 2 * sizeof(double) * nrpts_loc,
                           stream);
        if (nrpts_rr > 0) {
          fft_gpu_launch_x_to_yz_unpack(buffer_dev_2, buffer_dev_1, d_yzp,
                                        d_yzp + yzp_ints, ny, nz, nx_loc, nm,
                                        np, stream);
        }
        fft_gpu_1d(OFFLOAD_FFT_INVERSE, ny, nx_loc * nz, false, true, ny,
                   nx_loc * nz, buffer_dev_1, buffer_dev_2);
        fft_gpu_1d(OFFLOAD_FFT_INVERSE, nz, nx_loc * ny, false, true, nz,
                   nx_loc * ny, buffer_dev_2, buffer_dev_1);
        fft_gpu_launch_complex_to_real(buffer_dev_1, d_drho[idir],
                                       (int)nrpts_loc, stream);
      }
    }
  }
  if (do_prof) {
    offloadStreamSynchronize(stream);
    t1 = omp_get_wtime();
  }

  // Stage A2: Upload tau_g (600 Ry coarse if use_coarse -> 8x less PCIe!) ->
  // d_tau
  if (has_tau) {
    if (ngpts > 0) {
      if (use_coarse) {
        offloadMemsetAsync(d_acc_g, 0, 2 * sizeof(double) * (size_t)ngpts,
                           stream);
        fft_h2d_fast(buffer_dev_1, tau_g,
                     2 * sizeof(double) * (size_t)ng_coarse, stream);
        fft_gpu_launch_gidx_scatter(d_acc_g, buffer_dev_1, d_gidx, ng_coarse,
                                    stream);
      } else {
        fft_h2d_fast(d_acc_g, tau_g, 2 * sizeof(double) * (size_t)ngpts,
                     stream);
      }
    }
    if (nx_glob > 0 && ngpts > 0) {
      offloadMemsetAsync(buffer_dev_2, 0, 2 * sizeof(double) * nrpts_s, stream);
      fft_gpu_launch_scatter(buffer_dev_2, d_acc_g, 1.0, ngpts, nmaps, d_gmap,
                             stream);
      fft_gpu_1d(OFFLOAD_FFT_INVERSE, nx_glob, mmax, false, true, nx_glob, mmax,
                 buffer_dev_2, buffer_dev_1);
    }
    fft_nccl_alltoallv_z(buffer_dev_1, b_scount, b_sdispl, buffer_dev_2,
                         b_rcount, b_rdispl, np, fcomm, stream);
    if (nrpts_loc > 0) {
      offloadMemsetAsync(buffer_dev_1, 0, 2 * sizeof(double) * nrpts_loc,
                         stream);
      if (nrpts_rr > 0) {
        fft_gpu_launch_x_to_yz_unpack(buffer_dev_2, buffer_dev_1, d_yzp,
                                      d_yzp + yzp_ints, ny, nz, nx_loc, nm, np,
                                      stream);
      }
      fft_gpu_1d(OFFLOAD_FFT_INVERSE, ny, nx_loc * nz, false, true, ny,
                 nx_loc * nz, buffer_dev_1, buffer_dev_2);
      fft_gpu_1d(OFFLOAD_FFT_INVERSE, nz, nx_loc * ny, false, true, nz,
                 nx_loc * ny, buffer_dev_2, buffer_dev_1);
      fft_gpu_launch_complex_to_real(buffer_dev_1, d_tau, (int)nrpts_loc,
                                     stream);
    }
  }

  // Stage B: Zero accumulators
  if (nrpts_loc > 0) {
    offloadMemsetAsync(d_vrho, 0, sizeof(double) * nrpts_loc, stream);
    if (has_grad)
      offloadMemsetAsync(d_vsigma, 0, sizeof(double) * nrpts_loc, stream);
    if (has_tau) {
      offloadMemsetAsync(d_vtau, 0, sizeof(double) * nrpts_loc, stream);
      offloadMemsetAsync(d_c_lapl, 0, sizeof(double) * chunk_eff, stream);
    }
    offloadMemsetAsync(d_exc_sum, 0, 7 * sizeof(double), stream);
  }
  offloadStreamSynchronize(stream);
  if (do_prof)
    t2 = omp_get_wtime();

  // Stage C: Chunked CUDA LibXC on default stream (0)
  if (nrpts_loc > 0) {
    xc_func_type *funcs[XC_GPU_FUNC_CACHE_MAX];
    for (int f = 0; f < nfuncs; f++) {
      funcs[f] = xc_gpu_get_cached_func(func_ids[f], func_fams[f], rho_cutoff,
                                        tau_cutoff);
    }
    for (size_t off = 0; off < nrpts_loc; off += chunk_eff) {
      const size_t nb =
          (off + chunk_eff <= nrpts_loc) ? chunk_eff : (nrpts_loc - off);
      fft_gpu_launch_xc_prep_chunk(
          d_rho + off, has_grad ? (d_drho[0] + off) : NULL,
          has_grad ? (d_drho[1] + off) : NULL,
          has_grad ? (d_drho[2] + off) : NULL, has_tau ? (d_tau + off) : NULL,
          d_c_sigma, d_c_tau_p, has_grad, has_tau, rho_cutoff, tau_cutoff,
          (int)nb, NULL);

      for (int f = 0; f < nfuncs; f++) {
        const int fam = func_fams[f];
        if (fam == 2) {
          xc_mgga_exc_vxc(funcs[f], nb, d_rho + off, d_c_sigma, d_c_lapl,
                          d_c_tau_p, d_c_zk, d_c_vrho, d_c_vsig, d_c_vlapl,
                          d_c_vtau);
        } else if (fam == 1) {
          xc_gga_exc_vxc(funcs[f], nb, d_rho + off, d_c_sigma, d_c_zk, d_c_vrho,
                         d_c_vsig);
        } else {
          xc_lda_exc_vxc(funcs[f], nb, d_rho + off, d_c_zk, d_c_vrho);
        }
        fft_gpu_launch_xc_accum_chunk(
            d_rho + off, d_c_sigma, has_tau ? (d_tau + off) : NULL, d_c_zk,
            d_c_vrho, d_c_vsig, d_c_vtau, d_vrho + off,
            has_grad ? (d_vsigma + off) : NULL, has_tau ? (d_vtau + off) : NULL,
            d_exc_sum, fam, func_scales[f], rho_cutoff, tau_cutoff, (int)nb,
            NULL);
      }
    }
    offloadStreamSynchronize(NULL);
  }
  if (do_prof)
    t3 = omp_get_wtime();

  // Stage D: Accumulate divergence directly in G-space (d_acc_g) + optional
  // virial
  if (ngpts > 0) {
    offloadMemsetAsync(d_acc_g, 0, 2 * sizeof(double) * (size_t)ngpts, stream);
  }
  if (has_grad) {
    if (nrpts_loc > 0) {
      fft_gpu_launch_xc_scale_drho(d_drho[0], d_drho[1], d_drho[2], d_vsigma,
                                   drho_cutoff, compute_virial ? d_vir6 : NULL,
                                   (int)nrpts_loc, stream);
    }
    for (int idir = 0; idir < 3; idir++) {
      if (nrpts_loc > 0) {
        fft_gpu_launch_real_to_complex(d_drho[idir], buffer_dev_1,
                                       (int)nrpts_loc, stream);
        fft_gpu_1d(OFFLOAD_FFT_FORWARD, nz, nx_loc * ny, true, false,
                   nx_loc * ny, nz, buffer_dev_1, buffer_dev_2);
        fft_gpu_1d(OFFLOAD_FFT_FORWARD, ny, nx_loc * nz, true, false,
                   nx_loc * nz, ny, buffer_dev_2, buffer_dev_1);
        if (nrpts_rr > 0) {
          fft_gpu_launch_yz_to_x_pack(buffer_dev_1, buffer_dev_2, d_yzp,
                                      d_yzp + yzp_ints, ny, nz, nx_loc, nm, np,
                                      stream);
        }
      }
      fft_nccl_alltoallv_z(buffer_dev_2, f_scount, f_sdispl, buffer_dev_1,
                           f_rcount, f_rdispl, np, fcomm, stream);
      if (nx_glob > 0 && ngpts > 0) {
        fft_gpu_1d(OFFLOAD_FFT_FORWARD, nx_glob, mmax, true, false, mmax,
                   nx_glob, buffer_dev_1, buffer_dev_2);
        fft_gpu_launch_gather(buffer_dev_1, buffer_dev_2, scale_fwd, ngpts,
                              d_gmap, stream);
        fft_gpu_launch_acc_ig(buffer_dev_1, d_acc_g, d_gvec, idir, ngpts,
                              stream);
      }
    }
  }
  if (do_prof) {
    offloadStreamSynchronize(stream);
    t4 = omp_get_wtime();
  }

  // Stage E1: Forward FFT(d_vrho) + d_acc_g -> D2H (600 Ry coarse if
  // use_coarse!)
  if (nrpts_loc > 0) {
    fft_gpu_launch_real_to_complex(d_vrho, buffer_dev_1, (int)nrpts_loc,
                                   stream);
    fft_gpu_1d(OFFLOAD_FFT_FORWARD, nz, nx_loc * ny, true, false, nx_loc * ny,
               nz, buffer_dev_1, buffer_dev_2);
    fft_gpu_1d(OFFLOAD_FFT_FORWARD, ny, nx_loc * nz, true, false, nx_loc * nz,
               ny, buffer_dev_2, buffer_dev_1);
    if (nrpts_rr > 0) {
      fft_gpu_launch_yz_to_x_pack(buffer_dev_1, buffer_dev_2, d_yzp,
                                  d_yzp + yzp_ints, ny, nz, nx_loc, nm, np,
                                  stream);
    }
  }
  fft_nccl_alltoallv_z(buffer_dev_2, f_scount, f_sdispl, buffer_dev_1, f_rcount,
                       f_rdispl, np, fcomm, stream);
  if (nx_glob > 0 && ngpts > 0) {
    fft_gpu_1d(OFFLOAD_FFT_FORWARD, nx_glob, mmax, true, false, mmax, nx_glob,
               buffer_dev_1, buffer_dev_2);
    fft_gpu_launch_gather(buffer_dev_1, buffer_dev_2, scale_fwd, ngpts, d_gmap,
                          stream);
    if (has_grad) {
      fft_gpu_launch_add_complex_inplace(buffer_dev_1, d_acc_g, ngpts, stream);
    }
    if (use_coarse) {
      fft_gpu_launch_gidx_gather(buffer_dev_2, buffer_dev_1, d_gidx, ng_coarse,
                                 stream);
      fft_d2h_fast(vxc_rho_g_out, buffer_dev_2,
                   2 * sizeof(double) * (size_t)ng_coarse, stream);
    } else {
      fft_d2h_fast(vxc_rho_g_out, buffer_dev_1,
                   2 * sizeof(double) * (size_t)ngpts, stream);
    }
  }
  if (do_prof) {
    offloadStreamSynchronize(stream);
    t5 = omp_get_wtime();
  }

  // Stage E2: If has_tau, Forward FFT(d_vtau) -> D2H (600 Ry coarse if
  // use_coarse!)
  if (has_tau) {
    if (nrpts_loc > 0) {
      fft_gpu_launch_real_to_complex(d_vtau, buffer_dev_1, (int)nrpts_loc,
                                     stream);
      fft_gpu_1d(OFFLOAD_FFT_FORWARD, nz, nx_loc * ny, true, false, nx_loc * ny,
                 nz, buffer_dev_1, buffer_dev_2);
      fft_gpu_1d(OFFLOAD_FFT_FORWARD, ny, nx_loc * nz, true, false, nx_loc * nz,
                 ny, buffer_dev_2, buffer_dev_1);
      if (nrpts_rr > 0) {
        fft_gpu_launch_yz_to_x_pack(buffer_dev_1, buffer_dev_2, d_yzp,
                                    d_yzp + yzp_ints, ny, nz, nx_loc, nm, np,
                                    stream);
      }
    }
    fft_nccl_alltoallv_z(buffer_dev_2, f_scount, f_sdispl, buffer_dev_1,
                         f_rcount, f_rdispl, np, fcomm, stream);
    if (nx_glob > 0 && ngpts > 0) {
      fft_gpu_1d(OFFLOAD_FFT_FORWARD, nx_glob, mmax, true, false, mmax, nx_glob,
                 buffer_dev_1, buffer_dev_2);
      fft_gpu_launch_gather(buffer_dev_1, buffer_dev_2, scale_fwd, ngpts,
                            d_gmap, stream);
      if (use_coarse) {
        fft_gpu_launch_gidx_gather(buffer_dev_2, buffer_dev_1, d_gidx,
                                   ng_coarse, stream);
        fft_d2h_fast(vxc_tau_g_out, buffer_dev_2,
                     2 * sizeof(double) * (size_t)ng_coarse, stream);
      } else {
        fft_d2h_fast(vxc_tau_g_out, buffer_dev_1,
                     2 * sizeof(double) * (size_t)ngpts, stream);
      }
    }
  }

  // Stage E3: 8-byte scalar exc_local + optional 48-byte virial6 D2H
  if (nrpts_loc > 0) {
    offloadMemcpyAsyncDtoH(exc_local_out, d_exc_sum, sizeof(double), stream);
    if (compute_virial && has_grad && virial6_out != NULL) {
      offloadMemcpyAsyncDtoH(virial6_out, d_vir6, 6 * sizeof(double), stream);
    }
  }
  offloadStreamSynchronize(stream);
  if (do_prof) {
    t6 = omp_get_wtime();
    int rank = 0;
    MPI_Comm_rank(MPI_Comm_f2c(fcomm), &rank);
    if (rank == 0) {
      fprintf(stderr,
              "[GPU_XC_PROF #%d] coarse=%d ng_c=%d ng_f=%d | "
              "A1_rho+grad=%.0fms A2_tau=%.0fms C_libxc=%.0fms D_div=%.0fms "
              "E1_vrho=%.0fms E2_vtau=%.0fms TOTAL=%.0fms\n",
              prof_cnt++, use_coarse, ng_coarse, ngpts, (t1 - t0) * 1e3,
              (t2 - t1) * 1e3, (t3 - t2) * 1e3, (t4 - t3) * 1e3,
              (t5 - t4) * 1e3, (t6 - t5) * 1e3, (t6 - t0) * 1e3);
    }
  }
}

typedef struct {
  int func_id;
  int fam;
  double eps_rho;
  double eps_tau;
  xc_func_type func;
} xc_gpu_uks_func_cache_entry_t;

static xc_gpu_uks_func_cache_entry_t
    xc_gpu_uks_func_cache[XC_GPU_FUNC_CACHE_MAX];
static int xc_gpu_uks_func_cache_n = 0;

static xc_func_type *xc_gpu_get_cached_func_uks(const int func_id,
                                                const int fam,
                                                const double eps_rho,
                                                const double eps_tau) {
  for (int i = 0; i < xc_gpu_uks_func_cache_n; i++) {
    if (xc_gpu_uks_func_cache[i].func_id == func_id &&
        xc_gpu_uks_func_cache[i].eps_rho == eps_rho &&
        (fam < 2 || xc_gpu_uks_func_cache[i].eps_tau == eps_tau)) {
      return &xc_gpu_uks_func_cache[i].func;
    }
  }
  int slot = xc_gpu_uks_func_cache_n;
  if (slot >= XC_GPU_FUNC_CACHE_MAX) {
    slot = 0;
    xc_func_end(&xc_gpu_uks_func_cache[slot].func);
  } else {
    xc_gpu_uks_func_cache_n++;
  }
  xc_gpu_uks_func_cache[slot].func_id = func_id;
  xc_gpu_uks_func_cache[slot].fam = fam;
  xc_gpu_uks_func_cache[slot].eps_rho = eps_rho;
  xc_gpu_uks_func_cache[slot].eps_tau = eps_tau;
  int rc = xc_func_init_flags(&xc_gpu_uks_func_cache[slot].func, func_id,
                              XC_POLARIZED, XC_FLAGS_ON_DEVICE);
  if (rc != 0) {
    fprintf(stderr,
            "[CP2K GPU XC UKS] xc_func_init_flags failed for id=%d rc=%d\n",
            func_id, rc);
    return NULL;
  }
  xc_func_set_dens_threshold(&xc_gpu_uks_func_cache[slot].func, eps_rho);
  if (fam == 2) {
    xc_func_set_tau_threshold(&xc_gpu_uks_func_cache[slot].func, eps_tau);
  }
  return &xc_gpu_uks_func_cache[slot].func;
}

void fft_gpu_xc_mgga_fused_uks_gspace_200_c(
    const double *rhoa_g, const double *rhob_g, const double *taua_g,
    const double *taub_g, double *vxc_rhoa_g_out, double *vxc_rhob_g_out,
    double *vxc_taua_g_out, double *vxc_taub_g_out, double *exc_local_out,
    const int compute_virial, double *virial6_out, const int ng_coarse,
    const int *gidx, const int nfuncs, const int *func_ids,
    const int *func_fams, const double *func_scales, const int has_grad,
    const int has_tau, const double rho_cutoff, const double drho_cutoff,
    const double tau_cutoff, const double scale_fwd, const int *npts_loc,
    const int *npts_glob, const int nm, const int mmax, const int np,
    const int ngpts, const int nmaps, const int *ghatmap, const double *g_vec,
    const int *yzp, const int *nray, const int *f_scount, const int *f_sdispl,
    const int *f_rcount, const int *f_rdispl, const int *b_scount,
    const int *b_sdispl, const int *b_rcount, const int *b_rdispl,
    const int fcomm) {
  const int nx_loc = npts_loc[0];
  const int ny = npts_loc[1];
  const int nz = npts_loc[2];
  const int nx_glob = npts_glob[0];
  const size_t nrpts_loc = (size_t)nx_loc * (size_t)ny * (size_t)nz;
  const size_t nrpts_rr = (size_t)nm * (size_t)nx_loc * (size_t)np;
  const size_t nrpts_s = (size_t)mmax * (size_t)nx_glob;
  size_t max_elems = nrpts_loc;
  if (nrpts_rr > max_elems)
    max_elems = nrpts_rr;
  if (nrpts_s > max_elems)
    max_elems = nrpts_s;

  *exc_local_out = 0.0;
  if (compute_virial && virial6_out != NULL) {
    for (int k = 0; k < 6; k++)
      virial6_out[k] = 0.0;
  }
  if (max_elems == 0)
    return;

  offload_activate_chosen_device();
  const size_t buf_bytes = 2 * sizeof(double) * max_elems;
  const size_t map_bytes =
      (ngpts > 0) ? (sizeof(int) * (size_t)nmaps * (size_t)ngpts) : sizeof(int);
  const size_t yzp_ints = 2 * (size_t)nm * (size_t)np;
  ensure_memory_sizes(buf_bytes, map_bytes);

  // Main pool: IN-PLACE! rho/vrho(2) + drho/F(6) + tau/vtau(2) = ONLY 10 arrays
  // (4.2 GB at 52.5M pts!)
  const int n_arrays = 2 + (has_grad ? 6 : 0) + (has_tau ? 2 : 0);
  const size_t main_bytes =
      (nrpts_loc > 0) ? ((size_t)n_arrays * sizeof(double) * nrpts_loc)
                      : sizeof(double);
  // Chunk pool: 2M pts * (19 libxc + 7 chunk accumulators = 26 arrays = 416 MB)
  const size_t chunk_sz = 2097152;
  const size_t chunk_eff =
      (nrpts_loc > 0 && nrpts_loc < chunk_sz) ? nrpts_loc : chunk_sz;
  const size_t chunk_bytes = (26 * chunk_eff + 16) * sizeof(double);
  xc_gpu_ensure_pools(main_bytes, chunk_bytes);

  double *p_cur = xc_gpu_pool_dev;
  double *d_rho[2] = {p_cur, p_cur + nrpts_loc};
  p_cur += 2 * nrpts_loc;
  double *d_drho[2][3] = {{NULL, NULL, NULL}, {NULL, NULL, NULL}};
  if (has_grad) {
    for (int s = 0; s < 2; s++) {
      for (int d = 0; d < 3; d++) {
        d_drho[s][d] = p_cur;
        p_cur += nrpts_loc;
      }
    }
  }
  double *d_tau[2] = {NULL, NULL};
  if (has_tau) {
    d_tau[0] = p_cur;
    p_cur += nrpts_loc;
    d_tau[1] = p_cur;
    p_cur += nrpts_loc;
  }

  double *c_cur = xc_gpu_chunk_dev;
  double *d_c_rho = c_cur;
  c_cur += 2 * chunk_eff;
  double *d_c_sig = c_cur;
  c_cur += 3 * chunk_eff;
  double *d_c_lapl = c_cur;
  c_cur += 2 * chunk_eff;
  double *d_c_taup = c_cur;
  c_cur += 2 * chunk_eff;
  double *d_c_zk = c_cur;
  c_cur += 1 * chunk_eff;
  double *d_c_vrho = c_cur;
  c_cur += 2 * chunk_eff;
  double *d_c_vsig = c_cur;
  c_cur += 3 * chunk_eff;
  double *d_c_vlapl = c_cur;
  c_cur += 2 * chunk_eff;
  double *d_c_vtau = c_cur;
  c_cur += 2 * chunk_eff;
  double *d_c_vrhoa_acc = c_cur;
  c_cur += 1 * chunk_eff;
  double *d_c_vrhob_acc = c_cur;
  c_cur += 1 * chunk_eff;
  double *d_c_vsaa_acc = c_cur;
  c_cur += 1 * chunk_eff;
  double *d_c_vsab_acc = c_cur;
  c_cur += 1 * chunk_eff;
  double *d_c_vsbb_acc = c_cur;
  c_cur += 1 * chunk_eff;
  double *d_c_vtaua_acc = c_cur;
  c_cur += 1 * chunk_eff;
  double *d_c_vtaub_acc = c_cur;
  c_cur += 1 * chunk_eff;
  double *d_exc_sum = c_cur;
  double *d_vir6 = c_cur + 1;

  const int *d_yzp = fft_get_cached_yzp(yzp, nray, yzp_ints, np, stream);
  const int *d_gmap =
      (ngpts > 0)
          ? fft_get_cached_ghatmap(
                ghatmap, sizeof(int) * (size_t)nmaps * (size_t)ngpts, stream)
          : ghatmap_dev;
  const double *d_gvec =
      (ngpts > 0) ? fft_get_cached_gvec(
                        g_vec, 3 * sizeof(double) * (size_t)ngpts, stream)
                  : NULL;
  double *d_acc_g = (ngpts > 0)
                        ? fft_ensure_accum_g(2 * sizeof(double) * (size_t)ngpts)
                        : NULL;
  const int use_coarse = (ng_coarse > 0 && gidx != NULL) ? 1 : 0;
  const int *d_gidx =
      use_coarse
          ? fft_get_cached_gidx(gidx, sizeof(int) * (size_t)ng_coarse, stream)
          : NULL;

  const double *rho_g_in[2] = {rhoa_g, rhob_g};
  const double *tau_g_in[2] = {taua_g, taub_g};
  double *vrho_g_out[2] = {vxc_rhoa_g_out, vxc_rhob_g_out};
  double *vtau_g_out[2] = {vxc_taua_g_out, vxc_taub_g_out};

  // Stage A1: Upload rho_g[0..1] -> d_rho[0..1] + d_drho[0..1][0..2]
  for (int s = 0; s < 2; s++) {
    if (ngpts > 0) {
      if (use_coarse) {
        offloadMemsetAsync(d_acc_g, 0, 2 * sizeof(double) * (size_t)ngpts,
                           stream);
        fft_h2d_fast(buffer_dev_1, rho_g_in[s],
                     2 * sizeof(double) * (size_t)ng_coarse, stream);
        fft_gpu_launch_gidx_scatter(d_acc_g, buffer_dev_1, d_gidx, ng_coarse,
                                    stream);
      } else {
        fft_h2d_fast(d_acc_g, rho_g_in[s], 2 * sizeof(double) * (size_t)ngpts,
                     stream);
      }
    }
    if (nx_glob > 0 && ngpts > 0) {
      offloadMemsetAsync(buffer_dev_2, 0, 2 * sizeof(double) * nrpts_s, stream);
      fft_gpu_launch_scatter(buffer_dev_2, d_acc_g, 1.0, ngpts, nmaps, d_gmap,
                             stream);
      fft_gpu_1d(OFFLOAD_FFT_INVERSE, nx_glob, mmax, false, true, nx_glob, mmax,
                 buffer_dev_2, buffer_dev_1);
    }
    fft_nccl_alltoallv_z(buffer_dev_1, b_scount, b_sdispl, buffer_dev_2,
                         b_rcount, b_rdispl, np, fcomm, stream);
    if (nrpts_loc > 0) {
      offloadMemsetAsync(buffer_dev_1, 0, 2 * sizeof(double) * nrpts_loc,
                         stream);
      if (nrpts_rr > 0) {
        fft_gpu_launch_x_to_yz_unpack(buffer_dev_2, buffer_dev_1, d_yzp,
                                      d_yzp + yzp_ints, ny, nz, nx_loc, nm, np,
                                      stream);
      }
      fft_gpu_1d(OFFLOAD_FFT_INVERSE, ny, nx_loc * nz, false, true, ny,
                 nx_loc * nz, buffer_dev_1, buffer_dev_2);
      fft_gpu_1d(OFFLOAD_FFT_INVERSE, nz, nx_loc * ny, false, true, nz,
                 nx_loc * ny, buffer_dev_2, buffer_dev_1);
      fft_gpu_launch_complex_to_real(buffer_dev_1, d_rho[s], (int)nrpts_loc,
                                     stream);
    }
    if (has_grad) {
      for (int idir = 0; idir < 3; idir++) {
        if (nx_glob > 0 && ngpts > 0) {
          fft_gpu_launch_mul_ig(d_acc_g, buffer_dev_1, d_gvec, idir, ngpts,
                                stream);
          offloadMemsetAsync(buffer_dev_2, 0, 2 * sizeof(double) * nrpts_s,
                             stream);
          fft_gpu_launch_scatter(buffer_dev_2, buffer_dev_1, 1.0, ngpts, nmaps,
                                 d_gmap, stream);
          fft_gpu_1d(OFFLOAD_FFT_INVERSE, nx_glob, mmax, false, true, nx_glob,
                     mmax, buffer_dev_2, buffer_dev_1);
        }
        fft_nccl_alltoallv_z(buffer_dev_1, b_scount, b_sdispl, buffer_dev_2,
                             b_rcount, b_rdispl, np, fcomm, stream);
        if (nrpts_loc > 0) {
          offloadMemsetAsync(buffer_dev_1, 0, 2 * sizeof(double) * nrpts_loc,
                             stream);
          if (nrpts_rr > 0) {
            fft_gpu_launch_x_to_yz_unpack(buffer_dev_2, buffer_dev_1, d_yzp,
                                          d_yzp + yzp_ints, ny, nz, nx_loc, nm,
                                          np, stream);
          }
          fft_gpu_1d(OFFLOAD_FFT_INVERSE, ny, nx_loc * nz, false, true, ny,
                     nx_loc * nz, buffer_dev_1, buffer_dev_2);
          fft_gpu_1d(OFFLOAD_FFT_INVERSE, nz, nx_loc * ny, false, true, nz,
                     nx_loc * ny, buffer_dev_2, buffer_dev_1);
          fft_gpu_launch_complex_to_real(buffer_dev_1, d_drho[s][idir],
                                         (int)nrpts_loc, stream);
        }
      }
    }
  }

  // Stage A2: Upload tau_g[0..1] -> d_tau[0..1]
  if (has_tau) {
    for (int s = 0; s < 2; s++) {
      if (ngpts > 0) {
        if (use_coarse) {
          offloadMemsetAsync(d_acc_g, 0, 2 * sizeof(double) * (size_t)ngpts,
                             stream);
          fft_h2d_fast(buffer_dev_1, tau_g_in[s],
                       2 * sizeof(double) * (size_t)ng_coarse, stream);
          fft_gpu_launch_gidx_scatter(d_acc_g, buffer_dev_1, d_gidx, ng_coarse,
                                      stream);
        } else {
          fft_h2d_fast(d_acc_g, tau_g_in[s], 2 * sizeof(double) * (size_t)ngpts,
                       stream);
        }
      }
      if (nx_glob > 0 && ngpts > 0) {
        offloadMemsetAsync(buffer_dev_2, 0, 2 * sizeof(double) * nrpts_s,
                           stream);
        fft_gpu_launch_scatter(buffer_dev_2, d_acc_g, 1.0, ngpts, nmaps, d_gmap,
                               stream);
        fft_gpu_1d(OFFLOAD_FFT_INVERSE, nx_glob, mmax, false, true, nx_glob,
                   mmax, buffer_dev_2, buffer_dev_1);
      }
      fft_nccl_alltoallv_z(buffer_dev_1, b_scount, b_sdispl, buffer_dev_2,
                           b_rcount, b_rdispl, np, fcomm, stream);
      if (nrpts_loc > 0) {
        offloadMemsetAsync(buffer_dev_1, 0, 2 * sizeof(double) * nrpts_loc,
                           stream);
        if (nrpts_rr > 0) {
          fft_gpu_launch_x_to_yz_unpack(buffer_dev_2, buffer_dev_1, d_yzp,
                                        d_yzp + yzp_ints, ny, nz, nx_loc, nm,
                                        np, stream);
        }
        fft_gpu_1d(OFFLOAD_FFT_INVERSE, ny, nx_loc * nz, false, true, ny,
                   nx_loc * nz, buffer_dev_1, buffer_dev_2);
        fft_gpu_1d(OFFLOAD_FFT_INVERSE, nz, nx_loc * ny, false, true, nz,
                   nx_loc * ny, buffer_dev_2, buffer_dev_1);
        fft_gpu_launch_complex_to_real(buffer_dev_1, d_tau[s], (int)nrpts_loc,
                                       stream);
      }
    }
  }

  // Stage B: Zero scalar accumulators + lapl
  if (nrpts_loc > 0) {
    if (has_tau)
      offloadMemsetAsync(d_c_lapl, 0, 2 * sizeof(double) * chunk_eff, stream);
    offloadMemsetAsync(d_exc_sum, 0, 7 * sizeof(double), stream);
  }
  offloadStreamSynchronize(stream);

  // Stage C+D_scale: IN-PLACE chunked CUDA LibXC + scale_drho + virial (ZERO
  // extra full-grid arrays!)
  if (nrpts_loc > 0) {
    xc_func_type *funcs[XC_GPU_FUNC_CACHE_MAX];
    for (int f = 0; f < nfuncs; f++) {
      funcs[f] = xc_gpu_get_cached_func_uks(func_ids[f], func_fams[f],
                                            rho_cutoff, tau_cutoff);
    }
    for (size_t off = 0; off < nrpts_loc; off += chunk_eff) {
      const size_t nb =
          (off + chunk_eff <= nrpts_loc) ? chunk_eff : (nrpts_loc - off);
      offloadMemsetAsync(d_c_vrhoa_acc, 0, 7 * sizeof(double) * chunk_eff,
                         NULL);
      fft_gpu_launch_xc_prep_chunk_uks(
          d_rho[0] + off, d_rho[1] + off,
          has_grad ? (d_drho[0][0] + off) : NULL,
          has_grad ? (d_drho[0][1] + off) : NULL,
          has_grad ? (d_drho[0][2] + off) : NULL,
          has_grad ? (d_drho[1][0] + off) : NULL,
          has_grad ? (d_drho[1][1] + off) : NULL,
          has_grad ? (d_drho[1][2] + off) : NULL,
          has_tau ? (d_tau[0] + off) : NULL, has_tau ? (d_tau[1] + off) : NULL,
          d_c_rho, d_c_sig, d_c_taup, has_grad, has_tau, rho_cutoff, tau_cutoff,
          (int)nb, NULL);

      for (int f = 0; f < nfuncs; f++) {
        const int fam = func_fams[f];
        if (fam == 2) {
          xc_mgga_exc_vxc(funcs[f], nb, d_c_rho, d_c_sig, d_c_lapl, d_c_taup,
                          d_c_zk, d_c_vrho, d_c_vsig, d_c_vlapl, d_c_vtau);
        } else if (fam == 1) {
          xc_gga_exc_vxc(funcs[f], nb, d_c_rho, d_c_sig, d_c_zk, d_c_vrho,
                         d_c_vsig);
        } else {
          xc_lda_exc_vxc(funcs[f], nb, d_c_rho, d_c_zk, d_c_vrho);
        }
        fft_gpu_launch_xc_accum_chunk_uks(
            d_rho[0] + off, d_rho[1] + off, d_c_rho, d_c_sig,
            has_tau ? (d_tau[0] + off) : NULL,
            has_tau ? (d_tau[1] + off) : NULL, d_c_zk, d_c_vrho, d_c_vsig,
            d_c_vtau, d_c_vrhoa_acc, d_c_vrhob_acc, d_c_vsaa_acc, d_c_vsab_acc,
            d_c_vsbb_acc, d_c_vtaua_acc, d_c_vtaub_acc, d_exc_sum, fam,
            func_scales[f], rho_cutoff, tau_cutoff, (int)nb, NULL);
      }

      if (has_grad) {
        fft_gpu_launch_xc_scale_drho_uks(
            d_drho[0][0] + off, d_drho[0][1] + off, d_drho[0][2] + off,
            d_drho[1][0] + off, d_drho[1][1] + off, d_drho[1][2] + off,
            d_c_vsaa_acc, d_c_vsab_acc, d_c_vsbb_acc, drho_cutoff,
            compute_virial ? d_vir6 : NULL, (int)nb, NULL);
      }
      // Overwrite d_rho[0..1]+off with vrho[0..1], d_tau[0..1]+off with
      // vtau[0..1]
      offloadMemcpyAsyncDtoD(d_rho[0] + off, d_c_vrhoa_acc, sizeof(double) * nb,
                             NULL);
      offloadMemcpyAsyncDtoD(d_rho[1] + off, d_c_vrhob_acc, sizeof(double) * nb,
                             NULL);
      if (has_tau) {
        offloadMemcpyAsyncDtoD(d_tau[0] + off, d_c_vtaua_acc,
                               sizeof(double) * nb, NULL);
        offloadMemcpyAsyncDtoD(d_tau[1] + off, d_c_vtaub_acc,
                               sizeof(double) * nb, NULL);
      }
    }
    offloadStreamSynchronize(NULL);
  }

  // Stage D+E1: Per spin: G-space divergence + FFT(d_rho[s] == vrho[s]) -> D2H
  for (int s = 0; s < 2; s++) {
    if (ngpts > 0) {
      offloadMemsetAsync(d_acc_g, 0, 2 * sizeof(double) * (size_t)ngpts,
                         stream);
    }
    if (has_grad) {
      for (int idir = 0; idir < 3; idir++) {
        if (nrpts_loc > 0) {
          fft_gpu_launch_real_to_complex(d_drho[s][idir], buffer_dev_1,
                                         (int)nrpts_loc, stream);
          fft_gpu_1d(OFFLOAD_FFT_FORWARD, nz, nx_loc * ny, true, false,
                     nx_loc * ny, nz, buffer_dev_1, buffer_dev_2);
          fft_gpu_1d(OFFLOAD_FFT_FORWARD, ny, nx_loc * nz, true, false,
                     nx_loc * nz, ny, buffer_dev_2, buffer_dev_1);
          if (nrpts_rr > 0) {
            fft_gpu_launch_yz_to_x_pack(buffer_dev_1, buffer_dev_2, d_yzp,
                                        d_yzp + yzp_ints, ny, nz, nx_loc, nm,
                                        np, stream);
          }
        }
        fft_nccl_alltoallv_z(buffer_dev_2, f_scount, f_sdispl, buffer_dev_1,
                             f_rcount, f_rdispl, np, fcomm, stream);
        if (nx_glob > 0 && ngpts > 0) {
          fft_gpu_1d(OFFLOAD_FFT_FORWARD, nx_glob, mmax, true, false, mmax,
                     nx_glob, buffer_dev_1, buffer_dev_2);
          fft_gpu_launch_gather(buffer_dev_1, buffer_dev_2, scale_fwd, ngpts,
                                d_gmap, stream);
          fft_gpu_launch_acc_ig(buffer_dev_1, d_acc_g, d_gvec, idir, ngpts,
                                stream);
        }
      }
    }

    if (nrpts_loc > 0) {
      fft_gpu_launch_real_to_complex(d_rho[s], buffer_dev_1, (int)nrpts_loc,
                                     stream);
      fft_gpu_1d(OFFLOAD_FFT_FORWARD, nz, nx_loc * ny, true, false, nx_loc * ny,
                 nz, buffer_dev_1, buffer_dev_2);
      fft_gpu_1d(OFFLOAD_FFT_FORWARD, ny, nx_loc * nz, true, false, nx_loc * nz,
                 ny, buffer_dev_2, buffer_dev_1);
      if (nrpts_rr > 0) {
        fft_gpu_launch_yz_to_x_pack(buffer_dev_1, buffer_dev_2, d_yzp,
                                    d_yzp + yzp_ints, ny, nz, nx_loc, nm, np,
                                    stream);
      }
    }
    fft_nccl_alltoallv_z(buffer_dev_2, f_scount, f_sdispl, buffer_dev_1,
                         f_rcount, f_rdispl, np, fcomm, stream);
    if (nx_glob > 0 && ngpts > 0) {
      fft_gpu_1d(OFFLOAD_FFT_FORWARD, nx_glob, mmax, true, false, mmax, nx_glob,
                 buffer_dev_1, buffer_dev_2);
      fft_gpu_launch_gather(buffer_dev_1, buffer_dev_2, scale_fwd, ngpts,
                            d_gmap, stream);
      if (has_grad) {
        fft_gpu_launch_add_complex_inplace(buffer_dev_1, d_acc_g, ngpts,
                                           stream);
      }
      if (use_coarse) {
        fft_gpu_launch_gidx_gather(buffer_dev_2, buffer_dev_1, d_gidx,
                                   ng_coarse, stream);
        fft_d2h_fast(vrho_g_out[s], buffer_dev_2,
                     2 * sizeof(double) * (size_t)ng_coarse, stream);
      } else {
        fft_d2h_fast(vrho_g_out[s], buffer_dev_1,
                     2 * sizeof(double) * (size_t)ngpts, stream);
      }
    }
  }

  // Stage E2: If has_tau, per spin: FFT(d_tau[s] == vtau[s]) -> D2H
  if (has_tau) {
    for (int s = 0; s < 2; s++) {
      if (nrpts_loc > 0) {
        fft_gpu_launch_real_to_complex(d_tau[s], buffer_dev_1, (int)nrpts_loc,
                                       stream);
        fft_gpu_1d(OFFLOAD_FFT_FORWARD, nz, nx_loc * ny, true, false,
                   nx_loc * ny, nz, buffer_dev_1, buffer_dev_2);
        fft_gpu_1d(OFFLOAD_FFT_FORWARD, ny, nx_loc * nz, true, false,
                   nx_loc * nz, ny, buffer_dev_2, buffer_dev_1);
        if (nrpts_rr > 0) {
          fft_gpu_launch_yz_to_x_pack(buffer_dev_1, buffer_dev_2, d_yzp,
                                      d_yzp + yzp_ints, ny, nz, nx_loc, nm, np,
                                      stream);
        }
      }
      fft_nccl_alltoallv_z(buffer_dev_2, f_scount, f_sdispl, buffer_dev_1,
                           f_rcount, f_rdispl, np, fcomm, stream);
      if (nx_glob > 0 && ngpts > 0) {
        fft_gpu_1d(OFFLOAD_FFT_FORWARD, nx_glob, mmax, true, false, mmax,
                   nx_glob, buffer_dev_1, buffer_dev_2);
        fft_gpu_launch_gather(buffer_dev_1, buffer_dev_2, scale_fwd, ngpts,
                              d_gmap, stream);
        if (use_coarse) {
          fft_gpu_launch_gidx_gather(buffer_dev_2, buffer_dev_1, d_gidx,
                                     ng_coarse, stream);
          fft_d2h_fast(vtau_g_out[s], buffer_dev_2,
                       2 * sizeof(double) * (size_t)ng_coarse, stream);
        } else {
          fft_d2h_fast(vtau_g_out[s], buffer_dev_1,
                       2 * sizeof(double) * (size_t)ngpts, stream);
        }
      }
    }
  }

  // Stage E3: 8-byte exc_local + 48-byte virial6 D2H
  if (nrpts_loc > 0) {
    offloadMemcpyAsyncDtoH(exc_local_out, d_exc_sum, sizeof(double), stream);
    if (compute_virial && has_grad && virial6_out != NULL) {
      offloadMemcpyAsyncDtoH(virial6_out, d_vir6, 6 * sizeof(double), stream);
    }
  }
  offloadStreamSynchronize(stream);
}

#endif // __LIBXC
#endif

// EOF
