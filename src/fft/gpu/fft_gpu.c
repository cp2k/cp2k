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
#endif

#include "../../base/cp_assert.h"
#include <omp.h>
#include <stdbool.h>
#include <stddef.h>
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
  int *dev_map;
  int map_grid_id;
  size_t valid_map_entries;
  size_t buffer_size, map_size;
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
  data->map_grid_id = -1;
  data->valid_map_entries = 0;
  offloadMalloc((void **)&data->dev_buffer_1, data->buffer_size);
  offloadMalloc((void **)&data->dev_buffer_2, data->buffer_size);
  offloadMalloc((void **)&data->dev_map, data->map_size);
  offloadStreamCreate(&data->dev_stream);
  data->initialized = true;
}

// The index map is immutable for a grid's lifetime. Gather needs only the
// first column; a subsequent half-space scatter may need the second as well.
static void upload_grid_map(const int *map, const int grid_id,
                            const size_t bytes) {
  gpu_thread_data *data = &gpu_data[GPU_THREAD_ID];
  if (grid_id <= 0 || data->map_grid_id != grid_id) {
    data->map_grid_id = grid_id;
    data->valid_map_entries = 0;
  }
  const size_t start = data->valid_map_entries;
  const size_t count = bytes / sizeof(int);
  if (count > start) {
    offloadMemcpyAsyncHtoD(data->dev_map + start, map + start,
                           (count - start) * sizeof(int), stream);
    data->valid_map_entries = count;
  }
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
    gpu_data[GPU_THREAD_ID].valid_map_entries = 0;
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

#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
/*******************************************************************************
 * \brief Evaluate three derivatives using one resident full or packed spectrum.
 ******************************************************************************/
void fft_gpu_pw_derivatives(const double *zin, double *const fields[3],
                            const int *map, int grid_id, const int *npts,
                            const double *reciprocal, bool divergence) {
  const int nx = npts[0], ny = npts[1], nz = npts[2];
  const int nr = nx * ny * nz;
  const size_t nc = (nx / 2 + 1) * ny * nz;
  const size_t bytes = sizeof(double) * nr;
  offload_activate_chosen_device();
  // The packed transform and the real field share one scratch allocation.
  // Keep the other buffer intact across all three out-of-place transforms.
  ensure_memory_sizes(bytes + 2 * nc * sizeof(double),
                      divergence ? 0 : sizeof(int) * nr);
  double *const real = buffer_dev_1 + 2 * nc;
  if (!divergence) {
    offloadMemcpyAsyncHtoD(buffer_dev_1, zin, 2 * bytes, stream);
    upload_grid_map(map, grid_id, sizeof(int) * nr);
    fft_gpu_launch_scatter(buffer_dev_2, buffer_dev_1, 1.0, nr, 1, ghatmap_dev,
                           stream);
  }
  for (int d = 0; d < 3; d++) {
    if (divergence) {
      offloadMemcpyAsyncHtoD(real, fields[d], bytes, stream);
      fft_gpu_r2c_3d(OFFLOAD_FFT_FORWARD, nz, ny, nx, 1, false, false, real,
                     buffer_dev_1);
      fft_gpu_launch_derivative(buffer_dev_2, buffer_dev_1, npts, reciprocal, d,
                                true, stream);
    } else {
      fft_gpu_launch_derivative(buffer_dev_1, buffer_dev_2, npts, reciprocal, d,
                                false, stream);
      fft_gpu_r2c_3d(OFFLOAD_FFT_INVERSE, nz, ny, nx, 1, false, false,
                     buffer_dev_1, real);
      offloadMemcpyAsyncDtoH(fields[d], real, bytes, stream);
    }
  }
  if (divergence) {
    fft_gpu_r2c_3d(OFFLOAD_FFT_INVERSE, nz, ny, nx, 1, false, false,
                   buffer_dev_2, real);
    offloadMemcpyAsyncDtoH(fields[0], real, bytes, stream);
  }
  offloadStreamSynchronize(stream);
}
#endif

/*******************************************************************************
 * \brief   Performs a (double precision complex) FFT, followed by a (double
 *          precision complex) gather, on the GPU.
 * \param din Input data buffer.
 * \param zout Output complex data.
 * \param ghatmap Index map for reciprocal-space points.
 * \param grid_id Identifier of the grid owning the index map.
 * \param npts Transform grid dimensions.
 * \param ngpts Number of grid points.
 * \param nmaps Number of index maps.
 * \param scale Scaling factor.
 * \author  Andreas Gloess, Ole Schuett
 ******************************************************************************/
void fft_gpu_cfffg(const double *din, double *zout, const int *ghatmap,
                   const int grid_id, const int *npts, const int ngpts,
                   const int nmaps, const double scale) {
  // Check inputs.
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
  const int nrpts = npts[0] * npts[1] * npts[2];
  cp_assert(ngpts <= nrpts);
  if (nrpts == 0 || ngpts == 0) {
    return; // Nothing to do.
  }

  // Allocate device memory.
  offload_activate_chosen_device();
  const int nspectrum =
      nmaps == 2 ? (npts[0] / 2 + 1) * npts[1] * npts[2] : nrpts;
  const size_t buffer_size = 2 * sizeof(double) * nspectrum;
  const size_t map_size = sizeof(int) * nmaps * ngpts;
  cp_assert(ngpts <= nspectrum);
  ensure_memory_sizes(buffer_size, map_size);
  offloadMemcpyAsyncHtoD(buffer_dev_1, din, sizeof(double) * nrpts, stream);
  upload_grid_map(ghatmap, grid_id, map_size);
  fft_gpu_r2c_3d(OFFLOAD_FFT_FORWARD, npts[2], npts[1], npts[0], 1, false,
                 false, buffer_dev_1, buffer_dev_2);
  if (nmaps == 2) {
    fft_gpu_launch_half_gather(buffer_dev_1, buffer_dev_2, scale, ngpts,
                               ghatmap_dev, npts[0], stream);
  } else {
    fft_gpu_launch_full_gather(buffer_dev_1, buffer_dev_2, scale, ngpts,
                               ghatmap_dev, npts, stream);
  }

  // Download COMPLEX results to host.
  offloadMemcpyAsyncDtoH(zout, buffer_dev_1, 2 * sizeof(double) * ngpts,
                         stream);
  offloadStreamSynchronize(stream);
#else
  (void)din;
  (void)zout;
  (void)ghatmap;
  (void)grid_id;
  (void)nmaps;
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
 * \param grid_id Identifier of the grid owning the index map.
 * \param npts Transform grid dimensions.
 * \param ngpts Number of grid points.
 * \param nmaps Number of index maps.
 * \param scale Scaling factor.
 * \author  Andreas Gloess, Ole Schuett
 ******************************************************************************/
void fft_gpu_sfffc(const double *zin, double *dout, const int *ghatmap,
                   const int grid_id, const int *npts, const int ngpts,
                   const int nmaps, const double scale) {
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
  // Check inputs.
  const int nrpts = npts[0] * npts[1] * npts[2];
  cp_assert(ngpts <= nrpts);
  if (nrpts == 0 || ngpts == 0) {
    return; // Nothing to do.
  }

  // Allocate device memory.
  offload_activate_chosen_device();
  const int nspectrum =
      nmaps == 2 ? (npts[0] / 2 + 1) * npts[1] * npts[2] : nrpts;
  const size_t buffer_size = 2 * sizeof(double) * nspectrum;
  const size_t map_size = sizeof(int) * nmaps * ngpts;
  cp_assert(ngpts <= nspectrum);
  ensure_memory_sizes(buffer_size, map_size);

  // Upload COMPLEX inputs to device.
  offloadMemcpyAsyncHtoD(buffer_dev_1, zin, 2 * sizeof(double) * ngpts, stream);

  // Upload map and run scatter on the device.
  upload_grid_map(ghatmap, grid_id, map_size);
  offloadMemsetAsync(buffer_dev_2, 0, buffer_size, stream);
  double *out = buffer_dev_1;
  if (nmaps == 2) {
    fft_gpu_launch_half_scatter(buffer_dev_2, buffer_dev_1, scale, ngpts,
                                ghatmap_dev, npts[0], stream);
    fft_gpu_r2c_3d(OFFLOAD_FFT_INVERSE, npts[2], npts[1], npts[0], 1, false,
                   false, buffer_dev_2, buffer_dev_1);
  } else {
    fft_gpu_launch_scatter(buffer_dev_2, buffer_dev_1, scale, ngpts, nmaps,
                           ghatmap_dev, stream);
    // Taking the real part of an inverse complex FFT amounts to retaining
    // just the Hermitian part of its input. Reuse the consumed PW buffer.
    fft_gpu_launch_project(buffer_dev_1, buffer_dev_2, npts, stream);
    fft_gpu_r2c_3d(OFFLOAD_FFT_INVERSE, npts[2], npts[1], npts[0], 1, false,
                   false, buffer_dev_1, buffer_dev_2);
    out = buffer_dev_2;
  }
  offloadMemcpyAsyncDtoH(dout, out, sizeof(double) * nrpts, stream);
  offloadStreamSynchronize(stream);
#else
  (void)zin;
  (void)dout;
  (void)ghatmap;
  (void)grid_id;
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
 * \param grid_id Identifier of the grid owning the index map.
 * \param npts Transform grid dimensions.
 * \param mmax Maximum Miller index.
 * \param ngpts Number of grid points.
 * \param scale Scaling factor.
 * \author  Andreas Gloess, Ole Schuett
 ******************************************************************************/
void fft_gpu_fg(const double *zin, double *zout, const int *ghatmap,
                const int grid_id, const int *npts, const int mmax,
                const int ngpts, const double scale) {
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
  upload_grid_map(ghatmap, grid_id, map_size);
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
  (void)grid_id;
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
 * \param grid_id Identifier of the grid owning the index map.
 * \param npts Transform grid dimensions.
 * \param mmax Maximum Miller index.
 * \param ngpts Number of grid points.
 * \param nmaps Number of index maps.
 * \param scale Scaling factor.
 * \author  Andreas Gloess, Ole Schuett
 ******************************************************************************/
void fft_gpu_sf(const double *zin, double *zout, const int *ghatmap,
                const int grid_id, const int *npts, const int mmax,
                const int ngpts, const int nmaps, const double scale) {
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
  upload_grid_map(ghatmap, grid_id, map_size);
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
  (void)grid_id;
  (void)npts;
  (void)mmax;
  (void)ngpts;
  (void)nmaps;
  (void)scale;
#endif
}

// EOF
