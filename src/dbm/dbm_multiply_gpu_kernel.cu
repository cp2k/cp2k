/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2027 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: BSD-3-Clause                                     */
/*----------------------------------------------------------------------------*/

#include "../offload/offload_runtime.h"
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_DBM)

#include "dbm_multiply_gpu_kernel.h"

#if defined(_OMP_H)
#error "OpenMP should not be used in .cu files to accommodate HIP."
#endif

// Hardware FP64 Tensor Core mma.sync.aligned.m8n8k4 is supported on NVIDIA
// datacenter architectures: sm_80 (A100), sm_90 (H100), and sm_100-sm_119
// (Blackwell datacenter). Consumer/workstation GPUs (sm_86/sm_87/sm_89/sm_120),
// Volta/Turing (sm_70/sm_75), and AMD HIP use the portable register-tiled path.
#if defined(__CUDA_ARCH__) &&                                                  \
    (__CUDA_ARCH__ == 800 || __CUDA_ARCH__ == 900 ||                           \
     (__CUDA_ARCH__ >= 1000 && __CUDA_ARCH__ < 1200))
#define DBM_GPU_HAS_FP64_MMA 1
#else
#define DBM_GPU_HAS_FP64_MMA 0
#endif

/*******************************************************************************
 * \brief Atomic add for doubles that also works prior to compute capability 6.
 * \author Ole Schuett
 ******************************************************************************/
__device__ static void atomicAddDouble(double *address, double val) {
  if (val == 0.0)
    return;

#if defined(__HIP_PLATFORM_AMD__) ||                                           \
    (defined(__CUDA_ARCH__) && (__CUDA_ARCH__ >= 600))
  atomicAdd(address, val); // part of gpu library
#else
  // https://docs.nvidia.com/gpu/gpu-c-programming-guide/index.html#atomic-functions
  unsigned long long int *address_as_ull = (unsigned long long int *)address;
  unsigned long long int old = *address_as_ull, assumed;

  do {
    assumed = old;
    old = atomicCAS(address_as_ull, assumed,
                    __double_as_longlong(val + __longlong_as_double(assumed)));

    // Uses integer comparison to avoid hang in case of NaN (since NaN != NaN)
  } while (assumed != old);

#endif
}

/*******************************************************************************
 * \brief Inline 16-thread register-only 2x2 micro-kernel for m <= 8, n <= 8.
 *        Zero shared memory, zero block synchronizations.
 ******************************************************************************/
__device__ static inline void
process_small_8x8_lane16(const int lane, const int m, const int n, const int k,
                         const double alpha, const double *__restrict__ blk_a,
                         const double *__restrict__ blk_b,
                         double *__restrict__ blk_c) {
  const int i0 = lane & 3;
  const int j0 = lane >> 2;
  if (i0 >= m || j0 >= n) {
    return;
  }
  const int i1 = i0 + 4;
  const int j1 = j0 + 4;
  const bool has_i1 = (i1 < m);
  const bool has_j1 = (j1 < n);

  double c00 = 0.0, c01 = 0.0, c10 = 0.0, c11 = 0.0;
#pragma unroll 4
  for (int l = 0; l < k; l++) {
    const int a_off = l * m;
    const int b_off = l * n;
    const double a0 = blk_a[a_off + i0];
    const double a1 = has_i1 ? blk_a[a_off + i1] : 0.0;
    const double b0 = blk_b[b_off + j0];
    const double b1 = has_j1 ? blk_b[b_off + j1] : 0.0;
    c00 = fma(a0, b0, c00);
    c01 = fma(a0, b1, c01);
    c10 = fma(a1, b0, c10);
    c11 = fma(a1, b1, c11);
  }

  atomicAddDouble(&blk_c[j0 * m + i0], alpha * c00);
  if (has_j1) {
    atomicAddDouble(&blk_c[j1 * m + i0], alpha * c01);
  }
  if (has_i1) {
    atomicAddDouble(&blk_c[j0 * m + i1], alpha * c10);
    if (has_j1) {
      atomicAddDouble(&blk_c[j1 * m + i1], alpha * c11);
    }
  }
}

/*******************************************************************************
 * \brief Multi-task kernel for tiny blocks (m <= 4, n <= 4, k <= 32).
 *        Packs 16 tasks per 256-thread block (16 threads/task, 1x1 per thread)
 *        with zero shared-memory traffic and zero block synchronizations.
 ******************************************************************************/
__global__ static void
process_batch_small_4x4_kernel(const double alpha, const int ntasks,
                               const dbm_task_t *__restrict__ batch,
                               const double *__restrict__ pack_a_data,
                               const double *__restrict__ pack_b_data,
                               double *__restrict__ shard_c_data) {
  const int local_task = threadIdx.x >> 4;
  const int lane = threadIdx.x & 15;
  const int task_id = blockIdx.x * 16 + local_task;
  if (task_id >= ntasks) {
    return;
  }

  const dbm_task_t task = batch[task_id];
  const int m = task.m;
  const int n = task.n;
  const int k = task.k;

  const int i = lane & 3;
  const int j = lane >> 2;
  if (i >= m || j >= n) {
    return;
  }

  const double *__restrict__ blk_a = &pack_a_data[task.offset_a + i];
  const double *__restrict__ blk_b = &pack_b_data[task.offset_b + j];
  double *__restrict__ blk_c = &shard_c_data[task.offset_c];

  double sum = 0.0;
#pragma unroll 4
  for (int l = 0; l < k; l++) {
    sum = fma(blk_a[l * m], blk_b[l * n], sum);
  }
  atomicAddDouble(&blk_c[j * m + i], alpha * sum);
}

/*******************************************************************************
 * \brief K-split multi-task kernel for tiny blocks with large K (m <= 4,
 *        n <= 4, k > 32). Uses 64 threads per task (4 K-slices x 16 outputs),
 *        4 tasks per 256-thread block, and a single shared-memory reduction.
 ******************************************************************************/
__global__ static void
process_batch_small_4x4_ksplit_kernel(const double alpha, const int ntasks,
                                      const dbm_task_t *__restrict__ batch,
                                      const double *__restrict__ pack_a_data,
                                      const double *__restrict__ pack_b_data,
                                      double *__restrict__ shard_c_data) {
  __shared__ double red[4][4][16];

  const int local_task = threadIdx.x >> 6;    // 0..3
  const int k_slice = (threadIdx.x >> 4) & 3; // 0..3
  const int lane = threadIdx.x & 15;          // 0..15
  const int task_id = blockIdx.x * 4 + local_task;

  const int i = lane & 3;
  const int j = lane >> 2;

  int m = 0, n = 0, offset_c = 0;
  double sum = 0.0;
  if (task_id < ntasks) {
    const dbm_task_t task = batch[task_id];
    m = task.m;
    n = task.n;
    const int k = task.k;
    offset_c = task.offset_c;
    if (i < m && j < n) {
      const double *__restrict__ blk_a = &pack_a_data[task.offset_a + i];
      const double *__restrict__ blk_b = &pack_b_data[task.offset_b + j];
#pragma unroll 4
      for (int l = k_slice; l < k; l += 4) {
        sum = fma(blk_a[l * m], blk_b[l * n], sum);
      }
    }
  }

  red[local_task][k_slice][lane] = sum;
  __syncthreads();

  if (task_id < ntasks && k_slice == 0 && i < m && j < n) {
    const double total = red[local_task][0][lane] + red[local_task][1][lane] +
                         red[local_task][2][lane] + red[local_task][3][lane];
    double *__restrict__ blk_c = &shard_c_data[offset_c];
    atomicAddDouble(&blk_c[j * m + i], alpha * total);
  }
}

/*******************************************************************************
 * \brief Multi-task kernel for small blocks (m <= 8, n <= 8).
 *        Packs 16 tasks per 256-thread block (16 threads/task, 2x2 register
 *        tile per thread) with zero shared-memory traffic and zero syncs.
 ******************************************************************************/
__global__ static void
process_batch_small_8x8_kernel(const double alpha, const int ntasks,
                               const dbm_task_t *__restrict__ batch,
                               const double *__restrict__ pack_a_data,
                               const double *__restrict__ pack_b_data,
                               double *__restrict__ shard_c_data) {
  const int local_task = threadIdx.x >> 4;
  const int lane = threadIdx.x & 15;
  const int task_id = blockIdx.x * 16 + local_task;
  if (task_id >= ntasks) {
    return;
  }

  const dbm_task_t task = batch[task_id];
  process_small_8x8_lane16(lane, task.m, task.n, task.k, alpha,
                           &pack_a_data[task.offset_a],
                           &pack_b_data[task.offset_b],
                           &shard_c_data[task.offset_c]);
}

/*******************************************************************************
 * \brief Register-tiled shared-memory GEMM kernel with 3D grid tiling over
 *        (task, tile_m, tile_n). Portable across CUDA and HIP.
 ******************************************************************************/
template <int BM, int BN, int BK, int TM, int TN>
__global__ static void
process_batch_tiled_kernel(const double alpha,
                           const dbm_task_t *__restrict__ batch,
                           const double *__restrict__ pack_a_data,
                           const double *__restrict__ pack_b_data,
                           double *__restrict__ shard_c_data) {
  constexpr int TX = BM / TM;
  constexpr int TY = BN / TN;
  constexpr int NTHREADS = TX * TY;
  static_assert(TX * TM == BM && TY * TN == BN, "Tile must divide evenly.");
  static_assert(NTHREADS >= 16, "Fast-path requires at least 16 threads.");

  const dbm_task_t task = batch[blockIdx.x];
  const int m = task.m;
  const int n = task.n;
  const int k = task.k;

  // Uniform CTA fast-path for tiny tasks inside heterogeneous batches.
  if (m <= 8 && n <= 8 && k <= 32) {
    if (blockIdx.y == 0 && blockIdx.z == 0 && threadIdx.x < 16) {
      process_small_8x8_lane16(threadIdx.x, m, n, k, alpha,
                               &pack_a_data[task.offset_a],
                               &pack_b_data[task.offset_b],
                               &shard_c_data[task.offset_c]);
    }
    return;
  }

  const int i_tile = blockIdx.y * BM;
  const int j_tile = blockIdx.z * BN;
  if (i_tile >= m || j_tile >= n) {
    return;
  }

  __shared__ double tile_a[BK][BM + 1];
  __shared__ double tile_b[BK][BN + 1];

  const double *__restrict__ blk_a = &pack_a_data[task.offset_a];
  const double *__restrict__ blk_b = &pack_b_data[task.offset_b];
  double *__restrict__ blk_c = &shard_c_data[task.offset_c];

  const int tx = threadIdx.x % TX;
  const int ty = threadIdx.x / TX;

  double acc[TM][TN];
#pragma unroll
  for (int rm = 0; rm < TM; rm++) {
#pragma unroll
    for (int rn = 0; rn < TN; rn++) {
      acc[rm][rn] = 0.0;
    }
  }

  for (int l_tile = 0; l_tile < k; l_tile += BK) {
#pragma unroll
    for (int idx = threadIdx.x; idx < BK * BM; idx += NTHREADS) {
      const int ia = idx % BM;
      const int la = idx / BM;
      const int i = i_tile + ia;
      const int l = l_tile + la;
      tile_a[la][ia] = (i < m && l < k) ? blk_a[l * m + i] : 0.0;
    }

#pragma unroll
    for (int idx = threadIdx.x; idx < BK * BN; idx += NTHREADS) {
      const int jb = idx % BN;
      const int lb = idx / BN;
      const int j = j_tile + jb;
      const int l = l_tile + lb;
      tile_b[lb][jb] = (j < n && l < k) ? blk_b[l * n + j] : 0.0;
    }

    __syncthreads();

    const int k_rem = k - l_tile;
    if (k_rem >= BK) {
#pragma unroll
      for (int z = 0; z < BK; z++) {
        double ra[TM];
        double rb[TN];
#pragma unroll
        for (int rm = 0; rm < TM; rm++) {
          ra[rm] = tile_a[z][tx + rm * TX];
        }
#pragma unroll
        for (int rn = 0; rn < TN; rn++) {
          rb[rn] = tile_b[z][ty + rn * TY];
        }
#pragma unroll
        for (int rm = 0; rm < TM; rm++) {
#pragma unroll
          for (int rn = 0; rn < TN; rn++) {
            acc[rm][rn] = fma(ra[rm], rb[rn], acc[rm][rn]);
          }
        }
      }
    } else {
      for (int z = 0; z < k_rem; z++) {
        double ra[TM];
        double rb[TN];
#pragma unroll
        for (int rm = 0; rm < TM; rm++) {
          ra[rm] = tile_a[z][tx + rm * TX];
        }
#pragma unroll
        for (int rn = 0; rn < TN; rn++) {
          rb[rn] = tile_b[z][ty + rn * TY];
        }
#pragma unroll
        for (int rm = 0; rm < TM; rm++) {
#pragma unroll
          for (int rn = 0; rn < TN; rn++) {
            acc[rm][rn] = fma(ra[rm], rb[rn], acc[rm][rn]);
          }
        }
      }
    }

    __syncthreads();
  }

#pragma unroll
  for (int rn = 0; rn < TN; rn++) {
    const int j = j_tile + ty + rn * TY;
    if (j < n) {
#pragma unroll
      for (int rm = 0; rm < TM; rm++) {
        const int i = i_tile + tx + rm * TX;
        if (i < m) {
          atomicAddDouble(&blk_c[j * m + i], alpha * acc[rm][rn]);
        }
      }
    }
  }
}

#if defined(__OFFLOAD_CUDA)
/*******************************************************************************
 * \brief Warp-per-task FP64 Tensor Core (mma.sync.aligned.m8n8k4) 16x16 kernel
 *        for NVIDIA datacenter DMMA GPUs (sm_80/sm_90/sm_100-sm_119). Packs 4
 *        tasks per 128-thread block using warp-level __syncwarp() only.
 ******************************************************************************/
__global__ static void
process_batch_mma_16x16_kernel(const double alpha, const int ntasks,
                               const dbm_task_t *__restrict__ batch,
                               const double *__restrict__ pack_a_data,
                               const double *__restrict__ pack_b_data,
                               double *__restrict__ shard_c_data) {
#if DBM_GPU_HAS_FP64_MMA
  const int warp_id = threadIdx.x >> 5;
  const int lane = threadIdx.x & 31;
  const int task_id = blockIdx.x * 4 + warp_id;
  if (task_id >= ntasks) {
    return;
  }

  const dbm_task_t task = batch[task_id];
  const int m = task.m;
  const int n = task.n;
  const int k = task.k;

  if (m <= 8 && n <= 8 && k <= 32) {
    if (lane < 16) {
      process_small_8x8_lane16(lane, m, n, k, alpha,
                               &pack_a_data[task.offset_a],
                               &pack_b_data[task.offset_b],
                               &shard_c_data[task.offset_c]);
    }
    return;
  }

  __shared__ double tile_a[4][8][17];
  __shared__ double tile_b[4][8][17];

  const double *__restrict__ blk_a = &pack_a_data[task.offset_a];
  const double *__restrict__ blk_b = &pack_b_data[task.offset_b];
  double *__restrict__ blk_c = &shard_c_data[task.offset_c];

  const int group_id = lane >> 2;
  const int tid_in_group = lane & 3;

  double d0[2][2] = {{0.0, 0.0}, {0.0, 0.0}};
  double d1[2][2] = {{0.0, 0.0}, {0.0, 0.0}};

  for (int l_tile = 0; l_tile < k; l_tile += 8) {
#pragma unroll
    for (int s = 0; s < 4; s++) {
      const int idx = lane + s * 32;
      const int ia = idx & 15;
      const int la = idx >> 4;
      const int l = l_tile + la;
      tile_a[warp_id][la][ia] = (ia < m && l < k) ? blk_a[l * m + ia] : 0.0;
      tile_b[warp_id][la][ia] = (ia < n && l < k) ? blk_b[l * n + ia] : 0.0;
    }

    __syncwarp();

    const int k_rem = k - l_tile;
    const int k_steps = (k_rem >= 8) ? 8 : ((k_rem + 3) & ~3);
#pragma unroll
    for (int ks = 0; ks < 8; ks += 4) {
      if (ks < k_steps) {
        const int lk = ks + tid_in_group;
        const double a0 = tile_a[warp_id][lk][group_id];
        const double a1 = tile_a[warp_id][lk][8 + group_id];
        const double b0 = tile_b[warp_id][lk][group_id];
        const double b1 = tile_b[warp_id][lk][8 + group_id];

        asm volatile("mma.sync.aligned.m8n8k4.row.col.f64.f64.f64.f64 "
                     "{%0, %1}, {%2}, {%3}, {%0, %1};"
                     : "+d"(d0[0][0]), "+d"(d1[0][0])
                     : "d"(a0), "d"(b0));
        asm volatile("mma.sync.aligned.m8n8k4.row.col.f64.f64.f64.f64 "
                     "{%0, %1}, {%2}, {%3}, {%0, %1};"
                     : "+d"(d0[0][1]), "+d"(d1[0][1])
                     : "d"(a0), "d"(b1));
        asm volatile("mma.sync.aligned.m8n8k4.row.col.f64.f64.f64.f64 "
                     "{%0, %1}, {%2}, {%3}, {%0, %1};"
                     : "+d"(d0[1][0]), "+d"(d1[1][0])
                     : "d"(a1), "d"(b0));
        asm volatile("mma.sync.aligned.m8n8k4.row.col.f64.f64.f64.f64 "
                     "{%0, %1}, {%2}, {%3}, {%0, %1};"
                     : "+d"(d0[1][1]), "+d"(d1[1][1])
                     : "d"(a1), "d"(b1));
      }
    }

    __syncwarp();
  }

#pragma unroll
  for (int fm = 0; fm < 2; fm++) {
    const int i = fm * 8 + group_id;
    if (i < m) {
#pragma unroll
      for (int fn = 0; fn < 2; fn++) {
        const int j0 = fn * 8 + tid_in_group * 2;
        const int j1 = j0 + 1;
        if (j0 < n) {
          atomicAddDouble(&blk_c[j0 * m + i], alpha * d0[fm][fn]);
        }
        if (j1 < n) {
          atomicAddDouble(&blk_c[j1 * m + i], alpha * d1[fm][fn]);
        }
      }
    }
  }
#else
  // Portable fallback if compiled without DMMA target (e.g., -arch=sm_70 JIT).
  const int warp_id = threadIdx.x >> 5;
  const int lane = threadIdx.x & 31;
  const int task_id = blockIdx.x * 4 + warp_id;
  if (task_id >= ntasks) {
    return;
  }
  const dbm_task_t task = batch[task_id];
  const int m = task.m, n = task.n, k = task.k;
  const double *__restrict__ blk_a = &pack_a_data[task.offset_a];
  const double *__restrict__ blk_b = &pack_b_data[task.offset_b];
  double *__restrict__ blk_c = &shard_c_data[task.offset_c];
  for (int idx = lane; idx < m * n; idx += 32) {
    const int i = idx % m;
    const int j = idx / m;
    double sum = 0.0;
    for (int l = 0; l < k; l++) {
      sum = fma(blk_a[l * m + i], blk_b[l * n + j], sum);
    }
    atomicAddDouble(&blk_c[j * m + i], alpha * sum);
  }
#endif
}

/*******************************************************************************
 * \brief FP64 Tensor Core (mma.sync.aligned.m8n8k4) 32x32 tiled kernel for
 *        NVIDIA datacenter DMMA GPUs. 4 warps (128 threads), 16x16/warp.
 ******************************************************************************/
__global__ static void
process_batch_mma_32x32_kernel(const double alpha,
                               const dbm_task_t *__restrict__ batch,
                               const double *__restrict__ pack_a_data,
                               const double *__restrict__ pack_b_data,
                               double *__restrict__ shard_c_data) {
#if DBM_GPU_HAS_FP64_MMA
  constexpr int BM = 32;
  constexpr int BN = 32;
  constexpr int BK = 16;
  constexpr int NTHREADS = 128;

  const dbm_task_t task = batch[blockIdx.x];
  const int m = task.m;
  const int n = task.n;
  const int k = task.k;

  // Uniform CTA fast-path for tiny tasks inside heterogeneous batches.
  if (m <= 8 && n <= 8 && k <= 32) {
    if (blockIdx.y == 0 && blockIdx.z == 0 && threadIdx.x < 16) {
      process_small_8x8_lane16(threadIdx.x, m, n, k, alpha,
                               &pack_a_data[task.offset_a],
                               &pack_b_data[task.offset_b],
                               &shard_c_data[task.offset_c]);
    }
    return;
  }

  const int i_tile = blockIdx.y * BM;
  const int j_tile = blockIdx.z * BN;
  if (i_tile >= m || j_tile >= n) {
    return;
  }

  __shared__ double tile_a[BK][BM + 1];
  __shared__ double tile_b[BK][BN + 1];

  const double *__restrict__ blk_a = &pack_a_data[task.offset_a];
  const double *__restrict__ blk_b = &pack_b_data[task.offset_b];
  double *__restrict__ blk_c = &shard_c_data[task.offset_c];

  const int warp_id = threadIdx.x >> 5;
  const int lane = threadIdx.x & 31;
  const int group_id = lane >> 2;
  const int tid_in_group = lane & 3;
  const int warp_m = (warp_id & 1) * 16;
  const int warp_n = (warp_id >> 1) * 16;

  double d0[2][2] = {{0.0, 0.0}, {0.0, 0.0}};
  double d1[2][2] = {{0.0, 0.0}, {0.0, 0.0}};

  for (int l_tile = 0; l_tile < k; l_tile += BK) {
#pragma unroll
    for (int idx = threadIdx.x; idx < BK * BM; idx += NTHREADS) {
      const int ia = idx & 31;
      const int la = idx >> 5;
      const int i = i_tile + ia;
      const int l = l_tile + la;
      tile_a[la][ia] = (i < m && l < k) ? blk_a[l * m + i] : 0.0;
    }

#pragma unroll
    for (int idx = threadIdx.x; idx < BK * BN; idx += NTHREADS) {
      const int jb = idx & 31;
      const int lb = idx >> 5;
      const int j = j_tile + jb;
      const int l = l_tile + lb;
      tile_b[lb][jb] = (j < n && l < k) ? blk_b[l * n + j] : 0.0;
    }

    __syncthreads();

    const int k_rem = k - l_tile;
    const int k_steps = (k_rem >= BK) ? BK : ((k_rem + 3) & ~3);
#pragma unroll
    for (int ks = 0; ks < BK; ks += 4) {
      if (ks < k_steps) {
        const int lk = ks + tid_in_group;
        const double a0 = tile_a[lk][warp_m + group_id];
        const double a1 = tile_a[lk][warp_m + 8 + group_id];
        const double b0 = tile_b[lk][warp_n + group_id];
        const double b1 = tile_b[lk][warp_n + 8 + group_id];

        asm volatile("mma.sync.aligned.m8n8k4.row.col.f64.f64.f64.f64 "
                     "{%0, %1}, {%2}, {%3}, {%0, %1};"
                     : "+d"(d0[0][0]), "+d"(d1[0][0])
                     : "d"(a0), "d"(b0));
        asm volatile("mma.sync.aligned.m8n8k4.row.col.f64.f64.f64.f64 "
                     "{%0, %1}, {%2}, {%3}, {%0, %1};"
                     : "+d"(d0[0][1]), "+d"(d1[0][1])
                     : "d"(a0), "d"(b1));
        asm volatile("mma.sync.aligned.m8n8k4.row.col.f64.f64.f64.f64 "
                     "{%0, %1}, {%2}, {%3}, {%0, %1};"
                     : "+d"(d0[1][0]), "+d"(d1[1][0])
                     : "d"(a1), "d"(b0));
        asm volatile("mma.sync.aligned.m8n8k4.row.col.f64.f64.f64.f64 "
                     "{%0, %1}, {%2}, {%3}, {%0, %1};"
                     : "+d"(d0[1][1]), "+d"(d1[1][1])
                     : "d"(a1), "d"(b1));
      }
    }

    __syncthreads();
  }

#pragma unroll
  for (int fm = 0; fm < 2; fm++) {
    const int i = i_tile + warp_m + fm * 8 + group_id;
    if (i < m) {
#pragma unroll
      for (int fn = 0; fn < 2; fn++) {
        const int j0 = j_tile + warp_n + fn * 8 + tid_in_group * 2;
        const int j1 = j0 + 1;
        if (j0 < n) {
          atomicAddDouble(&blk_c[j0 * m + i], alpha * d0[fm][fn]);
        }
        if (j1 < n) {
          atomicAddDouble(&blk_c[j1 * m + i], alpha * d1[fm][fn]);
        }
      }
    }
  }
#else
  // Portable fallback if compiled without DMMA target.
  constexpr int BM = 32, BN = 32, BK = 16, TM = 2, TN = 4;
  constexpr int TX = BM / TM, TY = BN / TN, NTHREADS = TX * TY;
  const dbm_task_t task = batch[blockIdx.x];
  const int m = task.m, n = task.n, k = task.k;
  const int i_tile = blockIdx.y * BM;
  const int j_tile = blockIdx.z * BN;
  if (i_tile >= m || j_tile >= n) {
    return;
  }
  __shared__ double tile_a[BK][BM + 1];
  __shared__ double tile_b[BK][BN + 1];
  const double *__restrict__ blk_a = &pack_a_data[task.offset_a];
  const double *__restrict__ blk_b = &pack_b_data[task.offset_b];
  double *__restrict__ blk_c = &shard_c_data[task.offset_c];
  const int tx = threadIdx.x % TX, ty = threadIdx.x / TX;
  double acc[TM][TN] = {{0.0}};
  for (int l_tile = 0; l_tile < k; l_tile += BK) {
    for (int idx = threadIdx.x; idx < BK * BM; idx += NTHREADS) {
      const int ia = idx % BM, la = idx / BM;
      tile_a[la][ia] = (i_tile + ia < m && l_tile + la < k)
                           ? blk_a[(l_tile + la) * m + i_tile + ia]
                           : 0.0;
    }
    for (int idx = threadIdx.x; idx < BK * BN; idx += NTHREADS) {
      const int jb = idx % BN, lb = idx / BN;
      tile_b[lb][jb] = (j_tile + jb < n && l_tile + lb < k)
                           ? blk_b[(l_tile + lb) * n + j_tile + jb]
                           : 0.0;
    }
    __syncthreads();
    const int k_end = (l_tile + BK <= k) ? BK : (k - l_tile);
    for (int z = 0; z < k_end; z++) {
      for (int rm = 0; rm < TM; rm++) {
        const double a = tile_a[z][tx + rm * TX];
        for (int rn = 0; rn < TN; rn++) {
          acc[rm][rn] = fma(a, tile_b[z][ty + rn * TY], acc[rm][rn]);
        }
      }
    }
    __syncthreads();
  }
  for (int rn = 0; rn < TN; rn++) {
    const int j = j_tile + ty + rn * TY;
    if (j < n) {
      for (int rm = 0; rm < TM; rm++) {
        const int i = i_tile + tx + rm * TX;
        if (i < m) {
          atomicAddDouble(&blk_c[j * m + i], alpha * acc[rm][rn]);
        }
      }
    }
  }
#endif
}

/*******************************************************************************
 * \brief FP64 Tensor Core (mma.sync.aligned.m8n8k4) 64x64 tiled kernel for
 *        large blocks on NVIDIA datacenter DMMA GPUs. 4 warps (128 threads),
 *        32x32 output sub-tile per warp (4x4 m8n8k4 -> 2x arithmetic intensity).
 ******************************************************************************/
__global__ static void
process_batch_mma_64x64_kernel(const double alpha,
                               const dbm_task_t *__restrict__ batch,
                               const double *__restrict__ pack_a_data,
                               const double *__restrict__ pack_b_data,
                               double *__restrict__ shard_c_data) {
#if DBM_GPU_HAS_FP64_MMA
  constexpr int BM = 64;
  constexpr int BN = 64;
  constexpr int BK = 16;
  constexpr int NTHREADS = 128;

  const dbm_task_t task = batch[blockIdx.x];
  const int m = task.m;
  const int n = task.n;
  const int k = task.k;

  const int i_tile = blockIdx.y * BM;
  const int j_tile = blockIdx.z * BN;
  if (i_tile >= m || j_tile >= n) {
    return;
  }

  __shared__ double tile_a[BK][BM + 1];
  __shared__ double tile_b[BK][BN + 1];

  const double *__restrict__ blk_a = &pack_a_data[task.offset_a];
  const double *__restrict__ blk_b = &pack_b_data[task.offset_b];
  double *__restrict__ blk_c = &shard_c_data[task.offset_c];

  const int warp_id = threadIdx.x >> 5;
  const int lane = threadIdx.x & 31;
  const int group_id = lane >> 2;
  const int tid_in_group = lane & 3;
  const int warp_m = (warp_id & 1) * 32;
  const int warp_n = (warp_id >> 1) * 32;

  double d0[4][4];
  double d1[4][4];
#pragma unroll
  for (int fm = 0; fm < 4; fm++) {
#pragma unroll
    for (int fn = 0; fn < 4; fn++) {
      d0[fm][fn] = 0.0;
      d1[fm][fn] = 0.0;
    }
  }

  for (int l_tile = 0; l_tile < k; l_tile += BK) {
#pragma unroll
    for (int idx = threadIdx.x; idx < BK * BM; idx += NTHREADS) {
      const int ia = idx & 63;
      const int la = idx >> 6;
      const int i = i_tile + ia;
      const int l = l_tile + la;
      tile_a[la][ia] = (i < m && l < k) ? blk_a[l * m + i] : 0.0;
    }

#pragma unroll
    for (int idx = threadIdx.x; idx < BK * BN; idx += NTHREADS) {
      const int jb = idx & 63;
      const int lb = idx >> 6;
      const int j = j_tile + jb;
      const int l = l_tile + lb;
      tile_b[lb][jb] = (j < n && l < k) ? blk_b[l * n + j] : 0.0;
    }

    __syncthreads();

    const int k_rem = k - l_tile;
    const int k_steps = (k_rem >= BK) ? BK : ((k_rem + 3) & ~3);
#pragma unroll
    for (int ks = 0; ks < BK; ks += 4) {
      if (ks < k_steps) {
        const int lk = ks + tid_in_group;
        double a[4];
        double b[4];
#pragma unroll
        for (int fm = 0; fm < 4; fm++) {
          a[fm] = tile_a[lk][warp_m + fm * 8 + group_id];
        }
#pragma unroll
        for (int fn = 0; fn < 4; fn++) {
          b[fn] = tile_b[lk][warp_n + fn * 8 + group_id];
        }
#pragma unroll
        for (int fm = 0; fm < 4; fm++) {
#pragma unroll
          for (int fn = 0; fn < 4; fn++) {
            asm volatile("mma.sync.aligned.m8n8k4.row.col.f64.f64.f64.f64 "
                         "{%0, %1}, {%2}, {%3}, {%0, %1};"
                         : "+d"(d0[fm][fn]), "+d"(d1[fm][fn])
                         : "d"(a[fm]), "d"(b[fn]));
          }
        }
      }
    }

    __syncthreads();
  }

#pragma unroll
  for (int fm = 0; fm < 4; fm++) {
    const int i = i_tile + warp_m + fm * 8 + group_id;
    if (i < m) {
#pragma unroll
      for (int fn = 0; fn < 4; fn++) {
        const int j0 = j_tile + warp_n + fn * 8 + tid_in_group * 2;
        const int j1 = j0 + 1;
        if (j0 < n) {
          atomicAddDouble(&blk_c[j0 * m + i], alpha * d0[fm][fn]);
        }
        if (j1 < n) {
          atomicAddDouble(&blk_c[j1 * m + i], alpha * d1[fm][fn]);
        }
      }
    }
  }
#else
  // Portable fallback if compiled without DMMA target.
  constexpr int BM = 64, BN = 64, BK = 16, TM = 4, TN = 8;
  constexpr int TX = BM / TM, TY = BN / TN, NTHREADS = TX * TY;
  const dbm_task_t task = batch[blockIdx.x];
  const int m = task.m, n = task.n, k = task.k;
  const int i_tile = blockIdx.y * BM;
  const int j_tile = blockIdx.z * BN;
  if (i_tile >= m || j_tile >= n) {
    return;
  }
  __shared__ double tile_a[BK][BM + 1];
  __shared__ double tile_b[BK][BN + 1];
  const double *__restrict__ blk_a = &pack_a_data[task.offset_a];
  const double *__restrict__ blk_b = &pack_b_data[task.offset_b];
  double *__restrict__ blk_c = &shard_c_data[task.offset_c];
  const int tx = threadIdx.x % TX, ty = threadIdx.x / TX;
  double acc[TM][TN] = {{0.0}};
  for (int l_tile = 0; l_tile < k; l_tile += BK) {
    for (int idx = threadIdx.x; idx < BK * BM; idx += NTHREADS) {
      const int ia = idx % BM, la = idx / BM;
      tile_a[la][ia] = (i_tile + ia < m && l_tile + la < k)
                           ? blk_a[(l_tile + la) * m + i_tile + ia]
                           : 0.0;
    }
    for (int idx = threadIdx.x; idx < BK * BN; idx += NTHREADS) {
      const int jb = idx % BN, lb = idx / BN;
      tile_b[lb][jb] = (j_tile + jb < n && l_tile + lb < k)
                           ? blk_b[(l_tile + lb) * n + j_tile + jb]
                           : 0.0;
    }
    __syncthreads();
    const int k_end = (l_tile + BK <= k) ? BK : (k - l_tile);
    for (int z = 0; z < k_end; z++) {
      for (int rm = 0; rm < TM; rm++) {
        const double a = tile_a[z][tx + rm * TX];
        for (int rn = 0; rn < TN; rn++) {
          acc[rm][rn] = fma(a, tile_b[z][ty + rn * TY], acc[rm][rn]);
        }
      }
    }
    __syncthreads();
  }
  for (int rn = 0; rn < TN; rn++) {
    const int j = j_tile + ty + rn * TY;
    if (j < n) {
      for (int rm = 0; rm < TM; rm++) {
        const int i = i_tile + tx + rm * TX;
        if (i < m) {
          atomicAddDouble(&blk_c[j * m + i], alpha * acc[rm][rn]);
        }
      }
    }
  }
#endif
}

/*******************************************************************************
 * \brief Returns true if the current CUDA device supports hardware FP64 DMMA
 *        (sm_80 A100, sm_90 H100, or sm_100-sm_119 Blackwell datacenter).
 *        Thread-local cache avoids data races under OpenMP shard parallelism.
 ******************************************************************************/
static bool device_has_fp64_mma(void) {
  static thread_local int cached_dev = -1;
  static thread_local bool cached_has_mma = false;
  int dev = 0;
  if (cudaGetDevice(&dev) != cudaSuccess) {
    return false;
  }
  if (dev != cached_dev) {
    int major = 0, minor = 0;
    if (cudaDeviceGetAttribute(&major, cudaDevAttrComputeCapabilityMajor,
                               dev) != cudaSuccess ||
        cudaDeviceGetAttribute(&minor, cudaDevAttrComputeCapabilityMinor,
                               dev) != cudaSuccess) {
      return false;
    }
    const int cc = major * 10 + minor;
    cached_has_mma = (cc == 80 || cc == 90 || (cc >= 100 && cc < 120));
    cached_dev = dev;
  }
  return cached_has_mma;
}
#endif // defined(__OFFLOAD_CUDA)

/*******************************************************************************
 * \brief Helper to launch a 3D-tiled register-blocked kernel.
 ******************************************************************************/
template <int BM, int BN, int BK, int TM, int TN>
static inline void launch_tiled(offloadStream_t stream, const double alpha,
                                const dbm_batch_t *batch,
                                const dbm_task_t *tasks,
                                const double *pack_a_data,
                                const double *pack_b_data,
                                double *shard_c_data) {
  const int n_tiles_m = (batch->max_m + BM - 1) / BM;
  const int n_tiles_n = (batch->max_n + BN - 1) / BN;
  const dim3 grid(batch->ntasks, n_tiles_m, n_tiles_n);
  const int threads = (BM / TM) * (BN / TN);
  process_batch_tiled_kernel<BM, BN, BK, TM, TN><<<grid, threads, 0, stream>>>(
      alpha, tasks, pack_a_data, pack_b_data, shard_c_data);
}

/*******************************************************************************
 * \brief Internal routine for launching the GPU kernel. The batch is on the
 *        host (for its shape), all other pointers are device pointers.
 * \author Ole Schuett
 ******************************************************************************/
void dbm_multiply_gpu_launch_kernel(offloadStream_t stream, double alpha,
                                    const dbm_batch_t *batch,
                                    const dbm_task_t *tasks,
                                    const double *pack_a_data,
                                    const double *pack_b_data,
                                    double *shard_c_data) {
  const int ntasks = batch->ntasks;
  const int max_m = batch->max_m;
  const int max_n = batch->max_n;
  const int max_k = batch->max_k;
  if (ntasks <= 0 || max_m <= 0 || max_n <= 0 || max_k <= 0) {
    return;
  }

  if (max_m <= 4 && max_n <= 4) {
    if (max_k <= 32) {
      const int nblocks = (ntasks + 15) / 16;
      process_batch_small_4x4_kernel<<<nblocks, 256, 0, stream>>>(
          alpha, ntasks, tasks, pack_a_data, pack_b_data, shard_c_data);
    } else {
      const int nblocks = (ntasks + 3) / 4;
      process_batch_small_4x4_ksplit_kernel<<<nblocks, 256, 0, stream>>>(
          alpha, ntasks, tasks, pack_a_data, pack_b_data, shard_c_data);
    }
  } else if (max_m <= 8 && max_n <= 8) {
    const int nblocks = (ntasks + 15) / 16;
    process_batch_small_8x8_kernel<<<nblocks, 256, 0, stream>>>(
        alpha, ntasks, tasks, pack_a_data, pack_b_data, shard_c_data);
  } else if (max_m <= 4) {
    launch_tiled<4, 64, 16, 1, 4>(stream, alpha, batch, tasks, pack_a_data,
                                  pack_b_data, shard_c_data);
  } else if (max_n <= 4) {
    launch_tiled<64, 4, 16, 4, 1>(stream, alpha, batch, tasks, pack_a_data,
                                  pack_b_data, shard_c_data);
  } else if (max_m <= 8 && max_n <= 16) {
    launch_tiled<8, 16, 16, 1, 2>(stream, alpha, batch, tasks, pack_a_data,
                                  pack_b_data, shard_c_data);
  } else if (max_m <= 16 && max_n <= 8) {
    launch_tiled<16, 8, 16, 2, 1>(stream, alpha, batch, tasks, pack_a_data,
                                  pack_b_data, shard_c_data);
  } else if (max_m <= 8) {
    launch_tiled<8, 32, 16, 2, 2>(stream, alpha, batch, tasks, pack_a_data,
                                  pack_b_data, shard_c_data);
  } else if (max_n <= 8) {
    launch_tiled<32, 8, 16, 2, 2>(stream, alpha, batch, tasks, pack_a_data,
                                  pack_b_data, shard_c_data);
  } else if (max_m <= 16 && max_n <= 16) {
#if defined(__OFFLOAD_CUDA)
    if (device_has_fp64_mma() && max_k >= 8) {
      const int nblocks = (ntasks + 3) / 4;
      process_batch_mma_16x16_kernel<<<nblocks, 128, 0, stream>>>(
          alpha, ntasks, tasks, pack_a_data, pack_b_data, shard_c_data);
      return;
    }
#endif
    launch_tiled<16, 16, 16, 2, 2>(stream, alpha, batch, tasks, pack_a_data,
                                   pack_b_data, shard_c_data);
  } else {
#if defined(__OFFLOAD_CUDA)
    if (device_has_fp64_mma() && max_k >= 8) {
      if (max_m >= 48 && max_n >= 48) {
        const int n_tiles_m = (max_m + 63) / 64;
        const int n_tiles_n = (max_n + 63) / 64;
        const dim3 grid(ntasks, n_tiles_m, n_tiles_n);
        process_batch_mma_64x64_kernel<<<grid, 128, 0, stream>>>(
            alpha, tasks, pack_a_data, pack_b_data, shard_c_data);
        return;
      }
      if (max_m >= 16 && max_n >= 16) {
        const int n_tiles_m = (max_m + 31) / 32;
        const int n_tiles_n = (max_n + 31) / 32;
        const dim3 grid(ntasks, n_tiles_m, n_tiles_n);
        process_batch_mma_32x32_kernel<<<grid, 128, 0, stream>>>(
            alpha, tasks, pack_a_data, pack_b_data, shard_c_data);
        return;
      }
    }
#endif
    if (max_m <= 24 && max_n <= 24) {
      // Use 24x24 single-pass tile for dense/homogeneous batches (e.g., 23x23),
      // and 16x16 3D-tiled kernel for sparse/heterogeneous batches (fill < 50%)
      // so smaller tasks skip empty output tiles instead of padding to 24x24.
      const int64_t half_max_flops = (int64_t)ntasks * max_m * max_n * max_k;
      if (batch->flops >= half_max_flops) {
        launch_tiled<24, 24, 16, 3, 3>(stream, alpha, batch, tasks, pack_a_data,
                                       pack_b_data, shard_c_data);
      } else {
        launch_tiled<16, 16, 16, 2, 2>(stream, alpha, batch, tasks, pack_a_data,
                                       pack_b_data, shard_c_data);
      }
    } else {
      launch_tiled<32, 32, 16, 4, 4>(stream, alpha, batch, tasks, pack_a_data,
                                     pack_b_data, shard_c_data);
    }
  }
}

/*******************************************************************************
 * \brief Internal routine returning the order in which the backend wants the
 *        tasks of a batch (enum dbm_multiply_task_order).
 * \author Hans Pabst
 ******************************************************************************/
int dbm_multiply_gpu_task_order(void) {
  return 0; // DBM_TASK_ORDER_NONE: tasks as generated
}

#endif // defined(__OFFLOAD) && !defined(__NO_OFFLOAD_DBM)

// EOF
