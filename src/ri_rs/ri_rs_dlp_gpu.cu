/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2027 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: GPL-2.0-or-later                                 */
/*----------------------------------------------------------------------------*/

#include "../offload/offload_blas.h"
#include "../offload/offload_library.h"
#include <algorithm>
#include <atomic>
#include <climits>
#include <cstdint>
#include <memory>
#include <new>
#include <vector>

#if defined(_OMP_H)
#error "OpenMP should not be used in .cu files to accommodate HIP."
#endif

// A device ordinal is local to a process. Ranks may each see a different
// physical GPU as device zero under CUDA_VISIBLE_DEVICES or
// HIP_VISIBLE_DEVICES.
extern "C" int ri_rs_dlp_device_id(int device) {
  if (device < 0)
    return -1;
#if defined(__OFFLOAD_CUDA)
  cudaDeviceProp info{};
  OFFLOAD_CHECK(cudaGetDeviceProperties(&info, device));
#else
  hipDeviceProp_t info{};
  OFFLOAD_CHECK(hipGetDeviceProperties(&info, device));
#endif
  return (unsigned(info.pciDomainID) << 16) | (info.pciBusID << 8) |
         info.pciDeviceID;
}

namespace {
constexpr int threads = 256;
// CUDA and HIP limit gridDim.y to 65,535 images in a 2D launch.
constexpr size_t max_grid_dim_y = 65535;
constexpr double zero = 0, one = 1;

// One stream per caller. The rank budget is a snapshot: another rank can
// allocate in the meantime, so release partial allocations and fall back.
struct Workspace {
  size_t left = 0;
  std::vector<void *> buffers;
  offloadStream_t stream = nullptr;
  offload_blasHandle blas = nullptr;

  explicit Workspace(size_t budget, bool use_blas = true) : left(budget) {
    offload_activate_chosen_device();
    offloadStreamCreateNonBlocking(&stream);
    if (use_blas) {
      offload_blasCreate(&blas);
      offload_blasSetStream(blas, stream);
    }
  }
  ~Workspace() {
    offloadStreamSynchronize(stream);
    for (void *p : buffers)
      offloadFree(p);
    if (blas)
      offload_blasDestroy(blas);
    offloadStreamDestroy(stream);
  }
  template <typename T> bool allocate(T *&p, size_t n) {
    if (!n || n > left / sizeof(T))
      return false;
    // Recording ownership must not allocate after device memory is acquired.
    if (buffers.size() == buffers.capacity()) {
      if (buffers.size() > buffers.max_size() / 2)
        return false;
      try {
        buffers.reserve(std::max(size_t(16), 2 * buffers.size()));
      } catch (const std::bad_alloc &) {
        return false;
      }
    }
    void *ptr = nullptr;
    auto status = offloadTryMallocOnStream(&ptr, n * sizeof(T), stream, false);
    if (status == offloadErrorMemoryAllocation) {
      (void)offloadGetLastError();
      return false;
    }
    OFFLOAD_CHECK(status);
    buffers.push_back(ptr);
    left -= n * sizeof(T);
    p = static_cast<T *>(ptr);
    return true;
  }
};

// Describe each buffer once. A dry run counts bytes, then the same layout
// allocates the chosen number of images from the rank's remaining budget.
struct Layout {
  Workspace *workspace = nullptr;
  size_t bytes = 0;

  template <typename T> bool add(T *&ptr, size_t elements) {
    if (workspace)
      return workspace->allocate(ptr, elements);
    if (!elements || elements > (SIZE_MAX - bytes) / sizeof(T))
      return false;
    bytes += elements * sizeof(T);
    return true;
  }
};

// These descriptors mirror the BIND(C) types in ri_rs_dlp_gpu.F.
// The rank owns the point map and cache storage until ri_rs_dlp_finish.
struct BatchConfig {
  int nl = 0, np = 0, ng = 0, nblocks = 0, slots = 0;
  size_t images = 0, nout = 0, workspace = 0, budget = 0;
  double threshold = 0, weight = 0;
  const int *first = nullptr, *indices = nullptr, *points = nullptr;
  const double *values = nullptr, *envelope = nullptr;
};

// Primary images are fixed. Translated AO slots are filled on demand.
struct AOConfig {
  int nao = 0, count = 0, slots = 0;
  bool local = false;
  const double *values = nullptr;
};

// The mask has one column per slice and one row per primary image.
struct FieldBlock {
  int npoint = 0, slice = 0;
  const int *slots = nullptr, *changed = nullptr, *mask = nullptr;
};

// Only the header and the two index lists travel to the device. Slot and
// first become zero-based at enqueue time. Both lists stay one-based.
struct JobHeader {
  int slot = 0, first = 0, np = 0, nrows = 0, npoints = 0;
};

struct FitJob {
  JobHeader header;
  int missing = 0;
  const int *rows = nullptr, *points = nullptr;
};

// The field passed separately by Fortran may be a packed array temporary.
struct FitBlock {
  int npoint = 0;
  const double *bounds = nullptr;
};

// Kernel arguments contain only scalars and device addresses. The two
// contractions share the point map and the squared field on one stream.
struct AODeviceView {
  int nl = 0, ng = 0, nao = 0, npoint = 0, slice = 0, stride = 0;
  int *images = nullptr;
  const int *points = nullptr;
  double *primary = nullptr, *ao = nullptr, *left = nullptr, *right = nullptr;
};

struct BatchDeviceView {
  int nl = 0, np = 0, ng = 0, m = 0, k = 0, npoint = 0;
  size_t stride = 0;
  double threshold = 0;
  JobHeader *d_headers = nullptr;
  int *d_indices = nullptr, *block = nullptr, *points = nullptr;
  double *field = nullptr, *bounds = nullptr, *values = nullptr;
  double *envelope = nullptr, *result = nullptr;
  double *a = nullptr, *b = nullptr, *c = nullptr;
};

// One rank queues up to slots images per block. Only width of them need
// packing space at once. The AO and RI cache slots survive multiple blocks.
struct Batch : Workspace {
  using Workspace::Workspace;
  BatchConfig config;
  AOConfig ao_config;
  BatchDeviceView fit;
  AODeviceView ao;
  int slots = 0, width = 0, ao_slots = 0, resident = 0;
  std::atomic<int> count{0};
  std::vector<JobHeader> headers;
  std::vector<uint8_t> changed;
  std::vector<int> indices, selected;

  bool fixed_buffers(Layout &layout) {
    const size_t ng = fit.ng;
    return layout.add(fit.block, fit.nl) && layout.add(fit.points, ng) &&
           layout.add(fit.field, ng * fit.nl) &&
           layout.add(fit.bounds, ng * config.nblocks) &&
           layout.add(fit.result, config.nout);
  }

  bool cache_buffers(Layout &layout, size_t n) {
    return layout.add(fit.values, n * fit.ng * fit.np) &&
           layout.add(fit.envelope, n * fit.ng);
  }

  bool batch_buffers(Layout &layout, size_t n) {
    return layout.add(fit.d_headers, n) &&
           layout.add(fit.d_indices, n * fit.stride) &&
           layout.add(fit.a, n * fit.ng * fit.nl) &&
           layout.add(fit.b, n * fit.ng * fit.np) &&
           layout.add(fit.c, n * fit.nl * fit.np);
  }

  bool allocate_buffers() {
    Layout fixed, slot, entry;
    if (!fixed_buffers(fixed) || !cache_buffers(slot, 1) ||
        !batch_buffers(entry, 1) || entry.bytes > config.workspace ||
        fixed.bytes > left || config.workspace > left - fixed.bytes)
      return false;
    // Reserve the packing workspace before sizing the translation cache.
    const size_t available = left - fixed.bytes - config.workspace;
    slots =
        std::min({config.images, size_t(config.slots), available / slot.bytes});
    width = std::min(
        {size_t(slots), config.workspace / entry.bytes, max_grid_dim_y});
    Layout device{this};
    return width && fixed_buffers(device) && cache_buffers(device, slots) &&
           batch_buffers(device, width);
  }
};

// Concatenate the active AO images along the contraction dimension. A slice
// can have a tighter mask than the full block. Zero only its omitted columns.
__global__ void gather_ao(AODeviceView v) {
  const size_t j = blockIdx.y;
  const int *image = v.images + j * v.stride;
  const size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (i < size_t(v.npoint) * v.nao) {
    const int g = i % v.npoint, mu = i / v.npoint;
    const size_t q = size_t(image[1]) * v.ng + v.points[g] - 1;
    v.left[j * v.npoint * v.nao + i] =
        image[2 + g / v.slice] ? v.ao[q * v.nao + mu] : 0;
  }
  if (i < size_t(v.nl) * v.nao)
    v.right[j * v.nl * v.nao + i] =
        v.primary[size_t(image[0]) * v.nl * v.nao + i];
}

__global__ void square(double *field, size_t size) {
  const size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (i < size)
    field[i] *= field[i];
}

// Each image has its own mask. Gather just its selected rows and columns,
// padding the last rows and points with zero up to the largest image in a
// batch.
__global__ void pack(BatchDeviceView v) {
  const size_t j = blockIdx.y;
  const JobHeader &job = v.d_headers[j];
  const int *rows = v.d_indices + j * v.stride;
  const int *cols = rows + v.nl;
  const size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (i < size_t(v.m) * v.k) {
    const int r = i / v.k, g = i % v.k;
    double x = 0;
    if (r < job.nrows && g < job.npoints) {
      const int l = rows[r] - 1, p = cols[g] - 1;
      const size_t q = size_t(v.ng) * job.slot + v.points[p] - 1;
      if (v.bounds[p + size_t(v.npoint) * v.block[l]] * v.envelope[q] >
          v.threshold)
        x = v.field[p + size_t(v.npoint) * l];
    }
    v.a[j * v.m * v.k + i] = x;
  }
  if (i < size_t(v.np) * v.k) {
    const int p = i % v.np, g = i / v.np;
    double x = 0;
    if (p < job.np && g < job.npoints) {
      const size_t q = size_t(v.ng) * job.slot + v.points[cols[g] - 1] - 1;
      x = v.values[q * v.np + p];
    }
    v.b[j * v.np * v.k + i] = x;
  }
}

// Distinct images in this quadrature block own disjoint output columns.
__global__ void scatter(BatchDeviceView v) {
  const size_t j = blockIdx.y;
  const JobHeader &job = v.d_headers[j];
  const int *rows = v.d_indices + j * v.stride;
  const size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  const int r = i % v.m, p = i / v.m;
  if (r < job.nrows && p < job.np)
    v.result[(size_t(job.first) + p) * v.nl + rows[r] - 1] +=
        v.c[j * v.m * v.np + i];
}

} // namespace

// Build the inverse row-to-block map once. A null handle keeps all work on
// the host, including when another rank has already used the available memory.
extern "C" Batch *ri_rs_dlp_create(const BatchConfig *config) {
  const auto &c = *config;
  if (!c.budget || c.nl <= 0 || c.np <= 0 || c.ng <= 0 || c.nblocks <= 0 ||
      !c.images || c.slots <= 0 || c.nout / c.nl > INT_MAX)
    return nullptr;

  std::unique_ptr<Batch> s(new Batch(c.budget));
  s->config = c;
  auto &v = s->fit;
  v.nl = c.nl;
  v.np = c.np;
  v.ng = c.ng;
  v.stride = size_t(c.nl) + c.ng;
  v.threshold = c.threshold;
  if (!s->allocate_buffers())
    return nullptr;
  s->headers.resize(s->slots);
  s->changed.resize(s->slots);
  s->indices.resize(v.stride * s->slots);
  std::vector<int> block(c.nl);
  for (int i = 0; i < c.nblocks; ++i)
    for (int j = c.first[i] - 1; j < c.first[i + 1] - 1; ++j)
      block[c.indices[j] - 1] = i;
  offloadMemcpyAsyncHtoD(v.block, block.data(), c.nl * sizeof(int), s->stream);
  offloadMemsetAsync(v.result, 0, c.nout * sizeof(double), s->stream);
  offloadStreamSynchronize(s->stream);
  return s.release();
}

// AO caching is optional. Failure here leaves the RI fit available.
extern "C" bool ri_rs_dlp_ao_create(Batch *s, const AOConfig *config) {
  const auto &c = *config;
  if (c.nao <= 0 || c.count <= 0 || c.slots <= 0)
    return false;
  const size_t n = std::min(c.count, c.slots);
  // offload_blasDgemm takes 32-bit m, n, k, lda, ldb and ldc. Only k is
  // a product: at most n active images times nao. The other dimensions
  // are npoint or nl. Matrix offsets in gather_ao use size_t.
  if (n > max_grid_dim_y || n * c.nao > INT_MAX)
    return false;
  s->ao_config = c;
  auto &v = s->ao;
  v.nl = s->fit.nl;
  v.ng = s->fit.ng;
  v.nao = c.nao;
  v.points = s->fit.points;
  const size_t l = size_t(v.nao) * v.nl, g = size_t(v.nao) * v.ng;
  if (!s->allocate(v.images, n * (2 + size_t(v.ng))))
    return false;
  // The primary table spans all images, but only n fit in one product.
  // Check the remaining element budget before multiplying large extents.
  size_t available = s->left / sizeof(double);
  if (l > available / (c.count + n))
    return false;
  available -= (c.count + n) * l;
  if (g > available / n)
    return false;
  available -= n * g;
  s->ao_slots = std::min(size_t(c.slots), available / g);
  if (!s->ao_slots ||
      !s->allocate(v.primary, (c.count + n) * l + (n + s->ao_slots) * g))
    return false;
  v.ao = v.primary + c.count * l;
  v.left = v.ao + s->ao_slots * g;
  v.right = v.left + n * g;
  return true;
}

// The caller reuses the packed primary panel immediately after this call.
extern "C" void ri_rs_dlp_primary(Batch *s, int image, const double *primary) {
  const size_t n = size_t(s->ao.nao) * s->ao.nl;
  offloadMemcpyAsyncHtoD(s->ao.primary + (image - 1) * n, primary,
                         n * sizeof(double), s->stream);
  offloadStreamSynchronize(s->stream);
}

// Refresh all changed AO slots even when an uncached image forces this
// particular block back to the host. The next block may reuse those slots.
extern "C" bool ri_rs_dlp_field(Batch *s, const FieldBlock *block,
                                double *field) {
  auto &v = s->ao;
  const auto &c = s->ao_config;
  const auto stream = s->stream;
  v.npoint = block->npoint;
  v.slice = block->slice;
  v.stride = 2 + (v.npoint + v.slice - 1) / v.slice;
  s->selected.clear();
  s->resident = 0;
  bool cached = true;
  for (int i = 0; i < c.count; ++i) {
    const int slot = block->slots[i];
    if (!slot)
      continue;
    if (slot < 0 || slot > s->ao_slots) {
      cached = false;
      continue;
    }
    if (block->changed[i]) {
      const size_t size = size_t(v.ng) * v.nao;
      const size_t offset = size_t(slot - 1) * size;
      offloadMemcpyAsyncHtoD(v.ao + offset, c.values + offset,
                             size * sizeof(double), stream);
    }
    // Each image is followed by its translated slot and one flag per slice.
    s->selected.push_back(i);
    s->selected.push_back(slot - 1);
    for (int j = 0; j < v.stride - 2; ++j)
      s->selected.push_back(block->mask[size_t(j) * c.count + i]);
  }
  const int n = s->selected.size() / v.stride;
  if (!cached || !n) {
    offloadStreamSynchronize(stream);
    return false;
  }
  auto &fit = s->fit;
  offloadMemcpyAsyncHtoD(fit.points, s->config.points, v.npoint * sizeof(int),
                         stream);
  offloadMemcpyAsyncHtoD(v.images, s->selected.data(),
                         s->selected.size() * sizeof(int), stream);
  dim3 grid((size_t(std::max(v.npoint, v.nl)) * v.nao + threads - 1) / threads,
            n);
  gather_ao<<<grid, threads, 0, stream>>>(v);
  OFFLOAD_CHECK(offloadGetLastError());
  offload_blasDgemm(s->blas, OFFLOAD_BLAS_OP_N, OFFLOAD_BLAS_OP_T, v.npoint,
                    v.nl, n * v.nao, &one, v.left, v.npoint, v.right, v.nl,
                    &zero, fit.field, v.npoint);
  const size_t size = size_t(v.npoint) * v.nl;
  square<<<(size + threads - 1) / threads, threads, 0, stream>>>(fit.field,
                                                                 size);
  OFFLOAD_CHECK(offloadGetLastError());
  offloadMemcpyAsyncDtoH(field, fit.field, size * sizeof(double), stream);
  offloadStreamSynchronize(stream);
  // Fourier charge and screening still need the host copy. Only an
  // unfiltered block from this rank can be reused without another upload.
  s->resident = c.local ? v.npoint : 0;
  return true;
}

// Called from the OpenMP image loop. Each cache slot occurs at most once per
// block because T -> T - copy is injective. Uncached images stay on the CPU.
extern "C" bool ri_rs_dlp_append(Batch *s, const FitJob *job) {
  const JobHeader &h = job->header;
  if (h.slot <= 0 || h.slot > s->slots)
    return false;
  const int j = s->count.fetch_add(1, std::memory_order_relaxed);
  if (j >= s->slots)
    return false;
  s->headers[j] = {h.slot - 1, h.first - 1, h.np, h.nrows, h.npoints};
  s->changed[j] = job->missing > 0;
  int *lists = s->indices.data() + size_t(j) * s->fit.stride;
  std::copy_n(job->rows, h.nrows, lists);
  std::copy_n(job->points, h.npoints, lists + s->fit.nl);
  return true;
}

// The OpenMP region has ended. All headers, flags and index lists are now
// visible to this thread and remain valid until the stream completes.
extern "C" void ri_rs_dlp_flush(Batch *s, const FitBlock *block,
                                const double *field) {
  const int count = std::min(s->count.exchange(0), s->slots);
  if (!count)
    return;
  auto &v = s->fit;
  const auto &c = s->config;
  const auto stream = s->stream;
  v.npoint = block->npoint;
  offloadMemcpyAsyncHtoD(v.points, c.points, v.npoint * sizeof(int), stream);
  if (s->resident != v.npoint)
    offloadMemcpyAsyncHtoD(v.field, field,
                           size_t(v.npoint) * v.nl * sizeof(double), stream);
  offloadMemcpyAsyncHtoD(v.bounds, block->bounds,
                         size_t(v.npoint) * c.nblocks * sizeof(double), stream);
  for (int start = 0; start < count;) {
    const int n = std::min(count - start, s->width);
    const JobHeader *headers = s->headers.data() + start;
    const int *indices = s->indices.data() + size_t(start) * v.stride;
    v.m = v.k = 0;
    for (int i = 0; i < n; ++i) {
      const JobHeader &job = headers[i];
      v.m = std::max(v.m, job.nrows);
      v.k = std::max(v.k, job.npoints);
      // An unchanged slot is reused across translated quadrature blocks.
      if (s->changed[start + i]) {
        const size_t q = size_t(job.slot) * v.ng;
        offloadMemcpyAsyncHtoD(v.values + q * v.np, c.values + q * v.np,
                               size_t(v.ng) * v.np * sizeof(double), stream);
        offloadMemcpyAsyncHtoD(v.envelope + q, c.envelope + q,
                               v.ng * sizeof(double), stream);
      }
    }
    start += n;
    if (!v.m || !v.k)
      continue;
    offloadMemcpyAsyncHtoD(v.d_headers, headers, n * sizeof(JobHeader), stream);
    offloadMemcpyAsyncHtoD(v.d_indices, indices, n * v.stride * sizeof(int),
                           stream);
    dim3 grid((size_t(std::max(v.m, v.np)) * v.k + threads - 1) / threads, n);
    pack<<<grid, threads, 0, stream>>>(v);
    OFFLOAD_CHECK(offloadGetLastError());
    offload_blasDgemmStridedBatched(
        s->blas, OFFLOAD_BLAS_OP_T, OFFLOAD_BLAS_OP_T, v.m, v.np, v.k,
        &c.weight, v.a, v.k, size_t(v.m) * v.k, v.b, v.np, size_t(v.np) * v.k,
        &zero, v.c, v.m, size_t(v.m) * v.np, n);
    grid.x = (size_t(v.m) * v.np + threads - 1) / threads;
    scatter<<<grid, threads, 0, stream>>>(v);
    OFFLOAD_CHECK(offloadGetLastError());
  }
  offloadStreamSynchronize(stream);
}

// Add the device contributions to any uncached images evaluated on the host.
extern "C" void ri_rs_dlp_finish(Batch *s, double *output) {
  std::vector<double> panel(size_t(s->fit.nl) * s->fit.np);
  for (size_t i = 0; i < s->config.nout; i += panel.size()) {
    const size_t n = std::min(panel.size(), s->config.nout - i);
    offloadMemcpyDtoH(panel.data(), s->fit.result + i, n * sizeof(double));
    // Do not fault in host pages for screened-out lattice translations.
    for (size_t j = 0; j < n; ++j)
      if (panel[j] != 0)
        output[i + j] += panel[j];
  }
  delete s;
}

// Stream-local storage. Initial uploads complete before the caller's tables
// go out of scope. Subsequent transfers are ordered with BLAS on this stream.
extern "C" Workspace *ri_rs_workspace(size_t bytes, bool blas) {
  try {
    return bytes ? new Workspace(bytes, blas) : nullptr;
  } catch (const std::bad_alloc &) {
    return nullptr;
  }
}

extern "C" void ri_rs_release(Workspace *s) { delete s; }

extern "C" void *ri_rs_buffer(Workspace *s, size_t bytes, const void *src,
                              size_t *left) {
  unsigned char *dst = nullptr;
  if (!*left || !s->allocate(dst, bytes)) {
    *left = 0;
    return nullptr;
  }
  if (src) {
    offloadMemcpyAsyncHtoD(dst, src, bytes, s->stream);
    offloadStreamSynchronize(s->stream);
  } else {
    offloadMemsetAsync(dst, 0, bytes, s->stream);
  }
  *left = s->left;
  return dst;
}

extern "C" void ri_rs_upload(Workspace *s, void *dst, const void *src,
                             size_t n) {
  offloadMemcpyAsyncHtoD(dst, src, n, s->stream);
}

extern "C" void ri_rs_read(Workspace *s, double *dst, const double *src,
                           size_t n) {
  OFFLOAD_CHECK(offloadGetLastError());
  offloadMemcpyAsyncDtoH(dst, src, n * sizeof(double), s->stream);
  offloadStreamSynchronize(s->stream);
}

extern "C" void ri_rs_gemm(Workspace *s, char ta, char tb, int m, int n, int k,
                           const double *a, int lda, const double *b, int ldb,
                           double beta, double *c, int count, int stride_b) {
  const auto op_a = ta == 'N' ? OFFLOAD_BLAS_OP_N : OFFLOAD_BLAS_OP_T;
  const auto op_b = tb == 'N' ? OFFLOAD_BLAS_OP_N : OFFLOAD_BLAS_OP_T;
  if (count == 1)
    offload_blasDgemm(s->blas, op_a, op_b, m, n, k, &one, a, lda, b, ldb, &beta,
                      c, m);
  else
    offload_blasDgemmStridedBatched(s->blas, op_a, op_b, m, n, k, &one, a, lda,
                                    size_t(lda) * (ta == 'N' ? k : m), b, ldb,
                                    stride_b, &beta, c, m, size_t(m) * n,
                                    count);
}

namespace {
// Each column has a centre and an index into a static map. An optional
// byte mask selects points followed by rows for each column.
struct Panel {
  int ng, nl, npoints, count, k, offset;
  int index[16];
  double center[16][3];
  const double *points;
  const int *rows;
  const int8_t *mask;

  dim3 blocks(size_t n) const {
    return dim3((n + threads - 1) / threads, count);
  }
  __device__ int row(int j, size_t l) const {
    return rows[size_t(index[j]) * nl + l];
  }
  __device__ bool active(int j, size_t i) const {
    return !mask || mask[j * (size_t(ng) + nl) + i];
  }
};

__device__ size_t thread_index() {
  return size_t(blockIdx.x) * blockDim.x + threadIdx.x;
}

struct Term {
  int power[3] = {}, table = 0;
  double alpha = 0, weight = 0;
};

struct Basis {
  int nodes, stride, nraw;
  double omega;
  const int *first;
  const Term *gto, *raw;
  const double *nodes_x, *moments;
};

__device__ double relative_position(const double *point, const double *center,
                                    double *r) {
  double r2 = 0;
  for (int d = 0; d < 3; ++d) {
    r[d] = point[d] - center[d];
    r2 += r[d] * r[d];
  }
  return r2;
}

__device__ double power(double x, int n) {
  double value = 1;
  for (int i = 0; i < n; ++i)
    value *= x;
  return value;
}

__device__ double monomial(const Term &t, const double *r, int deriv = -1) {
  double p = 1;
  for (int d = 0; d < 3; ++d)
    p *= power(r[d], t.power[d] - (d == deriv));
  return p;
}

// Stack values and gradients in a single column with leading dimension 4*ng.
__global__ void eval_gto_on_points(Panel p, Basis b, double cutoff2,
                                   double *a) {
  const int j = blockIdx.y;
  const size_t i = thread_index();
  if (i >= size_t(p.ng) * p.k)
    return;
  const size_t g = i % p.ng, mu = i / p.ng;
  double r[3], value = 0, grad[3] = {};
  if (g < size_t(p.npoints)) {
    const double r2 = relative_position(p.points + 3 * g, p.center[j], r);
    if (r2 <= cutoff2) {
      for (int k = b.first[mu]; k < b.first[mu + 1]; ++k) {
        const Term &t = b.gto[k];
        const double poly = monomial(t, r), e = exp(-t.alpha * r2);
        value += t.weight * poly * e;
        for (int d = 0; d < 3; ++d) {
          const double dp = t.power[d] ? t.power[d] * monomial(t, r, d) : 0;
          grad[d] += t.weight * e * (dp - 2 * t.alpha * r[d] * poly);
        }
      }
    }
  }
  double *column = a + 4 * size_t(p.ng) * (size_t(j) * p.k + mu);
  column[g] = value;
  for (int d = 0; d < 3; ++d)
    column[p.ng + 3 * g + d] = grad[d];
}

// Same nearest-node, sixth-order moment expansion as
// evaluate_short_radial_table. Beyond the table the upward recurrence is stable
// (verified at setup).
__device__ double radial(const Basis &b, const Term &t, double r2) {
  const double x = t.alpha * r2;
  const int l = t.power[0] + t.power[1] + t.power[2];
  int lo = 0, hi = b.nodes - 1;
  if (x <= b.nodes_x[hi]) {
    while (hi - lo > 1) {
      const int mid = lo + (hi - lo) / 2;
      if (x < b.nodes_x[mid])
        hi = mid;
      else
        lo = mid;
    }
    const int ix = b.nodes_x[hi] - x < x - b.nodes_x[lo] ? hi : lo;
    const double dx = b.nodes_x[ix] - x;
    const double *table = b.moments + t.table + size_t(b.stride) * ix + l;
    double value = table[6];
    for (int k = 5; k >= 0; --k)
      value = table[k] + dx * value * (1.0 / (k + 1));
    return value;
  }
  constexpr double pi = 3.14159265358979323846;
  const double ratio = b.omega * b.omega / (t.alpha + b.omega * b.omega);
  const double root = sqrt(x), scale = 2 * pi / t.alpha;
  double p = sqrt(ratio);
  double value = scale * sqrt(pi) / (2 * root) * (erfc(p * root) - erfc(root));
  const double upper = exp(-x), lower = exp(-ratio * x);
  for (int k = 1; k <= l; ++k) {
    value = ((2 * k - 1) * value + scale * (p * lower - upper)) / (2 * x);
    p *= ratio;
  }
  return value;
}

__global__ void eval_radial_on_points(Panel p, Basis b, double *a) {
  const int j = blockIdx.y;
  const size_t i = thread_index();
  if (i >= size_t(p.ng) * b.nraw)
    return;
  const size_t g = i % p.ng;
  double r[3], value = 0;
  if (g < size_t(p.npoints) && p.active(j, g)) {
    const double r2 = relative_position(p.points + 3 * g, p.center[j], r);
    const Term &t = b.raw[i / p.ng];
    value = radial(b, t, r2) * monomial(t, r);
  }
  a[size_t(j) * p.ng * b.nraw + i] = value;
}

__global__ void gather_rows(Panel p, const double *src, double *dest) {
  const int j = blockIdx.y;
  const size_t i = thread_index();
  if (i >= size_t(p.k) * p.nl)
    return;
  const size_t l = i % p.nl;
  const int offset = p.row(j, l);
  dest[size_t(j) * p.k * p.nl + i] =
      offset >= 0 && p.active(j, p.ng + l) ? src[size_t(offset) + i / p.nl] : 0;
}

template <bool maximum> __device__ double reduce_block(double x) {
  __shared__ double values[threads];
  values[threadIdx.x] = x;
  __syncthreads();
  for (int n = threads / 2; n; n /= 2) {
    if (threadIdx.x < n) {
      double &a = values[threadIdx.x], b = values[threadIdx.x + n];
      a = maximum ? fmax(a, b) : a + b;
    }
    __syncthreads();
  }
  return values[0];
}

__global__ void weight_gradient(size_t ng, double factor, const double *a,
                                double *f, double *grad, double *maxima) {
  const size_t l = blockIdx.x;
  const double *column = a + 4 * l * ng;
  double peak = 0;
  for (size_t g = threadIdx.x; g < ng; g += threads) {
    const size_t i = l * ng + g;
    peak = fmax(peak, column[g] * column[g]);
    f[i] = factor * column[g];
    for (int d = 0; d < 3; ++d)
      grad[3 * i + d] = f[i] * column[ng + 3 * g + d];
  }
  peak = reduce_block<true>(peak);
  if (!threadIdx.x)
    maxima[l] = peak;
}

__global__ void multiply(size_t n, const double *x, double *y) {
  const size_t i = thread_index();
  if (i < n)
    y[i] *= x[i];
}

// Sum columns and scatter the corresponding triples at distinct indices.
__global__ void sum_columns(Panel p, const double *a, double *sum, bool add,
                            const double *x, double *y) {
  const size_t i = thread_index();
  const size_t n = size_t(p.ng) * p.nl;
  if (i < n) {
    double value = add ? sum[i] : 0;
    for (int j = 0; j < p.count; ++j)
      value += a[size_t(j) * n + i];
    sum[i] = value;
  }
  if (i < 3 * size_t(p.count))
    y[3 * (size_t(p.offset) + p.index[i / 3]) + i % 3] += x[i];
}

// Row-wise dot products with packed 3-vectors. One writer per output row.
__global__ void dot_rows(Panel p, const double *a, const double *x, double *tmp,
                         double *sum) {
  const size_t l = thread_index();
  if (l >= size_t(p.nl))
    return;
  for (int j = 0; j < p.count; ++j) {
    const int offset = p.row(j, l);
    double term[3] = {};
    if (offset >= 0)
      for (int k = 0; k < p.k; ++k)
        for (int d = 0; d < 3; ++d)
          term[d] += x[(size_t(j) * p.k + k) * p.nl + l] *
                     a[3 * (size_t(offset) + k) + d];
    for (int d = 0; d < 3; ++d) {
      sum[3 * l + d] += term[d];
      tmp[3 * (size_t(j) * p.nl + l) + d] = term[d];
    }
  }
}

// Reduce each column of triples together with a strided vector dot product.
__global__ void dot_columns(Panel p, const double *a, const double *x,
                            const double *tmp, double alpha, double *sum) {
  const size_t j = blockIdx.x, d = blockIdx.y, n = size_t(p.ng) * p.k;
  double value = 0;
  for (size_t i = threadIdx.x; i < n; i += threads) {
    const size_t g = i % p.ng;
    const size_t q = j * n + i;
    value += x[q] * a[4 * (q - g) + p.ng + 3 * g + d];
  }
  for (size_t l = threadIdx.x; l < size_t(p.nl); l += threads)
    value += tmp[3 * (j * p.nl + l) + d];
  value = reduce_block<false>(value);
  if (!threadIdx.x)
    sum[3 * (size_t(p.offset) + p.index[j]) + d] += alpha * value;
}
} // namespace

extern "C" void ri_rs_gto(Workspace *s, const Panel *p, const Basis *b,
                          double cutoff2, double *a) {
  eval_gto_on_points<<<p->blocks(size_t(p->ng) * p->k), threads, 0,
                       s->stream>>>(*p, *b, cutoff2, a);
}

extern "C" void ri_rs_radial(Workspace *s, const Panel *p, const Basis *b,
                             double *a) {
  eval_radial_on_points<<<p->blocks(size_t(p->ng) * b->nraw), threads, 0,
                          s->stream>>>(*p, *b, a);
}

extern "C" void ri_rs_gather(Workspace *s, const Panel *p, const double *a,
                             double *x) {
  gather_rows<<<p->blocks(size_t(p->nl) * p->k), threads, 0, s->stream>>>(*p, a,
                                                                          x);
}

extern "C" void ri_rs_weight(Workspace *s, int ng, int nl, double factor,
                             const double *a, double *f, double *grad,
                             double *maxima) {
  weight_gradient<<<nl, threads, 0, s->stream>>>(ng, factor, a, f, grad,
                                                 maxima);
}

extern "C" void ri_rs_multiply(Workspace *s, int n, const double *x,
                               double *y) {
  multiply<<<(size_t(n) + threads - 1) / threads, threads, 0, s->stream>>>(n, x,
                                                                           y);
}

extern "C" void ri_rs_sum(Workspace *s, const Panel *p, const double *a,
                          double *sum, bool add, const double *x, double *y) {
  const size_t n = std::max(size_t(p->ng) * p->nl, 3 * size_t(p->count));
  sum_columns<<<(n + threads - 1) / threads, threads, 0, s->stream>>>(
      *p, a, sum, add, x, y);
}

extern "C" void ri_rs_dot_rows(Workspace *s, const Panel *p, const double *a,
                               const double *x, double *tmp, double *sum,
                               int offset) {
  dot_rows<<<(size_t(p->nl) + threads - 1) / threads, threads, 0, s->stream>>>(
      *p, a, x, tmp, sum + 3 * size_t(offset));
}

extern "C" void ri_rs_dot_columns(Workspace *s, const Panel *p, const double *a,
                                  const double *x, const double *tmp,
                                  double alpha, double *sum) {
  dot_columns<<<dim3(p->count, 3), threads, 0, s->stream>>>(*p, a, x, tmp,
                                                            alpha, sum);
}
