/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2026 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: GPL-2.0-or-later                                 */
/*----------------------------------------------------------------------------*/

#include "../offload/offload_blas.h"
#include "../offload/offload_library.h"
#include <algorithm>
#include <atomic>
#include <cassert>
#include <climits>
#include <cstdint>
#include <memory>
#include <vector>

#if defined(_OMP_H)
#error "OpenMP should not be used in .cu files to accommodate HIP."
#endif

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
    for (void *p : buffers)
      offloadFree(p);
    if (blas)
      offload_blasDestroy(blas);
    offloadStreamDestroy(stream);
  }
  template <typename T> bool allocate(T *&p, size_t n) {
    if (!n || n > left / sizeof(T))
      return false;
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

// These descriptors mirror the BIND(C) types in ri_rs_kp_compute_d_lP_numeric.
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
  s->ao_slots =
      std::min(size_t(c.slots),
               std::min(available, s->config.workspace / sizeof(double)) / g);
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
  assert(j < s->slots);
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
    for (size_t j = 0; j < n; ++j)
      output[i + j] += panel[j];
  }
  delete s;
}

namespace {
// Mirrors of the BIND(C) descriptors in ri_rs_kp_forces_stress. All workers
// borrow the same Fortran row maps for the duration of the parallel region.
struct DerivativeConfig {
  int workers = 0, nl = 0, ng = 0, nao = 0, np = 0;
  int first_l = 0, ncells = 0, natoms = 0, entry_stride = 0;
  size_t budget = 0, na = 0, nb = 0;
  double factor = 0;
  const double *ao = nullptr, *ri = nullptr;
  const int *rows_of = nullptr, *lattice_value_start = nullptr;
  const int *entry_start = nullptr, *cell_row = nullptr, *cell_entry = nullptr;
};

// Each worker overwrites its own arrays after the current image is packed.
struct DerivativeBuffers {
  const double *values = nullptr, *gradients = nullptr, *potential = nullptr;
  const int *selected_rows = nullptr, *selected_points = nullptr;
};

// AO rows are contiguous in rows_of. RI rows are screened per atom and cell.
struct AOJob {
  int npoints = 0, nao = 0, nrows = 0, first_k = 0, offset = 0;
};

struct RIJob {
  int atom = 0, cell = 0, np = 0, nrows = 0, npoints = 0;
};

// Only the two dense coefficient arrays need a shared read-only device copy.
struct Coefficients : Workspace {
  using Workspace::Workspace;
  DerivativeConfig config;
  double *ao = nullptr, *ri = nullptr;
};

// The AO product contains f and its three derivatives. The same storage
// holds one potential per RI image in the second half of the cube.
struct DerivativeDeviceView {
  int nl = 0, ng = 0, k = 0, count = 0;
  double factor = 0;
  const double *coeff = nullptr;
  int *jobs = nullptr;
  double *a = nullptr, *b = nullptr, *products = nullptr, *f = nullptr;
  double *grad = nullptr, *u = nullptr, *terms = nullptr, *forces = nullptr;
};

// Each record maps a row l to the first of its k coefficients, or -1 for
// a screened row. The two trailing entries give k and the image index.
__global__ void gather_rows(DerivativeDeviceView v) {
  const size_t j = blockIdx.y;
  const int *job = v.jobs + j * (v.nl + 2);
  const size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (i < size_t(v.k) * v.nl) {
    const int start = job[i % v.nl], p = i / v.nl;
    v.b[j * v.k * v.nl + i] =
        start >= 0 && p < job[v.nl] ? v.coeff[size_t(start) + p] : 0;
  }
}

// Keep the unweighted field for host screening and 2 h^3 prefactor f grad f
// for the device contraction with each RI potential.
__global__ void weight_gradient(DerivativeDeviceView v) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < v.nl * v.ng) {
    const int g = i % v.ng;
    const double *column = v.products + 4 * size_t(i - g);
    v.f[i] = column[g];
    for (int d = 0; d < 3; ++d)
      v.grad[3 * size_t(i) + d] =
          (v.factor * column[g]) * column[v.ng + 3 * g + d];
  }
}

// Sum U_l in image order. Each image occurs once in a cube, so its centre
// force has a single writer and can be reduced over cubes on this stream.
__global__ void accumulate(DerivativeDeviceView v) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  const int size = v.nl * v.ng;
  if (i < size) {
    double x = v.u[i];
    for (int j = 0; j < v.count; ++j)
      x += v.products[size_t(j) * size + i];
    v.u[i] = x;
  }
  if (i < 3 * v.count) {
    const int image = v.jobs[size_t(i / 3) * (v.nl + 2) + v.nl + 1];
    v.forces[3 * size_t(image) + i % 3] += v.terms[i];
  }
}

// One stream and one set of staging buffers per OpenMP worker. All AO
// batches of a cube contribute to the same field before RI packing begins.
struct Derivative : Workspace {
  using Workspace::Workspace;
  const Coefficients *coeff = nullptr;
  DerivativeBuffers buffers;
  DerivativeDeviceView device;
  int width = 0;
  size_t images = 0;
  bool has_field = false;
  std::vector<int> rows;
  std::vector<double> host;

  // A and B have room for the larger of the AO and RI panels. The product
  // must fit either four AO components or one field per image.
  bool layout(Layout &plan, size_t n) {
    auto &v = device;
    const auto &c = coeff->config;
    const size_t size = size_t(v.nl) * v.ng;
    const size_t a = v.ng * std::max(4 * size_t(c.nao), size_t(c.np));
    const size_t b = size_t(v.nl) * std::max(c.nao, c.np);
    const size_t fields = std::max(size_t(4), n);
    // Keep the original panel limits, checking before scaling by the width.
    if (std::max(a, b) > INT_MAX / n || size > INT_MAX / fields)
      return false;
    const size_t records = n * (size_t(v.nl) + 2);
    if (!plan.add(v.jobs, records) || !plan.add(v.a, n * a) ||
        !plan.add(v.b, n * b) || !plan.add(v.products, fields * size) ||
        !plan.add(v.f, size) || !plan.add(v.grad, 3 * size) ||
        !plan.add(v.u, size) || !plan.add(v.terms, 3 * n) ||
        !plan.add(v.forces, 3 * images))
      return false;
    if (plan.workspace) {
      rows.resize(records);
      host.resize(n * a);
    }
    return true;
  }

  int *append(int k, int image) {
    const int nl = device.nl;
    int *job = rows.data() + size_t(device.count) * (nl + 2);
    std::fill_n(job, nl, -1);
    job[nl] = k;
    job[nl + 1] = image;
    return job;
  }

  void flush(bool ao) {
    auto &v = device;
    const int count = v.count;
    if (!count)
      return;
    const int nl = v.nl, ng = v.ng, size = nl * ng;
    v.k = ao ? coeff->config.nao : coeff->config.np;
    v.coeff = ao ? coeff->ao : coeff->ri;
    offloadMemcpyAsyncHtoD(v.jobs, rows.data(),
                           size_t(count) * (nl + 2) * sizeof(int), stream);
    offloadMemcpyAsyncHtoD(
        v.a, host.data(),
        size_t(count) * v.k * ng * (ao ? 4 : 1) * sizeof(double), stream);
    dim3 grid((size_t(v.k) * nl + threads - 1) / threads, count);
    gather_rows<<<grid, threads, 0, stream>>>(v);
    OFFLOAD_CHECK(offloadGetLastError());
    if (ao) {
      // Stacking the values and three derivatives evaluates f and grad f
      // with a single product over the AO columns of all images.
      offload_blasDgemm(blas, OFFLOAD_BLAS_OP_N, OFFLOAD_BLAS_OP_T, 4 * ng, nl,
                        count * v.k, &one, v.a, 4 * ng, v.b, nl,
                        has_field ? &one : &zero, v.products, 4 * ng);
      has_field = true;
    } else {
      offload_blasDgemmStridedBatched(
          blas, OFFLOAD_BLAS_OP_N, OFFLOAD_BLAS_OP_T, ng, nl, v.k, &one, v.a,
          ng, size_t(ng) * v.k, v.b, nl, size_t(nl) * v.k, &zero, v.products,
          ng, size, count);
      // Three centre derivatives per image, before summing the potentials.
      offload_blasDgemm(blas, OFFLOAD_BLAS_OP_N, OFFLOAD_BLAS_OP_N, 3, count,
                        size, &one, v.grad, 3, v.products, size, &zero, v.terms,
                        3);
      const int n = std::max(size, 3 * count);
      accumulate<<<(n + threads - 1) / threads, threads, 0, stream>>>(v);
      OFFLOAD_CHECK(offloadGetLastError());
    }
    offloadStreamSynchronize(stream);
    v.count = 0;
  }
};
} // namespace

// Upload before entering OpenMP. The packed row maps store signed offsets.
extern "C" Coefficients *
ri_rs_dlp_coefficients(const DerivativeConfig *config) {
  const auto &c = *config;
  if (!c.na || !c.nb || c.na > INT_MAX || c.nb > INT_MAX ||
      c.na + c.nb > c.budget / sizeof(double))
    return nullptr;
  std::unique_ptr<Coefficients> s(new Coefficients(c.budget, false));
  s->config = c;
  if (!s->allocate(s->ao, c.na) || !s->allocate(s->ri, c.nb))
    return nullptr;
  offloadMemcpyAsyncHtoD(s->ao, c.ao, c.na * sizeof(double), s->stream);
  offloadMemcpyAsyncHtoD(s->ri, c.ri, c.nb * sizeof(double), s->stream);
  offloadStreamSynchronize(s->stream);
  return s.release();
}

// The parallel region has joined and all worker streams have completed.
extern "C" void ri_rs_dlp_free_coefficients(Coefficients *s) { delete s; }

// Share the remaining rank budget equally. A worker can fall back to CPU
// independently if even a single image does not fit.
extern "C" Derivative *ri_rs_dlp_derivative(const Coefficients *coeff,
                                            const DerivativeBuffers *buffers) {
  if (!coeff)
    return nullptr;
  const auto &c = coeff->config;
  const size_t images = size_t(c.ncells) * c.natoms;
  if (c.workers <= 0 || c.nl <= 0 || c.ng <= 0 || c.nao <= 0 || c.np <= 0 ||
      !images || images > INT_MAX / 3)
    return nullptr;
  std::unique_ptr<Derivative> s(new Derivative(coeff->left / c.workers));
  s->coeff = coeff;
  s->buffers = *buffers;
  s->images = images;
  s->device.nl = c.nl;
  s->device.ng = c.ng;
  s->device.factor = c.factor;
  for (s->width = 16; s->width > 0; --s->width) {
    Layout plan;
    if (s->layout(plan, s->width) && plan.bytes <= s->left)
      break;
  }
  Layout device{s.get()};
  if (!s->width || !s->layout(device, s->width))
    return nullptr;
  offloadMemsetAsync(s->device.forces, 0, 3 * images * sizeof(double),
                     s->stream);
  return s.release();
}

// Stack values and Cartesian gradients, padding partial cubes with zero.
extern "C" void ri_rs_dlp_add_ao(Derivative *s, const AOJob *job) {
  const auto &c = s->coeff->config;
  const int n = job->npoints, k = job->nao;
  int *offsets = s->append(k, 0);
  const int *rows = c.rows_of + (job->first_k - 1);
  for (int r = 0; r < job->nrows; ++r)
    offsets[rows[r] - c.first_l] = job->offset + size_t(r) * k;
  const size_t stride = 4 * size_t(c.ng);
  double *a = s->host.data() + size_t(s->device.count) * c.nao * stride;
  if (n < c.ng || k < c.nao)
    std::fill_n(a, c.nao * stride, 0);
  for (int mu = 0; mu < k; ++mu, a += stride) {
    std::copy_n(s->buffers.values + size_t(mu) * n, n, a);
    std::copy_n(s->buffers.gradients + size_t(mu) * 3 * n, 3 * n, a + c.ng);
  }
  if (++s->device.count == s->width)
    s->flush(true);
}

// Complete the AO contraction and clear U for this cube's RI images.
extern "C" void ri_rs_dlp_gradient(Derivative *s, double *field) {
  s->flush(true);
  s->has_field = false;
  const auto &v = s->device;
  const int size = v.ng * v.nl;
  weight_gradient<<<(size + threads - 1) / threads, threads, 0, s->stream>>>(v);
  OFFLOAD_CHECK(offloadGetLastError());
  offloadMemsetAsync(v.u, 0, size * sizeof(double), s->stream);
  offloadMemcpyAsyncDtoH(field, v.f, size * sizeof(double), s->stream);
  offloadStreamSynchronize(s->stream);
}

// Map selected rows to B(T) offsets and expand screened points back into
// the full cube. Only the packed coefficient offsets are zero-based.
extern "C" void ri_rs_dlp_add_ri(Derivative *s, const RIJob *job) {
  const auto &c = s->coeff->config;
  const auto &b = s->buffers;
  const int atom = job->atom - 1;
  const int image = job->cell - 1 + atom * c.ncells;
  const int k = job->np, n = job->npoints;
  const int start =
      c.entry_start[size_t(atom) * c.entry_stride + c.first_l - 1];
  int *offsets = s->append(k, image);
  for (int r = 0; r < job->nrows; ++r) {
    const int j = b.selected_rows[r] - 1;
    offsets[c.cell_row[j] - c.first_l] =
        c.lattice_value_start[atom] + size_t(c.cell_entry[j] - start) * k;
  }
  double *a = s->host.data() + size_t(s->device.count) * c.np * c.ng;
  if (n == c.ng && k == c.np) {
    std::copy_n(b.potential, size_t(k) * n, a);
  } else {
    std::fill_n(a, size_t(c.np) * c.ng, 0);
    for (int p = 0; p < k; ++p)
      for (int g = 0; g < n; ++g)
        a[size_t(p) * c.ng + b.selected_points[g] - 1] =
            b.potential[size_t(p) * c.ng + g];
  }
  if (++s->device.count == s->width)
    s->flush(false);
}

// Return U for the host contractions with the AO derivatives.
extern "C" void ri_rs_dlp_potential(Derivative *s, double *u) {
  s->flush(false);
  const auto &v = s->device;
  offloadMemcpyAsyncDtoH(u, v.u, size_t(v.ng) * v.nl * sizeof(double),
                         s->stream);
  offloadStreamSynchronize(s->stream);
}

// Fortran reduces each worker's per-image forces and forms the virial.
extern "C" void ri_rs_dlp_derivative_finish(Derivative *s, double *terms) {
  offloadMemcpyAsyncDtoH(terms, s->device.forces,
                         3 * s->images * sizeof(double), s->stream);
  offloadStreamSynchronize(s->stream);
  delete s;
}
