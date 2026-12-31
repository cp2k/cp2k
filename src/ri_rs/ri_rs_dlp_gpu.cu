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
#include <climits>
#include <cstdint>
#include <memory>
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

namespace {
// The derivative path keeps coefficients, basis tables and row maps read-only
// across all workers. C descriptors mirror ri_rs_dlp_gpu.F.
struct DerivativeConfig {
  int workers = 0, nl = 0, ng = 0, nimages = 0;
  size_t budget = 0, na = 0, nb = 0;
  double factor = 0, threshold = 0;
  const double *ao = nullptr, *grad = nullptr, *ri = nullptr;
};

// Nonzero Cartesian monomials of an AO, or a primitive row of the RI
// transformation. table is an offset in the Fortran radial moment array.
struct Term {
  int power[3] = {}, table = 0;
  double alpha = 0, weight = 0;
};

struct Basis {
  int nao = 0, np = 0, nraw = 0, nterms = 0, nodes = 0, stride = 0;
  size_t nmoments = 0;
  double cutoff = 0, bound = 0, decay = 0, omega = 0;
  int *first = nullptr;
  Term *ao = nullptr, *ri = nullptr;
  double *nodes_x = nullptr, *moments = nullptr, *transform = nullptr;
};

// One column of offsets per image. A negative offset denotes an absent row.
struct ImageSet {
  int count = 0, first = 0;
  const double *centers = nullptr;
  const int *offsets = nullptr;
};

struct Image {
  double center[3] = {};
  int force = 0;
  const int *rows = nullptr;
};

struct Cube {
  int npoints = 0;
  double center[3] = {}, radius = 0;
  const double *points = nullptr;
};

// Each atom has one basis, a contiguous list of AO images and another of
// RI images. Device image indices are compact even for sparse lattice rows.
struct Atom {
  Basis basis;
  int first_ao = 0, first_ri = 0, end = 0;
};

struct Coefficients : Workspace {
  using Workspace::Workspace;
  DerivativeConfig config;
  std::vector<Atom> atoms;
  std::vector<Image> images;
  Image *device_images = nullptr;
  Basis *device_basis = nullptr;
  double *ao = nullptr, *grad = nullptr, *ri = nullptr;
  int nao = 0, np = 0, nraw = 0;

  template <typename T> bool upload(T *&dst, const T *src, size_t n) {
    if (!allocate(dst, n))
      return false;
    offloadMemcpyAsyncHtoD(dst, src, n * sizeof(T), stream);
    return true;
  }

  bool append(const ImageSet &set) {
    if (!set.count)
      return true;
    int *rows = nullptr;
    if (!upload(rows, set.offsets, size_t(set.count) * config.nl))
      return false;
    for (int i = 0; i < set.count; ++i) {
      Image image;
      std::copy_n(set.centers + 3 * i, 3, image.center);
      image.force = set.first + i;
      image.rows = rows + size_t(i) * config.nl;
      images.push_back(image);
    }
    return true;
  }
};

// Each OpenMP worker owns one stream. The force array contains the AO and
// RI image terms followed by the contributions at the interpolation points.
struct DerivativeDeviceView {
  int nl = 0, ng = 0, count = 0, first = 0;
  double factor = 0, threshold = 0;
  const double *ao = nullptr, *grad_ao = nullptr, *ri = nullptr;
  const Image *images = nullptr;
  const Basis *basis = nullptr;
  Cube cube;
  int *selected = nullptr;
  double *points = nullptr, *a = nullptr, *b = nullptr, *products = nullptr;
  double *f = nullptr, *grad = nullptr, *u = nullptr, *terms = nullptr;
  double *forces = nullptr, *grid = nullptr, *row_max = nullptr;
  double *peak = nullptr, *scale = nullptr;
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

// Explicit lattice images use the same Cartesian contraction and cutoff as
// evaluate_ao_basis_on_grid. Stack phi and its gradients for one GEMM.
__global__ void evaluate_ao(DerivativeDeviceView v) {
  const int j = blockIdx.y, id = v.selected[j];
  const auto &basis = v.basis[id];
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= v.ng * basis.nao)
    return;
  const int g = i % v.ng, mu = i / v.ng;
  double r[3], value = 0, grad[3] = {};
  const double r2 =
      g < v.cube.npoints
          ? relative_position(v.points + 3 * g, v.images[id].center, r)
          : 0;
  if (g < v.cube.npoints && r2 <= basis.cutoff) {
    for (int k = basis.first[mu]; k < basis.first[mu + 1]; ++k) {
      const Term &t = basis.ao[k];
      const double p = monomial(t, r), e = exp(-t.alpha * r2);
      value += t.weight * p * e;
      for (int d = 0; d < 3; ++d) {
        const double dp = t.power[d] ? t.power[d] * monomial(t, r, d) : 0;
        grad[d] += t.weight * e * (dp - 2 * t.alpha * r[d] * p);
      }
    }
  }
  double *column = v.a + 4 * size_t(v.ng) * (j * basis.nao + mu);
  column[g] = value;
  for (int d = 0; d < 3; ++d)
    column[v.ng + 3 * g + d] = grad[d];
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
      const int mid = (lo + hi) / 2;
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

// The host has already combined the spherical coefficients and selection
// into the primitive-to-RI transformation. Screen before interpolation.
__global__ void evaluate_ri(DerivativeDeviceView v) {
  const int j = blockIdx.y, id = v.selected[j];
  const auto &b = v.basis[id];
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= v.ng * b.nraw)
    return;
  const int g = i % v.ng;
  double r[3], value = 0;
  const double r2 =
      g < v.cube.npoints
          ? relative_position(v.points + 3 * g, v.images[id].center, r)
          : 0;
  if (g < v.cube.npoints && v.peak[id] * exp(-b.decay * r2) > v.threshold) {
    const Term &t = b.ri[i / v.ng];
    value = radial(b, t, r2) * monomial(t, r);
  }
  v.products[size_t(j) * v.ng * b.nraw + i] = value;
}

template <bool ao> __global__ void gather_rows(DerivativeDeviceView v) {
  const int j = blockIdx.y, id = v.selected[j];
  const int k = ao ? v.basis[id].nao : v.basis[id].np;
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= k * v.nl)
    return;
  const int l = i % v.nl, offset = v.images[id].rows[l];
  const bool active = ao || v.row_max[l] * v.scale[id] > v.threshold;
  v.b[size_t(j) * k * v.nl + i] =
      offset >= 0 && active ? (ao ? v.ao : v.ri)[size_t(offset) + i / v.nl] : 0;
}

__device__ double block_max(double x) {
  __shared__ double values[threads];
  values[threadIdx.x] = x;
  __syncthreads();
  for (int n = threads / 2; n > 0; n /= 2) {
    if (threadIdx.x < n)
      values[threadIdx.x] = fmax(values[threadIdx.x], values[threadIdx.x + n]);
    __syncthreads();
  }
  return values[0];
}

// Weight the gradient once, retaining the unweighted row maxima for screening.
__global__ void weight_gradient(DerivativeDeviceView v) {
  const int l = blockIdx.x;
  const double *column = v.products + 4 * size_t(l) * v.ng;
  double peak = 0;
  for (int g = threadIdx.x; g < v.ng; g += threads) {
    const int i = l * v.ng + g;
    peak = fmax(peak, column[g] * column[g]);
    v.f[i] = v.factor * column[g];
    v.u[i] = 0;
    for (int d = 0; d < 3; ++d)
      v.grad[3 * size_t(i) + d] = v.f[i] * column[v.ng + 3 * g + d];
  }
  peak = block_max(peak);
  if (!threadIdx.x)
    v.row_max[l] = peak;
}

// One block per RI centre finds the largest field among its lattice rows.
__global__ void screen_ri(DerivativeDeviceView v) {
  const int id = v.first + blockIdx.x;
  const auto &b = v.basis[id];
  const auto &image = v.images[id];
  double r[3], peak = 0;
  const double r2 = relative_position(v.cube.center, image.center, r);
  const double d = fmax(0.0, sqrt(r2) - v.cube.radius);
  const double scale = b.bound * exp(-b.decay * d * d);
  for (int l = threadIdx.x; l < v.nl; l += threads)
    if (image.rows[l] >= 0)
      peak = fmax(peak, v.row_max[l]);
  peak = block_max(peak);
  if (!threadIdx.x) {
    v.scale[id] = scale;
    v.peak[id] = peak * scale > v.threshold ? peak * b.bound : 0;
  }
}

// Sum U in lattice order. An image occurs at most once in a cube.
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
    const int image = v.images[v.selected[i / 3]].force;
    v.forces[3 * size_t(image) + i % 3] += v.terms[i];
  }
}

__global__ void weight_potential(DerivativeDeviceView v) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < v.nl * v.ng)
    v.u[i] *= v.f[i];
}

// X(l,mu) is contracted with the gradients at the interpolation points.
// Each grid row has a single writer, independent of the image batch width.
__global__ void grid_terms(DerivativeDeviceView v) {
  const int l = blockIdx.x * blockDim.x + threadIdx.x;
  if (l >= v.nl)
    return;
  for (int j = 0; j < v.count; ++j) {
    const int id = v.selected[j], k = v.basis[id].nao;
    const int offset = v.images[id].rows[l];
    double term[3] = {};
    if (offset >= 0) {
      for (int mu = 0; mu < k; ++mu) {
        const double x = v.b[size_t(j * k + mu) * v.nl + l];
        for (int d = 0; d < 3; ++d)
          term[d] += x * v.grad_ao[3 * size_t(offset + mu) + d];
      }
    }
    for (int d = 0; d < 3; ++d) {
      v.grid[3 * l + d] += term[d];
      v.terms[3 * (size_t(j) * v.nl + l) + d] = term[d];
    }
  }
}

// The image centre receives both the opposite grid term and -grad(phi).Y.
__global__ void centre_terms(DerivativeDeviceView v) {
  const int j = blockIdx.x, id = v.selected[j], n = v.ng * v.basis[id].nao;
  const int d = blockIdx.y;
  double sum = 0;
  for (int i = threadIdx.x; i < n; i += threads) {
    const int g = i % v.ng;
    const size_t q = size_t(j) * n + i;
    sum += v.products[q] * v.a[4 * (q - g) + v.ng + 3 * g + d];
  }
  for (int l = threadIdx.x; l < v.nl; l += threads)
    sum += v.terms[3 * (size_t(j) * v.nl + l) + d];
  __shared__ double partial[threads];
  partial[threadIdx.x] = sum;
  __syncthreads();
  for (int stride = threads / 2; stride; stride /= 2) {
    if (threadIdx.x < stride)
      partial[threadIdx.x] += partial[threadIdx.x + stride];
    __syncthreads();
  }
  if (!threadIdx.x)
    v.forces[3 * v.images[id].force + d] -= partial[0];
}

enum class Stage { field, potential, adjoint };

struct Derivative : Workspace {
  using Workspace::Workspace;
  const Coefficients *coeff = nullptr;
  DerivativeDeviceView v;
  int width = 0;
  std::vector<int> selected;
  std::vector<double> peak;

  // The largest panel determines the width. Reuse the product buffer for
  // the field, primitive RI values, screened products and adjoint Y.
  bool layout(Layout &plan, size_t n) {
    const auto &c = coeff->config;
    const size_t size = size_t(v.nl) * v.ng;
    const size_t a = v.ng * std::max(4 * size_t(coeff->nao), size_t(coeff->np));
    const size_t b = size_t(v.nl) * std::max(coeff->nao, coeff->np);
    const size_t raw = size_t(v.ng) * coeff->nraw;
    if (std::max({a, b, raw, size}) > INT_MAX / n || size > INT_MAX / 4)
      return false;
    const size_t product = std::max({4 * size, n * size, n * raw, n * a / 4});
    return plan.add(v.selected, n) && plan.add(v.points, 3 * size_t(v.ng)) &&
           plan.add(v.a, n * a) && plan.add(v.b, n * b) &&
           plan.add(v.products, product) && plan.add(v.f, size) &&
           plan.add(v.grad, 3 * size) && plan.add(v.u, size) &&
           plan.add(v.row_max, v.nl) && plan.add(v.peak, peak.size()) &&
           plan.add(v.scale, peak.size()) && plan.add(v.terms, 3 * n * v.nl) &&
           plan.add(v.forces, 3 * (size_t(c.nimages) + v.nl));
  }

  void contract(Stage stage, const Basis &basis, bool add) {
    const int nl = v.nl, ng = v.ng, size = nl * ng;
    const int count = v.count;
    const bool ri = stage == Stage::potential;
    const int k = ri ? basis.np : basis.nao;
    const auto grid = [count](int n) {
      return dim3((size_t(n) + threads - 1) / threads, count);
    };
    offloadMemcpyAsyncHtoD(v.selected, selected.data(), count * sizeof(int),
                           stream);
    if (ri) {
      const int raw = basis.nraw;
      evaluate_ri<<<grid(ng * raw), threads, 0, stream>>>(v);
      // All images in a panel use the same atomic selection matrix.
      offload_blasDgemmStridedBatched(blas, OFFLOAD_BLAS_OP_N,
                                      OFFLOAD_BLAS_OP_N, ng, k, raw, &one,
                                      v.products, ng, ng * raw, basis.transform,
                                      raw, 0, &zero, v.a, ng, ng * k, count);
      gather_rows<false><<<grid(nl * k), threads, 0, stream>>>(v);
      offload_blasDgemmStridedBatched(
          blas, OFFLOAD_BLAS_OP_N, OFFLOAD_BLAS_OP_T, ng, nl, k, &one, v.a, ng,
          ng * k, v.b, nl, nl * k, &zero, v.products, ng, size, count);
      offload_blasDgemm(blas, OFFLOAD_BLAS_OP_N, OFFLOAD_BLAS_OP_N, 3, count,
                        size, &one, v.grad, 3, v.products, size, &zero, v.terms,
                        3);
      const int n = std::max(size, 3 * count);
      accumulate<<<(n + threads - 1) / threads, threads, 0, stream>>>(v);
    } else {
      evaluate_ao<<<grid(ng * k), threads, 0, stream>>>(v);
      gather_rows<true><<<grid(nl * k), threads, 0, stream>>>(v);
      if (stage == Stage::field) {
        offload_blasDgemm(blas, OFFLOAD_BLAS_OP_N, OFFLOAD_BLAS_OP_T, 4 * ng,
                          nl, count * k, &one, v.a, 4 * ng, v.b, nl,
                          add ? &one : &zero, v.products, 4 * ng);
      } else {
        // Y = K phi(l), then overwrite the gathered coefficients by X = K^T
        // phi(g).
        offload_blasDgemm(blas, OFFLOAD_BLAS_OP_N, OFFLOAD_BLAS_OP_N, ng,
                          count * k, nl, &one, v.u, ng, v.b, nl, &zero,
                          v.products, ng);
        offload_blasDgemm(blas, OFFLOAD_BLAS_OP_T, OFFLOAD_BLAS_OP_N, nl,
                          count * k, ng, &one, v.u, ng, v.a, 4 * ng, &zero, v.b,
                          nl);
        grid_terms<<<(nl + threads - 1) / threads, threads, 0, stream>>>(v);
        centre_terms<<<dim3(count, 3), threads, 0, stream>>>(v);
      }
    }
    OFFLOAD_CHECK(offloadGetLastError());
  }

  // The small pageable list is staged by the runtime before it is reused.
  // Only active centres enter the dense products, in their original order.
  bool visit(Stage stage) {
    bool any = false;
    const bool ri = stage == Stage::potential;
    for (const auto &atom : coeff->atoms) {
      const int begin = ri ? atom.first_ri : atom.first_ao;
      const int end = ri ? atom.end : atom.first_ri;
      v.count = 0;
      for (int i = begin; i < end; ++i) {
        if (ri) {
          if (!peak[i])
            continue;
        } else {
          double r2 = 0;
          for (int d = 0; d < 3; ++d) {
            const double x = coeff->images[i].center[d] - v.cube.center[d];
            r2 += x * x;
          }
          if (sqrt(r2) > sqrt(atom.basis.cutoff) + v.cube.radius)
            continue;
        }
        selected[v.count++] = i;
        if (v.count == width) {
          contract(stage, atom.basis, any);
          v.count = 0;
          any = true;
        }
      }
      if (v.count) {
        contract(stage, atom.basis, any);
        any = true;
      }
    }
    return any;
  }
};
} // namespace

// Shared, immutable coefficients are uploaded before entering OpenMP.
extern "C" Coefficients *
ri_rs_dlp_coefficients(const DerivativeConfig *config) {
  const auto &c = *config;
  if (!c.na || !c.nb || c.na > INT_MAX || c.nb > INT_MAX || !c.budget ||
      c.nl <= 0 || c.ng <= 0 || c.workers <= 0 || c.nimages <= 0 ||
      c.nl > INT_MAX / 3 - c.nimages ||
      c.na * 4 + c.nb > c.budget / sizeof(double))
    return nullptr;
  std::unique_ptr<Coefficients> s(new Coefficients(c.budget, false));
  s->config = c;
  if (!s->upload(s->ao, c.ao, c.na) || !s->upload(s->grad, c.grad, 3 * c.na) ||
      !s->upload(s->ri, c.ri, c.nb))
    return nullptr;
  offloadStreamSynchronize(s->stream);
  return s.release();
}

// Copy the atom's compact basis and image maps while Fortran still owns them.
extern "C" bool ri_rs_dlp_basis(Coefficients *s, const Basis *host,
                                const ImageSet *ao, const ImageSet *ri) {
  Atom atom;
  Basis &b = atom.basis;
  b = *host;
  if (b.nao <= 0 || b.np <= 0 || b.nraw <= 0 || b.nodes < 2 ||
      !s->upload(b.first, host->first, b.nao + 1) ||
      !s->upload(b.ao, host->ao, b.nterms) ||
      !s->upload(b.ri, host->ri, b.nraw) ||
      !s->upload(b.nodes_x, host->nodes_x, b.nodes) ||
      !s->upload(b.moments, host->moments, b.nmoments) ||
      !s->upload(b.transform, host->transform, size_t(b.nraw) * b.np))
    return false;
  atom.first_ao = s->images.size();
  if (!s->append(*ao))
    return false;
  atom.first_ri = s->images.size();
  if (!s->append(*ri))
    return false;
  atom.end = s->images.size();
  s->atoms.push_back(atom);
  s->nao = std::max(s->nao, b.nao);
  s->np = std::max(s->np, b.np);
  s->nraw = std::max(s->nraw, b.nraw);
  offloadStreamSynchronize(s->stream);
  return true;
}

// All workers use the same packed image list and atom descriptors.
extern "C" bool ri_rs_dlp_ready(Coefficients *s) {
  std::vector<Basis> basis;
  for (const auto &atom : s->atoms)
    basis.insert(basis.end(), atom.end - atom.first_ao, atom.basis);
  if (basis.empty() || basis.size() > INT_MAX ||
      !s->upload(s->device_images, s->images.data(), s->images.size()) ||
      !s->upload(s->device_basis, basis.data(), basis.size()))
    return false;
  offloadStreamSynchronize(s->stream);
  return true;
}

// Each worker can independently fall back if one image does not fit.
extern "C" Derivative *ri_rs_dlp_derivative(const Coefficients *coeff) {
  if (!coeff)
    return nullptr;
  const auto &c = coeff->config;
  std::unique_ptr<Derivative> s(new Derivative(coeff->left / c.workers));
  s->coeff = coeff;
  auto &v = s->v;
  v.nl = c.nl;
  v.ng = c.ng;
  v.factor = c.factor;
  v.threshold = c.threshold;
  v.ao = coeff->ao;
  v.grad_ao = coeff->grad;
  v.ri = coeff->ri;
  v.images = coeff->device_images;
  v.basis = coeff->device_basis;
  s->peak.resize(coeff->images.size());
  for (s->width = 16; s->width; --s->width) {
    Layout plan;
    if (s->layout(plan, s->width) && plan.bytes <= s->left)
      break;
  }
  Layout device{s.get()};
  if (!s->width || !s->layout(device, s->width))
    return nullptr;
  s->selected.resize(s->width);
  v.grid = v.forces + 3 * size_t(c.nimages);
  offloadMemsetAsync(v.forces, 0, 3 * size_t(c.nimages + c.nl) * sizeof(double),
                     s->stream);
  return s.release();
}

// Transfer only the cube coordinates and a list of surviving RI images.
// Neither the field nor the adjoint K leaves the device.
extern "C" bool ri_rs_dlp_cube(Derivative *s, const Cube *cube) {
  auto &v = s->v;
  v.cube = *cube;
  v.cube.points = nullptr;
  const auto stream = s->stream;
  offloadMemcpyAsyncHtoD(v.points, cube->points,
                         3 * size_t(cube->npoints) * sizeof(double), stream);
  if (!s->visit(Stage::field))
    return false;
  weight_gradient<<<v.nl, threads, 0, stream>>>(v);
  for (const auto &atom : s->coeff->atoms) {
    v.first = atom.first_ri;
    if (atom.end > v.first)
      screen_ri<<<atom.end - v.first, threads, 0, stream>>>(v);
  }
  OFFLOAD_CHECK(offloadGetLastError());
  offloadMemcpyAsyncDtoH(s->peak.data(), v.peak,
                         s->peak.size() * sizeof(double), stream);
  offloadStreamSynchronize(stream);
  if (!s->visit(Stage::potential))
    return true;
  const int size = v.ng * v.nl;
  weight_potential<<<(size + threads - 1) / threads, threads, 0, stream>>>(v);
  s->visit(Stage::adjoint);
  return true;
}

// Return only the reduced centre and grid terms for the host virial.
extern "C" void ri_rs_dlp_derivative_finish(Derivative *s, double *terms) {
  const auto &c = s->coeff->config;
  offloadMemcpyAsyncDtoH(terms, s->v.forces,
                         3 * size_t(c.nimages + c.nl) * sizeof(double),
                         s->stream);
  offloadStreamSynchronize(s->stream);
  delete s;
}

// Called after all worker streams have joined, or when setup failed.
extern "C" void ri_rs_dlp_free_coefficients(Coefficients *s) { delete s; }
