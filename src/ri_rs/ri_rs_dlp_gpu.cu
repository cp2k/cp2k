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
#include <memory>
#include <vector>

#if defined(_OMP_H)
#error "OpenMP should not be used in .cu files to accommodate HIP."
#endif

namespace {
constexpr int threads = 256;
constexpr double zero = 0, one = 1;

// One stream per caller. The rank budget is a snapshot: another rank can
// allocate in the meantime, so release partial allocations and fall back.
struct Workspace {
  size_t left;
  std::vector<void *> buffers;
  offloadStream_t stream;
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
    void *ptr;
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

// A record is followed by the active grid rows and the union of quadrature
// points used by those rows. Their indices are one-based as in Fortran.
enum { SLOT, FIRST, NP, ROWS, POINTS, CHANGED, HEADER };
struct Batch : Workspace {
  using Workspace::Workspace;
  int nl, np, ng, slots, width, stride;
  size_t nout, workspace;
  std::atomic<int> count{0};
  std::vector<int> records;
  int *block, *points, *jobs;
  double *field, *bounds, *values, *envelope, *result, *a, *b, *c;
  int nao, ao_slots, *images, resident = 0;
  double *primary, *ao, *left_ao, *right_ao;
  std::vector<int> selected;
};

// Concatenate the active AO images along the contraction dimension. A slice
// can have a tighter mask than the full block. Zero only its omitted columns.
__global__ void gather_ao(int nl, int ng, int nao, int npoint, int slice,
                          int stride, const int *images, const int *points,
                          const double *primary, const double *ao, double *left,
                          double *right) {
  const size_t j = blockIdx.y;
  const int *image = images + j * stride;
  const size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (i < size_t(npoint) * nao) {
    const int g = i % npoint, mu = i / npoint;
    const size_t q = size_t(image[1]) * ng + points[g] - 1;
    left[j * npoint * nao + i] = image[2 + g / slice] ? ao[q * nao + mu] : 0;
  }
  if (i < size_t(nl) * nao)
    right[j * nl * nao + i] = primary[size_t(image[0]) * nl * nao + i];
}

__global__ void square(double *field, size_t size) {
  const size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (i < size)
    field[i] *= field[i];
}

// Each image has its own mask. Gather just its selected rows and columns,
// padding the last rows and points with zero up to the largest image in a
// batch.
__global__ void pack(const int *jobs, int stride, int nl, int np, int ng, int m,
                     int k, int npoint, const int *block, const int *points,
                     const double *field, const double *bounds,
                     const double *values, const double *envelope,
                     double threshold, double *a, double *b) {
  const size_t j = blockIdx.y;
  const int *job = jobs + j * stride;
  const int *rows = job + HEADER;
  const int *cols = rows + nl;
  const size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (i < size_t(m) * k) {
    const int r = i / k, g = i % k;
    double x = 0;
    if (r < job[ROWS] && g < job[POINTS]) {
      const int l = rows[r] - 1, p = cols[g] - 1;
      const size_t q = size_t(ng) * job[SLOT] + points[p] - 1;
      if (bounds[p + size_t(npoint) * block[l]] * envelope[q] > threshold)
        x = field[p + size_t(npoint) * l];
    }
    a[j * m * k + i] = x;
  }
  if (i < size_t(np) * k) {
    const int p = i % np, g = i / np;
    double x = 0;
    if (p < job[NP] && g < job[POINTS]) {
      const size_t q = size_t(ng) * job[SLOT] + points[cols[g] - 1] - 1;
      x = values[q * np + p];
    }
    b[j * np * k + i] = x;
  }
}

// Distinct images in this quadrature block own disjoint output columns.
__global__ void scatter(const int *jobs, int stride, int nl, int np, int m,
                        const double *c, double *result) {
  const size_t j = blockIdx.y;
  const int *job = jobs + j * stride;
  const size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  const int r = i % m, p = i / m;
  if (r < job[ROWS] && p < job[NP])
    result[(size_t(job[FIRST]) + p) * nl + job[HEADER + r] - 1] +=
        c[j * m * np + i];
}

} // namespace

extern "C" Batch *ri_rs_dlp_create(int nl, int np, int ng, int nblocks,
                                   const int *first, const int *indices,
                                   size_t images, int slots, size_t nout,
                                   size_t workspace, size_t budget) {
  if (!budget || !nl || !np || !images || !slots || nout / nl > INT_MAX)
    return nullptr;
  const size_t stride = HEADER + size_t(nl) + ng;
  const size_t entry =
      sizeof(double) * ((size_t(nl) + np) * ng + size_t(nl) * np) +
      sizeof(int) * stride;
  const size_t fixed = sizeof(double) * (nout + ng * (size_t(nl) + nblocks)) +
                       sizeof(int) * (size_t(nl) + ng);
  const size_t slot = sizeof(double) * ng * (size_t(np) + 1);
  if (stride > INT_MAX || entry > workspace ||
      budget < fixed + workspace + slot)
    return nullptr;

  std::unique_ptr<Batch> s(new Batch(budget));
  s->nl = nl;
  s->np = np;
  s->ng = ng;
  s->nout = nout;
  s->workspace = workspace;
  // Cache at most one quadrature block's worth of images. The host slot
  // table spans all lattice translations and can be much larger.
  s->slots =
      std::min({images, size_t(slots), (budget - fixed - workspace) / slot});
  s->width = std::min({size_t(s->slots), workspace / entry, size_t(65535)});
  s->stride = stride;
  if (!s->allocate(s->block, nl) || !s->allocate(s->points, ng) ||
      !s->allocate(s->jobs, stride * s->width) ||
      !s->allocate(s->field, size_t(ng) * nl) ||
      !s->allocate(s->bounds, size_t(ng) * nblocks) ||
      !s->allocate(s->values, size_t(ng) * np * s->slots) ||
      !s->allocate(s->envelope, size_t(ng) * s->slots) ||
      !s->allocate(s->result, nout) ||
      !s->allocate(s->a, size_t(ng) * nl * s->width) ||
      !s->allocate(s->b, size_t(ng) * np * s->width) ||
      !s->allocate(s->c, size_t(nl) * np * s->width))
    return nullptr;
  s->records.resize(stride * s->slots);
  std::vector<int> block(nl);
  for (int i = 0; i < nblocks; ++i)
    for (int j = first[i] - 1; j < first[i + 1] - 1; ++j)
      block[indices[j] - 1] = i;
  offloadMemcpyAsyncHtoD(s->block, block.data(), nl * sizeof(int), s->stream);
  offloadMemsetAsync(s->result, 0, nout * sizeof(double), s->stream);
  offloadStreamSynchronize(s->stream);
  return s.release();
}

extern "C" bool ri_rs_dlp_ao_create(Batch *s, int nao, int count, int slots) {
  const size_t n = std::min(count, slots);
  if (!n || n > 65535 || size_t(nao) * count > INT_MAX / std::max(s->nl, s->ng))
    return false;
  s->nao = nao;
  const size_t l = size_t(nao) * s->nl, g = size_t(nao) * s->ng;
  if (!s->allocate(s->images, n * (2 + s->ng)))
    return false;
  // A translated block can address more distinct cache slots than the
  // number of images in any one product. Budget these separately.
  const size_t scratch = count * l + n * (l + g);
  if (scratch >= s->left / sizeof(double))
    return false;
  const size_t available = s->left / sizeof(double) - scratch;
  s->ao_slots = std::min(
      size_t(slots), std::min(available, s->workspace / sizeof(double)) / g);
  if (!s->ao_slots || !s->allocate(s->primary, scratch + s->ao_slots * g))
    return false;
  s->ao = s->primary + count * l;
  s->left_ao = s->ao + s->ao_slots * g;
  s->right_ao = s->left_ao + n * g;
  return true;
}

extern "C" void ri_rs_dlp_primary(Batch *s, int image, const double *primary) {
  const size_t n = size_t(s->nao) * s->nl;
  offloadMemcpyAsyncHtoD(s->primary + (image - 1) * n, primary,
                         n * sizeof(double), s->stream);
  offloadStreamSynchronize(s->stream);
}

extern "C" bool ri_rs_dlp_field(Batch *s, int count, const int *slots,
                                const int *changed, int npoint,
                                const int *points, int slice, const int *mask,
                                const double *values, double *field,
                                bool local) {
  const int nl = s->nl, ng = s->ng, nao = s->nao;
  const int stride = 2 + (npoint + slice - 1) / slice;
  const auto stream = s->stream;
  s->selected.clear();
  s->resident = 0;
  bool cached = true;
  for (int i = 0; i < count; ++i) {
    if (!slots[i])
      continue;
    if (slots[i] < 0 || slots[i] > s->ao_slots) {
      cached = false;
      continue;
    }
    // Keep slots current even when another image forces a host contraction.
    const int slot = slots[i] - 1;
    if (changed[i]) {
      const size_t offset = size_t(slot) * ng * nao;
      offloadMemcpyAsyncHtoD(s->ao + offset, values + offset,
                             size_t(ng) * nao * sizeof(double), stream);
    }
    s->selected.push_back(i);
    s->selected.push_back(slot);
    for (int j = 0; j < stride - 2; ++j)
      s->selected.push_back(mask[size_t(j) * count + i]);
  }
  const int n = s->selected.size() / stride;
  if (!cached || !n) {
    offloadStreamSynchronize(stream);
    return false;
  }
  offloadMemcpyAsyncHtoD(s->points, points, npoint * sizeof(int), stream);
  offloadMemcpyAsyncHtoD(s->images, s->selected.data(),
                         size_t(n) * stride * sizeof(int), stream);
  dim3 grid((size_t(std::max(npoint, nl)) * nao + threads - 1) / threads, n);
  gather_ao<<<grid, threads, 0, stream>>>(nl, ng, nao, npoint, slice, stride,
                                          s->images, s->points, s->primary,
                                          s->ao, s->left_ao, s->right_ao);
  OFFLOAD_CHECK(offloadGetLastError());
  offload_blasDgemm(s->blas, OFFLOAD_BLAS_OP_N, OFFLOAD_BLAS_OP_T, npoint, nl,
                    n * nao, &one, s->left_ao, npoint, s->right_ao, nl, &zero,
                    s->field, npoint);
  const size_t size = size_t(npoint) * nl;
  square<<<(size + threads - 1) / threads, threads, 0, stream>>>(s->field,
                                                                 size);
  OFFLOAD_CHECK(offloadGetLastError());
  offloadMemcpyAsyncDtoH(field, s->field, size * sizeof(double), stream);
  offloadStreamSynchronize(stream);
  // The host still needs the field for the Fourier charge and screening.
  // Only an unfiltered block from this rank can be reused as is.
  s->resident = local ? npoint : 0;
  return true;
}

// Called from the OpenMP image loop. Each cache slot occurs at most once per
// block because T -> T - copy is injective. Uncached images stay on the CPU.
extern "C" bool ri_rs_dlp_append(Batch *s, int slot, int first, int np,
                                 int nrows, const int *rows, int npoints,
                                 const int *points, int missing) {
  if (slot <= 0 || slot > s->slots)
    return false;
  const int j = s->count.fetch_add(1, std::memory_order_relaxed);
  int *job = s->records.data() + size_t(j) * s->stride;
  job[SLOT] = slot - 1;
  job[FIRST] = first - 1;
  job[NP] = np;
  job[ROWS] = nrows;
  job[POINTS] = npoints;
  job[CHANGED] = missing;
  std::copy_n(rows, nrows, job + HEADER);
  std::copy_n(points, npoints, job + HEADER + s->nl);
  return true;
}

extern "C" void ri_rs_dlp_flush(Batch *s, int npoint, const int *points,
                                const double *field, int nblocks,
                                const double *bounds, const double *values,
                                const double *envelope, double threshold,
                                double weight) {
  const int count = s->count.exchange(0);
  if (!count)
    return;
  const int nl = s->nl, np = s->np, ng = s->ng;
  const auto stream = s->stream;
  offloadMemcpyAsyncHtoD(s->points, points, npoint * sizeof(int), stream);
  if (s->resident != npoint)
    offloadMemcpyAsyncHtoD(s->field, field,
                           size_t(npoint) * nl * sizeof(double), stream);
  offloadMemcpyAsyncHtoD(s->bounds, bounds,
                         size_t(npoint) * nblocks * sizeof(double), stream);
  for (int start = 0; start < count; start += s->width) {
    const int n = std::min(count - start, s->width);
    const int *jobs = s->records.data() + size_t(start) * s->stride;
    int m = 0, k = 0;
    for (int i = 0; i < n; ++i) {
      const int *job = jobs + size_t(i) * s->stride;
      m = std::max(m, job[ROWS]);
      k = std::max(k, job[POINTS]);
      // An unchanged slot is reused across translated quadrature blocks.
      if (job[CHANGED]) {
        const size_t q = size_t(job[SLOT]) * ng;
        offloadMemcpyAsyncHtoD(s->values + q * np, values + q * np,
                               size_t(ng) * np * sizeof(double), stream);
        offloadMemcpyAsyncHtoD(s->envelope + q, envelope + q,
                               ng * sizeof(double), stream);
      }
    }
    if (!m || !k)
      continue;
    offloadMemcpyAsyncHtoD(s->jobs, jobs, size_t(n) * s->stride * sizeof(int),
                           stream);
    dim3 grid((size_t(std::max(m, np)) * k + threads - 1) / threads, n);
    pack<<<grid, threads, 0, stream>>>(
        s->jobs, s->stride, nl, np, ng, m, k, npoint, s->block, s->points,
        s->field, s->bounds, s->values, s->envelope, threshold, s->a, s->b);
    OFFLOAD_CHECK(offloadGetLastError());
    offload_blasDgemmStridedBatched(s->blas, OFFLOAD_BLAS_OP_T,
                                    OFFLOAD_BLAS_OP_T, m, np, k, &weight, s->a,
                                    k, size_t(m) * k, s->b, np, size_t(np) * k,
                                    &zero, s->c, m, size_t(m) * np, n);
    grid.x = (size_t(m) * np + threads - 1) / threads;
    scatter<<<grid, threads, 0, stream>>>(s->jobs, s->stride, nl, np, m, s->c,
                                          s->result);
    OFFLOAD_CHECK(offloadGetLastError());
  }
  offloadStreamSynchronize(stream);
}

extern "C" void ri_rs_dlp_finish(Batch *s, double *output) {
  // Add the device contributions to any uncached images evaluated on the host.
  std::vector<double> panel(size_t(s->nl) * s->np);
  for (size_t i = 0; i < s->nout; i += panel.size()) {
    const size_t n = std::min(panel.size(), s->nout - i);
    offloadMemcpyDtoH(panel.data(), s->result + i, n * sizeof(double));
    for (size_t j = 0; j < n; ++j)
      output[i + j] += panel[j];
  }
  delete s;
}

namespace {
// Read-only coefficients shared by the threads responsible for different
// cubes. The packed row lists are the same ones used by the host DGEMMs.
struct Coefficients : Workspace {
  using Workspace::Workspace;
  double *ao, *ri;
};

// Each record maps a row l to the first of its k coefficients, or -1 for
// a screened row. The two trailing entries give k and the image index.
__global__ void gather_rows(const int *jobs, const double *coeff, int nl, int k,
                            double *b) {
  const size_t j = blockIdx.y;
  const int *job = jobs + j * (nl + 2);
  const size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (i < size_t(k) * nl) {
    const int start = job[i % nl], p = i / nl;
    b[j * k * nl + i] =
        start >= 0 && p < job[nl] ? coeff[size_t(start) + p] : 0;
  }
}

__global__ void weight_gradient(int size, int ng, double factor,
                                const double *products, double *f,
                                double *gradient) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < size) {
    const int g = i % ng;
    const double *column = products + 4 * size_t(i - g);
    f[i] = column[g];
    for (int d = 0; d < 3; ++d)
      gradient[3 * size_t(i) + d] =
          (factor * column[g]) * column[ng + 3 * g + d];
  }
}

// Sum U_l in image order. An image occurs only once in a cube; its centre
// and position are constant, so the force and virial can be added at the end.
__global__ void accumulate(int size, int count, int nl, const int *jobs,
                           const double *products, const double *terms,
                           double *u, double *forces) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < size) {
    double x = u[i];
    for (int j = 0; j < count; ++j)
      x += products[size_t(j) * size + i];
    u[i] = x;
  }
  if (i < 3 * count) {
    const int image = jobs[size_t(i / 3) * (nl + 2) + nl + 1];
    forces[3 * size_t(image) + i % 3] += terms[i];
  }
}

struct Derivative : Workspace {
  using Workspace::Workspace;
  const Coefficients *coeff;
  int nl, ng, nao, np, width, images, count = 0;
  bool first = true;
  int *jobs;
  double *a, *b, *products, *f, *grad, *u, *terms, *forces;
  std::vector<int> rows;
  std::vector<double> host;

  int *append(int k, int image) {
    int *job = rows.data() + size_t(count) * (nl + 2);
    std::fill_n(job, nl, -1);
    job[nl] = k;
    job[nl + 1] = image;
    return job;
  }

  void flush(bool ao) {
    if (!count)
      return;
    const int k = ao ? nao : np;
    const int size = nl * ng;
    offloadMemcpyAsyncHtoD(jobs, rows.data(),
                           size_t(count) * (nl + 2) * sizeof(int), stream);
    offloadMemcpyAsyncHtoD(
        a, host.data(), size_t(count) * k * ng * (ao ? 4 : 1) * sizeof(double),
        stream);
    dim3 grid((size_t(k) * nl + threads - 1) / threads, count);
    gather_rows<<<grid, threads, 0, stream>>>(jobs, ao ? coeff->ao : coeff->ri,
                                              nl, k, b);
    OFFLOAD_CHECK(offloadGetLastError());
    if (ao) {
      // Stacking the values and three derivatives evaluates f and grad f
      // with a single product over the AO columns of all images.
      offload_blasDgemm(blas, OFFLOAD_BLAS_OP_N, OFFLOAD_BLAS_OP_T, 4 * ng, nl,
                        count * k, &one, a, 4 * ng, b, nl, first ? &zero : &one,
                        products, 4 * ng);
      first = false;
    } else {
      offload_blasDgemmStridedBatched(blas, OFFLOAD_BLAS_OP_N,
                                      OFFLOAD_BLAS_OP_T, ng, nl, k, &one, a, ng,
                                      size_t(ng) * k, b, nl, size_t(nl) * k,
                                      &zero, products, ng, size, count);
      // Three centre derivatives per image, before summing the potentials.
      offload_blasDgemm(blas, OFFLOAD_BLAS_OP_N, OFFLOAD_BLAS_OP_N, 3, count,
                        size, &one, grad, 3, products, size, &zero, terms, 3);
      const int n = std::max(size, 3 * count);
      accumulate<<<(n + threads - 1) / threads, threads, 0, stream>>>(
          size, count, nl, jobs, products, terms, u, forces);
      OFFLOAD_CHECK(offloadGetLastError());
    }
    offloadStreamSynchronize(stream);
    count = 0;
  }
};
} // namespace

extern "C" Coefficients *ri_rs_dlp_coefficients(size_t budget, size_t na,
                                                const double *ao, size_t nb,
                                                const double *ri) {
  // The packed row lists store coefficient offsets as signed integers.
  if (!na || !nb || na > size_t(INT_MAX) || nb > size_t(INT_MAX) ||
      na + nb > budget / sizeof(double))
    return nullptr;
  std::unique_ptr<Coefficients> s(new Coefficients(budget, false));
  if (!s->allocate(s->ao, na) || !s->allocate(s->ri, nb))
    return nullptr;
  offloadMemcpyAsyncHtoD(s->ao, ao, na * sizeof(double), s->stream);
  offloadMemcpyAsyncHtoD(s->ri, ri, nb * sizeof(double), s->stream);
  offloadStreamSynchronize(s->stream);
  return s.release();
}

extern "C" void ri_rs_dlp_free_coefficients(Coefficients *s) { delete s; }

extern "C" Derivative *ri_rs_dlp_derivative(const Coefficients *coeff,
                                            int workers, int nl, int ng,
                                            int nao, int np, size_t images) {
  if (!coeff || !nl || !images || images > INT_MAX / 3 || !nao || !np)
    return nullptr;
  const size_t size = size_t(nl) * ng;
  const size_t left = coeff->left / workers;
  // Five fields (f, grad f, U) are live throughout a cube. The product buffer
  // holds either four AO fields or one potential per image in the batch.
  const size_t fixed = (5 * size + 3 * images) * sizeof(double);
  const size_t a = ng * std::max(4 * size_t(nao), size_t(np));
  const size_t b = size_t(nl) * std::max(nao, np);
  const size_t entry =
      (a + b + 3) * sizeof(double) + (size_t(nl) + 2) * sizeof(int);
  int width = 16;
  while (width &&
         fixed + width * entry + std::max(4, width) * size * sizeof(double) >
             left)
    --width;
  if (!width || width * std::max(a, b) > INT_MAX ||
      std::max(4, width) * size > INT_MAX)
    return nullptr;
  std::unique_ptr<Derivative> s(new Derivative(left));
  s->coeff = coeff;
  s->nl = nl;
  s->ng = ng;
  s->nao = nao;
  s->np = np;
  s->width = width;
  s->images = images;
  const size_t records = size_t(width) * (nl + 2);
  if (!s->allocate(s->jobs, records) || !s->allocate(s->a, width * a) ||
      !s->allocate(s->b, width * b) ||
      !s->allocate(s->products, std::max(4, width) * size) ||
      !s->allocate(s->f, size) || !s->allocate(s->grad, 3 * size) ||
      !s->allocate(s->u, size) || !s->allocate(s->terms, 3 * width) ||
      !s->allocate(s->forces, 3 * images))
    return nullptr;
  s->rows.resize(records);
  s->host.resize(width * a);
  offloadMemsetAsync(s->forces, 0, 3 * images * sizeof(double), s->stream);
  return s.release();
}

extern "C" void ri_rs_dlp_add_ao(Derivative *s, int n, int k, int nr, int first,
                                 int offset, const int *rows, const double *val,
                                 const double *grad) {
  int *job = s->append(k, 0);
  for (int r = 0; r < nr; ++r)
    job[rows[r] - first] = offset + size_t(r) * k;
  const size_t stride = 4 * size_t(s->ng);
  double *a = s->host.data() + size_t(s->count) * s->nao * stride;
  if (n < s->ng || k < s->nao)
    std::fill_n(a, s->nao * stride, 0);
  for (int mu = 0; mu < k; ++mu, a += stride) {
    std::copy_n(val + size_t(mu) * n, n, a);
    std::copy_n(grad + size_t(mu) * 3 * n, 3 * n, a + s->ng);
  }
  if (++s->count == s->width)
    s->flush(true);
}

extern "C" void ri_rs_dlp_gradient(Derivative *s, double factor,
                                   double *field) {
  s->flush(true);
  s->first = true;
  const int size = s->ng * s->nl;
  weight_gradient<<<(size + threads - 1) / threads, threads, 0, s->stream>>>(
      size, s->ng, factor, s->products, s->f, s->grad);
  OFFLOAD_CHECK(offloadGetLastError());
  offloadMemsetAsync(s->u, 0, size * sizeof(double), s->stream);
  offloadMemcpyAsyncDtoH(field, s->f, size * sizeof(double), s->stream);
  offloadStreamSynchronize(s->stream);
}

extern "C" void ri_rs_dlp_add_ri(Derivative *s, int image, int k, int nr,
                                 int first, int offset, int start,
                                 const int *selected, const int *rows,
                                 const int *entry, int n, const int *points,
                                 const double *potential) {
  int *job = s->append(k, image - 1);
  for (int r = 0; r < nr; ++r) {
    const int j = selected[r] - 1;
    job[rows[j] - first] = offset + size_t(entry[j] - start) * k;
  }
  double *a = s->host.data() + size_t(s->count) * s->np * s->ng;
  if (n == s->ng && k == s->np) {
    std::copy_n(potential, size_t(k) * n, a);
  } else {
    std::fill_n(a, size_t(s->np) * s->ng, 0);
    for (int p = 0; p < k; ++p)
      for (int g = 0; g < n; ++g)
        a[size_t(p) * s->ng + points[g] - 1] = potential[size_t(p) * s->ng + g];
  }
  if (++s->count == s->width)
    s->flush(false);
}

extern "C" void ri_rs_dlp_potential(Derivative *s, double *u) {
  s->flush(false);
  offloadMemcpyAsyncDtoH(u, s->u, size_t(s->ng) * s->nl * sizeof(double),
                         s->stream);
  offloadStreamSynchronize(s->stream);
}

extern "C" void ri_rs_dlp_derivative_finish(Derivative *s, double *terms) {
  offloadMemcpyAsyncDtoH(terms, s->forces, 3 * s->images * sizeof(double),
                         s->stream);
  offloadStreamSynchronize(s->stream);
  delete s;
}
