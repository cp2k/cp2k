/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2026 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: GPL-2.0-or-later                                 */
/*----------------------------------------------------------------------------*/

#include "../offload/offload_library.h"
#include "../offload/offload_runtime.h"
#include "ecp_gpu.h"
#include <algorithm>
#include <cfloat>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#if defined(__OFFLOAD_CUDA)
#include <cub/block/block_reduce.cuh>
#include <cublas_v2.h>
#include <cuda.h>
namespace gpucub = cub;
#else
#include <hipblas/hipblas.h>
#include <hipcub/block/block_reduce.hpp>
namespace gpucub = hipcub;
#endif

#if defined(_OMP_H)
#error "OpenMP should not be used in .cu files to accommodate HIP."
#endif

namespace {
// The spherical harmonic expansion of a displaced Gaussian carries 4*pi.
// For UPF the host applies this factor after the radial contraction.
constexpr double four_pi = 4.0 * 3.14159265358979323846;
// Match ecp_tail_exponent in semilocal_ecp.F: exp(-80) < 2e-35.
constexpr double gaussian_tail_exponent = 80.0;
// Eight CUDA warps or four 64-lane AMD wavefronts per block.
constexpr int threads = 256;
// Limit grid.y for the gradient reduction. Start a new group at the limit.
constexpr int max_grid_y = 65535;

template <class T> void check_blas(T status) {
  if (status != 0) {
    fprintf(stderr, "Semilocal ECP BLAS call failed (status %d)\n",
            int(status));
    abort();
  }
}

#if defined(__OFFLOAD_CUDA)
using BlasHandle = cublasHandle_t;
constexpr auto op_n = CUBLAS_OP_N, op_t = CUBLAS_OP_T;
constexpr auto dgemm = cublasDgemm;
constexpr auto dgemm_batched = cublasDgemmStridedBatched;
constexpr auto out_of_memory = cudaErrorMemoryAllocation;
#else
using BlasHandle = hipblasHandle_t;
constexpr auto op_n = HIPBLAS_OP_N, op_t = HIPBLAS_OP_T;
constexpr auto dgemm = hipblasDgemm;
constexpr auto dgemm_batched = hipblasDgemmStridedBatched;
constexpr auto out_of_memory = hipErrorOutOfMemory;
#endif

struct Workspace {
  offloadStream_t stream;
  BlasHandle handle;
  int device;
  double *data = nullptr, *host = nullptr;
  size_t capacity = 0, staging = 0;
#if defined(__OFFLOAD_CUDA) && CUDA_VERSION >= 11020
  bool pooled = false;
#endif
  Workspace() {
#if defined(__OFFLOAD_CUDA)
    OFFLOAD_CHECK(cudaGetDevice(&device));
    OFFLOAD_CHECK(cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking));
    check_blas(cublasCreate(&handle));
    check_blas(cublasSetStream(handle, stream));
#if CUDA_VERSION >= 11020
    int available = 0;
    OFFLOAD_CHECK(cudaDeviceGetAttribute(
        &available, cudaDevAttrMemoryPoolsSupported, device));
    pooled = available != 0;
#endif
#else
    OFFLOAD_CHECK(hipGetDevice(&device));
    OFFLOAD_CHECK(hipStreamCreateWithFlags(&stream, hipStreamNonBlocking));
    check_blas(hipblasCreate(&handle));
    check_blas(hipblasSetStream(handle, stream));
#endif
  }
  ~Workspace() {
    clear();
#if defined(__OFFLOAD_CUDA)
    check_blas(cublasDestroy(handle));
#else
    check_blas(hipblasDestroy(handle));
#endif
    offloadStreamDestroy(stream);
  }
  // Unlike offloadMalloc, allow the caller to fall back to the CPU on OOM.
  offloadError_t allocate(double **ptr, size_t bytes) {
#if defined(__OFFLOAD_CUDA)
#if CUDA_VERSION >= 11020
    if (pooled)
      return cudaMallocAsync(ptr, bytes, stream);
#endif
    return cudaMalloc(ptr, bytes);
#else
    return hipMalloc(reinterpret_cast<void **>(ptr), bytes);
#endif
  }
  void release(double *ptr) {
#if defined(__OFFLOAD_CUDA) && CUDA_VERSION >= 11020
    if (pooled) {
      OFFLOAD_CHECK(cudaFreeAsync(ptr, stream));
      return;
    }
#endif
    offloadFree(ptr);
  }
  void clear() {
    if (data)
      release(data);
    std::free(host);
    data = nullptr;
    host = nullptr;
    capacity = staging = 0;
  }
  // The host waits for each batch before recycling the buffers. Registering
  // short-lived staging memory here is more expensive than the copies.
  bool reserve(size_t words, size_t transfer) {
    if (words > capacity) {
      if (data)
        release(data);
      data = nullptr;
      capacity = 0;
      auto status = allocate(&data, words * sizeof(double));
      if (status == out_of_memory) {
        (void)offloadGetLastError();
        return false;
      }
      OFFLOAD_CHECK(status);
      capacity = words;
    }
    if (transfer > staging) {
      std::free(host);
      staging = 0;
      host = static_cast<double *>(std::malloc(transfer * sizeof(double)));
      if (!host)
        return false;
      staging = transfer;
    }
    return true;
  }
};

using Job = cp2k_ecp_job;

// All offsets are measured in doubles, except terms within the final int
// array. Round that array up to a whole double for the next job.
struct Layout {
  size_t rows, square, radial_size, weights, exps, angles, coeff, columns,
      terms, mapping, input;
  explicit Layout(const Job &j) {
    rows = j.compact ? j.compact : size_t(j.nr) * j.nh;
    square = size_t(j.k) * j.k;
    radial_size = size_t(j.np) * j.nr * (j.order + 1);
    weights = j.nr;
    exps = weights + j.nweights;
    angles = exps + 2 * size_t(j.np);
    coeff = angles + j.nangle;
    columns = coeff + 4 * size_t(j.nterm);
    terms = j.k + 1;
    mapping = terms + 4 * size_t(j.nterm);
    const size_t bytes = (mapping + j.compact) * sizeof(int);
    input = columns + (bytes + sizeof(double) - 1) / sizeof(double);
  }

  void pack(double *dst, const Job &j) const {
    std::memcpy(dst, j.nodes, weights * sizeof(double));
    if (j.weights)
      std::memcpy(dst + weights, j.weights, j.nweights * sizeof(double));
    std::memcpy(dst + exps, j.exps, (angles - exps) * sizeof(double));
    std::memcpy(dst + angles, j.angles, (coeff - angles) * sizeof(double));
    std::memcpy(dst + coeff, j.coeff, (columns - coeff) * sizeof(double));
    auto col = reinterpret_cast<int *>(dst + columns);
    std::memcpy(col, j.columns, terms * sizeof(int));
    std::memcpy(col + terms, j.terms, (mapping - terms) * sizeof(int));
    if (j.compact)
      std::memcpy(col + mapping, j.row_map, j.compact * sizeof(int));
  }
};

thread_local Workspace *active = nullptr;

Workspace &workspace() {
  offload_activate_chosen_device();
  static thread_local Workspace work;
  active = &work;
  return work;
}

// exp[-z(r-d)^2] exp(-t) i_l(t), t=2*z*r*d. Match bessel_sequence in
// upf_projector_integrals.F. The first large-t correction scales as
// l(l+1)/(2t). Avoid upward cancellation below t=6 and switch to upward
// recurrence by t=600, before exp(-t) underflows. DBL_EPSILON terminates
// each series at double-precision relative roundoff.
template <bool semilocal>
__global__ void radial(double *out, int np, int nr, int order, const double *r,
                       const double *zeta) {
  int id = blockDim.x * blockIdx.x + threadIdx.x;
  if (id >= np * nr)
    return;
  int p = id / nr, q = id % nr;
  double z = zeta[2 * p], d = zeta[2 * p + 1], e = z * (r[q] - d) * (r[q] - d);
  double t = 2 * z * r[q] * d;
  double fac = (z <= 0 || (semilocal && e > gaussian_tail_exponent))
                   ? 0
                   : (semilocal ? four_pi : 1.) * exp(-e);
  double *f = out + p * nr * (order + 1) + q;
  if (fac == 0 || t == 0) {
    for (int l = 0; l <= order; l++)
      f[nr * l] = l == 0 ? fac : 0;
  } else if (t < fmin(600., fmax(6., 0.5 * order * (order + 1)))) {
    double seed = exp(-t);
    // Near zero the highest seed t^l/(2l+1)!! can underflow. Use
    // independent series below 1e-10 through l=24 and below 1e-4 above it.
    if (order >= 2 && t >= (order <= 24 ? 1.e-10 : 1.e-4)) {
      for (int l = 0; l < order; ++l)
        seed *= t / (2 * l + 3);
      double term = seed, high = seed, low = seed * (2 * order + 1);
      for (int k = 1; term > high * DBL_EPSILON; ++k) {
        term *= t * t / (2 * k * (2 * order + 2 * k + 1));
        high += term;
        low += term * (2 * order + 2 * k + 1);
      }
      const double inv = 1. / t;
      low *= inv;
      f[nr * order] = fac * high;
      f[nr * (order - 1)] = fac * low;
      for (int l = order - 1; l > 0; --l) {
        double next = high + (2 * l + 1) * inv * low;
        f[nr * (l - 1)] = fac * next;
        high = low;
        low = next;
      }
      return;
    }
    for (int l = 0; l <= order; l++) {
      double term = seed, s = seed;
      for (int k = 1; term > s * DBL_EPSILON; k++) {
        term *= t * t / (2 * k * (2 * l + 2 * k + 1));
        s += term;
      }
      f[nr * l] = fac * s;
      seed *= t / (2 * l + 3);
    }
  } else {
    double inv = 1. / t, u = exp(-2 * t), p0 = (1 - u) * 0.5 * inv,
           p1 = ((1 + u) * 0.5 - p0) * inv;
    f[0] = fac * p0;
    if (order)
      f[nr] = fac * p1;
    for (int l = 1; l < order; l++) {
      double p2 = p0 - (2 * l + 1) * inv * p1;
      f[(l + 1) * nr] = fac * p2;
      p0 = p1;
      p1 = p2;
    }
  }
}

// Consecutive rows vary in radius, then (l,m). Every column is one
// contracted basis fragment. The same transform gives all three derivatives.
template <bool forces, bool single_l>
__global__ void
project(int nr, int nh, int n, int order, int k, const double *nodes,
        const double *weights, const double *ang, const double *rad,
        const int *columns, const int *terms, const double *coeff, double *p,
        double *wp, int l, const int *row_map) {
  const int blocks = (n + threads - 1) / threads;
  const int j = blockIdx.x / blocks,
            row = (blockIdx.x % blocks) * threads + threadIdx.x;
  if (row >= n)
    return;
  const int source = row_map ? row_map[row] : row;
  const int q = source % nr, h = source / nr + (single_l ? l * l : 0);
  const int ell = single_l ? l : int(sqrtf(float(h)));
  double v = 0., dx = 0., dy = 0., dz = 0.;
  for (int i = columns[j]; i < columns[j + 1]; i++) {
    auto t = terms + 4 * i;
    const double *f = rad + t[0] * nr * (order + 1) + q;
    if (f[0] == 0.)
      continue;
    const double *a = ang + t[1] + h * t[2];
    double factor = 0.;
    // A monomial of degree d connects ell to ell+d, ell+d-2, ...
    const int top = ell + t[3];
    for (int l = max(ell - t[3], top & 1); l <= top; l += 2)
      factor += a[l * nh * t[2]] * f[l * nr];
    for (int power = 0; power < t[3]; power++)
      factor *= nodes[q];
    v += factor * coeff[4 * i];
    if (forces) {
      dx += factor * coeff[4 * i + 1];
      dy += factor * coeff[4 * i + 2];
      dz += factor * coeff[4 * i + 3];
    }
  }
  p[row + j * n] = v;
  if (!single_l && !row_map)
    wp[row + j * n] = v * weights[row];
  if (forces) {
    p[row + (j + k) * n] = dx;
    p[row + (j + 2 * k) * n] = dy;
    p[row + (j + 3 * k) * n] = dz;
  }
}

template <int BLOCK>
__global__ void reduce_gradient(int n, int k, const double *p,
                                double *gradient) {
  p += size_t(blockIdx.y) * 4 * n * k;
  gradient += size_t(blockIdx.y) * 3 * k;
  using Reduce = gpucub::BlockReduce<double, BLOCK>;
  __shared__ typename Reduce::TempStorage tmp;
  int j = blockIdx.x / 3, a = blockIdx.x % 3;
  double s = 0.;
  for (int i = threadIdx.x; i < n; i += BLOCK)
    s += p[i + (j + (a + 1) * k) * n] * p[i + j * n];
  s = Reduce(tmp).Sum(s);
  if (threadIdx.x == 0)
    gradient[3 * j + a] = s;
}

template <bool single_l = false>
void launch(Workspace &work, const Job &job, const Layout &layout,
            const double *nodes, double *f, double *p, double *wp, int l = 0) {
  const auto w = nodes + layout.weights, z = nodes + layout.exps,
             ang = nodes + layout.angles, c = nodes + layout.coeff;
  const auto col = reinterpret_cast<const int *>(nodes + layout.columns);
  const auto terms = col + layout.terms;
  const int *row_map = job.compact ? col + layout.mapping : nullptr;
  radial<true><<<(size_t(job.np) * job.nr + threads - 1) / threads, threads, 0,
                 work.stream>>>(f, job.np, job.nr, job.order, nodes, z);
  OFFLOAD_CHECK(offloadGetLastError());
  const size_t rows = single_l ? size_t(job.nr) * (2 * l + 1) : layout.rows;
  int grid = job.k * ((rows + threads - 1) / threads);
  if (job.forces)
    project<true, single_l><<<grid, threads, 0, work.stream>>>(
        job.nr, job.nh, rows, job.order, job.k, nodes, w, ang, f, col, terms, c,
        p, wp, l, row_map);
  else
    project<false, single_l><<<grid, threads, 0, work.stream>>>(
        job.nr, job.nh, rows, job.order, job.k, nodes, w, ang, f, col, terms, c,
        p, wp, l, row_map);
  OFFLOAD_CHECK(offloadGetLastError());
  if (!single_l && job.compact) {
    // All magnetic components of a channel share its signed radial metric.
    const double one = 1., zero = 0.;
    const double *metric = w;
    int offset = 0;
    for (int ell = 0; ell < job.nl; ++ell) {
      const int rank = job.ranks[ell];
      if (!rank)
        continue;
      check_blas(dgemm_batched(work.handle, op_n, op_n, rank, job.k, rank, &one,
                               metric, rank, 0, p + offset, job.compact, rank,
                               &zero, wp + offset, job.compact, rank,
                               2 * ell + 1));
      offset += (2 * ell + 1) * rank;
      metric += rank * rank;
    }
  }
}

void products(Workspace &work, int n, int k, int count, int forces, double *p,
              const double *wp, const double *density, double *v,
              double *gradient) {
  const double one = 1., zero = 0.;
  const size_t nk = size_t(n) * k, kk = size_t(k) * k,
               stride = nk * (1 + 3 * forces);
  if (count == 1) {
    check_blas(dgemm(work.handle, op_t, op_n, k, k, n, &one, p, n, wp, n, &zero,
                     v, k));
    if (forces)
      check_blas(dgemm(work.handle, op_n, op_n, n, k, k, &one, wp, n, density,
                       k, &zero, p, n));
  } else {
    check_blas(dgemm_batched(work.handle, op_t, op_n, k, k, n, &one, p, n,
                             stride, wp, n, nk, &zero, v, k, kk, count));
    if (forces)
      check_blas(dgemm_batched(work.handle, op_n, op_n, n, k, k, &one, wp, n,
                               nk, density, k, kk, &zero, p, n, stride, count));
  }
  // Projection values are dead after P^T WP. Their storage now holds WP D.
  if (forces) {
    reduce_gradient<threads>
        <<<dim3(3 * k, count), threads, 0, work.stream>>>(n, k, p, gradient);
    OFFLOAD_CHECK(offloadGetLastError());
  }
}
} // namespace

extern "C" void cp2k_ecp_release() {
  if (active)
    active->clear();
}

// Separable UPF projectors reduce over the radial coordinate *before*
// the angular product, in contrast to the semilocal P^T W P.
namespace {
template <int BLOCK>
__global__ void moments(int nr, int nb, int powers, const double *nodes,
                        const double *beta, const double *f, double *out) {
  using Reduce = gpucub::BlockReduce<double, BLOCK>;
  __shared__ typename Reduce::TempStorage tmp;
  int id = blockIdx.x, k = id % powers, channel = (id / powers) % nb;
  const double *row = f + size_t(id / (powers * nb)) * nr;
  double sum = 0.;
  for (int q = threadIdx.x; q < nr; q += BLOCK) {
    double v = row[q];
    for (int i = 0; i < k; ++i)
      v *= nodes[q];
    sum += v * beta[channel * nr + q];
  }
  sum = Reduce(tmp).Sum(sum);
  if (threadIdx.x == 0)
    out[id] = sum;
}
} // namespace

extern "C" int cp2k_upf_moments(int nr, int nb, int np, int degree, int order,
                                double distance, const double *nodes,
                                const double *beta, const double *exponents,
                                double *out) {
  const size_t nf = size_t(np) * nr * (order + 1);
  const size_t input = size_t(nr) * (1 + nb) + 2 * np;
  const size_t output = size_t(np) * (order + 1) * nb * (degree + 1);
  if (!output || !nf || input > INT_MAX || nf > INT_MAX || output > INT_MAX ||
      !offload_get_device_count())
    return 0;
  auto &work = workspace();
  if (work.device != offload_get_chosen_device() ||
      !work.reserve(input + nf + output, input + output))
    return 0;
  std::memcpy(work.host, nodes, nr * sizeof(double));
  std::memcpy(work.host + nr, beta, nr * nb * sizeof(double));
  for (int i = 0; i < np; ++i) {
    work.host[input - 2 * np + 2 * i] = exponents[i];
    work.host[input - 2 * np + 2 * i + 1] = distance;
  }
  auto base = work.data, f = base + input, result = f + nf;
  offloadMemcpyAsyncHtoD(base, work.host, input * sizeof(double), work.stream);
  radial<false>
      <<<(size_t(np) * nr + threads - 1) / threads, threads, 0, work.stream>>>(
          f, np, nr, order, base, base + input - 2 * np);
  OFFLOAD_CHECK(offloadGetLastError());
  moments<threads><<<output, threads, 0, work.stream>>>(
      nr, nb, degree + 1, base, base + nr, f, result);
  OFFLOAD_CHECK(offloadGetLastError());
  offloadMemcpyAsyncDtoH(work.host + input, result, output * sizeof(double),
                         work.stream);
  offloadStreamSynchronize(work.stream);
  std::memcpy(out, work.host + input, output * sizeof(double));
  return 1;
}

namespace {
// Apply O (the identity or an angular momentum generator) to the ket.
// On the bra use O^T, so one transposed GEMM gives the ket derivative.
// The two sets of moments are <phi|P> and <U phi|P> with half of the
// Hermitian double projection already folded into the latter metric.
__global__ void relativistic_operator(int nr, int nm, int na, int nc, int k,
                                      const double *metric, const double *scale,
                                      const double *op, const double *p,
                                      const double *mom, double *out) {
  const int id = blockIdx.x * blockDim.x + threadIdx.x;
  const int stride = nr * nm * k;
  if (id >= stride)
    return;
  const int q = id % nr, m = (id / nr) % nm, col = id / (nr * nm);
  const int axis = blockIdx.y;
  double sum = 0.;
  for (int t = 0; t < nm; ++t) {
    const double rotation = op[m + nm * (t + nm * axis)];
    if (rotation == 0.)
      continue;
    const int row = t + nm * col;
    double v = axis ? metric[q] * p[q + nr * row] : 0.;
    for (int i = 0; i < nc; ++i) {
      const double s = scale[i + (axis ? nc : 0)];
      if (s == 0.)
        continue;
      v += s * (metric[q + nr * (1 + nc + i)] * mom[row + nm * k * i] +
                metric[q + nr * (1 + i)] * mom[row + nm * k * (nc + i)]);
    }
    sum += rotation * v;
  }
  out[id + stride * axis] = (axis && col < na) ? -sum : sum;
}
} // namespace

extern "C" int cp2k_ecp_relativistic(const Job *job, int l, int na, int nc,
                                     const double *metric, const double *scale,
                                     const double *op, double *out) {
  const auto &j = *job;
  const Layout layout(j);
  const int nr = j.nr, nm = 2 * l + 1, nb = j.k - na;
  const size_t n = size_t(nr) * nm, nk = n * j.k, ab = size_t(na) * nb;
  const size_t nw = size_t(nr) * (1 + 2 * size_t(nc)), ns = 2 * size_t(nc),
               no = 4 * size_t(nm) * nm, nmom = ns * nm * j.k;
  const size_t input = layout.input + nw + ns + no;
  const size_t output = ab * 4 * (j.forces ? 7 : 1);
  // Recycle radial intermediates once all AO projections are resident.
  const size_t words = input + output + nk * (j.forces ? 4 : 1) +
                       std::max(layout.radial_size, nmom + 4 * nk);
  if (!na || !nb || nk > INT_MAX / 4 || layout.radial_size > INT_MAX ||
      nw > INT_MAX || nmom > INT_MAX || output > INT_MAX)
    return 0;
  auto &work = workspace();
  if (work.device != offload_get_chosen_device() ||
      !work.reserve(words, input + output))
    return 0;
  layout.pack(work.host, j);
  auto host = work.host + layout.input;
  std::memcpy(host, metric, nw * sizeof(double));
  std::memcpy(host + nw, scale, ns * sizeof(double));
  std::memcpy(host + nw + ns, op, no * sizeof(double));
  auto base = work.data, weights = base + layout.input, v = base + input,
       p = v + output, f = p + nk * (j.forces ? 4 : 1), mom = f,
       rotated = mom + nmom;
  offloadMemcpyAsyncHtoD(base, work.host, input * sizeof(double), work.stream);
  launch<true>(work, j, layout, base, f, p, nullptr, l);

  const double one = 1., zero = 0.;
  check_blas(dgemm(work.handle, op_t, op_n, nm * j.k, 2 * nc, nr, &one, p, nr,
                   weights + nr, nr, &zero, mom, nm * j.k));
  relativistic_operator<<<dim3((nk + threads - 1) / threads, 4), threads, 0,
                          work.stream>>>(nr, nm, na, nc, j.k, weights,
                                         weights + nw, weights + nw + ns, p,
                                         mom, rotated);
  OFFLOAD_CHECK(offloadGetLastError());
  for (int d = 0; d < (j.forces ? 7 : 1); ++d) {
    const bool ket = d > 3;
    const double *left = ket ? rotated : p + nk * d;
    const double *right = (ket ? p + nk * (d - 3) : rotated) + n * na;
    check_blas(dgemm_batched(work.handle, op_t, op_n, na, nb, n, &one, left, n,
                             ket ? nk : 0, right, n, ket ? 0 : nk, &zero,
                             v + d * 4 * ab, na, ab, 4));
  }
  offloadMemcpyAsyncDtoH(out, v, output * sizeof(double), work.stream);
  offloadStreamSynchronize(work.stream);
  return 1;
}

extern "C" int cp2k_ecp_batch(int count, const Job *jobs) {
  if (count <= 0)
    return 1;
  auto &work = workspace();
  if (work.device != offload_get_chosen_device())
    return 0;
  const int forces = jobs[0].forces;
  // One transfer in each direction. Within each region all centres are
  // contiguous, so equal shapes can share a strided GEMM. Only the largest
  // group needs projection scratch, reused in stream order.
  struct Entry {
    Layout layout;
    size_t input, matrix, gradient;
    int count;
  };
  std::vector<Entry> entries;
  entries.reserve(count);
  size_t packed = 0, kk = 0, nf = 0, grad = 0, nk = 0;
  int group = 0;
  for (int i = 0; i < count; ++i) {
    const auto &j = jobs[i];
    const Layout a(j);
    if (j.forces != forces || a.rows * j.k > INT_MAX / 4 ||
        a.radial_size > INT_MAX || j.nterm > INT_MAX / 4)
      return 0;
    if (i == 0 || a.rows != entries.back().layout.rows ||
        j.k != jobs[i - 1].k || (forces && group == max_grid_y))
      group = 0;
    entries.push_back({a, packed, kk, grad, 0});
    entries[i - group].count = group + 1;
    ++group;
    packed += a.input;
    kk += a.square;
    nf = std::max(nf, a.radial_size);
    nk = std::max(nk, a.rows * j.k * group);
    grad += 3 * j.k * forces;
  }
  const size_t input = packed + forces * kk, output = kk + grad;
  const size_t words = input + output + nf + nk * (2 + 3 * forces);
  if (!work.reserve(words, input + output))
    return 0;
  auto base = work.data, density = base + packed, v = base + input,
       gradient = v + kk;
  auto f = gradient + grad, wp = f + nf, p = wp + nk;
  for (int i = 0; i < count; ++i) {
    const auto &e = entries[i];
    e.layout.pack(work.host + e.input, jobs[i]);
    if (forces)
      std::memcpy(work.host + packed + e.matrix, jobs[i].density,
                  e.layout.square * sizeof(double));
  }
  offloadMemcpyAsyncHtoD(base, work.host, input * sizeof(double), work.stream);
  for (int i = 0; i < count;) {
    const auto &e = entries[i];
    const size_t size = e.layout.rows * jobs[i].k;
    for (int m = 0; m < e.count; ++m) {
      const auto &item = entries[i + m];
      launch(work, jobs[i + m], item.layout, base + item.input, f,
             p + m * size * (1 + 3 * forces), wp + m * size);
    }
    products(work, e.layout.rows, jobs[i].k, e.count, forces, p, wp,
             density + e.matrix * forces, v + e.matrix, gradient + e.gradient);
    i += e.count;
  }
  offloadMemcpyAsyncDtoH(work.host + input, v, output * sizeof(double),
                         work.stream);
  offloadStreamSynchronize(work.stream);
  const auto result = work.host + input;
  for (int i = 0; i < count; ++i) {
    const auto &e = entries[i];
    std::memcpy(jobs[i].v, result + e.matrix, e.layout.square * sizeof(double));
    if (forces)
      std::memcpy(jobs[i].gradient, result + kk + e.gradient,
                  3 * jobs[i].k * sizeof(double));
  }
  return 1;
}
