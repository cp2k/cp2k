/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2026 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: BSD-3-Clause                                     */
/*----------------------------------------------------------------------------*/

#include "../../offload/offload_runtime.h"
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)

#include "fft_gpu_kernels.h"

#if defined(_OMP_H)
#error "OpenMP should not be used in .cu files to accommodate HIP."
#endif

/*******************************************************************************
 * \brief   Performs a out-of-place copy of a double precision vector (first
 *          half filled) into a double precision complex vector on the GPU.
 *          It requires a global double precision vector 'zout' of length '2n'.
 *          [memory (shared):  none Byte
 *           memory (private): 4 Byte
 *           memory (global):  16*n Byte]
 *          n - size of double precision input vector
 * \author  Andreas Gloess
 ******************************************************************************/
__global__ void pw_real_to_complex(const double *din, double *zout,
                                   const int ngpts) {
  const int igpt = blockIdx.x * blockDim.x + threadIdx.x;
  if (igpt < ngpts) {
    zout[2 * igpt] = din[igpt];
    zout[2 * igpt + 1] = 0.0;
  }
}

/*******************************************************************************
 * \brief Launcher for pw_real_to_complex kernel.
 * \author Ole Schuett
 ******************************************************************************/
void fft_gpu_launch_real_to_complex(const double *din, double *zout,
                                    const int ngpts, offloadStream_t stream) {
  const int threadsPerBlock = 1024;
  const int numBlocks = (ngpts + threadsPerBlock - 1) / threadsPerBlock;
  pw_real_to_complex<<<numBlocks, threadsPerBlock, 0, stream>>>(din, zout,
                                                                ngpts);
}

/*******************************************************************************
 * \brief   Performs a out-of-place copy of a double precision complex vector
 *          (real part) into a double precision vector on the GPU.
 *          It requires a global double precision vector 'dout' of length 'n'.
 *          [memory (shared):  none Byte
 *           memory (private): 4 Byte
 *           memory (global):  16*n Byte]
 *          n - size of double precision output vector
 * \author  Andreas Gloess
 ******************************************************************************/
__global__ void pw_complex_to_real(const double *zin, double *dout,
                                   const int ngpts) {
  const int igpt = blockIdx.x * blockDim.x + threadIdx.x;
  if (igpt < ngpts) {
    dout[igpt] = zin[2 * igpt];
  }
}

/*******************************************************************************
 * \brief Launcher for pw_complex_to_real kernel.
 * \author Ole Schuett
 ******************************************************************************/
void fft_gpu_launch_complex_to_real(const double *zin, double *dout,
                                    const int ngpts, offloadStream_t stream) {
  const int threadsPerBlock = 1024;
  const int numBlocks = (ngpts + threadsPerBlock - 1) / threadsPerBlock;
  pw_complex_to_real<<<numBlocks, threadsPerBlock, 0, stream>>>(zin, dout,
                                                                ngpts);
}

/*******************************************************************************
 * \brief   Performs a (double precision complex) gather and scale on the GPU.
 * \author  Andreas Gloess
 ******************************************************************************/
__global__ void pw_gather(double *pwcc, const double *c, const double scale,
                          const int ngpts, const int *ghatmap) {
  const int igpt = blockIdx.x * blockDim.x + threadIdx.x;
  if (igpt < ngpts) {
    pwcc[2 * igpt] = scale * c[2 * ghatmap[igpt]];
    pwcc[2 * igpt + 1] = scale * c[2 * ghatmap[igpt] + 1];
  }
}

/*******************************************************************************
 * \brief Launcher for pw_gather kernel.
 * \author Ole Schuett
 ******************************************************************************/
void fft_gpu_launch_gather(double *pwcc, const double *c, const double scale,
                           const int ngpts, const int *ghatmap,
                           offloadStream_t stream) {
  const int threadsPerBlock = 32;
  const int numBlocks = (ngpts + threadsPerBlock - 1) / threadsPerBlock;
  pw_gather<<<numBlocks, threadsPerBlock, 0, stream>>>(pwcc, c, scale, ngpts,
                                                       ghatmap);
}

/*******************************************************************************
 * \brief   Performs a (double precision complex) scatter and scale on the GPU.
 * \author  Andreas Gloess
 ******************************************************************************/
__global__ void pw_scatter(double *c, const double *pwcc, const double scale,
                           const int ngpts, const int nmaps,
                           const int *ghatmap) {
  const int igpt = blockIdx.x * blockDim.x + threadIdx.x;
  if (igpt < ngpts) {
    c[2 * ghatmap[igpt]] = scale * pwcc[2 * igpt];
    c[2 * ghatmap[igpt] + 1] = scale * pwcc[2 * igpt + 1];
    if (nmaps == 2) {
      c[2 * ghatmap[igpt + ngpts]] = scale * pwcc[2 * igpt];
      c[2 * ghatmap[igpt + ngpts] + 1] = -scale * pwcc[2 * igpt + 1];
    }
  }
}

/*******************************************************************************
 * \brief Launcher for pw_scatter kernel.
 * \author Ole Schuett
 ******************************************************************************/
void fft_gpu_launch_scatter(double *c, const double *pwcc, const double scale,
                            const int ngpts, const int nmaps,
                            const int *ghatmap, offloadStream_t stream) {
  const int threadsPerBlock = 32;
  const int numBlocks = (ngpts + threadsPerBlock - 1) / threadsPerBlock;
  pw_scatter<<<numBlocks, threadsPerBlock, 0, stream>>>(c, pwcc, scale, ngpts,
                                                        nmaps, ghatmap);
}

// The real FFT compresses x, whereas CP2K's half space is selected along z.
// Convert a full index to a packed index, rejecting the omitted half.
static __device__ int half_index(const int index, const int nx) {
  const int row = index / nx;
  const int x = index - row * nx;
  return x <= nx / 2 ? row * (nx / 2 + 1) + x : -1;
}

static __global__ void pw_half_gather(double *pw, const double *spectrum,
                                      const double scale, const int ngpts,
                                      const int *map, const int nx) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < ngpts) {
    const int pos = half_index(map[i], nx);
    const size_t j = pos >= 0 ? pos : half_index(map[i + ngpts], nx);
    pw[2ull * i] = scale * spectrum[2 * j];
    pw[2ull * i + 1] = (pos >= 0 ? scale : -scale) * spectrum[2 * j + 1];
  }
}

static __global__ void pw_half_scatter(double *spectrum, const double *pw,
                                       const double scale, const int ngpts,
                                       const int *map, const int nx) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < ngpts) {
    const int pos = half_index(map[i], nx);
    const int neg = half_index(map[i + ngpts], nx);
    const double re = scale * pw[2ull * i];
    const double im = scale * pw[2ull * i + 1];
    // Both partners occur on the x=0 and (for even nx) Nyquist planes.
    // Self-conjugate points must be real for the inverse real FFT.
    if (pos >= 0) {
      spectrum[2ull * pos] = re;
      spectrum[2ull * pos + 1] = pos == neg ? 0.0 : im;
    }
    if (neg >= 0 && neg != pos) {
      spectrum[2ull * neg] = re;
      spectrum[2ull * neg + 1] = -im;
    }
  }
}

void fft_gpu_launch_half_gather(double *pw, const double *spectrum,
                                double scale, int ngpts, const int *map, int nx,
                                offloadStream_t stream) {
  pw_half_gather<<<(ngpts - 1) / 256 + 1, 256, 0, stream>>>(pw, spectrum, scale,
                                                            ngpts, map, nx);
}

void fft_gpu_launch_half_scatter(double *spectrum, const double *pw,
                                 double scale, int ngpts, const int *map,
                                 int nx, offloadStream_t stream) {
  pw_half_scatter<<<(ngpts - 1) / 256 + 1, 256, 0, stream>>>(
      spectrum, pw, scale, ngpts, map, nx);
}

static __device__ int mirror(int k, int n) { return k == 0 ? 0 : n - k; }

static __global__ void pw_full_gather(double *pw, const double *spectrum,
                                      double scale, int ngpts, const int *map,
                                      int nx, int ny, int nz) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < ngpts) {
    const int row = map[i] / nx;
    const int x = map[i] - row * nx;
    const bool direct = x <= nx / 2;
    const int r =
        direct ? row : mirror(row / ny, nz) * ny + mirror(row % ny, ny);
    const size_t j = r * (nx / 2 + 1) + (direct ? x : nx - x);
    pw[2ull * i] = scale * spectrum[2 * j];
    pw[2ull * i + 1] = (direct ? scale : -scale) * spectrum[2 * j + 1];
  }
}

static __global__ void project_hermitian(double *spectrum, const double *full,
                                         int nx, int ny, int nz, int nc) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < nc) {
    const int row = i / (nx / 2 + 1);
    const int x = i - row * (nx / 2 + 1);
    const size_t pos = row * nx + x;
    const size_t neg =
        (mirror(row / ny, nz) * ny + mirror(row % ny, ny)) * nx + mirror(x, nx);
    spectrum[2ull * i] = .5 * (full[2 * pos] + full[2 * neg]);
    spectrum[2ull * i + 1] = .5 * (full[2 * pos + 1] - full[2 * neg + 1]);
  }
}

// Even grids represent the Nyquist mode by -n/2 on both sides of a pair.
static __device__ int miller(int k, int n) {
  return k <= (n - 1) / 2 ? k : k - n;
}

// Project i G_d f(G) onto the Hermitian spectrum required by the real FFT.
// The gradient starts from a full, possibly non-Hermitian PW field. For the
// divergence the forward R2C transform stores only the nonnegative x half.
template <bool divergence>
static __global__ void pw_derivative(double *out, const double *in, int nx,
                                     int ny, int nz, int nc, double gx,
                                     double gy, double gz, bool add) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nc)
    return;
  const int row = i / (nx / 2 + 1);
  const int x = i - row * (nx / 2 + 1);
  const int y = row % ny, z = row / ny;
  const int mx = mirror(x, nx), my = mirror(y, ny), mz = mirror(z, nz);
  const double gp =
      gx * miller(x, nx) + gy * miller(y, ny) + gz * miller(z, nz);
  const double gm =
      gx * miller(mx, nx) + gy * miller(my, ny) + gz * miller(mz, nz);
  const int width = divergence ? nx / 2 + 1 : nx;
  const size_t p = row * width + x;
  const bool conjugate = mx >= width;
  const size_t m = conjugate ? p : (mz * ny + my) * width + mx;
  const double re = -0.5 * (gp * in[2 * p + 1] +
                            gm * (conjugate ? -in[2 * m + 1] : in[2 * m + 1]));
  const double im = 0.5 * (gp * in[2 * p] - gm * in[2 * m]);
  out[2ull * i] = add ? out[2ull * i] + re : re;
  out[2ull * i + 1] = add ? out[2ull * i + 1] + im : im;
}

void fft_gpu_launch_derivative(double *out, const double *in, const int *npts,
                               const double *reciprocal, int dir,
                               bool divergence, offloadStream_t stream) {
  const int nx = npts[0], ny = npts[1], nz = npts[2];
  const int nc = (nx / 2 + 1) * ny * nz;
  const double *g = reciprocal + 3 * dir;
  if (divergence) {
    const double scale = 1.0 / (nx * ny * nz);
    pw_derivative<true><<<(nc - 1) / 256 + 1, 256, 0, stream>>>(
        out, in, nx, ny, nz, nc, g[0] * scale, g[1] * scale, g[2] * scale,
        dir != 0);
  } else {
    pw_derivative<false><<<(nc - 1) / 256 + 1, 256, 0, stream>>>(
        out, in, nx, ny, nz, nc, g[0], g[1], g[2], false);
  }
}

void fft_gpu_launch_full_gather(double *pw, const double *spectrum,
                                double scale, int ngpts, const int *map,
                                const int *npts, offloadStream_t stream) {
  pw_full_gather<<<(ngpts - 1) / 256 + 1, 256, 0, stream>>>(
      pw, spectrum, scale, ngpts, map, npts[0], npts[1], npts[2]);
}

void fft_gpu_launch_project(double *spectrum, const double *full,
                            const int *npts, offloadStream_t stream) {
  const int nc = (npts[0] / 2 + 1) * npts[1] * npts[2];
  project_hermitian<<<(nc - 1) / 256 + 1, 256, 0, stream>>>(
      spectrum, full, npts[0], npts[1], npts[2], nc);
}

#endif // defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)

// EOF
