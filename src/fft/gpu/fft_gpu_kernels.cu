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

__global__ void pw_yz_to_x_pack(const double *__restrict__ tb,
                                double *__restrict__ rr,
                                const int *__restrict__ yzp,
                                const int *__restrict__ nray, const int ny,
                                const int nz, const int nx, const int nm,
                                const int np) {
  const size_t total = (size_t)np * (size_t)nx * (size_t)nm;
  const size_t idx =
      (size_t)blockIdx.x * (size_t)blockDim.x + (size_t)threadIdx.x;
  if (idx >= total)
    return;
  const int nm_nx = nm * nx;
  const int ip = (int)(idx / (size_t)nm_nx);
  const int rem = (int)(idx - (size_t)ip * (size_t)nm_nx);
  const int ix = rem / nm;
  const int ir = rem - ix * nm;
  const int nr = nray[ip];
  if (ir >= nr)
    return;
  const size_t yzp_off = 2 * ((size_t)ir + (size_t)nm * (size_t)ip);
  const int iy = yzp[yzp_off] - 1;
  const int iz = yzp[yzp_off + 1] - 1;
  const size_t src =
      (size_t)iy + (size_t)ny * ((size_t)iz + (size_t)nz * (size_t)ix);
  const size_t dst = (size_t)ir + (size_t)nr * (size_t)ix +
                     (size_t)nm * (size_t)nx * (size_t)ip;
  rr[2 * dst] = tb[2 * src];
  rr[2 * dst + 1] = tb[2 * src + 1];
}

void fft_gpu_launch_yz_to_x_pack(const double *tb, double *rr, const int *yzp,
                                 const int *nray, const int ny, const int nz,
                                 const int nx, const int nm, const int np,
                                 offloadStream_t stream) {
  const size_t total = (size_t)np * (size_t)nx * (size_t)nm;
  if (total == 0)
    return;
  const int threadsPerBlock = 256;
  const int numBlocks = (int)((total + threadsPerBlock - 1) / threadsPerBlock);
  pw_yz_to_x_pack<<<numBlocks, threadsPerBlock, 0, stream>>>(
      tb, rr, yzp, nray, ny, nz, nx, nm, np);
}

__global__ void pw_x_to_yz_unpack(const double *__restrict__ rr,
                                  double *__restrict__ tb,
                                  const int *__restrict__ yzp,
                                  const int *__restrict__ nray, const int ny,
                                  const int nz, const int nx, const int nm,
                                  const int np) {
  const size_t total = (size_t)np * (size_t)nx * (size_t)nm;
  const size_t idx =
      (size_t)blockIdx.x * (size_t)blockDim.x + (size_t)threadIdx.x;
  if (idx >= total)
    return;
  const int nm_nx = nm * nx;
  const int ip = (int)(idx / (size_t)nm_nx);
  const int rem = (int)(idx - (size_t)ip * (size_t)nm_nx);
  const int ix = rem / nm;
  const int ir = rem - ix * nm;
  const int nr = nray[ip];
  if (ir >= nr)
    return;
  const size_t yzp_off = 2 * ((size_t)ir + (size_t)nm * (size_t)ip);
  const int iy = yzp[yzp_off] - 1;
  const int iz = yzp[yzp_off + 1] - 1;
  const size_t dst =
      (size_t)iy + (size_t)ny * ((size_t)iz + (size_t)nz * (size_t)ix);
  const size_t src = (size_t)ir + (size_t)nr * (size_t)ix +
                     (size_t)nm * (size_t)nx * (size_t)ip;
  tb[2 * dst] = rr[2 * src];
  tb[2 * dst + 1] = rr[2 * src + 1];
}

void fft_gpu_launch_x_to_yz_unpack(const double *rr, double *tb, const int *yzp,
                                   const int *nray, const int ny, const int nz,
                                   const int nx, const int nm, const int np,
                                   offloadStream_t stream) {
  const size_t total = (size_t)np * (size_t)nx * (size_t)nm;
  if (total == 0)
    return;
  const int threadsPerBlock = 256;
  const int numBlocks = (int)((total + threadsPerBlock - 1) / threadsPerBlock);
  pw_x_to_yz_unpack<<<numBlocks, threadsPerBlock, 0, stream>>>(
      rr, tb, yzp, nray, ny, nz, nx, nm, np);
}

__global__ void pw_mul_ig(const double *__restrict__ in_g,
                          double *__restrict__ out_g,
                          const double *__restrict__ g_vec, const int idir,
                          const int ngpts) {
  const size_t ig =
      (size_t)blockIdx.x * (size_t)blockDim.x + (size_t)threadIdx.x;
  if (ig >= (size_t)ngpts)
    return;
  const double gv = g_vec[3 * ig + (size_t)idir];
  const double re = in_g[2 * ig];
  const double im = in_g[2 * ig + 1];
  out_g[2 * ig] = -gv * im;
  out_g[2 * ig + 1] = gv * re;
}

void fft_gpu_launch_mul_ig(const double *in_g, double *out_g,
                           const double *g_vec, const int idir, const int ngpts,
                           offloadStream_t stream) {
  if (ngpts <= 0)
    return;
  const int threadsPerBlock = 256;
  const int numBlocks = (ngpts + threadsPerBlock - 1) / threadsPerBlock;
  pw_mul_ig<<<numBlocks, threadsPerBlock, 0, stream>>>(in_g, out_g, g_vec, idir,
                                                       ngpts);
}

__global__ void pw_acc_ig(const double *__restrict__ in_g,
                          double *__restrict__ acc_g,
                          const double *__restrict__ g_vec, const int idir,
                          const int ngpts) {
  const size_t ig =
      (size_t)blockIdx.x * (size_t)blockDim.x + (size_t)threadIdx.x;
  if (ig >= (size_t)ngpts)
    return;
  const double gv = g_vec[3 * ig + (size_t)idir];
  const double re = in_g[2 * ig];
  const double im = in_g[2 * ig + 1];
  acc_g[2 * ig] -= gv * im;
  acc_g[2 * ig + 1] += gv * re;
}

void fft_gpu_launch_acc_ig(const double *in_g, double *acc_g,
                           const double *g_vec, const int idir, const int ngpts,
                           offloadStream_t stream) {
  if (ngpts <= 0)
    return;
  const int threadsPerBlock = 256;
  const int numBlocks = (ngpts + threadsPerBlock - 1) / threadsPerBlock;
  pw_acc_ig<<<numBlocks, threadsPerBlock, 0, stream>>>(in_g, acc_g, g_vec, idir,
                                                       ngpts);
}

__device__ __forceinline__ void libxc_c2_max_dev(const double a, const double b,
                                                 double *val, double *f0,
                                                 double *f1, int *active) {
  const double rel_w = 64.0 * 1.4901161193847656e-8;
  const double width = rel_w * b;
  const double diff = a - b;
  if (active)
    *active = (diff < width) ? 1 : 0;
  if (diff >= width) {
    *val = a;
    if (f0)
      *f0 = 1.0;
    if (f1)
      *f1 = 0.0;
  } else if (diff <= -width) {
    *val = b;
    if (f0)
      *f0 = 0.0;
    if (f1)
      *f1 = 1.0;
  } else {
    const double u = diff / width;
    const double opu = 1.0 + u;
    const double poly = opu * opu * opu * (3.0 - u) * 0.0625;
    const double slope = opu * opu * (2.0 - u) * 0.25;
    const double ratio = a / b;
    *val = b + width * poly;
    if (f0)
      *f0 = slope;
    if (f1)
      *f1 = 1.0 + rel_w * poly - ratio * slope;
  }
}

__device__ __forceinline__ double
libxc_c2_project_tau_dev(const double rho, const double sigma,
                         const double raw_tau, const double eps_rho,
                         const double eps_tau, double *first0, double *first1,
                         double *first2, int *active_out) {
  const double tiny_dp = 2.2250738585072014e-308;
  const double eps_dp = 2.2204460492503131e-16;
  double denom = rho;
  if (eps_rho > denom)
    denom = eps_rho;
  if (tiny_dp > denom)
    denom = tiny_dp;
  const double tau_w = sigma / (8.0 * denom);
  const double b_tau = (eps_tau > eps_dp) ? eps_tau : eps_dp;
  double lower, lf0, lf1;
  libxc_c2_max_dev(tau_w, b_tau, &lower, &lf0, &lf1, NULL);
  double val, ff0, ff1;
  int act = 0;
  libxc_c2_max_dev(raw_tau, lower, &val, &ff0, &ff1, &act);
  if (active_out)
    *active_out = act;
  if (!act) {
    if (first0)
      *first0 = 0.0;
    if (first1)
      *first1 = 0.0;
    if (first2)
      *first2 = 1.0;
    return val;
  }
  if (first0) {
    const double wf1 = 1.0 / (8.0 * denom);
    const double wf0 = (rho > eps_rho) ? (-tau_w / denom) : 0.0;
    *first0 = ff1 * lf0 * wf0;
    *first1 = ff1 * lf0 * wf1;
    *first2 = ff0;
  }
  return val;
}

__global__ void
pw_xc_prep_chunk(const double *__restrict__ rho, const double *__restrict__ gx,
                 const double *__restrict__ gy, const double *__restrict__ gz,
                 const double *__restrict__ tau, double *__restrict__ sigma_out,
                 double *__restrict__ tau_proj_out, const int has_grad,
                 const int has_tau, const double eps_rho, const double eps_tau,
                 const int n) {
  const size_t i =
      (size_t)blockIdx.x * (size_t)blockDim.x + (size_t)threadIdx.x;
  if (i >= (size_t)n)
    return;
  double s = 0.0;
  if (has_grad) {
    const double x = gx[i];
    const double y = gy[i];
    const double z = gz[i];
    s = x * x + y * y + z * z;
    sigma_out[i] = s;
  }
  if (has_tau) {
    tau_proj_out[i] = libxc_c2_project_tau_dev(rho[i], s, tau[i], eps_rho,
                                               eps_tau, NULL, NULL, NULL, NULL);
  }
}

void fft_gpu_launch_xc_prep_chunk(const double *rho, const double *gx,
                                  const double *gy, const double *gz,
                                  const double *tau, double *sigma_out,
                                  double *tau_proj_out, const int has_grad,
                                  const int has_tau, const double eps_rho,
                                  const double eps_tau, const int n,
                                  offloadStream_t stream) {
  if (n <= 0 || (!has_grad && !has_tau))
    return;
  const int threadsPerBlock = 256;
  const int numBlocks = (n + threadsPerBlock - 1) / threadsPerBlock;
  pw_xc_prep_chunk<<<numBlocks, threadsPerBlock, 0, stream>>>(
      rho, gx, gy, gz, tau, sigma_out, tau_proj_out, has_grad, has_tau, eps_rho,
      eps_tau, n);
}

__global__ void pw_xc_accum_chunk(
    const double *__restrict__ rho, const double *__restrict__ sigma,
    const double *__restrict__ raw_tau, const double *__restrict__ zk,
    const double *__restrict__ vrho_in, const double *__restrict__ vsigma_in,
    const double *__restrict__ vtau_in, double *__restrict__ vrho_acc,
    double *__restrict__ vsigma_acc, double *__restrict__ vtau_acc,
    double *__restrict__ exc_sum_dev, const int fam, const double sc,
    const double eps_rho, const double eps_tau, const int n) {
  __shared__ double sdata[256];
  const size_t i =
      (size_t)blockIdx.x * (size_t)blockDim.x + (size_t)threadIdx.x;
  double local_e = 0.0;
  if (i < (size_t)n) {
    const double r = rho[i];
    local_e = sc * zk[i] * r;
    double vr = vrho_in[i];
    double vs = (fam >= 1) ? vsigma_in[i] : 0.0;
    double vt = (fam == 2) ? vtau_in[i] : 0.0;
    if (fam == 2) {
      double dt0, dt1, dt2;
      int act = 0;
      libxc_c2_project_tau_dev(r, sigma[i], raw_tau[i], eps_rho, eps_tau, &dt0,
                               &dt1, &dt2, &act);
      if (act) {
        vr += vt * dt0;
        vs += vt * dt1;
        vt *= dt2;
      }
    }
    vrho_acc[i] += sc * vr;
    if (fam >= 1)
      vsigma_acc[i] += sc * vs;
    if (fam == 2)
      vtau_acc[i] += sc * vt;
  }
  const int tid = threadIdx.x;
  sdata[tid] = local_e;
  __syncthreads();
  for (int stride = 128; stride > 0; stride >>= 1) {
    if (tid < stride)
      sdata[tid] += sdata[tid + stride];
    __syncthreads();
  }
  if (tid == 0) {
    atomicAdd(exc_sum_dev, sdata[0]);
  }
}

void fft_gpu_launch_xc_accum_chunk(
    const double *rho, const double *sigma, const double *raw_tau,
    const double *zk, const double *vrho_in, const double *vsigma_in,
    const double *vtau_in, double *vrho_acc, double *vsigma_acc,
    double *vtau_acc, double *exc_sum_dev, const int fam, const double sc,
    const double eps_rho, const double eps_tau, const int n,
    offloadStream_t stream) {
  if (n <= 0)
    return;
  const int threadsPerBlock = 256;
  const int numBlocks = (n + threadsPerBlock - 1) / threadsPerBlock;
  pw_xc_accum_chunk<<<numBlocks, threadsPerBlock, 0, stream>>>(
      rho, sigma, raw_tau, zk, vrho_in, vsigma_in, vtau_in, vrho_acc,
      vsigma_acc, vtau_acc, exc_sum_dev, fam, sc, eps_rho, eps_tau, n);
}

__global__ void
pw_xc_scale_drho(double *__restrict__ gx, double *__restrict__ gy,
                 double *__restrict__ gz, const double *__restrict__ vsigma,
                 const double drho_cutoff, double *__restrict__ virial6_dev,
                 const int n) {
  __shared__ double sv[6][256];
  const size_t i =
      (size_t)blockIdx.x * (size_t)blockDim.x + (size_t)threadIdx.x;
  double v0 = 0.0, v1 = 0.0, v2 = 0.0, v3 = 0.0, v4 = 0.0, v5 = 0.0;
  if (i < (size_t)n) {
    const double x = gx[i];
    const double y = gy[i];
    const double z = gz[i];
    const double norm = sqrt(x * x + y * y + z * z);
    const double denom = (norm > drho_cutoff) ? norm : drho_cutoff;
    const double fac =
        (denom > 0.0) ? (-2.0 * vsigma[i] * (norm / denom)) : 0.0;
    const double fx = x * fac;
    const double fy = y * fac;
    const double fz = z * fac;
    gx[i] = fx;
    gy[i] = fy;
    gz[i] = fz;
    if (virial6_dev != NULL) {
      v0 = fx * x;
      v1 = fx * y;
      v2 = fx * z;
      v3 = fy * y;
      v4 = fy * z;
      v5 = fz * z;
    }
  }
  if (virial6_dev != NULL) {
    const int tid = threadIdx.x;
    sv[0][tid] = v0;
    sv[1][tid] = v1;
    sv[2][tid] = v2;
    sv[3][tid] = v3;
    sv[4][tid] = v4;
    sv[5][tid] = v5;
    __syncthreads();
    for (int stride = 128; stride > 0; stride >>= 1) {
      if (tid < stride) {
        sv[0][tid] += sv[0][tid + stride];
        sv[1][tid] += sv[1][tid + stride];
        sv[2][tid] += sv[2][tid + stride];
        sv[3][tid] += sv[3][tid + stride];
        sv[4][tid] += sv[4][tid + stride];
        sv[5][tid] += sv[5][tid + stride];
      }
      __syncthreads();
    }
    if (tid == 0) {
      for (int k = 0; k < 6; k++)
        atomicAdd(virial6_dev + k, sv[k][0]);
    }
  }
}

void fft_gpu_launch_xc_scale_drho(double *gx, double *gy, double *gz,
                                  const double *vsigma,
                                  const double drho_cutoff, double *virial6_dev,
                                  const int n, offloadStream_t stream) {
  if (n <= 0)
    return;
  const int threadsPerBlock = 256;
  const int numBlocks = (n + threadsPerBlock - 1) / threadsPerBlock;
  pw_xc_scale_drho<<<numBlocks, threadsPerBlock, 0, stream>>>(
      gx, gy, gz, vsigma, drho_cutoff, virial6_dev, n);
}

__global__ void pw_add_complex_real_to_real(const double *__restrict__ zin,
                                            double *__restrict__ dout,
                                            const int n) {
  const size_t i =
      (size_t)blockIdx.x * (size_t)blockDim.x + (size_t)threadIdx.x;
  if (i >= (size_t)n)
    return;
  dout[i] += zin[2 * i];
}

void fft_gpu_launch_add_complex_real_to_real(const double *zin, double *dout,
                                             const int n,
                                             offloadStream_t stream) {
  if (n <= 0)
    return;
  const int threadsPerBlock = 256;
  const int numBlocks = (n + threadsPerBlock - 1) / threadsPerBlock;
  pw_add_complex_real_to_real<<<numBlocks, threadsPerBlock, 0, stream>>>(
      zin, dout, n);
}

__global__ void pw_add_complex_inplace(double *__restrict__ zout,
                                       const double *__restrict__ zadd,
                                       const size_t n_doubles) {
  const size_t i =
      (size_t)blockIdx.x * (size_t)blockDim.x + (size_t)threadIdx.x;
  if (i >= n_doubles)
    return;
  zout[i] += zadd[i];
}

void fft_gpu_launch_add_complex_inplace(double *zout, const double *zadd,
                                        const int ngpts,
                                        offloadStream_t stream) {
  if (ngpts <= 0)
    return;
  const size_t n_doubles = 2 * (size_t)ngpts;
  const int threadsPerBlock = 256;
  const int numBlocks =
      (int)((n_doubles + threadsPerBlock - 1) / threadsPerBlock);
  pw_add_complex_inplace<<<numBlocks, threadsPerBlock, 0, stream>>>(zout, zadd,
                                                                    n_doubles);
}

__global__ void pw_gidx_scatter(double *__restrict__ fine_g,
                                const double *__restrict__ coarse_g,
                                const int *__restrict__ gidx,
                                const int ng_coarse) {
  const size_t i =
      (size_t)blockIdx.x * (size_t)blockDim.x + (size_t)threadIdx.x;
  if (i >= (size_t)ng_coarse)
    return;
  const size_t j = (size_t)(gidx[i] - 1);
  fine_g[2 * j] = coarse_g[2 * i];
  fine_g[2 * j + 1] = coarse_g[2 * i + 1];
}

void fft_gpu_launch_gidx_scatter(double *fine_g, const double *coarse_g,
                                 const int *gidx, const int ng_coarse,
                                 offloadStream_t stream) {
  if (ng_coarse <= 0)
    return;
  const int threadsPerBlock = 256;
  const int numBlocks = (ng_coarse + threadsPerBlock - 1) / threadsPerBlock;
  pw_gidx_scatter<<<numBlocks, threadsPerBlock, 0, stream>>>(fine_g, coarse_g,
                                                             gidx, ng_coarse);
}

__global__ void pw_gidx_gather(double *__restrict__ coarse_g,
                               const double *__restrict__ fine_g,
                               const int *__restrict__ gidx,
                               const int ng_coarse) {
  const size_t i =
      (size_t)blockIdx.x * (size_t)blockDim.x + (size_t)threadIdx.x;
  if (i >= (size_t)ng_coarse)
    return;
  const size_t j = (size_t)(gidx[i] - 1);
  coarse_g[2 * i] = fine_g[2 * j];
  coarse_g[2 * i + 1] = fine_g[2 * j + 1];
}

void fft_gpu_launch_gidx_gather(double *coarse_g, const double *fine_g,
                                const int *gidx, const int ng_coarse,
                                offloadStream_t stream) {
  if (ng_coarse <= 0)
    return;
  const int threadsPerBlock = 256;
  const int numBlocks = (ng_coarse + threadsPerBlock - 1) / threadsPerBlock;
  pw_gidx_gather<<<numBlocks, threadsPerBlock, 0, stream>>>(coarse_g, fine_g,
                                                            gidx, ng_coarse);
}

__global__ void pw_xc_prep_chunk_uks(
    const double *__restrict__ rhoa, const double *__restrict__ rhob,
    const double *__restrict__ gax, const double *__restrict__ gay,
    const double *__restrict__ gaz, const double *__restrict__ gbx,
    const double *__restrict__ gby, const double *__restrict__ gbz,
    const double *__restrict__ taua, const double *__restrict__ taub,
    double *__restrict__ rho_c, double *__restrict__ sigma_c,
    double *__restrict__ tau_p, const int has_grad, const int has_tau,
    const double eps_rho, const double eps_tau, const int n) {
  const size_t i =
      (size_t)blockIdx.x * (size_t)blockDim.x + (size_t)threadIdx.x;
  if (i >= (size_t)n)
    return;
  const double ra = (rhoa[i] > 0.0) ? rhoa[i] : 0.0;
  const double rb = (rhob[i] > 0.0) ? rhob[i] : 0.0;
  rho_c[2 * i] = ra;
  rho_c[2 * i + 1] = rb;
  double saa = 0.0, sbb = 0.0;
  if (has_grad) {
    const double floor_nd = 2.2204460492503131e-12; // 1e4 * DBL_EPSILON
    const double ax = gax[i], ay = gay[i], az = gaz[i];
    const double bx = gbx[i], by = gby[i], bz = gbz[i];
    const double tx = ax + bx, ty = ay + by, tz = az + bz;
    double nda = sqrt(ax * ax + ay * ay + az * az);
    double ndb = sqrt(bx * bx + by * by + bz * bz);
    double nd = sqrt(tx * tx + ty * ty + tz * tz);
    if (nda < floor_nd)
      nda = floor_nd;
    if (ndb < floor_nd)
      ndb = floor_nd;
    if (nd < floor_nd)
      nd = floor_nd;
    saa = nda * nda;
    sbb = ndb * ndb;
    const double sab = 0.5 * (nd * nd - saa - sbb);
    sigma_c[3 * i] = saa;
    sigma_c[3 * i + 1] = sab;
    sigma_c[3 * i + 2] = sbb;
  }
  if (has_tau) {
    tau_p[2 * i] = libxc_c2_project_tau_dev(ra, saa, taua[i], eps_rho, eps_tau,
                                            NULL, NULL, NULL, NULL);
    tau_p[2 * i + 1] = libxc_c2_project_tau_dev(
        rb, sbb, taub[i], eps_rho, eps_tau, NULL, NULL, NULL, NULL);
  }
}

void fft_gpu_launch_xc_prep_chunk_uks(
    const double *rhoa, const double *rhob, const double *gax,
    const double *gay, const double *gaz, const double *gbx, const double *gby,
    const double *gbz, const double *taua, const double *taub, double *rho_c,
    double *sigma_c, double *tau_p, const int has_grad, const int has_tau,
    const double eps_rho, const double eps_tau, const int n,
    offloadStream_t stream) {
  if (n <= 0)
    return;
  const int threadsPerBlock = 256;
  const int numBlocks = (n + threadsPerBlock - 1) / threadsPerBlock;
  pw_xc_prep_chunk_uks<<<numBlocks, threadsPerBlock, 0, stream>>>(
      rhoa, rhob, gax, gay, gaz, gbx, gby, gbz, taua, taub, rho_c, sigma_c,
      tau_p, has_grad, has_tau, eps_rho, eps_tau, n);
}

__global__ void pw_xc_accum_chunk_uks(
    const double *__restrict__ raw_rhoa, const double *__restrict__ raw_rhob,
    const double *__restrict__ rho_c, const double *__restrict__ sigma_c,
    const double *__restrict__ raw_taua, const double *__restrict__ raw_taub,
    const double *__restrict__ zk_in, const double *__restrict__ vrho_c,
    const double *__restrict__ vsig_c, const double *__restrict__ vtau_c,
    double *__restrict__ vrhoa_acc, double *__restrict__ vrhob_acc,
    double *__restrict__ vsaa_acc, double *__restrict__ vsab_acc,
    double *__restrict__ vsbb_acc, double *__restrict__ vtaua_acc,
    double *__restrict__ vtaub_acc, double *__restrict__ exc_sum_dev,
    const int fam, const double sc, const double eps_rho, const double eps_tau,
    const int n) {
  __shared__ double sdata[256];
  const size_t i =
      (size_t)blockIdx.x * (size_t)blockDim.x + (size_t)threadIdx.x;
  double local_e = 0.0;
  if (i < (size_t)n) {
    const double ra = rho_c[2 * i];
    const double rb = rho_c[2 * i + 1];
    const double zk = zk_in[i];
    local_e = sc * zk * (ra + rb);

    double vra = vrho_c[2 * i];
    double vrb = vrho_c[2 * i + 1];
    double vsaa = (fam >= 1) ? vsig_c[3 * i] : 0.0;
    double vsab = (fam >= 1) ? vsig_c[3 * i + 1] : 0.0;
    double vsbb = (fam >= 1) ? vsig_c[3 * i + 2] : 0.0;
    double vta = (fam == 2) ? vtau_c[2 * i] : 0.0;
    double vtb = (fam == 2) ? vtau_c[2 * i + 1] : 0.0;

    // 1. libxc_spin_floor_pullback
    if (ra < eps_rho || rb < eps_rho) {
      const double ntot = ra + rb;
      if (ntot >= eps_rho) {
        const double ma = (ra > eps_rho) ? ra : eps_rho;
        const double mb = (rb > eps_rho) ? rb : eps_rho;
        const double m = ma + mb;
        const double ratio = ntot / m;
        const double fval = m * zk;
        const double da = (ra >= eps_rho) ? 1.0 : 0.0;
        const double db = (rb >= eps_rho) ? 1.0 : 0.0;
        vra = ratio * da * vra + ((1.0 - ratio * da) / m) * fval;
        vrb = ratio * db * vrb + ((1.0 - ratio * db) / m) * fval;
        vsaa *= ratio;
        vsab *= ratio;
        vsbb *= ratio;
        vta *= ratio;
        vtb *= ratio;
      }
    }

    // 2. libxc_mgga_tau_pullback (per spin channel)
    if (fam == 2) {
      double dt0, dt1, dt2;
      int act = 0;
      libxc_c2_project_tau_dev(ra, sigma_c[3 * i], raw_taua[i], eps_rho,
                               eps_tau, &dt0, &dt1, &dt2, &act);
      if (act) {
        vra += vta * dt0;
        vsaa += vta * dt1;
        vta *= dt2;
      }
      act = 0;
      libxc_c2_project_tau_dev(rb, sigma_c[3 * i + 2], raw_taub[i], eps_rho,
                               eps_tau, &dt0, &dt1, &dt2, &act);
      if (act) {
        vrb += vtb * dt0;
        vsbb += vtb * dt1;
        vtb *= dt2;
      }
    }

    // 3. libxc_spin_density_pullback
    if (raw_rhoa[i] < 0.0)
      vra = 0.0;
    if (raw_rhob[i] < 0.0)
      vrb = 0.0;

    vrhoa_acc[i] += sc * vra;
    vrhob_acc[i] += sc * vrb;
    if (fam >= 1) {
      vsaa_acc[i] += sc * vsaa;
      vsab_acc[i] += sc * vsab;
      vsbb_acc[i] += sc * vsbb;
    }
    if (fam == 2) {
      vtaua_acc[i] += sc * vta;
      vtaub_acc[i] += sc * vtb;
    }
  }
  const int tid = threadIdx.x;
  sdata[tid] = local_e;
  __syncthreads();
  for (int stride = 128; stride > 0; stride >>= 1) {
    if (tid < stride)
      sdata[tid] += sdata[tid + stride];
    __syncthreads();
  }
  if (tid == 0)
    atomicAdd(exc_sum_dev, sdata[0]);
}

void fft_gpu_launch_xc_accum_chunk_uks(
    const double *raw_rhoa, const double *raw_rhob, const double *rho_c,
    const double *sigma_c, const double *raw_taua, const double *raw_taub,
    const double *zk, const double *vrho_c, const double *vsig_c,
    const double *vtau_c, double *vrhoa_acc, double *vrhob_acc,
    double *vsaa_acc, double *vsab_acc, double *vsbb_acc, double *vtaua_acc,
    double *vtaub_acc, double *exc_sum_dev, const int fam, const double sc,
    const double eps_rho, const double eps_tau, const int n,
    offloadStream_t stream) {
  if (n <= 0)
    return;
  const int threadsPerBlock = 256;
  const int numBlocks = (n + threadsPerBlock - 1) / threadsPerBlock;
  pw_xc_accum_chunk_uks<<<numBlocks, threadsPerBlock, 0, stream>>>(
      raw_rhoa, raw_rhob, rho_c, sigma_c, raw_taua, raw_taub, zk, vrho_c,
      vsig_c, vtau_c, vrhoa_acc, vrhob_acc, vsaa_acc, vsab_acc, vsbb_acc,
      vtaua_acc, vtaub_acc, exc_sum_dev, fam, sc, eps_rho, eps_tau, n);
}

__global__ void
pw_xc_scale_drho_uks(double *__restrict__ gax, double *__restrict__ gay,
                     double *__restrict__ gaz, double *__restrict__ gbx,
                     double *__restrict__ gby, double *__restrict__ gbz,
                     const double *__restrict__ vsaa,
                     const double *__restrict__ vsab,
                     const double *__restrict__ vsbb, const double drho_cutoff,
                     double *__restrict__ virial6_dev, const int n) {
  __shared__ double sv[6][256];
  const size_t i =
      (size_t)blockIdx.x * (size_t)blockDim.x + (size_t)threadIdx.x;
  double v0 = 0.0, v1 = 0.0, v2 = 0.0, v3 = 0.0, v4 = 0.0, v5 = 0.0;
  if (i < (size_t)n) {
    const double floor_nd = 2.2204460492503131e-12;
    const double ax = gax[i], ay = gay[i], az = gaz[i];
    const double bx = gbx[i], by = gby[i], bz = gbz[i];
    const double tx = ax + bx, ty = ay + by, tz = az + bz;
    const double nda_r = sqrt(ax * ax + ay * ay + az * az);
    const double ndb_r = sqrt(bx * bx + by * by + bz * bz);
    const double nd_r = sqrt(tx * tx + ty * ty + tz * tz);
    const double nda_c = (nda_r > floor_nd) ? nda_r : floor_nd;
    const double ndb_c = (ndb_r > floor_nd) ? ndb_r : floor_nd;
    const double nd_c = (nd_r > floor_nd) ? nd_r : floor_nd;
    const double da_den = (nda_r > drho_cutoff) ? nda_r : drho_cutoff;
    const double db_den = (ndb_r > drho_cutoff) ? ndb_r : drho_cutoff;
    const double dt_den = (nd_r > drho_cutoff) ? nd_r : drho_cutoff;

    const double sab = vsab[i];
    const double ct = (dt_den > 0.0) ? (sab * (nd_c / dt_den)) : 0.0;
    const double ca =
        (da_den > 0.0) ? ((2.0 * vsaa[i] - sab) * (nda_c / da_den)) : 0.0;
    const double cb =
        (db_den > 0.0) ? ((2.0 * vsbb[i] - sab) * (ndb_c / db_den)) : 0.0;

    gax[i] = -(ca * ax + ct * tx);
    gay[i] = -(ca * ay + ct * ty);
    gaz[i] = -(ca * az + ct * tz);
    gbx[i] = -(cb * bx + ct * tx);
    gby[i] = -(cb * by + ct * ty);
    gbz[i] = -(cb * bz + ct * tz);

    if (virial6_dev != NULL) {
      v0 = -(ct * tx * tx + ca * ax * ax + cb * bx * bx);
      v1 = -(ct * tx * ty + ca * ax * ay + cb * bx * by);
      v2 = -(ct * tx * tz + ca * ax * az + cb * bx * bz);
      v3 = -(ct * ty * ty + ca * ay * ay + cb * by * by);
      v4 = -(ct * ty * tz + ca * ay * az + cb * by * bz);
      v5 = -(ct * tz * tz + ca * az * az + cb * bz * bz);
    }
  }
  if (virial6_dev != NULL) {
    const int tid = threadIdx.x;
    sv[0][tid] = v0;
    sv[1][tid] = v1;
    sv[2][tid] = v2;
    sv[3][tid] = v3;
    sv[4][tid] = v4;
    sv[5][tid] = v5;
    __syncthreads();
    for (int stride = 128; stride > 0; stride >>= 1) {
      if (tid < stride) {
        for (int k = 0; k < 6; k++)
          sv[k][tid] += sv[k][tid + stride];
      }
      __syncthreads();
    }
    if (tid == 0) {
      for (int k = 0; k < 6; k++)
        atomicAdd(virial6_dev + k, sv[k][0]);
    }
  }
}

void fft_gpu_launch_xc_scale_drho_uks(double *gax, double *gay, double *gaz,
                                      double *gbx, double *gby, double *gbz,
                                      const double *vsaa, const double *vsab,
                                      const double *vsbb,
                                      const double drho_cutoff,
                                      double *virial6_dev, const int n,
                                      offloadStream_t stream) {
  if (n <= 0)
    return;
  const int threadsPerBlock = 256;
  const int numBlocks = (n + threadsPerBlock - 1) / threadsPerBlock;
  pw_xc_scale_drho_uks<<<numBlocks, threadsPerBlock, 0, stream>>>(
      gax, gay, gaz, gbx, gby, gbz, vsaa, vsab, vsbb, drho_cutoff, virial6_dev,
      n);
}

#endif // defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)

// EOF
