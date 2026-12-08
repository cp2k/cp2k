/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2026 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: BSD-3-Clause                                     */
/*----------------------------------------------------------------------------*/

#ifndef FFT_GPU_KERNELS_H
#define FFT_GPU_KERNELS_H

#include "../../offload/offload_runtime.h"
#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)

#ifdef __cplusplus
extern "C" {
#endif

/*******************************************************************************
 * \brief Launcher for pw_real_to_complex kernel.
 * \author Ole Schuett
 ******************************************************************************/
void fft_gpu_launch_real_to_complex(const double *din, double *zout,
                                    const int ngpts, offloadStream_t stream);

/*******************************************************************************
 * \brief Launcher for pw_complex_to_real kernel.
 * \author Ole Schuett
 ******************************************************************************/
void fft_gpu_launch_complex_to_real(const double *zin, double *dout,
                                    const int ngpts, offloadStream_t stream);

/*******************************************************************************
 * \brief Launcher for pw_gather kernel.
 * \author Ole Schuett
 ******************************************************************************/
void fft_gpu_launch_gather(double *pwcc, const double *c, const double scale,
                           const int ngpts, const int *ghatmap,
                           offloadStream_t stream);

/*******************************************************************************
 * \brief Launcher for pw_scatter kernel.
 * \author Ole Schuett
 ******************************************************************************/
void fft_gpu_launch_scatter(double *c, const double *pwcc, const double scale,
                            const int ngpts, const int nmaps,
                            const int *ghatmap, offloadStream_t stream);


void fft_gpu_launch_yz_to_x_pack(const double *tb, double *rr, const int *yzp,
                                 const int *nray, const int ny, const int nz,
                                 const int nx, const int nm, const int np,
                                 offloadStream_t stream);

void fft_gpu_launch_x_to_yz_unpack(const double *rr, double *tb, const int *yzp,
                                   const int *nray, const int ny, const int nz,
                                   const int nx, const int nm, const int np,
                                   offloadStream_t stream);


void fft_gpu_launch_mul_ig(const double *in_g, double *out_g,
                           const double *g_vec, const int idir, const int ngpts,
                           offloadStream_t stream);

void fft_gpu_launch_acc_ig(const double *in_g, double *acc_g,
                           const double *g_vec, const int idir, const int ngpts,
                           offloadStream_t stream);

void fft_gpu_launch_xc_prep_chunk(const double *rho, const double *gx,
                                  const double *gy, const double *gz,
                                  const double *tau, double *sigma_out,
                                  double *tau_proj_out, const int has_grad,
                                  const int has_tau, const double eps_rho,
                                  const double eps_tau, const int n,
                                  offloadStream_t stream);

void fft_gpu_launch_xc_accum_chunk(const double *rho, const double *sigma,
                                   const double *raw_tau, const double *zk,
                                   const double *vrho_in, const double *vsigma_in,
                                   const double *vtau_in, double *vrho_acc,
                                   double *vsigma_acc, double *vtau_acc,
                                   double *exc_sum_dev, const int fam,
                                   const double sc, const double eps_rho,
                                   const double eps_tau, const int n,
                                   offloadStream_t stream);

void fft_gpu_launch_xc_scale_drho(double *gx, double *gy, double *gz,
                                  const double *vsigma,
                                  const double drho_cutoff,
                                  double *virial6_dev, const int n,
                                  offloadStream_t stream);

void fft_gpu_launch_add_complex_real_to_real(const double *zin, double *dout,
                                             const int n,
                                             offloadStream_t stream);

void fft_gpu_launch_add_complex_inplace(double *zout, const double *zadd,
                                        const int ngpts,
                                        offloadStream_t stream);

void fft_gpu_launch_gidx_scatter(double *fine_g, const double *coarse_g,
                                 const int *gidx, const int ng_coarse,
                                 offloadStream_t stream);

void fft_gpu_launch_gidx_gather(double *coarse_g, const double *fine_g,
                                const int *gidx, const int ng_coarse,
                                offloadStream_t stream);

void fft_gpu_launch_xc_prep_chunk_uks(
    const double *rhoa, const double *rhob,
    const double *gax, const double *gay, const double *gaz,
    const double *gbx, const double *gby, const double *gbz,
    const double *taua, const double *taub,
    double *rho_c, double *sigma_c, double *tau_p,
    const int has_grad, const int has_tau,
    const double eps_rho, const double eps_tau, const int n,
    offloadStream_t stream);

void fft_gpu_launch_xc_accum_chunk_uks(
    const double *raw_rhoa, const double *raw_rhob,
    const double *rho_c, const double *sigma_c,
    const double *raw_taua, const double *raw_taub,
    const double *zk, const double *vrho_c, const double *vsig_c, const double *vtau_c,
    double *vrhoa_acc, double *vrhob_acc,
    double *vsaa_acc, double *vsab_acc, double *vsbb_acc,
    double *vtaua_acc, double *vtaub_acc,
    double *exc_sum_dev, const int fam, const double sc,
    const double eps_rho, const double eps_tau, const int n,
    offloadStream_t stream);

void fft_gpu_launch_xc_scale_drho_uks(
    double *gax, double *gay, double *gaz,
    double *gbx, double *gby, double *gbz,
    const double *vsaa, const double *vsab, const double *vsbb,
    const double drho_cutoff, double *virial6_dev, const int n,
    offloadStream_t stream);

#ifdef __cplusplus
}
#endif

#endif // defined(__OFFLOAD) && !defined(__NO_OFFLOAD_FFT)
#endif

// EOF
