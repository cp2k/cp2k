/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2026 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: GPL-2.0-or-later                                 */
/*----------------------------------------------------------------------------*/

#pragma once

#ifdef __cplusplus
extern "C" {
#endif

// Host views borrowed from ecp_gpu.F for the duration of a call. All arrays
// are column-major. A null weights pointer denotes a relativistic channel.
// With forces, the projection has four blocks of k columns (value, dx, dy,
// dz). The reduction returns three Cartesian components per column.
typedef struct {
  int nr, nh, order, k, np, nangle, nterm, forces;
  const double *nodes, *weights, *exps, *angles;
  const int *columns, *terms;
  const double *coeff, *density;
  double *v, *gradient;
  // Optional channel compression. The row map is zero-based. Ranks stay on the
  // host.
  int compact, nweights, nl;
  const int *row_map, *ranks;
} cp2k_ecp_job;

// Return zero if the caller should evaluate the integrals on the CPU.
int cp2k_ecp_batch(int count, const cp2k_ecp_job *jobs);
int cp2k_ecp_relativistic(const cp2k_ecp_job *job, int l, int na, int nc,
                          const double *metric, const double *scale,
                          const double *op, double *out);
int cp2k_upf_moments(int nr, int nb, int np, int degree, int order,
                     double distance, const double *nodes, const double *beta,
                     const double *exponents, double *out);
void cp2k_ecp_release(void);

#ifdef __cplusplus
}
#endif
