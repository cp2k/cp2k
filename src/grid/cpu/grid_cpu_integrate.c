/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2026 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: BSD-3-Clause                                     */
/*----------------------------------------------------------------------------*/

#include "../../base/cp_assert.h"
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define GRID_DO_COLLOCATE 0
#include "../common/grid_common.h"
#include "grid_cpu_collint.h"
#include "grid_cpu_integrate.h"
#include "grid_cpu_prepare_pab.h"

/*******************************************************************************
 * \brief Cab matrix container to be passed through get_force/virial to cab_get.
 * \author Ole Schuett
 ******************************************************************************/
typedef struct {
  const double *data;
  const int m1;
} cab_store;

/*******************************************************************************
 * \brief Returns matrix element cab[idx(b)][idx(a)].
 * \author Ole Schuett
 ******************************************************************************/
static inline double cab_get(const cab_store *cab, const orbital a,
                             const orbital b) {
  return cab->data[idx(b) * cab->m1 + idx(a)];
}

#include "../common/grid_process_vab.h"

/*******************************************************************************
 * \brief Contract ordinary potential integrals with the density before
 *        assembling the forces and virials of a primitive pair.
 ******************************************************************************/
static void contract_derivatives(const int la_max, const int la_min,
                                 const int lb_max, const int lb_min,
                                 const double zeta, const double zetb,
                                 const double rab[3], const cab_store *cab,
                                 const int o1, const int o2, const int n1,
                                 const int n2, const double pab[n2][n1],
                                 double hab[n2][n1], double forces[2][3],
                                 double virials[2][3][3]) {

  // Each Cartesian orbital occurs in many products. Compute the indices of
  // its shifted powers once, using the same ordering for both centers.
  typedef struct {
    int power[3], lower[3], raise[3], raise_twice[6], lower_raise[3][3];
  } orbital_shifts;
  const int na = ncoset(la_max);
  const int nb = ncoset(lb_max);
  orbital_shifts shifts[imax(na, nb)];
  for (int l = imin(la_min, lb_min); l <= imax(la_max, lb_max); l++) {
    for (int x = 0; x <= l; x++) {
      for (int y = 0; y <= l - x; y++) {
        const orbital a = {{x, y, l - x - y}};
        orbital_shifts *s = &shifts[idx(a)];
        int k = 0;
        for (int i = 0; i < 3; i++) {
          s->power[i] = a.l[i];
          s->lower[i] = idx(down(i, a));
          if (l <= la_max) {
            s->raise[i] = idx(up(i, a));
            if (virials != NULL) {
              for (int j = 0; j <= i; j++) {
                s->raise_twice[k++] = idx(up(i, up(j, a)));
              }
            }
          }
          if (virials != NULL) {
            for (int j = 0; j < 3; j++) {
              // A vanishing angular prefactor still needs a valid index.
              s->lower_raise[j][i] =
                  a.l[j] == 0 ? idx(a) : idx(up(i, down(j, a)));
            }
          }
        }
      }
    }
  }

  // Moments about A are shared by both Gaussians since r-B = (r-A) - rab.
  // Only the second moment is symmetric. Keep all nine angular terms.
  double zeroth = 0.0, first[3] = {0}, second[6] = {0};
  double lower_a[3] = {0}, lower_b[3] = {0};
  double angular_a[3][3] = {0}, angular_b[3][3] = {0};
  const int stride = cab->m1;
  for (int b = ncoset(lb_min - 1); b < nb; b++) {
    const orbital_shifts *sb = &shifts[b];
    const double *row = cab->data + b * stride;
    for (int a = ncoset(la_min - 1); a < na; a++) {
      const orbital_shifts *sa = &shifts[a];
      const double p = pab[o2 + b][o1 + a];
      hab[o2 + b][o1 + a] += row[a];
      zeroth += p * row[a];
      for (int i = 0; i < 3; i++) {
        first[i] += p * row[sa->raise[i]];
        lower_a[i] += p * sa->power[i] * row[sa->lower[i]];
        lower_b[i] += p * sb->power[i] * cab->data[sb->lower[i] * stride + a];
      }
      if (virials != NULL) {
        for (int k = 0; k < 6; k++) {
          second[k] += p * row[sa->raise_twice[k]];
        }
        for (int j = 0; j < 3; j++) {
          const double pa = p * sa->power[j];
          const double pb = p * sb->power[j];
          for (int i = 0; i < 3; i++) {
            angular_a[i][j] += pa * row[sa->lower_raise[j][i]];
            angular_b[i][j] +=
                pb * cab->data[sb->lower_raise[j][i] * stride + a];
          }
        }
      }
    }
  }

  for (int i = 0; i < 3; i++) {
    forces[0][i] += 2.0 * zeta * first[i] - lower_a[i];
    forces[1][i] += 2.0 * zetb * (first[i] - rab[i] * zeroth) - lower_b[i];
    if (virials != NULL) {
      for (int j = 0; j < 3; j++) {
        const int hi = imax(i, j);
        const double second_a = second[hi * (hi + 1) / 2 + imin(i, j)];
        const double second_b = second_a - rab[i] * first[j] -
                                rab[j] * first[i] + rab[i] * rab[j] * zeroth;
        virials[0][i][j] += 2.0 * zeta * second_a - angular_a[i][j];
        virials[1][i][j] += 2.0 * zetb * second_b - angular_b[i][j];
      }
    }
  }
}

/*******************************************************************************
 * \brief Adds 0.5 * (nabla pgf_a) * (nabla pgf_b) integrals to hab. For each
 *        direction it first differentiates the orbitals on atom b and then
 *        those on atom a. Equivalent to calling get_hab with compute_tau=true.
 ******************************************************************************/
static void add_hab_tau(const int la_max, const int la_min, const int lb_max,
                        const int lb_min, const double zeta, const double zetb,
                        const cab_store *cab, const int o1, const int o2,
                        const int n1, const int n2, double hab[n2][n1]) {

  const int lmax = imax(la_max, lb_max);
  orbital_neighbors neighbors[ncoset(lmax)];
  get_orbital_neighbors(lmax, neighbors);
  const int m1 = cab->m1;

  for (int idir = 0; idir < 3; idir++) {
    for (int b = ncoset(lb_min - 1); b < ncoset(lb_max); b++) {
      const orbital_neighbors *nb = &neighbors[b];
      const double *cab_down = &cab->data[nb->down[idir] * m1];
      const double *cab_up = &cab->data[nb->up[idir] * m1];
      const double power_b = nb->power[idir];
      double dcab[m1];
      GRID_PRAGMA_SIMD_LOOP
      for (int a = 0; a < m1; a++) {
        dcab[a] = 0.5 * power_b * cab_down[a] - zetb * cab_up[a];
      }
      for (int a = ncoset(la_min - 1); a < ncoset(la_max); a++) {
        const orbital_neighbors *na = &neighbors[a];
        hab[o2 + b][o1 + a] += na->power[idir] * dcab[na->down[idir]] -
                               2.0 * zeta * dcab[na->up[idir]];
      }
    }
  }
}

/*******************************************************************************
 * \brief Integrates a single task. See grid_cpu_integrate.h for details.
 * \author Ole Schuett
 ******************************************************************************/
void grid_cpu_integrate_pgf_product(
    const bool orthorhombic, const bool compute_tau, const int border_mask,
    const int la_max, const int la_min, const int lb_max, const int lb_min,
    const double zeta, const double zetb, const double dh[3][3],
    const double dh_inv[3][3], const double ra[3], const double rab[3],
    const int npts_global[3], const int npts_local[3], const int shift_local[3],
    const int border_width[3], const double radius, const int o1, const int o2,
    const int n1, const int n2, const double *grid, double hab[n2][n1],
    const double pab[n2][n1], double forces[2][3], double virials[2][3][3],
    double hdab[n2][n1][3], double hadb[n2][n1][3],
    double a_hdab[n2][n1][3][3]) {

  const bool calculate_forces = (forces != NULL || hdab != NULL);
  const bool calculate_virial = (virials != NULL || a_hdab != NULL);
  cp_assert(!calculate_virial || calculate_forces);

  // Ordinary potential integrals can accumulate directly into H_ab.
  if (!compute_tau && !calculate_forces && !calculate_virial && hadb == NULL) {
    cab_to_grid(orthorhombic, border_mask, la_max, la_min, lb_max, lb_min, zeta,
                zetb, 1.0, dh, dh_inv, ra, rab, npts_global, npts_local,
                shift_local, border_width, radius, n1, &hab[o2][o1], grid);
    return;
  }

  const process_ldiffs ldiffs =
      process_get_ldiffs(calculate_forces, calculate_virial, compute_tau);
  int la_max_local = la_max + ldiffs.la_max_diff;
  int lb_max_local = lb_max + ldiffs.lb_max_diff;
  int la_min_local = imax(0, la_min + ldiffs.la_min_diff);
  int lb_min_local = imax(0, lb_min + ldiffs.lb_min_diff);

  const int m1 = ncoset(la_max_local);
  const int m2 = ncoset(lb_max_local);
  double cab[m2 * m1];
  memset(cab, 0, m2 * m1 * sizeof(double));

  const cab_store cab_obj = {.data = cab, .m1 = m1};

  const double rscale = 1.0; // TODO: remove rscale from cab_to_grid
  cab_to_grid(orthorhombic, border_mask, la_max_local, la_min_local,
              lb_max_local, lb_min_local, zeta, zetb, rscale, dh, dh_inv, ra,
              rab, npts_global, npts_local, shift_local, border_width, radius,
              m1, cab, grid);

  if (!compute_tau && forces != NULL && hdab == NULL && hadb == NULL &&
      a_hdab == NULL) {
    contract_derivatives(la_max, la_min, lb_max, lb_min, zeta, zetb, rab,
                         &cab_obj, o1, o2, n1, n2, pab, hab, forces, virials);
    return;
  }

  if (compute_tau && hdab == NULL && hadb == NULL && a_hdab == NULL) {
    add_hab_tau(la_max, la_min, lb_max, lb_min, zeta, zetb, &cab_obj, o1, o2,
                n1, n2, hab);
    if (forces != NULL) {
      // Move the derivatives from the integrals over to the density matrix.
      const int la_max_prep = la_max + 1, lb_max_prep = lb_max + 1;
      const int n1_prep = ncoset(la_max_prep), n2_prep = ncoset(lb_max_prep);
      double pab_prep[n2_prep][n1_prep], hab_dummy[n2_prep][n1_prep];
      memset(pab_prep, 0, sizeof(pab_prep));
      memset(hab_dummy, 0, sizeof(hab_dummy));
      grid_cpu_prepare_pab(GRID_FUNC_DADB, o1, o2, la_max, la_min, lb_max,
                           lb_min, zeta, zetb, n1, n2, pab, n1_prep, n2_prep,
                           pab_prep);
      contract_derivatives(la_max_prep, imax(0, la_min - 1), lb_max_prep,
                           imax(0, lb_min - 1), zeta, zetb, rab, &cab_obj, 0, 0,
                           n1_prep, n2_prep, pab_prep, hab_dummy, forces,
                           virials);
    }
    return;
  }

  //  cab contains all the information needed to find the elements of hab
  //  and optionally of derivatives of these elements
  for (int la = la_min; la <= la_max; la++) {
    for (int ax = 0; ax <= la; ax++) {
      for (int ay = 0; ay <= la - ax; ay++) {
        const int az = la - ax - ay;
        const orbital a = {{ax, ay, az}};
        for (int lb = lb_min; lb <= lb_max; lb++) {
          for (int bx = 0; bx <= lb; bx++) {
            for (int by = 0; by <= lb - bx; by++) {
              const int bz = lb - bx - by;
              const orbital b = {{bx, by, bz}};

              // Update hab block.
              hab[o2 + idx(b)][o1 + idx(a)] +=
                  get_hab(a, b, zeta, zetb, &cab_obj, compute_tau);

              // Update forces.
              if (forces != NULL) {
                const double pabval = pab[o2 + idx(b)][o1 + idx(a)];
                for (int i = 0; i < 3; i++) {
                  forces[0][i] += pabval * get_force_a(a, b, i, zeta, zetb,
                                                       &cab_obj, compute_tau);
                  forces[1][i] += pabval * get_force_b(a, b, i, zeta, zetb, rab,
                                                       &cab_obj, compute_tau);
                }
              }

              // Update virials.
              if (virials != NULL) {
                const double pabval = pab[o2 + idx(b)][o1 + idx(a)];
                for (int i = 0; i < 3; i++) {
                  for (int j = 0; j < 3; j++) {
                    virials[0][i][j] +=
                        pabval * get_virial_a(a, b, i, j, zeta, zetb, &cab_obj,
                                              compute_tau);
                    virials[1][i][j] +=
                        pabval * get_virial_b(a, b, i, j, zeta, zetb, rab,
                                              &cab_obj, compute_tau);
                  }
                }
              }

              // Update hdab, hadb, and a_hdab (not used in batch mode).
              if (hdab != NULL) {
                cp_assert(!compute_tau);
                for (int i = 0; i < 3; i++) {
                  hdab[o2 + idx(b)][o1 + idx(a)][i] +=
                      get_force_a(a, b, i, zeta, zetb, &cab_obj, false);
                }
              }
              if (hadb != NULL) {
                cp_assert(!compute_tau);
                for (int i = 0; i < 3; i++) {
                  hadb[o2 + idx(b)][o1 + idx(a)][i] +=
                      get_force_b(a, b, i, zeta, zetb, rab, &cab_obj, false);
                }
              }
              if (a_hdab != NULL) {
                cp_assert(!compute_tau);
                for (int i = 0; i < 3; i++) {
                  for (int j = 0; j < 3; j++) {
                    a_hdab[o2 + idx(b)][o1 + idx(a)][i][j] +=
                        get_virial_a(a, b, i, j, zeta, zetb, &cab_obj, false);
                  }
                }
              }
            }
          }
        }
      }
    }
  }
}

// EOF
