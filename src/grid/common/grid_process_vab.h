/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2027 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: BSD-3-Clause                                     */
/*----------------------------------------------------------------------------*/

#include "../../base/cp_assert.h"
#include "grid_common.h"
#include <stdbool.h>

/*******************************************************************************
 * \brief Cab matrix container used by the scalar contraction.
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

/*******************************************************************************
 * \brief Add one ordinary product to the derivatives of an orbital pair.
 *        For tau, all components share the same shifted orbitals and weight.
 ******************************************************************************/
static void add_derivatives(const orbital a, const orbital b, const double zeta,
                            const double zetb, const double rab[3],
                            const cab_store *cab, const double weight,
                            double f[2][3], double v[2][3][3]) {
  const double h = cab_get(cab, a, b);
  double first[3];
  for (int i = 0; i < 3; i++) {
    first[i] = cab_get(cab, up(i, a), b);
    f[0][i] +=
        weight * (2.0 * zeta * first[i] - a.l[i] * cab_get(cab, down(i, a), b));
    f[1][i] += weight * (2.0 * zetb * (first[i] - rab[i] * h) -
                         b.l[i] * cab_get(cab, a, down(i, b)));
  }
  if (v != NULL) {
    for (int i = 0; i < 3; i++) {
      for (int j = 0; j < 3; j++) {
        const double aa = cab_get(cab, up(i, up(j, a)), b);
        const double bb =
            aa - first[i] * rab[j] - first[j] * rab[i] + h * rab[j] * rab[i];
        // At b_j = 0, raising the clamped lower orbital can exceed lb_max.
        const double angular_b =
            b.l[j] == 0 ? 0.0 : b.l[j] * cab_get(cab, a, up(i, down(j, b)));
        v[0][i][j] += weight * (2.0 * zeta * aa -
                                a.l[j] * cab_get(cab, up(i, down(j, a)), b));
        v[1][i][j] += weight * (2.0 * zetb * bb - angular_b);
      }
    }
  }
}

/*******************************************************************************
 * \brief Apply the same tau expansion to H and any requested derivatives.
 ******************************************************************************/
static double get_tau(const orbital a, const orbital b, const double zeta,
                      const double zetb, const double rab[3],
                      const cab_store *cab, double f[2][3], double v[2][3][3]) {
  double h = 0.0;
  for (int k = 0; k < 3; k++) {
    const orbital ad = down(k, a), au = up(k, a);
    const orbital bd = down(k, b), bu = up(k, b);
    const orbital as[4] = {ad, au, ad, au};
    const orbital bs[4] = {bd, bd, bu, bu};
    const double w[4] = {0.5 * a.l[k] * b.l[k], -zeta * b.l[k], -a.l[k] * zetb,
                         2.0 * zeta * zetb};
    for (int t = 0; t < 4; t++) {
      if (w[t] == 0.0) {
        continue;
      }
      h += w[t] * cab_get(cab, as[t], bs[t]);
      if (f != NULL) {
        add_derivatives(as[t], bs[t], zeta, zetb, rab, cab, w[t], f, v);
      }
    }
  }
  return h;
}

/*******************************************************************************
 * \brief Scalar contraction for the reference backend, explicit matrix
 *        derivatives and the tau Hamiltonian.
 ******************************************************************************/
static void process_vab(const int la_max, const int la_min, const int lb_max,
                        const int lb_min, const double zeta, const double zetb,
                        const double rab[3], const cab_store *cab,
                        const bool compute_tau, const int o1, const int o2,
                        const int n1, const int n2, const double pab[n2][n1],
                        double hab[n2][n1], double forces[2][3],
                        double virials[2][3][3], double hdab[n2][n1][3],
                        double hadb[n2][n1][3], double a_hdab[n2][n1][3][3]) {

  const bool matrix = hdab != NULL || hadb != NULL || a_hdab != NULL;
  cp_assert(!compute_tau || !matrix);
  const bool derivatives = forces != NULL || virials != NULL || matrix;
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
              const int ia = o1 + idx(a);
              const int ib = o2 + idx(b);
              double f[2][3] = {0}, v[2][3][3] = {0};
              double (*stress)[3][3] = (virials || a_hdab) ? v : NULL;
              if (compute_tau) {
                hab[ib][ia] += get_tau(a, b, zeta, zetb, rab, cab,
                                       derivatives ? f : NULL, stress);
              } else {
                hab[ib][ia] += cab_get(cab, a, b);
                if (derivatives) {
                  add_derivatives(a, b, zeta, zetb, rab, cab, 1.0, f, stress);
                }
              }

              if (forces != NULL || virials != NULL) {
                const double p = pab[ib][ia];
                for (int m = 0; m < 2; m++) {
                  for (int i = 0; i < 3; i++) {
                    if (forces != NULL) {
                      forces[m][i] += p * f[m][i];
                    }
                    if (virials != NULL) {
                      for (int j = 0; j < 3; j++) {
                        virials[m][i][j] += p * v[m][i][j];
                      }
                    }
                  }
                }
              }
              if (matrix) {
                for (int i = 0; i < 3; i++) {
                  if (hdab != NULL) {
                    hdab[ib][ia][i] += f[0][i];
                  }
                  if (hadb != NULL) {
                    hadb[ib][ia][i] += f[1][i];
                  }
                  if (a_hdab != NULL) {
                    for (int j = 0; j < 3; j++) {
                      a_hdab[ib][ia][i][j] += v[0][i][j];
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
}

/*******************************************************************************
 * \brief Differences in angular momentum.
 * \author Ole Schuett
 ******************************************************************************/
typedef struct {
  int la_max_diff;
  int la_min_diff;
  int lb_max_diff;
  int lb_min_diff;
} process_ldiffs;

/*******************************************************************************
 * \brief Returns difference in angular momentum range for given flags.
 * \author Ole Schuett
 ******************************************************************************/
static process_ldiffs process_get_ldiffs(bool calculate_forces,
                                         bool calculate_virial,
                                         bool compute_tau) {
  process_ldiffs ldiffs;

  ldiffs.la_max_diff = 0;
  ldiffs.lb_max_diff = 0;
  ldiffs.la_min_diff = 0;
  ldiffs.lb_min_diff = 0;

  if (calculate_forces || calculate_virial) {
    ldiffs.la_max_diff += 1; // for deriv. of gaussian, unimportant which one
    ldiffs.la_min_diff -= 1;
    ldiffs.lb_min_diff -= 1;
  }

  if (calculate_virial) {
    // Both centers use the doubly raised A shell. The angular term on B
    // lowers one power before raising another, preserving its total degree.
    ldiffs.la_max_diff += 1;
  }

  if (compute_tau) {
    ldiffs.la_max_diff += 1;
    ldiffs.lb_max_diff += 1;
    ldiffs.la_min_diff -= 1;
    ldiffs.lb_min_diff -= 1;
  }

  return ldiffs;
}

// EOF
