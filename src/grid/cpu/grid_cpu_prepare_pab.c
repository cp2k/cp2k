/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2027 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: BSD-3-Clause                                     */
/*----------------------------------------------------------------------------*/

#include <stdio.h>
#include <stdlib.h>

#include "../common/grid_common.h"
#include "grid_cpu_prepare_pab.h"

/*******************************************************************************
 * \brief Cab matrix container to be passed through prepare_pab to cab_add.
 * \author Ole Schuett
 ******************************************************************************/
typedef struct {
  double *data;
  const int n1;
} cab_store;

/*******************************************************************************
 * \brief Adds given value to matrix element cab[idx(b)][idx(a)].
 * \author Ole Schuett
 ******************************************************************************/
static inline void cab_add(cab_store *cab, const orbital a, const orbital b,
                           const double value) {
  cab->data[idx(b) * cab->n1 + idx(a)] += value;
}

#include "../common/grid_prepare_pab.h"

/*******************************************************************************
 * \brief Returns block size changes due to transformation grid_prepare_pab.
 * \author Ole Schuett
 ******************************************************************************/
void grid_cpu_prepare_get_ldiffs(const enum grid_func func, int *la_min_diff,
                                 int *la_max_diff, int *lb_min_diff,
                                 int *lb_max_diff) {
  const prepare_ldiffs ldiffs = prepare_get_ldiffs(func);
  *la_min_diff = ldiffs.la_min_diff;
  *la_max_diff = ldiffs.la_max_diff;
  *lb_min_diff = ldiffs.lb_min_diff;
  *lb_max_diff = ldiffs.lb_max_diff;
}

/*******************************************************************************
 * \brief Faster version of prepare_pab_DADB, which treats a whole sub-block.
 *        For each direction it first differentiates the orbitals on atom a and
 *        then those on atom b.
 ******************************************************************************/
static void prepare_pab_DADB_block(const int o1, const int o2, const int la_max,
                                   const int la_min, const int lb_max,
                                   const int lb_min, const double zeta,
                                   const double zetb, const int n1,
                                   const int n2, const double pab[n2][n1],
                                   const int n1_prep, const int n2_prep,
                                   double pab_prep[n2_prep][n1_prep]) {

  const int lmax = imax(la_max, lb_max);
  orbital_neighbors neighbors[ncoset(lmax)];
  get_orbital_neighbors(lmax, neighbors);

  for (int idir = 0; idir < 3; idir++) {
    for (int b = ncoset(lb_min - 1); b < ncoset(lb_max); b++) {
      double dpab[n1_prep];
      for (int a = 0; a < n1_prep; a++) {
        dpab[a] = 0.0;
      }
      for (int a = ncoset(la_min - 1); a < ncoset(la_max); a++) {
        const orbital_neighbors *na = &neighbors[a];
        const double pab_val = pab[o2 + b][o1 + a];
        dpab[na->down[idir]] += na->power[idir] * pab_val;
        dpab[na->up[idir]] -= 2.0 * zeta * pab_val;
      }
      const orbital_neighbors *nb = &neighbors[b];
      if (nb->power[idir] > 0) {
        const double prefactor = 0.5 * nb->power[idir];
        double *restrict pab_down = pab_prep[nb->down[idir]];
        GRID_PRAGMA_SIMD_LOOP
        for (int a = 0; a < n1_prep; a++) {
          pab_down[a] += prefactor * dpab[a];
        }
      }
      double *restrict pab_up = pab_prep[nb->up[idir]];
      GRID_PRAGMA_SIMD_LOOP
      for (int a = 0; a < n1_prep; a++) {
        pab_up[a] -= zetb * dpab[a];
      }
    }
  }
}

/*******************************************************************************
 * \brief Selects and transforms a sub-block of the given density matrix block.
 *        See grid_cpu_prepare_pab.h for details.
 * \author Ole Schuett
 ******************************************************************************/
void grid_cpu_prepare_pab(const enum grid_func func, const int o1, const int o2,
                          const int la_max, const int la_min, const int lb_max,
                          const int lb_min, const double zeta,
                          const double zetb, const int n1, const int n2,
                          const double pab[n2][n1], const int n1_prep,
                          const int n2_prep,
                          double pab_prep[n2_prep][n1_prep]) {

  if (func == GRID_FUNC_DADB) {
    prepare_pab_DADB_block(o1, o2, la_max, la_min, lb_max, lb_min, zeta, zetb,
                           n1, n2, pab, n1_prep, n2_prep, pab_prep);
    return;
  }

  cab_store cab = {.data = (double *)pab_prep, .n1 = n1_prep};

  for (int lxa = 0; lxa <= la_max; lxa++) {
    for (int lxb = 0; lxb <= lb_max; lxb++) {
      for (int lya = 0; lya <= la_max - lxa; lya++) {
        for (int lyb = 0; lyb <= lb_max - lxb; lyb++) {
          const int lza_start = imax(la_min - lxa - lya, 0);
          for (int lza = lza_start; lza <= la_max - lxa - lya; lza++) {
            const int lzb_start = imax(lb_min - lxb - lyb, 0);
            for (int lzb = lzb_start; lzb <= lb_max - lxb - lyb; lzb++) {
              const orbital a = {{lxa, lya, lza}};
              const orbital b = {{lxb, lyb, lzb}};
              const double pab_val = pab[o2 + idx(b)][o1 + idx(a)];
              prepare_pab(func, a, b, zeta, zetb, pab_val, &cab);
            }
          }
        }
      }
    }
  }
}

// EOF
