/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2026 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: MIT                                              */
/*----------------------------------------------------------------------------*/

/*
 *  libgrpp - a library for the evaluation of integrals over
 *            generalized relativistic pseudopotentials.
 *
 *  Copyright (C) 2021-2023 Alexander Oleynichenko
 */

#include "../base/cp_assert.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "grpp_angular_integrals.h"
#include "grpp_binomial.h"
#include "grpp_lmatrix.h"
#include "grpp_radial_type2_integral.h"
#include "grpp_spherical_harmonics.h"
#include "grpp_utils.h"
#include "libgrpp.h"

// A gradient can raise a basis shell by one before the angular expansion.
#define LAMBDA_MAX (LIBGRPP_MAX_BASIS_L + 1 + LIBGRPP_MAX_RPP_L)

typedef struct {
  int cart, x, y, z, index;
  double binomial, power[3];
} cartesian_term_t;

// Translate each Cartesian polynomial to the potential center once per shell.
static cartesian_term_t *expand_shell(const libgrpp_shell_t *shell,
                                      const double shift[3], int *count) {
  int n = 0;
  for (int i = 0; i < shell->cart_size; i++) {
    const int *l = shell->cart_list + 3 * i;
    n += (l[0] + 1) * (l[1] + 1) * (l[2] + 1);
  }
  cartesian_term_t *terms = malloc(n * sizeof(*terms));
  n = 0;
  for (int i = 0; i < shell->cart_size; i++) {
    const int *l = shell->cart_list + 3 * i;
    for (int x = shift[0] == 0.0 ? l[0] : 0; x <= l[0]; x++) {
      double bx = (x == l[0] ? 1.0 : libgrpp_binomial(l[0], x));
      double px = (x == l[0] ? 1.0 : pow(shift[0], l[0] - x));
      for (int y = shift[1] == 0.0 ? l[1] : 0; y <= l[1]; y++) {
        double bxy = bx * (y == l[1] ? 1.0 : libgrpp_binomial(l[1], y));
        double py = (y == l[1] ? 1.0 : pow(shift[1], l[1] - y));
        for (int z = shift[2] == 0.0 ? l[2] : 0; z <= l[2]; z++) {
          double bxyz = bxy * (z == l[2] ? 1.0 : libgrpp_binomial(l[2], z));
          double pz = (z == l[2] ? 1.0 : pow(shift[2], l[2] - z));
          int d = x + y + z;
          // A Cartesian index within degree d, preceded by all lower degrees.
          int nlm[] = {x, y, z};
          int index =
              d * (d + 1) * (d + 2) / 6 + libgrpp_cartesian_index(nlm, NULL);
          terms[n++] =
              (cartesian_term_t){i, x, y, z, index, bxyz, {px, py, pz}};
        }
      }
    }
  }
  *count = n;
  return terms;
}

// Each translated monomial has the same angular integrals in every
// Cartesian polynomial containing it. Fill only after radial screening.
typedef struct {
  int ready;
  double omega[2 * LIBGRPP_MAX_RPP_L + 1];
} angular_vector_t;

static const double *angular_vector(angular_vector_t *entry, int L, int lambda,
                                    const cartesian_term_t *term,
                                    const double *rsh) {
  if (!entry->ready) {
    for (int m = -L; m <= L; m++) {
      entry->omega[m + L] = libgrpp_angular_type2_integral(
          lambda, L, m, term->x, term->y, term->z, rsh);
    }
    entry->ready = 1;
  }
  return entry->omega;
}

/* The scalar projector contracts equal m components (McMurchie & Davidson,
 * 1981, Eqs. 23-24). Spin-orbit coupling inserts each angular momentum
 * matrix between the two vectors (Pitzer & Winter, 1991, p. 776). */
static void angular_sum(int L, const double *angular_momentum, const double *a,
                        const double *b, double sum[3]) {
  const int dim = 2 * L + 1;
  for (int m = 0; m < dim; m++) {
    if (!angular_momentum) {
      if (fabs(a[m]) >= 1e-16) {
        sum[0] += a[m] * b[m];
      }
      continue;
    }
    if (fabs(a[m]) < LIBGRPP_ZERO_THRESH) {
      continue;
    }
    for (int n = 0; n < dim; n++) {
      int k = m * dim + n;
      double lx = angular_momentum[k];
      double ly = angular_momentum[dim * dim + k];
      double lz = angular_momentum[2 * dim * dim + k];
      if (fabs(lx) < LIBGRPP_ZERO_THRESH && fabs(ly) < LIBGRPP_ZERO_THRESH &&
          fabs(lz) < LIBGRPP_ZERO_THRESH) {
        continue;
      }
      sum[0] += a[m] * b[n] * lx;
      sum[1] += a[m] * b[n] * ly;
      sum[2] += a[m] * b[n] * lz;
    }
  }
}

static void semilocal_integrals(libgrpp_shell_t *shell_A,
                                libgrpp_shell_t *shell_B, double *origin,
                                libgrpp_potential_t *potential, int spin_orbit,
                                double **matrix) {
  cp_assert(libgrpp_is_initialized());
  const int L = potential->L;
  cp_assert(L >= 0 && L <= LIBGRPP_MAX_RPP_L);
  const int ncomp = spin_orbit ? 3 : 1;
  const double factor_cutoff = spin_orbit ? LIBGRPP_ZERO_THRESH : 1e-13;
  const double radial_cutoff = spin_orbit ? LIBGRPP_ZERO_THRESH : 1e-16;
  const int size = shell_A->cart_size * shell_B->cart_size;
  for (int c = 0; c < ncomp; c++) {
    memset(matrix[c], 0, size * sizeof(double));
  }

  double ca[3], cb[3], ka[3], kb[3];
  double ca2 = 0.0, cb2 = 0.0;
  for (int axis = 0; axis < 3; axis++) {
    ca[axis] = origin[axis] - shell_A->origin[axis];
    cb[axis] = origin[axis] - shell_B->origin[axis];
    ca2 += ca[axis] * ca[axis];
    cb2 += cb[axis] * cb[axis];
    ka[axis] = -2.0 * (shell_A->alpha[0] * ca[axis]);
    kb[axis] = -2.0 * (shell_B->alpha[0] * cb[axis]);
  }
  // At zero displacement only the constant spherical harmonic survives.
  const int lambda_a = ca2 == 0.0 ? 0 : L + shell_A->L;
  const int lambda_b = cb2 == 0.0 ? 0 : L + shell_B->L;
  cp_assert(lambda_a <= LAMBDA_MAX && lambda_b <= LAMBDA_MAX);
  if (lambda_a < L - shell_A->L || lambda_b < L - shell_B->L) {
    return;
  }
  double *angular_momentum = NULL;
  if (spin_orbit) {
    int n = (2 * L + 1) * (2 * L + 1);
    angular_momentum = malloc(3 * n * sizeof(double));
    libgrpp_construct_angular_momentum_matrices_rsh(
        L, angular_momentum, angular_momentum + n, angular_momentum + 2 * n);
  }

  double rsh_a[LAMBDA_MAX + 1][2 * LAMBDA_MAX + 1];
  double rsh_b[LAMBDA_MAX + 1][2 * LAMBDA_MAX + 1];
  for (int l = 0; l <= lambda_a; l++) {
    libgrpp_evaluate_real_spherical_harmonics_array(l, ka, rsh_a[l]);
  }
  for (int l = 0; l <= lambda_b; l++) {
    libgrpp_evaluate_real_spherical_harmonics_array(l, kb, rsh_b[l]);
  }

  int n_max = shell_A->L + shell_B->L;
  double *radial = libgrpp_tabulate_radial_type2_integrals(
      lambda_a, lambda_b, n_max, ca2, cb2, potential, shell_A, shell_B);
  int na, nb;
  cartesian_term_t *bra = expand_shell(shell_A, ca, &na);
  cartesian_term_t *ket = expand_shell(shell_B, cb, &nb);
  // A degree-d monomial admits at most d+1 different lambda values.
  int la_max = shell_A->L, lb_max = shell_B->L;
  int slots_a = (la_max + 1) * (la_max + 2) * (la_max + 3) / 6 * (la_max + 1);
  int slots_b = (lb_max + 1) * (lb_max + 2) * (lb_max + 3) / 6 * (lb_max + 1);
  angular_vector_t *table = calloc(slots_a + slots_b, sizeof(*table));
  for (int i = 0; i < na; i++) {
    const cartesian_term_t *a = bra + i;
    int da = a->x + a->y + a->z;
    int la_min = int_max2(L - da, (L + da) % 2);
    angular_vector_t *ta = table + a->index * (la_max + 1);
    for (int j = 0; j < nb; j++) {
      const cartesian_term_t *b = ket + j;
      double factor = a->binomial * b->binomial * a->power[0] * a->power[1] *
                      a->power[2] * b->power[0] * b->power[1] * b->power[2];
      if (fabs(factor) < factor_cutoff) {
        continue;
      }
      int db = b->x + b->y + b->z;
      double sum[3] = {0};
      // Only lambda with the parity of L + degree contributes.
      angular_vector_t *tb = table + slots_a + b->index * (lb_max + 1);
      int lb_min = int_max2(L - db, (L + db) % 2);
      for (int la = la_min; la <= L + da && la <= lambda_a; la += 2) {
        for (int lb = lb_min; lb <= L + db && lb <= lambda_b; lb += 2) {
          double q = radial[(la * (lambda_b + 1) + lb) * (n_max + 1) + da + db];
          if (fabs(q) < radial_cutoff) {
            continue;
          }
          double angular[3] = {0};
          const double *va =
              angular_vector(ta + (la - la_min) / 2, L, la, a, rsh_a[la]);
          const double *vb =
              angular_vector(tb + (lb - lb_min) / 2, L, lb, b, rsh_b[lb]);
          angular_sum(L, angular_momentum, va, vb, angular);
          for (int c = 0; c < ncomp; c++) {
            sum[c] += q * angular[c];
          }
        }
      }
      int idx = a->cart * shell_B->cart_size + b->cart;
      for (int c = 0; c < ncomp; c++) {
        matrix[c][idx] += factor * sum[c];
      }
    }
  }
  for (int c = 0; c < ncomp; c++) {
    for (int i = 0; i < size; i++) {
      matrix[c][i] *= 16.0 * M_PI * M_PI;
    }
  }
  free(table);
  free(bra);
  free(ket);
  free(angular_momentum);
  free(radial);
}

/**
 * Evaluation of type 2 RPP integrals (scalar-relativistic semilocal RPP with
 * L-projectors).
 */
void libgrpp_type2_integrals(libgrpp_shell_t *shell_A, libgrpp_shell_t *shell_B,
                             double *rpp_origin, libgrpp_potential_t *potential,
                             double *matrix) {
  double *components[] = {matrix};
  semilocal_integrals(shell_A, shell_B, rpp_origin, potential, 0, components);
}

/**
 * Evaluation of spin-orbit ("type 3") RPP integrals.
 *
 * The theoretical outline is given in the paper:
 * R. M. Pitzer, N. W. Winter. Spin-orbit (core) and core potential integrals.
 * Int. J. Quantum Chem. 40(6), 773 (1991). doi: 10.1002/qua.560400606
 * However, the formula on page 776 of Pitzer & Winter is not reproduced in the
 * code exactly.
 */
void libgrpp_spin_orbit_integrals(libgrpp_shell_t *shell_A,
                                  libgrpp_shell_t *shell_B, double *rpp_origin,
                                  libgrpp_potential_t *potential,
                                  double *so_x_matrix, double *so_y_matrix,
                                  double *so_z_matrix) {
  double *components[] = {so_x_matrix, so_y_matrix, so_z_matrix};
  semilocal_integrals(shell_A, shell_B, rpp_origin, potential, 1, components);
}
