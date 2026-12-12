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
  int cart, x, y, z;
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
    for (int x = 0; x <= l[0]; x++) {
      double bx = libgrpp_binomial(l[0], x);
      double px = pow(shift[0], l[0] - x);
      for (int y = 0; y <= l[1]; y++) {
        double bxy = bx * libgrpp_binomial(l[1], y);
        double py = pow(shift[1], l[1] - y);
        for (int z = 0; z <= l[2]; z++) {
          double bxyz = bxy * libgrpp_binomial(l[2], z);
          double pz = pow(shift[2], l[2] - z);
          terms[n++] = (cartesian_term_t){i, x, y, z, bxyz, {px, py, pz}};
        }
      }
    }
  }
  *count = n;
  return terms;
}

/* The scalar projector contracts equal m components (McMurchie & Davidson,
 * 1981, Eqs. 23-24). Spin-orbit coupling inserts each angular momentum
 * matrix between the two vectors (Pitzer & Winter, 1991, p. 776). */
static void angular_sum(int L, const double *angular_momentum, int lambda_a,
                        const cartesian_term_t *a, const double *rsh_a,
                        int lambda_b, const cartesian_term_t *b,
                        const double *rsh_b, double sum[3]) {
  const int dim = 2 * L + 1;
  for (int m = -L; m <= L; m++) {
    double omega_a =
        libgrpp_angular_type2_integral(lambda_a, L, m, a->x, a->y, a->z, rsh_a);
    if (!angular_momentum) {
      if (fabs(omega_a) < 1e-16) {
        continue;
      }
      double omega_b = libgrpp_angular_type2_integral(lambda_b, L, m, b->x,
                                                      b->y, b->z, rsh_b);
      sum[0] += omega_a * omega_b;
      continue;
    }
    if (fabs(omega_a) < LIBGRPP_ZERO_THRESH) {
      continue;
    }
    for (int n = -L; n <= L; n++) {
      int k = (m + L) * dim + n + L;
      double lx = angular_momentum[k];
      double ly = angular_momentum[dim * dim + k];
      double lz = angular_momentum[2 * dim * dim + k];
      if (fabs(lx) < LIBGRPP_ZERO_THRESH && fabs(ly) < LIBGRPP_ZERO_THRESH &&
          fabs(lz) < LIBGRPP_ZERO_THRESH) {
        continue;
      }
      double omega_b = libgrpp_angular_type2_integral(lambda_b, L, n, b->x,
                                                      b->y, b->z, rsh_b);
      sum[0] += omega_a * omega_b * lx;
      sum[1] += omega_a * omega_b * ly;
      sum[2] += omega_a * omega_b * lz;
    }
  }
}

static void semilocal_integrals(libgrpp_shell_t *shell_A,
                                libgrpp_shell_t *shell_B, double *origin,
                                libgrpp_potential_t *potential, int spin_orbit,
                                double **matrix) {
  cp_assert(libgrpp_is_initialized());
  const int L = potential->L;
  const int lambda_a = L + shell_A->L;
  const int lambda_b = L + shell_B->L;
  cp_assert(lambda_a <= LAMBDA_MAX && lambda_b <= LAMBDA_MAX);
  const int ncomp = spin_orbit ? 3 : 1;
  const double factor_cutoff = spin_orbit ? LIBGRPP_ZERO_THRESH : 1e-13;
  const double radial_cutoff = spin_orbit ? LIBGRPP_ZERO_THRESH : 1e-16;
  const int size = shell_A->cart_size * shell_B->cart_size;
  for (int c = 0; c < ncomp; c++) {
    memset(matrix[c], 0, size * sizeof(double));
  }

  double *angular_momentum = NULL;
  if (spin_orbit) {
    int n = (2 * L + 1) * (2 * L + 1);
    angular_momentum = malloc(3 * n * sizeof(double));
    libgrpp_construct_angular_momentum_matrices_rsh(
        L, angular_momentum, angular_momentum + n, angular_momentum + 2 * n);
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
  double rsh_a[LAMBDA_MAX + 1][2 * LAMBDA_MAX + 1];
  double rsh_b[LAMBDA_MAX + 1][2 * LAMBDA_MAX + 1];
  for (int l = 0; l <= lambda_a; l++) {
    libgrpp_evaluate_real_spherical_harmonics_array(l, ka, rsh_a[l]);
  }
  for (int l = 0; l <= lambda_b; l++) {
    libgrpp_evaluate_real_spherical_harmonics_array(l, kb, rsh_b[l]);
  }

  radial_type2_table_t *radial = libgrpp_tabulate_radial_type2_integrals(
      lambda_a, lambda_b, shell_A->L + shell_B->L, ca2, cb2, potential, shell_A,
      shell_B);
  int na, nb;
  cartesian_term_t *bra = expand_shell(shell_A, ca, &na);
  cartesian_term_t *ket = expand_shell(shell_B, cb, &nb);
  for (int i = 0; i < na; i++) {
    const cartesian_term_t *a = bra + i;
    int da = a->x + a->y + a->z;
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
      int la_min = int_max2(L - da, (L + da) % 2);
      int lb_min = int_max2(L - db, (L + db) % 2);
      for (int la = la_min; la <= L + da; la += 2) {
        for (int lb = lb_min; lb <= L + db; lb += 2) {
          double q = libgrpp_get_radial_type2_integral(radial, la, lb, da + db);
          if (fabs(q) < radial_cutoff) {
            continue;
          }
          double angular[3] = {0};
          angular_sum(L, angular_momentum, la, a, rsh_a[la], lb, b, rsh_b[lb],
                      angular);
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
  free(bra);
  free(ket);
  free(angular_momentum);
  libgrpp_delete_radial_type2_integrals(radial);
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
