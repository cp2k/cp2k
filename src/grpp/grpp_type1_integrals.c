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
#include "grpp_norm_gaussian.h"
#include "grpp_radial_type1_integral.h"
#include "grpp_type1_mcmurchie_davidson.h"
#include "grpp_utils.h"
#include "libgrpp.h"

/**
 * Evaluation of type 1 RPP integrals (scalar-relativistic radially local RPP).
 */
void libgrpp_type1_integrals(libgrpp_shell_t *shell_A, libgrpp_shell_t *shell_B,
                             double *rpp_origin, libgrpp_potential_t *potential,
                             double *matrix) {
  cp_assert(libgrpp_is_initialized());

  int size_A = libgrpp_get_shell_size(shell_A);
  int size_B = libgrpp_get_shell_size(shell_B);
  memset(matrix, 0, size_A * size_B * sizeof(double));

  if (potential == NULL) {
    return;
  }

  double *buf = calloc(size_A * size_B, sizeof(double));

  for (int k = 0; k < potential->num_primitives; k++) {
    double pot_coef = potential->coeffs[k];
    double pot_alpha = potential->alpha[k];
    int pot_n = potential->powers[k];

    libgrpp_type1_integrals_mcmurchie_davidson_1978(
        shell_A, shell_B, rpp_origin, pot_alpha, pot_n, buf);

    libgrpp_daxpy(size_A * size_B, pot_coef, buf, matrix);
  }

  free(buf);
}

/**
 * Evaluation of AO integrals for an arbitrary radially-local operator
 * for the pair of shells constructed from primitive Gaussians.
 */
void libgrpp_radial_potential_primitive_pair(
    const libgrpp_shell_t *shell_A, double alpha_A,
    const libgrpp_shell_t *shell_B, double alpha_B, const double *C,
    double (*potential)(double r, void *params), void *potential_params,
    double *matrix) {
  double ca[3], cb[3], kvec[3];
  double ca2 = 0.0, cb2 = 0.0, k2 = 0.0;
  for (int axis = 0; axis < 3; axis++) {
    ca[axis] = C[axis] - shell_A->origin[axis];
    cb[axis] = C[axis] - shell_B->origin[axis];
    kvec[axis] = -2.0 * (alpha_A * ca[axis] + alpha_B * cb[axis]);
    ca2 += ca[axis] * ca[axis];
    cb2 += cb[axis] * cb[axis];
    k2 += kvec[axis] * kvec[axis];
  }
  double na = libgrpp_gaussian_norm_factor(shell_A->L, 0, 0, alpha_A);
  double nb = libgrpp_gaussian_norm_factor(shell_B->L, 0, 0, alpha_B);
  int max_degree = shell_A->L + shell_B->L;
  double *radial = libgrpp_tabulate_radial_type1_integrals(
      max_degree, max_degree, ca2, cb2, alpha_A, alpha_B, sqrt(k2),
      4 * M_PI * na * nb, potential, potential_params);

  // A local potential depends on the product monomial, independently of
  // how its powers were split between bra and ket.
  int count = libgrpp_monomial_count(max_degree);
  struct moment {
    double value;
    int ready;
  } *moments = calloc(count, sizeof(*moments));
  int nbra, nket;
  cartesian_term_t *bra = libgrpp_expand_shell(shell_A, ca, &nbra);
  cartesian_term_t *ket = libgrpp_expand_shell(shell_B, cb, &nket);
  memset(matrix, 0, shell_A->cart_size * shell_B->cart_size * sizeof(double));
  for (int i = 0; i < nbra; i++) {
    const cartesian_term_t *a = bra + i;
    for (int j = 0; j < nket; j++) {
      const cartesian_term_t *b = ket + j;
      double factor = libgrpp_translation_factor(a, b);
      if (fabs(factor) < 1e-13) {
        continue;
      }
      int x = a->x + b->x, y = a->y + b->y, z = a->z + b->z;
      int degree = x + y + z;
      int powers[] = {x, y, z};
      int index = libgrpp_monomial_count(degree - 1) +
                  libgrpp_cartesian_index(powers, NULL);
      if (!moments[index].ready) {
        double sum = 0.0;
        // Opposite parity integrates to zero on the unit sphere.
        for (int lambda = degree % 2; lambda <= max_degree; lambda += 2) {
          double q = radial[lambda * (max_degree + 1) + degree];
          if (fabs(q) < 1e-16) {
            continue;
          }
          sum += libgrpp_angular_type1_integral(lambda, x, y, z, kvec) * q;
        }
        moments[index].value = sum;
        moments[index].ready = 1;
      }
      matrix[a->cart * shell_B->cart_size + b->cart] +=
          factor * moments[index].value;
    }
  }
  free(moments);
  free(bra);
  free(ket);
  free(radial);
}
