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

/*
 * Differentiation of contracted Gaussian functions.
 * Derivatives are then used to calculate analytic gradients of 1-el integrals.
 */
#include "grpp_diff_gaussian.h"
#include "../base/cp_assert.h"
#include "grpp_norm_gaussian.h"
#include "grpp_utils.h"
#include "libgrpp.h"
#include <stdlib.h>

/**
 * Performs differentiation of a contracted Gaussian.
 *
 * Note that the "2 alpha" factors are absorbed into coefficients, while the 'n'
 * factor is not. The latter must be accounted for explicitly at the stage of
 * gradient construction. For more details, see: T. Helgaker, P. Jorgensen, J.
 * Olsen, Molecular Electronic-Structure Theory, John Wiley & Sons Ltd, 2000.
 * Chapter 9.2.2, "Recurrence relations for Cartesian Gaussians"
 *
 */
void libgrpp_differentiate_shell(libgrpp_shell_t *shell,
                                 libgrpp_shell_t **shell_minus,
                                 libgrpp_shell_t **shell_plus) {
  const int L = shell->L;
  *shell_minus =
      L > 0 ? libgrpp_new_shell(shell->origin, L - 1, shell->num_primitives,
                                shell->coeffs, shell->alpha)
            : NULL;
  *shell_plus = libgrpp_new_shell(shell->origin, L + 1, shell->num_primitives,
                                  shell->coeffs, shell->alpha);

  for (int i = 0; i < shell->num_primitives; i++) {
    double alpha = shell->alpha[i];
    double norm = libgrpp_gaussian_norm_factor(L, 0, 0, alpha);
    if (*shell_minus) {
      (*shell_minus)->coeffs[i] *=
          norm / libgrpp_gaussian_norm_factor(L - 1, 0, 0, alpha);
    }
    (*shell_plus)->coeffs[i] *=
        2.0 * alpha * norm / libgrpp_gaussian_norm_factor(L + 1, 0, 0, alpha);
  }
}

/* The raised shell already contains 2 alpha. Lowering contributes -l along
 * the differentiated axis. The other shell keeps its original ordering. */
void libgrpp_accumulate_shell_gradient(const libgrpp_shell_t *shell,
                                       const libgrpp_shell_t *shifted,
                                       int other_size, int diff_bra,
                                       double factor, const double *matrix,
                                       double **grad) {
  const int lowering = shifted->L < shell->L;
  for (int i = 0; i < shell->cart_size; i++) {
    const int *powers = shell->cart_list + 3 * i;
    for (int axis = 0; axis < 3; axis++) {
      if (lowering && powers[axis] == 0) {
        continue;
      }
      int nlm[3] = {powers[0], powers[1], powers[2]};
      nlm[axis] += lowering ? -1 : 1;
      const int k = libgrpp_cartesian_index(nlm, shifted->cart_list);
      cp_assert(k < shifted->cart_size);
      const double scale = lowering ? -factor * powers[axis] : factor;
      for (int j = 0; j < other_size; j++) {
        int dst = diff_bra ? i * other_size + j : j * shell->cart_size + i;
        int src = diff_bra ? k * other_size + j : j * shifted->cart_size + k;
        grad[axis][dst] += scale * matrix[src];
      }
    }
  }
}
