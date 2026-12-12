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

#include <stdlib.h>
#include <string.h>

#include "grpp_overlap_gradient.h"
#include "libgrpp.h"

#include "grpp_diff_gaussian.h"
#include "grpp_utils.h"

/**
 * Analytic calculation of gradients of overlap integrals for a given shell pair
 * with respect to the point 'point_3d'.
 */
void libgrpp_overlap_integrals_gradient(libgrpp_shell_t *shell_A,
                                        libgrpp_shell_t *shell_B,
                                        double *point_3d, double **grad) {
  for (int axis = 0; axis < 3; axis++) {
    memset(grad[axis], 0,
           sizeof(double) * shell_A->cart_size * shell_B->cart_size);
  }

  // Translational invariance gives dS/dB = -dS/dA.
  int factor = points_are_equal(shell_A->origin, point_3d) -
               points_are_equal(shell_B->origin, point_3d);
  if (!factor || points_are_equal(shell_A->origin, shell_B->origin)) {
    return;
  }

  libgrpp_shell_t *shifted[2];
  libgrpp_differentiate_shell(shell_A, &shifted[0], &shifted[1]);
  double *overlap =
      malloc(sizeof(double) * shifted[1]->cart_size * shell_B->cart_size);
  for (int i = 0; i < 2; i++) {
    if (shifted[i]) {
      libgrpp_overlap_integrals(shifted[i], shell_B, overlap);
      libgrpp_accumulate_shell_gradient(shell_A, shifted[i], shell_B->cart_size,
                                        1, factor, overlap, grad);
      libgrpp_delete_shell(shifted[i]);
    }
  }
  free(overlap);
}

/**
 * calculates sequential ("linear") index of the (n,l,m) primitive in the
 * cartesian shell
 */
int libgrpp_nlm_to_linear(int *nlm) {
  int n = nlm[0];
  int l = nlm[1];
  int m = nlm[2];

  int L = n + l + m;
  int cart_size = (L + 1) * (L + 2) / 2;
  int *cart_list = libgrpp_generate_shell_cartesians(L);

  int index = 0;
  for (index = 0; index < cart_size; index++) {
    if (cart_list[3 * index + 0] == n && cart_list[3 * index + 1] == l &&
        cart_list[3 * index + 2] == m) {
      break;
    }
  }

  free(cart_list);

  return index;
}
