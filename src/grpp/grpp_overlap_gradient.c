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
