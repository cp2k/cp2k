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

#include "libgrpp.h"

#include <stdlib.h>
#include <string.h>

#include "grpp_diff_gaussian.h"
#include "grpp_utils.h"

void libgrpp_type1_integrals_gradient(libgrpp_shell_t *shell_A,
                                      libgrpp_shell_t *shell_B,
                                      double *grpp_origin,
                                      libgrpp_potential_t *potential,
                                      double *point_3d, double **grad_arep) {
  libgrpp_grpp_t op = {.U_L = potential};
  libgrpp_full_grpp_integrals_gradient(shell_A, shell_B, &op, grpp_origin,
                                       point_3d, grad_arep, NULL, NULL, NULL);
}

void libgrpp_type2_integrals_gradient(libgrpp_shell_t *shell_A,
                                      libgrpp_shell_t *shell_B,
                                      double *grpp_origin,
                                      libgrpp_potential_t *potential,
                                      double *point_3d, double **grad_arep) {
  libgrpp_grpp_t op = {.n_arep = 1, .U_arep = &potential};
  libgrpp_full_grpp_integrals_gradient(shell_A, shell_B, &op, grpp_origin,
                                       point_3d, grad_arep, NULL, NULL, NULL);
}

void libgrpp_spin_orbit_integrals_gradient(
    libgrpp_shell_t *shell_A, libgrpp_shell_t *shell_B, double *grpp_origin,
    libgrpp_potential_t *potential, double *point_3d, double **grad_so_x,
    double **grad_so_y, double **grad_so_z) {
  libgrpp_grpp_t op = {.n_esop = 1, .U_esop = &potential};
  libgrpp_full_grpp_integrals_gradient(shell_A, shell_B, &op, grpp_origin,
                                       point_3d, NULL, grad_so_x, grad_so_y,
                                       grad_so_z);
  // Undo the full operator's 2/(2L+1) spin-orbit prefactor.
  double scale = (2.0 * potential->L + 1.0) / 2.0;
  int buf_size = shell_A->cart_size * shell_B->cart_size;
  for (int icoord = 0; icoord < 3; icoord++) {
    for (int i = 0; i < buf_size; i++) {
      grad_so_x[icoord][i] *= scale;
      grad_so_y[icoord][i] *= scale;
      grad_so_z[icoord][i] *= scale;
    }
  }
}

void libgrpp_outercore_potential_integrals_gradient(
    libgrpp_shell_t *shell_A, libgrpp_shell_t *shell_B, double *rpp_origin,
    int num_oc_shells, libgrpp_potential_t **oc_potentials,
    libgrpp_shell_t **oc_shells, double *point_3d, double **grad_arep,
    double **grad_so_x, double **grad_so_y, double **grad_so_z) {
  libgrpp_grpp_t op = {.n_oc_shells = num_oc_shells,
                       .U_oc = oc_potentials,
                       .oc_shells = oc_shells};
  libgrpp_full_grpp_integrals_gradient(shell_A, shell_B, &op, rpp_origin,
                                       point_3d, grad_arep, grad_so_x,
                                       grad_so_y, grad_so_z);
}

static void grpp_gradient_contribution(libgrpp_shell_t *shell_A,
                                       libgrpp_shell_t *shell_B,
                                       libgrpp_grpp_t *op, double *origin,
                                       double **grad[4], int diff_bra,
                                       double factor) {
  libgrpp_shell_t *shell = diff_bra ? shell_A : shell_B;
  int other_size = diff_bra ? shell_B->cart_size : shell_A->cart_size;
  libgrpp_shell_t *shifted[2];
  libgrpp_differentiate_shell(shell, &shifted[0], &shifted[1]);

  // Reuse the larger shell's storage for both shifts and all four components.
  size_t size = shifted[1]->cart_size * other_size;
  double *buf = malloc(4 * size * sizeof(double));
  for (int i = 0; i < 2; i++) {
    if (!shifted[i]) {
      continue;
    }
    libgrpp_full_grpp_integrals(
        diff_bra ? shifted[i] : shell_A, diff_bra ? shell_B : shifted[i], op,
        origin, buf, buf + size, buf + 2 * size, buf + 3 * size);
    for (int c = 0; c < 4; c++) {
      if (grad[c]) {
        libgrpp_accumulate_shell_gradient(shell, shifted[i], other_size,
                                          diff_bra, factor, buf + c * size,
                                          grad[c]);
      }
    }
    libgrpp_delete_shell(shifted[i]);
  }
  free(buf);
}

/**
 * Analytic calculation of gradients of GRPP integrals for a given shell pair
 * with respect to the point 'point_3d'.
 * (for the full GRPP operator which includes local, semi-local and non-local
 * parts)
 */
void libgrpp_full_grpp_integrals_gradient(
    libgrpp_shell_t *shell_A, libgrpp_shell_t *shell_B,
    libgrpp_grpp_t *grpp_operator, double *grpp_origin, double *point_3d,
    double **grad_arep, double **grad_so_x, double **grad_so_y,
    double **grad_so_z) {
  double **grad[] = {grad_arep, grad_so_x, grad_so_y, grad_so_z};
  size_t size = shell_A->cart_size * shell_B->cart_size;
  for (int c = 0; c < 4; c++) {
    if (grad[c]) {
      for (int axis = 0; axis < 3; axis++) {
        memset(grad[c][axis], 0, size * sizeof(double));
      }
    }
  }

  // Translation of the potential is equivalent to moving both basis
  // centers in the opposite direction. Contributions on a shared center cancel.
  int move_A = points_are_equal(shell_A->origin, point_3d);
  int move_B = points_are_equal(shell_B->origin, point_3d);
  int move_C = points_are_equal(grpp_origin, point_3d);
  if (move_A != move_C) {
    grpp_gradient_contribution(shell_A, shell_B, grpp_operator, grpp_origin,
                               grad, 1, move_A - move_C);
  }
  if (move_B != move_C) {
    grpp_gradient_contribution(shell_A, shell_B, grpp_operator, grpp_origin,
                               grad, 0, move_B - move_C);
  }
}
