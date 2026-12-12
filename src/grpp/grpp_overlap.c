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
 * Obara-Saika overlaps and their first and second derivatives on the bra.
 * See Helgaker, Jorgensen and Olsen, Molecular Electronic-Structure Theory,
 * Wiley (2000), sections 9.3.1 and 9.3.4.
 */
#include "../base/cp_assert.h"
#include "grpp_norm_gaussian.h"
#include "libgrpp.h"

#include <math.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

// Include degree zero and a raised shell for the overlap gradient.
#define SHELL_SIZE (LIBGRPP_MAX_BASIS_L + 2)
typedef double axis_table_t[SHELL_SIZE + 2][SHELL_SIZE];

enum operator_type { OVERLAP = 0, MOMENTUM = 1, KINETIC = 2 };

static void one_electron_integrals(const libgrpp_shell_t *bra,
                                   const libgrpp_shell_t *ket,
                                   enum operator_type op, double *matrix,
                                   double *my, double *mz) {
  const int la = bra->L;
  const int lb = ket->L;
  cp_assert(la < SHELL_SIZE && lb < SHELL_SIZE);
  size_t bytes = bra->cart_size * ket->cart_size * sizeof(double);
  memset(matrix, 0, bytes);
  if (op == MOMENTUM) {
    memset(my, 0, bytes);
    memset(mz, 0, bytes);
  }

  axis_table_t overlap[3], deriv[3];
  for (int ia = 0; ia < bra->num_primitives; ia++) {
    const double alpha = bra->alpha[ia];
    const double norm_a = libgrpp_gaussian_norm_factor(la, 0, 0, alpha);
    for (int ib = 0; ib < ket->num_primitives; ib++) {
      const double beta = ket->alpha[ib];
      const double norm = norm_a * libgrpp_gaussian_norm_factor(lb, 0, 0, beta);
      const double weight = bra->coeffs[ia] * ket->coeffs[ib];
      const double p = alpha + beta;
      const double mu = alpha * beta / p;
      const double half_inv_p = 0.5 / p;
      const double root = sqrt(M_PI / p);
      for (int axis = 0; axis < 3; axis++) {
        const double a = bra->origin[axis], b = ket->origin[axis];
        const double center = (alpha * a + beta * b) / p;
        const double pa = center - a, pb = center - b;
        double (*s)[SHELL_SIZE] = overlap[axis];

        // Only the differentiated bra needs additional degrees.
        s[0][0] = root * exp(-mu * (a - b) * (a - b));
        for (int j = 1; j <= lb; j++) {
          s[0][j] = pb * s[0][j - 1];
          if (j > 1) {
            s[0][j] += (j - 1) * half_inv_p * s[0][j - 2];
          }
        }
        for (int i = 1; i <= la + (int)op; i++) {
          for (int j = 0; j <= lb; j++) {
            double value = pa * s[i - 1][j];
            if (i > 1) {
              value += (i - 1) * half_inv_p * s[i - 2][j];
            }
            if (j > 0) {
              value += j * half_inv_p * s[i - 1][j - 1];
            }
            s[i][j] = value;
          }
        }

        if (op == OVERLAP) {
          continue;
        }
        for (int i = 0; i <= la; i++) {
          for (int j = 0; j <= lb; j++) {
            double value;
            if (op == MOMENTUM) {
              value = 2.0 * alpha * s[i + 1][j];
              if (i > 0) {
                value -= i * s[i - 1][j];
              }
            } else {
              value = 4.0 * alpha * alpha * s[i + 2][j] -
                      2.0 * alpha * (2 * i + 1) * s[i][j];
              if (i > 1) {
                value += i * (i - 1) * s[i - 2][j];
              }
            }
            deriv[axis][i][j] = value;
          }
        }
      }

      // Apply the normalization once per x entry before Cartesian assembly.
      if (op == OVERLAP) {
        for (int i = 0; i <= la; i++) {
          for (int j = 0; j <= lb; j++) {
            overlap[0][i][j] *= norm;
          }
        }
      }

      for (int i = 0; i < bra->cart_size; i++) {
        const int *a = bra->cart_list + 3 * i;
        for (int j = 0; j < ket->cart_size; j++) {
          const int *b = ket->cart_list + 3 * j;
          int k = i * ket->cart_size + j;
          double sx = overlap[0][a[0]][b[0]];
          double sy = overlap[1][a[1]][b[1]];
          double sz = overlap[2][a[2]][b[2]];
          if (op == OVERLAP) {
            matrix[k] += weight * (sx * sy * sz);
            continue;
          }
          double dx = deriv[0][a[0]][b[0]];
          double dy = deriv[1][a[1]][b[1]];
          double dz = deriv[2][a[2]][b[2]];
          if (op == MOMENTUM) {
            // Imaginary part of the momentum operator, including the sign.
            matrix[k] += weight * (-norm * dx * sy * sz);
            my[k] += weight * (-norm * sx * dy * sz);
            mz[k] += weight * (-norm * sx * sy * dz);
          } else {
            matrix[k] +=
                weight *
                (-0.5 * norm * (dx * sy * sz + sx * dy * sz + sx * sy * dz));
          }
        }
      }
    }
  }
}

void libgrpp_overlap_integrals(libgrpp_shell_t *shell_A,
                               libgrpp_shell_t *shell_B,
                               double *overlap_matrix) {
  one_electron_integrals(shell_A, shell_B, OVERLAP, overlap_matrix, NULL, NULL);
}

void libgrpp_momentum_integrals(libgrpp_shell_t *shell_A,
                                libgrpp_shell_t *shell_B,
                                double *momentum_x_matrix,
                                double *momentum_y_matrix,
                                double *momentum_z_matrix) {
  one_electron_integrals(shell_A, shell_B, MOMENTUM, momentum_x_matrix,
                         momentum_y_matrix, momentum_z_matrix);
}

void libgrpp_kinetic_energy_integrals(libgrpp_shell_t *shell_A,
                                      libgrpp_shell_t *shell_B,
                                      double *kinetic_matrix) {
  one_electron_integrals(shell_A, shell_B, KINETIC, kinetic_matrix, NULL, NULL);
}
