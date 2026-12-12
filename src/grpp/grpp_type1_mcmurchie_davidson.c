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
 * Implementation of the McMurchie-Davidson (MMD) recurrence relations
 * for radially local RPP integrals.
 *
 * Operators to be integrated are:
 * n = 2: e^{-ar^2}
 * n = 1: e^{-ar^2}/r^1
 * n = 0: e^{-ar^2}/r^2
 *
 * General description of the MMD scheme is given in:
 * (1) T. Helgaker, P. Jorgensen, J. Olsen, Molecular Electronic-Structure
 * Theory, John Wiley & Sons Ltd, 2000. (2) L. E. McMurchie, E. R. Davidson,
 *     One- and two-electron integrals over cartesian gaussian functions.
 *     J. Comput. Phys. 26(2), 218 (1978).
 *     doi: 10.1016/0021-9991(78)90092-X
 *
 * More on the evaluation of integrals over the 1/r^2 operator:
 * (1) J. 0. Jensen, A. H. Cameri, C. P. Vlahacos, D. Zeroka, H. F. Hameka, C.
 * N. Merrow, Evaluation of one-electron integrals for arbitrary operators V(r)
 * over cartesian Gaussians: Application to inverse-square distance and Yukawa
 * operators. J. Comput. Chem. 14(8), 986 (1993). doi: 10.1002/jcc.540140814 (2)
 * B. Gao, A. J. Thorvaldsen, K. Ruud, GEN1INT: A unified procedure for the
 * evaluation of one-electron integrals over Gaussian basis functions and their
 * geometric derivatives. Int. J. Quantum Chem. 111(4), 858 (2011).
 *     doi: 10.1002/qua.22886
 */
#include "../base/cp_assert.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "grpp_type1_mcmurchie_davidson.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "grpp_norm_gaussian.h"
#include "grpp_specfunc.h"
#include "grpp_utils.h"
#include "libgrpp.h"

// Include degree zero and one raised shell for a basis-center gradient.
#define SHELL_SIZE (LIBGRPP_MAX_BASIS_L + 2)
#define ORDERS (2 * SHELL_SIZE - 1)
typedef double hermite_axis_t[SHELL_SIZE][SHELL_SIZE][ORDERS];
typedef double auxiliary_t[ORDERS][ORDERS][ORDERS];

/**
 * General interface for the McMurchie-Davidson algorithm for integrals
 * over the radially local RPP operator.
 */
void libgrpp_type1_integrals_mcmurchie_davidson_1978(
    libgrpp_shell_t *shell_A, libgrpp_shell_t *shell_B, double *origin_C,
    double alpha_C, int ecp_power, double *rpp_matrix) {
  cp_assert((ecp_power == 0) || (ecp_power == 1) || (ecp_power == 2));

  int size_A = libgrpp_get_shell_size(shell_A);
  int size_B = libgrpp_get_shell_size(shell_B);

  double *buf = calloc(size_A * size_B, sizeof(double));

  memset(rpp_matrix, 0, size_A * size_B * sizeof(double));

  /*
   * loop over primitives in contractions
   */
  for (int i = 0; i < shell_A->num_primitives; i++) {
    double coef_A_i = shell_A->coeffs[i];
    if (fabs(coef_A_i) < LIBGRPP_ZERO_THRESH) {
      continue;
    }

    for (int j = 0; j < shell_B->num_primitives; j++) {
      double coef_B_j = shell_B->coeffs[j];
      if (fabs(coef_B_j) < LIBGRPP_ZERO_THRESH) {
        continue;
      }

      libgrpp_type1_primitive_shell_pair(shell_A, shell_A->alpha[i], shell_B,
                                         shell_B->alpha[j], origin_C, alpha_C,
                                         ecp_power, buf);
      libgrpp_daxpy(size_A * size_B, coef_A_i * coef_B_j, buf, rpp_matrix);
    }
  }
  free(buf);
}

// R^n depends only on orders n and n+1. For 1/r^2 the spatial recurrence
// uses R^(n+1) - 2q R^n in place of R^(n+1) (Gao et al., 2011).
static void setup_auxiliary(auxiliary_t R[2], int max_order, double q,
                            const double qc[3], int power) {
  double seed[ORDERS];
  double x = q * (qc[0] * qc[0] + qc[1] * qc[1] + qc[2] * qc[2]);
  if (power == 0) {
    libgrpp_gfun_values(x, max_order, seed);
  } else {
    libgrpp_boys_values(x, max_order, seed);
  }

  for (int n = max_order; n >= 0; n--) {
    double (*current)[ORDERS][ORDERS] = R[n % 2];
    double (*next)[ORDERS][ORDERS] = R[(n + 1) % 2];
    current[0][0][0] = pow(power == 0 ? 2.0 * q : -2.0 * q, n) * seed[n];
    for (int t = 0; t <= max_order - n; t++) {
      for (int u = 0; u <= max_order - n - t; u++) {
        for (int v = (t + u == 0); v <= max_order - n - t - u; v++) {
          int axis = t ? 0 : (u ? 1 : 2);
          int order = t ? t : (u ? u : v);
          int i = t - (axis == 0), j = u - (axis == 1), k = v - (axis == 2);
          double lower = next[i][j][k];
          if (power == 0) {
            lower -= 2.0 * q * current[i][j][k];
          }
          double value = 0.0;
          if (order > 1) {
            i -= axis == 0;
            j -= axis == 1;
            k -= axis == 2;
            double lower2 = next[i][j][k];
            if (power == 0) {
              lower2 -= 2.0 * q * current[i][j][k];
            }
            value = (order - 1) * lower2;
          }
          current[t][u][v] = value + qc[axis] * lower;
        }
      }
    }
  }
}

void libgrpp_type1_primitive_shell_pair(libgrpp_shell_t *shell_A, double a,
                                        libgrpp_shell_t *shell_B, double b,
                                        double *C, double c, int power,
                                        double *matrix) {
  const int la = shell_A->L, lb = shell_B->L;
  cp_assert(la < SHELL_SIZE && lb < SHELL_SIZE);
  const double q = a + b + c;
  const double mu_ab = a * b / q, mu_ac = a * c / q, mu_bc = b * c / q;
  hermite_axis_t E[3];
  double qc[3];
  for (int axis = 0; axis < 3; axis++) {
    double A = shell_A->origin[axis], B = shell_B->origin[axis];
    double Q = (a * A + b * B + c * C[axis]) / q;
    qc[axis] = Q - C[axis];
    double ab = A - B, ac = A - C[axis], bc = B - C[axis];
    double (*e)[SHELL_SIZE][ORDERS] = E[axis];
    e[0][0][0] =
        exp(-mu_ab * ab * ab) * exp(-mu_ac * ac * ac) * exp(-mu_bc * bc * bc);
    for (int i = 0; i <= la; i++) {
      for (int j = (i == 0); j <= lb; j++) {
        const double *prev = i ? e[i - 1][j] : e[i][j - 1];
        e[i][j][0] = (i ? Q - A : Q - B) * prev[0];
        if (i + j > 1) {
          e[i][j][0] += prev[1];
        }
        for (int t = 1; t <= i + j; t++) {
          double f = 1.0 / (2.0 * q * t);
          double value = i ? f * i * e[i - 1][j][t - 1] : 0.0;
          if (j) {
            value += f * j * e[i][j - 1][t - 1];
          }
          e[i][j][t] = value;
        }
      }
    }
  }

  const double norm = libgrpp_gaussian_norm_factor(la, 0, 0, a) *
                      libgrpp_gaussian_norm_factor(lb, 0, 0, b);
  auxiliary_t R[2];
  double scale;
  if (power == 2) {
    scale = pow(M_PI / q, 1.5);
  } else {
    setup_auxiliary(R, la + lb, q, qc, power);
    scale = power == 0 ? norm * 2.0 * pow(M_PI, 1.5) / sqrt(q)
                       : norm * 2.0 * M_PI / q;
  }
  for (int i = 0; i < shell_A->cart_size; i++) {
    const int *A = shell_A->cart_list + 3 * i;
    for (int j = 0; j < shell_B->cart_size; j++) {
      const int *B = shell_B->cart_list + 3 * j;
      const double *ex = E[0][A[0]][B[0]];
      const double *ey = E[1][A[1]][B[1]];
      const double *ez = E[2][A[2]][B[2]];
      double sum = 0.0;
      if (power == 2) {
        sum = norm * ex[0] * ey[0] * ez[0];
      } else {
        for (int t = 0; t <= A[0] + B[0]; t++) {
          for (int u = 0; u <= A[1] + B[1]; u++) {
            for (int v = 0; v <= A[2] + B[2]; v++) {
              sum += ex[t] * ey[u] * ez[v] * R[0][t][u][v];
            }
          }
        }
      }
      matrix[i * shell_B->cart_size + j] = sum * scale;
    }
  }
}
