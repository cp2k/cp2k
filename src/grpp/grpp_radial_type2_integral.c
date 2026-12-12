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
 * Evaluation of type 2 radial integrals.
 *
 * The procedure in general follows that described in:
 * R. Flores-Moreno et al. Half-numerical evaluation of pseudopotential
 * integrals. J. Comp. Chem. 27, 1009 (2006) (see formulas (12) and (13) for
 * radial integrals invoking contracted Gaussian functions and RPPs)
 *
 * The Log3 integration scheme used here is detailed in:
 * C.-K. Skylaris et al. An efficient method for calculating effective core
 * potential integrals which involve projection operators. Chem. Phys. Lett.
 * 296, 445 (1998)
 */

#include <math.h>
#include <stdlib.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "grpp_radial_type2_integral.h"

#include "grpp_norm_gaussian.h"
#include "grpp_screening.h"
#include "grpp_specfunc.h"
#include "grpp_utils.h"

#define MIN_GRID 31

typedef struct {
  double CA;
  double CB;
  libgrpp_potential_t *potential;
  libgrpp_shell_t *bra;
  libgrpp_shell_t *ket;
} radial_type2_params_t;

/**
 * RPP and radial contracted Gaussians are pre-calculated on a grid,
 * and then combined into radial integrals
 */
typedef struct {
  int nr;
  int n_max;
  int lambda1_max;
  int lambda2_max;
  radial_values_t w;
  radial_values_t rpp_values;
  radial_values_t *F1;
  radial_values_t *F2;
  radial_type2_params_t *params;
  radial_values_t r_N[];
} radial_type2_grid_t;

/**
 * pre-definitions of the functions used below
 */

static double calculate_radial_type2_integral(radial_type2_grid_t *grid, int n,
                                              int lambda1, int lambda2,
                                              double tolerance);

static radial_type2_grid_t *
create_radial_type2_grid(int lambda1_max, int lambda2_max, int n_max,
                         radial_type2_params_t *params);

static void expand_radial_type2_grid(radial_type2_grid_t *grid, int nr);

/**
 * Creates table with pre-calculated radial type 2 integrals.
 */
double *libgrpp_tabulate_radial_type2_integrals(int lambda1_max,
                                                int lambda2_max, int n_max,
                                                double CA_2, double CB_2,
                                                libgrpp_potential_t *potential,
                                                libgrpp_shell_t *bra,
                                                libgrpp_shell_t *ket) {
  double *table = calloc((lambda1_max + 1) * (lambda2_max + 1) * (n_max + 1),
                         sizeof(double));

  /*
   * the special case of one-center RPP integrals
   */
  if (CA_2 < 1e-14 && CB_2 < 1e-14) {

    for (int i = 0; i < bra->num_primitives; i++) {
      double alpha_A = bra->alpha[i];
      double coef_i =
          bra->coeffs[i] * libgrpp_gaussian_norm_factor(bra->L, 0, 0, alpha_A);

      for (int j = 0; j < ket->num_primitives; j++) {
        double alpha_B = ket->alpha[j];
        double coef_j = ket->coeffs[j] *
                        libgrpp_gaussian_norm_factor(ket->L, 0, 0, alpha_B);

        for (int k = 0; k < potential->num_primitives; k++) {
          double eta = potential->alpha[k];
          int ni = potential->powers[k];
          double coef_k = potential->coeffs[k];

          double p = alpha_A + alpha_B + eta;
          double factor = coef_i * coef_j * coef_k;

          for (int n = 0; n <= n_max; n++) {

            double val_ijk = libgrpp_gaussian_integral(ni + n, p);
            table[n] += factor * val_ijk;
          }
        }
      }
    }

    return table;
  }

  /*
   * for numerical integration on the grid
   */
  radial_type2_params_t params;
  params.CA = sqrt(CA_2);
  params.CB = sqrt(CB_2);
  params.potential = libgrpp_shrink_potential(potential);

  params.bra = libgrpp_shell_deep_copy(bra);
  libgrpp_shell_shrink(params.bra);
  libgrpp_shell_mult_normcoef(params.bra);

  params.ket = libgrpp_shell_deep_copy(ket);
  libgrpp_shell_shrink(params.ket);
  libgrpp_shell_mult_normcoef(params.ket);

  /*
   * create radial grid
   */
  radial_type2_grid_t *grid =
      create_radial_type2_grid(lambda1_max, lambda2_max, n_max, &params);

  // A translated monomial on side A has degree |lambda_1 - L| + 2k
  // up to bra->L (likewise for B). Only sums of these degrees occur.
  int L = potential->L;
  for (int la = int_max2(0, L - bra->L); la <= lambda1_max; la++) {
    int a = abs(la - L);
    int a_max = bra->L - (bra->L - a) % 2;
    for (int lb = int_max2(0, L - ket->L); lb <= lambda2_max; lb++) {
      int b = abs(lb - L);
      int b_max = ket->L - (ket->L - b) % 2;
      int offset = (la * (lambda2_max + 1) + lb) * (n_max + 1);
      for (int n = a + b; n <= a_max + b_max && n <= n_max; n += 2) {
        table[offset + n] =
            calculate_radial_type2_integral(grid, n, la, lb, 1e-16);
      }
    }
  }

  /*
   * clean-up
   */
  libgrpp_delete_potential(params.potential);
  libgrpp_delete_shell(params.bra);
  libgrpp_delete_shell(params.ket);
  free(grid);

  return table;
}

/**
 * calculates type 2 radial integral T^N_{lambda1,lambda2}
 * for the two given contracted gaussian functions and the contracted potential
 */
static double calculate_radial_type2_integral(radial_type2_grid_t *grid, int n,
                                              int lambda1, int lambda2,
                                              double tolerance) {
  int nr = MIN_GRID;

  double prev_sum = 0.0;
  double sum = 0.0;

  double *w = grid->w;
  double *pot_values = grid->rpp_values;
  double *F1 = grid->F1[lambda1];
  double *F2 = grid->F2[lambda2];
  double *r_N = grid->r_N[n];

  /*
   * first step: integral screening
   */
  double CA = grid->params->CA;
  double CB = grid->params->CB;

  double screened = 0.0;
  int screen_success = libgrpp_screening_radial_type2(
      lambda1, lambda2, n, CA * CA, CB * CB, grid->params->bra,
      grid->params->ket, grid->params->potential, &screened);

  if (screen_success == EXIT_SUCCESS && fabs(screened) < tolerance) {
    return screened;
  }

  /*
   * second step: calculation on the smallest possible grid
   */
  for (int i = 0; i < nr; i++) {
    sum += w[i] * pot_values[i] * F1[i] * F2[i] * r_N[i];
  }

  /*
   * adaptive integration, refinement of the result
   */
  while (2 * nr + 1 <= GRPP_MAX_GRID) {
    int idx = nr;
    nr = 2 * nr + 1;

    prev_sum = sum;
    sum = 0.5 * sum;

    expand_radial_type2_grid(grid, nr);

    for (int i = idx; i < nr; i++) {
      sum += w[i] * pot_values[i] * F1[i] * F2[i] * r_N[i];
    }

    if (screen_success == EXIT_SUCCESS &&
        (fabs(sum) / fabs(screened) < 0.001)) {
      continue;
    }

    if (fabs(sum - prev_sum) <= tolerance) {
      break;
    }
  }

  return sum;
}

/**
 * Numerical integration on the Log3 grid
 */
static radial_type2_grid_t *
create_radial_type2_grid(int lambda1_max, int lambda2_max, int n_max,
                         radial_type2_params_t *params) {
  // One row per power and per Bessel order, filled as the grid grows.
  int rows = n_max + 1 + (lambda1_max + 1) + (lambda2_max + 1);
  radial_type2_grid_t *grid =
      malloc(sizeof(*grid) + rows * sizeof(radial_values_t));
  grid->nr = 0;
  grid->n_max = n_max;
  grid->lambda1_max = lambda1_max;
  grid->lambda2_max = lambda2_max;
  grid->params = params;

  grid->F1 = grid->r_N + n_max + 1;
  grid->F2 = grid->F1 + lambda1_max + 1;
  expand_radial_type2_grid(grid, MIN_GRID);
  return grid;
}

// All Bessel orders of a primitive share the same Gaussian factor.
static void tabulate_shell(radial_values_t *values, int idx, int lambda_max,
                           double r, double distance,
                           const libgrpp_shell_t *shell) {
  double dr2 = (r - distance) * (r - distance);
  for (int l = 0; l <= lambda_max; l++) {
    values[l][idx] = 0.0;
  }
  for (int i = 0; i < shell->num_primitives; i++) {
    double factor = shell->coeffs[i] * exp(-shell->alpha[i] * dr2);
    double kr = 2.0 * shell->alpha[i] * distance * r;
    for (int l = 0; l <= lambda_max; l++) {
      values[l][idx] += factor * libgrpp_modified_bessel_scaled(l, kr);
    }
  }
}

static void expand_radial_type2_grid(radial_type2_grid_t *grid, int nr) {
  if (nr <= grid->nr) {
    return;
  }
  radial_type2_params_t *params = grid->params;
  int idx = grid->nr;
  int step = idx ? 2 : 1;
  for (int i = 1; i <= nr; i += step, idx++) {
    double r = libgrpp_log3_point(i, nr, idx, grid->w, grid->r_N, grid->n_max);
    grid->rpp_values[idx] = libgrpp_potential_value(params->potential, r);
    tabulate_shell(grid->F1, idx, grid->lambda1_max, r, params->CA,
                   params->bra);
    tabulate_shell(grid->F2, idx, grid->lambda2_max, r, params->CB,
                   params->ket);
  }
  grid->nr = nr;
}
