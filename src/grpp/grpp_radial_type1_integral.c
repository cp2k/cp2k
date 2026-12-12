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
 * Evaluation of type 1 radial integrals.
 *
 * The procedure in general follows that described in:
 * R. Flores-Moreno et al. Half-numerical evaluation of pseudopotential
 integrals.
 * J. Comp. Chem. 27, 1009 (2006)
 * (see formulas (12) and (13) for radial integrals invoking contracted Gaussian
 functions and RPPs).

 * In contrast to type 2 integrals, the special case of type 1 integrals Bessel
 functions
 * cannot be factorized, and one cannot use contracted Gaussians directly
 * (and we have to use primitive Gaussians instead).
 * However, the RPP radial function still can be used as a whole in the
 integrand.
 *
 * The Log3 integration scheme used here is detailed in:
 * C.-K. Skylaris et al. An efficient method for calculating effective core
 potential integrals
 * which involve projection operators.
 * Chem. Phys. Lett. 296, 445 (1998)
 */
#include <math.h>
#include <stdlib.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "grpp_radial_type1_integral.h"
#include "libgrpp.h"

#include "grpp_specfunc.h"
#include "grpp_utils.h"

#define MIN_GRID 2047

typedef struct {
  double k;
  double alpha_A;
  double alpha_B;
  double CA_2;
  double CB_2;
  double prefactor;
  double (*potential)(double r, void *params);
  void *potential_params;
} radial_type1_params_t;

typedef struct {
  int nr;
  int n_max;
  int lambda_max;
  radial_values_t w;
  radial_values_t pot_values;
  radial_values_t gto_values;
  radial_values_t *mod_bessel;
  radial_type1_params_t *params;
  radial_values_t r_N[];
} radial_type1_grid_t;

static radial_type1_grid_t *
create_radial_type1_grid(int lambda_max, int n_max,
                         radial_type1_params_t *params);

static void expand_radial_type1_grid(radial_type1_grid_t *grid, int nr);

static double calculate_radial_type1_integral(radial_type1_grid_t *grid, int n,
                                              int lambda, double tolerance);

double *libgrpp_tabulate_radial_type1_integrals(
    int lambda_max, int n_max, double CA_2, double CB_2, double alpha_A,
    double alpha_B, double k, double prefactor,
    double (*potential)(double r, void *params), void *potential_params) {
  double const tolerance = libgrpp_params.radial_tolerance;
  double *table = calloc((lambda_max + 1) * (n_max + 1), sizeof(double));

  radial_type1_params_t params;
  params.CA_2 = CA_2;
  params.CB_2 = CB_2;
  params.alpha_A = alpha_A;
  params.alpha_B = alpha_B;
  params.k = k;
  params.prefactor = prefactor;
  params.potential = potential;
  params.potential_params = potential_params;

  radial_type1_grid_t *grid =
      create_radial_type1_grid(lambda_max, n_max, &params);

  for (int lambda = 0; lambda <= lambda_max; lambda++) {
    // Only powers with the parity of lambda enter the angular contraction.
    for (int n = lambda % 2; n <= n_max; n += 2) {
      table[lambda * (n_max + 1) + n] =
          calculate_radial_type1_integral(grid, n, lambda, tolerance);
    }
  }

  free(grid);

  return table;
}

static double radial_type1_integrand_fun(double r,
                                         radial_type1_params_t *params) {
  double alpha_A = params->alpha_A;
  double alpha_B = params->alpha_B;
  double k = params->k;
  double CA_2 = params->CA_2;
  double CB_2 = params->CB_2;
  double prefactor = params->prefactor;

  double power =
      k * r - (alpha_A + alpha_B) * r * r - alpha_A * CA_2 - alpha_B * CB_2;

  return prefactor * exp(power);
}

static radial_type1_grid_t *
create_radial_type1_grid(int lambda_max, int n_max,
                         radial_type1_params_t *params) {
  // One row per power and per Bessel order, filled as the grid grows.
  int rows = n_max + 1 + lambda_max + 1;
  radial_type1_grid_t *grid =
      malloc(sizeof(*grid) + rows * sizeof(radial_values_t));
  grid->nr = 0;
  grid->n_max = n_max;
  grid->lambda_max = lambda_max;
  grid->params = params;

  grid->mod_bessel = grid->r_N + n_max + 1;
  expand_radial_type1_grid(grid, MIN_GRID);
  return grid;
}

static void expand_radial_type1_grid(radial_type1_grid_t *grid, int nr) {
  if (nr <= grid->nr) {
    return;
  }
  radial_type1_params_t *params = grid->params;
  int idx = grid->nr;
  int step = idx ? 2 : 1;
  for (int i = 1; i <= nr; i += step, idx++) {
    double r = libgrpp_log3_point(i, nr, idx, grid->w, grid->r_N, grid->n_max);
    grid->pot_values[idx] = params->potential(r, params->potential_params);
    grid->gto_values[idx] = radial_type1_integrand_fun(r, params);
    for (int l = 0; l <= grid->lambda_max; l++) {
      grid->mod_bessel[l][idx] =
          libgrpp_modified_bessel_scaled(l, params->k * r);
    }
  }
  grid->nr = nr;
}

static double calculate_radial_type1_integral(radial_type1_grid_t *grid, int n,
                                              int lambda, double tolerance) {
  int nr = MIN_GRID;

  double prev_sum = 0.0;
  double sum = 0.0;

  double *w = grid->w;
  double *pot_values = grid->pot_values;
  double *gto_values = grid->gto_values;
  double *r_N = grid->r_N[n];
  double *mod_bessel = grid->mod_bessel[lambda];

  for (int i = 0; i < nr; i++) {
    sum += w[i] * pot_values[i] * gto_values[i] * r_N[i] * mod_bessel[i];
  }

  /*
   * adaptive integration, refinement of the result
   */
  while (2 * nr + 1 <= GRPP_MAX_GRID) {
    int idx = nr;
    nr = 2 * nr + 1;

    prev_sum = sum;
    sum = 0.5 * sum;

    expand_radial_type1_grid(grid, nr);

    for (int i = idx; i < nr; i++) {
      sum += w[i] * pot_values[i] * gto_values[i] * r_N[i] * mod_bessel[i];
    }

    if (fabs(sum - prev_sum) <= tolerance) {
      break;
    }
  }

  return sum;
}
