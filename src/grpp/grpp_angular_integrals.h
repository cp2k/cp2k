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

#ifndef LIBGRPP_ANGULAR_INTEGRALS_H
#define LIBGRPP_ANGULAR_INTEGRALS_H

#include "libgrpp_types.h"

// Number of three-dimensional monomials of total degree at most l.
static inline int libgrpp_monomial_count(int l) {
  return (l + 1) * (l + 2) * (l + 3) / 6;
}

typedef struct {
  int cart, x, y, z, index;
  double binomial, power[3];
} cartesian_term_t;

cartesian_term_t *libgrpp_expand_shell(const libgrpp_shell_t *shell,
                                       const double shift[3], int *count);

// Keep the ordering of the translation factors at the screening threshold.
static inline double libgrpp_translation_factor(const cartesian_term_t *a,
                                                const cartesian_term_t *b) {
  return a->binomial * b->binomial * a->power[0] * a->power[1] * a->power[2] *
         b->power[0] * b->power[1] * b->power[2];
}

double libgrpp_angular_type1_integral(int lambda, int II, int JJ, int KK,
                                      double *k);

double libgrpp_angular_type2_integral(int lambda, int L, int m, int a, int b,
                                      int c, const double *rsh_values);

#endif // LIBGRPP_ANGULAR_INTEGRALS_H
