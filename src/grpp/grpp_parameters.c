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
#include "grpp_utils.h"
#include "libgrpp.h"
#include <stdlib.h>

// DIRAC and TURBOMOLE both enumerate descending x, then descending y.
static int cartesian_generator(int L, int *cart_list) {
  int count = 0;
  for (int x = L; x >= 0; x--) {
    for (int y = L - x; y >= 0; y--) {
      cart_list[3 * count] = x;
      cart_list[3 * count + 1] = y;
      cart_list[3 * count + 2] = L - x - y;
      count++;
    }
  }
  return count;
}

libgrpp_parameters_t libgrpp_params = {1e-16, 1e-16, 1e-16,
                                       cartesian_generator};

void libgrpp_set_default_parameters(void) {
  libgrpp_set_radial_tolerance(1e-16);
  libgrpp_set_angular_screening_tolerance(1e-16);
  libgrpp_set_modified_bessel_tolerance(1e-16);
  libgrpp_set_cartesian_generator(cartesian_generator);
}

void libgrpp_set_radial_tolerance(double tolerance) {
  libgrpp_params.radial_tolerance = tolerance;
}

void libgrpp_set_angular_screening_tolerance(double tolerance) {
  libgrpp_params.angular_screening_tolerance = tolerance;
}

void libgrpp_set_modified_bessel_tolerance(double tolerance) {
  libgrpp_params.modified_bessel_tolerance = tolerance;
}

void libgrpp_set_cartesian_order(int order) {
  cp_assert(order == LIBGRPP_CART_ORDER_DIRAC ||
            order == LIBGRPP_CART_ORDER_TURBOMOLE);
  libgrpp_set_cartesian_generator(cartesian_generator);
}

void libgrpp_set_cartesian_generator(int (*generator)(int L, int *cart_list)) {
  libgrpp_params.cartesian_generator = generator;
}

int libgrpp_nlm_to_linear(int *nlm) {
  int *list = NULL;
  if (libgrpp_params.cartesian_generator != cartesian_generator) {
    list = libgrpp_generate_shell_cartesians(nlm[0] + nlm[1] + nlm[2]);
  }
  int index = libgrpp_cartesian_index(nlm, list);
  free(list);
  return index;
}
