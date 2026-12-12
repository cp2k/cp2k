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

#ifndef LIBGRPP_RADIAL_TYPE1_INTEGRAL_H
#define LIBGRPP_RADIAL_TYPE1_INTEGRAL_H

#include "libgrpp.h"

double *libgrpp_tabulate_radial_type1_integrals(
    int lambda_max, int n_max, double CA_2, double CB_2, double alpha_A,
    double alpha_B, double k, double prefactor,
    double (*potential)(double r, void *params), void *potential_params);

void libgrpp_radial_potential_primitive_pair(
    const libgrpp_shell_t *shell_A, double alpha_A,
    const libgrpp_shell_t *shell_B, double alpha_B, const double *C,
    double (*potential)(double r, void *params), void *potential_params,
    double *matrix);

#endif // LIBGRPP_RADIAL_TYPE1_INTEGRAL_H
