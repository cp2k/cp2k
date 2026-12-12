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

#ifndef __TYPE1_MCMURCHIE_DAVIDSON_H__
#define __TYPE1_MCMURCHIE_DAVIDSON_H__

#include "libgrpp_types.h"

void libgrpp_type1_integrals_mcmurchie_davidson_1978(
    libgrpp_shell_t *shell_A, libgrpp_shell_t *shell_B, double *origin_C,
    double alpha_C, int ecp_power, double *rpp_matrix);

void libgrpp_type1_primitive_shell_pair(libgrpp_shell_t *shell_A, double a,
                                        libgrpp_shell_t *shell_B, double b,
                                        double *C, double c, int power,
                                        double *matrix);

#endif // TYPE1_MCMURCHIE_DAVIDSON_H
