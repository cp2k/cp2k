/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2026 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: BSD-3-Clause                                     */
/*----------------------------------------------------------------------------*/
#ifndef CP_MPI_SERIAL_H
#define CP_MPI_SERIAL_H

/* Communicator handles shared by the serial Fortran and C wrappers. */
#define CP_MPI_SERIAL_COMM_NULL (-3)
#define CP_MPI_SERIAL_COMM_SELF (-11)
#define CP_MPI_SERIAL_COMM_WORLD (-12)
#define CP_MPI_SERIAL_COMM_DEFAULT 1

#endif
