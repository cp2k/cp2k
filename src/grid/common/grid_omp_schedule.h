/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2026 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: BSD-3-Clause                                     */
/*----------------------------------------------------------------------------*/
#ifndef GRID_OMP_SCHEDULE_H
#define GRID_OMP_SCHEDULE_H

/*******************************************************************************
 * \brief Static schedule of blocks onto OpenMP threads by estimated cost. The
 *        assignment depends only on the costs and the number of threads, hence
 *        results are reproducible for a given number of threads.
 *        Thread t processes the blocks order[start[t]] up to
 *        order[start[t + 1] - 1] in ascending order.
 ******************************************************************************/
typedef struct {
  int nblocks;
  double h_inv; // inverse of the smallest grid spacing (points per length)
  double *cost; // estimated cost of each block
  int *order;   // blocks grouped by thread
  int *start;   // first entry of each thread in order (number of threads + 1)
} grid_omp_schedule;

/*******************************************************************************
 * \brief Creates a schedule for the given number of blocks (zero cost each).
 * \param nblocks  Number of blocks.
 * \param dh_inv   Inverse of the grid's incremental matrix.
 * \param schedule The schedule to be created.
 ******************************************************************************/
void grid_omp_schedule_create(const int nblocks, const double dh_inv[3][3],
                              grid_omp_schedule *schedule);

/*******************************************************************************
 * \brief Adds the estimated cost of a task to its block: the points of the
 *        task's cube times its polynomial degree plus one.
 * \param block    Index of the block (starting at zero).
 * \param radius   Radius of the task.
 * \param lp       Polynomial degree of the task (la_max + lb_max).
 * \param schedule The schedule.
 ******************************************************************************/
void grid_omp_schedule_cost(const int block, const double radius, const int lp,
                            grid_omp_schedule *schedule);

/*******************************************************************************
 * \brief Assigns the blocks to the threads: largest block first, each to the
 *        least loaded thread. To be called by one thread (omp single).
 * \param nthreads Number of threads (at most omp_get_max_threads()).
 * \param schedule The schedule.
 ******************************************************************************/
void grid_omp_schedule_assign(const int nthreads, grid_omp_schedule *schedule);

/*******************************************************************************
 * \brief Releases the memory of a schedule.
 ******************************************************************************/
void grid_omp_schedule_free(grid_omp_schedule *schedule);

#endif

// EOF
