/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2026 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: BSD-3-Clause                                     */
/*----------------------------------------------------------------------------*/
#include "grid_omp_schedule.h"
#include "../../base/cp_assert.h"
#include "grid_common.h"

#include <math.h>
#include <omp.h>
#include <stdlib.h>

typedef struct {
  double cost;
  int block;
} grid_omp_schedule_entry;

/*******************************************************************************
 * \brief Descending cost, then ascending block (total order).
 ******************************************************************************/
static int compare_entries(const void *a, const void *b) {
  const grid_omp_schedule_entry *x = (const grid_omp_schedule_entry *)a;
  const grid_omp_schedule_entry *y = (const grid_omp_schedule_entry *)b;
  if (x->cost != y->cost) {
    return (x->cost < y->cost) ? 1 : -1;
  }
  return x->block - y->block;
}

/*******************************************************************************
 * \brief Creates a schedule. See grid_omp_schedule.h for details.
 ******************************************************************************/
void grid_omp_schedule_create(const int nblocks, const double dh_inv[3][3],
                              grid_omp_schedule *schedule) {
  schedule->nblocks = nblocks;
  schedule->h_inv =
      fmax(fabs(dh_inv[0][0]), fmax(fabs(dh_inv[1][1]), fabs(dh_inv[2][2])));
  schedule->cost = calloc(imax(nblocks, 1), sizeof(double));
  schedule->order = malloc(imax(nblocks, 1) * sizeof(int));
  schedule->start = malloc((omp_get_max_threads() + 1) * sizeof(int));
  cp_assert(schedule->cost != NULL && schedule->order != NULL &&
            schedule->start != NULL);
}

/*******************************************************************************
 * \brief Adds the cost of a task. See grid_omp_schedule.h for details.
 ******************************************************************************/
void grid_omp_schedule_cost(const int block, const double radius, const int lp,
                            grid_omp_schedule *schedule) {
  const double n = 1.0 + 2.0 * radius * schedule->h_inv;
  schedule->cost[block] += n * n * n * (lp + 1);
}

/*******************************************************************************
 * \brief Assigns the blocks to threads. See grid_omp_schedule.h for details.
 ******************************************************************************/
void grid_omp_schedule_assign(const int nthreads, grid_omp_schedule *schedule) {
  const int nblocks = schedule->nblocks;
  int *const order = schedule->order, *const start = schedule->start;
  grid_omp_schedule_entry *entries =
      malloc(imax(nblocks, 1) * sizeof(grid_omp_schedule_entry));
  int *owner = malloc(imax(nblocks, 1) * sizeof(int));
  double *load = calloc(nthreads, sizeof(double));
  cp_assert(entries != NULL && owner != NULL && load != NULL);
  cp_assert(nthreads <= omp_get_max_threads());
  for (int i = 0; i < nblocks; i++) {
    entries[i].cost = schedule->cost[i];
    entries[i].block = i;
  }
  qsort(entries, nblocks, sizeof(grid_omp_schedule_entry), compare_entries);
  for (int i = 0; i < nblocks; i++) {
    int t = 0;
    for (int u = 1; u < nthreads; u++) {
      if (load[u] < load[t]) {
        t = u;
      }
    }
    owner[entries[i].block] = t;
    load[t] += entries[i].cost;
  }
  // Blocks of each thread in ascending order.
  for (int t = 0; t <= nthreads; t++) {
    start[t] = 0;
  }
  for (int i = 0; i < nblocks; i++) {
    start[owner[i] + 1]++;
  }
  for (int t = 0; t < nthreads; t++) {
    start[t + 1] += start[t];
  }
  for (int i = 0, t; i < nblocks; i++) {
    t = owner[i];
    order[start[t]++] = i;
  }
  for (int t = nthreads; t > 0; t--) {
    start[t] = start[t - 1];
  }
  start[0] = 0;
  free(load);
  free(owner);
  free(entries);
}

/*******************************************************************************
 * \brief Releases a schedule. See grid_omp_schedule.h for details.
 ******************************************************************************/
void grid_omp_schedule_free(grid_omp_schedule *schedule) {
  free(schedule->start);
  free(schedule->order);
  free(schedule->cost);
}

// EOF
