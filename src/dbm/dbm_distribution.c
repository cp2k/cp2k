/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2026 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: BSD-3-Clause                                     */
/*----------------------------------------------------------------------------*/
#include "dbm_distribution.h"
#include "dbm_hyperparams.h"
#include "dbm_internal.h"

#include "../base/cp_assert.h"
#include <math.h>
#include <omp.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

/*******************************************************************************
 * \brief Private routine for creating a new one dimensional distribution.
 * \author Ole Schuett
 ******************************************************************************/
static void dbm_dist_1d_new(dbm_dist_1d_t *dist, const int length,
                            const int coords[length], const cp_mpi_comm_t comm,
                            const int nshards) {
  dist->comm = comm;
  dist->nshards = nshards;
  dist->my_rank = cp_mpi_comm_rank(comm);
  dist->nranks = cp_mpi_comm_size(comm);
  dist->length = length;
  dist->index2coord = malloc(length * sizeof(int));
  cp_assert(dist->index2coord != NULL || length == 0);
  if (length != 0) {
    memcpy(dist->index2coord, coords, length * sizeof(int));
  }

  // Check that cart coordinates and ranks are equivalent.
  int cart_dims[1], cart_periods[1], cart_coords[1];
  cp_mpi_cart_get(comm, 1, cart_dims, cart_periods, cart_coords);
  cp_assert(dist->nranks == cart_dims[0]);
  cp_assert(dist->my_rank == cart_coords[0]);

  // Count local rows/columns.
  for (int i = 0; i < length; i++) {
    cp_assert(0 <= coords[i] && coords[i] < dist->nranks);
    if (coords[i] == dist->my_rank) {
      dist->nlocals++;
    }
  }

  // Store local rows/columns.
  dist->local_indicies = malloc(dist->nlocals * sizeof(int));
  cp_assert(dist->local_indicies != NULL || dist->nlocals == 0);
  int j = 0;
  for (int i = 0; i < length; i++) {
    if (coords[i] == dist->my_rank) {
      dist->local_indicies[j++] = i;
    }
  }
  cp_assert(j == dist->nlocals);
}

/*******************************************************************************
 * \brief Private routine for releasing a one dimensional distribution.
 * \author Ole Schuett
 ******************************************************************************/
static void dbm_dist_1d_free(dbm_dist_1d_t *dist) {
  free(dist->index2coord);
  free(dist->local_indicies);
  cp_mpi_comm_free(&dist->comm);
}

/*******************************************************************************
 * \brief Private routine for finding the optimal number of shard rows.
 * \author Ole Schuett
 ******************************************************************************/
static int find_best_nrow_shards(const int nshards, const int nrows,
                                 const int ncols) {
  const double target = imax(nrows, 1) / (double)imax(ncols, 1);
  int best_nrow_shards = nshards;
  double best_error = fabs(log(target / (double)nshards));

  for (int nrow_shards = 1; nrow_shards <= nshards; nrow_shards++) {
    const int ncol_shards = nshards / nrow_shards;
    if (nrow_shards * ncol_shards != nshards) {
      continue; // Not a factor of nshards.
    }
    const double ratio = (double)nrow_shards / (double)ncol_shards;
    const double error = fabs(log(target / ratio));
    if (error < best_error) {
      best_error = error;
      best_nrow_shards = nrow_shards;
    }
  }
  return best_nrow_shards;
}

/*******************************************************************************
 * \brief Creates a new two dimensional distribution.
 * \author Ole Schuett
 ******************************************************************************/
void dbm_distribution_new(dbm_distribution_t **dist_out, const int fortran_comm,
                          const int nrows, const int ncols,
                          const int row_dist[nrows],
                          const int col_dist[ncols]) {
  cp_assert(omp_get_num_threads() == 1);
  dbm_distribution_t *dist = calloc(1, sizeof(dbm_distribution_t));
  dist->ref_count = 1;

  dist->comm = cp_mpi_comm_dup(cp_mpi_comm_f2c(fortran_comm));
  dist->my_rank = cp_mpi_comm_rank(dist->comm);
  dist->nranks = cp_mpi_comm_size(dist->comm);

  const int row_dim_remains[2] = {1, 0};
  const cp_mpi_comm_t row_comm = cp_mpi_cart_sub(dist->comm, row_dim_remains);

  const int col_dim_remains[2] = {0, 1};
  const cp_mpi_comm_t col_comm = cp_mpi_cart_sub(dist->comm, col_dim_remains);

  const int nshards = DBM_SHARDS_PER_THREAD * omp_get_max_threads();
  const int nrow_shards = find_best_nrow_shards(nshards, nrows, ncols);
  const int ncol_shards = nshards / nrow_shards;

  dbm_dist_1d_new(&dist->rows, nrows, row_dist, row_comm, nrow_shards);
  dbm_dist_1d_new(&dist->cols, ncols, col_dist, col_comm, ncol_shards);

  cp_assert(*dist_out == NULL);
  *dist_out = dist;
}

/*******************************************************************************
 * \brief Increases the reference counter of the given distribution.
 * \author Ole Schuett
 ******************************************************************************/
void dbm_distribution_hold(dbm_distribution_t *dist) {
  cp_assert(dist->ref_count > 0);
  dist->ref_count++;
}

/*******************************************************************************
 * \brief Decreases the reference counter of the given distribution.
 * \author Ole Schuett
 ******************************************************************************/
void dbm_distribution_release(dbm_distribution_t *dist) {
  cp_assert(dist->ref_count > 0);
  dist->ref_count--;
  if (dist->ref_count == 0) {
    dbm_dist_1d_free(&dist->rows);
    dbm_dist_1d_free(&dist->cols);
    cp_mpi_comm_free(&dist->comm);
    free(dist);
  }
}

/*******************************************************************************
 * \brief Returns whether two distributions are structurally identical.
 * \author Ole Schuett
 ******************************************************************************/
bool dbm_distribution_is_equal(const dbm_distribution_t *dist_a,
                               const dbm_distribution_t *dist_b) {
  cp_assert(dist_a != NULL && dist_b != NULL);
  cp_assert(dist_a->ref_count > 0 && dist_b->ref_count > 0);
  if (dist_a == dist_b) {
    return true;
  }
  if (dist_a->nranks != dist_b->nranks || dist_a->my_rank != dist_b->my_rank ||
      dist_a->rows.length != dist_b->rows.length ||
      dist_a->cols.length != dist_b->cols.length ||
      dist_a->rows.nranks != dist_b->rows.nranks ||
      dist_a->cols.nranks != dist_b->cols.nranks ||
      dist_a->rows.my_rank != dist_b->rows.my_rank ||
      dist_a->cols.my_rank != dist_b->cols.my_rank ||
      dist_a->rows.nshards != dist_b->rows.nshards ||
      dist_a->cols.nshards != dist_b->cols.nshards ||
      !cp_mpi_comms_are_similar(dist_a->comm, dist_b->comm)) {
    return false;
  }
  for (int prow = 0; prow < dist_a->rows.nranks; prow++) {
    for (int pcol = 0; pcol < dist_a->cols.nranks; pcol++) {
      const int coords[2] = {prow, pcol};
      if (cp_mpi_cart_rank(dist_a->comm, coords) !=
          cp_mpi_cart_rank(dist_b->comm, coords)) {
        return false;
      }
    }
  }
  if (dist_a->rows.length > 0 &&
      memcmp(dist_a->rows.index2coord, dist_b->rows.index2coord,
             (size_t)dist_a->rows.length * sizeof(int)) != 0) {
    return false;
  }
  if (dist_a->cols.length > 0 &&
      memcmp(dist_a->cols.index2coord, dist_b->cols.index2coord,
             (size_t)dist_a->cols.length * sizeof(int)) != 0) {
    return false;
  }
  return true;
}

/*******************************************************************************
 * \brief Returns metadata of the given distribution. Any output may be NULL.
 * \author Ole Schuett
 ******************************************************************************/
void dbm_distribution_get(const dbm_distribution_t *dist, int *nrows,
                          int *ncols, const int **row_dist,
                          const int **col_dist, int *fortran_comm, int *my_rank,
                          int *nranks, int *nprows, int *npcols, int *my_prow,
                          int *my_pcol, int *prow_comm, int *pcol_comm) {
  cp_assert(dist->ref_count > 0);
  if (nrows != NULL) {
    *nrows = dist->rows.length;
  }
  if (ncols != NULL) {
    *ncols = dist->cols.length;
  }
  if (row_dist != NULL) {
    *row_dist = dist->rows.index2coord;
  }
  if (col_dist != NULL) {
    *col_dist = dist->cols.index2coord;
  }
  if (fortran_comm != NULL) {
    *fortran_comm = cp_mpi_comm_c2f(dist->comm);
  }
  if (my_rank != NULL) {
    *my_rank = dist->my_rank;
  }
  if (nranks != NULL) {
    *nranks = dist->nranks;
  }
  if (nprows != NULL) {
    *nprows = dist->rows.nranks;
  }
  if (npcols != NULL) {
    *npcols = dist->cols.nranks;
  }
  if (my_prow != NULL) {
    *my_prow = dist->rows.my_rank;
  }
  if (my_pcol != NULL) {
    *my_pcol = dist->cols.my_rank;
  }
  if (prow_comm != NULL) {
    *prow_comm = cp_mpi_comm_c2f(dist->cols.comm);
  }
  if (pcol_comm != NULL) {
    *pcol_comm = cp_mpi_comm_c2f(dist->rows.comm);
  }
}

/*******************************************************************************
 * \brief Returns the rows of the given distribution.
 * \author Ole Schuett
 ******************************************************************************/
void dbm_distribution_row_dist(const dbm_distribution_t *dist, int *nrows,
                               const int **row_dist) {
  cp_assert(dist->ref_count > 0);
  *nrows = dist->rows.length;
  *row_dist = dist->rows.index2coord;
}

/*******************************************************************************
 * \brief Returns the columns of the given distribution.
 * \author Ole Schuett
 ******************************************************************************/
void dbm_distribution_col_dist(const dbm_distribution_t *dist, int *ncols,
                               const int **col_dist) {
  cp_assert(dist->ref_count > 0);
  *ncols = dist->cols.length;
  *col_dist = dist->cols.index2coord;
}

/*******************************************************************************
 * \brief Returns the MPI rank on which the given block should be stored.
 * \author Ole Schuett
 ******************************************************************************/
int dbm_distribution_stored_coords(const dbm_distribution_t *dist,
                                   const int row, const int col) {
  cp_assert(dist->ref_count > 0);
  cp_assert(0 <= row && row < dist->rows.length);
  cp_assert(0 <= col && col < dist->cols.length);
  int coords[2] = {dist->rows.index2coord[row], dist->cols.index2coord[col]};
  return cp_mpi_cart_rank(dist->comm, coords);
}

// EOF
