/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2026 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: BSD-3-Clause                                     */
/*----------------------------------------------------------------------------*/
#include "dbm_matrix.h"
#include "dbm_hyperparams.h"

#include "../base/cp_assert.h"
#include <math.h>
#include <omp.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

/*******************************************************************************
 * \brief Creates a new matrix.
 * \author Ole Schuett
 ******************************************************************************/
void dbm_create(dbm_matrix_t **matrix_out, dbm_distribution_t *dist,
                const char name[], const int nrows, const int ncols,
                const int row_sizes[nrows], const int col_sizes[ncols]) {
  cp_assert(omp_get_num_threads() == 1);

  dbm_matrix_t *const matrix = calloc(1, sizeof(dbm_matrix_t));

  cp_assert(dist->rows.length == nrows);
  cp_assert(dist->cols.length == ncols);
  dbm_distribution_hold(dist);
  matrix->dist = dist;

  size_t size = (strlen(name) + 1) * sizeof(char);
  matrix->name = malloc(size);
  cp_assert(matrix->name != NULL && name != NULL);
  memcpy(matrix->name, name, size);

  matrix->nrows = nrows;
  matrix->ncols = ncols;

  size = nrows * sizeof(int);
  matrix->row_sizes = malloc(size);
  cp_assert(matrix->row_sizes != NULL || size == 0);
  if (size != 0) {
    memcpy(matrix->row_sizes, row_sizes, size);
  }

  size = ncols * sizeof(int);
  matrix->col_sizes = malloc(size);
  cp_assert(matrix->col_sizes != NULL || size == 0);
  if (size != 0) {
    memcpy(matrix->col_sizes, col_sizes, size);
  }

  const int num_shards = dbm_get_num_shards(matrix);
  matrix->shards = malloc(num_shards * sizeof(dbm_shard_t));
  cp_assert(matrix->shards != NULL || num_shards == 0);
#pragma omp parallel for
  for (int ishard = 0; ishard < num_shards; ishard++) {
    dbm_shard_init(&matrix->shards[ishard]);
  }

  cp_assert(*matrix_out == NULL);
  *matrix_out = matrix;
}

/*******************************************************************************
 * \brief Releases a matrix and all its ressources.
 * \author Ole Schuett
 ******************************************************************************/
void dbm_release(dbm_matrix_t *matrix) {
  cp_assert(omp_get_num_threads() == 1);
  for (int ishard = 0; ishard < dbm_get_num_shards(matrix); ishard++) {
    dbm_shard_release(&matrix->shards[ishard]);
  }
  dbm_distribution_release(matrix->dist);
  free(matrix->row_sizes);
  free(matrix->col_sizes);
  free(matrix->shards);
  free(matrix->name);
  free(matrix);
}

/*******************************************************************************
 * \brief Copies content of matrix_b into matrix_a.
 *        Matrices must have the same row/col block sizes and distribution.
 *        If name is non-NULL, matrix_a is renamed to name.
 *        If keep_sparsity is true, only existing blocks of matrix_a are
 *        updated (and blocks absent from matrix_b are zeroed).
 * \author Ole Schuett
 ******************************************************************************/
void dbm_copy(dbm_matrix_t *matrix_a, const dbm_matrix_t *matrix_b,
              const char name[], const bool keep_sparsity) {
  cp_assert(omp_get_num_threads() == 1);

  cp_assert(matrix_b->nrows == matrix_a->nrows);
  for (int i = 0; i < matrix_b->nrows; i++) {
    cp_assert(matrix_b->row_sizes[i] == matrix_a->row_sizes[i]);
  }
  cp_assert(matrix_b->ncols == matrix_a->ncols);
  for (int i = 0; i < matrix_b->ncols; i++) {
    cp_assert(matrix_b->col_sizes[i] == matrix_a->col_sizes[i]);
  }
  cp_assert(dbm_distribution_is_equal(matrix_a->dist, matrix_b->dist));

  if (name != NULL && name != matrix_a->name) {
    const size_t size = (strlen(name) + 1) * sizeof(char);
    char *const new_name = malloc(size);
    cp_assert(new_name != NULL);
    memcpy(new_name, name, size);
    free(matrix_a->name);
    matrix_a->name = new_name;
  }

  if (matrix_a == matrix_b) {
    return;
  }

  if (!keep_sparsity) {
#pragma omp parallel for DBM_OMP_SCHEDULE
    for (int ishard = 0; ishard < dbm_get_num_shards(matrix_a); ++ishard) {
      dbm_shard_copy(&matrix_a->shards[ishard], &matrix_b->shards[ishard]);
    }

  } else { // keep sparsity
#pragma omp parallel for DBM_OMP_SCHEDULE
    for (int ishard = 0; ishard < dbm_get_num_shards(matrix_a); ++ishard) {
      dbm_shard_t *const shard_a = &matrix_a->shards[ishard];
      const dbm_shard_t *const shard_b = &matrix_b->shards[ishard];
      for (int iblock = 0; iblock < shard_a->nblocks; ++iblock) {
        const dbm_block_t *const blk_a = &shard_a->blocks[iblock];
        const int block_size =
            matrix_a->row_sizes[blk_a->row] * matrix_a->col_sizes[blk_a->col];
        if (block_size > 0) {
          double *const data_a = &shard_a->data[blk_a->offset];
          const dbm_block_t *const blk_b =
              dbm_shard_lookup(shard_b, blk_a->row, blk_a->col);
          if (blk_b != NULL) {
            const double *const data_b = &shard_b->data[blk_b->offset];
            memcpy(data_a, data_b, block_size * sizeof(double));
          } else {
            memset(data_a, 0, block_size * sizeof(double));
          }
        }
      }
    }
  }
}

/*******************************************************************************
 * \brief Private routine for redistributing (and optionally transposing)
 *        content of src into dst. Matrices may have different distributions.
 * \author Ole Schuett
 ******************************************************************************/
static void dbm_redistribute_internal(const dbm_matrix_t *src,
                                      dbm_matrix_t *dst, const bool transpose) {
  cp_assert(omp_get_num_threads() == 1);
  if (transpose) {
    cp_assert(src->nrows == dst->ncols);
    for (int i = 0; i < src->nrows; i++) {
      cp_assert(src->row_sizes[i] == dst->col_sizes[i]);
    }
    cp_assert(src->ncols == dst->nrows);
    for (int i = 0; i < src->ncols; i++) {
      cp_assert(src->col_sizes[i] == dst->row_sizes[i]);
    }
  } else {
    cp_assert(src->nrows == dst->nrows);
    for (int i = 0; i < src->nrows; i++) {
      cp_assert(src->row_sizes[i] == dst->row_sizes[i]);
    }
    cp_assert(src->ncols == dst->ncols);
    for (int i = 0; i < src->ncols; i++) {
      cp_assert(src->col_sizes[i] == dst->col_sizes[i]);
    }
  }

  cp_assert(cp_mpi_comms_are_similar(src->dist->comm, dst->dist->comm));
  const cp_mpi_comm_t comm = dst->dist->comm;
  const int nranks = cp_mpi_comm_size(comm);

  // 1st pass: Compute send_count.
  int send_count[nranks];
  memset(send_count, 0, nranks * sizeof(int));
  for (int ishard = 0; ishard < dbm_get_num_shards(src); ishard++) {
    const dbm_shard_t *const shard = &src->shards[ishard];
    for (int iblock = 0; iblock < shard->nblocks; iblock++) {
      const dbm_block_t *const blk = &shard->blocks[iblock];
      const int row_size = src->row_sizes[blk->row];
      const int col_size = src->col_sizes[blk->col];
      const int block_size = row_size * col_size;
      const int dst_row = transpose ? blk->col : blk->row;
      const int dst_col = transpose ? blk->row : blk->col;
      const int rank = dbm_get_stored_coordinates(dst, dst_row, dst_col);
      cp_assert(0 <= rank && rank < nranks);
      send_count[rank] += 2 + block_size;
    }
  }

  // 1st communication: Exchange counts.
  int recv_count[nranks];
  cp_mpi_alltoall_int(send_count, 1, recv_count, 1, comm);

  // Compute displacements and allocate data buffers.
  int send_displ[nranks + 1], recv_displ[nranks + 1];
  send_displ[0] = recv_displ[0] = 0;
  for (int irank = 1; irank <= nranks; irank++) {
    send_displ[irank] = send_displ[irank - 1] + send_count[irank - 1];
    recv_displ[irank] = recv_displ[irank - 1] + recv_count[irank - 1];
  }
  const int total_send_count = send_displ[nranks];
  const int total_recv_count = recv_displ[nranks];
  double *const data_send = cp_mpi_alloc_mem(total_send_count * sizeof(double));
  double *const data_recv = cp_mpi_alloc_mem(total_recv_count * sizeof(double));

  // 2nd pass: Fill send_data.
  int send_data_positions[nranks];
  memcpy(send_data_positions, send_displ, nranks * sizeof(int));
  for (int ishard = 0; ishard < dbm_get_num_shards(src); ishard++) {
    const dbm_shard_t *const shard = &src->shards[ishard];
    for (int iblock = 0; iblock < shard->nblocks; iblock++) {
      const dbm_block_t *const blk = &shard->blocks[iblock];
      const double *const blk_data = &shard->data[blk->offset];
      const int row_size = src->row_sizes[blk->row];
      const int col_size = src->col_sizes[blk->col];
      const int block_size = row_size * col_size;
      const int dst_row = transpose ? blk->col : blk->row;
      const int dst_col = transpose ? blk->row : blk->col;
      const int rank = dbm_get_stored_coordinates(dst, dst_row, dst_col);
      const int pos = send_data_positions[rank];
      data_send[pos + 0] = dst_row; // send integers as doubles
      data_send[pos + 1] = dst_col;
      if (transpose) {
        double *const dst_data = &data_send[pos + 2];
        for (int i = 0; i < row_size; i++) {
          for (int j = 0; j < col_size; j++) {
            dst_data[i * col_size + j] = blk_data[j * row_size + i];
          }
        }
      } else if (block_size != 0) {
        memcpy(&data_send[pos + 2], blk_data, block_size * sizeof(double));
      }
      send_data_positions[rank] += 2 + block_size;
    }
  }
  for (int irank = 0; irank < nranks; irank++) {
    cp_assert(send_data_positions[irank] == send_displ[irank + 1]);
  }

  // 2nd communication: Exchange data.
  cp_mpi_alltoallv_double(data_send, send_count, send_displ, data_recv,
                          recv_count, recv_displ, comm);
  cp_mpi_free_mem(data_send);

  // 3rd pass: Unpack data.
  dbm_clear(dst);
  int recv_data_pos = 0;
  while (recv_data_pos < total_recv_count) {
    const int row = (int)data_recv[recv_data_pos + 0];
    const int col = (int)data_recv[recv_data_pos + 1];
    cp_assert(data_recv[recv_data_pos + 0] == (double)row);
    cp_assert(data_recv[recv_data_pos + 1] == (double)col);
    dbm_put_block(dst, row, col, false, &data_recv[recv_data_pos + 2]);
    const int row_size = dst->row_sizes[row];
    const int col_size = dst->col_sizes[col];
    const int block_size = row_size * col_size;
    recv_data_pos += 2 + block_size;
  }
  cp_assert(recv_data_pos == total_recv_count);
  cp_mpi_free_mem(data_recv);
}

/*******************************************************************************
 * \brief Copies content of matrix into redist.
 *        Matrices may have different distributions.
 * \author Ole Schuett
 ******************************************************************************/
void dbm_redistribute(const dbm_matrix_t *matrix, dbm_matrix_t *redist) {
  dbm_redistribute_internal(matrix, redist, false);
}

/*******************************************************************************
 * \brief Transposes content of matrix into transposed.
 *        Matrices may have different distributions.
 * \author Ole Schuett
 ******************************************************************************/
void dbm_transpose(dbm_matrix_t *transposed, const dbm_matrix_t *matrix) {
  dbm_redistribute_internal(matrix, transposed, true);
}

/*******************************************************************************
 * \brief Looks up a block from given matrics. This routine is thread-safe.
 *        If the block is not found then a null pointer is returned.
 * \author Ole Schuett
 ******************************************************************************/
void dbm_get_block_p(dbm_matrix_t *matrix, const int row, const int col,
                     double **block, int *row_size, int *col_size) {
  cp_assert(0 <= row && row < matrix->nrows);
  cp_assert(0 <= col && col < matrix->ncols);
  cp_assert(dbm_get_stored_coordinates(matrix, row, col) ==
            matrix->dist->my_rank);
  *row_size = matrix->row_sizes[row];
  *col_size = matrix->col_sizes[col];
  *block = NULL;

  const int ishard = dbm_get_shard_index(matrix, row, col);
  const dbm_shard_t *const shard = &matrix->shards[ishard];
  const dbm_block_t *const blk = dbm_shard_lookup(shard, row, col);
  if (blk != NULL) {
    *block = &shard->data[blk->offset];
  }
}

/*******************************************************************************
 * \brief Adds a block to given matrix. This routine is thread-safe.
 *        If block already exist then it gets overwritten (or summed).
 * \author Ole Schuett
 ******************************************************************************/
void dbm_put_block(dbm_matrix_t *matrix, const int row, const int col,
                   const bool summation, const double *block) {
  cp_assert(0 <= row && row < matrix->nrows);
  cp_assert(0 <= col && col < matrix->ncols);
  cp_assert(dbm_get_stored_coordinates(matrix, row, col) ==
            matrix->dist->my_rank);
  const int row_size = matrix->row_sizes[row];
  const int col_size = matrix->col_sizes[col];
  const int block_size = row_size * col_size;

  const int ishard = dbm_get_shard_index(matrix, row, col);
  dbm_shard_t *const shard = &matrix->shards[ishard];
  omp_set_lock(&shard->lock);
  const dbm_block_t *const blk =
      dbm_shard_get_or_allocate_block(shard, row, col, block_size);
  double *const blk_data = &shard->data[blk->offset];
  if (summation) {
    cp_assert(blk_data != NULL || 0 == block_size);
    for (int i = 0; i < block_size; i++) {
      blk_data[i] += block[i];
    }
  } else if (block_size != 0) {
    memcpy(blk_data, block, block_size * sizeof(double));
  }
  omp_unset_lock(&shard->lock);
}

/*******************************************************************************
 * \brief Remove all blocks from matrix, but does not release underlying memory.
 * \author Ole Schuett
 ******************************************************************************/
void dbm_clear(dbm_matrix_t *matrix) {
  cp_assert(omp_get_num_threads() == 1);

#pragma omp parallel for DBM_OMP_SCHEDULE
  for (int ishard = 0; ishard < dbm_get_num_shards(matrix); ishard++) {
    dbm_shard_t *const shard = &matrix->shards[ishard];
    shard->data_promised = shard->data_size = shard->nblocks = 0;
    // Does not deallocate memory, hence data_allocated remains unchanged.
    memset(shard->hashtable, 0, shard->hashtable_size * sizeof(int));
  }
}

/*******************************************************************************
 * \brief Removes all blocks from the matrix whose norm is below the threshold.
 *        Blocks of size zero are always kept.
 * \author Ole Schuett
 ******************************************************************************/
void dbm_filter(dbm_matrix_t *matrix, const double eps) {
  cp_assert(omp_get_num_threads() == 1);

  if (eps == 0.0) {
    return;
  }
  const double eps2 = eps * eps;

#pragma omp parallel for DBM_OMP_SCHEDULE
  for (int ishard = 0; ishard < dbm_get_num_shards(matrix); ishard++) {
    dbm_shard_t *const shard = &matrix->shards[ishard];
    const int old_nblocks = shard->nblocks;
    shard->nblocks = shard->data_promised = 0;
    memset(shard->hashtable, 0, shard->hashtable_size * sizeof(int));

    for (int iblock = 0; iblock < old_nblocks; iblock++) {
      const dbm_block_t old_blk = shard->blocks[iblock];
      const double *old_blk_data = &shard->data[old_blk.offset];
      const int row_size = matrix->row_sizes[old_blk.row];
      const int col_size = matrix->col_sizes[old_blk.col];
      const int block_size = row_size * col_size;
      double norm = 0.0;
      for (int i = 0; i < block_size; i++) {
        const double value = old_blk_data[i];
        norm += value * value;
        if (eps2 <= norm) {
          break;
        }
      }
      // For historic reasons zero-sized blocks are never filtered.
      if (block_size > 0 && norm < eps2) {
        continue; // filter the block
      }
      // Re-create block.
      dbm_block_t *const new_blk = dbm_shard_promise_new_block(
          shard, old_blk.row, old_blk.col, block_size);
      cp_assert(new_blk->offset <= old_blk.offset);
      if (new_blk->offset != old_blk.offset) {
        // Using memmove because it can handle overlapping buffers.
        double *new_blk_data = &shard->data[new_blk->offset];
        memmove(new_blk_data, old_blk_data, block_size * sizeof(double));
      }
    }
    shard->data_size = shard->data_promised;
    // TODO: Could call realloc to release excess memory.
  }
}

/*******************************************************************************
 * \brief Adds list of blocks efficiently. The blocks will be filled with zeros.
 *        This routine must always be called within an OpenMP parallel region.
 * \author Ole Schuett and Hans Pabst
 ******************************************************************************/
void dbm_reserve_blocks(dbm_matrix_t *matrix, const int nblocks,
                        const int rows[], const int cols[]) {
  // TODO: Temporary DBCSR migration workaround - allow calls outside an OpenMP
  // parallel region. Remove this block once callers use OpenMP.
  if (!omp_in_parallel() && omp_get_max_threads() > 1) {
    if (nblocks == 0) {
      return;
    }
#pragma omp parallel
    {
      if (omp_get_thread_num() == 0) {
        dbm_reserve_blocks(matrix, nblocks, rows, cols);
      } else {
        dbm_reserve_blocks(matrix, 0, NULL, NULL);
      }
    }
    return;
  }
  cp_assert(omp_get_num_threads() == omp_get_max_threads() &&
            "Please call dbm_reserve_blocks within an OpenMP parallel region.");
  const int my_rank = matrix->dist->my_rank;
  const int nshards = dbm_get_num_shards(matrix);
  const int nthreads = omp_get_num_threads();
  const int ithread = omp_get_thread_num();
  // Fast-track for single-threaded runs.
  if (nthreads == 1 && nshards == 1) {
    dbm_shard_t *const shard = &matrix->shards[0];
    dbm_shard_reserve(shard, shard->nblocks + nblocks);
    for (int i = 0; i < nblocks; i++) {
      const int row = rows[i], col = cols[i];
      cp_assert(0 <= row && row < matrix->nrows);
      cp_assert(0 <= col && col < matrix->ncols);
      cp_assert(dbm_get_stored_coordinates(matrix, row, col) == my_rank);
      const int block_size = matrix->row_sizes[row] * matrix->col_sizes[col];
      dbm_shard_get_or_promise_block(shard, row, col, block_size);
    }
    dbm_shard_allocate_promised_blocks(shard);
    return;
  }

  // Shared by the threads: blocks are binned by shard such that a single
  // thread owns a shard (no locks).
  int *workspace = NULL;
  int *reserve_rowcol = NULL;

#pragma omp single copyprivate(workspace)
  {
    const size_t count = (size_t)nthreads * nshards + nshards + 1;
    workspace = calloc(count, sizeof(*workspace));
    cp_assert(workspace != NULL);
  }
  int *const reserve_offset = workspace;
  int *const reserve_start = reserve_offset + (size_t)nthreads * nshards;
  int *const offset = reserve_offset + (size_t)ithread * nshards;
  for (int i = 0; i < nblocks; i++) {
    const int row = rows[i], col = cols[i];
    cp_assert(0 <= row && row < matrix->nrows);
    cp_assert(0 <= col && col < matrix->ncols);
    cp_assert(dbm_get_stored_coordinates(matrix, row, col) == my_rank);
    ++offset[dbm_get_shard_index(matrix, row, col)];
  }
#pragma omp barrier

#pragma omp single copyprivate(reserve_rowcol)
  { // exclusive prefix sum over shards (major) and threads (minor)
    int total = 0;
    for (int ishard = 0; ishard < nshards; ishard++) {
      reserve_start[ishard] = total;
      for (int i = 0; i < nthreads; i++) {
        int *const count = reserve_offset + (size_t)i * nshards + ishard;
        const int n = *count;
        *count = total;
        total += n;
      }
    }
    reserve_start[nshards] = total;
    reserve_rowcol =
        (0 < total ? malloc(2 * (size_t)total * sizeof(int)) : NULL);
    cp_assert(reserve_rowcol != NULL || 0 == total);
  }
  for (int i = 0; i < nblocks; i++) {
    const int j = offset[dbm_get_shard_index(matrix, rows[i], cols[i])]++;
    reserve_rowcol[2 * j + 0] = rows[i];
    reserve_rowcol[2 * j + 1] = cols[i];
  }
#pragma omp barrier

#pragma omp for DBM_OMP_SCHEDULE
  for (int ishard = 0; ishard < nshards; ishard++) {
    const int reserve_nblocks_ishard =
        reserve_start[ishard + 1] - reserve_start[ishard];
    if (reserve_nblocks_ishard == 0) {
      continue;
    }
    dbm_shard_t *const shard = &matrix->shards[ishard];
    // one rebuild of the hashtable rather than one per growth
    dbm_shard_reserve(shard, shard->nblocks + reserve_nblocks_ishard);
    for (int j = reserve_start[ishard]; j < reserve_start[ishard + 1]; j++) {
      const int row = reserve_rowcol[2 * j + 0];
      const int col = reserve_rowcol[2 * j + 1];
      const int block_size = matrix->row_sizes[row] * matrix->col_sizes[col];
      dbm_shard_get_or_promise_block(shard, row, col, block_size);
    }
    dbm_shard_allocate_promised_blocks(shard);
  }

#pragma omp single nowait
  {
    free(reserve_rowcol);
    free(workspace);
  }
}

/*******************************************************************************
 * \brief Reserves template blocks in a matrix sharing the distribution object.
 *        Block sizes may differ. Existing values are kept, new blocks zeroed.
 *        Call outside an OpenMP parallel region.
 ******************************************************************************/
void dbm_reserve_blocks_template(dbm_matrix_t *matrix,
                                 const dbm_matrix_t *matrix_template) {
  cp_assert(omp_get_num_threads() == 1);
  cp_assert(dbm_distribution_is_equal(matrix->dist, matrix_template->dist));
  if (matrix == matrix_template) {
    return;
  }

#pragma omp parallel for DBM_OMP_SCHEDULE
  for (int ishard = 0; ishard < dbm_get_num_shards(matrix); ishard++) {
    dbm_shard_t *const shard = &matrix->shards[ishard];
    const dbm_shard_t *const source = &matrix_template->shards[ishard];
    if (source->nblocks == 0) {
      continue;
    }
    if (shard->nblocks == 0) {
      dbm_shard_reserve(shard, source->nblocks);
    }
    for (int i = 0; i < source->nblocks; i++) {
      const dbm_block_t *const block = &source->blocks[i];
      const int block_size =
          matrix->row_sizes[block->row] * matrix->col_sizes[block->col];
      dbm_shard_get_or_promise_block(shard, block->row, block->col, block_size);
    }
    dbm_shard_allocate_promised_blocks(shard);
  }
}

/*******************************************************************************
 * \brief Multiplies all entries in the given matrix by the given factor alpha.
 * \author Ole Schuett
 ******************************************************************************/
void dbm_scale(dbm_matrix_t *matrix, const double alpha) {
  cp_assert(omp_get_num_threads() == 1);
  if (alpha == 1.0) {
    return;
  }
  if (alpha == 0.0) {
    dbm_zero(matrix);
    return;
  }

#pragma omp parallel for DBM_OMP_SCHEDULE
  for (int ishard = 0; ishard < dbm_get_num_shards(matrix); ishard++) {
    dbm_shard_t *const shard = &matrix->shards[ishard];
    for (int i = 0; i < shard->data_size; i++) {
      shard->data[i] *= alpha;
    }
  }
}

/*******************************************************************************
 * \brief Sets all elements of existing blocks in the given matrix to alpha.
 * \author Ole Schuett
 ******************************************************************************/
void dbm_set(dbm_matrix_t *matrix, const double alpha) {
  cp_assert(omp_get_num_threads() == 1);
  if (alpha == 0.0) {
    dbm_zero(matrix);
    return;
  }

#pragma omp parallel for DBM_OMP_SCHEDULE
  for (int ishard = 0; ishard < dbm_get_num_shards(matrix); ishard++) {
    dbm_shard_t *const shard = &matrix->shards[ishard];
    for (int i = 0; i < shard->data_size; i++) {
      shard->data[i] = alpha;
    }
  }
}

/*******************************************************************************
 * \brief Sets all blocks in the given matrix to zero.
 * \author Ole Schuett
 ******************************************************************************/
void dbm_zero(dbm_matrix_t *matrix) {
  cp_assert(omp_get_num_threads() == 1);

#pragma omp parallel for DBM_OMP_SCHEDULE
  for (int ishard = 0; ishard < dbm_get_num_shards(matrix); ishard++) {
    dbm_shard_t *const shard = &matrix->shards[ishard];
    if (shard->data != NULL) {
      memset(shard->data, 0, shard->data_size * sizeof(double));
    }
  }
}

/*******************************************************************************
 * \brief Computes matrix_a = alpha * matrix_a + beta * matrix_b.
 * \author Ole Schuett
 ******************************************************************************/
void dbm_add(dbm_matrix_t *matrix_a, const dbm_matrix_t *matrix_b,
             const double alpha, const double beta) {
  cp_assert(omp_get_num_threads() == 1);
  cp_assert(dbm_distribution_is_equal(matrix_a->dist, matrix_b->dist));

  if (matrix_a == matrix_b) {
    dbm_scale(matrix_a, alpha + beta);
    return;
  }

  dbm_scale(matrix_a, alpha);
  if (beta == 0.0) {
    return;
  }

#pragma omp parallel for DBM_OMP_SCHEDULE
  for (int ishard = 0; ishard < dbm_get_num_shards(matrix_b); ishard++) {
    dbm_shard_t *const shard_a = &matrix_a->shards[ishard];
    const dbm_shard_t *shard_b = &matrix_b->shards[ishard];
    for (int iblock = 0; iblock < shard_b->nblocks; iblock++) {
      const dbm_block_t blk_b = shard_b->blocks[iblock];
      const int row_size = matrix_b->row_sizes[blk_b.row];
      const int col_size = matrix_b->col_sizes[blk_b.col];
      cp_assert(row_size == matrix_a->row_sizes[blk_b.row]);
      cp_assert(col_size == matrix_a->col_sizes[blk_b.col]);
      const int block_size = row_size * col_size;
      const dbm_block_t *const blk_a = dbm_shard_get_or_allocate_block(
          shard_a, blk_b.row, blk_b.col, block_size);
      double *const data_a = &shard_a->data[blk_a->offset];
      const double *const data_b = &shard_b->data[blk_b.offset];
      for (int i = 0; i < block_size; i++) {
        data_a[i] += beta * data_b[i];
      }
    }
  }
}

/*******************************************************************************
 * \brief Creates an iterator for the blocks of the given matrix.
 *        The iteration order is not stable.
 *        This routine must always be called within an OpenMP parallel region.
 * \author Ole Schuett
 ******************************************************************************/
void dbm_iterator_start(dbm_iterator_t **iter_out, const dbm_matrix_t *matrix) {
  // TODO: Temporary DBCSR migration workaround - allow calls outside an OpenMP
  // parallel region. Remove `!omp_in_parallel() ||` once callers use OpenMP.
  cp_assert(
      !omp_in_parallel() ||
      (omp_get_num_threads() == omp_get_max_threads() &&
       "Please call dbm_iterator_start within an OpenMP parallel region."));
  dbm_iterator_t *iter = malloc(sizeof(dbm_iterator_t));
  cp_assert(iter != NULL);
  iter->matrix = matrix;
  iter->next_block = 0;
  iter->next_shard = omp_get_thread_num();
  while (iter->next_shard < dbm_get_num_shards(matrix) &&
         matrix->shards[iter->next_shard].nblocks == 0) {
    iter->next_shard += omp_get_num_threads();
  }
  cp_assert(*iter_out == NULL);
  *iter_out = iter;
}

/*******************************************************************************
 * \brief Returns number of blocks the iterator will provide to calling thread.
 * \author Ole Schuett
 ******************************************************************************/
int dbm_iterator_num_blocks(const dbm_iterator_t *iter) {
  int num_blocks = 0;
  for (int ishard = omp_get_thread_num();
       ishard < dbm_get_num_shards(iter->matrix);
       ishard += omp_get_num_threads()) {
    num_blocks += iter->matrix->shards[ishard].nblocks;
  }
  return num_blocks;
}

/*******************************************************************************
 * \brief Tests whether the given iterator has any block left.
 * \author Ole Schuett
 ******************************************************************************/
bool dbm_iterator_blocks_left(const dbm_iterator_t *iter) {
  return iter->next_shard < dbm_get_num_shards(iter->matrix);
}

/*******************************************************************************
 * \brief Returns the next block from the given iterator.
 * \author Ole Schuett
 ******************************************************************************/
void dbm_iterator_next_block(dbm_iterator_t *iter, int *row, int *col,
                             double **block, int *row_size, int *col_size) {
  const dbm_matrix_t *matrix = iter->matrix;
  cp_assert(iter->next_shard < dbm_get_num_shards(matrix));
  const dbm_shard_t *shard = &matrix->shards[iter->next_shard];
  cp_assert(iter->next_block < shard->nblocks);
  dbm_block_t *blk = &shard->blocks[iter->next_block];

  *row = blk->row;
  *col = blk->col;
  *row_size = matrix->row_sizes[blk->row];
  *col_size = matrix->col_sizes[blk->col];
  *block = &shard->data[blk->offset];

  iter->next_block++;
  if (iter->next_block >= shard->nblocks) {
    // Advance to the next non-empty shard...
    iter->next_shard += omp_get_num_threads();
    while (iter->next_shard < dbm_get_num_shards(matrix) &&
           matrix->shards[iter->next_shard].nblocks == 0) {
      iter->next_shard += omp_get_num_threads();
    }
    iter->next_block = 0; // ...and continue with its first block.
  }
}

/*******************************************************************************
 * \brief Releases the given iterator.
 * \author Ole Schuett
 ******************************************************************************/
void dbm_iterator_stop(dbm_iterator_t *iter) { free(iter); }

/*******************************************************************************
 * \brief Private routine to accumulate using Kahan's summation.
 * \author Hans Pabst
 ******************************************************************************/
static double kahan_sum(double value, double *accumulator,
                        double *compensation) {
  double r, c;
  cp_assert(NULL != accumulator && NULL != compensation);
  c = value - *compensation;
  r = *accumulator + c;
  *compensation = (r - *accumulator) - c;
  *accumulator = r;
  return r;
}

/*******************************************************************************
 * \brief Computes a checksum of the given matrix.
 * \author Ole Schuett
 ******************************************************************************/
double dbm_checksum(const dbm_matrix_t *matrix) {
  double checksum = 0.0, compensation = 0.0;
  for (int ishard = 0; ishard < dbm_get_num_shards(matrix); ishard++) {
    const dbm_shard_t *shard = &matrix->shards[ishard];
    for (int i = 0; i < shard->data_size; i++) {
      const double value = shard->data[i];
      kahan_sum(value * value, &checksum, &compensation);
    }
  }
  cp_mpi_sum_double(&checksum, 1, matrix->dist->comm);
  return checksum;
}

/*******************************************************************************
 * \brief Returns the largest absolute value of all matrix elements.
 * \author Ole Schuett
 ******************************************************************************/
double dbm_maxabs(const dbm_matrix_t *matrix) {
  double maxabs = 0.0;
  for (int ishard = 0; ishard < dbm_get_num_shards(matrix); ishard++) {
    const dbm_shard_t *shard = &matrix->shards[ishard];
    for (int i = 0; i < shard->data_size; i++) {
      maxabs = fmax(maxabs, fabs(shard->data[i]));
    }
  }
  cp_mpi_max_double(&maxabs, 1, matrix->dist->comm);
  return maxabs;
}

/*******************************************************************************
 * \brief Calculates maximum relative difference between matrix_a and matrix_b.
 * \author Hans Pabst
 ******************************************************************************/
double dbm_maxeps(const dbm_matrix_t *matrix_a, const dbm_matrix_t *matrix_b) {
  const int num_shards = dbm_get_num_shards(matrix_a);
  double epsilon = 0;

  cp_assert(omp_get_num_threads() == 1);
  cp_assert(dbm_distribution_is_equal(matrix_a->dist, matrix_b->dist));
  cp_assert(num_shards == dbm_get_num_shards(matrix_b));

  // Handles asymmetric sparsity: blocks in A but not B are compared against
  // zero, and blocks in B but not A are checked in a second pass. The
  // reduction(max) avoids the previous data race on the shared epsilon.
#pragma omp parallel for reduction(max : epsilon) DBM_OMP_SCHEDULE
  for (int ishard = 0; ishard < num_shards; ++ishard) {
    const dbm_shard_t *const shard_a = &matrix_a->shards[ishard];
    const dbm_shard_t *const shard_b = &matrix_b->shards[ishard];
    for (int iblock = 0; iblock < shard_a->nblocks; ++iblock) {
      const dbm_block_t *const blk_a = &shard_a->blocks[iblock];
      const dbm_block_t *const blk_b =
          dbm_shard_lookup(shard_b, blk_a->row, blk_a->col);
      const int row_size = matrix_a->row_sizes[blk_a->row];
      const int col_size = matrix_a->col_sizes[blk_a->col];
      cp_assert(NULL == blk_b || row_size == matrix_b->row_sizes[blk_b->row]);
      cp_assert(NULL == blk_b || col_size == matrix_b->col_sizes[blk_b->col]);
      const double *const data_a = &shard_a->data[blk_a->offset];
      const double *const data_b =
          (NULL == blk_b) ? NULL : &shard_b->data[blk_b->offset];
      const int block_size = row_size * col_size;
      for (int i = 0; i < block_size; ++i) {
        const double d = data_a[i] - (NULL == data_b ? 0.0 : data_b[i]);
        const double e = fabs(0 != data_a[i] ? (d / data_a[i]) : d);
        if (epsilon < e) {
          epsilon = e;
        }
      }
    }
    // Second pass: blocks present in B but absent from A (treat A as zero).
    for (int iblock = 0; iblock < shard_b->nblocks; ++iblock) {
      const dbm_block_t *const blk_b = &shard_b->blocks[iblock];
      if (NULL != dbm_shard_lookup(shard_a, blk_b->row, blk_b->col)) {
        continue;
      }
      const int row_size = matrix_b->row_sizes[blk_b->row];
      const int col_size = matrix_b->col_sizes[blk_b->col];
      const double *const data_b = &shard_b->data[blk_b->offset];
      const int block_size = row_size * col_size;
      for (int i = 0; i < block_size; ++i) {
        const double e = fabs(data_b[i]);
        if (epsilon < e) {
          epsilon = e;
        }
      }
    }
  }

  cp_mpi_max_double(&epsilon, 1, matrix_a->dist->comm);
  return epsilon;
}

/*******************************************************************************
 * \brief Returns the name of the matrix of the given matrix.
 * \author Ole Schuett
 ******************************************************************************/
const char *dbm_get_name(const dbm_matrix_t *matrix) { return matrix->name; }

/*******************************************************************************
 * \brief Returns the number of local Non-Zero Elements of the given matrix.
 * \author Ole Schuett
 ******************************************************************************/
int dbm_get_nze(const dbm_matrix_t *matrix) {
  int nze = 0;
  for (int ishard = 0; ishard < dbm_get_num_shards(matrix); ishard++) {
    nze += matrix->shards[ishard].data_size;
  }
  return nze;
}

/*******************************************************************************
 * \brief Returns the number of local blocks of the given matrix.
 * \author Ole Schuett
 ******************************************************************************/
int dbm_get_num_blocks(const dbm_matrix_t *matrix) {
  int nblocks = 0;
  for (int ishard = 0; ishard < dbm_get_num_shards(matrix); ishard++) {
    nblocks += matrix->shards[ishard].nblocks;
  }
  return nblocks;
}

/*******************************************************************************
 * \brief Returns the row block sizes of the given matrix.
 * \author Ole Schuett
 ******************************************************************************/
void dbm_get_row_sizes(const dbm_matrix_t *matrix, int *nrows,
                       const int **row_sizes) {
  *nrows = matrix->nrows;
  *row_sizes = matrix->row_sizes;
}

/*******************************************************************************
 * \brief Returns the column block sizes of the given matrix.
 * \author Ole Schuett
 ******************************************************************************/
void dbm_get_col_sizes(const dbm_matrix_t *matrix, int *ncols,
                       const int **col_sizes) {
  *ncols = matrix->ncols;
  *col_sizes = matrix->col_sizes;
}

/*******************************************************************************
 * \brief Returns the local row block sizes of the given matrix.
 * \author Ole Schuett
 ******************************************************************************/
void dbm_get_local_rows(const dbm_matrix_t *matrix, int *nlocal_rows,
                        const int **local_rows) {
  *nlocal_rows = matrix->dist->rows.nlocals;
  *local_rows = matrix->dist->rows.local_indicies;
}

/*******************************************************************************
 * \brief Returns the local column block sizes of the given matrix.
 * \author Ole Schuett
 ******************************************************************************/
void dbm_get_local_cols(const dbm_matrix_t *matrix, int *nlocal_cols,
                        const int **local_cols) {
  *nlocal_cols = matrix->dist->cols.nlocals;
  *local_cols = matrix->dist->cols.local_indicies;
}

/*******************************************************************************
 * \brief Returns the MPI rank on which the given block should be stored.
 * \author Ole Schuett
 ******************************************************************************/
int dbm_get_stored_coordinates(const dbm_matrix_t *matrix, const int row,
                               const int col) {
  return dbm_distribution_stored_coords(matrix->dist, row, col);
}

/*******************************************************************************
 * \brief Returns the distribution of the given matrix.
 * \author Ole Schuett
 ******************************************************************************/
const dbm_distribution_t *dbm_get_distribution(const dbm_matrix_t *matrix) {
  return matrix->dist;
}

// EOF
