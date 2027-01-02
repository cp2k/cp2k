/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2027 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: BSD-3-Clause                                     */
/*----------------------------------------------------------------------------*/
#include "grid_library.h"
#include "grid_common.h"
#include "grid_constants.h"

#include "../../mpiwrap/cp_mpi.h"
#include "../../offload/offload_runtime.h"

#include "../../base/cp_assert.h"
#include <omp.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define GRID_LIBRARY_PRINT(FN, MSG, OUTPUT_UNIT)                               \
  ((FN)(MSG, (int)strlen(MSG), OUTPUT_UNIT))

// counter dimensions
#define GRID_NBACKENDS 5
#define GRID_NKERNELS 4
#define GRID_MAX_LP 20

// number of slots for grid_library_get_cache
#define GRID_NCACHES 2

typedef struct {
  grid_sphere_cache sphere_cache;
  void *scratch; // thread local scratch, grown on demand
  size_t scratch_size;
  void *cache[GRID_NCACHES]; // thread local storage that persists
  long counters[GRID_NBACKENDS * GRID_NKERNELS * GRID_MAX_LP];
} grid_library_globals;

static grid_library_globals **per_thread_globals = NULL;
static bool library_initialized = false;
static int max_threads = 0;
static grid_library_config config = {
    .backend = GRID_BACKEND_AUTO, .validate = false, .dump = 0};

#if !defined(_OPENMP)
#error "OpenMP is required. Please add -fopenmp to your C compiler flags."
#endif

/*******************************************************************************
 * \brief Initializes the grid library.
 * \author Ole Schuett
 ******************************************************************************/
void grid_library_init(void) {
  if (library_initialized) {
    printf("Error: Grid library was already initialized.\n");
    abort();
  }

#if defined(__OFFLOAD) && !defined(__NO_OFFLOAD_GRID)
  // Reserve global GPU memory for storing the intermediate Cab matrix blocks.
  // CUDA does not allow to increase this limit after a kernel was launched.
  // Unfortunately, the required memory is hard to predict because we neither
  // know which tasks will be run nor how many thread blocks the available GPU
  // can execute in parallel... 64 MiB ought to be enough for anybody ;-)
  offloadEnsureMallocHeapSize(64 * 1024 * 1024);
#endif

  max_threads = omp_get_max_threads();
  per_thread_globals = malloc(max_threads * sizeof(grid_library_globals *));
  cp_assert(per_thread_globals != NULL);

// Using parallel regions to ensure memory is allocated near a thread's core.
#pragma omp parallel default(none) shared(per_thread_globals)                  \
    num_threads(max_threads)
  {
    const int ithread = omp_get_thread_num();
    per_thread_globals[ithread] = malloc(sizeof(grid_library_globals));
    cp_assert(per_thread_globals[ithread] != NULL);
    memset(per_thread_globals[ithread], 0, sizeof(grid_library_globals));
  }

  library_initialized = true;
}

/*******************************************************************************
 * \brief Finalizes the grid library.
 * \author Ole Schuett
 ******************************************************************************/
void grid_library_finalize(void) {
  if (!library_initialized) {
    printf("Error: Grid library is not initialized.\n");
    abort();
  }

  for (int i = 0; i < max_threads; i++) {
    grid_sphere_cache_free(&per_thread_globals[i]->sphere_cache);
    free(per_thread_globals[i]->scratch);
    for (int j = 0; j < GRID_NCACHES; j++) {
      free(per_thread_globals[i]->cache[j]);
    }
    free(per_thread_globals[i]);
  }
  free(per_thread_globals);
  per_thread_globals = NULL;
  library_initialized = false;
}

/*******************************************************************************
 * \brief Returns a pointer to the thread local sphere cache.
 * \author Ole Schuett
 ******************************************************************************/
grid_sphere_cache *grid_library_get_sphere_cache(void) {
  const int ithread = omp_get_thread_num();
  cp_assert(ithread < max_threads);
  return &per_thread_globals[ithread]->sphere_cache;
}

/*******************************************************************************
 * \brief Returns a pointer to a thread local scratch buffer with at least the
 *        given size. The buffer grows on demand and is reused across calls.
 ******************************************************************************/
void *grid_library_get_scratch(const size_t bytes) {
  const int ithread = omp_get_thread_num();
  cp_assert(ithread < max_threads);
  grid_library_globals *globals = per_thread_globals[ithread];
  if (globals->scratch_size < bytes) {
    free(globals->scratch);
    globals->scratch = malloc(bytes);
    cp_assert(globals->scratch != NULL);
    globals->scratch_size = bytes;
  }
  return globals->scratch;
}

/*******************************************************************************
 * \brief Returns thread local storage that persists between calls. It is filled
 *        with zeros on the first call and each slot has to be used with always
 *        the same size.
 ******************************************************************************/
void *grid_library_get_cache(const int slot, const size_t bytes) {
  const int ithread = omp_get_thread_num();
  cp_assert(ithread < max_threads);
  cp_assert(0 <= slot && slot < GRID_NCACHES);
  grid_library_globals *globals = per_thread_globals[ithread];
  if (globals->cache[slot] == NULL) {
    globals->cache[slot] = calloc(1, bytes);
    cp_assert(globals->cache[slot] != NULL);
  }
  return globals->cache[slot];
}

/*******************************************************************************
 * \brief Configures the grid library.
 * \author Ole Schuett
 ******************************************************************************/
void grid_library_set_config(const enum grid_backend backend,
                             const bool validate, const int dump) {
  config.backend = backend;
  config.validate = validate;
  config.dump = dump;
}

/*******************************************************************************
 * \brief Returns the library config.
 * \author Ole Schuett
 ******************************************************************************/
grid_library_config grid_library_get_config(void) { return config; }

/*******************************************************************************
 * \brief Adds given increment to counter specified by lp, backend, and kernel.
 * \author Ole Schuett
 ******************************************************************************/
void grid_library_counter_add(const int lp, const enum grid_backend backend,
                              const enum grid_library_kernel kernel,
                              const int increment) {
  cp_assert(lp >= 0);
  cp_assert(kernel < GRID_NKERNELS);
  const int back = backend - GRID_BACKEND_REF;
  cp_assert(back < GRID_NBACKENDS);
  const int idx = back * GRID_NKERNELS * GRID_MAX_LP + kernel * GRID_MAX_LP +
                  imin(lp, GRID_MAX_LP - 1);
  const int ithread = omp_get_thread_num();
  cp_assert(ithread < max_threads);
  per_thread_globals[ithread]->counters[idx] += increment;
}

/*******************************************************************************
 * \brief Comparator passed to qsort to compare two counters.
 * \author Ole Schuett
 ******************************************************************************/
static int compare_counters(const void *a, const void *b) {
  return *(long *)b - *(long *)a;
}

/*******************************************************************************
 * \brief Prints statistics gathered by the grid library.
 * \author Ole Schuett
 ******************************************************************************/
void grid_library_print_stats(const int fortran_comm,
                              void (*print_func)(const char *, int, int),
                              const int output_unit) {
  if (!library_initialized) {
    printf("Error: Grid library is not initialized.\n");
    abort();
  }

  const cp_mpi_comm_t comm = cp_mpi_comm_f2c(fortran_comm);
  // Sum all counters across threads and mpi ranks.
  const int ncounters = GRID_NBACKENDS * GRID_NKERNELS * GRID_MAX_LP;
  long counters[ncounters][2];
  memset(counters, 0, ncounters * 2 * sizeof(long));
  double total = 0.0;
  for (int i = 0; i < ncounters; i++) {
    counters[i][1] = i; // needed as inverse index after qsort
    for (int j = 0; j < max_threads; j++) {
      counters[i][0] += per_thread_globals[j]->counters[i];
    }
    cp_mpi_sum_long(&counters[i][0], 1, comm);
    total += counters[i][0];
  }

  // Sort counters.
  qsort(counters, ncounters, 2 * sizeof(long), &compare_counters);

  // Determine if anything needs to be printed.
  bool print = false;
  for (int i = 0; i < ncounters && !print; i++) {
    if (counters[i][0] != 0) {
      print = true;
    }
  }
  if (!print) {
    return; // nothing to be printed
  }

  // Print counters.
  GRID_LIBRARY_PRINT(print_func, "\n", output_unit);
  GRID_LIBRARY_PRINT(
      print_func,
      " ----------------------------------------------------------------"
      "---------------\n",
      output_unit);
  GRID_LIBRARY_PRINT(
      print_func,
      " -                                                               "
      "              -\n",
      output_unit);
  GRID_LIBRARY_PRINT(
      print_func,
      " -                                GRID STATISTICS                "
      "              -\n",
      output_unit);
  GRID_LIBRARY_PRINT(
      print_func,
      " -                                                               "
      "              -\n",
      output_unit);
  GRID_LIBRARY_PRINT(
      print_func,
      " ----------------------------------------------------------------"
      "---------------\n",
      output_unit);
  GRID_LIBRARY_PRINT(
      print_func,
      " LP    KERNEL             BACKEND                              "
      "COUNT     PERCENT\n",
      output_unit);

  const char *kernel_names[] = {"collocate ortho", "integrate ortho",
                                "collocate general", "integrate general"};
  const char *backend_names[] = {"REF", "CPU", "GPU"};

  for (int i = 0; i < ncounters; i++) {
    if (counters[i][0] == 0)
      continue; // skip empty counters
    const double percent = 100.0 * counters[i][0] / total;
    const int idx = counters[i][1];
    const int backend_stride = GRID_NKERNELS * GRID_MAX_LP;
    const int back = idx / backend_stride;
    const int kern = (idx % backend_stride) / GRID_MAX_LP;
    const int lp = (idx % backend_stride) % GRID_MAX_LP;
    char buffer[100];
    snprintf(buffer, sizeof(buffer), " %-5i %-17s  %-6s  %34li %10.2f%%\n", lp,
             kernel_names[kern], backend_names[back], counters[i][0], percent);
    GRID_LIBRARY_PRINT(print_func, buffer, output_unit);
  }

  GRID_LIBRARY_PRINT(
      print_func,
      " ----------------------------------------------------------------"
      "---------------\n",
      output_unit);
}

// EOF
