/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2027 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: BSD-3-Clause                                     */
/*----------------------------------------------------------------------------*/

#ifndef GRID_SPHERE_CACHE_H
#define GRID_SPHERE_CACHE_H

#include <math.h>

#if defined(__CUDACC__) || defined(__HIPCC__)
#define GRID_SPHERE_HOST_DEVICE __host__ __device__
#else
#define GRID_SPHERE_HOST_DEVICE
#endif

// Number of steps per grid spacing in which the cutoff radius is discretized.
#define GRID_SPHERE_STEPS 8

/*******************************************************************************
 * \brief Discretized cutoff radius of an orthorhombic task in steps of
 *        drmin / GRID_SPHERE_STEPS: the radius plus half the smallest grid
 *        spacing drmin, rounded up. The task contributes to the grid points
 *        within this radius of the grid cell that holds its center. The margin
 *        of 1/2 to 5/8 grid spacing replaces the former rounding up to whole
 *        spacings, a margin anywhere between zero and one spacing.
 ******************************************************************************/
GRID_SPHERE_HOST_DEVICE static inline int
grid_sphere_index(const double radius, const double drmin) {
  return (int)ceil((radius + 0.5 * drmin) * GRID_SPHERE_STEPS / drmin);
}

/*******************************************************************************
 * \brief Cutoff radius of the given discretization index.
 ******************************************************************************/
GRID_SPHERE_HOST_DEVICE static inline double
grid_sphere_radius(const int index, const double drmin) {
  return index * drmin / GRID_SPHERE_STEPS;
}

/*******************************************************************************
 * \brief Grid point i such that the center of the Gaussian lies between i and
 *        i + 1. The routines for orthorhombic cells build the cube around it.
 *        On a grid point, i is this point for dh > 0 and the point before for
 *        dh < 0. Cells with a vector along +x and along -x then use the same
 *        points in space. cube_center_index in realspace_grid_types.F has to
 *        give the same i.
 * \param center position of the Gaussian in units of dh
 * \param dh     signed grid spacing
 ******************************************************************************/
GRID_SPHERE_HOST_DEVICE static inline int grid_cube_center(const double center,
                                                           const double dh) {
  return (dh < 0.0) ? (int)ceil(center) - 1 : (int)floor(center);
}

/*******************************************************************************
 * \brief Struct holding the sphere cache for one grid as specified by dr[3].
 * \author Ole Schuett
 ******************************************************************************/
typedef struct {
  double dr[3];
  double drmin;
  double drmin_inv;
  int max_imr;
  int *offsets;
  int *storage;
} grid_sphere_cache_entry;

/*******************************************************************************
 * \brief Struct holding the entire sphere cache, ie. for all grids.
 * \author Ole Schuett
 ******************************************************************************/
typedef struct {
  int size;
  int prev_match;
  grid_sphere_cache_entry *entries;
} grid_sphere_cache;

/*******************************************************************************
 * \brief Lookup the sphere bounds from the cache and compute them when missing.
 * \param radius        Non-discretized radius.
 * \param dh            Incremental grid matrix.
 * \param dh_inv        Inverse incremental grid matrix.
 * \param sphere_bounds Returned pointer to sphere bounds.
 * \param discr_radius  Returned discretized radius.
 * \author Ole Schuett
 ******************************************************************************/
void grid_sphere_cache_lookup(const double radius, const double dh[3][3],
                              const double dh_inv[3][3], int **sphere_bounds,
                              double *discretized_radius);

/*******************************************************************************
 * \brief Free the memory of the sphere cache.
 * \author Ole Schuett
 ******************************************************************************/
void grid_sphere_cache_free(grid_sphere_cache *cache);

#endif

// EOF
