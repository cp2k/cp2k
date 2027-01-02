/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2027 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: BSD-3-Clause                                     */
/*----------------------------------------------------------------------------*/

#include "../../base/cp_assert.h"
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if defined(__AVX2__) && defined(__FMA__)
#include <immintrin.h>
#endif

#include "../common/grid_common.h"
#include "../common/grid_library.h"
#include "../common/grid_sphere_cache.h"
#include "grid_cpu_simd.h"

#define GRID_MAX_LP_OPTIMIZED 9

#if (GRID_DO_COLLOCATE)
#define GRID_CONST_WHEN_COLLOCATE const
#define GRID_CONST_WHEN_INTEGRATE
#else
#define GRID_CONST_WHEN_COLLOCATE
#define GRID_CONST_WHEN_INTEGRATE const
#endif

/*******************************************************************************
 * \brief Simple loop body for ortho_cx_to_grid using plain C.
 * \author Ole Schuett
 ******************************************************************************/
static inline void __attribute__((always_inline))
ortho_cx_to_grid_scalar(const int lp, const int cmax, const int i,
                        const double pol[3][lp + 1][2 * cmax + 1],
                        GRID_CONST_WHEN_COLLOCATE double *cx,
                        GRID_CONST_WHEN_INTEGRATE double *grid_0,
                        GRID_CONST_WHEN_INTEGRATE double *grid_1,
                        GRID_CONST_WHEN_INTEGRATE double *grid_2,
                        GRID_CONST_WHEN_INTEGRATE double *grid_3) {

#if (GRID_DO_COLLOCATE)
  // collocate
  double reg[4] = {0.0, 0.0, 0.0, 0.0};
#pragma omp simd reduction(+ : reg)
  for (int lxp = 0; lxp <= lp; lxp++) {
    const double p = pol[0][lxp][i + cmax];
    reg[0] += cx[lxp * 4 + 0] * p;
    reg[1] += cx[lxp * 4 + 1] * p;
    reg[2] += cx[lxp * 4 + 2] * p;
    reg[3] += cx[lxp * 4 + 3] * p;
  }
  *grid_0 += reg[0];
  *grid_1 += reg[1];
  *grid_2 += reg[2];
  *grid_3 += reg[3];

#else
  // integrate
  const double reg[4] = {*grid_0, *grid_1, *grid_2, *grid_3};
#pragma omp simd
  for (int lxp = 0; lxp <= lp; lxp++) {
    const double p = pol[0][lxp][i + cmax];
    cx[lxp * 4 + 0] += reg[0] * p;
    cx[lxp * 4 + 1] += reg[1] * p;
    cx[lxp * 4 + 2] += reg[2] * p;
    cx[lxp * 4 + 3] += reg[3] * p;
  }
#endif
}

/*******************************************************************************
 * \brief Optimized loop body for ortho_cx_to_grid using AVX2 Intel Intrinsics.
 *        This routine always processes four consecutive grid elements at once.
 * \author Ole Schuett
 ******************************************************************************/
#if defined(__AVX2__) && defined(__FMA__)
static inline void __attribute__((always_inline))
ortho_cx_to_grid_avx2(const int lp, const int cmax, const int i,
                      const double pol[3][lp + 1][2 * cmax + 1],
                      GRID_CONST_WHEN_COLLOCATE double *cx,
                      GRID_CONST_WHEN_INTEGRATE double *grid_0,
                      GRID_CONST_WHEN_INTEGRATE double *grid_1,
                      GRID_CONST_WHEN_INTEGRATE double *grid_2,
                      GRID_CONST_WHEN_INTEGRATE double *grid_3) {

  const int icmax = i + cmax;

#if (GRID_DO_COLLOCATE)
  // collocate
  // First iteration for lxp == 0 does not need add instructions.
  __m256d p_vec = _mm256_loadu_pd(&pol[0][0][icmax]);
  __m256d r_vec_0 = _mm256_mul_pd(p_vec, _mm256_set1_pd(cx[0]));
  __m256d r_vec_1 = _mm256_mul_pd(p_vec, _mm256_set1_pd(cx[1]));
  __m256d r_vec_2 = _mm256_mul_pd(p_vec, _mm256_set1_pd(cx[2]));
  __m256d r_vec_3 = _mm256_mul_pd(p_vec, _mm256_set1_pd(cx[3]));

  // Remaining iterations for lxp > 0 use fused multiply adds.
  GRID_PRAGMA_UNROLL_UP_TO(GRID_MAX_LP_OPTIMIZED)
  for (int lxp = 1; lxp <= lp; lxp++) {
    const double *cx_base = &cx[lxp * 4];
    p_vec = _mm256_loadu_pd(&pol[0][lxp][icmax]);
    r_vec_0 = _mm256_fmadd_pd(p_vec, _mm256_set1_pd(cx_base[0]), r_vec_0);
    r_vec_1 = _mm256_fmadd_pd(p_vec, _mm256_set1_pd(cx_base[1]), r_vec_1);
    r_vec_2 = _mm256_fmadd_pd(p_vec, _mm256_set1_pd(cx_base[2]), r_vec_2);
    r_vec_3 = _mm256_fmadd_pd(p_vec, _mm256_set1_pd(cx_base[3]), r_vec_3);
  }

  // Add vectors to grid one at a time, because they can aliase when cube wraps.
  _mm256_storeu_pd(grid_0, _mm256_add_pd(_mm256_loadu_pd(grid_0), r_vec_0));
  _mm256_storeu_pd(grid_1, _mm256_add_pd(_mm256_loadu_pd(grid_1), r_vec_1));
  _mm256_storeu_pd(grid_2, _mm256_add_pd(_mm256_loadu_pd(grid_2), r_vec_2));
  _mm256_storeu_pd(grid_3, _mm256_add_pd(_mm256_loadu_pd(grid_3), r_vec_3));

#else
  // integrate
  __m256d grid_vec_0 = _mm256_loadu_pd(grid_0);
  __m256d grid_vec_1 = _mm256_loadu_pd(grid_1);
  __m256d grid_vec_2 = _mm256_loadu_pd(grid_2);
  __m256d grid_vec_3 = _mm256_loadu_pd(grid_3);

  GRID_PRAGMA_UNROLL_UP_TO(GRID_MAX_LP_OPTIMIZED + 1)
  for (int lxp = 0; lxp <= lp; lxp++) {
    __m256d p_vec = _mm256_loadu_pd(&pol[0][lxp][icmax]);

    // Do 4 dot products at once. https://stackoverflow.com/a/10454420
    __m256d xy0 = _mm256_mul_pd(p_vec, grid_vec_0);
    __m256d xy1 = _mm256_mul_pd(p_vec, grid_vec_1);
    __m256d xy2 = _mm256_mul_pd(p_vec, grid_vec_2);
    __m256d xy3 = _mm256_mul_pd(p_vec, grid_vec_3);

    // low to high: xy00+xy01 xy10+xy11 xy02+xy03 xy12+xy13
    __m256d temp01 = _mm256_hadd_pd(xy0, xy1);

    // low to high: xy20+xy21 xy30+xy31 xy22+xy23 xy32+xy33
    __m256d temp23 = _mm256_hadd_pd(xy2, xy3);

    // low to high: xy02+xy03 xy12+xy13 xy20+xy21 xy30+xy31
    __m256d swapped = _mm256_permute2f128_pd(temp01, temp23, 0x21);

    // low to high: xy00+xy01 xy10+xy11 xy22+xy23 xy32+xy33
    __m256d blended = _mm256_blend_pd(temp01, temp23, 0b1100);

    __m256d r_vec = _mm256_add_pd(swapped, blended);

    // cx += r_vec
    double *cx_base = &cx[lxp * 4];
    _mm256_storeu_pd(cx_base, _mm256_add_pd(r_vec, _mm256_loadu_pd(cx_base)));
  }
#endif
}
#endif // __AVX2__ && __FMA__

/*******************************************************************************
 * \brief Collocates coefficients C_x onto the grid for orthorhombic case.
 * \author Ole Schuett
 ******************************************************************************/
static inline void __attribute__((always_inline))
ortho_cx_to_grid(const int lp, const int kg1, const int kg2, const int jg1,
                 const int jg2, const int cmax,
                 const double pol[3][lp + 1][2 * cmax + 1],
                 const int map[3][2 * cmax + 1],
                 const int sections[3][2 * cmax + 1], const int npts_local[3],
                 int **sphere_bounds_iter, GRID_CONST_WHEN_COLLOCATE double *cx,
                 GRID_CONST_WHEN_INTEGRATE double *grid) {

  // Lower and upper sphere bounds relative to center, ie. in cube coordinates.
  const int lb = *((*sphere_bounds_iter)++);
  const int ub = 1 - lb;

  // AVX instructions can only load/store from evenly spaced memory locations.
  // Since the sphere bounds can wrap around due to the grid's periodicity,
  // the inner loop runs over sections with homogeneous cube to grid mapping.
  for (int istart = lb; istart <= ub; istart++) {
    const int istop = imin(ub, istart + sections[0][istart + cmax]);
    const int cube2grid = map[0][istart + cmax] - istart;

    const int stride = npts_local[1] * npts_local[0];
    const int grid_index_0 = kg1 * stride + jg1 * npts_local[0];
    const int grid_index_1 = kg2 * stride + jg1 * npts_local[0];
    const int grid_index_2 = kg1 * stride + jg2 * npts_local[0];
    const int grid_index_3 = kg2 * stride + jg2 * npts_local[0];
    GRID_CONST_WHEN_INTEGRATE double *grid_base_0 = &grid[grid_index_0];
    GRID_CONST_WHEN_INTEGRATE double *grid_base_1 = &grid[grid_index_1];
    GRID_CONST_WHEN_INTEGRATE double *grid_base_2 = &grid[grid_index_2];
    GRID_CONST_WHEN_INTEGRATE double *grid_base_3 = &grid[grid_index_3];

    // Use AVX2 to process grid points in chunks of four, ie. 256 bit vectors.
#if defined(__AVX2__) && defined(__FMA__)
    const int istop_vec = istart + 4 * ((istop - istart + 1) / 4) - 1;
    for (int i = istart; i <= istop_vec; i += 4) {
      const int ig = i + cube2grid;
      ortho_cx_to_grid_avx2(lp, cmax, i, pol, cx, &grid_base_0[ig],
                            &grid_base_1[ig], &grid_base_2[ig],
                            &grid_base_3[ig]);
    }
    istart = istop_vec + 1;
#endif

    // Process up to 3 remaining points - or everything if AVX2 isn't available.
    for (int i = istart; i <= istop; i++) {
      const int ig = i + cube2grid;
      ortho_cx_to_grid_scalar(lp, cmax, i, pol, cx, &grid_base_0[ig],
                              &grid_base_1[ig], &grid_base_2[ig],
                              &grid_base_3[ig]);
    }
    istart = istop;
  }
}

/*******************************************************************************
 * \brief Transforms coefficients C_xy into C_x by fixing grid index j.
 * \author Ole Schuett
 ******************************************************************************/
static inline void __attribute__((always_inline))
ortho_cxy_to_cx(const int lp, const int j1, const int j2, const int cmax,
                const double pol[3][lp + 1][2 * cmax + 1],
                GRID_CONST_WHEN_COLLOCATE double *cxy,
                GRID_CONST_WHEN_INTEGRATE double *cx) {

  for (int lyp = 0; lyp <= lp; lyp++) {
    for (int lxp = 0; lxp <= lp - lyp; lxp++) {
      const double p1 = pol[1][lyp][j1 + cmax];
      const double p2 = pol[1][lyp][j2 + cmax];
      const int cxy_index = lyp * (lp + 1) * 2 + lxp * 2; // [lyp, lxp, 0]

#if (GRID_DO_COLLOCATE)
      // collocate
      cx[lxp * 4 + 0] += cxy[cxy_index + 0] * p1;
      cx[lxp * 4 + 1] += cxy[cxy_index + 1] * p1;
      cx[lxp * 4 + 2] += cxy[cxy_index + 0] * p2;
      cx[lxp * 4 + 3] += cxy[cxy_index + 1] * p2;
#else
      // integrate
      cxy[cxy_index + 0] += cx[lxp * 4 + 0] * p1;
      cxy[cxy_index + 1] += cx[lxp * 4 + 1] * p1;
      cxy[cxy_index + 0] += cx[lxp * 4 + 2] * p2;
      cxy[cxy_index + 1] += cx[lxp * 4 + 3] * p2;
#endif
    }
  }
}

/*******************************************************************************
 * \brief Loop body of ortho_cxy_to_grid to be inlined for low values of lp.
 * \author Ole Schuett
 ******************************************************************************/
static inline void __attribute__((always_inline)) ortho_cxy_to_grid_low(
    const int lp, const int j1, const int j2, const int kg1, const int kg2,
    const int jg1, const int jg2, const int cmax,
    const double pol[3][lp + 1][2 * cmax + 1], const int map[3][2 * cmax + 1],
    const int sections[3][2 * cmax + 1], const int npts_local[3],
    int **sphere_bounds_iter, double *cx, GRID_CONST_WHEN_COLLOCATE double *cxy,
    GRID_CONST_WHEN_INTEGRATE double *grid) {

#if (GRID_DO_COLLOCATE)
  // collocate
  ortho_cxy_to_cx(lp, j1, j2, cmax, pol, cxy, cx);
  ortho_cx_to_grid(lp, kg1, kg2, jg1, jg2, cmax, pol, map, sections, npts_local,
                   sphere_bounds_iter, cx, grid);
#else
  // integrate
  ortho_cx_to_grid(lp, kg1, kg2, jg1, jg2, cmax, pol, map, sections, npts_local,
                   sphere_bounds_iter, cx, grid);
  ortho_cxy_to_cx(lp, j1, j2, cmax, pol, cxy, cx);
#endif
}

/*******************************************************************************
 * \brief Collocates coefficients C_xy onto the grid for orthorhombic case.
 * \author Ole Schuett
 ******************************************************************************/
static inline void __attribute__((always_inline)) ortho_cxy_to_grid(
    const int lp, const int kg1, const int kg2, const int cmax,
    const double pol[3][lp + 1][2 * cmax + 1], const int map[3][2 * cmax + 1],
    const int sections[3][2 * cmax + 1], const int npts_local[3],
    int **sphere_bounds_iter, GRID_CONST_WHEN_COLLOCATE double *cxy,
    GRID_CONST_WHEN_INTEGRATE double *grid) {

  // The cube contains an even number of grid points in each direction and
  // collocation is always performed on a pair of two opposing grid points.
  // Hence, the points with index 0 and 1 are both assigned distance zero via
  // the formular distance=(2*index-1)/2.

  const int jstart = *((*sphere_bounds_iter)++);
  const size_t cx_size = (lp + 1) * 4;
  double cx[cx_size];
  for (int j1 = jstart; j1 <= 0; j1++) {
    const int j2 = 1 - j1;
    const int jg1 = map[1][j1 + cmax];
    const int jg2 = map[1][j2 + cmax];

    memset(cx, 0, cx_size * sizeof(double));

    ortho_cxy_to_grid_low(lp, j1, j2, kg1, kg2, jg1, jg2, cmax, pol, map,
                          sections, npts_local, sphere_bounds_iter, cx, cxy,
                          grid);
  }
}

/*******************************************************************************
 * \brief Transforms coefficients C_xyz into C_xz by fixing grid index k.
 * \author Ole Schuett
 ******************************************************************************/
static inline void ortho_cxyz_to_cxy(const int lp, const int k1, const int k2,
                                     const int cmax,
                                     const double pol[3][lp + 1][2 * cmax + 1],
                                     GRID_CONST_WHEN_COLLOCATE double *cxyz,
                                     GRID_CONST_WHEN_INTEGRATE double *cxy) {

  for (int lzp = 0; lzp <= lp; lzp++) {
    for (int lyp = 0; lyp <= lp - lzp; lyp++) {
      for (int lxp = 0; lxp <= lp - lzp - lyp; lxp++) {
        const double p1 = pol[2][lzp][k1 + cmax];
        const double p2 = pol[2][lzp][k2 + cmax];
        const int cxyz_index =
            lzp * (lp + 1) * (lp + 1) + lyp * (lp + 1) + lxp; // [lzp, lyp, lxp]
        const int cxy_index = lyp * (lp + 1) * 2 + lxp * 2;   // [lyp, lxp, 0]

#if (GRID_DO_COLLOCATE)
        // collocate
        cxy[cxy_index + 0] += cxyz[cxyz_index] * p1;
        cxy[cxy_index + 1] += cxyz[cxyz_index] * p2;
#else
        // integrate
        cxyz[cxyz_index] += cxy[cxy_index + 0] * p1;
        cxyz[cxyz_index] += cxy[cxy_index + 1] * p2;
#endif
      }
    }
  }
}

/*******************************************************************************
 * \brief Collocates coefficients C_xyz onto the grid for orthorhombic case.
 * \author Ole Schuett
 ******************************************************************************/
static inline void
ortho_cxyz_to_grid(const int lp, const double zetp, const double dh[3][3],
                   const double dh_inv[3][3], const double rp[3],
                   const int npts_global[3], const int npts_local[3],
                   const int shift_local[3], const double radius,
                   GRID_CONST_WHEN_COLLOCATE double *cxyz,
                   GRID_CONST_WHEN_INTEGRATE double *grid) {

  // *** position of the gaussian product
  //
  // this is the actual definition of the position on the grid
  // i.e. a point rp(:) gets here grid coordinates
  // MODULO(rp(:)/dr(:),npts_global(:))+1
  // hence (0.0,0.0,0.0) in real space is rsgrid%lb on the rsgrid in Fortran
  // and (1,1,1) on grid here in C.

  // cubecenter(:) = MATMUL(dh_inv, rp), rounded as in grid_cube_center
  int cubecenter[3];
  for (int i = 0; i < 3; i++) {
    double dh_inv_rp = 0.0;
    for (int j = 0; j < 3; j++) {
      dh_inv_rp += dh_inv[j][i] * rp[j];
    }
    cubecenter[i] = grid_cube_center(dh_inv_rp, dh[i][i]);
  }

  double roffset[3];
  for (int i = 0; i < 3; i++) {
    roffset[i] = rp[i] - ((double)cubecenter[i]) * dh[i][i];
  }

  // Lookup loop bounds for spherical cutoff.
  int *sphere_bounds;
  double disr_radius;
  grid_sphere_cache_lookup(radius, dh, dh_inv, &sphere_bounds, &disr_radius);
  int **sphere_bounds_iter = &sphere_bounds;

  // Cube bounds.
  int lb_cube[3], ub_cube[3];
  for (int i = 0; i < 3; i++) {
    lb_cube[i] = (int)ceil(-1e-8 - disr_radius * fabs(dh_inv[i][i]));
    ub_cube[i] = 1 - lb_cube[i];
    // If grid is not period check that cube fits without wrapping.
    if (npts_global[i] != npts_local[i]) {
      const int offset =
          modulo(cubecenter[i] + lb_cube[i] - shift_local[i], npts_global[i]) -
          lb_cube[i];
      cp_assert(offset + ub_cube[i] < npts_local[i]);
      cp_assert(offset + lb_cube[i] >= 0);
    }
  }

  // cmax = MAXVAL(ub_cube)
  const int cmax = imax(imax(ub_cube[0], ub_cube[1]), ub_cube[2]);

  // Precompute (x-xp)**lp*exp(..) for each direction.
  double pol_mutable[3][lp + 1][2 * cmax + 1];
  for (int idir = 0; idir < 3; idir++) {
    const double dr = dh[idir][idir];
    const double ro = roffset[idir];
    //  Reuse the result from the previous gridpoint to avoid to many exps:
    //  exp( -a*(x+d)**2) = exp(-a*x**2)*exp(-2*a*x*d)*exp(-a*d**2)
    //  exp(-2*a*(x+d)*d) = exp(-2*a*x*d)*exp(-2*a*d**2)
    const double t_exp_1 = exp(-zetp * pow(dr, 2));
    const double t_exp_2 = pow(t_exp_1, 2);
    double t_exp_min_1 = exp(-zetp * pow(+dr - ro, 2));
    double t_exp_min_2 = exp(-2 * zetp * (+dr - ro) * (-dr));
    for (int ig = 0; ig >= lb_cube[idir]; ig--) {
      const double rpg = ig * dr - ro;
      t_exp_min_1 *= t_exp_min_2 * t_exp_1;
      t_exp_min_2 *= t_exp_2;
      double pg = t_exp_min_1;
      for (int icoef = 0; icoef <= lp; icoef++) {
        pol_mutable[idir][icoef][ig + cmax] = pg; // exp(-zetp*rpg**2)
        pg *= rpg;
      }
    }
    double t_exp_plus_1 = exp(-zetp * pow(-ro, 2));
    double t_exp_plus_2 = exp(-2 * zetp * (-ro) * (+dr));
    for (int ig = 0; ig >= lb_cube[idir]; ig--) {
      const double rpg = (1 - ig) * dr - ro;
      t_exp_plus_1 *= t_exp_plus_2 * t_exp_1;
      t_exp_plus_2 *= t_exp_2;
      double pg = t_exp_plus_1;
      for (int icoef = 0; icoef <= lp; icoef++) {
        pol_mutable[idir][icoef][1 - ig + cmax] = pg; // exp(-zetp*rpg**2)
        pg *= rpg;
      }
    }
  }
  const double (*pol)[lp + 1][2 * cmax + 1] =
      (const double (*)[lp + 1][2 * cmax + 1]) pol_mutable;

  // Precompute mapping from cube to grid indices for each direction
  int map_mutable[3][2 * cmax + 1];
  for (int i = 0; i < 3; i++) {
    for (int k = -cmax; k <= +cmax; k++) {
      map_mutable[i][k + cmax] =
          modulo(cubecenter[i] + k - shift_local[i], npts_global[i]);
    }
  }
  const int (*map)[2 * cmax + 1] = (const int (*)[2 * cmax + 1]) map_mutable;

  // Precompute length of sections with homogeneous cube to grid mapping.
  int sections_mutable[3][2 * cmax + 1];
  for (int i = 0; i < 3; i++) {
    for (int kg = 2 * cmax; kg >= 0; kg--) {
      if (kg == 2 * cmax || map[i][kg] != map[i][kg + 1] - 1) {
        sections_mutable[i][kg] = 0;
      } else {
        sections_mutable[i][kg] = sections_mutable[i][kg + 1] + 1;
      }
    }
  }
  const int (*sections)[2 * cmax + 1] =
      (const int (*)[2 * cmax + 1]) sections_mutable;

  // Loop over k dimension of the cube.
  const int kstart = *((*sphere_bounds_iter)++);
  const size_t cxy_size = (lp + 1) * (lp + 1) * 2;
  double cxy[cxy_size];
  for (int k1 = kstart; k1 <= 0; k1++) {
    const int k2 = 1 - k1;
    const int kg1 = map[2][k1 + cmax];
    const int kg2 = map[2][k2 + cmax];

    memset(cxy, 0, cxy_size * sizeof(double));

#if (GRID_DO_COLLOCATE)
    // collocate
    ortho_cxyz_to_cxy(lp, k1, k2, cmax, pol, cxyz, cxy);
#endif

    // Specialize the entire row loop once per pair of planes.
    if (lp <= GRID_MAX_LP_OPTIMIZED) {
      GRID_PRAGMA_UNROLL(GRID_MAX_LP_OPTIMIZED + 1)
      for (int ilp = 0; ilp <= GRID_MAX_LP_OPTIMIZED; ilp++) {
        if (lp == ilp) {
          ortho_cxy_to_grid(ilp, kg1, kg2, cmax, pol, map, sections, npts_local,
                            sphere_bounds_iter, cxy, grid);
        }
      }
    } else {
      ortho_cxy_to_grid(lp, kg1, kg2, cmax, pol, map, sections, npts_local,
                        sphere_bounds_iter, cxy, grid);
    }

#if (!GRID_DO_COLLOCATE)
    // integrate
    ortho_cxyz_to_cxy(lp, k1, k2, cmax, pol, cxyz, cxy);
#endif
  }
}

/*******************************************************************************
 * \brief Collocates coefficients C_i onto the grid for general case.
 * \author Ole Schuett
 ******************************************************************************/
static inline void __attribute__((always_inline)) general_ci_to_grid(
    const int lp, const int jg, const int kg, const int ismin, const int ismax,
    const int npts_local[3], const int index_min[3], const int index_max[3],
    const int map_i[], const int sections_i[], const double gp[3], const int k,
    const int j, const int num_squarings, const double exp_ij[],
    const double exp_jk[], const double exp_ik[],
    GRID_CONST_WHEN_COLLOCATE double *ci,
    GRID_CONST_WHEN_INTEGRATE double *grid) {

  const int base = kg * npts_local[1] * npts_local[0] + jg * npts_local[0];
  const int stride_i = index_max[0] - index_min[0] + 1;
  const int stride_j = index_max[1] - index_min[1] + 1;
  const int idx_jk = (k - index_min[2]) * stride_j + j - index_min[1];

#if defined(__AVX2__) && defined(__FMA__)
  const __m256d v_gp0 = _mm256_set1_pd(gp[0]);
  const __m256d v_four = _mm256_set1_pd(4.0);
  const __m256d v_ejk = _mm256_set1_pd(exp_jk[idx_jk]);
  __m256d v_ci[lp + 1];
  GRID_PRAGMA_UNROLL_UP_TO(GRID_MAX_LP_OPTIMIZED)
  for (int il = 0; il <= lp; il++) {
#if (GRID_DO_COLLOCATE)
    v_ci[il] = _mm256_set1_pd(ci[il]);
#else
    v_ci[il] = _mm256_setzero_pd();
#endif
  }
#endif

  // AVX instructions can only load/store from evenly spaced memory locations.
  // Since the cube can wrap around due to the grid's periodicity,
  // the inner loop runs over sections with homogeneous cube to grid mapping.
  for (int istart = ismin; istart <= ismax; istart++) {
    const int istop = imin(ismax, istart + sections_i[istart - index_min[0]]);
    if (map_i[istart - index_min[0]] < 0) {
      istart = istop; // skip over out-of-bounds indices
      continue;
    }

    const int cube2grid = map_i[istart - index_min[0]] - istart;

#if defined(__AVX2__) && defined(__FMA__)
    const int istart_tail = istart + ((istop - istart + 1) / 4) * 4;
    __m256d v_i = _mm256_set_pd(istart + 3, istart + 2, istart + 1, istart);
    for (int i = istart; i < istart_tail; i += 4) {
      const int idx_ij = (j - index_min[1]) * stride_i + i - index_min[0];
      const int idx_ik = (k - index_min[2]) * stride_i + i - index_min[0];

      const __m256d v_di = _mm256_sub_pd(v_i, v_gp0);
      v_i = _mm256_add_pd(v_i, v_four);
      const __m256d v_eij = _mm256_loadu_pd(&exp_ij[idx_ij]);
      const __m256d v_eik = _mm256_loadu_pd(&exp_ik[idx_ik]);
      __m256d v_dip = _mm256_mul_pd(_mm256_mul_pd(v_eij, v_ejk), v_eik);
      for (int n = 0; n < num_squarings; n++) {
        v_dip = _mm256_mul_pd(v_dip, v_dip);
      }

      const int grid_index = base + i + cube2grid;
#if (GRID_DO_COLLOCATE)
      __m256d v_reg = _mm256_mul_pd(v_ci[0], v_dip);
      GRID_PRAGMA_UNROLL_UP_TO(GRID_MAX_LP_OPTIMIZED)
      for (int il = 1; il <= lp; il++) {
        v_dip = _mm256_mul_pd(v_dip, v_di);
        v_reg = _mm256_fmadd_pd(v_ci[il], v_dip, v_reg);
      }
      __m256d v_grid = _mm256_loadu_pd(&grid[grid_index]);
      _mm256_storeu_pd(&grid[grid_index], _mm256_add_pd(v_grid, v_reg));
#else
      const __m256d v_reg = _mm256_loadu_pd(&grid[grid_index]);
      v_ci[0] = _mm256_fmadd_pd(v_reg, v_dip, v_ci[0]);
      GRID_PRAGMA_UNROLL_UP_TO(GRID_MAX_LP_OPTIMIZED)
      for (int il = 1; il <= lp; il++) {
        v_dip = _mm256_mul_pd(v_dip, v_di);
        v_ci[il] = _mm256_fmadd_pd(v_reg, v_dip, v_ci[il]);
      }
#endif
    }
#else
    const int istart_tail = istart;
#endif

    for (int i = istart_tail; i <= istop; i++) {
      const int ig = i + cube2grid;
      const double di = i - gp[0];

      const int idx_ij = (j - index_min[1]) * stride_i + i - index_min[0];
      const int idx_ik = (k - index_min[2]) * stride_i + i - index_min[0];

      // Mathieu's trick: Calculate 3D Gaussian from three precomputed 2D tables
      //
      // r   =  (i-gp[0])*dh[0,:] + (j-gp[1])*dh[1,:] + (k-gp[2])*dh[2,:]
      //     =  a                 + b                 + c
      //
      // r**2  =  (a + b + c)**2  =  a**2 + b**2 + c**2 + 2ab + 2bc + 2ca
      //
      // exp(-r**2)  =  exp(-0.5*a**2 - 2ab - 0.5*b**2)
      //              * exp(-0.5*b**2 - 2bc - 0.5*c**2)
      //              * exp(-0.5*a**2 - 2ac - 0.5*c**2)
      //
      // The tables hold exp(-zetp*r**2 / 2**num_squarings).
      double gaussian = exp_ij[idx_ij] * exp_jk[idx_jk] * exp_ik[idx_ik];
      for (int n = 0; n < num_squarings; n++) {
        gaussian *= gaussian;
      }

      const int grid_index = base + ig; // [kg, jg, ig]
      double dip = gaussian;

#if (GRID_DO_COLLOCATE)
      // collocate
      double reg = 0.0;
      for (int il = 0; il <= lp; il++) {
        reg += ci[il] * dip;
        dip *= di;
      }
      grid[grid_index] += reg;
#else
      // integrate
      const double reg = grid[grid_index];
      for (int il = 0; il <= lp; il++) {
        ci[il] += reg * dip;
        dip *= di;
      }
#endif
    }
    istart = istop;
  }

#if defined(__AVX2__) && defined(__FMA__) && (!GRID_DO_COLLOCATE)
  GRID_PRAGMA_UNROLL_UP_TO(GRID_MAX_LP_OPTIMIZED)
  for (int il = 0; il <= lp; il++) {
    __m128d v_low = _mm256_castpd256_pd128(v_ci[il]);
    __m128d v_high = _mm256_extractf128_pd(v_ci[il], 1);
    __m128d v_sum2 = _mm_add_pd(v_low, v_high);
    __m128d v_shuf = _mm_unpackhi_pd(v_sum2, v_sum2);
    ci[il] += _mm_cvtsd_f64(_mm_add_sd(v_sum2, v_shuf));
  }
#endif
}

/*******************************************************************************
 * \brief Transforms coefficients C_ij into C_i by fixing grid index j.
 * \author Ole Schuett
 ******************************************************************************/
static inline void __attribute__((always_inline))
general_cij_to_ci(const int lp, const double dj,
                  GRID_CONST_WHEN_COLLOCATE double *cij,
                  GRID_CONST_WHEN_INTEGRATE double *ci) {
  double djp = 1.0;
  for (int jl = 0; jl <= lp; jl++) {
    for (int il = 0; il <= lp - jl; il++) {
      const int cij_index = jl * (lp + 1) + il; // [jl, il]
#if (GRID_DO_COLLOCATE)
      ci[il] += cij[cij_index] * djp; // collocate
#else
      cij[cij_index] += ci[il] * djp; // integrate
#endif
    }
    djp *= dj;
  }
}

/*******************************************************************************
 * \brief Loop body of general_cij_to_grid to be inlined for low values of lp.
 * \author Ole Schuett
 ******************************************************************************/
static inline void __attribute__((always_inline)) general_cij_to_grid_low(
    const int lp, const int jg, const int kg, const int ismin, const int ismax,
    const int npts_local[3], const int index_min[3], const int index_max[3],
    const int map_i[], const int sections_i[], const double gp[3], const int k,
    const int j, const int num_squarings, const double exp_ij[],
    const double exp_jk[], const double exp_ik[], const double dj, double *ci,
    GRID_CONST_WHEN_COLLOCATE double *cij,
    GRID_CONST_WHEN_INTEGRATE double *grid) {

#if (GRID_DO_COLLOCATE)
  // collocate
  general_cij_to_ci(lp, dj, cij, ci);
  general_ci_to_grid(lp, jg, kg, ismin, ismax, npts_local, index_min, index_max,
                     map_i, sections_i, gp, k, j, num_squarings, exp_ij, exp_jk,
                     exp_ik, ci, grid);
#else
  // integrate
  general_ci_to_grid(lp, jg, kg, ismin, ismax, npts_local, index_min, index_max,
                     map_i, sections_i, gp, k, j, num_squarings, exp_ij, exp_jk,
                     exp_ik, ci, grid);
  general_cij_to_ci(lp, dj, cij, ci);
#endif
}

/*******************************************************************************
 * \brief Collocates coefficients C_ij onto the grid for j in [jsmin, jsmax].
 * \author Ole Schuett
 ******************************************************************************/
static inline void __attribute__((always_inline)) general_cij_to_grid(
    const int lp, const int k, const int kg, const int jsmin, const int jsmax,
    const int npts_local[3], const int index_min[3], const int index_max[3],
    const int map_i[], const int map_j[], const int sections_i[],
    const int sections_j[], const double dh[3][3], const double gp[3],
    const double radius, const int num_squarings, const double exp_ij[],
    const double exp_jk[], const double exp_ik[],
    GRID_CONST_WHEN_COLLOCATE double *cij,
    GRID_CONST_WHEN_INTEGRATE double *grid) {

  const double a =
      dh[0][0] * dh[0][0] + dh[0][1] * dh[0][1] + dh[0][2] * dh[0][2];
  const double inv_2a = 1.0 / (2.0 * a);
  const double radius2 = radius * radius;
  const double gp0_dh0[3] = {(0 - gp[0]) * dh[0][0], (0 - gp[0]) * dh[0][1],
                             (0 - gp[0]) * dh[0][2]};
  const double dk_dh2[3] = {(k - gp[2]) * dh[2][0], (k - gp[2]) * dh[2][1],
                            (k - gp[2]) * dh[2][2]};

  for (int j = jsmin; j <= jsmax; j++) {
    const int jg = map_j[j - index_min[1]];
    if (jg < 0) {
      j += sections_j[j - index_min[1]]; // skip over out-of-bounds indices
      continue;
    }

    //--------------------------------------------------------------------
    // Find bounds for the inner loop based on a quadratic equation in i.
    //
    // The real-space vector from the center of the gaussian to the
    // grid point i,j,k is given by:
    //   r = (i-gp[0])*dh[0,:] + (j-gp[1])*dh[1,:] + (k-gp[2])*dh[2,:]
    //
    // Separating the term that depends on i:
    //   r = i*dh[0,:] - gp[0]*dh[0,:] + (j-gp[1])*dh[1,:] + (k-gp[2])*dh[2,:]
    //     = i*dh[0,:] + v
    //
    // The squared distance works out to:
    //   r**2 = dh[0,:]**2 * i**2  +  2 * v * dh[0,:] * i  +  v**2
    //        = a * i**2           +  b * i                +  c
    //
    // Solving r**2==radius**2 for i yields:
    //    d =  b**2  -  4 * a * (c - radius**2)
    //    i = (-b \pm sqrt(d)) / (2*a)
    //
    const double dj = j - gp[1];
    double b = 0.0, c = 0.0;
    for (int i = 0; i < 3; i++) {
      const double v = (gp0_dh0[i] + dj * dh[1][i]) + dk_dh2[i];
      b += 2.0 * v * dh[0][i];
      c += v * v;
    }
    const double d = b * b - 4.0 * a * (c - radius2);

    if (0.0 < d) {
      const double sqrt_d = sqrt(d);
      const int ismin = (int)ceil((-b - sqrt_d) * inv_2a);
      const int ismax = (int)floor((-b + sqrt_d) * inv_2a);
      if (ismin > ismax)
        continue;

      double ci[lp + 1];
      memset(ci, 0, sizeof(ci));

      // Separate branches for low values of lp are generated in
      // general_cijk_to_grid.
      general_cij_to_grid_low(lp, jg, kg, ismin, ismax, npts_local, index_min,
                              index_max, map_i, sections_i, gp, k, j,
                              num_squarings, exp_ij, exp_jk, exp_ik, dj, ci,
                              cij, grid);
    }
  }
}

/*******************************************************************************
 * \brief Transforms coefficients C_ijk into C_ij by fixing grid index k.
 * \author Ole Schuett
 ******************************************************************************/
static inline void general_cijk_to_cij(const int lp, const double dk,
                                       GRID_CONST_WHEN_COLLOCATE double *cijk,
                                       GRID_CONST_WHEN_INTEGRATE double *cij) {
  double dkp = 1.0;
  for (int kl = 0; kl <= lp; kl++) {
    for (int jl = 0; jl <= lp - kl; jl++) {
      for (int il = 0; il <= lp - kl - jl; il++) {
        const int cij_index = jl * (lp + 1) + il; // [jl, il]
        const int cijk_index =
            kl * (lp + 1) * (lp + 1) + jl * (lp + 1) + il; // [kl, jl, il]
#if (GRID_DO_COLLOCATE)
        cij[cij_index] += cijk[cijk_index] * dkp; // collocate
#else
        cijk[cijk_index] += cij[cij_index] * dkp; // integrate
#endif
      }
    }
    dkp *= dk;
  }
}

/*******************************************************************************
 * \brief Precompute mapping of grid indices and its homogeneous sections.
 *        Returns false if no index in [index_min, index_max] maps into bounds.
 * \author Ole Schuett
 ******************************************************************************/
static inline bool
general_precompute_mapping(const int index_min, const int index_max,
                           const int shift_local, const int npts_global,
                           const int bounds[2], int map[], int sections[]) {

  // Precompute mapping from continuous grid indices to pbc wraped.
  bool has_valid = false;
  for (int k = index_min; k <= index_max; k++) {
    const int kg = modulo(k - shift_local, npts_global);
    if (bounds[0] <= kg && kg <= bounds[1]) {
      map[k - index_min] = kg;
      has_valid = true;
    } else {
      map[k - index_min] = INT_MIN; // out of bounds - not mapped
    }
  }

  if (!has_valid) {
    return false;
  }

  // Precompute length of sections with homogeneous cube to grid mapping.
  // Coalesce consecutive in-bounds or out-of-bounds indices without evaluating
  // INT_MIN - 1.
  const int range = index_max - index_min + 1;
  if (range <= 0) {
    return false;
  }
  sections[range - 1] = 0;
  for (int kg = range - 2; kg >= 0; kg--) {
    const int a = map[kg];
    const int b = map[kg + 1];
    const bool same = (a < 0) ? (b < 0) : (b >= 0 && a == b - 1);
    sections[kg] = same ? sections[kg + 1] + 1 : 0;
  }
  return true;
}

/*******************************************************************************
 * \brief Computes y[i] = exp(x[i]) for |x[i]| < 700 with a loop that the
 *        compiler can vectorize, accurate to about one unit in the last place.
 ******************************************************************************/
static inline void general_exp(const int n, const double x[],
                               double *restrict y) {
#pragma omp simd
  for (int i = 0; i < n; i++) {
    // exp(x) = 2**m * exp(r) with |r| <= 0.5 * log(2)
    const double shift = 6755399441055744.0; // 1.5 * 2**52 rounds to integers
    const double m_shifted = x[i] * 1.44269504088896338700e+00 + shift;
    const double m = m_shifted - shift;
    const double r = (x[i] - m * 6.93147180369123816490e-01) -
                     m * 1.90821492927058770002e-10;
    double p = 1.0 / 6227020800.0; // Taylor series up to r**13
    p = p * r + 1.0 / 479001600.0;
    p = p * r + 1.0 / 39916800.0;
    p = p * r + 1.0 / 3628800.0;
    p = p * r + 1.0 / 362880.0;
    p = p * r + 1.0 / 40320.0;
    p = p * r + 1.0 / 5040.0;
    p = p * r + 1.0 / 720.0;
    p = p * r + 1.0 / 120.0;
    p = p * r + 1.0 / 24.0;
    p = p * r + 1.0 / 6.0;
    p = p * r + 0.5;
    p = p * r + 1.0;
    p = p * r + 1.0;
    // The low bits of m_shifted hold m, shift m + 1023 into the exponent field.
    union {
      double d;
      uint64_t u;
    } bits, scale;
    bits.d = m_shifted;
    scale.u = (bits.u + 1023) << 52;
    y[i] = p * scale.d;
  }
}

/*******************************************************************************
 * \brief Fill one of the 2D tables that speedup 3D Gaussian (Mathieu's trick).
 *        Row j holds exp(-0.5*a**2 - 2ab - 0.5*b**2) for all i, followed by
 *        zeros up to stride_i. The arguments di, dj are the distances from the
 *        center in grid points and factor is that of the mixed term.
 * \author Ole Schuett
 ******************************************************************************/
static inline void
general_fill_exp_table(const int range_i, const int range_j, const int stride_i,
                       const double factor, const double di[],
                       const double dj[], const double exp_half_i[],
                       const double exp_half_j[], double *restrict exp_table) {

  // The mixed term is built up along j, because then the ratio between
  // neighboring rows depends only on i and the loops over i vectorize.
  // Start at the center to stay within the range of floating point numbers.
  const int j_center = imax(0, imin(range_j - 1, (int)(-dj[0])));

  double exponent[stride_i], ratio_up[stride_i], ratio_down[stride_i];
  double row_up[stride_i], row_down[stride_i];
  for (int i = 0; i < range_i; i++) {
    exponent[i] = factor * di[i];
  }
  general_exp(range_i, exponent, ratio_up);
  for (int i = 0; i < range_i; i++) {
    exponent[i] *= dj[j_center];
  }
  general_exp(range_i, exponent, row_up);
#pragma omp simd
  for (int i = 0; i < range_i; i++) {
    row_up[i] *= exp_half_i[i];
    row_down[i] = row_up[i];
    ratio_down[i] = 1.0 / ratio_up[i];
  }
  for (int i = range_i; i < stride_i; i++) {
    ratio_up[i] = ratio_down[i] = row_up[i] = row_down[i] = 0.0;
  }

  for (int j = j_center; j < range_j; j++) {
    double *restrict table_row = &exp_table[j * stride_i];
#pragma omp simd
    for (int i = 0; i < stride_i; i++) {
      table_row[i] = row_up[i] * exp_half_j[j];
      row_up[i] *= ratio_up[i];
    }
  }
  for (int j = j_center - 1; j >= 0; j--) {
    double *restrict table_row = &exp_table[j * stride_i];
#pragma omp simd
    for (int i = 0; i < stride_i; i++) {
      row_down[i] *= ratio_down[i];
      table_row[i] = row_down[i] * exp_half_j[j];
    }
  }
}

/*******************************************************************************
 * \brief Fill the three 2D tables that speedup 3D Gaussian (Mathieu's trick).
 ******************************************************************************/
static void general_fill_exp_tables(const int index_min[3], const int range[3],
                                    const int stride[3], const double zetp,
                                    const double dh[3][3], const double gp[3],
                                    double *restrict exp_ij,
                                    double *restrict exp_jk,
                                    double *restrict exp_ik) {

  const int max_range = imax(range[0], imax(range[1], range[2]));
  double d[3][max_range], exp_half[3][max_range], exponent[max_range];
  double metric[3][3];
  for (int idir = 0; idir < 3; idir++) {
    for (int jdir = 0; jdir < 3; jdir++) {
      metric[idir][jdir] = dh[idir][0] * dh[jdir][0] +
                           dh[idir][1] * dh[jdir][1] +
                           dh[idir][2] * dh[jdir][2];
    }
    for (int i = 0; i < range[idir]; i++) {
      d[idir][i] = index_min[idir] + i - gp[idir];
      exponent[i] = -0.5 * zetp * metric[idir][idir] * d[idir][i] * d[idir][i];
    }
    general_exp(range[idir], exponent, exp_half[idir]);
  }
  general_fill_exp_table(range[0], range[1], stride[0],
                         -2.0 * zetp * metric[0][1], d[0], d[1], exp_half[0],
                         exp_half[1], exp_ij);
  general_fill_exp_table(range[1], range[2], stride[1],
                         -2.0 * zetp * metric[1][2], d[1], d[2], exp_half[1],
                         exp_half[2], exp_jk);
  general_fill_exp_table(range[0], range[2], stride[0],
                         -2.0 * zetp * metric[0][2], d[0], d[2], exp_half[0],
                         exp_half[2], exp_ik);
}

#if defined(GRID_SIMD_WIDTH)
/*******************************************************************************
 * \brief Innermost loop of general_cijk_to_grid_simd. Handles one block of
 *        GRID_SIMD_WIDTH consecutive indices i for a fixed index k and the
 *        indices j in [jfirst, jlast]. Because of the periodic boundaries a
 *        block can consist of several pieces, which are contiguous on the grid.
 *        Grid points are skipped when (b*dj+r1)*dj+r0 > 0.
 ******************************************************************************/
static inline void __attribute__((always_inline)) general_block_to_grid(
    const int lp, const int npieces, const int jfirst, const int jlast,
    const int stride_i, const double b, const simd_t v_r1, const simd_t v_r0,
    const double dj[], const double exp_jk[], const double exp_ij[],
    const ptrdiff_t row_offset[], const ptrdiff_t piece_offset[],
    const simd_mask_t piece_mask[], const ptrdiff_t grid_offset,
    const ptrdiff_t grid_size, GRID_CONST_WHEN_COLLOCATE simd_t cj[],
    GRID_CONST_WHEN_INTEGRATE double *restrict grid) {

  const simd_t v_b = simd_set1(b);
  const simd_mask_t mask0 = piece_mask[0];
  const simd_mask_t mask1 = piece_mask[imin(1, npieces - 1)];
  const ptrdiff_t offset0 = grid_offset + piece_offset[0];
  const ptrdiff_t offset1 = grid_offset + piece_offset[imin(1, npieces - 1)];

  // Named variables instead of an array, to keep them in registers.
  simd_t c0 = cj[0], c1 = cj[imin(1, lp)], c2 = cj[imin(2, lp)];
  simd_t c3 = cj[imin(3, lp)], c4 = cj[imin(4, lp)], c5 = cj[imin(5, lp)];
  simd_t c6 = cj[imin(6, lp)], c7 = cj[imin(7, lp)], c8 = cj[imin(8, lp)];
  simd_t c9 = cj[imin(9, lp)];

  for (int j = jfirst; j <= jlast; j++) {
    const simd_t v_dj = simd_set1(dj[j]);
    const simd_mask_t inside = simd_mask_not_positive(
        simd_fmadd(simd_fmadd(v_b, v_dj, v_r1), v_dj, v_r0));
    const simd_t v_exp = simd_mul(simd_load(&exp_ij[(ptrdiff_t)j * stride_i]),
                                  simd_set1(exp_jk[j]));

#if (GRID_DO_COLLOCATE)
    // collocate
    simd_t v_reg = simd_set1(0.0);
    v_reg = (lp >= 9) ? c9 : v_reg;
    v_reg = (lp >= 8) ? simd_fmadd(v_reg, v_dj, c8) : v_reg;
    v_reg = (lp >= 7) ? simd_fmadd(v_reg, v_dj, c7) : v_reg;
    v_reg = (lp >= 6) ? simd_fmadd(v_reg, v_dj, c6) : v_reg;
    v_reg = (lp >= 5) ? simd_fmadd(v_reg, v_dj, c5) : v_reg;
    v_reg = (lp >= 4) ? simd_fmadd(v_reg, v_dj, c4) : v_reg;
    v_reg = (lp >= 3) ? simd_fmadd(v_reg, v_dj, c3) : v_reg;
    v_reg = (lp >= 2) ? simd_fmadd(v_reg, v_dj, c2) : v_reg;
    v_reg = (lp >= 1) ? simd_fmadd(v_reg, v_dj, c1) : v_reg;
    v_reg = simd_mul(simd_fmadd(v_reg, v_dj, c0), v_exp);
    simd_masked_add(grid, row_offset[j] + offset0, grid_size,
                    simd_mask_and(inside, mask0), v_reg);
    if (npieces > 1) {
      simd_masked_add(grid, row_offset[j] + offset1, grid_size,
                      simd_mask_and(inside, mask1), v_reg);
    }
    for (int ip = 2; ip < npieces; ip++) {
      simd_masked_add(grid, row_offset[j] + grid_offset + piece_offset[ip],
                      grid_size, simd_mask_and(inside, piece_mask[ip]), v_reg);
    }
#else
    // integrate
    simd_t v_reg = simd_masked_load(simd_mask_and(inside, mask0), grid,
                                    row_offset[j] + offset0);
    if (npieces > 1) {
      v_reg = simd_masked_merge(v_reg, simd_mask_and(inside, mask1), grid,
                                row_offset[j] + offset1);
    }
    for (int ip = 2; ip < npieces; ip++) {
      v_reg =
          simd_masked_merge(v_reg, simd_mask_and(inside, piece_mask[ip]), grid,
                            row_offset[j] + grid_offset + piece_offset[ip]);
    }
    v_reg = simd_mul(v_reg, v_exp);
    c0 = simd_add(c0, v_reg);
#define GRID_NEXT_POWER(N, C)                                                  \
  if (lp >= N) {                                                               \
    v_reg = simd_mul(v_reg, v_dj);                                             \
    C = simd_add(C, v_reg);                                                    \
  }
    GRID_NEXT_POWER(1, c1)
    GRID_NEXT_POWER(2, c2)
    GRID_NEXT_POWER(3, c3)
    GRID_NEXT_POWER(4, c4)
    GRID_NEXT_POWER(5, c5)
    GRID_NEXT_POWER(6, c6)
    GRID_NEXT_POWER(7, c7)
    GRID_NEXT_POWER(8, c8)
    GRID_NEXT_POWER(9, c9)
#undef GRID_NEXT_POWER
#endif
  }

#if (GRID_DO_COLLOCATE)
  (void)c9; // depending on lp not used
#else
  (void)grid_size;
  const simd_t c[10] = {c0, c1, c2, c3, c4, c5, c6, c7, c8, c9};
  for (int jl = 0; jl <= lp; jl++) {
    cj[jl] = c[jl];
  }
#endif
}

/*******************************************************************************
 * \brief Vectorized version of general_cijk_kloop_low. It splits the indices i
 *        into blocks of GRID_SIMD_WIDTH and runs over j in the innermost loop.
 *        The sums over the powers of (i-gp[0]) and (k-gp[2]) are thereby
 *        carried out only once per task and once per plane, respectively.
 ******************************************************************************/
static inline void __attribute__((always_inline)) general_cijk_to_grid_simd(
    const int lp, const int npts_local[3], const int index_min[3],
    const int range[3], const int stride[3], const int map_i[],
    const int map_j[], const int map_k[], const int sections_i[],
    const int sections_k[], const double dh[3][3], const double gp[3],
    const double radius, const double *exp_ij, const double *exp_jk,
    const double *exp_ik, double *scratch,
    GRID_CONST_WHEN_COLLOCATE double *cijk,
    GRID_CONST_WHEN_INTEGRATE double *grid) {

  const int stride_i = stride[0], stride_j = stride[1];
  const int nblocks = stride_i / GRID_SIMD_WIDTH;
  const int nblocks_padded =
      (nblocks + GRID_SIMD_WIDTH - 1) / GRID_SIMD_WIDTH * GRID_SIMD_WIDTH;
  const int ncoef = (lp + 1) * (lp + 2) / 2; // number of pairs [jl, kl]
  const ptrdiff_t grid_size =
      (ptrdiff_t)npts_local[0] * npts_local[1] * npts_local[2];

  // Split blocks into pieces with homogeneous mapping from cube to grid.
  int piece_start[nblocks + 1], npieces = 0;
  ptrdiff_t piece_offset[stride_i];
  simd_mask_t piece_mask[stride_i];
  for (int ib = 0; ib < nblocks; ib++) {
    piece_start[ib] = npieces;
    const int i_block = ib * GRID_SIMD_WIDTH;
    for (int lane = 0; lane < GRID_SIMD_WIDTH && i_block + lane < range[0];) {
      const int last_lane =
          imin(GRID_SIMD_WIDTH - 1, lane + sections_i[i_block + lane]);
      if (map_i[i_block + lane] >= 0) {
        piece_offset[npieces] = map_i[i_block + lane] - lane;
        piece_mask[npieces] = simd_mask_lanes(lane, last_lane);
        npieces++;
      }
      lane = last_lane + 1;
    }
  }
  piece_start[nblocks] = npieces;

  // Find the ranges of j that are within the bounds of the grid.
  int nranges = 0, range_first[range[1]], range_last[range[1]];
  ptrdiff_t row_offset[range[1]];
  for (int j = 0; j < range[1]; j++) {
    row_offset[j] = (ptrdiff_t)map_j[j] * npts_local[0];
    if (map_j[j] >= 0) {
      if (j == 0 || map_j[j - 1] < 0) {
        range_first[nranges++] = j;
      }
      range_last[nranges - 1] = j;
    }
  }

  // Scratch space, all parts are aligned.
  double *const cjk = scratch; // [nblocks][ncoef][GRID_SIMD_WIDTH]
  double *const di = cjk + nblocks * ncoef * GRID_SIMD_WIDTH;
  double *const dj = di + stride_i;
  double *const block_di = dj + stride_j; // first di of each block
  double *const block_jmin = block_di + nblocks_padded;
  double *const block_jmax = block_jmin + nblocks_padded;
  for (int i = 0; i < stride_i; i++) {
    di[i] = index_min[0] + i - gp[0];
  }
  for (int j = 0; j < stride_j; j++) {
    dj[j] = index_min[1] + j - gp[1];
  }
  for (int ib = 0; ib < nblocks_padded; ib++) {
    block_di[ib] = index_min[0] + ib * GRID_SIMD_WIDTH - gp[0];
  }

  // Coefficients per block with the powers of (i-gp[0]) already summed up.
#if (GRID_DO_COLLOCATE)
  for (int ib = 0; ib < nblocks; ib++) {
    const simd_t v_di = simd_load(&di[ib * GRID_SIMD_WIDTH]);
    double *c = &cjk[ib * ncoef * GRID_SIMD_WIDTH];
    for (int jl = 0; jl <= lp; jl++) {
      for (int kl = 0; kl <= lp - jl; kl++) {
        const double *cijk_row = &cijk[(kl * (lp + 1) + jl) * (lp + 1)];
        simd_t v_c = simd_set1(cijk_row[lp - jl - kl]);
        for (int il = lp - jl - kl - 1; il >= 0; il--) {
          v_c = simd_fmadd(v_c, v_di, simd_set1(cijk_row[il]));
        }
        simd_store(c, v_c);
        c += GRID_SIMD_WIDTH;
      }
    }
  }
#else
  memset(cjk, 0, nblocks * ncoef * GRID_SIMD_WIDTH * sizeof(double));
#endif

  // The squared distance from the center of the Gaussian is a quadratic form:
  //   r**2 = a*di**2 + b*dj**2 + c*dk**2 + 2*d*di*dj + 2*e*di*dk + 2*f*dj*dk
  const double *h0 = dh[0], *h1 = dh[1], *h2 = dh[2];
  const double a = h0[0] * h0[0] + h0[1] * h0[1] + h0[2] * h0[2];
  const double b = h1[0] * h1[0] + h1[1] * h1[1] + h1[2] * h1[2];
  const double c = h2[0] * h2[0] + h2[1] * h2[1] + h2[2] * h2[2];
  const double d = h0[0] * h1[0] + h0[1] * h1[1] + h0[2] * h1[2];
  const double e = h0[0] * h2[0] + h0[1] * h2[1] + h0[2] * h2[2];
  const double f = h1[0] * h2[0] + h1[1] * h2[1] + h1[2] * h2[2];
  // Its minimum over di is (p*dj**2 + 2*q*dj*dk + r*dk**2) / a.
  const double p = a * b - d * d, q = a * f - d * e, r = a * c - e * e;
  const double radius2 = radius * radius;
  const double inv_a = 1.0 / a, inv_b = 1.0 / b, inv_p = 1.0 / p;
  const simd_t v_zero = simd_set1(0.0);

  for (int k = 0; k < range[2]; k++) {
    if (map_k[k] < 0) {
      k += sections_k[k]; // skip over out-of-bounds indicies
      continue;
    }
    const double dk = index_min[2] + k - gp[2];

    // The plane cuts an ellipse out of the sphere, find its lowest and its
    // highest dj and the di of these two points.
    const double disc = (q * q - p * r) * dk * dk + p * a * radius2;
    if (disc < 0.0) {
      continue;
    }
    const double dj_low = (-q * dk - sqrt(disc)) * inv_p;
    const double dj_high = (-q * dk + sqrt(disc)) * inv_p;
    const double di_low = -(d * dj_low + e * dk) * inv_a;
    const double di_high = -(d * dj_high + e * dk) * inv_a;

    // Find the range of j for which each block intersects the ellipse.
    const simd_t v_d = simd_set1(d), v_fdk = simd_set1(f * dk);
    const simd_t v_minus_ab = simd_set1(-a * b);
    const simd_t v_r1 = simd_set1(-2.0 * e * dk * b);
    const simd_t v_r0 = simd_set1((radius2 - c * dk * dk) * b);
    const simd_t v_minus_inv_b = simd_set1(-inv_b);
    const simd_t v_jcenter = simd_set1(gp[1] - index_min[1]);
    for (int ib = 0; ib < nblocks; ib += GRID_SIMD_WIDTH) {
      const simd_t v_first = simd_load(&block_di[ib]);
      const simd_t v_last = simd_add(v_first, simd_set1(GRID_SIMD_WIDTH - 1));
      const simd_t v_dilow =
          simd_max(v_first, simd_min(v_last, simd_set1(di_low)));
      const simd_t v_dihigh =
          simd_max(v_first, simd_min(v_last, simd_set1(di_high)));
      const simd_t v_hlow = simd_fmadd(v_d, v_dilow, v_fdk);
      const simd_t v_hhigh = simd_fmadd(v_d, v_dihigh, v_fdk);
      const simd_t v_disclow = simd_fmadd(
          v_hlow, v_hlow,
          simd_fmadd(simd_fmadd(v_minus_ab, v_dilow, v_r1), v_dilow, v_r0));
      const simd_t v_dischigh = simd_fmadd(
          v_hhigh, v_hhigh,
          simd_fmadd(simd_fmadd(v_minus_ab, v_dihigh, v_r1), v_dihigh, v_r0));
      const simd_t v_rootlow = simd_sqrt(simd_max(v_disclow, v_zero));
      const simd_t v_roothigh = simd_sqrt(simd_max(v_dischigh, v_zero));
      const simd_t v_jmin =
          simd_fmadd(simd_add(v_hlow, v_rootlow), v_minus_inv_b, v_jcenter);
      const simd_t v_jmax =
          simd_fmadd(simd_sub(v_hhigh, v_roothigh), v_minus_inv_b, v_jcenter);
      simd_store(&block_jmin[ib], v_jmin);
      // Return an empty range if there is no intersection.
      simd_store(&block_jmax[ib],
                 simd_select_ge0(v_disclow, v_jmax, simd_set1(-2.0)));
    }

    const double *exp_jk_row = &exp_jk[k * stride_j];
    const double *exp_ik_row = &exp_ik[k * stride_i];
    const ptrdiff_t grid_offset =
        (ptrdiff_t)map_k[k] * npts_local[1] * npts_local[0];
    const simd_t v_dk = simd_set1(dk);

    for (int ib = 0; ib < nblocks; ib++) {
      const int np = piece_start[ib + 1] - piece_start[ib];
      const int jmin = imax(0, (int)floor(block_jmin[ib]));
      const int jmax = imin(range[1] - 1, (int)ceil(block_jmax[ib]));
      if (np == 0 || jmin > jmax) {
        continue;
      }

      // Sum up the powers of (k-gp[2]).
      const simd_t v_eik = simd_load(&exp_ik_row[ib * GRID_SIMD_WIDTH]);
      GRID_CONST_WHEN_COLLOCATE double *cjk_block =
          &cjk[ib * ncoef * GRID_SIMD_WIDTH];
      simd_t cj[lp + 1];
#if (GRID_DO_COLLOCATE)
      for (int jl = 0; jl <= lp; jl++) {
        simd_t v_c = simd_load(&cjk_block[(lp - jl) * GRID_SIMD_WIDTH]);
        for (int kl = lp - jl - 1; kl >= 0; kl--) {
          v_c = simd_fmadd(v_c, v_dk,
                           simd_load(&cjk_block[kl * GRID_SIMD_WIDTH]));
        }
        cj[jl] = simd_mul(v_c, v_eik);
        cjk_block += (lp - jl + 1) * GRID_SIMD_WIDTH;
      }
#else
      for (int jl = 0; jl <= lp; jl++) {
        cj[jl] = v_zero;
      }
#endif

      // Coefficients of r**2 - radius**2 as function of dj.
      const simd_t v_di = simd_load(&di[ib * GRID_SIMD_WIDTH]);
      const simd_t v_r1 =
          simd_fmadd(simd_set1(2.0 * d), v_di, simd_set1(2.0 * f * dk));
      const simd_t v_r0 =
          simd_fmadd(simd_fmadd(simd_set1(a), v_di, simd_set1(2.0 * e * dk)),
                     v_di, simd_set1(c * dk * dk - radius2));

      const double *exp_ij_block = &exp_ij[ib * GRID_SIMD_WIDTH];
      const ptrdiff_t *offsets = &piece_offset[piece_start[ib]];
      const simd_mask_t *masks = &piece_mask[piece_start[ib]];
      for (int irange = 0; irange < nranges; irange++) {
        const int jfirst = imax(jmin, range_first[irange]);
        const int jlast = imin(jmax, range_last[irange]);
        if (np == 1) {
          general_block_to_grid(lp, 1, jfirst, jlast, stride_i, b, v_r1, v_r0,
                                dj, exp_jk_row, exp_ij_block, row_offset,
                                offsets, masks, grid_offset, grid_size, cj,
                                grid);
        } else if (np == 2) {
          general_block_to_grid(lp, 2, jfirst, jlast, stride_i, b, v_r1, v_r0,
                                dj, exp_jk_row, exp_ij_block, row_offset,
                                offsets, masks, grid_offset, grid_size, cj,
                                grid);
        } else {
          general_block_to_grid(lp, np, jfirst, jlast, stride_i, b, v_r1, v_r0,
                                dj, exp_jk_row, exp_ij_block, row_offset,
                                offsets, masks, grid_offset, grid_size, cj,
                                grid);
        }
      }

#if (!GRID_DO_COLLOCATE)
      for (int jl = 0; jl <= lp; jl++) {
        simd_t v_c = simd_mul(cj[jl], v_eik);
        for (int kl = 0; kl <= lp - jl; kl++) {
          simd_store(cjk_block, simd_add(simd_load(cjk_block), v_c));
          v_c = simd_mul(v_c, v_dk);
          cjk_block += GRID_SIMD_WIDTH;
        }
      }
#endif
    }
  }

#if (!GRID_DO_COLLOCATE)
  int offset = 0;
  for (int jl = 0; jl <= lp; jl++) {
    for (int kl = 0; kl <= lp - jl; kl++) {
      simd_t v_sum[lp + 1];
      for (int il = 0; il <= lp - jl - kl; il++) {
        v_sum[il] = v_zero;
      }
      for (int ib = 0; ib < nblocks; ib++) {
        const simd_t v_di = simd_load(&di[ib * GRID_SIMD_WIDTH]);
        simd_t v_c = simd_load(&cjk[(ib * ncoef + offset) * GRID_SIMD_WIDTH]);
        for (int il = 0; il <= lp - jl - kl; il++) {
          v_sum[il] = simd_add(v_sum[il], v_c);
          v_c = simd_mul(v_c, v_di);
        }
      }
      double *cijk_row = &cijk[(kl * (lp + 1) + jl) * (lp + 1)];
      for (int il = 0; il <= lp - jl - kl; il++) {
        cijk_row[il] += simd_sum(v_sum[il]);
      }
      offset++;
    }
  }
#endif
}
#endif

/*******************************************************************************
 * \brief K-loop body of general_cijk_to_grid to be inlined for low values of
 *        lp.
 ******************************************************************************/
static inline void __attribute__((always_inline)) general_cijk_kloop_low(
    const int lp, const int npts_local[3], const int index_min[3],
    const int index_max[3], const int map_i[], const int map_j[],
    const int map_k[], const int sections_i[], const int sections_j[],
    const int sections_k[], const double dh[3][3], const double gp[3],
    const double radius, const int num_squarings, const double exp_ij[],
    const double exp_jk[], const double exp_ik[], double *cij,
    GRID_CONST_WHEN_COLLOCATE double *cijk,
    GRID_CONST_WHEN_INTEGRATE double *grid) {

  const double *h0 = dh[0], *h1 = dh[1], *h2 = dh[2];
  const double h00 = h0[0] * h0[0] + h0[1] * h0[1] + h0[2] * h0[2];
  const double h11 = h1[0] * h1[0] + h1[1] * h1[1] + h1[2] * h1[2];
  const double h22 = h2[0] * h2[0] + h2[1] * h2[1] + h2[2] * h2[2];
  const double c01[3] = {h0[1] * h1[2] - h0[2] * h1[1],
                         h0[2] * h1[0] - h0[0] * h1[2],
                         h0[0] * h1[1] - h0[1] * h1[0]};
  const double c02[3] = {h0[1] * h2[2] - h0[2] * h2[1],
                         h0[2] * h2[0] - h0[0] * h2[2],
                         h0[0] * h2[1] - h0[1] * h2[0]};
  const double det_dh = c01[0] * h2[0] + c01[1] * h2[1] + c01[2] * h2[2];
  // Minimizing ||di*dh[0] + dj*dh[1] + dk*dh[2]||^2 <= radius^2 over real
  // di = i - gp[0] projects onto the plane orthogonal to dh[0], giving
  // ||dj*c01 + dk*c02||^2 <= h00*radius^2 with c01 = dh[0] x dh[1],
  // c02 = dh[0] x dh[2], and ||c01 x c02||^2 = h00*det(dh)^2. Fall back to
  // [index_min[1], index_max[1]] if any cell angle or elevation has
  // sin^2 <= 1e-6; +/-1 pad absorbs rounding and j_disc_rtol skips
  // outward-rounded endpoint k-planes outside the sphere.
  const double j_sin2_min = 1e-6;
  const double j_disc_rtol = 1e-9;
  const double A_j = c01[0] * c01[0] + c01[1] * c01[1] + c01[2] * c01[2];
  const double c02_norm2 = c02[0] * c02[0] + c02[1] * c02[1] + c02[2] * c02[2];
  const double det_dh2 = det_dh * det_dh;
  const bool has_j_bound = (A_j > j_sin2_min * h00 * h11) &&
                           (c02_norm2 > j_sin2_min * h00 * h22) &&
                           (det_dh2 > j_sin2_min * h00 * h11 * h22);
  const double inv_Aj = has_j_bound ? (1.0 / A_j) : 0.0;
  const double Bj_coeff =
      -(c01[0] * c02[0] + c01[1] * c02[1] + c01[2] * c02[2]);
  const double disc_r2 = h00 * A_j * radius * radius;
  const double disc_k2_coeff = h00 * det_dh2;

  const int cij_size = (lp + 1) * (lp + 1);
  for (int k = index_min[2]; k <= index_max[2]; k++) {
    const int kg = map_k[k - index_min[2]];
    if (kg < 0) {
      k += sections_k[k - index_min[2]]; // skip over out-of-bounds indices
      continue;
    }

    const double dk = (double)k - gp[2];
    int jsmin = index_min[1];
    int jsmax = index_max[1];
    if (has_j_bound) {
      const double dk2_term = dk * dk * disc_k2_coeff;
      const double disc_j = disc_r2 - dk2_term;
      if (disc_j < -j_disc_rtol * (disc_r2 + dk2_term))
        continue;
      const double B_j = dk * Bj_coeff;
      const double s_j = sqrt(fmax(0.0, disc_j));
      const double j_lo =
          fmax((double)jsmin, ceil(gp[1] + (B_j - s_j) * inv_Aj) - 1.0);
      const double j_hi =
          fmin((double)jsmax, floor(gp[1] + (B_j + s_j) * inv_Aj) + 1.0);
      if (j_lo > j_hi)
        continue;
      jsmin = (int)j_lo;
      jsmax = (int)j_hi;
    }

    // zero coef_xyt
    memset(cij, 0, cij_size * sizeof(double));

#if (GRID_DO_COLLOCATE)
    // collocate
    general_cijk_to_cij(lp, dk, cijk, cij);
    general_cij_to_grid(lp, k, kg, jsmin, jsmax, npts_local, index_min,
                        index_max, map_i, map_j, sections_i, sections_j, dh, gp,
                        radius, num_squarings, exp_ij, exp_jk, exp_ik, cij,
                        grid);
#else
    // integrate
    general_cij_to_grid(lp, k, kg, jsmin, jsmax, npts_local, index_min,
                        index_max, map_i, map_j, sections_i, sections_j, dh, gp,
                        radius, num_squarings, exp_ij, exp_jk, exp_ik, cij,
                        grid);
    general_cijk_to_cij(lp, dk, cijk, cij);
#endif
  }
}

#if defined(GRID_SIMD_WIDTH)
/*******************************************************************************
 * \brief Returns false if any angle between two grid vectors or between one of
 *        them and the plane of the others has sin**2 <= 1e-6.
 ******************************************************************************/
static inline bool general_is_well_conditioned(const double dh[3][3]) {
  const double *h0 = dh[0], *h1 = dh[1], *h2 = dh[2];
  const double a = h0[0] * h0[0] + h0[1] * h0[1] + h0[2] * h0[2];
  const double b = h1[0] * h1[0] + h1[1] * h1[1] + h1[2] * h1[2];
  const double c = h2[0] * h2[0] + h2[1] * h2[1] + h2[2] * h2[2];
  const double d = h0[0] * h1[0] + h0[1] * h1[1] + h0[2] * h1[2];
  const double e = h0[0] * h2[0] + h0[1] * h2[1] + h0[2] * h2[2];
  const double det = h0[0] * (h1[1] * h2[2] - h1[2] * h2[1]) +
                     h0[1] * (h1[2] * h2[0] - h1[0] * h2[2]) +
                     h0[2] * (h1[0] * h2[1] - h1[1] * h2[0]);
  const double sin2_min = 1e-6;
  return (a * b - d * d > sin2_min * a * b) &&
         (a * c - e * e > sin2_min * a * c) &&
         (det * det > sin2_min * a * b * c);
}
#endif

/*******************************************************************************
 * \brief Collocates coefficients C_ijk onto the grid for general case.
 * \author Ole Schuett
 ******************************************************************************/
// Keep out-of-line (called once per task) so GCC optimizes the 11 unrolled
// general k-loop lp branches as a standalone function and does not exhaust
// the inlining budget in grid_cpu_*_pgf_product (ortho_cxy_to_grid).
static void __attribute__((noinline))
general_cijk_to_grid(const int border_mask, const int lp, const double zetp,
                     const double dh[3][3], const double dh_inv[3][3],
                     const double rp[3], const int npts_global[3],
                     const int npts_local[3], const int shift_local[3],
                     const int border_width[3], const double radius,
                     GRID_CONST_WHEN_COLLOCATE double *cijk,
                     GRID_CONST_WHEN_INTEGRATE double *grid) {

  // Default for border_mask == 0.
  int bounds_i[2] = {0, npts_local[0] - 1};
  int bounds_j[2] = {0, npts_local[1] - 1};
  int bounds_k[2] = {0, npts_local[2] - 1};

  // See also rs_find_node() in task_list_methods.F.
  // If the bit is set then we need to exclude the border in that direction.
  if (border_mask & (1 << 0))
    bounds_i[0] += border_width[0];
  if (border_mask & (1 << 1))
    bounds_i[1] -= border_width[0];
  if (border_mask & (1 << 2))
    bounds_j[0] += border_width[1];
  if (border_mask & (1 << 3))
    bounds_j[1] -= border_width[1];
  if (border_mask & (1 << 4))
    bounds_k[0] += border_width[2];
  if (border_mask & (1 << 5))
    bounds_k[1] -= border_width[2];

  if (bounds_i[0] > bounds_i[1] || bounds_j[0] > bounds_j[1] ||
      bounds_k[0] > bounds_k[1]) {
    return;
  }

  // center in grid coords
  // gp = MATMUL(dh_inv, rp)
  double gp[3] = {0.0, 0.0, 0.0};
  for (int i = 0; i < 3; i++) {
    for (int j = 0; j < 3; j++) {
      gp[i] += dh_inv[j][i] * rp[j];
    }
  }

  // Get the min max indices that contain the sphere around rp of radius radius.
  // Project the sphere onto each grid axis via the reciprocal-lattice vector
  // norms ||dh_inv[:,idir]||_2 so non-orthogonal cells avoid excess box
  // corners.
  // Guard against floating-point rounding in sqrt/norm when gp +/- rad_idx hits
  // an int.
  const double sphere_bound_eps = 1.0 + 1e-12;
  int index_min[3];
  int index_max[3];
  for (int idir = 0; idir < 3; idir++) {
    const double norm = sqrt(dh_inv[0][idir] * dh_inv[0][idir] +
                             dh_inv[1][idir] * dh_inv[1][idir] +
                             dh_inv[2][idir] * dh_inv[2][idir]);
    const double rad_idx = radius * norm * sphere_bound_eps;
    index_min[idir] = (int)floor(gp[idir] - rad_idx);
    index_max[idir] = (int)ceil(gp[idir] + rad_idx);
  }

  // Mappings and exponential tables live in thread local heap scratch instead
  // of VLAs, because large radii on fine grids can exceed the default stack.
  const int range_i = index_max[0] - index_min[0] + 1;
  const int range_j = index_max[1] - index_min[1] + 1;
  const int range_k = index_max[2] - index_min[2] + 1;
  const int range[3] = {range_i, range_j, range_k};
#if defined(GRID_SIMD_WIDTH)
  // The vectorized version needs aligned and padded tables.
  const int width = GRID_SIMD_WIDTH;
  const int num_squarings =
      exp_table_num_squarings(index_min, index_max, zetp, dh, gp);
  const bool use_simd = (lp <= GRID_MAX_LP_OPTIMIZED) && (num_squarings == 0) &&
                        general_is_well_conditioned(dh);
#else
  const int width = 1;
  const int num_squarings =
      exp_table_num_squarings(index_min, index_max, zetp, dh, gp);
  const bool use_simd = false;
#endif
  const int stride_i =
      use_simd ? (range_i + width - 1) / width * width : range_i;
  const int stride_j =
      use_simd ? (range_j + width - 1) / width * width : range_j;
  const int stride[3] = {stride_i, stride_j, range_k};
  const size_t exp_count = (size_t)stride_i * range_j +
                           (size_t)stride_j * range_k +
                           (size_t)range_k * stride_i;
  const size_t simd_count =
      use_simd ? (size_t)stride_i * ((lp + 1) * (lp + 2) / 2 + 4) + stride_j +
                     3 * width
               : 0;
  const size_t map_count = 2 * ((size_t)range_i + range_j + range_k);
  const size_t alignment = 64;
  void *const scratch_raw =
      grid_library_get_scratch((exp_count + simd_count) * sizeof(double) +
                               map_count * sizeof(int) + alignment);
  double *const scratch = (double *)(((uintptr_t)scratch_raw + alignment - 1) /
                                     alignment * alignment);
  double *restrict const exp_ij = scratch;
  double *restrict const exp_ik = exp_ij + (size_t)stride_i * range_j;
  double *restrict const exp_jk = exp_ik + (size_t)range_k * stride_i;
  double *restrict const simd_scratch = exp_jk + (size_t)stride_j * range_k;
  int *restrict const map_i = (int *)(simd_scratch + simd_count);
  int *restrict const sections_i = map_i + range_i;
  int *restrict const map_j = sections_i + range_i;
  int *restrict const sections_j = map_j + range_j;
  int *restrict const map_k = sections_j + range_j;
  int *restrict const sections_k = map_k + range_k;
  if (!general_precompute_mapping(index_min[0], index_max[0], shift_local[0],
                                  npts_global[0], bounds_i, map_i,
                                  sections_i)) {
    return;
  }
  if (!general_precompute_mapping(index_min[1], index_max[1], shift_local[1],
                                  npts_global[1], bounds_j, map_j,
                                  sections_j)) {
    return;
  }
  if (!general_precompute_mapping(index_min[2], index_max[2], shift_local[2],
                                  npts_global[2], bounds_k, map_k,
                                  sections_k)) {
    return;
  }

  // Precompute exponentials for exp(-zetp*r**2 / 2**num_squarings).
  general_fill_exp_tables(index_min, range, stride, zetp / (1 << num_squarings),
                          dh, gp, exp_ij, exp_jk, exp_ik);

#if defined(GRID_SIMD_WIDTH)
  if (use_simd) {
    // Generate separate branches for low values of lp.
    GRID_PRAGMA_UNROLL(GRID_MAX_LP_OPTIMIZED + 1)
    for (int ilp = 0; ilp <= GRID_MAX_LP_OPTIMIZED; ilp++) {
      if (lp == ilp) {
        general_cijk_to_grid_simd(ilp, npts_local, index_min, range, stride,
                                  map_i, map_j, map_k, sections_i, sections_k,
                                  dh, gp, radius, exp_ij, exp_jk, exp_ik,
                                  simd_scratch, cijk, grid);
      }
    }
    return;
  }
#endif

  // go over the grid, but cycle if the point is not within the radius
  const int cij_size = (lp + 1) * (lp + 1);
  double cij[cij_size];
  // Generate separate branches for low values of lp.
  if (lp <= GRID_MAX_LP_OPTIMIZED) {
    GRID_PRAGMA_UNROLL(GRID_MAX_LP_OPTIMIZED + 1)
    for (int ilp = 0; ilp <= GRID_MAX_LP_OPTIMIZED; ilp++) {
      if (lp == ilp) {
        general_cijk_kloop_low(ilp, npts_local, index_min, index_max, map_i,
                               map_j, map_k, sections_i, sections_j, sections_k,
                               dh, gp, radius, num_squarings, exp_ij, exp_jk,
                               exp_ik, cij, cijk, grid);
      }
    }
  } else {
    general_cijk_kloop_low(lp, npts_local, index_min, index_max, map_i, map_j,
                           map_k, sections_i, sections_j, sections_k, dh, gp,
                           radius, num_squarings, exp_ij, exp_jk, exp_ik, cij,
                           cijk, grid);
  }
}

/*******************************************************************************
 * \brief The transformation between C_xyz and C_ijk only depends on dh. Hence,
 *        its matrices are kept from one task to the next. They do not mix
 *        polynomials of different degree. Within a degree n the elements are
 *        sorted like in coset() and rows are padded to a multiple of 8.
 ******************************************************************************/
#define GRID_TRANSFORM_MAX_LP 9
typedef struct {
  double dh[3][3];
  int lp; // highest degree for which matrices are available
  int offset[GRID_TRANSFORM_MAX_LP + 2];
  double matrices[8560]; // sum of nrows * stride over all degrees
} general_transform;

/*******************************************************************************
 * \brief Computes matrices[n][i][j], where j runs over the coefficients that
 *        get computed, i.e. over C_ijk for collocate and C_xyz for integrate.
 ******************************************************************************/
static void general_transform_init(const int lp, const double dh[3][3],
                                   general_transform *transform) {
  memcpy(transform->dh, dh, 9 * sizeof(double));
  transform->lp = lp;
  transform->offset[0] = 0;

  // Polynomials x**lx * y**ly * z**lz expanded in powers of di, dj, dk.
  double previous[55][55] = {{1.0}};
  for (int n = 0; n <= lp; n++) {
    const int nrows = (n + 1) * (n + 2) / 2;
    const int stride = (nrows + 7) / 8 * 8;
    double polynomials[55][55] = {{0.0}};
    int ixyz = 0;
    for (int t = 0; t <= n; t++) { // t = ly + lz = n - lx
      for (int lz = 0; lz <= t; lz++) {
        if (n == 0) {
          polynomials[0][0] = 1.0;
          break;
        }
        // Multiply a polynomial of degree n-1 with x, y, or z.
        const int idir = (t < n) ? 0 : ((lz < t) ? 1 : 2);
        const int s = (idir == 0) ? t : t - 1;
        const double *old =
            previous[s * (s + 1) / 2 + ((idir == 2) ? lz - 1 : lz)];
        int iold = 0;
        for (int u = 0; u < n; u++) {
          for (int v = 0; v <= u; v++) {
            polynomials[ixyz][iold] += dh[0][idir] * old[iold];
            polynomials[ixyz][iold + u + 1] += dh[1][idir] * old[iold];
            polynomials[ixyz][iold + u + 2] += dh[2][idir] * old[iold];
            iold++;
          }
        }
        ixyz++;
      }
    }

    double *matrix = &transform->matrices[transform->offset[n]];
    memset(matrix, 0, nrows * stride * sizeof(double));
    for (int i = 0; i < nrows; i++) {
      for (int j = 0; j < nrows; j++) {
#if (GRID_DO_COLLOCATE)
        matrix[i * stride + j] = polynomials[i][j];
#else
        matrix[i * stride + j] = polynomials[j][i];
#endif
      }
    }
    transform->offset[n + 1] = transform->offset[n] + nrows * stride;
    memcpy(previous, polynomials, sizeof(previous));
  }
}

/*******************************************************************************
 * \brief Transforms coefficients C_xyz into C_ijk using cached matrices.
 ******************************************************************************/
static inline void
general_cxyz_to_cijk_cached(const int lp, const double dh[3][3],
                            GRID_CONST_WHEN_COLLOCATE double *cxyz,
                            GRID_CONST_WHEN_INTEGRATE double *cijk) {

  general_transform *transform =
      grid_library_get_cache(GRID_DO_COLLOCATE, sizeof(general_transform));
  if (transform->lp < lp ||
      memcmp(transform->dh, dh, 9 * sizeof(double)) != 0) {
    general_transform_init(lp, dh, transform);
  }

#if (GRID_DO_COLLOCATE)
  const double *restrict input = cxyz;
  double *restrict output = cijk;
#else
  const double *restrict input = cijk;
  double *restrict output = cxyz;
#endif

  const int lp1 = lp + 1;
  for (int n = 0; n <= lp; n++) {
    const int stride = ((n + 1) * (n + 2) / 2 + 7) / 8 * 8;
    const double *matrix_row = &transform->matrices[transform->offset[n]];
    double sum[56] = {0.0};
    for (int t = 0; t <= n; t++) {
      for (int l = 0; l <= t; l++) {
        const double c = input[(l * lp1 + t - l) * lp1 + n - t];
#pragma omp simd
        for (int i = 0; i < stride; i++) {
          sum[i] += c * matrix_row[i];
        }
        matrix_row += stride;
      }
    }
    int i = 0;
    for (int t = 0; t <= n; t++) {
      for (int l = 0; l <= t; l++) {
        output[(l * lp1 + t - l) * lp1 + n - t] += sum[i++];
      }
    }
  }
}

/*******************************************************************************
 * \brief Contracts (x, y) multinomials between C_xyz and scratch tensor T_xy.
 ******************************************************************************/
static inline void __attribute__((always_inline))
general_cxyz_to_txy(const int lp,
                    const double trinom[3][lp + 1][lp + 1][lp + 1],
                    GRID_CONST_WHEN_COLLOCATE double *restrict cxyz,
                    GRID_CONST_WHEN_INTEGRATE double *restrict t_xy_raw) {
  const int lp1 = lp + 1;
  GRID_CONST_WHEN_INTEGRATE double (*restrict const t_xy)[lp1][lp1][lp1] =
      (GRID_CONST_WHEN_INTEGRATE double (*)[lp1][lp1][lp1])t_xy_raw;
  for (int klx = 0; klx <= lp; klx++) {
    for (int jlx = 0; jlx <= lp - klx; jlx++) {
      for (int ilx = 0; ilx <= lp - klx - jlx; ilx++) {
        const double px = trinom[0][klx][jlx][ilx];
        if (px == 0.0)
          continue;
        const int lx = ilx + jlx + klx;
        const int lpy = lp - lx;
        for (int kly = 0; kly <= lpy; kly++) {
          for (int jly = 0; jly <= lpy - kly; jly++) {
            for (int ily = 0; ily <= lpy - kly - jly; ily++) {
              const double py = trinom[1][kly][jly][ily];
              if (py == 0.0)
                continue;
              const int ly = ily + jly + kly;
              const double pxy = px * py;
              const int lpz = lp - lx - ly;
              const int cxyz_base = ly * lp1 + lx;
              GRID_CONST_WHEN_INTEGRATE double *restrict t_row =
                  t_xy[klx + kly][jlx + jly][ilx + ily];
              for (int lz = 0; lz <= lpz; lz++) {
#if (GRID_DO_COLLOCATE)
                t_row[lz] += pxy * cxyz[lz * lp1 * lp1 + cxyz_base];
#else
                cxyz[lz * lp1 * lp1 + cxyz_base] += pxy * t_row[lz];
#endif
              }
            }
          }
        }
      }
    }
  }
}

/*******************************************************************************
 * \brief Contracts z multinomials between scratch tensor T_xy and C_ijk.
 ******************************************************************************/
static inline void __attribute__((always_inline))
general_txy_to_cijk(const int lp,
                    const double trinom[3][lp + 1][lp + 1][lp + 1],
                    GRID_CONST_WHEN_COLLOCATE double *restrict t_xy_raw,
                    GRID_CONST_WHEN_INTEGRATE double *restrict cijk) {
  const int lp1 = lp + 1;
  GRID_CONST_WHEN_COLLOCATE double (*restrict const t_xy)[lp1][lp1][lp1] =
      (GRID_CONST_WHEN_COLLOCATE double (*)[lp1][lp1][lp1])t_xy_raw;
  for (int kl_xy = 0; kl_xy <= lp; kl_xy++) {
    for (int jl_xy = 0; jl_xy <= lp - kl_xy; jl_xy++) {
      for (int il_xy = 0; il_xy <= lp - kl_xy - jl_xy; il_xy++) {
        const int lpz = lp - (il_xy + jl_xy + kl_xy);
        GRID_CONST_WHEN_COLLOCATE double *restrict t_row =
            t_xy[kl_xy][jl_xy][il_xy];
        for (int klz = 0; klz <= lpz; klz++) {
          const int kl_base = (kl_xy + klz) * lp1 * lp1;
          for (int jlz = 0; jlz <= lpz - klz; jlz++) {
            GRID_CONST_WHEN_INTEGRATE double *restrict cijk_row =
                &cijk[kl_base + (jl_xy + jlz) * lp1 + il_xy];
            for (int ilz = 0; ilz <= lpz - klz - jlz; ilz++) {
              const double pz = trinom[2][klz][jlz][ilz];
#if (GRID_DO_COLLOCATE)
              cijk_row[ilz] += t_row[ilz + jlz + klz] * pz;
#else
              t_row[ilz + jlz + klz] += cijk_row[ilz] * pz;
#endif
            }
          }
        }
      }
    }
  }
}

/*******************************************************************************
 * \brief Transforms coefficients C_xyz into C_ijk.
 * \author Ole Schuett
 ******************************************************************************/
static inline void
general_cxyz_to_cijk(const int lp, const double dh[3][3],
                     GRID_CONST_WHEN_COLLOCATE double *cxyz,
                     GRID_CONST_WHEN_INTEGRATE double *cijk) {

  // transform P_{lxp,lyp,lzp} into a P_{lip,ljp,lkp} such that
  // sum_{lxp,lyp,lzp} P_{lxp,lyp,lzp} (x-x_p)**lxp (y-y_p)**lyp (z-z_p)**lzp =
  // sum_{lip,ljp,lkp} P_{lip,ljp,lkp} (i-i_p)**lip (j-j_p)**ljp (k-k_p)**lkp

  if (lp <= GRID_TRANSFORM_MAX_LP) {
    general_cxyz_to_cijk_cached(lp, dh, cxyz, cijk);
    return;
  }

  // transform using multinomials
  const int lp1 = lp + 1;
  double hmatgridp[lp1][3][3];
  for (int i = 0; i < 3; i++) {
    for (int j = 0; j < 3; j++) {
      hmatgridp[0][j][i] = 1.0;
      for (int k = 1; k <= lp; k++) {
        hmatgridp[k][j][i] = hmatgridp[k - 1][j][i] * dh[j][i];
      }
    }
  }

  double trinom[3][lp1][lp1][lp1];
  for (int d = 0; d < 3; d++) {
    for (int kl = 0; kl <= lp; kl++) {
      for (int jl = 0; jl <= lp - kl; jl++) {
        for (int il = 0; il <= lp - kl - jl; il++) {
          const int l = il + jl + kl;
          trinom[d][kl][jl][il] = hmatgridp[il][0][d] * hmatgridp[jl][1][d] *
                                  hmatgridp[kl][2][d] * fac(l) /
                                  (fac(il) * fac(jl) * fac(kl));
        }
      }
    }
  }
  const double (*trinom_const)[lp1][lp1][lp1] =
      (const double (*)[lp1][lp1][lp1])trinom;

  // Factor the 6D multinomial sum through T_xy[kl_xy][jl_xy][il_xy][lz] in
  // thread-local heap scratch (reused sequentially by general_cijk_to_grid).
  const size_t t_xy_bytes = (size_t)lp1 * lp1 * lp1 * lp1 * sizeof(double);
  double *const scratch = (double *)grid_library_get_scratch(t_xy_bytes);
  memset(scratch, 0, t_xy_bytes);

#if (GRID_DO_COLLOCATE)
  general_cxyz_to_txy(lp, trinom_const, cxyz, scratch);
  general_txy_to_cijk(lp, trinom_const, scratch, cijk);
#else
  general_txy_to_cijk(lp, trinom_const, scratch, cijk);
  general_cxyz_to_txy(lp, trinom_const, cxyz, scratch);
#endif
}

/*******************************************************************************
 * \brief Collocates coefficients C_xyz onto the grid for general case.
 * \author Ole Schuett
 ******************************************************************************/
static inline void
general_cxyz_to_grid(const int border_mask, const int lp, const double zetp,
                     const double dh[3][3], const double dh_inv[3][3],
                     const double rp[3], const int npts_global[3],
                     const int npts_local[3], const int shift_local[3],
                     const int border_width[3], const double radius,
                     GRID_CONST_WHEN_COLLOCATE double *cxyz,
                     GRID_CONST_WHEN_INTEGRATE double *grid) {

  const size_t cijk_size = (lp + 1) * (lp + 1) * (lp + 1);
  double cijk[cijk_size];
  memset(cijk, 0, cijk_size * sizeof(double));

#if (GRID_DO_COLLOCATE)
  // collocate
  general_cxyz_to_cijk(lp, dh, cxyz, cijk);
  general_cijk_to_grid(border_mask, lp, zetp, dh, dh_inv, rp, npts_global,
                       npts_local, shift_local, border_width, radius, cijk,
                       grid);
#else
  // integrate
  general_cijk_to_grid(border_mask, lp, zetp, dh, dh_inv, rp, npts_global,
                       npts_local, shift_local, border_width, radius, cijk,
                       grid);
  general_cxyz_to_cijk(lp, dh, cxyz, cijk);
#endif
}

/*******************************************************************************
 * \brief Collocates coefficients C_xyz onto the grid.
 * \author Ole Schuett
 ******************************************************************************/
static inline void
cxyz_to_grid(const bool orthorhombic, const int border_mask, const int lp,
             const double zetp, const double dh[3][3],
             const double dh_inv[3][3], const double rp[3],
             const int npts_global[3], const int npts_local[3],
             const int shift_local[3], const int border_width[3],
             const double radius, GRID_CONST_WHEN_COLLOCATE double *cxyz,
             GRID_CONST_WHEN_INTEGRATE double *grid) {

  enum grid_library_kernel k;
  if (orthorhombic && border_mask == 0) {
    k = (GRID_DO_COLLOCATE) ? GRID_COLLOCATE_ORTHO : GRID_INTEGRATE_ORTHO;
    ortho_cxyz_to_grid(lp, zetp, dh, dh_inv, rp, npts_global, npts_local,
                       shift_local, radius, cxyz, grid);
  } else {
    k = (GRID_DO_COLLOCATE) ? GRID_COLLOCATE_GENERAL : GRID_INTEGRATE_GENERAL;
    general_cxyz_to_grid(border_mask, lp, zetp, dh, dh_inv, rp, npts_global,
                         npts_local, shift_local, border_width, radius, cxyz,
                         grid);
  }
  grid_library_counter_add(lp, GRID_BACKEND_CPU, k, 1);
}

/*******************************************************************************
 * \brief Transforms coefficients C_ab into C_xyz. All rows along x have the
 *        length nx > la_max + lb_max, which is known at compile time for the
 *        common cases, such that the innermost loops become vector operations.
 * \author Ole Schuett
 ******************************************************************************/
static inline void __attribute__((always_inline))
cab_to_cxyz_low(const int nx, const int la_max, const int la_min,
                const int lb_max, const int lb_min, const double prefactor,
                const double ra[3], const double rb[3], const double rp[3],
                const int cab_stride, GRID_CONST_WHEN_COLLOCATE double *cab,
                GRID_CONST_WHEN_INTEGRATE double *cxyz) {

  // Computes the polynomial expansion coefficients:
  //     (x-a)**lxa (x-b)**lxb -> sum_{ls} alpha(ls,lxa,lxb,1)*(x-p)**ls
  const int lp = la_max + lb_max;
  const int lp1 = lp + 1;
  double alpha[3][lb_max + 1][la_max + 1][nx];
  memset(alpha, 0, sizeof(alpha));

  for (int i = 0; i < 3; i++) {
    const double drpa = rp[i] - ra[i];
    const double drpb = rp[i] - rb[i];
    alpha[i][0][0][0] = 1.0;
    for (int lxa = 1; lxa <= la_max; lxa++) {
      alpha[i][0][lxa][0] = drpa * alpha[i][0][lxa - 1][0];
      for (int k = 1; k < lxa; k++) {
        alpha[i][0][lxa][k] =
            alpha[i][0][lxa - 1][k - 1] + drpa * alpha[i][0][lxa - 1][k];
      }
      alpha[i][0][lxa][lxa] = 1.0;
    }
    for (int lxb = 1; lxb <= lb_max; lxb++) {
      for (int lxa = 0; lxa <= la_max; lxa++) {
        const int n = lxa + lxb;
        alpha[i][lxb][lxa][0] = drpb * alpha[i][lxb - 1][lxa][0];
        for (int k = 1; k < n; k++) {
          alpha[i][lxb][lxa][k] =
              alpha[i][lxb - 1][lxa][k - 1] + drpb * alpha[i][lxb - 1][lxa][k];
        }
        alpha[i][lxb][lxa][n] = 1.0;
      }
    }
  }

  //   *** initialise the coefficient matrix, we transform the sum
  //
  // sum_{lxa,lya,lza,lxb,lyb,lzb} P_{lxa,lya,lza,lxb,lyb,lzb} *
  //         (x-a_x)**lxa (y-a_y)**lya (z-a_z)**lza (x-b_x)**lxb (y-a_y)**lya
  //         (z-a_z)**lza
  //
  // into
  //
  // sum_{lxp,lyp,lzp} P_{lxp,lyp,lzp} (x-p_x)**lxp (y-p_y)**lyp (z-p_z)**lzp
  //
  // where p is center of the product gaussian, and lp = la_max + lb_max
  // (current implementation is l**7)
  //
  // Factor the 3D transformation (lxa,lya,lza,lxb,lyb,lzb) <-> (lxp,lyp,lzp)
  // into three separable 1D steps along x, y, z. Elements with a total power
  // above lp are zero and therefore need no special treatment.
  double cube[lp1][lp1][nx]; // C_xyz with padded rows
  double txy[lp1][nx];
  double tx[nx];

#if (GRID_DO_COLLOCATE)
  memset(cube, 0, sizeof(cube));
#else
  for (int lzp = 0; lzp <= lp; lzp++) {
    for (int lyp = 0; lyp <= lp - lzp; lyp++) {
      for (int lxp = 0; lxp < nx; lxp++) {
        cube[lzp][lyp][lxp] =
            (lxp <= lp - lzp - lyp)
                ? prefactor * cxyz[(lzp * lp1 + lyp) * lp1 + lxp]
                : 0.0;
      }
    }
  }
#endif

  for (int lzb = 0; lzb <= lb_max; lzb++) {
    for (int lza = 0; lza <= la_max; lza++) {
      const int lz_max = lza + lzb;
      const int lyp_max = lp - lz_max;
      memset(txy, 0, sizeof(txy));

#if (!GRID_DO_COLLOCATE)
      // integrate
      for (int lzp = 0; lzp <= lz_max; lzp++) {
        const double az = alpha[2][lzb][lza][lzp];
        for (int lyp = 0; lyp <= lyp_max; lyp++) {
#pragma omp simd
          for (int lxp = 0; lxp < nx; lxp++) {
            txy[lyp][lxp] += cube[lzp][lyp][lxp] * az;
          }
        }
      }
#endif

      for (int lyb = 0; lyb <= lb_max - lzb; lyb++) {
        for (int lya = 0; lya <= la_max - lza; lya++) {
          const int ly_max = lya + lyb;
          const int lxb_min = imax(lb_min - lzb - lyb, 0);
          const int lxa_min = imax(la_min - lza - lya, 0);
          const int lxb_max = lb_max - lzb - lyb;
          const int lxa_max = la_max - lza - lya;
          memset(tx, 0, sizeof(tx));

#if (GRID_DO_COLLOCATE)
          // collocate
          for (int lxb = lxb_min; lxb <= lxb_max; lxb++) {
            const int jco = coset(lxb, lyb, lzb);
            for (int lxa = lxa_min; lxa <= lxa_max; lxa++) {
              const int ico = coset(lxa, lya, lza);
              const int cab_index = jco * cab_stride + ico; // [jco, ico]
              const double cab_val = cab[cab_index] * prefactor;
#pragma omp simd
              for (int lxp = 0; lxp < nx; lxp++) {
                tx[lxp] += cab_val * alpha[0][lxb][lxa][lxp];
              }
            }
          }
          for (int lyp = 0; lyp <= ly_max; lyp++) {
            const double ay = alpha[1][lyb][lya][lyp];
#pragma omp simd
            for (int lxp = 0; lxp < nx; lxp++) {
              txy[lyp][lxp] += tx[lxp] * ay;
            }
          }
#else
          // integrate
          for (int lyp = 0; lyp <= ly_max; lyp++) {
            const double ay = alpha[1][lyb][lya][lyp];
#pragma omp simd
            for (int lxp = 0; lxp < nx; lxp++) {
              tx[lxp] += txy[lyp][lxp] * ay;
            }
          }
          for (int lxb = lxb_min; lxb <= lxb_max; lxb++) {
            const int jco = coset(lxb, lyb, lzb);
            for (int lxa = lxa_min; lxa <= lxa_max; lxa++) {
              const int ico = coset(lxa, lya, lza);
              const int cab_index = jco * cab_stride + ico; // [jco, ico]
              double sum_x = 0.0;
              for (int lxp = 0; lxp <= lxa + lxb; lxp++) {
                sum_x += tx[lxp] * alpha[0][lxb][lxa][lxp];
              }
              cab[cab_index] += sum_x;
            }
          }
#endif
        }
      }

#if (GRID_DO_COLLOCATE)
      // collocate
      for (int lzp = 0; lzp <= lz_max; lzp++) {
        const double az = alpha[2][lzb][lza][lzp];
        for (int lyp = 0; lyp <= lyp_max; lyp++) {
#pragma omp simd
          for (int lxp = 0; lxp < nx; lxp++) {
            cube[lzp][lyp][lxp] += txy[lyp][lxp] * az;
          }
        }
      }
#endif
    }
  }

#if (GRID_DO_COLLOCATE)
  for (int lzp = 0; lzp <= lp; lzp++) {
    for (int lyp = 0; lyp <= lp - lzp; lyp++) {
      for (int lxp = 0; lxp <= lp - lzp - lyp; lxp++) {
        cxyz[(lzp * lp1 + lyp) * lp1 + lxp] += cube[lzp][lyp][lxp];
      }
    }
  }
#endif
}

/*******************************************************************************
 * \brief Transforms coefficients C_ab into C_xyz.
 * \author Ole Schuett
 ******************************************************************************/
static inline void cab_to_cxyz(const int la_max, const int la_min,
                               const int lb_max, const int lb_min,
                               const double prefactor, const double ra[3],
                               const double rb[3], const double rp[3],
                               const int cab_stride,
                               GRID_CONST_WHEN_COLLOCATE double *cab,
                               GRID_CONST_WHEN_INTEGRATE double *cxyz) {

  const int lp = la_max + lb_max;
  if (lp < 4) {
    cab_to_cxyz_low(4, la_max, la_min, lb_max, lb_min, prefactor, ra, rb, rp,
                    cab_stride, cab, cxyz);
  } else if (lp < 8) {
    cab_to_cxyz_low(8, la_max, la_min, lb_max, lb_min, prefactor, ra, rb, rp,
                    cab_stride, cab, cxyz);
  } else {
    cab_to_cxyz_low(lp + 1, la_max, la_min, lb_max, lb_min, prefactor, ra, rb,
                    rp, cab_stride, cab, cxyz);
  }
}

/*******************************************************************************
 * \brief Collocates coefficients C_ab onto the grid.
 * \author Ole Schuett
 ******************************************************************************/
static inline void
cab_to_grid(const bool orthorhombic, const int border_mask, const int la_max,
            const int la_min, const int lb_max, const int lb_min,
            const double zeta, const double zetb, const double rscale,
            const double dh[3][3], const double dh_inv[3][3],
            const double ra[3], const double rab[3], const int npts_global[3],
            const int npts_local[3], const int shift_local[3],
            const int border_width[3], const double radius,
            const int cab_stride, GRID_CONST_WHEN_COLLOCATE double *cab,
            GRID_CONST_WHEN_INTEGRATE double *grid) {

  // Check if radius is too small to be mapped onto grid of given resolution.
  double dh_max = 0.0;
  for (int i = 0; i < 3; i++) {
    for (int j = 0; j < 3; j++) {
      dh_max = fmax(dh_max, fabs(dh[i][j]));
    }
  }
  if (2.0 * radius < dh_max) {
    return;
  }

  const double zetp = zeta + zetb;
  const double f = zetb / zetp;
  const double rab2 = rab[0] * rab[0] + rab[1] * rab[1] + rab[2] * rab[2];
  const double prefactor = rscale * exp(-zeta * f * rab2);
  double rp[3], rb[3];
  for (int i = 0; i < 3; i++) {
    rp[i] = ra[i] + f * rab[i];
    rb[i] = ra[i] + rab[i];
  }

  const int lp = la_max + lb_max;
  const size_t cxyz_size = (lp + 1) * (lp + 1) * (lp + 1);
  double cxyz[cxyz_size];
  memset(cxyz, 0, cxyz_size * sizeof(double));

#if (GRID_DO_COLLOCATE)
  // collocate
  cab_to_cxyz(la_max, la_min, lb_max, lb_min, prefactor, ra, rb, rp, cab_stride,
              cab, cxyz);
  cxyz_to_grid(orthorhombic, border_mask, lp, zetp, dh, dh_inv, rp, npts_global,
               npts_local, shift_local, border_width, radius, cxyz, grid);
#else
  // integrate
  cxyz_to_grid(orthorhombic, border_mask, lp, zetp, dh, dh_inv, rp, npts_global,
               npts_local, shift_local, border_width, radius, cxyz, grid);
  cab_to_cxyz(la_max, la_min, lb_max, lb_min, prefactor, ra, rb, rp, cab_stride,
              cab, cxyz);
#endif
}

// EOF
