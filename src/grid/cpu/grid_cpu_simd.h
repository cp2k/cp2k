/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2026 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: BSD-3-Clause                                     */
/*----------------------------------------------------------------------------*/

#ifndef GRID_CPU_SIMD_H
#define GRID_CPU_SIMD_H

/*******************************************************************************
 * \brief Thin layer over the AVX-512 and AVX2 intrinsics, which are needed by
 *        general_cijk_to_grid_simd. GRID_SIMD_WIDTH is the number of doubles
 *        per vector and remains undefined when neither of the two is available.
 ******************************************************************************/

#if defined(__AVX512F__) && defined(__AVX512DQ__)
#include <immintrin.h>
#include <stddef.h>

#define GRID_SIMD_WIDTH 8
typedef __m512d simd_t;
typedef __mmask8 simd_mask_t;

static inline simd_t simd_set1(const double a) { return _mm512_set1_pd(a); }
static inline simd_t simd_load(const double *p) { return _mm512_load_pd(p); }
static inline void simd_store(double *p, const simd_t a) {
  _mm512_store_pd(p, a);
}
static inline simd_t simd_add(const simd_t a, const simd_t b) {
  return _mm512_add_pd(a, b);
}
static inline simd_t simd_sub(const simd_t a, const simd_t b) {
  return _mm512_sub_pd(a, b);
}
static inline simd_t simd_mul(const simd_t a, const simd_t b) {
  return _mm512_mul_pd(a, b);
}
// Returns a * b + c.
static inline simd_t simd_fmadd(const simd_t a, const simd_t b,
                                const simd_t c) {
  return _mm512_fmadd_pd(a, b, c);
}
static inline simd_t simd_min(const simd_t a, const simd_t b) {
  return _mm512_min_pd(a, b);
}
static inline simd_t simd_max(const simd_t a, const simd_t b) {
  return _mm512_max_pd(a, b);
}
static inline simd_t simd_sqrt(const simd_t a) { return _mm512_sqrt_pd(a); }
static inline double simd_sum(const simd_t a) {
  return _mm512_reduce_add_pd(a);
}
// Selects the lanes from first to last.
static inline simd_mask_t simd_mask_lanes(const int first, const int last) {
  return (simd_mask_t)((0xff << first) & (0xff >> (7 - last)));
}
// Selects the lanes with a <= 0.
static inline simd_mask_t simd_mask_not_positive(const simd_t a) {
  return _mm512_cmp_pd_mask(a, _mm512_setzero_pd(), _CMP_LE_OQ);
}
static inline simd_mask_t simd_mask_and(const simd_mask_t a,
                                        const simd_mask_t b) {
  return (simd_mask_t)(a & b);
}
// Returns a for lanes with b >= 0 and otherwise c.
static inline simd_t simd_select_ge0(const simd_t b, const simd_t a,
                                     const simd_t c) {
  const simd_mask_t m = _mm512_cmp_pd_mask(b, _mm512_setzero_pd(), _CMP_GE_OQ);
  return _mm512_mask_blend_pd(m, c, a);
}
// Loads the selected lanes from array[index:index+7], the others are zero.
static inline simd_t simd_masked_load(const simd_mask_t mask,
                                      const double *array,
                                      const ptrdiff_t index) {
  return _mm512_maskz_loadu_pd(mask, array + index);
}
// Like simd_masked_load, but the other lanes are taken from a.
static inline simd_t simd_masked_merge(const simd_t a, const simd_mask_t mask,
                                       const double *array,
                                       const ptrdiff_t index) {
  return _mm512_mask_loadu_pd(a, mask, array + index);
}
// Adds the selected lanes of a to array[index:index+7].
static inline void simd_masked_add(double *array, const ptrdiff_t index,
                                   const ptrdiff_t size, const simd_mask_t mask,
                                   const simd_t a) {
  (void)size; // masked-out lanes are never touched
  const simd_t b = _mm512_maskz_loadu_pd(mask, array + index);
  _mm512_mask_storeu_pd(array + index, mask, _mm512_add_pd(a, b));
}

#elif defined(__AVX2__) && defined(__FMA__)
#include <immintrin.h>
#include <stddef.h>

#define GRID_SIMD_WIDTH 4
typedef __m256d simd_t;
typedef __m256d simd_mask_t; // all bits set in the selected lanes

static inline simd_t simd_set1(const double a) { return _mm256_set1_pd(a); }
static inline simd_t simd_load(const double *p) { return _mm256_load_pd(p); }
static inline void simd_store(double *p, const simd_t a) {
  _mm256_store_pd(p, a);
}
static inline simd_t simd_add(const simd_t a, const simd_t b) {
  return _mm256_add_pd(a, b);
}
static inline simd_t simd_sub(const simd_t a, const simd_t b) {
  return _mm256_sub_pd(a, b);
}
static inline simd_t simd_mul(const simd_t a, const simd_t b) {
  return _mm256_mul_pd(a, b);
}
// Returns a * b + c.
static inline simd_t simd_fmadd(const simd_t a, const simd_t b,
                                const simd_t c) {
  return _mm256_fmadd_pd(a, b, c);
}
static inline simd_t simd_min(const simd_t a, const simd_t b) {
  return _mm256_min_pd(a, b);
}
static inline simd_t simd_max(const simd_t a, const simd_t b) {
  return _mm256_max_pd(a, b);
}
static inline simd_t simd_sqrt(const simd_t a) { return _mm256_sqrt_pd(a); }
static inline double simd_sum(const simd_t a) {
  const __m128d b =
      _mm_add_pd(_mm256_castpd256_pd128(a), _mm256_extractf128_pd(a, 1));
  return _mm_cvtsd_f64(_mm_add_sd(b, _mm_unpackhi_pd(b, b)));
}
// Selects the lanes from first to last.
static inline simd_mask_t simd_mask_lanes(const int first, const int last) {
  const simd_t lanes = _mm256_set_pd(3.0, 2.0, 1.0, 0.0);
  return _mm256_and_pd(_mm256_cmp_pd(lanes, simd_set1(first), _CMP_GE_OQ),
                       _mm256_cmp_pd(lanes, simd_set1(last), _CMP_LE_OQ));
}
// Selects the lanes with a <= 0.
static inline simd_mask_t simd_mask_not_positive(const simd_t a) {
  return _mm256_cmp_pd(a, _mm256_setzero_pd(), _CMP_LE_OQ);
}
static inline simd_mask_t simd_mask_and(const simd_mask_t a,
                                        const simd_mask_t b) {
  return _mm256_and_pd(a, b);
}
// Returns a for lanes with b >= 0 and otherwise c.
static inline simd_t simd_select_ge0(const simd_t b, const simd_t a,
                                     const simd_t c) {
  return _mm256_blendv_pd(c, a,
                          _mm256_cmp_pd(b, _mm256_setzero_pd(), _CMP_GE_OQ));
}
// Loads the selected lanes from array[index:index+3], the others are zero.
static inline simd_t simd_masked_load(const simd_mask_t mask,
                                      const double *array,
                                      const ptrdiff_t index) {
  return _mm256_maskload_pd(array + index, _mm256_castpd_si256(mask));
}
// Like simd_masked_load, but the other lanes are taken from a, which has to be
// zero in the selected lanes.
static inline simd_t simd_masked_merge(const simd_t a, const simd_mask_t mask,
                                       const double *array,
                                       const ptrdiff_t index) {
  return _mm256_or_pd(a, simd_masked_load(mask, array, index));
}
// Adds the selected lanes of a to array[index:index+3].
static inline void simd_masked_add(double *array, const ptrdiff_t index,
                                   const ptrdiff_t size, const simd_mask_t mask,
                                   const simd_t a) {
  double *const p = array + index;
  if (0 <= index && index + 4 <= size) {
    // Masked stores are slow on many processors.
    _mm256_storeu_pd(p,
                     _mm256_add_pd(_mm256_loadu_pd(p), _mm256_and_pd(mask, a)));
  } else {
    const __m256i m = _mm256_castpd_si256(mask);
    _mm256_maskstore_pd(p, m, _mm256_add_pd(_mm256_maskload_pd(p, m), a));
  }
}
#endif

#endif

// EOF
