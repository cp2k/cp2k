/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2027 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: GPL-2.0-or-later                                 */
/*----------------------------------------------------------------------------*/

#ifndef RI_RS_DLP_COMMON_H
#define RI_RS_DLP_COMMON_H

#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#if defined(__CUDACC__) || defined(__HIPCC__)
#define DLP_HOST_DEVICE __host__ __device__
#else
#define DLP_HOST_DEVICE
#endif

// The derivative path keeps coefficients, basis tables and row maps read-only
// across all workers. C descriptors mirror ri_rs_dlp_gpu.F.
typedef struct {
  int workers, nl, ng, nimages;
  size_t budget, na, nb;
  double factor, threshold;
  const double *ao, *grad, *ri;
} DerivativeConfig;

// Nonzero Cartesian monomials of an AO, or a primitive row of the RI
// transformation. table indexes a Gaussian (AO) or the radial moments (RI).
typedef struct {
  int power[3];
  size_t table;
  double alpha, weight;
} Term;

typedef struct {
  int nao, np, nraw, nterms, nodes, stride;
  size_t nmoments;
  double cutoff, bound, decay, omega;
  int *first;
  Term *ao, *ri;
  double *nodes_x, *moments, *transform;
} Basis;

// One column of offsets per image. A negative offset denotes an absent row.
typedef struct {
  int count, first;
  const double *centers;
  const int *offsets;
} ImageSet;

typedef struct {
  double center[3];
  int force;
  const int *rows;
} Image;

typedef struct {
  int npoints;
  double center[3], radius;
  const double *points;
} Cube;

// Only nonempty images enter the packed lists. The force numbers still
// refer to the original AO and RI images, followed by the grid rows.
typedef struct Atom {
  Basis basis;
  int first_ao, first_ri, end;
  int *rows;
  double *exponents;
  int nexp;
  struct Atom *next;
} Atom;

typedef struct {
  DerivativeConfig config;
  Atom *atoms, *last;
  Image *images;
  int count, capacity, nao, np, nraw, nexp;
  void *device;
} Coefficients;

typedef enum { DLP_FIELD, DLP_POTENTIAL, DLP_ADJOINT } Stage;

// The index list travels by value with the kernel arguments. The host can
// select the next panel immediately, even on an asynchronous stream.
enum { DLP_BATCH = 16 };

typedef struct {
  int nl, ng, count, first;
  int selected[DLP_BATCH];
  double factor, threshold;
  const double *ao, *grad_ao, *ri;
  const Image *images;
  const Basis *basis;
  Cube cube;
  const double *points;
  double *a, *b, *products;
  double *f, *grad, *u, *terms;
  double *forces, *grid, *row_max;
  double *peak, *scale;
} View;

typedef struct Worker {
  const Coefficients *coeff;
  View v;
  int width;
  double *peak;
  void (*contract)(struct Worker *, Stage, const Atom *, bool);
  void (*screen)(struct Worker *);
  void (*weight)(struct Worker *);
  void (*finish)(struct Worker *, double *);
} Worker;

#ifdef __cplusplus
extern "C" {
#endif
void *ri_rs_dlp_upload(const Coefficients *coeff);
void ri_rs_dlp_release(void *device);
Worker *ri_rs_dlp_gpu_worker(const Coefficients *coeff);
#ifdef __cplusplus
}
#endif

// Each column holds ng values followed by 3*ng gradients. The adjoint
// reads only the values, retaining the leading dimension of 4*ng.
typedef void (*DlpGemm)(void *, char, char, int, int, int, const double *, int,
                        const double *, int, double *, int, bool);

static inline void contract_ao(const View *v, Stage stage, int k, bool add,
                               DlpGemm gemm, void *handle) {
  const int ng = v->ng, nl = v->nl;
  if (stage == DLP_FIELD) {
    gemm(handle, 'N', 'T', 4 * ng, nl, k, v->a, 4 * ng, v->b, nl, v->products,
         4 * ng, add);
  } else {
    // Y = K phi(l), then overwrite the gathered rows by X = K^T phi(g).
    gemm(handle, 'N', 'N', ng, k, nl, v->u, ng, v->b, nl, v->products, ng,
         false);
    gemm(handle, 'T', 'N', nl, k, ng, v->u, ng, v->a, 4 * ng, v->b, nl, false);
  }
}

static inline DLP_HOST_DEVICE double
relative_position(const double *point, const double *center, double *r) {
  double r2 = 0;
  for (int d = 0; d < 3; ++d) {
    r[d] = point[d] - center[d];
    r2 += r[d] * r[d];
  }
  return r2;
}

static inline DLP_HOST_DEVICE double power(double x, int n) {
  double value = 1;
  for (int i = 0; i < n; ++i)
    value *= x;
  return value;
}

static inline DLP_HOST_DEVICE double monomial(const Term *t, const double *r,
                                              int deriv) {
  double p = 1;
  for (int d = 0; d < 3; ++d)
    p *= power(r[d], t->power[d] - (d == deriv));
  return p;
}

// All backends use the same Cartesian contraction and cutoff.
static inline DLP_HOST_DEVICE void evaluate_ao(const View *v,
                                               const Basis *basis, int j,
                                               int mu, int g,
                                               const double *gaussians) {
  const int id = v->selected[j];
  double r[3], value = 0, grad[3] = {0};
  const double r2 = g < v->cube.npoints
                        ? relative_position(v->points + 3 * (size_t)g,
                                            v->images[id].center, r)
                        : 0;
  if (g < v->cube.npoints && r2 <= basis->cutoff) {
    for (int k = basis->first[mu]; k < basis->first[mu + 1]; ++k) {
      const Term *t = &basis->ao[k];
      const double p = monomial(t, r, -1);
      const double e = gaussians ? gaussians[(size_t)t->table * v->ng + g]
                                 : exp(-t->alpha * r2);
      value += t->weight * p * e;
      for (int d = 0; d < 3; ++d) {
        const double dp = t->power[d] ? t->power[d] * monomial(t, r, d) : 0;
        grad[d] += t->weight * e * (dp - 2 * t->alpha * r[d] * p);
      }
    }
  }
  double *column = v->a + 4 * (size_t)v->ng * ((size_t)j * basis->nao + mu);
  column[g] = value;
  for (int d = 0; d < 3; ++d)
    column[v->ng + 3 * (size_t)g + d] = grad[d];
}

// Positive series for the Boys function in the small-x region. Needed
// only when the rank's radial table budget does not cover this region.
static inline DLP_HOST_DEVICE double boys(int l, double x) {
  double term = 1.0 / (2 * l + 1), sum = term;
  for (int i = 2 * l + 3; term > 1.e-16 * sum; i += 2) {
    term *= 2 * x / i;
    sum += term;
  }
  return exp(-x) * sum;
}

// Same nearest-node, sixth-order moment expansion as
// evaluate_short_radial_table. Beyond the table the upward recurrence is stable
// for x >= 2*l+8.
static inline DLP_HOST_DEVICE double radial(const Basis *b, const Term *t,
                                            double r2) {
  const double x = t->alpha * r2;
  const int l = t->power[0] + t->power[1] + t->power[2];
  int lo = 0, hi = b->nodes - 1;
  if (b->nodes && x <= b->nodes_x[hi]) {
    while (hi - lo > 1) {
      const int mid = lo + (hi - lo) / 2;
      if (x < b->nodes_x[mid])
        hi = mid;
      else
        lo = mid;
    }
    const int ix = b->nodes_x[hi] - x < x - b->nodes_x[lo] ? hi : lo;
    const double dx = b->nodes_x[ix] - x;
    const double *table = b->moments + t->table + (size_t)b->stride * ix + l;
    double value = table[6];
    for (int k = 5; k >= 0; --k)
      value = table[k] + dx * value * (1.0 / (k + 1));
    return value;
  }
  const double pi = 3.14159265358979323846;
  const double ratio = b->omega * b->omega / (t->alpha + b->omega * b->omega);
  const double scale = 2 * pi / t->alpha;
  double p = sqrt(ratio);
  if (x < 2 * l + 8)
    return scale * (boys(l, x) - p * power(ratio, l) * boys(l, ratio * x));
  const double root = sqrt(x);
  double value = scale * sqrt(pi) / (2 * root) * (erfc(p * root) - erfc(root));
  const double upper = exp(-x), lower = exp(-ratio * x);
  for (int k = 1; k <= l; ++k) {
    value = ((2 * k - 1) * value + scale * (p * lower - upper)) / (2 * x);
    p *= ratio;
  }
  return value;
}

static inline DLP_HOST_DEVICE double screen_ri(const View *v, const Basis *b,
                                               int id, double peak) {
  double r[3];
  const double r2 = relative_position(v->cube.center, v->images[id].center, r);
  const double d = fmax(0.0, sqrt(r2) - v->cube.radius);
  const double scale = b->bound * exp(-b->decay * d * d);
  v->scale[id] = scale;
  return peak * scale > v->threshold ? peak * b->bound : 0;
}

static inline DLP_HOST_DEVICE bool
ri_point(const View *v, const Basis *b, int id, int g, double *r, double *r2) {
  if (g >= v->cube.npoints)
    return false;
  *r2 = relative_position(v->points + 3 * (size_t)g, v->images[id].center, r);
  return v->peak[id] * exp(-b->decay * *r2) > v->threshold;
}

static inline DLP_HOST_DEVICE double evaluate_ri(const Term *t, const double *r,
                                                 double moment) {
  return moment * monomial(t, r, -1);
}

static inline DLP_HOST_DEVICE void gather_row(const View *v, int j, int k,
                                              size_t i, bool ao) {
  const int id = v->selected[j];
  const int l = i % v->nl, offset = v->images[id].rows[l];
  const bool active = ao || v->row_max[l] * v->scale[id] > v->threshold;
  v->b[(size_t)j * k * v->nl + i] =
      offset >= 0 && active ? (ao ? v->ao : v->ri)[(size_t)offset + i / v->nl]
                            : 0;
}

static inline DLP_HOST_DEVICE double weight_gradient(const View *v, int l,
                                                     int g) {
  const double *column = v->products + 4 * (size_t)l * v->ng;
  const size_t i = (size_t)l * v->ng + g;
  v->f[i] = v->factor * column[g];
  v->u[i] = 0;
  for (int d = 0; d < 3; ++d)
    v->grad[3 * i + d] = v->f[i] * column[v->ng + 3 * (size_t)g + d];
  return column[g] * column[g];
}

static inline DLP_HOST_DEVICE void grid_terms(const View *v, int j, int k,
                                              int l, int row) {
  const int id = v->selected[j];
  const int offset = v->images[id].rows[row];
  double term[3] = {0};
  if (offset >= 0) {
    for (int mu = 0; mu < k; ++mu) {
      const double x = v->b[((size_t)j * k + mu) * v->nl + l];
      for (int d = 0; d < 3; ++d)
        term[d] += x * v->grad_ao[3 * ((size_t)offset + mu) + d];
    }
  }
  for (int d = 0; d < 3; ++d) {
    v->grid[3 * (size_t)row + d] += term[d];
    v->terms[3 * ((size_t)j * v->nl + l) + d] = term[d];
  }
}

// The image centre receives both the opposite grid term and -grad(phi).Y.
static inline DLP_HOST_DEVICE double
centre_terms(const View *v, int j, size_t n, int d, size_t start, size_t step) {
  double sum = 0;
  for (size_t i = start; i < n; i += step) {
    const int g = i % v->ng;
    const size_t q = (size_t)j * n + i;
    sum += v->products[q] * v->a[4 * (q - g) + v->ng + 3 * (size_t)g + d];
  }
  for (size_t l = start; l < (size_t)v->nl; l += step)
    sum += v->terms[3 * ((size_t)j * v->nl + l) + d];

  return sum;
}
#undef DLP_HOST_DEVICE

#endif
