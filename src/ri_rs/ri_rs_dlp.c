/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2027 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: GPL-2.0-or-later                                 */
/*----------------------------------------------------------------------------*/

#include "ri_rs_dlp_common.h"
#include <limits.h>
#include <stdlib.h>
#include <string.h>

// Use the same BLAS interface as dbm_multiply_cpu.c and grid_cpu_task_list.c.
void dgemm_(const char *transa, const char *transb, const int *m, const int *n,
            const int *k, const double *alpha, const double *a, const int *lda,
            const double *b, const int *ldb, const double *beta, double *c,
            const int *ldc);

static void gemm(void *handle, char ta, char tb, int m, int n, int k,
                 const double *a, int lda, const double *b, int ldb, double *c,
                 int ldc, bool add) {
  (void)handle;
  const double one = 1, beta = add ? 1 : 0;
  dgemm_(&ta, &tb, &m, &n, &k, &one, a, &lda, b, &ldb, &beta, c, &ldc);
}

static size_t max_size(size_t a, size_t b) { return a > b ? a : b; }

static void *allocate(size_t m, size_t n, size_t bytes) {
  if (!n || m > SIZE_MAX / bytes / n)
    return NULL;
  return malloc(m * n * bytes);
}

Coefficients *ri_rs_dlp_coefficients(const DerivativeConfig *config) {
  // The leading dimension of a stacked AO column must fit a BLAS integer.
  if (config->ng <= 0 || config->ng > INT_MAX / 4 || config->nl <= 0 ||
      config->workers <= 0 || config->nimages > INT_MAX - config->nl ||
      config->nimages < 0 || config->na > SIZE_MAX / (3 * sizeof(double)) ||
      config->nb > SIZE_MAX / sizeof(double) ||
      (size_t)config->nimages + config->nl > SIZE_MAX / (3 * sizeof(double)))
    return NULL;
  Coefficients *s = calloc(1, sizeof(*s));
  if (s)
    s->config = *config;
  return s;
}

static void free_atom(Atom *atom) {
  free(atom->rows);
  free(atom->exponents);
  free(atom->basis.first);
  free(atom->basis.ao);
  free(atom->basis.ri);
  free(atom);
}

// Count only images with at least one coefficient. On the second pass,
// copy those columns in lattice order, preserving the original force index.
static int pack_images(const ImageSet *set, size_t nl, Image *images,
                       int *rows) {
  int count = 0;
  for (int i = 0; i < set->count; ++i) {
    const int *column = set->offsets + nl * i;
    size_t l = 0;
    while (l < nl && column[l] < 0)
      ++l;
    if (l == nl)
      continue;
    if (images) {
      Image *image = images + count;
      memcpy(image->center, set->centers + 3 * (size_t)i,
             sizeof(image->center));
      image->force = set->first + i;
      image->rows = memcpy(rows + nl * count, column, nl * sizeof(int));
    }
    ++count;
  }
  return count;
}

static bool reserve_images(Coefficients *s, int n) {
  if (n <= s->capacity)
    return true;
  const int limit = s->config.nimages;
  const int capacity =
      s->capacity > limit / 2 ? limit : (int)max_size(n, 2 * s->capacity);
  if ((size_t)capacity > SIZE_MAX / sizeof(Image))
    return false;
  Image *images = realloc(s->images, (size_t)capacity * sizeof(Image));
  if (!images)
    return false;
  s->images = images;
  s->capacity = capacity;
  return true;
}

// Fortran retains the packed coefficients and radial tables across OpenMP.
// The primitive descriptors and image maps are temporary and must be copied.
bool ri_rs_dlp_basis(Coefficients *s, const Basis *host, const ImageSet *ao,
                     const ImageSet *ri) {
  const size_t nl = s->config.nl;
  const int remaining = s->config.nimages - s->count;
  if (ao->first < 0 || ri->first < 0 || ao->count < 0 || ri->count < 0 ||
      host->nao < 0 || host->np < 0 || host->nraw < 0 || host->nterms < 0 ||
      (size_t)host->nao > SIZE_MAX / 4 ||
      ao->count > s->config.nimages - ao->first ||
      ri->count > s->config.nimages - ri->first ||
      max_size(ao->count, ri->count) > SIZE_MAX / sizeof(int) / nl)
    return false;
  const int na = pack_images(ao, nl, NULL, NULL);
  const int nr = pack_images(ri, nl, NULL, NULL);
  if (!na && !nr)
    return true;
  if (na > remaining || nr > remaining - na ||
      !reserve_images(s, s->count + na + nr))
    return false;
  Atom *atom = calloc(1, sizeof(*atom));
  if (!atom)
    return false;
  Basis *b = &atom->basis;
  *b = *host;
  const size_t nfirst = (size_t)b->nao + 1;
  b->first = allocate(nfirst, 1, sizeof(int));
  b->ao = allocate(b->nterms, 1, sizeof(Term));
  b->ri = allocate(b->nraw, 1, sizeof(Term));
  atom->exponents = allocate(b->nterms, 1, sizeof(double));
  atom->rows = allocate(na + nr, nl, sizeof(int));
  if (!b->first || (!b->ao && b->nterms) || (!b->ri && b->nraw) ||
      (!atom->exponents && b->nterms) || !atom->rows) {
    free_atom(atom);
    return false;
  }
  memcpy(b->first, host->first, nfirst * sizeof(int));
  if (b->nraw)
    memcpy(b->ri, host->ri, (size_t)b->nraw * sizeof(Term));
  for (int i = 0; i < b->nterms; ++i) {
    Term *t = b->ao + i;
    *t = host->ao[i];
    int j = 0;
    while (j < atom->nexp && atom->exponents[j] != t->alpha)
      ++j;
    if (j == atom->nexp)
      atom->exponents[atom->nexp++] = t->alpha;
    t->table = j;
  }
  atom->first_ao = s->count;
  atom->first_ri = s->count + na;
  atom->end = atom->first_ri + nr;
  pack_images(ao, nl, s->images + s->count, atom->rows);
  pack_images(ri, nl, s->images + atom->first_ri, atom->rows + nl * na);
  if (s->last)
    s->last->next = atom;
  else
    s->atoms = atom;
  s->last = atom;
  s->count = atom->end;
  s->nao = max_size(s->nao, b->nao);
  s->np = max_size(s->np, b->np);
  s->nraw = max_size(s->nraw, b->nraw);
  s->nexp = max_size(s->nexp, atom->nexp);
  return true;
}

void ri_rs_dlp_ready(Coefficients *s) {
#if defined(__OFFLOAD_GEMM) &&                                                 \
    (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
  if (s->config.budget && s->count)
    s->device = ri_rs_dlp_upload(s);
#else
  (void)s;
#endif
}

void ri_rs_dlp_free_coefficients(Coefficients *s) {
  if (!s)
    return;
#if defined(__OFFLOAD_GEMM) &&                                                 \
    (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
  if (s->device)
    ri_rs_dlp_release(s->device);
#endif
  while (s->atoms) {
    Atom *atom = s->atoms;
    s->atoms = atom->next;
    free_atom(atom);
  }
  free(s->images);
  free(s);
}

// One image per CPU panel. Compact both RI points and lattice rows.
typedef struct {
  Worker worker;
  int *points, *rows;
  double *gaussians;
} HostWorker;

static void host_screen(Worker *w) {
  View *v = &w->v;
  for (int l = 0; l < v->nl; ++l) {
    double peak = 0;
    for (int g = 0; g < v->ng; ++g) {
      const double f2 = weight_gradient(v, l, g);
      if (f2 > peak)
        peak = f2;
    }
    v->row_max[l] = peak;
  }
  for (const Atom *atom = w->coeff->atoms; atom; atom = atom->next) {
    for (int id = atom->first_ri; id < atom->end; ++id) {
      double peak = 0;
      for (int l = 0; l < v->nl; ++l)
        if (v->images[id].rows[l] >= 0 && v->row_max[l] > peak)
          peak = v->row_max[l];
      v->peak[id] = screen_ri(v, &atom->basis, id, peak);
    }
  }
}

static void potential(HostWorker *s, const Basis *basis, int id) {
  View *v = &s->worker.v;
  const Image *image = &v->images[id];
  int m = 0, n = 0;
  for (int g = 0; g < v->ng; ++g) {
    double r[3], r2;
    if (!ri_point(v, basis, id, g, r, &r2))
      continue;
    s->points[m] = g;
    // Cartesian components of a primitive shell share a radial moment.
    double moment = 0;
    size_t last = SIZE_MAX;
    for (int i = 0; i < basis->nraw; ++i) {
      const Term *t = &basis->ri[i];
      const size_t key = t->table + t->power[0] + t->power[1] + t->power[2];
      if (key != last || !basis->nodes) {
        moment = radial(basis, t, r2);
        last = key;
      }
      v->products[(size_t)m * basis->nraw + i] = evaluate_ri(t, r, moment);
    }
    ++m;
  }
  if (!m)
    return;
  const int k = basis->np;
  for (int l = 0; l < v->nl; ++l) {
    if (image->rows[l] < 0 || v->row_max[l] * v->scale[id] <= v->threshold)
      continue;
    s->rows[n] = l;
    memcpy(v->b + (size_t)n * k, v->ri + image->rows[l],
           (size_t)k * sizeof(double));
    ++n;
  }
  gemm(NULL, 'T', 'N', m, k, basis->nraw, v->products, basis->nraw,
       basis->transform, basis->nraw, v->a, m, false);
  gemm(NULL, 'N', 'N', m, n, k, v->a, m, v->b, k, v->products, m, false);
  double term[3] = {0};
  for (int l = 0; l < n; ++l) {
    for (int g = 0; g < m; ++g) {
      const size_t i = s->points[g] + (size_t)v->ng * s->rows[l];
      const double x = v->products[g + (size_t)m * l];
      v->u[i] += x;
      for (int d = 0; d < 3; ++d)
        term[d] += v->grad[3 * i + d] * x;
    }
  }
  for (int d = 0; d < 3; ++d)
    v->forces[3 * (size_t)image->force + d] += term[d];
}

static void host_contract(Worker *w, Stage stage, const Atom *atom, bool add) {
  HostWorker *s = (HostWorker *)w;
  View *v = &w->v;
  const Basis *basis = &atom->basis;
  const int id = v->selected[0], k = basis->nao;
  if (stage == DLP_POTENTIAL) {
    potential(s, basis, id);
    return;
  }
  if (stage == DLP_FIELD && !add) {
    v->points = v->cube.points;
    v->ng = v->cube.npoints;
  }
  const Image *image = &v->images[id];
  const size_t ng = v->ng;
  for (int g = 0; g < v->ng; ++g) {
    double r[3];
    const double r2 =
        relative_position(v->points + 3 * (size_t)g, image->center, r);
    if (r2 <= basis->cutoff)
      for (int i = 0; i < atom->nexp; ++i)
        s->gaussians[i * ng + g] = exp(-atom->exponents[i] * r2);
  }
  for (int mu = 0; mu < k; ++mu)
    for (int g = 0; g < v->ng; ++g)
      evaluate_ao(v, basis, 0, mu, g, s->gaussians);
  View panel = *v;
  panel.nl = 0;
  for (int l = 0; l < v->nl; ++l)
    if (image->rows[l] >= 0)
      s->rows[panel.nl++] = l;
  for (int mu = 0; mu < k; ++mu)
    for (int l = 0; l < panel.nl; ++l)
      v->b[(size_t)mu * panel.nl + l] =
          v->ao[(size_t)image->rows[s->rows[l]] + mu];

  // Use f/grad as scratch until screening. In the reverse pass the
  // packed rows of K can follow Y in the product buffer.
  const bool sparse = panel.nl < v->nl;
  if (sparse && stage == DLP_FIELD) {
    panel.products = v->f;
    if (!add)
      memset(v->products, 0, 4 * ng * v->nl * sizeof(double));
  } else if (sparse) {
    panel.u = v->products + ng * k;
    for (int l = 0; l < panel.nl; ++l)
      memcpy(panel.u + ng * l, v->u + ng * s->rows[l], ng * sizeof(double));
  }
  contract_ao(&panel, stage, k, add && !sparse, gemm, NULL);
  if (stage == DLP_ADJOINT) {
    for (int l = 0; l < panel.nl; ++l)
      grid_terms(&panel, 0, k, l, s->rows[l]);
    for (int d = 0; d < 3; ++d)
      v->forces[3 * (size_t)image->force + d] -=
          centre_terms(&panel, 0, ng * k, d, 0, 1);
  } else if (sparse) {
    for (int l = 0; l < panel.nl; ++l)
      for (size_t i = 0; i < 4 * ng; ++i)
        v->products[4 * ng * s->rows[l] + i] += panel.products[4 * ng * l + i];
  }
}

static void host_weight(Worker *w) {
  View *v = &w->v;
  for (size_t i = 0; i < (size_t)v->ng * v->nl; ++i)
    v->u[i] *= v->f[i];
}

static void host_finish(Worker *w, double *terms) {
  HostWorker *s = (HostWorker *)w;
  View *v = &w->v;
  if (terms)
    memcpy(terms, v->forces,
           3 * ((size_t)v->nl + w->coeff->config.nimages) * sizeof(double));
  free(s->points);
  free(s->rows);
  free(s->gaussians);
  free(v->a);
  free(v->b);
  free(v->products);
  free(v->f);
  free(v->u);
  free(v->row_max);
  free(v->peak);
  free(v->scale);
  free(v->terms);
  free(v->forces);
  free(s);
}

static Worker *host_worker(const Coefficients *coeff) {
  HostWorker *s = calloc(1, sizeof(*s));
  if (!s)
    return NULL;
  Worker *w = &s->worker;
  View *v = &w->v;
  const DerivativeConfig *c = &coeff->config;
  const size_t ng = c->ng, nl = c->nl, nao = coeff->nao;
  const size_t columns = max_size(4 * nl, max_size(coeff->nraw, nao + nl));
  const size_t images = max_size(1, coeff->count);
  w->width = 1;
  w->contract = host_contract;
  w->screen = host_screen;
  w->weight = host_weight;
  w->finish = host_finish;
  s->points = allocate(ng, 1, sizeof(int));
  s->rows = allocate(nl, 1, sizeof(int));
  s->gaussians = allocate(ng, max_size(1, coeff->nexp), sizeof(double));
  v->images = coeff->images;
  v->ao = c->ao;
  v->grad_ao = c->grad;
  v->ri = c->ri;
  v->a =
      allocate(ng, max_size(1, max_size(4 * nao, coeff->np)), sizeof(double));
  v->b = allocate(nl, max_size(1, max_size(nao, coeff->np)), sizeof(double));
  v->products = allocate(ng, columns, sizeof(double));
  v->f = allocate(ng, nl, 4 * sizeof(double));
  v->u = allocate(ng, nl, sizeof(double));
  v->row_max = allocate(nl, 1, sizeof(double));
  v->peak = allocate(images, 1, sizeof(double));
  v->scale = allocate(images, 1, sizeof(double));
  v->terms = allocate(nl, 3, sizeof(double));
  v->forces = calloc(nl + c->nimages, 3 * sizeof(double));
  if (!s->points || !s->rows || !s->gaussians || !v->a || !v->b ||
      !v->products || !v->f || !v->u || !v->row_max || !v->peak || !v->scale ||
      !v->terms || !v->forces) {
    host_finish(w, NULL);
    return NULL;
  }
  v->grad = v->f + ng * nl;
  v->grid = v->forces + 3 * (size_t)c->nimages;
  w->peak = v->peak;
  return w;
}

Worker *ri_rs_dlp_derivative(const Coefficients *s, bool *gpu) {
  Worker *w = NULL;
#if defined(__OFFLOAD_GEMM) &&                                                 \
    (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
  if (s->device)
    w = ri_rs_dlp_gpu_worker(s);
#endif
  *gpu = w != NULL;
  if (!w)
    w = host_worker(s);
  if (w) {
    w->coeff = s;
    w->v.nl = s->config.nl;
    w->v.ng = s->config.ng;
    w->v.factor = s->config.factor;
    w->v.threshold = s->config.threshold;
  }
  return w;
}

// Only active centres enter the dense products, in their original order.
static bool visit(Worker *w, Stage stage) {
  View *v = &w->v;
  bool any = false;
  const bool ri = stage == DLP_POTENTIAL;
  for (const Atom *atom = w->coeff->atoms; atom; atom = atom->next) {
    const int begin = ri ? atom->first_ri : atom->first_ao;
    const int end = ri ? atom->end : atom->first_ri;
    v->count = 0;
    for (int i = begin; i < end; ++i) {
      if (ri) {
        if (!w->peak[i])
          continue;
      } else {
        double r[3];
        const double r2 =
            relative_position(w->coeff->images[i].center, v->cube.center, r);
        if (sqrt(r2) > sqrt(atom->basis.cutoff) + v->cube.radius)
          continue;
      }
      v->selected[v->count++] = i;
      if (v->count == w->width) {
        w->contract(w, stage, atom, any);
        v->count = 0;
        any = true;
      }
    }
    if (v->count) {
      w->contract(w, stage, atom, any);
      any = true;
    }
  }
  return any;
}

bool ri_rs_dlp_cube(Worker *w, const Cube *cube) {
  w->v.cube = *cube;
  if (!visit(w, DLP_FIELD))
    return false;
  w->screen(w);
  if (visit(w, DLP_POTENTIAL)) {
    w->weight(w);
    visit(w, DLP_ADJOINT);
  }
  return true;
}

void ri_rs_dlp_derivative_finish(Worker *w, double *terms) {
  w->finish(w, terms);
}
