/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2026 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: MIT                                              */
/*----------------------------------------------------------------------------*/

/*
 *  libgrpp - a library for the evaluation of integrals over
 *            generalized relativistic pseudopotentials.
 *
 *  Copyright (C) 2021-2023 Alexander Oleynichenko
 */
#include <math.h>
#include <stdlib.h>

#include "grpp_utils.h"

inline int int_max2(int x, int y) { return (x > y) ? x : y; }

inline int int_max3(int x, int y, int z) { return int_max2(int_max2(x, y), z); }

double *alloc_zeros_1d(int n) { return (double *)calloc(n, sizeof(double)); }

double **alloc_zeros_2d(int n, int m) {
  double **array = (double **)calloc(n, sizeof(double *));

  for (int i = 0; i < n; i++) {
    array[i] = (double *)calloc(m, sizeof(double));
  }

  return array;
}

void free_2d(double **array, int n) {
  for (int i = 0; i < n; i++) {
    free(array[i]);
  }
  free(array);
}

/*
 * constant times a vector plus a vector:
 * y = a * x + y
 */
void libgrpp_daxpy(int n, double a, double *x, double *y) {
  for (int i = 0; i < n; i++) {
    y[i] += a * x[i];
  }
}

/*
 * naive matrix multiplication
 */
void libgrpp_multiply_matrices(int M, int N, int K, double *A, double *B,
                               double *C) {
  for (int i = 0; i < M; i++) {
    for (int j = 0; j < N; j++) {
      double sum = 0.0;
      for (int k = 0; k < K; k++) {
        sum += A[i * K + k] * B[k * N + j];
      }
      C[i * N + j] += sum;
    }
  }
}

double distance_squared(double *A, double *B) {
  double dx = A[0] - B[0];
  double dy = A[1] - B[1];
  double dz = A[2] - B[2];
  return dx * dx + dy * dy + dz * dz;
}

double distance(double *A, double *B) { return sqrt(distance_squared(A, B)); }

/**
 * Checks if two 3d points coincide with each other.
 */
int points_are_equal(double *a, double *b) {
  double const thresh = 1e-12;

  if (fabs(a[0] - b[0]) < thresh && fabs(a[1] - b[1]) < thresh &&
      fabs(a[2] - b[2]) < thresh) {
    return 1;
  }

  return 0;
}

// The y+z preceding rows have lengths 1, ..., y+z. Within a row z counts up.
// A supplied list can use a custom order, so check the candidate before use.
int libgrpp_cartesian_index(const int nlm[3], const int *cart_list) {
  const int x = nlm[0], y = nlm[1], z = nlm[2];
  const int L = x + y + z;
  const int size = (L + 1) * (L + 2) / 2;
  if (x < 0 || y < 0 || z < 0) {
    return size;
  }
  int k = (y + z) * (y + z + 1) / 2 + z;
  if (!cart_list || (cart_list[3 * k] == x && cart_list[3 * k + 1] == y &&
                     cart_list[3 * k + 2] == z)) {
    return k;
  }
  for (int i = 0; i < size; i++) {
    if (cart_list[3 * i] == x && cart_list[3 * i + 1] == y &&
        cart_list[3 * i + 2] == z) {
      return i;
    }
  }
  return size;
}

// Log3 quadrature (Skylaris et al., Chem. Phys. Lett. 296, 445, 1998).
// The initial grid uses every node. Refinements append the odd nodes.
double libgrpp_log3_point(int i, int nr, int idx, double *weights,
                          radial_values_t *powers, int n_max) {
  const double R = 5.0;
  double xi = i / (nr + 1.0);
  double xi3 = xi * xi * xi;
  double ln = log(1 - xi3);
  double r = -R * ln;
  weights[idx] = 3 * R * R * R * xi * xi * ln * ln / ((1 - xi3) * (nr + 1.0));
  powers[0][idx] = 1.0;
  for (int n = 1; n <= n_max; n++) {
    powers[n][idx] = pow(r, n);
  }
  return r;
}
