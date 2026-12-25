/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2026 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: GPL-2.0-or-later                                 */
/*----------------------------------------------------------------------------*/
#if defined(__linux__)
#define _GNU_SOURCE 1
#include <sched.h>
#endif

int m_affinity_size(void);
int m_get_affinity(int *mask);

int m_affinity_size(void) {
#if defined(__linux__)
  return CPU_SETSIZE;
#else
  return 0;
#endif
}

int m_get_affinity(int *mask) {
#if defined(__linux__)
  cpu_set_t cpus;
  CPU_ZERO(&cpus);
  if (sched_getaffinity(0, sizeof(cpus), &cpus) != 0)
    return 0;
  for (int i = 0; i < CPU_SETSIZE; ++i)
    mask[i] = CPU_ISSET(i, &cpus);
  return 1;
#else
  (void)mask;
  return 0;
#endif
}
