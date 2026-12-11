/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2026 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: GPL-2.0-or-later                                 */
/*----------------------------------------------------------------------------*/
#define _GNU_SOURCE 1
#include <stdio.h>

#if defined(__linux__)
#include <dirent.h>
#include <sched.h>
#endif

int m_affinity_size(void);
int m_get_affinity(int *mask, int ncpu);
void m_get_cpu_topology(const int *selected, int ncpu, int *sockets, int *cores,
                        int *nodes);

#if defined(__linux__)
static int read_topology_id(int cpu, const char *field) {
  char path[128];
  snprintf(path, sizeof(path), "/sys/devices/system/cpu/cpu%d/topology/%s", cpu,
           field);
  FILE *file = fopen(path, "r");
  if (!file)
    return -1;
  int value = -1;
  if (fscanf(file, "%d", &value) != 1 || value < 0)
    value = -1;
  fclose(file);
  return value;
}
#endif

/*******************************************************************************
 * \brief Read actual socket/core IDs and NUMA membership for selected CPUs.
 *        Each unavailable field is -1; this optional query never aborts a run.
 ******************************************************************************/
void m_get_cpu_topology(const int *selected, int ncpu, int *sockets, int *cores,
                        int *nodes) {
  for (int cpu = 0; cpu < ncpu; cpu++) {
    sockets[cpu] = cores[cpu] = nodes[cpu] = -1;
#if defined(__linux__)
    if (!selected[cpu])
      continue;
    sockets[cpu] = read_topology_id(cpu, "physical_package_id");
    cores[cpu] = read_topology_id(cpu, "core_id");
    char path[128];
    snprintf(path, sizeof(path), "/sys/devices/system/cpu/cpu%d", cpu);
    DIR *directory = opendir(path);
    if (!directory)
      continue;
    struct dirent *entry;
    while ((entry = readdir(directory)) != NULL) {
      int node;
      char extra;
      if (sscanf(entry->d_name, "node%d%c", &node, &extra) == 1 && node >= 0) {
        nodes[cpu] = node;
        break;
      }
    }
    closedir(directory);
#else
    (void)selected;
#endif
  }
}

int m_affinity_size(void) {
#if defined(__linux__)
  return CPU_SETSIZE;
#else
  return 0;
#endif
}

/*******************************************************************************
 * \brief Read the calling thread's effective CPU mask. Return a physical core's
 *        first sibling CPU if confined to that core, -2 if spanning cores, or
 *        -1 if unavailable (including masks larger than cpu_set_t supports).
 *        The mask remains valid if only topology is unavailable; -1 entries
 *        indicate an unavailable affinity query.
 ******************************************************************************/
int m_get_affinity(int *mask, int ncpu) {
  for (int i = 0; i < ncpu; i++)
    mask[i] = -1;
#if defined(__linux__)
  cpu_set_t cpus, siblings;
  if (ncpu != CPU_SETSIZE)
    return -1;
  CPU_ZERO(&cpus);
  if (sched_getaffinity(0, sizeof(cpus), &cpus) != 0)
    return -1;
  int first = -1;
  for (int i = 0; i < ncpu; i++) {
    mask[i] = CPU_ISSET(i, &cpus);
    if (mask[i] && first == -1)
      first = i;
  }
  if (first == -1)
    return -1;

  char path[128];
  snprintf(path, sizeof(path),
           "/sys/devices/system/cpu/cpu%d/topology/thread_siblings_list",
           first);
  FILE *file = fopen(path, "r");
  if (!file)
    return -1;
  CPU_ZERO(&siblings);
  int lo, hi, sep, core = -1;
  do {
    if (fscanf(file, "%d", &lo) != 1)
      break;
    hi = lo;
    sep = fgetc(file);
    if (sep == '-') {
      if (fscanf(file, "%d", &hi) != 1)
        break;
      sep = fgetc(file);
    }
    if (lo < 0 || hi < lo || hi >= ncpu)
      break;
    if (core == -1 || lo < core)
      core = lo;
    for (int i = lo; i <= hi; i++)
      CPU_SET(i, &siblings);
    if ((sep == '\n' || sep == EOF) && !ferror(file) &&
        CPU_ISSET(first, &siblings)) {
      fclose(file);
      for (int i = 0; i < ncpu; i++)
        if (mask[i] && !CPU_ISSET(i, &siblings))
          return -2;
      return core;
    }
  } while (sep == ',');
  fclose(file);
#endif
  return -1;
}
