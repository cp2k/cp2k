/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2026 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: GPL-2.0-or-later                                 */
/*----------------------------------------------------------------------------*/
#include <stdint.h>

#if defined(__linux__)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#endif

#if defined(__APPLE__)
#include <mach/mach.h>
#include <sys/sysctl.h>
#endif

#if defined(__cplusplus)
extern "C" {
#endif

/*******************************************************************************
 * \brief Physical memory where /proc/meminfo does not exist (macOS), in bytes:
 *        the total, the free pages, and the pages likely to be allocatable
 *        (free, inactive and purgeable, which the kernel reclaims on demand).
 *        All three stay zero where the system offers no such query, which
 *        m_memory_details reads as "not available".
 * \author Teodoro Laino
 ******************************************************************************/
void m_memory_details_c(int64_t *total, int64_t *free_bytes,
                        int64_t *likely_free) {
  *total = 0;
  *free_bytes = 0;
  *likely_free = 0;
#if defined(__APPLE__)
  uint64_t memsize = 0;
  size_t length = sizeof(memsize);
  if (sysctlbyname("hw.memsize", &memsize, &length, NULL, 0) == 0) {
    *total = (int64_t)memsize;
  }
  const mach_port_t host = mach_host_self();
  vm_size_t page_size = 0;
  vm_statistics64_data_t vm;
  mach_msg_type_number_t count = HOST_VM_INFO64_COUNT;
  if (host_page_size(host, &page_size) == KERN_SUCCESS &&
      host_statistics64(host, HOST_VM_INFO64, (host_info64_t)&vm, &count) ==
          KERN_SUCCESS) {
    *free_bytes = (int64_t)vm.free_count * (int64_t)page_size;
    *likely_free =
        (int64_t)(vm.free_count + vm.inactive_count + vm.purgeable_count) *
        (int64_t)page_size;
  }
  mach_port_deallocate(mach_task_self(), host);
#endif
}

#if defined(__linux__)
/*******************************************************************************
 * \brief First integer of a one-line cgroup file such as memory.max, or the
 *        integer that follows the given key in a file of "key value" lines such
 *        as memory.stat. Returns -1 where the file or the key does not exist or
 *        holds no number ("max" in memory.max: no limit).
 ******************************************************************************/
static int64_t read_cgroup_bytes(const char *dir, const char *file,
                                 const char *key) {
  char name[4400], line[256];
  int64_t bytes = -1;
  snprintf(name, sizeof(name), "%s/%s", dir, file);
  FILE *stream = fopen(name, "r");
  if (stream == NULL) {
    return -1;
  }
  const size_t key_length = (key == NULL) ? 0 : strlen(key);
  while (fgets(line, sizeof(line), stream) != NULL) {
    if (key_length > 0 &&
        (strncmp(line, key, key_length) != 0 || line[key_length] != ' ')) {
      continue;
    }
    char *end = NULL;
    const long long number = strtoll(line + key_length, &end, 10);
    if (end != line + key_length) {
      bytes = (int64_t)number;
    }
    break;
  }
  fclose(stream);
  return bytes;
}
#endif

/*******************************************************************************
 * \brief Memory limit that the control group (cgroup) of this process, or one
 *        of its parents, sets, e.g. the memory a batch system grants a job or
 *        a job step on a node shared with other jobs. Of all levels from the
 *        cgroup of the process up to the root, the one with the least memory
 *        left decides. Handles cgroup v2 and the memory controller of v1.
 * \param left  bytes left below the limit of that cgroup (limit minus used),
 *              -1 if no cgroup limits the memory or the system has no cgroups
 * \param used  bytes that cgroup occupies, without the file cache the kernel
 *              gives back on demand (inactive_file)
 * \param id    number identifying that cgroup on this node (inode of its
 *              directory): processes with the same id share the limit
 * \author Jan Wilhelm
 ******************************************************************************/
void m_memory_cgroup(int64_t *left, int64_t *used, int64_t *id) {
  *left = -1;
  *used = 0;
  *id = 0;
#if defined(__linux__)
  // "0::<path>" (v2) or "<n>:<controllers incl. memory>:<path>" (v1)
  char line[4096], path[4096] = "";
  int is_v1 = 0;
  FILE *stream = fopen("/proc/self/cgroup", "r");
  if (stream == NULL) {
    return;
  }
  while (!is_v1 && fgets(line, sizeof(line), stream) != NULL) {
    line[strcspn(line, "\n")] = '\0';
    char *controllers = strchr(line, ':');
    char *path_in_line =
        (controllers == NULL) ? NULL : strchr(controllers + 1, ':');
    if (path_in_line == NULL) {
      continue;
    }
    *path_in_line = '\0';
    for (char *name = strtok(controllers + 1, ","); name != NULL;
         name = strtok(NULL, ",")) {
      is_v1 = is_v1 || strcmp(name, "memory") == 0;
    }
    if (is_v1 || controllers + 1 == path_in_line) {
      strcpy(path, path_in_line + 1);
    }
  }
  fclose(stream);

  const char *mount = is_v1 ? "/sys/fs/cgroup/memory" : "/sys/fs/cgroup";
  const char *limit_file = is_v1 ? "memory.limit_in_bytes" : "memory.max";
  const char *usage_file = is_v1 ? "memory.usage_in_bytes" : "memory.current";
  const char *cache_key = is_v1 ? "total_inactive_file" : "inactive_file";
  const int64_t no_limit = INT64_MAX / 2; // v1 reports about 9.2e18 bytes

  // from the cgroup of the process up to the root (empty path)
  for (;;) {
    char dir[4200];
    snprintf(dir, sizeof(dir), "%s%s", mount, path);
    const int64_t limit = read_cgroup_bytes(dir, limit_file, NULL);
    const int64_t usage = read_cgroup_bytes(dir, usage_file, NULL);
    struct stat dir_stat;
    if (0 <= limit && limit < no_limit && 0 <= usage &&
        stat(dir, &dir_stat) == 0) {
      int64_t cache = read_cgroup_bytes(dir, "memory.stat", cache_key);
      cache = (cache < 0) ? 0 : (cache > usage) ? usage : cache;
      const int64_t left_here =
          (limit > usage - cache) ? limit - (usage - cache) : 0;
      if (*left < 0 || left_here < *left) {
        *left = left_here;
        *used = usage - cache;
        *id = (int64_t)dir_stat.st_ino;
      }
    }
    char *last_slash = strrchr(path, '/');
    if (last_slash == NULL) {
      break;
    }
    *last_slash = '\0';
  }
#endif
}

#if defined(__cplusplus)
}
#endif
