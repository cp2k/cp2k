/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2026 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: GPL-2.0-or-later                                 */
/*----------------------------------------------------------------------------*/
#include <stdint.h>

#if defined(__linux__) && !defined(__NO_STATM_ACCESS)
#include <fcntl.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#elif defined(__APPLE__)
#include <mach/mach.h>
#include <sys/sysctl.h>
#endif

#if defined(__unix__) || defined(__APPLE__)
#include <sys/resource.h>
#endif

#if defined(__cplusplus)
extern "C" {
#endif

/*******************************************************************************
 * \brief Current resident memory [bytes] of the process, or zero if
 *        unavailable on the current platform.
 ******************************************************************************/
int64_t m_memory_current_c(void) {
#if defined(__linux__) && !defined(__NO_STATM_ACCESS)
  char buf[128];
  const int fd = open("/proc/self/statm", O_RDONLY);
  if (fd < 0) {
    return 0;
  }
  const ssize_t n = read(fd, buf, sizeof(buf) - 1);
  close(fd);
  if (n <= 0) {
    return 0;
  }
  buf[n] = '\0';

  char *end1 = NULL, *end2 = NULL;
  const int64_t m1 = (int64_t)strtoll(buf, &end1, 10);
  const int64_t m2 = (int64_t)strtoll(end1, &end2, 10);
  if (end1 == buf || end2 == end1) {
    return 0;
  }

#if defined(__STATM_TOTAL) && !defined(__STATM_RESIDENT)
  (void)m2;
  const int64_t pages = m1;
#else
  (void)m1;
  const int64_t pages = m2;
#endif

  const long page_size = sysconf(_SC_PAGESIZE);
  return (page_size > 0) ? pages * (int64_t)page_size : 0;
#elif defined(__APPLE__)
  mach_task_basic_info_data_t info;
  mach_msg_type_number_t count = MACH_TASK_BASIC_INFO_COUNT;
  if (task_info(mach_task_self(), MACH_TASK_BASIC_INFO, (task_info_t)&info,
                &count) != KERN_SUCCESS) {
    return 0;
  }
  return (int64_t)info.resident_size;
#else
  return 0;
#endif
}

/*******************************************************************************
 * \brief Peak resident set size [bytes] of the process since startup
 *        (high-water mark), or zero if unavailable.
 ******************************************************************************/
int64_t m_memory_peak_c(void) {
#if defined(__linux__) && !defined(__NO_STATM_ACCESS)
  char buf[8192];
  const int fd = open("/proc/self/status", O_RDONLY);
  if (fd >= 0) {
    size_t total = 0;
    while (total < sizeof(buf) - 1) {
      const ssize_t n = read(fd, buf + total, sizeof(buf) - 1 - total);
      if (n <= 0) {
        break;
      }
      total += (size_t)n;
    }
    close(fd);
    if (total > 0) {
      static const char vmhwm_key[] = "\nVmHWM:";
      buf[total] = '\0';
      const char *p = strstr(buf, vmhwm_key);
      if (p != NULL) {
        const char *val = p + sizeof(vmhwm_key) - 1;
        char *end = NULL;
        const int64_t hwm_kb = (int64_t)strtoll(val, &end, 10);
        if (end != val && hwm_kb > 0 && hwm_kb <= INT64_MAX / 1024) {
          return hwm_kb * 1024;
        }
      }
    }
  }
#endif
#if defined(__unix__) || defined(__APPLE__)
  struct rusage usage;
  if (getrusage(RUSAGE_SELF, &usage) != 0 || usage.ru_maxrss <= 0) {
    return 0;
  }
#if defined(__APPLE__)
  return (int64_t)usage.ru_maxrss;
#else
  return (int64_t)usage.ru_maxrss * 1024;
#endif
#else
  return 0;
#endif
}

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

#if defined(__cplusplus)
}
#endif
