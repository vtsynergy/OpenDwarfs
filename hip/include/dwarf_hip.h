/* dwarf_hip.h -- small host helpers shared by the HIP translations (counterpart of cuda/include/dwarf_cuda.h; hand-written, not generated).
 *   HIP_CHECK(call)           abort with file:line on any HIP runtime error
 *   dwarf_hip_init(&argc,&argv)  same CLI prefix as ocd_init(): "[-p N] [-d N] [-t N] [-o] --" (parsed only when "--" is
 *                             present; argc/argv are advanced exactly like ocd_parse() does). -d selects the HIP device.
 *   DWARF_NBLOCKS(n)          blocks of DWARF_LS threads covering n work-items (OpenCL: DWARF_ROUNDUP(n)/DWARF_LS)
 *   HIP_SYNC_LAUNCH()         after a launch that OpenCL follows with clFinish: reports launch errors and waits
 * The same header serves both HIP toolchains: hipcc on NVIDIA GPUs and the HIP-CPU headers on x86. */
#ifndef DWARF_HIP_H
#define DWARF_HIP_H
#include <hip/hip_runtime.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "dwarf_launch.h"

#define HIP_CHECK(call) do { hipError_t dc_e_ = (call); if (dc_e_ != hipSuccess) { \
    fprintf(stdout, "HIP Error %d (%s) at %s:%d: %s\n", (int)dc_e_, hipGetErrorString(dc_e_), __FILE__, __LINE__, #call); \
    exit(1); } } while (0)
/* launch errors (bad block shape, too much shared memory, ...) are only visible through hipGetLastError() */
#define HIP_CHECK_LAUNCH() HIP_CHECK(hipGetLastError())
#define HIP_SYNC_LAUNCH()  do { HIP_CHECK_LAUNCH(); HIP_CHECK(hipDeviceSynchronize()); } while (0)
#define DWARF_NBLOCKS(n) ((unsigned int)(DWARF_ROUNDUP(n) / DWARF_LS))

static inline void dwarf_hip_init(int *argc, char ***argv) {
  int n = *argc, i, dd = -1, dev = 0;
  char **v = *argv;
  for (i = 0; i < n; i++)
    if (strcmp(v[i], "--") == 0) { dd = i; break; }
  if (dd >= 0) {
    for (i = 1; i < dd; i++) {
      if (strcmp(v[i], "-d") == 0 && i + 1 < dd) dev = atoi(v[++i]);
      else if ((strcmp(v[i], "-p") == 0 || strcmp(v[i], "-t") == 0) && i + 1 < dd) ++i; /* OpenCL platform / device type */
    }
    *argv += dd;
    *argc -= dd;
  }
  if (dev < 0) dev = 0;
  HIP_CHECK(hipSetDevice(dev));
  hipDeviceProp_t p;
  HIP_CHECK(hipGetDeviceProperties(&p, dev));
  printf("Device Chosen : %s (HIP device %d)\n", p.name, dev);
}
#endif
