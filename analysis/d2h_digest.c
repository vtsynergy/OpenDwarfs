/* d2h_digest.c -- LD_PRELOAD shim that fingerprints every synchronous device-to-host copy of a program built with the CUDA runtime
 * as a shared library (nvcc -cudart=shared). HIP programs on NVIDIA GPUs call cudaMemcpy underneath, so the same shim serves both.
 * At exit it prints one line to stderr:   D2H_DIGEST calls=<n> bytes=<total> hash=<64-bit FNV-1a over all copied bytes, in call order>
 * Two builds that copy the same data in the same order print the same line.
 * Build: gcc -shared -fPIC -O2 -o libd2h.so d2h_digest.c -ldl        Use: LD_PRELOAD=./libd2h.so ./app ... */
#define _GNU_SOURCE
#include <dlfcn.h>
#include <stdio.h>
#include <stddef.h>
#include <stdint.h>
typedef int (*memcpy_fn)(void *, const void *, size_t, int);
static uint64_t h = 1469598103934665603ULL, nbytes = 0, ncalls = 0;
int cudaMemcpy(void *dst, const void *src, size_t n, int kind) {
  static memcpy_fn real; if (!real) real = (memcpy_fn)dlsym(RTLD_NEXT, "cudaMemcpy");
  int r = real(dst, src, n, kind);
  if (r == 0 && kind == 2 /* cudaMemcpyDeviceToHost */) {
    const unsigned char *p = (const unsigned char *)dst;
    for (size_t i = 0; i < n; i++) { h ^= p[i]; h *= 1099511628211ULL; }
    nbytes += n; ncalls++;
  }
  return r;
}
__attribute__((destructor)) static void report(void) { fprintf(stderr, "D2H_DIGEST calls=%llu bytes=%llu hash=%016llx\n", (unsigned long long)ncalls, (unsigned long long)nbytes, (unsigned long long)h); }
