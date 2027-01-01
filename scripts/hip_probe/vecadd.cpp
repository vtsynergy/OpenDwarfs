// Smallest HIP program that exercises what the suite needs: a __global__ kernel, __shared__ memory, __syncthreads, a
// __constant__ array, an atomic, hipLaunchKernelGGL, device copies, and error checks. Same source for both HIP toolchains.
#include <hip/hip_runtime.h>
#include <cstdio>
#include <cstdlib>
#define CK(x) do { hipError_t e_ = (x); if (e_ != hipSuccess) { printf("HIP error %d (%s) at line %d: %s\n", (int)e_, hipGetErrorString(e_), __LINE__, #x); return 1; } } while (0)
__constant__ float scale[4];
__global__ void k(const float *a, const float *b, float *c, int *count, int n) {
  __shared__ float t[64];
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  t[threadIdx.x] = (i < n) ? a[i] : 0.f;
  __syncthreads();
  if (i < n) { c[i] = (t[threadIdx.x] + b[i]) * scale[i & 3]; atomicAdd(count, 1); }
}
int main() {
  const int n = 1000; float *a, *b, *c, *da, *db, *dc; int *dn, cnt = 0, bad = 0;
  a = (float *)malloc(n * 4); b = (float *)malloc(n * 4); c = (float *)malloc(n * 4);
  for (int i = 0; i < n; i++) { a[i] = (float)i; b[i] = 2.f * i; }
  float s[4] = {1.f, 2.f, 3.f, 4.f};
  CK(hipMalloc((void **)&da, n * 4)); CK(hipMalloc((void **)&db, n * 4)); CK(hipMalloc((void **)&dc, n * 4)); CK(hipMalloc((void **)&dn, 4));
  CK(hipMemcpy(da, a, n * 4, hipMemcpyHostToDevice)); CK(hipMemcpy(db, b, n * 4, hipMemcpyHostToDevice)); CK(hipMemset(dn, 0, 4));
  CK(hipMemcpyToSymbol(HIP_SYMBOL(scale), s, sizeof s));
  hipLaunchKernelGGL(k, dim3((n + 63) / 64), dim3(64), 0, 0, da, db, dc, dn, n);
  CK(hipGetLastError()); CK(hipDeviceSynchronize());
  CK(hipMemcpy(c, dc, n * 4, hipMemcpyDeviceToHost)); CK(hipMemcpy(&cnt, dn, 4, hipMemcpyDeviceToHost));
  for (int i = 0; i < n; i++) if (c[i] != (a[i] + b[i]) * s[i & 3]) bad++;
  hipDeviceProp_t p; CK(hipGetDeviceProperties(&p, 0));
  printf("device=%s mismatches=%d atomic_count=%d (expected %d)\n", p.name, bad, cnt, n);
  return (bad == 0 && cnt == n) ? 0 : 2;
}
