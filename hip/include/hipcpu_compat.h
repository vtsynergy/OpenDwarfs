/* hipcpu_compat.h -- (1) loads the HIP-CPU headers first, (2) device intrinsics that the CUDA sources use and HIP-CPU does not provide. Included (-include) by the HIP-CPU backend only.
 * __sinf, __cosf, __expf, ...: CUDA's fast, reduced-accuracy single-precision functions (fft maps OpenCL's native_sin/native_cos to them, gem uses
 * __expf). HIP-CPU has no fast variants, so the CPU backend uses the standard functions. This is a difference in arithmetic between the two HIP toolchains
 * (the GPU build uses the fast intrinsics) and is reported with the results. */
#ifndef HIPCPU_COMPAT_H
#define HIPCPU_COMPAT_H
#include <hip/hip_runtime.h>   /* HIP-CPU pulls in the C++ library; load it before an application defines macros such as max(a,b) (gem does) */
#include <cmath>
#define __sinf(x) sinf(x)
#define __cosf(x) cosf(x)
#define __tanf(x) tanf(x)
#define __expf(x) expf(x)
#define __logf(x) logf(x)
#define __log2f(x) log2f(x)
#define __powf(x, y) powf(x, y)
#define __fdividef(x, y) ((x) / (y))
#endif
