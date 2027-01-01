#!/bin/bash
# Type-check a CUDA application directory without an NVIDIA toolchain: copy it and cuda/include to scratch, hipify in place, and compile every .cu with hipcc (AMD target, -c only; nothing runs).
# Catches syntax, type and API-signature errors in new code; it cannot catch NVIDIA-specific problems (cuBLAS/cuSPARSE argument semantics, launch bounds, arch flags).
# usage: scripts/cudaopt/hipcheck.sh <app dir relative to cuda/>   e.g. branch-and-bound/nqueens
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"; APP="$1"; W="${HIPCHECK_DIR:-/tmp/claude-140675/s/970640504079/scratchpad/hipcheck}/$(echo "$APP" | tr / _)"
rm -rf "$W"; mkdir -p "$W/cuda/$APP" "$W/cuda/include" "$W/common"; cp -r "$HERE/cuda/$APP/." "$W/cuda/$APP/"; cp -r "$HERE/common/." "$W/common/"; rm -rf "$W/cuda/$APP/build" "$W/cuda/$APP/build-"*; cp -r "$HERE/cuda/include/." "$W/cuda/include/"
HIPIFY=$(command -v hipify-perl); [ -n "$HIPIFY" ] || { echo "hipify-perl not found"; exit 2; }
for f in $(find "$W" -type f \( -name '*.cu' -o -name '*.cuh' -o -name '*.h' -o -name '*.cpp' -o -name '*.c' \)); do
  grep -q -E 'cuda[A-Z]|__global__|<<<|cublas|cufft|cusparse|cusolver|thrust|cub::|cooperative_groups' "$f" && "$HIPIFY" -inplace -quiet-warnings "$f" >/dev/null 2>&1; done
# hipify maps cuBLAS/cuFFT/... to the hip libraries; the includes it writes are found under /opt/rocm/include
fails=0
for f in $(find "$W/cuda/$APP" -name '*.cu'); do
  if /opt/rocm/bin/hipcc -x hip -c -O0 --offload-arch=gfx1030 -std=c++17 -I"$W/cuda/include" -I"$W/common" -I"$(dirname "$f")" -I/opt/rocm/include -I/opt/rocm/include/hipblas -I/opt/rocm/include/hipfft -I/opt/rocm/include/hipsparse -I/opt/rocm/include/hipsolver -I/opt/rocm/include/hipcub -I/opt/rocm/include/rocthrust -Wno-deprecated-declarations -Wno-unused-result "$f" -o /dev/null 2> "$W/$(basename "$f").err"; then echo "OK   $(basename "$f")"
  else echo "FAIL $(basename "$f")"; grep -m8 -E "error" "$W/$(basename "$f").err" | cut -c1-230; fails=$((fails+1)); fi; done
exit $fails
