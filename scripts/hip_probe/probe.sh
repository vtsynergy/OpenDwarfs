#!/bin/bash
# What does this node provide for HIP? Records tool versions and builds and runs one small HIP program with each available route.
# Run inside a Slurm job on hudson (scripts/slurm/hip_probe.sbatch). Writes everything to $1 (default: omp/results/hip-probe-<date>).
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "$HERE/toolchains/env.sh"
OUT="${1:-$HERE/omp/results/hip-probe-$(date +%Y%m%d-%H%M%S)}"; mkdir -p "$OUT"; exec > >(tee "$OUT/probe.txt") 2>&1
T="$HERE/scripts/hip_probe/vecadd.cpp"; W="$OUT/work"; mkdir -p "$W"
sec() { echo; echo "=== $*"; }
sec host; hostname; date; lscpu | grep -E 'Model name|^CPU\(s\)'; nvidia-smi --query-gpu=name,driver_version,compute_cap --format=csv,noheader
sec "env.sh"; echo "HIP_PATH=$HIP_PATH HIPCC=$HIPCC HIPCPU_PREFIX=$HIPCPU_PREFIX NVHPC_CUDA_ROOT=$NVHPC_CUDA_ROOT GPU_ARCH_SM=$GPU_ARCH_SM"
sec "HIP install"; ls -d /opt/rocm* 2>&1; ls "$HIP_PATH/include/hip" 2>&1 | head -5; ls "$HIP_PATH/include/hip/nvidia_detail" 2>&1 | head -3; command -v hipcc hipify-perl hipify-clang hipconfig 2>&1
[ -x "$HIPCC" ] && { "$HIPCC" --version 2>&1 | head -3; HIP_PLATFORM=nvidia hipconfig --full 2>&1 | head -12; }
sec "CUDA"; "$NVHPC_CUDA_ROOT/bin/nvcc" --version 2>&1 | tail -2
sec "host compiler / TBB"; g++ --version | head -1; echo '#include <tbb/tbb.h>' | g++ -x c++ -std=c++17 -fsyntax-only - 2>&1 | head -2 && echo "tbb header: checked"; ls /usr/lib/x86_64-linux-gnu/libtbb.so* 2>&1 | head -2; ls "$APPS_DIR"/tbb-* 2>&1 | head -3
sec "network"; timeout 25 git ls-remote https://github.com/ROCm/HIP-CPU.git HEAD 2>&1 | head -2
sec "HIP-CPU install"; ls "$HIPCPU_PREFIX/include/hip" 2>&1 | head -3; cat "$HIPCPU_PREFIX/COMMIT" 2>&1
if [ -x "$HIPCC" ] && [ -d "$HIP_PATH/include/hip/nvidia_detail" ]; then
  export CUDA_PATH="$NVHPC_CUDA_ROOT" HIP_PLATFORM=nvidia HIP_COMPILER=nvcc HIP_RUNTIME=cuda
  sec "route A: hipcc (HIP_PLATFORM=nvidia) on a .cpp file"
  "$HIPCC" -O3 -gencode arch=compute_$GPU_ARCH_SM,code=sm_$GPU_ARCH_SM "$T" -o "$W/a_cpp" 2>&1 | tail -15; [ -x "$W/a_cpp" ] && "$W/a_cpp"
  sec "route B: hipcc (HIP_PLATFORM=nvidia) on a .cu copy"
  cp "$T" "$W/vecadd.cu"; "$HIPCC" -O3 -gencode arch=compute_$GPU_ARCH_SM,code=sm_$GPU_ARCH_SM "$W/vecadd.cu" -o "$W/b_cu" 2>&1 | tail -15; [ -x "$W/b_cu" ] && "$W/b_cu"
fi
if [ -d "$HIP_PATH/include/hip/nvidia_detail" ]; then
  sec "route C: nvcc directly with the HIP headers (no hipcc)"
  "$NVHPC_CUDA_ROOT/bin/nvcc" -x cu -O3 -D__HIP_PLATFORM_NVIDIA__ -I"$HIP_PATH/include" -gencode arch=compute_$GPU_ARCH_SM,code=sm_$GPU_ARCH_SM "$T" -o "$W/c_nvcc" 2>&1 | tail -15; [ -x "$W/c_nvcc" ] && "$W/c_nvcc"
fi
if [ -d "$HIPCPU_PREFIX/include/hip" ]; then
  sec "route D: HIP-CPU (g++ -std=c++17 with the HIP-CPU headers)"
  g++ -O3 -std=c++17 -I"$HIPCPU_PREFIX/include" "$T" -o "$W/d_cpu" -ltbb -lpthread 2>&1 | tail -20; [ -x "$W/d_cpu" ] && "$W/d_cpu"
fi
echo; echo "probe finished: $OUT/probe.txt"
