#!/bin/bash
# lud, optimized CUDA: [OPT-1] no wait after each of the 382 launches; [OPT-2] cuSOLVER LU without pivoting (cuda/dense-linear-algebra/lud/lud.cu). Acceptance: the application's own residual check.
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
exec "$HERE/scripts/cudaopt/variants.sh" lud dense-linear-algebra/lud CUDAOPT_LUD "0 1 2" "-i $HERE/opencl/test/dense-linear-algebra/lud/2048.dat" "${1:-$HERE/results-cudaopt/lud-$(date +%Y%m%d-%H%M%S)}"
