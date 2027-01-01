#!/bin/bash
# swat, optimized CUDA: [OPT-1] (CUDAOPT_SWAT=1) removes the waits after the zeroing kernels, the copies and the trace-back; combined with the three designs of the diagonal loop
# (SWAT_DESIGN: diag = one launch and one wait per anti-diagonal, the common design; queued = launches without waits; resident = one resident kernel with a lock-based barrier).
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"; TC="$HERE/opencl/test/dynamic-programming/swat"
exec "$HERE/scripts/cudaopt/variants.sh" swat dynamic-programming/swat @ "diag@SWAT_DESIGN=diag,CUDAOPT_SWAT=0 diag+o1@SWAT_DESIGN=diag,CUDAOPT_SWAT=1 queued@SWAT_DESIGN=queued,CUDAOPT_SWAT=0 queued+o1@SWAT_DESIGN=queued,CUDAOPT_SWAT=1 resident@SWAT_DESIGN=resident,CUDAOPT_SWAT=0 resident+o1@SWAT_DESIGN=resident,CUDAOPT_SWAT=1" "$TC/query3K1 $TC/sampledb3K1" "${1:-$HERE/results-cudaopt/swat-$(date +%Y%m%d-%H%M%S)}"
