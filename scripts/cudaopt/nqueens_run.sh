#!/bin/bash
# nqueens, optimized CUDA: [OPT-1] asynchronous launches, [OPT-2] upload only the filled rows, [OPT-3] pinned persistent host blocks (cuda/branch-and-bound/nqueens/nqueen_cuda.cu).
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
exec "$HERE/scripts/cudaopt/variants.sh" nqueens branch-and-bound/nqueens CUDAOPT_NQUEENS "0 1 2 3" "14" "${1:-$HERE/results-cudaopt/nqueens-$(date +%Y%m%d-%H%M%S)}"
