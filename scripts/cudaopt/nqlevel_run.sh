#!/bin/bash
# nqueens [OPT-4]: number of rows searched on the device (CUDAOPT_NQUEENS_LEVEL; the common design uses 11 for N=14), with all three earlier changes (CUDAOPT_NQUEENS=3). Profile finding: one block per launch.
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
exec "$HERE/scripts/cudaopt/variants.sh" nqlevel branch-and-bound/nqueens @ "common@CUDAOPT_NQUEENS=0 l11@CUDAOPT_NQUEENS=3 l10@CUDAOPT_NQUEENS=3,CUDAOPT_NQUEENS_LEVEL=10 l9@CUDAOPT_NQUEENS=3,CUDAOPT_NQUEENS_LEVEL=9 l8@CUDAOPT_NQUEENS=3,CUDAOPT_NQUEENS_LEVEL=8 l7@CUDAOPT_NQUEENS=3,CUDAOPT_NQUEENS_LEVEL=7 l6@CUDAOPT_NQUEENS=3,CUDAOPT_NQUEENS_LEVEL=6" "14" "${1:-$HERE/results-cudaopt/nqlevel-$(date +%Y%m%d-%H%M%S)}"
