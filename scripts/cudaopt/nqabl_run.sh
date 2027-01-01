#!/bin/bash
# nqueens ablation of the 14.5x: which part comes from the number of device rows (level 8) alone, and which from async launches, trimmed uploads and pinned buffers. Same source as the nqlevel stage.
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
exec "$HERE/scripts/cudaopt/variants.sh" nqabl branch-and-bound/nqueens @ "common@CUDAOPT_NQUEENS=0 l8only@CUDAOPT_NQUEENS=0,CUDAOPT_NQUEENS_LEVEL=8 l8async@CUDAOPT_NQUEENS=1,CUDAOPT_NQUEENS_LEVEL=8 l8rows@CUDAOPT_NQUEENS=2,CUDAOPT_NQUEENS_LEVEL=8 l8pinned@CUDAOPT_NQUEENS=3,CUDAOPT_NQUEENS_LEVEL=8 l11rows@CUDAOPT_NQUEENS=2" "14" "${1:-$HERE/results-cudaopt/nqabl-$(date +%Y%m%d-%H%M%S)}"
