#!/bin/bash
# crc, optimized CUDA: [OPT-1] page-locked host arrays (asynchronous copies), [OPT-2] one launch for all pages (cuda/combinational-logic/crc/src/crc_algo.cu).
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
exec "$HERE/scripts/cudaopt/variants.sh" crc combinational-logic/crc CUDAOPT_CRC "0 1 2" "-i $HERE/data/inputs/crc_medium.dat -a" "${1:-$HERE/results-cudaopt/crc-$(date +%Y%m%d-%H%M%S)}"
