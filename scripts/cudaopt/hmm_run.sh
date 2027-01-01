#!/bin/bash
# hmm, optimized CUDA: [OPT-1] no wait after each of the ~11,000 launches and no zeroing copy in the dot product; [OPT-2] dot products and scale factors stay on the device (cuda/graphical-models/hmm).
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
exec "$HERE/scripts/cudaopt/variants.sh" hmm graphical-models/hmm CUDAOPT_HMM "0 1 2" "-n 120 -v n" "${1:-$HERE/results-cudaopt/hmm-$(date +%Y%m%d-%H%M%S)}" "$HERE/scripts/cudaopt/hmm_accept.sh"
