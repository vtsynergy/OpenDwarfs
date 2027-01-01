#!/bin/bash
# Improved copies of the open codes (nqueens and crc in OpenCL, SYCL, OpenACC and OpenMP offload with Clang and NVHPC) against the common-design sources, on the H100. BUILD_ONLY=1: build and one short run of each.
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source /home/nabayanc/SOURCES/OpenDwarfs2.0/toolchains/env.sh >/dev/null 2>&1
OUT="${1:-$HERE/results-cudaopt/improved-$(date +%Y%m%d-%H%M%S)}"; mkdir -p "$OUT"; exec > >(tee "$OUT/log.txt") 2>&1
echo "improved stage on $(hostname) $(date); branch $(git -C "$HERE" branch --show-current)"
python3 "$HERE/scripts/improved/make_improved.py" || exit 1
if [ -n "$BUILD_ONLY" ]; then exec python3 -I "$HERE/scripts/improved/compare.py" --build-only --out "$OUT"; fi
exec python3 -I "$HERE/scripts/improved/compare.py" --rounds 5 --out "$OUT"
