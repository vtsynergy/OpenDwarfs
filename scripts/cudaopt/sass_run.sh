#!/bin/bash
# Nsight Compute pages (details and SASS with per-instruction counts and stall samples) for the dominant kernels of every application and GPU toolchain. Resumable; exit 75 = work left (the campaign resubmits).
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "$HERE/toolchains/env.sh" >/dev/null 2>&1
OUT="${1:-$HERE/results-sass/pages}"; mkdir -p "$OUT"; mkdir -p "$HERE/results-sass/tmp"; export TMPDIR="$HERE/results-sass/tmp"
exec python3 -I "$HERE/scripts/sass/collect.py" --out "$OUT" --budget-min "${SASS_BUDGET_MIN:-110}"
