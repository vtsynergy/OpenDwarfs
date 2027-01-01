#!/bin/bash
# Why is HIP kmeans 10% faster than CUDA kmeans on the H100 (host_other 91.0 against 96.8 ms)? Kernels, launches, bytes and the host C objects
# are identical, so the candidates are: (1) the CUDA binary in the tree is stale (built on 2026-11-27), (2) heap or page layout of the host
# arrays differs, (3) something in the nvcc-compiled file. Four variants run interleaved, pinned like the timed matrix:
#   cuda-stale  the CUDA tree's existing build      cuda-fresh  CUDA rebuilt now into build-fresh
#   hip-stale   the HIP campaign's build            hip-fresh   HIP rebuilt now into build-fresh
# plus, for every variant, the transparent-huge-page state and page-fault and dTLB counters when perf is available.
# Run in a Slurm job on hudson (scripts/slurm/kmeans_ab.sbatch). Results: omp/results/kmeans-ab-<jobid>/
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export HERE HIP_STATE="$HERE/omp/results/hip-campaign/state"
source "$HERE/toolchains/env.sh"; source "$HERE/scripts/hip_lib.sh"
OUT="${1:-$HERE/omp/results/kmeans-ab-$(date +%Y%m%d-%H%M%S)}"; mkdir -p "$OUT"; exec > >(tee "$OUT/log.txt") 2>&1
CPUSET='0-63,96-159'; ARGS="-i $HERE/opencl/test/dense-linear-algebra/kmeans/819200.txt -r -o"; ROUNDS=${ROUNDS:-5}
CD="$HERE/cuda/dense-linear-algebra/kmeans"; HD="$HERE/hip/dense-linear-algebra/kmeans"
echo "host $(hostname) $(date); THP: $(cat /sys/kernel/mm/transparent_hugepage/enabled 2>&1); perf: $(command -v perf || echo none)"
hip_args kmeans nvidia
rm -rf "$CD/build-fresh" "$HD/build-fresh"
make -C "$CD" -j8 build BUILD_DIR=build-fresh > "$OUT/build.cuda-fresh.log" 2>&1 || echo "cuda-fresh build FAILED"
env "${HIPENV[@]}" make -C "$HD" -j8 build HIP_BACKEND=nvidia BUILD_DIR=build-fresh > "$OUT/build.hip-fresh.log" 2>&1 || echo "hip-fresh build FAILED"
run() {  # variant round
  local v=$1 r=$2 dir bd tool; case $v in cuda-*) dir=$CD;; hip-*) dir=$HD;; esac; case $v in *-fresh) bd=build-fresh;; *) bd=build;; esac
  local log="$OUT/$v.$r.log" cmd=(make -C "$dir" run BUILD_DIR=$bd GPU_INDEX=$GPU_INDEX DWARF_REPEATS=10 DWARF_WARMUP=2 RUN_ARGS="$ARGS")
  [ "${v%%-*}" = hip ] && cmd=(env "${HIPENV[@]}" "${cmd[@]}" HIP_BACKEND=nvidia)
  if command -v perf >/dev/null 2>&1; then taskset -c $CPUSET perf stat -x, -e page-faults,dTLB-load-misses -o "$OUT/$v.$r.perf" "${cmd[@]}" > "$log" 2>&1
  else taskset -c $CPUSET "${cmd[@]}" > "$log" 2>&1; fi
  echo "$v,$r,$(grep -a '^DWARF_RESULT' "$log" | tail -1 | tr ',' '\n' | sed -n 's/^median_ms=//p')" | tee -a "$OUT/results.csv"
}
echo "variant,round,median_ms" > "$OUT/results.csv"
V=(cuda-stale cuda-fresh hip-stale hip-fresh)
for r in $(seq 1 $ROUNDS); do k=$(( r % 4 )); for v in "${V[@]:$k}" "${V[@]:0:$k}"; do run $v $r; done; done
python3 -I - "$OUT/results.csv" <<'PY'
import csv, sys, statistics as st, collections
d = collections.defaultdict(list)
for r in csv.DictReader(open(sys.argv[1])):
    if r["median_ms"]: d[r["variant"]].append(float(r["median_ms"]))
for v, x in sorted(d.items()): print(f"{v:11s} n={len(x)} median {st.median(x):8.2f}  min {min(x):8.2f}  max {max(x):8.2f}")
PY
