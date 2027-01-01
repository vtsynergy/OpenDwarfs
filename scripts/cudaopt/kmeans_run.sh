#!/bin/bash
# [OPT-1], [OPT-2] for kmeans: build, acceptance test of each variant against variant 0 (the common design), then interleaved timing of all variants.
# CUDAOPT_KMEANS = 0 (common design), 1 (device-side reduction, cuBLAS GEMM sums), 2 (also cuBLAS distances).   Run inside Slurm (scripts/slurm/cudaopt_kmeans.sbatch).
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source /home/nabayanc/SOURCES/OpenDwarfs2.0/toolchains/env.sh >/dev/null 2>&1
OUT="${1:-$HERE/results-cudaopt/kmeans-$(date +%Y%m%d-%H%M%S)}"; mkdir -p "$OUT"; exec > >(tee "$OUT/log.txt") 2>&1
D="$HERE/cuda/dense-linear-algebra/kmeans"; CPUSET='0-63,96-159'; ROUNDS=${ROUNDS:-5}
IN="$HERE/opencl/test/dense-linear-algebra/kmeans/819200.txt"; [ -f "$IN" ] || IN=/home/nabayanc/SOURCES/OpenDwarfs2.0/opencl/test/dense-linear-algebra/kmeans/819200.txt
ARGS="-i $IN -r -o"
echo "host $(hostname) $(date); branch $(git -C "$HERE" branch --show-current); input $IN"
# locate cuBLAS in the node's NVHPC installation (the layout differs between installs); pass the directories to make
CBH=$(find "$NVHPC_ROOT" -name cublas_v2.h 2>/dev/null | head -1); CBL=$(find "$NVHPC_ROOT" -name 'libcublas.so' 2>/dev/null | head -1)
[ -n "$CBH" ] && [ -n "$CBL" ] || { echo "cuBLAS not found under $NVHPC_ROOT"; exit 1; }
MATHV=(MATH_INC="-I$(dirname "$CBH")" MATH_LIB="-L$(dirname "$CBL") -Xlinker -rpath -Xlinker $(dirname "$CBL")"); echo "cuBLAS: $CBH , $CBL"
make -C "$D" build "${MATHV[@]}" > "$OUT/build.log" 2>&1 || { echo "BUILD FAILED"; grep -m5 -i -E "error|undefined" "$OUT/build.log" | cut -c1-220; exit 1; }
echo "build ok"
echo "== acceptance (1 repetition, same input; compare with variant 0)"
for v in 0 1 2; do CUDAOPT_KMEANS=$v CUDA_VISIBLE_DEVICES=$GPU_INDEX DWARF_REPEATS=1 DWARF_WARMUP=0 make -C "$D" run "${MATHV[@]}" GPU_INDEX=$GPU_INDEX RUN_ARGS="$ARGS" > "$OUT/accept.$v.log" 2>&1; echo "variant $v exit $?"; done
"$HERE/scripts/cudaopt/kmeans_accept.sh" "$OUT" "$IN"
echo "== timing (interleaved, $ROUNDS rounds, DWARF_REPEATS=10 DWARF_WARMUP=2, pinned like the timed matrix)"
echo "variant,round,median_ms" > "$OUT/results.csv"
V=(0 1 2)
for r in $(seq 1 $ROUNDS); do k=$(( r % 3 )); for v in "${V[@]:$k}" "${V[@]:0:$k}"; do
  CUDAOPT_KMEANS=$v taskset -c $CPUSET make -C "$D" run "${MATHV[@]}" GPU_INDEX=$GPU_INDEX DWARF_REPEATS=10 DWARF_WARMUP=2 RUN_ARGS="$ARGS" > "$OUT/t.$v.$r.log" 2>&1
  echo "$v,$r,$(grep -a '^DWARF_RESULT' "$OUT/t.$v.$r.log" | tail -1 | tr ',' '\n' | sed -n 's/^median_ms=//p')" | tee -a "$OUT/results.csv"
done; done
python3 -I - "$OUT/results.csv" <<'PY'
import csv, statistics as st, sys, collections
d = collections.defaultdict(list)
for r in csv.DictReader(open(sys.argv[1])):
    if r["median_ms"]: d[int(r["variant"])].append(float(r["median_ms"]))
b = st.median(d[0]) if d[0] else None
for v in sorted(d): print(f"variant {v}: n={len(d[v])} median total {st.median(d[v]):8.2f} ms  min {min(d[v]):8.2f}  max {max(d[v]):8.2f}" + (f"  speedup vs variant 0: {b/st.median(d[v]):.2f}x" if b else ""))
PY
mkdir -p "$HERE/results-cudaopt/state" && touch "$HERE/results-cudaopt/state/kmeans.done"
