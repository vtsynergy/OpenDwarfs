#!/bin/bash
# Timed OpenMP toolchain comparison (clang vs nvhpc) following omp/results/PROTOCOL-omp-toolchain-dev2.md.
#   scripts/perf_compare.sh [--outdir DIR] [--only a,b] [--launches N] [--devices "cpu v100"]
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$HERE/toolchains/env.sh"
OUT="$HERE/omp/results/perf-dev2-$(date +%Y%m%d-%H%M%S)"; ONLY=""; LAUNCHES=3; DEVICES="cpu $GPU_NAME"
while [ $# -gt 0 ]; do case $1 in --outdir) OUT=$2; shift 2;; --only) ONLY=$2; shift 2;; --launches) LAUNCHES=$2; shift 2;; --devices) DEVICES=$2; shift 2;; *) shift;; esac; done
mkdir -p "$OUT"; cp "$HERE/omp/results/PROTOCOL-omp-toolchain-dev2.md" "$OUT/" 2>/dev/null
T="$HERE/omp/test"; D="$HERE/data/inputs"
declare -A DIR ARGS
DIR[lud]=dense-linear-algebra/lud;      ARGS[lud]="RUN_INPUT=$T/dense-linear-algebra/lud/2048.dat"
DIR[spmv]=sparse-linear-algebra/spmv;   ARGS[spmv]="RUN_INPUT=$D/csr_medium.dat"
DIR[bfs]=graph-traversal/bfs;           ARGS[bfs]="RUN_INPUT=$T/graph-traversal/bfs/graph65536.txt"
DIR[crc]=combinational-logic/crc;       ARGS[crc]="RUN_INPUT=$D/crc_medium.dat"
DIR[nw]=dynamic-programming/nw;         ARGS[nw]="RUN_SIZE=4096"
DIR[srad]=structured-grids/srad;        ARGS[srad]="RUN_SIZE=2048"
DIR[cfd]=unstructured-grids/cfd;        ARGS[cfd]="RUN_INPUT=$T/unstructured-grids/cfd/fvcorr.domn.193K"
DIR[kmeans]=dense-linear-algebra/kmeans;ARGS[kmeans]="RUN_INPUT=$T/dense-linear-algebra/kmeans/819200.txt"
DIR[nqueens]=branch-and-bound/nqueens;  ARGS[nqueens]="RUN_SIZE=14"
DIR[hmm]=graphical-models/hmm;          ARGS[hmm]="RUN_SIZE=120"
DIR[swat]=dynamic-programming/swat;     ARGS[swat]="RUN_INPUT=$T/dynamic-programming/swat/query3K1 RUN_INPUT2=$T/dynamic-programming/swat/sampledb3K1"
DIR[tdm]=finite-state-machine/tdm;      ARGS[tdm]="RUN_INPUT=$T/finite-state-machine/tdm/sim-64-size500.csv"
DIR[gem]=n-body-methods/gem;            ARGS[gem]="RUN_INPUT=$T/n-body-methods/gem/Mb.Hhelix.bondi"
DIR[fft]=spectral-methods/fft;          ARGS[fft]="RUN_SIZE=4"
APPS="lud spmv bfs crc nw srad cfd kmeans nqueens hmm swat tdm gem fft"; [ -n "$ONLY" ] && APPS="${ONLY//,/ }"
snap() { local g l f; l=$(cut -d' ' -f1 /proc/loadavg); f=$("$HERE/scripts/system_clear.sh" --gpu $GPU_INDEX | sed -n 's/.*foreign_procs=\([0-9]*\).*/\1/p'); echo "$l:$f"; }
echo "app,toolchain,device,launch,status,median_ms,mean_ms,min_ms,max_ms,load_before,foreign_gpu_before,load_after,foreign_gpu_after" > "$OUT/raw.csv"
# ---- build everything first (no compilation while timing) ----
for a in $APPS; do for tc in clang nvhpc; do for dev in $DEVICES; do
  make -C "$HERE/omp/${DIR[$a]}" build DEVICE=$dev TOOLCHAIN=$tc >"$OUT/$a.$tc.$dev.build.log" 2>&1 || echo "BLOCKED_BUILD $a $tc $dev" | tee -a "$OUT/blocked.txt"
done; done; done
skip=" "
for a in $APPS; do for dev in $DEVICES; do for L in $(seq 1 $LAUNCHES); do
  order="clang nvhpc"; [ $((L % 2)) = 0 ] && order="nvhpc clang"
  for tc in $order; do
    key="$a/$tc/$dev"; case "$skip" in *" $key "*) continue;; esac
    grep -q "BLOCKED_BUILD $a $tc $dev" "$OUT/blocked.txt" 2>/dev/null && continue
    waited=0; until "$HERE/scripts/system_clear.sh" --gpu $GPU_INDEX --max-load 32 --quiet; do sleep 20; waited=$((waited+20)); [ $waited -ge 600 ] && break; done
    if [ $waited -ge 600 ]; then echo "$a,$tc,$dev,$L,SKIPPED_BUSY,,,,,,,," >> "$OUT/raw.csv"; continue; fi
    b=$(snap); off=$([ $dev = cpu ] && echo DISABLED || echo MANDATORY)
    extra=""; [ $dev = cpu ] && extra="OMP_NUM_THREADS=32 OMP_PROC_BIND=close OMP_PLACES=cores"
    log="$OUT/$a.$tc.$dev.$L.log"
    env CUDA_VISIBLE_DEVICES=$GPU_INDEX OMP_TARGET_OFFLOAD=$off OMP_THREAD_LIMIT=2048 $extra timeout 600 make -C "$HERE/omp/${DIR[$a]}" run DEVICE=$dev TOOLCHAIN=$tc RUN_REPEATS=10 RUN_WARMUP=2 ${ARGS[$a]} >"$log" 2>&1; rc=$?
    af=$(snap); line=$(grep '^DWARF_RESULT' "$log" | tail -1)
    f() { echo "$line" | tr ',' '\n' | sed -n "s/^$1=//p"; }
    if [ $rc = 124 ]; then st=TIMEOUT; skip="$skip$key "; elif [ -z "$line" ]; then st=BLOCKED_RUNTIME; skip="$skip$key "; elif [ "$(f valid)" != 1 ]; then st=FAIL_VALIDATION
    else st=OK; fi
    lb=${b%%:*}; fb=${b##*:}; la=${af%%:*}; fa=${af##*:}
    if [ $st = OK ] && { [ "${fa:-0}" -gt 0 ] || awk -v l="$la" 'BEGIN{exit !(l>=32)}'; }; then st=CONTAMINATED; fi
    echo "$a,$tc,$dev,$L,$st,$(f median_ms),$(f mean_ms),$(f min_ms),$(f max_ms),$lb,$fb,$la,$fa" | tee -a "$OUT/raw.csv"
  done
done; done; done
python3 "$HERE/scripts/perf_summarize.py" "$OUT/raw.csv" > "$OUT/summary.txt"; cat "$OUT/summary.txt"
