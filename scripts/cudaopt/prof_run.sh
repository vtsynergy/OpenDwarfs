#!/bin/bash
# Profile the common design and the best optimized variant of hmm, swat, crc and nqueens on the H100: an Nsight Systems run (which kernels carry the device time) and an Nsight Compute "full" set on
# the two kernels with the most device time, plus the SASS of our kernels. Writes raw artifacts only; analysis happens offline. usage: prof_run.sh OUT   (inside Slurm on hudson)
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source /home/nabayanc/SOURCES/OpenDwarfs2.0/toolchains/env.sh >/dev/null 2>&1
OUT="${1:-$HERE/results-cudaopt/prof-$(date +%Y%m%d-%H%M%S)}"; mkdir -p "$OUT/tmp"; exec > >(tee "$OUT/log.txt") 2>&1; export TMPDIR="$OUT/tmp"
NSYS=$(find "$NVHPC_ROOT/compilers/bin" -name nsys 2>/dev/null | head -1); NCU=$(find "$NVHPC_ROOT/compilers/bin" -name ncu 2>/dev/null | head -1); CUOBJ=$(find "$NVHPC_ROOT" -name cuobjdump -type f 2>/dev/null | head -1)
echo "host $(hostname) $(date); nsys=$NSYS ncu=$NCU cuobjdump=$CUOBJ"; "$NCU" --version | tail -2
source "$HERE/scripts/cudaopt/mathvars.sh" > /dev/null
CPUSET='0-63,96-159'; ok=0
# name | app dir | binary | run arguments | variant label | environment of the variant
VARS=(
 "hmm|graphical-models/hmm|hmm|-n 120 -v n|common|CUDAOPT_HMM=0"
 "hmm|graphical-models/hmm|hmm|-n 120 -v n|opt2|CUDAOPT_HMM=2"
 "swat|dynamic-programming/swat|swat|$HERE/opencl/test/dynamic-programming/swat/query3K1 $HERE/opencl/test/dynamic-programming/swat/sampledb3K1|common|SWAT_DESIGN=diag"
 "swat|dynamic-programming/swat|swat|$HERE/opencl/test/dynamic-programming/swat/query3K1 $HERE/opencl/test/dynamic-programming/swat/sampledb3K1|resident|SWAT_DESIGN=resident"
 "crc|combinational-logic/crc|crc|-i $HERE/data/inputs/crc_medium.dat -a|common|CUDAOPT_CRC=0"
 "crc|combinational-logic/crc|crc|-i $HERE/data/inputs/crc_medium.dat -a|opt2|CUDAOPT_CRC=2"
 "nqueens|branch-and-bound/nqueens|nqueens|14|common|CUDAOPT_NQUEENS=0"
 "nqueens|branch-and-bound/nqueens|nqueens|14|opt3|CUDAOPT_NQUEENS=3" )
for spec in "${VARS[@]}"; do
  IFS='|' read -r app dir bin args label envs <<<"$spec"; D="$HERE/cuda/$dir"; tag="$app.$label"; echo "=== $tag"
  make -C "$D" build "${MATHV[@]}" > "$OUT/$tag.build.log" 2>&1 || { echo "build failed for $tag"; continue; }
  cmd=(make -s -C "$D" run "${MATHV[@]}" GPU_INDEX=0 DWARF_REPEATS=3 DWARF_WARMUP=1 RUN_ARGS="$args")
  # 1. where does the device time go (kernels, copies)
  env $envs CUDA_VISIBLE_DEVICES=0 taskset -c $CPUSET "$NSYS" profile -f true --trace=cuda --sample=none --cpuctxsw=none -o "$OUT/$tag" --stats=false "${cmd[@]}" > "$OUT/$tag.nsys.log" 2>&1
  "$NSYS" export --type sqlite -f true -o "$OUT/$tag.sqlite" "$OUT/$tag.nsys-rep" > /dev/null 2>&1
  python3 -I - "$OUT/$tag.sqlite" "$OUT/$tag.kernels.csv" <<'PY'
import sqlite3, sys, collections, csv
db = sqlite3.connect(sys.argv[1]); S = dict(db.execute("select id,value from StringIds")); agg = collections.defaultdict(lambda: [0, 0, 0, 0, 0, 0])
for st, en, sn, rg, gx, bx, lm, ssm in db.execute("select start,end,shortName,registersPerThread,gridX,blockX,localMemoryPerThread,staticSharedMemory from CUPTI_ACTIVITY_KIND_KERNEL"):
    a = agg[S.get(sn, "?")]; a[0] += 1; a[1] += en - st; a[2] = rg; a[3] = gx; a[4] = bx; a[5] = lm
w = csv.writer(open(sys.argv[2], "w")); w.writerow(["kernel", "instances", "total_ms", "registers", "grid_x", "block_x", "local_bytes_per_thread"])
for k, a in sorted(agg.items(), key=lambda kv: -kv[1][1]): w.writerow([k, a[0], f"{a[1]/1e6:.3f}", a[2], a[3], a[4], a[5]])
PY
  head -4 "$OUT/$tag.kernels.csv"
  # 2. why: Nsight Compute, full section set, on the two kernels with the most device time
  for k in $(tail -n +2 "$OUT/$tag.kernels.csv" | head -2 | cut -d, -f1); do
    env $envs CUDA_VISIBLE_DEVICES=0 taskset -c $CPUSET timeout 900 "$NCU" --target-processes all --kernel-name "regex:^$k\$" --launch-skip 2 --launch-count 1 --set full --import-source yes -f -o "$OUT/$tag.$k" "${cmd[@]}" > "$OUT/$tag.$k.ncu.log" 2>&1
    if [ -f "$OUT/$tag.$k.ncu-rep" ]; then "$NCU" --import "$OUT/$tag.$k.ncu-rep" --page details --csv > "$OUT/$tag.$k.details.csv" 2>/dev/null; "$NCU" --import "$OUT/$tag.$k.ncu-rep" --page source --print-source sass --csv > "$OUT/$tag.$k.sass.csv" 2>/dev/null; ok=$((ok+1)); echo "  ncu $k ok"
    else echo "  ncu $k FAILED: $(grep -m2 -i -E 'error|ERR_|permission' "$OUT/$tag.$k.ncu.log" | head -2)"; fi
  done
  [ -n "$CUOBJ" ] && "$CUOBJ" -sass "$D/build/$bin" > "$OUT/$tag.sass.txt" 2>/dev/null
done
rm -rf "$OUT/tmp"; echo "ncu reports written: $ok"; [ "$ok" -gt 0 ]
