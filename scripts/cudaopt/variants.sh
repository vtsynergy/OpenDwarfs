#!/bin/bash
# Generic stage: build one application, check each variant for acceptance, then time all variants interleaved (rotated order, like the timed matrix).
# usage: variants.sh NAME APPDIR ENVVAR "VARIANTS" "RUN_ARGS" OUT [ACCEPT_SCRIPT]
#   APPDIR relative to cuda/; ENVVAR selects the variant (0 = common design). With ENVVAR "@" each variant is written label@KEY=VAL,KEY=VAL (several environment variables); ACCEPT_SCRIPT OUT INPUT prints 'variant V ACCEPT|REJECT' lines (default: the application's own SUCCESS line
#   plus an identical result line to the baseline).  BUILD_ONLY=1 stops after the build.  ROUNDS (default 5); DWARF_REPEATS 10 and DWARF_WARMUP 2 as in the reporting job.
NAME="$1"; APPDIR="$2"; ENVVAR="$3"; VARIANTS="$4"; ARGS="$5"; OUT="$6"; ACCEPT="$7"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source /home/nabayanc/SOURCES/OpenDwarfs2.0/toolchains/env.sh >/dev/null 2>&1
mkdir -p "$OUT"; exec > >(tee "$OUT/log.txt") 2>&1
D="$HERE/cuda/$APPDIR"; CPUSET='0-63,96-159'; ROUNDS=${ROUNDS:-5}
venv() { local t="$1"; if [ "$ENVVAR" = "@" ]; then [[ "$t" == *@* ]] && echo "${t#*@}" | tr "," " "; else echo "$ENVVAR=$t"; fi; }   # environment assignments of a variant token
vlabel() { echo "${1%%@*}"; }
echo "stage $NAME on $(hostname) $(date); branch $(git -C "$HERE" branch --show-current); variants: $VARIANTS; args: $ARGS"
source "$HERE/scripts/cudaopt/mathvars.sh"
make -C "$D" build "${MATHV[@]}" > "$OUT/build.log" 2>&1 || { echo "BUILD FAILED"; grep -m8 -i -E "error|undefined" "$OUT/build.log" | cut -c1-240; exit 1; }
echo "build ok"; [ -n "$BUILD_ONLY" ] && exit 0
echo "== acceptance (1 repetition per variant)"
for t in $VARIANTS; do v=$(vlabel "$t"); env $(venv "$t") CUDA_VISIBLE_DEVICES=$GPU_INDEX DWARF_REPEATS=1 DWARF_WARMUP=0 make -C "$D" run "${MATHV[@]}" GPU_INDEX=$GPU_INDEX RUN_ARGS="$ARGS" > "$OUT/accept.$v.log" 2>&1; ec=$?; echo "variant $v exit $ec"; [ -z "$BASE_EC" ] && BASE_EC=$ec; done
if [ "${BASE_EC:-1}" -ne 0 ]; then echo "BASELINE RUN FAILED (see $OUT/accept.*.log)"; exit 3; fi
if [ -n "$ACCEPT" ]; then "$ACCEPT" "$OUT" "$ARGS" | tee "$OUT/verdict.txt"
else
  base=$(vlabel "$(echo $VARIANTS | cut -d' ' -f1)"); sig() { grep -a -E "^(SUCCESS|FAILURE)" "$OUT/accept.$1.log" | tail -1; }
  for t in $VARIANTS; do v=$(vlabel "$t"); s=$(sig $v); if [[ "$s" == SUCCESS* ]] && [ "$s" = "$(sig $base)" ]; then echo "variant $v: ACCEPT ($s)"; else echo "variant $v: REJECT (got: ${s:-no result line}; baseline: $(sig $base))"; fi; done | tee "$OUT/verdict.txt"
fi
echo "== timing (interleaved, $ROUNDS rounds, DWARF_REPEATS=10 DWARF_WARMUP=2, pinned like the timed matrix)"
echo "variant,round,median_ms" > "$OUT/results.csv"; read -ra V <<<"$VARIANTS"; n=${#V[@]}
for r in $(seq 1 $ROUNDS); do k=$(( r % n )); for t in "${V[@]:$k}" "${V[@]:0:$k}"; do v=$(vlabel "$t")
  env $(venv "$t") taskset -c $CPUSET make -C "$D" run "${MATHV[@]}" GPU_INDEX=$GPU_INDEX DWARF_REPEATS=10 DWARF_WARMUP=2 RUN_ARGS="$ARGS" > "$OUT/t.$v.$r.log" 2>&1
  echo "$v,$r,$(grep -a '^DWARF_RESULT' "$OUT/t.$v.$r.log" | tail -1 | tr ',' '\n' | sed -n 's/^median_ms=//p')" | tee -a "$OUT/results.csv"
done; done
python3 -I - "$OUT/results.csv" <<'PY'
import csv, statistics as st, sys, collections
d = collections.defaultdict(list)
for r in csv.DictReader(open(sys.argv[1])):
    if r["median_ms"]: d[r["variant"]].append(float(r["median_ms"]))
b = st.median(d[sorted(d)[0]]) if d else None
for v in sorted(d): print(f"variant {v}: n={len(d[v])} median total {st.median(d[v]):9.3f} ms  min {min(d[v]):9.3f}  max {max(d[v]):9.3f}" + (f"  speedup vs variant {sorted(d)[0]}: {b/st.median(d[v]):.2f}x" if b else ""))
PY
awk -F, 'NR>1 && $3+0>0 {n++} END{exit n>0?0:1}' "$OUT/results.csv" || { echo "NO TIMING RESULT"; exit 4; }
