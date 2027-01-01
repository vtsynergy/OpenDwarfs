#!/bin/bash
# =============================================================================
# Generate the HIP tree from the CUDA tree, build it, and run each build once for validation (NOT a timing run).
# Run it on hudson inside a Slurm job (scripts/slurm/hip_port.sbatch); it needs the NVIDIA GPU only for the validation runs.
#   scripts/hip_port.sh [--only a,b] [--backends "nvidia cpu"] [--convert-only] [--no-convert] [--outdir DIR] [--ext cpp]
# Generation, per application directory (all steps are deterministic, so hip/ can be regenerated at any time):
#   1. copy cuda/<dir> to hip/<dir> (build products, results, repro excluded)
#   2. hipify-perl on every source that mentions CUDA (kernel launches become hipLaunchKernelGGL)
#   3. renames of the suite's own helpers: dwarf_cuda.h -> dwarf_hip.h, CUDA_CHECK -> HIP_CHECK, ...; .cu -> .hip.cpp, .cuh -> .hip.h
#   4. patches from hip/patches/<app>.patch (hand fixes, applied last; empty until a build needs one)
# hipify warnings are kept in OUT/hipify-warnings.txt. Existing hip/<dir> is only replaced with --force.
# =============================================================================
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$HERE/toolchains/env.sh"
OUT="$HERE/omp/results/hip-port-$(date +%Y%m%d-%H%M%S)"; ONLY=""; BACKENDS="nvidia cpu"; CONVERT=1; BUILD=1; FORCE=0; HIPIFY="${HIPIFY:-}"
while [ $# -gt 0 ]; do case $1 in --only) ONLY=$2; shift 2;; --backends) BACKENDS=$2; shift 2;; --outdir) OUT=$2; shift 2;; --convert-only) BUILD=0; shift;; --no-convert) CONVERT=0; shift;; --force) FORCE=1; shift;; *) shift;; esac; done
mkdir -p "$OUT"; exec > >(tee -a "$OUT/hip_port.log") 2>&1
[ -z "$HIPIFY" ] && for c in "$HIP_PATH/bin/hipify-perl" "$HIP_HEADERS/bin/hipify-perl" "$(command -v hipify-perl)"; do [ -x "$c" ] && HIPIFY=$c && break; done
declare -A CDIR OARGS CARGS ODIR; TO="$HERE/omp/test"; TC="$HERE/opencl/test"; D="$HERE/data/inputs"
reg() { ODIR[$1]=$2; CDIR[$1]=$3; OARGS[$1]="$4"; CARGS[$1]="$5"; }
eval "$(grep '^reg ' "$HERE/scripts/perf_final.sh")"
APPS="lud kmeans spmv cfd srad gem fft bfs nw swat hmm tdm crc nqueens"; [ -n "$ONLY" ] && APPS="${ONLY//,/ }"
echo "hip_port: $(date) on $(hostname); HIPIFY=${HIPIFY:-none} HIP_PATH=$HIP_PATH HIPCPU_PREFIX=$HIPCPU_PREFIX backends=$BACKENDS apps=$APPS"
if [ $CONVERT = 1 ]; then
  [ -n "$HIPIFY" ] || echo "NOTE: hipify-perl not found (set HIPIFY=/path/to/hipify-perl); using the fallback converter for every file"
  : > "$OUT/hipify-warnings.txt"; echo "app,file,converter" > "$OUT/converters.csv"
  mkdir -p "$HERE/hip/include"; for f in common_args.c common_args.h; do [ -e "$HERE/hip/include/$f" ] || cp "$HERE/cuda/include/$f" "$HERE/hip/include/$f"; done
  for a in $APPS; do
    src="$HERE/cuda/${CDIR[$a]}"; dst="$HERE/hip/${CDIR[$a]}"
    if [ -e "$dst/.generated" ] && [ $FORCE = 0 ]; then echo "SKIP $a: $dst already generated (use --force to regenerate)"; continue; fi   # no marker = an interrupted run: regenerate
    rm -rf "$dst"; mkdir -p "$dst"
    (cd "$src" && tar cf - --exclude='build' --exclude='build-*' --exclude=results --exclude=repro --exclude='*.o' .) | (cd "$dst" && tar xf -)
    # 2. convert every source that mentions CUDA: hipify-perl first; the fallback converter when hipify-perl is missing, fails, or leaves CUDA names behind
    while IFS= read -r f; do
      rel=${f#$dst/}; how=none
      if [ -n "$HIPIFY" ]; then
        "$HIPIFY" "$f" > "$f.hip" 2> "$f.warn"; rc=$?
        if [ $rc = 0 ] && [ -s "$f.hip" ] && ! grep -q -E '\bcuda[A-Z][A-Za-z]*' "$f.hip"; then mv "$f.hip" "$f"; how=hipify
          # hipify-perl keeps the <<<...>>> launch syntax, which HIP-CPU does not accept: write launches as hipLaunchKernelGGL
          if grep -q '<<<' "$f"; then python3 -I "$HERE/hip/tools/cuda2hip_fallback.py" --launches-only "$f" > "$f.hip" 2> "$f.fb" && [ -s "$f.hip" ] && mv "$f.hip" "$f" && how=hipify+launches; fi; fi
        sed "s|^|$a: $rel: |" "$f.warn" >> "$OUT/hipify-warnings.txt"
      fi
      if [ $how = none ]; then
        if python3 -I "$HERE/hip/tools/cuda2hip_fallback.py" "$f" > "$f.hip" 2> "$f.fb" && [ -s "$f.hip" ]; then mv "$f.hip" "$f"; how=fallback; sed "s|^|$a: $rel: |" "$f.fb" >> "$OUT/hipify-warnings.txt"
        else how=UNCONVERTED; sed "s|^|$a: $rel: FALLBACK FAILED: |" "$f.fb" >> "$OUT/hipify-warnings.txt"; fi
      fi
      echo "$a,$rel,$how" >> "$OUT/converters.csv"; rm -f "$f.warn" "$f.hip" "$f.fb"
    done < <(grep -rIlE '\bcuda[A-Z]|__global__|<<<[^"]*>>>' "$dst" --include='*.cu' --include='*.cuh' --include='*.c' --include='*.cpp' --include='*.h')   # only files with CUDA calls or kernels (hipify-perl adds a HIP include to every file it touches)
    # 3. suite helper names and file extensions
    while IFS= read -r f; do
      sed -i -e 's/dwarf_cuda\.h/dwarf_hip.h/g' -e 's/dwarf_cuda_init/dwarf_hip_init/g' -e 's/CUDA_CHECK_LAUNCH/HIP_CHECK_LAUNCH/g' -e 's/CUDA_CHECK/HIP_CHECK/g' -e 's/CUDA_SYNC_LAUNCH/HIP_SYNC_LAUNCH/g' \
          -e 's/\.cuh\b/.hip.h/g' -e 's/\.cu\b/.hip.cpp/g' "$f"
    done < <(find "$dst" -type f \( -name '*.cu' -o -name '*.cuh' -o -name '*.c' -o -name '*.cpp' -o -name '*.h' -o -name 'Makefile' \))
    sed -i -e 's/EXTRA_CUDAFLAGS/EXTRA_HIPFLAGS/g' -e 's/CUDACC=\.\.\./HIP_BACKEND=nvidia|cpu/' -e 's/# CUDA build/# HIP build (generated from the CUDA tree by scripts\/hip_port.sh)/' "$dst/Makefile"
    find "$dst" -type f -name '*.cu' | while read -r f; do mv "$f" "${f%.cu}.hip.cpp"; done
    find "$dst" -type f -name '*.cuh' | while read -r f; do mv "$f" "${f%.cuh}.hip.h"; done
    # 4. hand patches
    if [ -s "$HERE/hip/patches/$a.patch" ]; then (cd "$HERE/hip" && patch -p1 < "patches/$a.patch") || echo "PATCH_FAILED $a"; fi
    touch "$dst/.generated"; echo "generated hip/${CDIR[$a]}"
  done
  echo "hipify warnings: $(wc -l < "$OUT/hipify-warnings.txt") lines in $OUT/hipify-warnings.txt"
fi
[ $BUILD = 1 ] || exit 0
echo "app,backend,build,run,valid,detail" > "$OUT/matrix.csv"
for a in $APPS; do for b in $BACKENDS; do
  d="$HERE/hip/${CDIR[$a]}"; [ "$b" = cpu ] && [ ! -d "$HIPCPU_PREFIX/include/hip" ] && { echo "$a,$b,SKIPPED,,,no HIP-CPU at $HIPCPU_PREFIX" >> "$OUT/matrix.csv"; continue; }
  if ! make -C "$d" build HIP_BACKEND=$b HIP_DRIVER="${HIP_DRIVER:-hipcc}" ${HIPXFLAG:+HIPXFLAG="$HIPXFLAG"} > "$OUT/$a.$b.build.log" 2>&1; then echo "$a,$b,BLOCKED_BUILD,,,$(grep -m1 -i -E 'error' "$OUT/$a.$b.build.log" | tr ',' ';' | cut -c1-160)" | tee -a "$OUT/matrix.csv"; continue; fi
  log="$OUT/$a.$b.run.log"; tmo=600
  if [ "$b" = nvidia ]; then timeout $tmo make -C "$d" run HIP_BACKEND=$b HIP_DRIVER="${HIP_DRIVER:-hipcc}" GPU_INDEX=0 DWARF_REPEATS=1 DWARF_WARMUP=0 RUN_ARGS="${CARGS[$a]}" > "$log" 2>&1; rc=$?
  else timeout $tmo env OMP_NUM_THREADS=16 make -C "$d" run HIP_BACKEND=$b DWARF_REPEATS=1 DWARF_WARMUP=0 RUN_ARGS="${CARGS[$a]}" > "$log" 2>&1; rc=$?; fi
  line=$(grep -a '^DWARF_RESULT' "$log" | tail -1); v=$(echo "$line" | tr ',' '\n' | sed -n 's/^valid=//p')
  if [ $rc = 124 ]; then st=TIMEOUT; elif [ -z "$line" ]; then st=BLOCKED_RUNTIME; else st=RAN; fi
  echo "$a,$b,OK,$st,${v:-},$(echo "$line" | tr ',' ' ' | cut -c1-120)" | tee -a "$OUT/matrix.csv"
done; done
echo "done: $OUT/matrix.csv"
