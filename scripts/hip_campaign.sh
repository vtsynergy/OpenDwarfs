#!/bin/bash
# =============================================================================
# HIP campaign (omp/results/PROTOCOL-final.md, Addendum 21): generate the HIP tree, build it with every route that works, validate it,
# audit it against CUDA, and time it in the full matrix. Everything runs inside Slurm jobs on hudson; this script is resumable and is
# called by scripts/slurm/hip_campaign.sbatch once per 4-hour chunk.
#   scripts/hip_campaign.sh --end-epoch SECS [--reserve SECS]
# Exit code: 0 = every stage is finished, 75 = time ran out and work remains (the next chunk continues), 1 = fatal.
#
# Stages (a finished stage has state/<name>.done; delete the file to repeat it; a failed stage has state/<name>.failed):
#   env       record the environment
#   route     find a working way to compile HIP for the NVIDIA GPU: hipcc or nvcc with the HIP headers of the system ROCm, then of the
#             vendored copy; every route that compiles and runs a test program is kept as a candidate (state/route.cand.N.args)
#   hipcpu    find or install HIP-CPU; without it the CPU configuration is dropped and reported, the GPU work continues
#   convert   generate hip/ from cuda/ (hipify-perl, fallback converter per file)
#   build     build each app with each backend; a failed GPU build is retried with the next candidate route
#   validate  run each build once (valid flag of the application)
#   digest    CUDA and HIP builds linked with the shared CUDA runtime; hash of all device-to-host copies compared (GPU only)
#   audit     Nsight trace of each HIP app against the CUDA trace: launches, bytes, allocations
#   timed     run6: the full timed matrix of Addendum 20 plus the HIP configurations, resumable per application
#   timed2    run6-rep2: identical repeat
#   report    omp/results/hip-campaign/REPORT.md
# Nothing here changes a source file except hip/ (generated). A toolchain problem becomes a recorded status, never a rewrite.
# Environment:  HOLD_TIMED=1 stops before the timed stages (to fix the port first).  CODE_FP_CHECK=0 disables the fingerprint guard.
# =============================================================================
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$HERE/toolchains/env.sh"
CAMP="$HERE/omp/results/hip-campaign"; export HIP_STATE="$CAMP/state"; ST="$HIP_STATE"; LG="$CAMP/logs"; mkdir -p "$ST" "$LG"
source "$HERE/scripts/hip_lib.sh"
END_EPOCH=0; RESERVE=900
while [ $# -gt 0 ]; do case $1 in --end-epoch) END_EPOCH=$2; shift 2;; --reserve) RESERVE=$2; shift 2;; *) shift;; esac; done
exec > >(tee -a "$CAMP/campaign.log") 2>&1
declare -A CDIR OARGS CARGS ODIR; TO="$HERE/omp/test"; TC="$HERE/opencl/test"; D="$HERE/data/inputs"
reg() { ODIR[$1]=$2; CDIR[$1]=$3; OARGS[$1]="$4"; CARGS[$1]="$5"; }
eval "$(grep '^reg ' "$HERE/scripts/perf_final.sh")"
APPS="lud kmeans spmv cfd srad gem fft bfs nw swat hmm tdm crc nqueens"
CPUSET='0-63,96-159'; ARCH="-gencode arch=compute_$GPU_ARCH_SM,code=sm_$GPU_ARCH_SM"; VEC="$HERE/scripts/hip_probe/vecadd.cpp"
BASE_CFGS="omp-clang omp-nvhpc opencl opencl-intel openacc cuda sycl opencl-lutconst cuda-lutconst opencl-resident cuda-resident sycl-resident"
NEED_MORE=0
log()  { echo "[$(date +%F' '%T)] $*"; }
left() { if [ "$END_EPOCH" = 0 ]; then echo 999999; else echo $(( END_EPOCH - $(date +%s) )); fi; }
enough() { [ "$(left)" -gt "${1:-$RESERVE}" ]; }
stage() {  # stage <name> <function> [args]: skip finished stages, keep the time reserve, record the outcome
  local n=$1; shift
  [ -e "$ST/$n.done" ] && return 0
  if ! enough; then log "TIME: not starting stage $n ($(left) s left)"; NEED_MORE=1; return 75; fi
  log "=== stage $n"; "$@"; local rc=$?
  if [ $rc = 0 ]; then touch "$ST/$n.done"; rm -f "$ST/$n.failed"; log "stage $n done"
  elif [ $rc = 75 ]; then NEED_MORE=1; log "stage $n paused (time)"
  else echo $rc > "$ST/$n.failed"; log "stage $n FAILED rc=$rc (later stages continue where they can)"; fi
  return $rc
}
backends() { local b=""; hip_gpu_ready && b="nvidia"; hip_cpu_ready && b="$b cpu"; echo $b; }
code_fp() { ( cd "$HERE" && git ls-files -co --exclude-standard hip cuda opencl omp openacc sycl common toolchains scripts/perf_final.sh scripts/hip_lib.sh 2>/dev/null | sort | xargs sha256sum 2>/dev/null | sha256sum | cut -d' ' -f1 ); }

# ---------------------------------------------------------------- env
st_env() {
  { date; hostname; echo "job=${SLURM_JOB_ID:-none}"; nvidia-smi --query-gpu=name,driver_version,compute_cap --format=csv,noheader | head -2
    lscpu | grep -E 'Model name|^CPU\(s\)|Socket|Thread'; echo "nvcc: $("$NVHPC_CUDA_ROOT/bin/nvcc" --version 2>&1 | tail -1)"; g++ --version | head -1
    echo "HIP_PATH=$HIP_PATH HIP_HEADERS=$HIP_HEADERS HIPCPU_PREFIX=$HIPCPU_PREFIX"; cat "$HIP_HEADERS/PROVENANCE" 2>/dev/null
    echo "git HEAD: $(git -C "$HERE" rev-parse HEAD)"; echo "modified tracked files: $(git -C "$HERE" status --short | grep -vc '^??')"; } > "$CAMP/environment.txt" 2>&1
}

# ---------------------------------------------------------------- route (HIP on the NVIDIA GPU)
st_route() {
  rm -f "$ST"/route.cand.*.args "$ST/route.args" "$ST/route.none"; local n=0 t="$LG/route"; mkdir -p "$t"; : > "$t/summary.txt"
  local p
  for p in "${HIP_PATH:-}" "$HIP_HEADERS"; do
    [ -n "$p" ] && [ -d "$p/include/hip/nvidia_detail" ] || { echo "no NVIDIA headers in '$p'" >> "$t/summary.txt"; continue; }
    local cands=(); [ -x "$p/bin/hipcc" ] && cands+=("hipcc|" "hipcc|-x cu"); cands+=("nvcc|")
    local c d x exe out
    for c in "${cands[@]}"; do
      d=${c%%|*}; x=${c#*|}; exe="$t/vec.$n"
      if [ "$d" = hipcc ]; then env CUDA_PATH="$NVHPC_CUDA_ROOT" HIP_PLATFORM=nvidia HIP_COMPILER=nvcc HIP_RUNTIME=cuda "$p/bin/hipcc" $x -O3 $ARCH "$VEC" -o "$exe" > "$exe.log" 2>&1
      else "$NVHPC_CUDA_ROOT/bin/nvcc" -x cu -D__HIP_PLATFORM_NVIDIA__ -I"$p/include" -O3 $ARCH "$VEC" -o "$exe" > "$exe.log" 2>&1; fi
      if [ -x "$exe" ] && out=$(CUDA_VISIBLE_DEVICES=$GPU_INDEX timeout 120 "$exe" 2>&1) && echo "$out" | grep -q 'mismatches=0 atomic_count=1000'; then
        { echo "HIP_DRIVER=$d"; echo "HIP_PATH=$p"; echo "HIPCC=$p/bin/hipcc"; [ -n "$x" ] && echo "HIPXFLAG=$x"; } > "$ST/route.cand.$n.args"
        echo "OK   $d '$x' headers=$p : $out" >> "$t/summary.txt"; n=$((n+1))
      else echo "FAIL $d '$x' headers=$p : $(grep -m1 -i error "$exe.log" | cut -c1-200)" >> "$t/summary.txt"; fi
    done
  done
  cat "$t/summary.txt"
  if [ $n = 0 ]; then touch "$ST/route.none"; log "route: no way to compile HIP for the NVIDIA GPU; the GPU configuration is dropped"; else cp "$ST/route.cand.0.args" "$ST/route.args"; log "route: $n candidate(s); default = $(tr '\n' ' ' < "$ST/route.args")"; fi
  return 0
}

# ---------------------------------------------------------------- HIP-CPU
st_hipcpu() {
  rm -f "$ST/hipcpu.ready" "$ST/hipcpu.none"
  if [ ! -d "$HIPCPU_PREFIX/include/hip" ]; then log "hipcpu: not installed; trying to fetch it (needs network)"; timeout 180 "$HERE/toolchains/install-hip-cpu.sh" > "$LG/hipcpu-install.log" 2>&1; tail -3 "$LG/hipcpu-install.log"; fi
  if [ -d "$HIPCPU_PREFIX/include/hip" ]; then
    local exe="$LG/route/vec.cpu"; mkdir -p "$LG/route"
    g++ -O3 -std=c++17 -w -I"$HIPCPU_PREFIX/include" -I"${INTEL_TBB_LIB%/lib}/include" "$VEC" -o "$exe" -L"$INTEL_TBB_LIB" -Wl,-rpath,"$INTEL_TBB_LIB" -ltbb -lpthread > "$exe.log" 2>&1 && log "hipcpu test program: $(timeout 120 "$exe" 2>&1 | tail -1)" || log "hipcpu test program did not compile: $(grep -m1 -i error "$exe.log" | cut -c1-200)"
    # TBB for the C++17 parallel algorithms: the system copy if it has headers and a link library, else the oneAPI copy of the Intel OpenCL runtime
    local tbbf=""; if ! echo '#include <tbb/tbb.h>' | g++ -x c++ -std=c++17 -fsyntax-only - 2>/dev/null || [ ! -e /usr/lib/x86_64-linux-gnu/libtbb.so ]; then
      [ -n "${INTEL_TBB_LIB:-}" ] && [ -d "${INTEL_TBB_LIB%/lib}/include/tbb" ] && tbbf="-I${INTEL_TBB_LIB%/lib}/include -L$INTEL_TBB_LIB -Wl,-rpath,$INTEL_TBB_LIB"; fi
    { echo "HIPCPU_PREFIX=$HIPCPU_PREFIX"; [ -n "$tbbf" ] && printf 'TBB_INC=%s\nTBB_LIB=%s\n' "${INTEL_TBB_LIB%/lib}/include" "$INTEL_TBB_LIB"; } > "$ST/cpu.args"; touch "$ST/hipcpu.ready"; log "hipcpu: using $HIPCPU_PREFIX ($(cat "$HIPCPU_PREFIX/COMMIT" 2>/dev/null))"
  else touch "$ST/hipcpu.none"; log "hipcpu: not available; the CPU configuration is dropped (install it with toolchains/install-hip-cpu.sh on a login node, then delete state/hipcpu.done and state/hipcpu.none)"; fi
  return 0
}

# ---------------------------------------------------------------- convert
st_convert() {
  "$HERE/scripts/hip_port.sh" --convert-only --outdir "$LG/convert" > "$LG/convert.out" 2>&1; tail -4 "$LG/convert.out"
  local a miss=""; for a in $APPS; do [ -e "$HERE/hip/${CDIR[$a]}/.generated" ] || miss="$miss $a"; done
  [ -z "$miss" ] || { log "convert: not generated:$miss"; return 1; }
  [ -s "$LG/convert/converters.csv" ] && log "converters: $(cut -d, -f3 "$LG/convert/converters.csv" | sort | uniq -c | tr '\n' ' ')"
}

# ---------------------------------------------------------------- build
st_build() {
  local a b m d i e cf
  for a in $APPS; do for b in $(backends); do
    m="$ST/build.$a.$b.status"; [ -e "$m" ] && continue
    enough 600 || return 75
    d="$HERE/hip/${CDIR[$a]}"; [ -e "$d/.generated" ] || { echo "BLOCKED_BUILD no generated source" > "$m"; continue; }
    if [ $b = nvidia ]; then
      i=0; for cf in "$ST"/route.cand.*.args; do
        mapfile -t e < "$cf"; rm -rf "$d/build"
        if env "${e[@]}" timeout 1500 make -C "$d" -j8 build HIP_BACKEND=nvidia > "$LG/build.$a.nvidia.$i.log" 2>&1; then cp "$cf" "$ST/build.$a.nvidia.args"; echo "OK route=$(basename "$cf")" > "$m"; break; fi
        i=$((i+1))
      done
      [ -e "$m" ] || echo "BLOCKED_BUILD $(grep -h -m1 -i -E 'error' "$LG/build.$a.nvidia."*.log | head -1 | cut -c1-200)" > "$m"
    else
      hip_args $a cpu; rm -rf "$d/build-cpu"   # binaries built on another host (the shared tree) must never count as built
      if env "${HIPENV[@]}" timeout 1500 make -C "$d" -j8 build HIP_BACKEND=cpu > "$LG/build.$a.cpu.log" 2>&1; then echo OK > "$m"; else echo "BLOCKED_BUILD $(grep -m1 -i -E 'error' "$LG/build.$a.cpu.log" | cut -c1-200)" > "$m"; fi
    fi
    log "build $a $b: $(cat "$m")"
  done; done
}

# ---------------------------------------------------------------- validate (one run per build; not a timing)
st_validate() {
  local a b m d log rc line v st
  for a in $APPS; do for b in $(backends); do
    m="$ST/validate.$a.$b.status"; [ -e "$m" ] && continue
    grep -q '^OK' "$ST/build.$a.$b.status" 2>/dev/null || { echo "NOT_BUILT" > "$m"; continue; }
    enough 600 || return 75
    d="$HERE/hip/${CDIR[$a]}"; log="$LG/validate.$a.$b.log"; hip_args $a $b
    if [ $b = nvidia ]; then env "${HIPENV[@]}" timeout 600 make -C "$d" run HIP_BACKEND=nvidia GPU_INDEX=$GPU_INDEX DWARF_REPEATS=1 DWARF_WARMUP=0 RUN_ARGS="${CARGS[$a]}" > "$log" 2>&1; rc=$?
    else taskset -c $CPUSET env "${HIPENV[@]}" timeout 300 make -C "$d" run HIP_BACKEND=cpu DWARF_REPEATS=1 DWARF_WARMUP=0 RUN_ARGS="${CARGS[$a]}" > "$log" 2>&1; rc=$?; fi
    line=$(grep -a '^DWARF_RESULT' "$log" | tail -1); v=$(echo "$line" | tr ',' '\n' | sed -n 's/^valid=//p')
    if [ $rc = 124 ]; then st=TIMEOUT; elif [ -z "$line" ]; then st="BLOCKED_RUNTIME $(grep -a -m1 -i -E 'error|abort|terminate|fault' "$log" | cut -c1-160)"; elif [ "$v" = 1 ]; then st="PASS"; else st="FAIL_VALIDATION"; fi
    echo "$st" > "$m"; log "validate $a $b: $st"
  done; done
}

# ---------------------------------------------------------------- digest (HIP vs CUDA, GPU)
st_digest() {
  hip_gpu_ready || { log "digest: no GPU route"; return 0; }
  gcc -shared -fPIC -O2 -o "$ST/libd2h.so" "$HERE/analysis/d2h_digest.c" -ldl > "$LG/d2h-shim.log" 2>&1 || { log "digest: shim did not build"; return 1; }
  local a m dc dh lc lh cd hd
  for a in $APPS; do
    m="$ST/digest.$a.status"; [ -e "$m" ] && continue
    grep -q '^OK' "$ST/build.$a.nvidia.status" 2>/dev/null || { echo "NOT_BUILT" > "$m"; continue; }
    enough 600 || return 75
    dc="$HERE/cuda/${CDIR[$a]}"; dh="$HERE/hip/${CDIR[$a]}"; hip_args $a nvidia
    make -C "$dc" build BUILD_DIR=build-shared EXTRA_LDLIBS=-cudart=shared > "$LG/digest.$a.cuda.build.log" 2>&1 || { echo "UNKNOWN cuda shared build failed" > "$m"; continue; }
    env "${HIPENV[@]}" make -C "$dh" build HIP_BACKEND=nvidia BUILD_DIR=build-shared EXTRA_LDLIBS=-cudart=shared > "$LG/digest.$a.hip.build.log" 2>&1 || { echo "UNKNOWN hip shared build failed" > "$m"; continue; }
    env LD_LIBRARY_PATH="$NVHPC_CUDA_ROOT/lib64:${LD_LIBRARY_PATH:-}" LD_PRELOAD="$ST/libd2h.so" timeout 600 make -C "$dc" run BUILD_DIR=build-shared EXTRA_LDLIBS=-cudart=shared GPU_INDEX=$GPU_INDEX DWARF_REPEATS=1 DWARF_WARMUP=0 RUN_ARGS="${CARGS[$a]}" > "$LG/digest.$a.cuda.run.log" 2>&1
    env "${HIPENV[@]}" LD_LIBRARY_PATH="$NVHPC_CUDA_ROOT/lib64:${LD_LIBRARY_PATH:-}" LD_PRELOAD="$ST/libd2h.so" timeout 600 make -C "$dh" run HIP_BACKEND=nvidia BUILD_DIR=build-shared EXTRA_LDLIBS=-cudart=shared GPU_INDEX=$GPU_INDEX DWARF_REPEATS=1 DWARF_WARMUP=0 RUN_ARGS="${CARGS[$a]}" > "$LG/digest.$a.hip.run.log" 2>&1
    cd=$(grep -a '^D2H_DIGEST' "$LG/digest.$a.cuda.run.log" | grep -v 'calls=0 ' | tail -1); hd=$(grep -a '^D2H_DIGEST' "$LG/digest.$a.hip.run.log" | grep -v 'calls=0 ' | tail -1)
    if [ -z "$cd" ] || [ -z "$hd" ]; then echo "UNKNOWN no digest (cuda='$cd' hip='$hd')" > "$m"
    elif [ "$cd" = "$hd" ]; then echo "IDENTICAL $cd" > "$m"; else echo "DIFFERENT cuda: $cd | hip: $hd" > "$m"; fi
    log "digest $a: $(cat "$m")"
  done
}

# ---------------------------------------------------------------- audit (Nsight traces, HIP vs CUDA)
st_audit() {
  hip_gpu_ready || { log "audit: no GPU route"; return 0; }
  local AUD="$HERE/omp/results/analysis-run6-gpu" a rc; mkdir -p "$AUD"
  export TMPDIR="$LG/tmp.$$"; mkdir -p "$TMPDIR"   # nsys writes to $TMPDIR/nvidia; /tmp/nvidia on the node can belong to another user
  for a in $APPS; do
    [ -e "$ST/audit.$a.status" ] && continue
    grep -q '^OK' "$ST/build.$a.nvidia.status" 2>/dev/null || { echo NOT_BUILT > "$ST/audit.$a.status"; continue; }
    enough 600 || return 75
    hip_args $a nvidia
    env "${HIPENV[@]}" timeout 900 python3 -I "$HERE/analysis/gpu_collect.py" --app $a --config hip --out "$AUD" > "$AUD/$a.hip.collect.out" 2>&1; rc=$?
    if [ -s "$AUD/$a.hip.bundle.json" ]; then
      # the CUDA bundle is collected in the same chunk so that both traces come from the same machine state
      env timeout 900 python3 -I "$HERE/analysis/gpu_collect.py" --app $a --config cuda --out "$AUD" > "$AUD/$a.cuda.collect.out" 2>&1
      echo "COLLECTED" > "$ST/audit.$a.status"
    else echo "FAILED rc=$rc $(tail -1 "$AUD/$a.hip.collect.out" | cut -c1-160)" > "$ST/audit.$a.status"; fi
    log "audit $a: $(cat "$ST/audit.$a.status")"
  done
  python3 -I - "$AUD" "$CAMP/audit.csv" <<'PY'
import csv, json, os, sys
d, out = sys.argv[1], sys.argv[2]
def facts(p):
    b = json.load(open(p)); m = b.get("memcpy", {}); n = b.get("reps", 5)
    return dict(launches=round(b["launches_per_rep"], 2), h2d=sum(v["bytes"] for k, v in m.items() if k == "1") / n, d2h=sum(v["bytes"] for k, v in m.items() if k == "2") / n,
                alloc=round(sum(v["count_per_rep"] for n, v in b["api"].items() if v["bucket"] == "alloc" and "Host" not in n), 2), window_ms=round(b["window_ms_per_rep"], 3))
rows = []
for a in "lud kmeans spmv cfd srad gem fft bfs nw swat hmm tdm crc nqueens".split():
    ph, pc = f"{d}/{a}.hip.bundle.json", f"{d}/{a}.cuda.bundle.json"
    if not (os.path.exists(ph) and os.path.exists(pc)): rows.append(dict(app=a, status="missing bundle")); continue
    h, c = facts(ph), facts(pc)
    rows.append(dict(app=a, status="equal" if all(h[k] == c[k] for k in ("launches", "h2d", "d2h", "alloc")) else "DIFFERENT", **{f"hip_{k}": v for k, v in h.items()}, **{f"cuda_{k}": v for k, v in c.items()}))
keys = sorted({k for r in rows for k in r}, key=lambda k: (k != "app", k != "status", k))
with open(out, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(rows)
print("audit: " + ", ".join(f"{r['app']}={r['status']}" for r in rows))
PY
  return 0
}

# ---------------------------------------------------------------- timed matrix (resumable per application)
st_cpu_rebuild() {  # HIP-CPU binaries in the shared tree may come from another host; build them here, from scratch
  hip_cpu_ready || return 0
  local a d; for a in $APPS; do d="$HERE/hip/${CDIR[$a]}"; hip_args $a cpu; rm -rf "$d/build-cpu"
    env "${HIPENV[@]}" timeout 1500 make -C "$d" -j8 build HIP_BACKEND=cpu > "$LG/build.$a.cpu.timed.log" 2>&1 || { echo "BLOCKED_BUILD hip-cpu $a"; echo "  cpu build failed: $a"; } ; done
}
st_timed() {  # st_timed <outdir>
  local out=$1
  mkdir -p "$out"; [ -d "$out/done" ] && [ -n "$(ls -A "$out/done" 2>/dev/null)" ] || { log "timed: fresh CPU builds for HIP-CPU"; st_cpu_rebuild | grep '^BLOCKED_BUILD' >> "$out/blocked.txt" 2>/dev/null; }
  git -C "$HERE" show HEAD:opencl/dynamic-programming/swat/runtime.txt > "$HERE/opencl/dynamic-programming/swat/runtime.txt" 2>/dev/null   # a killed chunk may have left it modified
  [ -s "$ST/timed.cfgs" ] || { local c="$BASE_CFGS"; hip_gpu_ready && c="$c hip"; hip_cpu_ready && c="$c hip-cpu"; echo "$c" > "$ST/timed.cfgs"; code_fp > "$ST/code.fp"; log "timed: configurations frozen: $c"; }
  if [ "${CODE_FP_CHECK:-1}" = 1 ] && [ "$(code_fp)" != "$(cat "$ST/code.fp")" ]; then log "ABORT timed: sources changed since the matrix was registered (state/code.fp). Restore them, or delete state/timed.cfgs, state/code.fp and $out to start a new matrix."; return 98; fi
  "$HERE/scripts/perf_final.sh" --outdir "$out" --cfgs "$(cat "$ST/timed.cfgs")" --end-epoch "$END_EPOCH" --reserve "$RESERVE"; local rc=$?
  git -C "$HERE" show HEAD:opencl/dynamic-programming/swat/runtime.txt > "$HERE/opencl/dynamic-programming/swat/runtime.txt" 2>/dev/null   # the OpenCL swat run appends to a tracked file
  return $rc
}
st_timed1() { st_timed "$HERE/omp/results/perf-run6"; }
st_timed2() { st_timed "$HERE/omp/results/perf-run6-rep2"; }

# ---------------------------------------------------------------- report
st_report() {
  { echo "# HIP campaign status ($(date))"; echo; echo "- GPU route: $( [ -e "$ST/route.none" ] && echo NONE || tr '\n' ' ' < "$ST/route.args" 2>/dev/null )"
    echo "- HIP-CPU: $( hip_cpu_ready && echo "$HIPCPU_PREFIX $(cat "$HIPCPU_PREFIX/COMMIT" 2>/dev/null)" || echo NOT AVAILABLE )"
    echo "- Frozen timed configurations: $(cat "$ST/timed.cfgs" 2>/dev/null || echo not started)"; echo
    echo "| app | build nvidia | validate nvidia | digest vs CUDA | audit | build cpu | validate cpu |"; echo "|---|---|---|---|---|---|---|"
    local a; for a in $APPS; do f() { cat "$ST/$1" 2>/dev/null | head -1 | cut -c1-70 || echo -; }
      echo "| $a | $(f build.$a.nvidia.status) | $(f validate.$a.nvidia.status) | $(f digest.$a.status) | $(f audit.$a.status) | $(f build.$a.cpu.status) | $(f validate.$a.cpu.status) |"; done
    echo; echo "Finished stages: $(ls "$ST"/*.done 2>/dev/null | xargs -n1 basename 2>/dev/null | sed 's/.done//' | tr '\n' ' ')"; echo "Failed stages: $(ls "$ST"/*.failed 2>/dev/null | xargs -n1 basename 2>/dev/null | tr '\n' ' ')"
    for r in perf-run6 perf-run6-rep2; do [ -d "$HERE/omp/results/$r/done" ] && echo "$r: $(ls "$HERE/omp/results/$r/done" | wc -l) of 14 applications finished"; done; } > "$CAMP/REPORT.md"
}

reopen() {  # directives:  stage <names>  |  statuses <globs in state/>  |  unblock <outdir> <cfg> <apps>  |  apps-done <outdir> <apps>
  [ -s "$ST/reopen" ] || return 0
  local kind a b rest; while read -r kind a rest; do case $kind in
    stage) for b in $a $rest; do rm -f "$ST/$b.done" "$ST/$b.failed"; done; rm -f "$ST/ALL_DONE";;
    statuses) for b in $a $rest; do rm -f "$ST"/$b; done;;
    unblock) local cfg=${rest%% *} apps=${rest#* }; for b in $apps; do sed -i "/BLOCKED_BUILD $cfg $b\$/d" "$HERE/omp/results/$a/blocked.txt" 2>/dev/null; done;;
    apps-done) for b in $rest; do rm -f "$HERE/omp/results/$a/done/$b"; done;;
  esac; done < "$ST/reopen"; mv "$ST/reopen" "$ST/reopen.applied.$(date +%s)"; log "reopen applied"
}
log "chunk start: job=${SLURM_JOB_ID:-none} host=$(hostname) left=$(left)s"
reopen
stage env st_env; stage route st_route; stage hipcpu st_hipcpu; stage convert st_convert
if [ -e "$ST/convert.done" ]; then stage build st_build; stage validate st_validate; stage digest st_digest; stage audit st_audit; fi
settled() { [ -e "$ST/$1.done" ] || [ -e "$ST/$1.failed" ]; }
st_report
if [ "${HOLD_TIMED:-0}" = 1 ]; then log "HOLD_TIMED=1: stopped before the timed stages"; exit 0; fi
# Viability gate: the timed matrix is only started when HIP on the GPU works for enough applications, so that node time is not spent on a
# matrix that would have to be repeated once the port is fixed. Override with HIP_MIN_PASS=0 (or delete state/gate.stop after a fix).
gate_ok() {
  [ -s "$ST/timed.cfgs" ] && return 0                   # the matrix has started: never stop it half way
  local pass=0 a; for a in $APPS; do grep -q '^PASS' "$ST/validate.$a.nvidia.status" 2>/dev/null && pass=$((pass+1)); done
  [ "$pass" -ge "${HIP_MIN_PASS:-10}" ] && return 0
  echo "GATE: HIP on the GPU passed validation for $pass of 14 applications (needs ${HIP_MIN_PASS:-10}); the timed matrix is NOT started. See REPORT.md, fix the port, then delete state/{build,validate,digest,audit}.* and resubmit." > "$ST/gate.stop"; cat "$ST/gate.stop"; return 1
}
if [ -e "$ST/convert.done" ] && settled build && settled validate && settled digest && settled audit && ! gate_ok; then exit 1; fi
if [ -e "$ST/convert.done" ] && settled build && settled validate && settled digest && settled audit; then
  stage timed st_timed1
  [ -e "$ST/timed.done" ] && stage timed2 st_timed2
fi
st_report
if [ -e "$ST/timed2.done" ]; then touch "$ST/ALL_DONE"; log "campaign complete"; exit 0; fi
if [ "$NEED_MORE" = 1 ]; then log "work remains; the next chunk continues"; exit 75; fi
log "campaign stopped without finishing (see REPORT.md and the failed stages)"; exit 1
