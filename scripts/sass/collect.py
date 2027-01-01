#!/usr/bin/env python3
"""Collect Nsight Compute pages (details + SASS source page with per-instruction counts and stall samples) for the dominant kernels of every (app, toolchain) on the H100.
The kernels come from the Nsight Systems bundles of an earlier analysis run (analysis/gpu_collect.py), so the same normalised kernel names are used for every toolchain.
Resumable: a kernel with its outputs present is skipped. Exit status 0 = everything collected, 75 = time budget reached with work left, 1 = nothing could be collected.
   python3 -I scripts/sass/collect.py --out DIR [--apps a,b] [--configs c,d] [--bundles omp/results/analysis-run5-gpu] [--top 2] [--budget-min 100]"""
import argparse, glob, json, os, re, subprocess, sys, time
HERE = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(HERE, "analysis")); import apps as A
NCU = "/opt/nvidia/hpc_sdk/Linux_x86_64/25.7/compilers/bin/ncu"
APP_ORDER = "crc nqueens hmm swat lud kmeans nw srad tdm cfd bfs gem fft spmv".split()
CONFIGS = "cuda omp-clang omp-nvhpc openacc sycl ocl-nvidia hip".split()
def build_cmd(app, cfg, reps, warm):   # same commands as analysis/gpu_collect.py
    a = A.APPS[app]; e = dict(CUDA_VISIBLE_DEVICES="0", OMP_THREAD_LIMIT="2048", OMP_NUM_THREADS=str(A.NTHR))
    if cfg.startswith("omp-"):
        e["OMP_TARGET_OFFLOAD"] = "MANDATORY"
        return e, ["make", "-s", "-C", f"{HERE}/omp/{a['omp_dir']}", "run", "DEVICE=h100", f"TOOLCHAIN={cfg[4:]}", f"RUN_REPEATS={reps}", f"RUN_WARMUP={warm}"] + a["omp_args"]
    if cfg in ("cuda", "sycl", "openacc", "hip"):
        d = a["ocl_dir"]
        if cfg == "openacc": d = d.replace("sparse-linear-algebra/SPMV", "sparse-linear-algebra/spmv").replace("n-body-methods/gem", "n-body-methods/gem-dwarf")
        return e, ["make", "-s", "-C", f"{HERE}/{cfg}/{d}", "run", "GPU_INDEX=0", f"DWARF_REPEATS={reps}", f"DWARF_WARMUP={warm}", f"RUN_ARGS={a['ocl_args']}"] + (["ACC_TARGET=gpu"] if cfg == "openacc" else []) + (["SYCL_DEVICE=gpu"] if cfg == "sycl" else [])
    return e, ["make", "-s", "-C", f"{HERE}/opencl/{a['ocl_dir']}", "run", "OCL_VENDOR=nvidia", "GPU_INDEX=0", f"DWARF_REPEATS={reps}", f"DWARF_WARMUP={warm}", f"RUN_ARGS={a['ocl_args']}"]
def top_kernels(bundle_dir, app, cfg, n):
    src = cfg if cfg != "hip" else "hip"
    for d in [bundle_dir, os.path.join(HERE, "omp/results/analysis-run6-gpu")]:
        p = os.path.join(d, f"{app}.{src}.bundle.json")
        if os.path.exists(p):
            k = json.load(open(p))["kernels"]; tot = sum(v["ms_per_rep"] for v in k.values()) or 1
            return [(name, v["ms_per_rep"]) for name, v in sorted(k.items(), key=lambda kv: -kv[1]["ms_per_rep"])[:n] if v["ms_per_rep"] >= 0.02 * tot]
    return []
def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--out", required=True); ap.add_argument("--apps", default=",".join(APP_ORDER)); ap.add_argument("--configs", default=",".join(CONFIGS))
    ap.add_argument("--bundles", default=os.path.join(HERE, "omp/results/analysis-run5-gpu")); ap.add_argument("--top", type=int, default=2); ap.add_argument("--budget-min", type=float, default=100); o = ap.parse_args()
    os.makedirs(o.out, exist_ok=True); t0 = time.time(); todo = done = failed = 0; left = False
    for app in o.apps.split(","):
        for cfg in o.configs.split(","):
            for key, ms in top_kernels(o.bundles, app, cfg, o.top):
                tag = f"{app}.{cfg}.{re.sub(r'[^A-Za-z0-9_]+', '_', key)[:60]}"; rep = os.path.join(o.out, tag)
                if os.path.exists(rep + ".sass.csv") and os.path.getsize(rep + ".sass.csv") > 200: done += 1; continue
                todo += 1
                if (time.time() - t0) / 60 > o.budget_min: left = True; continue
                env, cmd = build_cmd(app, cfg, 3, 1); full = dict(os.environ); full.update(env); t1 = time.time()
                try:
                    r = subprocess.run(["taskset", "-c", A.CPUSET, NCU, "--target-processes", "all"] + (["--kernel-name-base", "mangled"] if key.startswith("_Z") else []) + ["--kernel-name", "regex:" + re.escape(key), "--launch-skip", "2", "--launch-count", "1", "--set", "full", "--import-source", "yes", "-f", "-o", rep] + cmd,
                                       env=full, capture_output=True, text=True, timeout=900)
                    open(rep + ".ncu.log", "w").write((r.stdout + r.stderr)[-4000:])
                except subprocess.TimeoutExpired:
                    print(f"{tag}: ncu timed out", flush=True); failed += 1; continue
                if not os.path.exists(rep + ".ncu-rep"): print(f"{tag}: no report ({(r.stdout + r.stderr).strip().splitlines()[-1][:100] if (r.stdout + r.stderr).strip() else 'no output'})", flush=True); failed += 1; continue
                for page, extra, suffix in (("details", [], ".details.csv"), ("source", ["--print-source", "sass"], ".sass.csv")):
                    with open(rep + suffix, "w") as f: subprocess.run([NCU, "--import", rep + ".ncu-rep", "--page", page, "--csv"] + extra, stdout=f, stderr=subprocess.DEVNULL)
                os.remove(rep + ".ncu-rep") if os.environ.get("KEEP_NCU_REP") is None else None
                done += 1; print(f"{tag}: ok ({time.time() - t1:.0f}s)", flush=True)
    print(f"collected {done}, remaining in budget {todo - (0 if not left else 0)}, failed {failed}, budget exhausted: {left}")
    sys.exit(75 if left else (0 if done else 1))
main()
