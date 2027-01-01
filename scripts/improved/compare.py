#!/usr/bin/env python3
"""Time the common-design source of each open model against its improved/ copy, interleaved, on the H100, with the arguments of the timed matrix.
   python3 -I scripts/improved/compare.py --apps nqueens,crc --models opencl,sycl,openacc,omp-clang,omp-nvhpc --rounds 5 --out DIR [--build-only]
A run is accepted when the program exits 0 and DWARF_RESULT reports valid=1 (the application's own check)."""
import argparse, csv, os, re, statistics as st, subprocess, sys
HERE = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(HERE, "analysis")); import apps as A
def command(app, cfg, improved, reps, warm):
    a = A.APPS[app]; env = dict(CUDA_VISIBLE_DEVICES="0", OMP_THREAD_LIMIT="2048", OMP_NUM_THREADS=str(A.NTHR)); sub = "/improved" if improved else ""
    if cfg.startswith("omp-"):
        env["OMP_TARGET_OFFLOAD"] = "MANDATORY"
        return env, ["make", "-s", "-C", f"{HERE}/omp/{a['omp_dir']}{sub}", "run", "DEVICE=h100", f"TOOLCHAIN={cfg[4:]}", f"RUN_REPEATS={reps}", f"RUN_WARMUP={warm}"] + a["omp_args"]
    d = a["ocl_dir"]
    if cfg == "opencl": return env, ["make", "-s", "-C", f"{HERE}/opencl/{d}{sub}", "run", "OCL_VENDOR=nvidia", "GPU_INDEX=0", f"DWARF_REPEATS={reps}", f"DWARF_WARMUP={warm}", f"RUN_ARGS={a['ocl_args']}"]
    extra = ["ACC_TARGET=gpu"] if cfg == "openacc" else ["SYCL_DEVICE=gpu"] if cfg == "sycl" else []
    return env, ["make", "-s", "-C", f"{HERE}/{cfg}/{d}{sub}", "run", "GPU_INDEX=0", f"DWARF_REPEATS={reps}", f"DWARF_WARMUP={warm}", f"RUN_ARGS={a['ocl_args']}"] + extra
def run(app, cfg, improved, reps, warm, log):
    env, cmd = command(app, cfg, improved, reps, warm); full = dict(os.environ); full.update(env)
    r = subprocess.run(["taskset", "-c", A.CPUSET] + cmd, env=full, capture_output=True, text=True, timeout=1800); open(log, "w").write(r.stdout + r.stderr)
    m = re.search(r"DWARF_RESULT,.*", r.stdout + r.stderr)
    kv = dict(x.split("=", 1) for x in m.group(0).split(",")[1:] if "=" in x) if m else {}
    ms = float(kv["median_ms"]) if "median_ms" in kv else None
    return ms, (r.returncode == 0 and kv.get("valid", "1") in ("1", "true", "yes")), r.returncode
def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--apps", default="nqueens,crc"); ap.add_argument("--models", default="opencl,sycl,openacc,omp-clang,omp-nvhpc")
    ap.add_argument("--rounds", type=int, default=5); ap.add_argument("--out", required=True); ap.add_argument("--build-only", action="store_true"); o = ap.parse_args()
    os.makedirs(o.out, exist_ok=True); rows = []; bad = 0
    for app in o.apps.split(","):
        for cfg in o.models.split(","):
            if o.build_only:
                for imp in (False, True):
                    ms, ok, rc = run(app, cfg, imp, 1, 0, f"{o.out}/{app}.{cfg}.{'imp' if imp else 'orig'}.build.log"); print(f"build+smoke {app} {cfg} {'improved' if imp else 'common'}: exit {rc} valid {ok}", flush=True); bad += (rc != 0)
                continue
            for r in range(1, o.rounds + 1):
                for imp in ((False, True) if r % 2 else (True, False)):
                    ms, ok, rc = run(app, cfg, imp, 10, 2, f"{o.out}/{app}.{cfg}.{'imp' if imp else 'orig'}.{r}.log")
                    rows.append(dict(app=app, model=cfg, variant="improved" if imp else "common", round=r, median_ms=ms, valid=int(ok), exit=rc)); print(f"{app} {cfg} {'improved' if imp else 'common  '} round {r}: {ms} ms valid {ok}", flush=True)
    if o.build_only: sys.exit(1 if bad else 0)
    w = csv.DictWriter(open(f"{o.out}/results.csv", "w", newline=""), fieldnames=["app", "model", "variant", "round", "median_ms", "valid", "exit"]); w.writeheader(); w.writerows(rows)
    print("\nsummary (median of the per-round medians; ratio = common / improved)")
    for app in o.apps.split(","):
        for cfg in o.models.split(","):
            g = {v: [r["median_ms"] for r in rows if r["app"] == app and r["model"] == cfg and r["variant"] == v and r["median_ms"] is not None] for v in ("common", "improved")}
            val = all(r["valid"] for r in rows if r["app"] == app and r["model"] == cfg)
            if g["common"] and g["improved"]: print(f"{app:8s} {cfg:10s} common {st.median(g['common']):10.3f} ms  improved {st.median(g['improved']):10.3f} ms  ratio {st.median(g['common'])/st.median(g['improved']):6.2f}x  all runs valid: {val}")
            else: print(f"{app:8s} {cfg:10s} NO RESULT (common {len(g['common'])} runs, improved {len(g['improved'])} runs)")
    sys.exit(0 if rows and all(r["valid"] for r in rows) else 1)
main()
