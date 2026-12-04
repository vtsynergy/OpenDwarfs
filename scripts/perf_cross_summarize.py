#!/usr/bin/env python3
"""Summarise raw.csv from perf_cross.sh with the decision rule of PROTOCOL-cross-dev3.md."""
import csv, sys, statistics as st, collections
rows = list(csv.DictReader(open(sys.argv[1])))
med = collections.defaultdict(list); cnt = collections.defaultdict(collections.Counter)
for r in rows:
    k = (r['app'], r['device'], r['config']); cnt[k][r['status']] += 1
    if r['status'] == 'OK': med[k].append(float(r['median_ms']))
spread = lambda v: (max(v) - min(v)) / st.median(v) if len(v) > 1 else 0.0
def compare(a, b):  # ratio a/b and verdict
    ma, mb = st.median(a), st.median(b); ratio = ma / mb
    overlap = not (max(a) < min(b) or max(b) < min(a))
    meaningful = abs(ratio - 1) > 0.10 and not overlap and spread(a) < 0.15 and spread(b) < 0.15
    if meaningful: return ratio, ("MEANINGFUL: first faster" if ratio < 1 else "MEANINGFUL: first slower")
    noisy = spread(a) >= 0.15 or spread(b) >= 0.15
    return ratio, "no resolvable difference" + (f" (noisy: {spread(a):.2f}/{spread(b):.2f})" if noisy else "")
apps = sorted({k[0] for k in med.keys() | cnt.keys()}, key=lambda a: [r['app'] for r in rows].index(a))
for dev, ocl in (('cpu', 'opencl[pocl]'), ('gpu', 'opencl[nvidia]')):
    print(f"\n=== {dev.upper()}: median ms per config, ratios (omp/opencl: <1 = OpenMP faster; nvhpc/clang for the toolchain pair)")
    print(f"{'app':9s} {'omp-clang':>11s} {'omp-nvhpc':>11s} {ocl:>14s} | {'clang/ocl':>9s} {'nvhpc/ocl':>9s} {'nvhpc/clang':>11s} | verdicts (clang-vs-ocl; nvhpc-vs-ocl; nvhpc-vs-clang)")
    for a in apps:
        c, n, o = (med.get((a, dev, x), []) for x in ('omp-clang', 'omp-nvhpc', 'opencl'))
        cell = lambda v: f"{st.median(v):11.3f}" if v else f"{'-':>11s}"
        out = f"{a:9s} {cell(c)} {cell(n)} {cell(o):>14s} | "
        parts = []
        for x, y in ((c, o), (n, o), (n, c)):
            if x and y: r, v = compare(x, y); out += f"{r:9.2f} " if x is not n or y is not c else f"{r:11.2f} "; parts.append(v)
            else: out += f"{'-':>9s} " if not (x is n and y is c) else f"{'-':>11s} "; parts.append("n/a")
        print(out + "| " + "; ".join(parts))
        miss = {x: dict(cnt[(a, dev, x)]) for x in ('omp-clang', 'omp-nvhpc', 'opencl') if not med.get((a, dev, x)) and cnt.get((a, dev, x))}
        if miss: print(f"{'':9s}   not comparable: {miss}")
