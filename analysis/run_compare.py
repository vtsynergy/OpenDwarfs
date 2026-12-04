#!/usr/bin/env python3
"""Job-to-job reproducibility of two runs of the same matrix (PROTOCOL-final.md Addendum 5).
   python3 -I analysis/run_compare.py RUN_A RUN_B [OUT.md]
For every cell: ratio of medians (B/A). Lists cells differing by more than 10%, and speedup-vs-omp-clang cells that are more than 10% from 1 on opposite sides in the two runs."""
import csv, math, sys
def load(d):
    return {(r["app"], r["device"], r["config"]): float(r["median_ms"]) for r in csv.DictReader(open(d + "/results.csv")) if r["launches_ok"] != "0" and r["median_ms"]}
a, b = load(sys.argv[1]), load(sys.argv[2]); keys = sorted(set(a) & set(b))
moved = [(k, b[k] / a[k]) for k in keys if abs(b[k] / a[k] - 1) > 0.10]
flips, speed = [], {}
for k in keys:
    base = (k[0], k[1], "omp-clang")
    if k[2] == "omp-clang" or base not in a or base not in b: continue
    sa, sb = a[base] / a[k], b[base] / b[k]
    speed.setdefault((k[1], k[2]), []).append((sa, sb))
    if (sa > 1.1 and sb < 0.9) or (sa < 0.9 and sb > 1.1): flips.append((k, sa, sb))
gm = lambda v: math.exp(sum(map(math.log, v)) / len(v))
L = [f"# {sys.argv[1]} vs {sys.argv[2]}", "", f"Cells in both: {len(keys)} (only in A: {len(set(a)-set(b))}, only in B: {len(set(b)-set(a))}).",
     f"Medians differing by more than 10%: {len(moved)}. Speedups that changed side: {len(flips)}.", "", "## Cells differing by more than 10% (B/A)", "", "| app | device | config | A ms | B ms | B/A |", "|---|---|---|---:|---:|---:|"]
L += [f"| {k[0]} | {k[1]} | {k[2]} | {a[k]:.4g} | {b[k]:.4g} | {r:.2f} |" for k, r in sorted(moved, key=lambda x: -abs(math.log(x[1])))]
L += ["", "## Speedups on opposite sides of 1 (both more than 10% away)", ""] + ([f"- {'/'.join(k)}: {x:.2f} vs {y:.2f}" for k, x, y in flips] or ["none"])
L += ["", "## Geomean speedup vs omp-clang", "", "| device | config | apps | A | B |", "|---|---|---:|---:|---:|"]
L += [f"| {d} | {c} | {len(v)} | {gm([x for x, _ in v]):.2f} | {gm([y for _, y in v]):.2f} |" for (d, c), v in sorted(speed.items())]
text = "\n".join(L) + "\n"; print(text)
if len(sys.argv) > 3: open(sys.argv[3], "w").write(text)
