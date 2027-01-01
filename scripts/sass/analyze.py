#!/usr/bin/env python3
"""Features of the SASS of a kernel from Nsight Compute pages (<tag>.sass.csv = source page with per-instruction counts and stall samples, <tag>.details.csv = details page).
   python3 -I scripts/sass/analyze.py --pages DIR --out FILE.csv     (one row per page; tag = app.config.kernel)
Dynamic counts are those of the single profiled launch. The ratio columns compare each toolchain with the CUDA row of the same application and kernel rank."""
import argparse, collections, csv, glob, os, re, sys
HERE = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(HERE, "analysis")); import lowered_gpu as L
STALLS = ["barrier", "branch_resolving", "dispatch", "drain", "imc", "lg", "long_sb", "math", "membar", "mio", "misc", "no_inst", "not_selected", "selected", "short_sb", "sleep", "tex", "wait"]
def num(x):
    try: return float(str(x).replace(",", ""))
    except Exception: return 0.0
def width(mn):
    m = re.search(r"\.(128|64|32)\b", mn)
    if m: return int(m.group(1))
    if re.search(r"\.(U8|S8)\b", mn): return 8
    if re.search(r"\.(U16|S16)\b", mn): return 16
    return 32
def sass(path):
    rows = list(csv.reader([l for l in open(path, errors="replace").read().splitlines() if l.startswith('"')]))
    hi = next(i for i, r in enumerate(rows) if r and r[0] == "Address"); hdr = rows[hi]; ix = {h: i for i, h in enumerate(hdr)}
    f = dict(static=0, dyn=0, thr=0, divergent=0, excess=0, ideal=0, classes=collections.Counter(), ldg_w=collections.Counter(), stall=collections.Counter(), local_dyn=0, const_dyn=0, stall_total=0)
    for r in rows[hi + 1:]:
        if len(r) < len(hdr) or not r[0].startswith("0x"): continue
        src = r[ix["Source"]].strip(); src = re.sub(r"^@!?U?P[T\d]+\s+", "", src); mn = src.split()[0] if src.split() else ""
        op = mn.split(".")[0]; dyn = num(r[ix["Instructions Executed"]]); f["static"] += 1; f["dyn"] += dyn; f["thr"] += num(r[ix["Thread Instructions Executed"]])
        f["classes"][L._cls(op)] += dyn; f["divergent"] += num(r[ix["Divergent Branches"]])
        f["excess"] += num(r[ix["L2 Theoretical Sectors Global Excessive"]]); f["ideal"] += num(r[ix["L2 Theoretical Sectors Global Ideal"]])
        if op in ("LDG", "STG"): f["ldg_w"][width(mn)] += dyn
        if op in ("LDL", "STL"): f["local_dyn"] += dyn
        if op in ("LDC", "ULDC"): f["const_dyn"] += dyn
        for s in STALLS:
            v = num(r[ix.get("stall_" + s, 0)]) if ("stall_" + s) in ix else 0; f["stall"][s] += v; f["stall_total"] += v
    return f
def details(path):
    want = {"Duration": "duration", "Registers Per Thread": "regs", "Block Size": "block", "Grid Size": "grid", "Achieved Occupancy": "occupancy", "Executed Ipc Active": "ipc", "Warp Cycles Per Issued Instruction": "cpi",
            "Memory Throughput": "mem_pct", "SM Throughput": "sm_pct", "Avg. Active Threads Per Warp": "active_threads", "Static Shared Memory Per Block": "smem", "Local Memory Spilling Requests": "spill_req"}
    d = {}
    for r in csv.DictReader([l for l in open(path, errors="replace").read().splitlines() if l.startswith('"')]):
        k = want.get(r.get("Metric Name"))
        if k and k not in d: d[k] = num(r.get("Metric Value"))
    return d
def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--pages", required=True); ap.add_argument("--out", required=True); o = ap.parse_args(); out = []
    for p in sorted(glob.glob(os.path.join(o.pages, "*.sass.csv"))):
        tag = os.path.basename(p)[:-9]; parts = tag.split(".")
        try: f = sass(p); d = details(p.replace(".sass.csv", ".details.csv"))
        except Exception as e: print(f"{tag}: {e}", file=sys.stderr); continue
        if not f["dyn"]: continue
        tot = f["dyn"]; row = dict(tag=tag, app=parts[0], config=parts[1], kernel=".".join(parts[2:]), static=f["static"], dyn=int(tot), active_frac=round(f["thr"] / (32 * tot), 2) if tot else 0,
                                   divergent=int(f["divergent"]), excess_sector_pct=round(100 * f["excess"] / max(f["excess"] + f["ideal"], 1), 1), local_dyn_pct=round(100 * f["local_dyn"] / tot, 2), const_dyn_pct=round(100 * f["const_dyn"] / tot, 1),
                                   ldg_128_pct=round(100 * f["ldg_w"][128] / max(sum(f["ldg_w"].values()), 1), 1), ldg_64_pct=round(100 * f["ldg_w"][64] / max(sum(f["ldg_w"].values()), 1), 1), ldg_count=int(sum(f["ldg_w"].values())),
                                   top_stall=";".join(f"{k}:{100 * v / max(f['stall_total'], 1):.0f}%" for k, v in f["stall"].most_common(3)))
        for c in ("mem_global", "mem_shared", "mem_local", "mem_const", "fp", "int", "control", "sync"): row[f"pct_{c}"] = round(100 * f["classes"].get(c, 0) / tot, 1)
        row.update({k: d.get(k) for k in ("duration", "regs", "block", "grid", "occupancy", "ipc", "cpi", "mem_pct", "sm_pct", "smem", "spill_req")}); out.append(row)
    ref = {(r["app"], i): r for r in out if r["config"] == "cuda" for i in [0]}
    rank = collections.defaultdict(int); seen = collections.defaultdict(list)
    for r in sorted(out, key=lambda r: -(r.get("duration") or 0)): seen[(r["app"], r["config"])].append(r)
    for (app, cfg), rs in seen.items():
        for k, r in enumerate(rs):
            c = seen.get((app, "cuda"), []); r["rank"] = k
            r["dyn_vs_cuda"] = round(r["dyn"] / c[k]["dyn"], 2) if k < len(c) and c[k]["dyn"] else ""; r["time_vs_cuda"] = round(r["duration"] / c[k]["duration"], 2) if k < len(c) and c[k].get("duration") and r.get("duration") else ""
    if not out: sys.exit("no pages")
    cols = list(dict.fromkeys(k for r in out for k in r)); w = csv.DictWriter(open(o.out, "w", newline=""), fieldnames=cols); w.writeheader(); w.writerows(out); print(f"wrote {o.out}: {len(out)} kernel pages")
main()
