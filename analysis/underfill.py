#!/usr/bin/env python3
"""How much of the device time of each application runs in launches that are smaller than the GPU? Reads the Nsight Systems databases of an analysis run (CUDA configuration)
and the matching bundles; writes one CSV row per application.   python3 -I analysis/underfill.py [--dir omp/results/analysis-run6-gpu] [--sms 132] --out FILE"""
import argparse, collections, csv, glob, json, os, sqlite3
HERE = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--dir", default=os.path.join(HERE, "omp/results/analysis-run6-gpu")); ap.add_argument("--sms", type=int, default=132); ap.add_argument("--out", required=True); o = ap.parse_args()
    rows = []
    for p in sorted(glob.glob(os.path.join(o.dir, "*.cuda.sqlite"))):
        app = os.path.basename(p).split(".")[0]; db = sqlite3.connect(p); S = dict(db.execute("select id,value from StringIds"))
        k = list(db.execute("select start,end,gridX*gridY*gridZ,shortName from CUPTI_ACTIVITY_KIND_KERNEL"))
        if not k: continue
        b = json.load(open(p.replace(".sqlite", ".bundle.json"))); tot = sum(e - s for s, e, _, _ in k)
        under = sum(e - s for s, e, g, _ in k if g < o.sms); wave4 = sum(e - s for s, e, g, _ in k if g < 4 * o.sms)
        acc = 0; med = 0
        for g, d in sorted((g, e - s) for s, e, g, _ in k):
            acc += d
            if acc >= tot / 2: med = g; break
        byk = collections.Counter()
        for s, e, g, n in k: byk[S.get(n, "?")] += e - s
        top, topt = byk.most_common(1)[0]
        win = b.get("window_ms_per_rep") or b.get("mean_ms")
        rows.append(dict(app=app, launches_per_rep=round(b["launches_per_rep"]), kernel_ms_per_rep=round(b["kernel_ms_per_rep"], 3), window_ms_per_rep=round(win, 3),
                         pct_time_below_sms=round(100 * under / tot, 1), pct_time_below_4sms=round(100 * wave4 / tot, 1), median_blocks=med, dominant_kernel=top, dominant_share_pct=round(100 * topt / tot)))
    rows.sort(key=lambda r: -r["pct_time_below_sms"])
    w = csv.DictWriter(open(o.out, "w", newline=""), fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows); print(f"wrote {o.out}: {len(rows)} applications")
main()
