#!/bin/bash
# Acceptance of the k-means variants. usage: kmeans_accept.sh OUT INPUT   (OUT holds accept.<v>.log for v = 0, 1, 2)
# Rule (revised after the first run, see cuda/OPTIMIZED.md): a variant is accepted when its iteration count equals the baseline's, the RMSE agrees to 1e-3 (relative), the
# application's own check passes, and its centroids equal the double-precision means of its own assignment within 0.01 + 1e-5*|mean|.  The baseline's own
# accuracy is reported for information: its host loop sums floats sequentially and is the less accurate side.
OUT="$1"; IN="$2"; HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
gcc -O2 -o "$OUT/kmeans_ref" "$HERE/scripts/cudaopt/kmeans_ref.c" -lm || { echo "cannot compile the reference checker"; exit 1; }
python3 -I - "$OUT" <<'PY'
import re, sys
out = sys.argv[1]
for v in (0, 1, 2):
    t = open(f"{out}/accept.{v}.log", errors="replace").read()
    rows = [l.split(":")[1] for l in t.split("Centroid Coordinates")[-1].splitlines() if re.match(r"^\d+:", l)]
    open(f"{out}/cent.{v}.txt", "w").write("\n".join(rows) + "\n")
PY
nice -n 19 "$OUT/kmeans_ref" "$IN" "$OUT/cent.0.txt" "$OUT/cent.1.txt" "$OUT/cent.2.txt" | tee "$OUT/ref.txt"
python3 -I - "$OUT" <<'PY'
import re, sys
out = sys.argv[1]
def parse(v):
    t = open(f"{out}/accept.{v}.log", errors="replace").read()
    it = re.search(r"iterated (\d+) times", t); rm = re.search(r"Root Mean Squared Error: ([0-9.eE+-]+)", t)
    return dict(it=int(it.group(1)) if it else None, rmse=float(rm.group(1)) if rm else None, ok="SUCCESS" in t)
ref = {int(m.group(1)): m.group(2) for m in re.finditer(r"set (\d): .*-> (PASS|FAIL)", open(f"{out}/ref.txt").read())}
b = parse(0); print(f"baseline: iterations {b['it']}, rmse {b['rmse']}, own check {b['ok']}, centroids vs double-precision means: {ref.get(0)} (informational)")
for v in (1, 2):
    r = parse(v); rr = abs(r["rmse"] - b["rmse"]) / b["rmse"] if r["rmse"] and b["rmse"] else float("nan")
    ok = r["ok"] and r["it"] == b["it"] and rr <= 1e-3 and ref.get(v) == "PASS"
    print(f"variant {v}: iterations {r['it']} (baseline {b['it']}), rmse rel. diff {rr:.2e}, own check {r['ok']}, centroids vs double-precision means {ref.get(v)} -> {'ACCEPT' if ok else 'REJECT'}")
PY
