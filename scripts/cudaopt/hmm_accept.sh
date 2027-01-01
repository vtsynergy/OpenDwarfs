#!/bin/bash
# Acceptance for hmm: the application's own analytic check passes and the reported log-likelihood agrees with the common design to a relative 2e-4 (float32 sums are taken in a different order).
OUT="$1"; python3 -I - "$OUT" <<'PY'
import re, sys, glob, os
out = sys.argv[1]
def ll(v):
    t = open(f"{out}/accept.{v}.log", errors="replace").read()
    m = re.search(r"(SUCCESS|FAILURE): log-likelihood ([-0-9.eE+]+) vs analytic ([-0-9.eE+]+)", t)
    return (m.group(1), float(m.group(2)), float(m.group(3))) if m else None
vs = sorted(os.path.basename(p)[len("accept."):-len(".log")] for p in glob.glob(f"{out}/accept.*.log")); b = ll("0")
for v in vs:
    r = ll(v)
    if r is None or b is None: print(f"variant {v}: REJECT (no result line)"); continue
    rel = abs(r[1] - b[1]) / max(abs(b[1]), 1e-30)
    print(f"variant {v}: {'ACCEPT' if r[0] == 'SUCCESS' and rel <= 2e-4 else 'REJECT'} (own check {r[0]}, log-likelihood {r[1]} vs common design {b[1]}, relative difference {rel:.2e}, analytic {r[2]})")
PY
