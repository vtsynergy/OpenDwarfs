#!/usr/bin/env python3
"""Summarise raw.csv from perf_compare.sh with the decision rule fixed in the protocol."""
import csv, sys, statistics as st, collections
rows = list(csv.DictReader(open(sys.argv[1])))
cells = collections.defaultdict(lambda: collections.defaultdict(list))   # (app,dev) -> tc -> [launch medians]
status = collections.defaultdict(lambda: collections.defaultdict(collections.Counter))
for r in rows:
    status[(r['app'], r['device'])][r['toolchain']][r['status']] += 1
    if r['status'] == 'OK': cells[(r['app'], r['device'])][r['toolchain']].append(float(r['median_ms']))
print(f"{'app':9s} {'dev':5s} {'clang ms':>11s} {'nvhpc ms':>11s} {'nvhpc/clang':>11s}  verdict")
for key in sorted(cells.keys() | status.keys(), key=lambda k: (k[1], k[0])):
    app, dev = key
    c, n = cells[key].get('clang', []), cells[key].get('nvhpc', [])
    if not c or not n:
        why = {tc: dict(status[key][tc]) for tc in ('clang', 'nvhpc')}
        print(f"{app:9s} {dev:5s} {'-':>11s} {'-':>11s} {'-':>11s}  not comparable: {why}"); continue
    mc, mn = st.median(c), st.median(n); ratio = mn / mc
    sp = lambda v: (max(v) - min(v)) / st.median(v) if len(v) > 1 else 0.0
    overlap = not (max(c) < min(n) or max(n) < min(c))
    meaningful = abs(ratio - 1) > 0.10 and not overlap and sp(c) < 0.15 and sp(n) < 0.15
    verdict = ("MEANINGFUL: nvhpc %s" % ("slower" if ratio > 1 else "faster")) if meaningful else "no resolvable difference"
    if sp(c) >= 0.15 or sp(n) >= 0.15: verdict += f"  (noisy: spread clang {sp(c):.2f}, nvhpc {sp(n):.2f})"
    print(f"{app:9s} {dev:5s} {mc:11.3f} {mn:11.3f} {ratio:11.3f}  {verdict}")
