#!/usr/bin/env python3
"""Q1 analysis: across all sweep_*.csv, compare Compressed/Many/Real, the Jensen
gap (Compressed - Many), and how often each model is closer to Real."""
import csv, glob, os, math

RES = os.path.join(os.path.dirname(__file__), "results")

def load(path):
    with open(path) as f:
        return list(csv.DictReader(f))

def fl(x):
    try: return float(x)
    except: return float("nan")

files = sorted(glob.glob(os.path.join(RES, "sweep_*.csv")))
files = [f for f in files if "smoketest" not in f]

allrows = []
print(f"{'config':<10} {'R1':>7} {'R2':>5} | {'q':>4} {'r1':>3} | "
      f"{'comp':>7} {'many':>7} {'real':>7} | {'c-m':>7} {'|c-r|':>7} {'|m-r|':>7} closer")
print("-"*104)
for f in files:
    rows = load(f)
    tag = os.path.basename(f)[6:-4]
    for r in rows:
        comp, many, real = fl(r["compressed"]), fl(r["many"]), fl(r["real"])
        cm = comp - many
        cr = abs(comp - real); mr = abs(many - real)
        closer = "COMP" if cr < mr else "many"
        r["_tag"]=tag; r["_cm"]=cm; r["_cr"]=cr; r["_mr"]=mr; r["_closer"]=closer
        r["_comp"]=comp; r["_many"]=many; r["_real"]=real
        allrows.append(r)
        print(f"{tag:<10} {r.get('R1',''):>7} {r.get('R2',''):>5} | {r['q']:>4} {r['r1']:>3} | "
              f"{comp:>7.4f} {many:>7.4f} {real:>7.4f} | {cm:>7.4f} {cr:>7.4f} {mr:>7.4f} {closer}")

print("\n===== Ordering summary per config =====")
print(f"{'config':<10} {'n':>3} {'comp>=many':>10} {'comp>=real':>10} {'COMPcloser':>11} {'meanC-M':>9}")
from collections import defaultdict
bycfg = defaultdict(list)
for r in allrows: bycfg[r["_tag"]].append(r)
for tag, rs in sorted(bycfg.items()):
    n=len(rs)
    cge = sum(1 for r in rs if r["_comp"]>=r["_many"]-1e-9)
    cgr = sum(1 for r in rs if r["_comp"]>=r["_real"]-1e-9)
    ccloser = sum(1 for r in rs if r["_closer"]=="COMP")
    meancm = sum(r["_cm"] for r in rs)/n
    print(f"{tag:<10} {n:>3} {cge:>10} {cgr:>10} {ccloser:>11} {meancm:>9.4f}")

print("\n===== Jensen gap (Compressed-Many) vs r1 and R1 (pooled) =====")
# correlation of comp-many with r1 (residual variance proxy) and with R1/2 (exponent)
print(f"{'config':<10} {'r1':>3} {'R1/2':>8} {'c-m':>8}")
for tag, rs in sorted(bycfg.items()):
    for r in sorted(rs, key=lambda z: int(z['r1']) if z['r1'] else 0):
        R1 = fl(r.get('R1','nan'))
        print(f"{tag:<10} {r['r1']:>3} {R1/2:>8.0f} {r['_cm']:>8.4f}")
