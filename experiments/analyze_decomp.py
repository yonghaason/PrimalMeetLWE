#!/usr/bin/env python3
"""Q2/Q3 analysis from decomp_*.csv (instrumented binary).

Tests:
 (1) Real ~= (1 - e^{-E[Ntop]}) * P[suc|top>0]      [Poisson top-existence]
 (2) model E[Ntop] vs empirical E[Ntop]             [top-stage over/under estimate]
 (3) model_q2 vs emp_q2_single                      [single-child survival error]
 (4) emp_rho vs emp_q2_single                       [child-survival correlation]
 (5) identity  q2_single * rho == E[Ntop]/(R1/2)    [consistency]
 (6) model_bottom_factor vs P[suc|top>0]            [bottom under-credit]
"""
import csv, glob, os, math, sys

RES = os.path.join(os.path.dirname(__file__), "results")
def fl(x):
    try: return float(x)
    except: return float("nan")

def load(p):
    with open(p) as f: return list(csv.DictReader(f))

tag = sys.argv[1] if len(sys.argv) > 1 else None
files = sorted(glob.glob(os.path.join(RES, "decomp_*.csv")))
if tag:
    files = [f for f in files if f.endswith(f"decomp_{tag}.csv")]

for f in files:
    cfg = os.path.basename(f)[7:-4]
    rows = load(f)
    if not rows: continue
    R1 = fl(rows[0].get("R1", "nan")); R2 = fl(rows[0].get("R2", "nan"))
    print(f"\n############ config={cfg}  R1={R1:.0f} R2={R2:.0f} ############")
    # Q3 core: Poisson + correlation
    print(f"{'q':>4} {'r1':>3} | {'real':>6} {'Real_pred':>9} || "
          f"{'eNtop':>6} {'mNtop':>8} {'mN/eN':>7} || "
          f"{'q2_mod':>7} {'q2_emp':>8} {'q2rat':>7} || "
          f"{'rho':>7} {'rho/q2e':>7} || {'botF':>8} {'P|top>0':>7}")
    for r in rows:
        q=r["q"]; r1=r["r1"]
        real=fl(r["real"]); eN=fl(r["top_target_class_mean"]); pgt=fl(r["success_given_top_pos"])
        real_pred=(1-math.exp(-eN))*pgt
        mN=fl(r["model_Ntop"]); q2m=fl(r["model_q2"]); q2e=fl(r["emp_q2_single"])
        rho=fl(r["emp_rho"]); botF=fl(r["model_bottom_factor"])
        mNeN = mN/eN if eN>0 else float('nan')
        q2rat = q2m/q2e if q2e>0 else float('nan')
        rhoq2 = rho/q2e if q2e>0 else float('nan')
        print(f"{q:>4} {r1:>3} | {real:>6.3f} {real_pred:>9.3f} || "
              f"{eN:>6.2f} {mN:>8.1f} {mNeN:>7.1f} || "
              f"{q2m:>7.4f} {q2e:>8.5f} {q2rat:>7.1f} || "
              f"{rho:>7.4f} {rhoq2:>7.1f} || {botF:>8.5f} {pgt:>7.3f}")

    # consistency check (5): q2_single*rho vs E[Ntop]/(R1/2)
    print(" consistency q2_single*rho vs E[Ntop]/(R1/2):")
    maxerr=0
    for r in rows:
        lhs=fl(r["emp_q2_single"])*fl(r["emp_rho"])
        rhs=fl(r["emp_class_both_from_Ntop"])
        if rhs>0: maxerr=max(maxerr, abs(lhs-rhs)/rhs)
    print(f"   max relative error = {maxerr:.4f}")
