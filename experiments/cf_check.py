#!/usr/bin/env python3
"""Closed-form E[N_top] = model_Ntop / vol_ratio  vs empirical E[N_top].
vol_ratio = prod_{j=1..r1} q_j / min(2*ell1, q_j),  q_j = q0 * rhf^(2(j-1)), ell1=6*stddev.
Thin = 1 - exp(-beta * E[N_top]).
"""
import csv, glob, os, math, sys

RES = os.path.join(os.path.dirname(__file__), "results")
BETA = 0.8  # GOAL 대표값 beta~0.8 (per-q는 0.71-0.90); 예시용 고정, 정당화된 값 아님
RHF = 1.05
STDDEV = 1.0
ELL1 = 6 * STDDEV

def fl(x):
    try: return float(x)
    except: return float("nan")

def vol_ratio(q0, r1):
    v = 1.0
    for j in range(1, r1 + 1):
        qj = q0 * RHF ** (2 * (j - 1))
        v *= qj / min(2 * ELL1, qj)
    return v

def run(tag):
    path = os.path.join(RES, f"decomp_{tag}.csv")
    rows = list(csv.DictReader(open(path)))
    print(f"\n#### {tag}  (beta={BETA}, rhf={RHF}, ell1={ELL1})")
    print(f"{'q':>4} {'r1':>3} | {'empNtop':>8} {'cfNtop':>9} {'cf/emp':>7} | "
          f"{'Real':>6} {'Thin_emp':>8} {'Thin_cf':>8} | {'|Tcf-R|':>7}")
    errs_cf=[]; errs_emp=[]
    for r in rows:
        q0=fl(r['q']); r1=int(r['r1'])
        empN=fl(r['top_target_class_mean'])
        mN=fl(r['model_Ntop'])
        vr=vol_ratio(q0, r1)
        cfN= mN / vr
        real=fl(r['real'])
        thin_emp=1-math.exp(-BETA*empN)
        thin_cf =1-math.exp(-BETA*cfN)
        errs_cf.append(abs(thin_cf-real)); errs_emp.append(abs(thin_emp-real))
        print(f"{q0:>4.0f} {r1:>3} | {empN:>8.3f} {cfN:>9.3f} {cfN/empN if empN>0 else float('nan'):>7.2f} | "
              f"{real:>6.3f} {thin_emp:>8.3f} {thin_cf:>8.3f} | {abs(thin_cf-real):>7.3f}")
    print(f"  mean|Thin_cf - Real| = {sum(errs_cf)/len(errs_cf):.3f},  "
          f"mean|Thin_emp - Real| = {sum(errs_emp)/len(errs_emp):.3f}")

if __name__ == "__main__":
    tags = sys.argv[1:] or ["baseline","tiny","h8w16"]
    for t in tags:
        if os.path.exists(os.path.join(RES,f"decomp_{t}.csv")): run(t)
