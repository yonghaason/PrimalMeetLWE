#!/usr/bin/env python3
"""GOAL Phase 2 (aggregation-level) ablation. Decompose Real-vs-model gap into
top-intensity error vs bottom-per-class error, in the thinned-Poisson frame
P = 1 - exp(-lambda), lambda = E[N_top] * beta_per_class.

Levels:
  M0  : model E[N_top] (model_Ntop) , model bottom (2*model_bottom_factor)   ~ Compressed
  M1  : EMPIRICAL E[N_top]          , model bottom (2*model_bottom_factor)   (fix top only)
  M2  : EMPIRICAL E[N_top]          , EMPIRICAL beta (per-q fit)             = thinned  (fix both)
  Real: ground truth
Also prints Compressed(actual) to validate the M0 reconstruction.
"""
import csv, os, math
HERE=os.path.dirname(__file__); RES=os.path.join(HERE,"..","results","goal")
def load(p):
    with open(p) as f: return list(csv.DictReader(f))
def fl(x):
    try:return float(x)
    except:return float('nan')
def fit_beta(per_n):
    best,bll=None,-1e18
    for i in range(1,4000):
        b=i/4000;ll=0.0
        for n,ru,su in per_n:
            if n<=0:continue
            pn=min(max(1-(1-b)**n,1e-12),1-1e-12);ll+=su*math.log(pn)+(ru-su)*math.log(1-pn)
        if ll>bll:bll,best=ll,b
    return best
def P(lam): return 1-math.exp(-lam) if lam==lam else float('nan')

out=["# Phase 2 — Aggregation-level ablation (thinned-Poisson frame)\n",
     "λ = E[N_top]·β_per_class ; P = 1−exp(−λ). M0≈Compressed, M1 fixes top, M2(=thinned) fixes top+bottom.\n"]
for tag in ["baseline","tiny","h8w16"]:
    dist={int(fl(r['q'])):r for r in load(os.path.join(RES,f"dist_{tag}.csv"))}
    pern=load(os.path.join(RES,f"pern_{tag}.csv"))
    byq={}
    for r in pern: byq.setdefault(int(fl(r['q'])),[]).append((int(fl(r['n'])),int(fl(r['runs'])),int(fl(r['succ']))))
    out.append(f"\n### {tag}\n")
    out.append("| q | model_E[N] | emp_E[N] | β_model(2·bf) | β_emp | M0(≈Comp) | Comp(actual) | M1(fixTop) | M2(thinned) | Real |")
    out.append("|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|")
    for q in sorted(dist):
        r=dist[q]
        mN=fl(r['model_Ntop']); eN=fl(r['nd_mean']); bf=fl(r['model_bottom_factor'])
        comp=fl(r['compressed']); real=fl(r['real'])
        beta=fit_beta([(n,ru,su) for n,ru,su in byq.get(q,[]) if n>0])
        bmodel=2*bf
        M0=P(mN*bmodel); M1=P(eN*bmodel); M2=P(eN*beta)
        out.append(f"| {q} | {mN:.3g} | {eN:.3f} | {bmodel:.2e} | {beta:.3f} | {M0:.3f} | {comp:.3f} | {M1:.3f} | {M2:.3f} | {real:.3f} |")
txt="\n".join(out)
open(os.path.join(HERE,"phase2_ablation.md"),"w").write(txt)
print(txt)
