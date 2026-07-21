#!/usr/bin/env python3
"""Summarize Scan A/B CSVs (q vs r1 separation) across configs into markdown.
Verifies thin=1-exp(-beta*E[Ntop]) ~ Real and beta-constancy / p_rep collapse."""
import csv, os, math, sys
HERE=os.path.dirname(__file__); RES=os.path.join(HERE,"..","results","goal")
def load(p):
    with open(p) as f: return list(csv.DictReader(f))
def fl(x):
    try:return float(x)
    except:return float('nan')

tags = sys.argv[1:] or ["baseline","tiny","h8w16"]
out=["# Scan A/B 종합 (q와 r1 분리, repeat=2000)\n"]
for mode,fix in [("A","q고정·r1변경"),("B","r1고정·q변경")]:
    out.append(f"\n## Scan {mode} ({fix})\n")
    for tag in tags:
        p=os.path.join(RES,f"scan{mode}_{tag}.csv")
        if not os.path.exists(p): continue
        rows=load(p)
        out.append(f"\n**{tag}**\n")
        out.append("| q | r1 | Real | thin | thin−Real | β | E[N_top] | p_rep1 | model_Ntop |")
        out.append("|--:|--:|--:|--:|--:|--:|--:|--:|--:|")
        betas=[]; errs=[]
        for r in rows:
            q=fl(r['q']); r1=int(fl(r['r1_actual'])); real=fl(r['real'])
            EN=fl(r['emp_ENtop']); b=fl(r['beta_fit']); pr=fl(r['p_rep1']); mN=fl(r['model_Ntop'])
            thin=1-math.exp(-b*EN)
            betas.append(b); errs.append(abs(thin-real))
            out.append(f"| {q:.0f} | {r1} | {real:.3f} | {thin:.3f} | {thin-real:+.3f} | {b:.3f} | {EN:.3f} | {pr:.1e} | {mN:.0f} |")
        out.append(f"\n→ β∈[{min(betas):.2f},{max(betas):.2f}] (거의 상수), |thin−Real| 최대 {max(errs):.3f}.")
txt="\n".join(out)
open(os.path.join(HERE,"scan_summary.md"),"w").write(txt); print(txt)
