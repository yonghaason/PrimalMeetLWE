#!/usr/bin/env python3
"""Emit side-by-side comparison (q | Original | Compressed | Many | thin | Real) LaTeX rows
and pgfplots coordinates, for new_model.tex."""
import csv, os, math, sys
HERE=os.path.dirname(__file__); RES=os.path.join(HERE,"..","results","goal")
def load(p):
    with open(p) as f: return list(csv.DictReader(f))
def fl(x):
    try:return float(x)
    except:return float('nan')
def fit_beta(pn):
    best,bll=float('nan'),-1e18
    for i in range(1,4000):
        b=i/4000;ll=0.0
        for n,ru,su in pn:
            if n<=0:continue
            x=min(max(1-(1-b)**n,1e-12),1-1e-12);ll+=su*math.log(x)+(ru-su)*math.log(1-x)
        if ll>bll:bll,best=ll,b
    return best
pref = sys.argv[1] if len(sys.argv)>1 else ""
def rows(tag):
    d=load(os.path.join(RES,f"dist{pref}_{tag}.csv"))
    pn={}
    for r in load(os.path.join(RES,f"pern{pref}_{tag}.csv")):
        pn.setdefault(int(fl(r['q'])),[]).append((int(fl(r['n'])),int(fl(r['runs'])),int(fl(r['succ']))))
    out=[]
    for r in d:
        q=int(fl(r['q'])); EN=fl(r['nd_mean'])
        beta=fit_beta([(n,ru,su) for n,ru,su in pn.get(q,[]) if n>0])
        thin=1-math.exp(-beta*EN)
        out.append(dict(q=q, orig=fl(r['original']), comp=fl(r['compressed']),
                        many=fl(r['many']), thin=thin, real=fl(r['real'])))
    return out

for tag in ["baseline","tiny","h8w16"]:
    rs=rows(tag)
    print(f"% ===== {tag} : LaTeX table rows (q & Original & Compressed & Many & thin & Real) =====")
    for r in rs:
        print(f"{r['q']} & {r['orig']:.3f} & {r['comp']:.3f} & {r['many']:.3f} & "
              f"\\textbf{{{r['thin']:.3f}}} & {r['real']:.3f} \\\\")
    print(f"% ----- {tag} pgfplots coords -----")
    for name,key in [("Real","real"),("Compressed","comp"),("thin","thin"),("Many","many")]:
        coords=" ".join(f"({r['q']},{r[key]:.4f})" for r in rs)
        print(f"% {name}: {coords}")
    print()
