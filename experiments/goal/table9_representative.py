#!/usr/bin/env python3
"""GOAL §9 — representative-parameter table. Extracts the explicit representative points
with role labels, Wilson 95% CI, and thinned-Poisson prediction. Optionally reads the
repeat=5000 rerun (dist5_*.csv / pern5_*.csv) if present, else falls back to repeat=2000."""
import csv, os, math, sys
HERE=os.path.dirname(__file__); RES=os.path.join(HERE,"..","results","goal")
# (config, q, role)
REP=[("baseline",10,"큰 undershoot"),("baseline",12,"큰 undershoot"),
     ("baseline",16,"전이구간"),("baseline",20,"전이구간"),
     ("baseline",24,"잘 맞는 구간"),("baseline",28,"잘 맞는 구간"),
     ("baseline",34,"포화구간"),("baseline",50,"포화구간"),
     ("tiny",16,"작은 R1"),("tiny",18,"작은 R1"),("tiny",24,"작은 R1"),
     ("h8w16",10,"큰 R1"),("h8w16",16,"큰 R1"),("h8w16",24,"큰 R1")]
def load(p):
    with open(p) as f: return list(csv.DictReader(f))
def fl(x):
    try:return float(x)
    except:return float('nan')
def wilson(k,n,z=1.96):
    if n==0: return (float('nan'),float('nan'))
    p=k/n; d=1+z*z/n; c=(p+z*z/(2*n))/d; h=(z*math.sqrt(p*(1-p)/n+z*z/(4*n*n)))/d
    return (c-h,c+h)
def fit_beta(pn):
    best,bll=float('nan'),-1e18
    for i in range(1,4000):
        b=i/4000;ll=0.0
        for n,ru,su in pn:
            if n<=0:continue
            x=min(max(1-(1-b)**n,1e-12),1-1e-12);ll+=su*math.log(x)+(ru-su)*math.log(1-x)
        if ll>bll:bll,best=ll,b
    return best

pref5 = "5" if (len(sys.argv)>1 and sys.argv[1]=="r5" and os.path.exists(os.path.join(RES,"dist5_baseline.csv"))) else ""
cache={}
def get(tag):
    if tag in cache: return cache[tag]
    d={int(fl(r['q'])):r for r in load(os.path.join(RES,f"dist{pref5}_{tag}.csv"))}
    pn={}
    for r in load(os.path.join(RES,f"pern{pref5}_{tag}.csv")):
        pn.setdefault(int(fl(r['q'])),[]).append((int(fl(r['n'])),int(fl(r['runs'])),int(fl(r['succ']))))
    cache[tag]=(d,pn); return cache[tag]

rep_used = int(fl(get("baseline")[0][10]['repeat']))
out=[f"# GOAL §9 — 대표 파라미터 표 (repeat={rep_used}, seed=2024, CI=Wilson95)\n",
     "thinned = `1−exp(−β·E[N_top])`. Comp−Real / thin−Real로 모델 진단.\n",
     "| 영역(role) | config | q | r1 | R1 | E[N_top] | β | Real ± Wilson95 | Compressed | thinned | Comp−Real | thin−Real |",
     "|---|---|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|"]
for tag,q,role in REP:
    d,pn=get(tag); r=d.get(q)
    if r is None: out.append(f"| {role} | {tag} | {q} | (missing) |"); continue
    EN=fl(r['nd_mean']); R1=fl(r['R1']); r1=fl(r['r1']); comp=fl(r['compressed']); real=fl(r['real'])
    rep=int(fl(r['repeat'])); beta=fit_beta([(n,ru,su) for n,ru,su in pn.get(q,[]) if n>0])
    thin=1-math.exp(-beta*EN); lo,hi=wilson(round(real*rep),rep)
    out.append(f"| {role} | {tag} | {q} | {r1:.0f} | {R1:.0f} | {EN:.3f} | {beta:.3f} | "
               f"{real:.3f} [{lo:.3f},{hi:.3f}] | {comp:.3f} | {thin:.3f} | {comp-real:+.3f} | {thin-real:+.3f} |")
txt="\n".join(out)
open(os.path.join(HERE,f"table9{pref5}.md"),"w").write(txt); print(txt)
