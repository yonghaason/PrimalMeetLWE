#!/usr/bin/env python3
"""§2 Overshoot decomposition over all 99 points (9 config x 11 q) from existing dist/pern CSVs.
Outputs results/goal/bias_decomposition_all.csv."""
import csv, os, math
HERE=os.path.dirname(__file__); RES=os.path.join(HERE,"..","results","goal")
CONFIGS=["baseline","tiny","h8w16","d24","d36","h12","m25","m40","w2hi"]
def load(p):
    with open(p) as f: return list(csv.DictReader(f))
def fl(x):
    try:return float(x)
    except:return float('nan')
def fitb(pn):
    best,bl=float('nan'),-1e18
    for i in range(1,2000):
        b=i/2000;ll=0
        for n,ru,su in pn:
            if n<=0:continue
            x=min(max(1-(1-b)**n,1e-12),1-1e-12);ll+=su*math.log(x)+(ru-su)*math.log(1-x)
        if ll>bl:bl,best=ll,b
    return best

rows=[]
for tag in CONFIGS:
    dist={int(fl(r['q'])):r for r in load(os.path.join(RES,f"dist_{tag}.csv"))}
    pern={}
    for r in load(os.path.join(RES,f"pern_{tag}.csv")):
        pern.setdefault(int(fl(r['q'])),[]).append((int(fl(r['n'])),int(fl(r['runs'])),int(fl(r['succ']))))
    for q,d in dist.items():
        hist=sorted(pern.get(q,[]))
        tot=sum(ru for _,ru,_ in hist)
        if tot==0: continue
        meanN=fl(d['nd_mean']); varN=fl(d['nd_var']); real=fl(d['real'])
        R1=fl(d['R1']); R2=fl(d['R2']); r1=int(fl(d['r1']))
        bpos=[(n,ru,su) for n,ru,su in hist if n>0]
        beta=fitb(bpos)
        # oracles
        P_pois=1-math.exp(-beta*meanN)
        P_hist=sum((ru/tot)*(1-(1-beta)**n) for n,ru,su in hist if n>0)
        P_pern=sum((ru/tot)*(su/ru) for n,ru,su in hist if ru>0)
        # negative-binomial oracle (if over-dispersed)
        if varN>meanN and meanN>0:
            kappa=meanN*meanN/(varN-meanN)
            P_NB=1-(1+beta*meanN/kappa)**(-kappa)
        else:
            kappa=float('inf'); P_NB=P_pois
        rows.append(dict(tag=tag,q=q,r1=r1,R1=int(R1),R2=int(R2),
            mean_N=round(meanN,4),var_N=round(varN,4),var_over_mean=round(varN/meanN,3) if meanN else 0,
            beta_emp=round(beta,4),Real=round(real,4),
            P_poisson_oracle=round(P_pois,4),P_hist_oracle=round(P_hist,4),
            P_pern_oracle=round(P_pern,4),P_NB_oracle=round(P_NB,4),kappa=round(kappa,2) if kappa!=float('inf') else 'inf',
            poisson_bias=round(P_pois-P_hist,4),beta_curve_bias=round(P_hist-P_pern,4),
            mc_error=round(P_pern-real,4),total_bias=round(P_pois-real,4)))
cols=list(rows[0].keys())
with open(os.path.join(RES,"bias_decomposition_all.csv"),"w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=cols); w.writeheader(); [w.writerow(r) for r in rows]

# summary
import statistics as st
def col(k): return [r[k] for r in rows]
print(f"{len(rows)} points. Means of bias terms:")
for k in ["poisson_bias","beta_curve_bias","mc_error","total_bias"]:
    v=col(k); print(f"  {k:16s}: mean={st.mean(v):+.4f}  max={max(v):+.4f}  min={min(v):+.4f}")
print("\nReconstruction check |P_pern_oracle - Real| max:", max(abs(r['mc_error']) for r in rows))
# overshoot points (total_bias>0)
ov=[r for r in rows if r['total_bias']>0.01]
print(f"\n{len(ov)} points with total_bias(P_poisson-Real)>0.01:")
for r in sorted(ov,key=lambda x:-x['total_bias'])[:8]:
    print(f"  {r['tag']:8s} q={r['q']:>2} pois_bias={r['poisson_bias']:+.3f} beta_bias={r['beta_curve_bias']:+.3f} mc={r['mc_error']:+.3f} total={r['total_bias']:+.3f}")
print("\n-> bias_decomposition_all.csv")
