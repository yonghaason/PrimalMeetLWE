#!/usr/bin/env python3
"""Emit consolidated Markdown tables for the GOAL report (Phase 1):
 - Table 4: N_top distribution / Poisson
 - Table 5b: per-q beta fit + candidate estimator comparison vs Real
 - Model comparison: Compressed vs top-existence vs thinned-Poisson
"""
import csv, os, math
HERE = os.path.dirname(__file__); RES = os.path.join(HERE, "..", "results", "goal")
def load(p):
    with open(p) as f: return list(csv.DictReader(f))
def fl(x):
    try: return float(x)
    except: return float('nan')
def wilson(k,n,z=1.96):
    if n==0: return (float('nan'),float('nan'))
    p=k/n; d=1+z*z/n; c=(p+z*z/(2*n))/d; h=(z*math.sqrt(p*(1-p)/n+z*z/(4*n*n)))/d
    return (c-h,c+h)
def fit_beta(per_n):
    best,bll=None,-1e18
    for i in range(1,4000):
        b=i/4000; ll=0.0
        for n,ru,su in per_n:
            if n<=0: continue
            pn=min(max(1-(1-b)**n,1e-12),1-1e-12); ll+=su*math.log(pn)+(ru-su)*math.log(1-pn)
        if ll>bll: bll,best=ll,b
    return best

out=[]
for tag in ["baseline","tiny","h8w16"]:
    dist={int(fl(r['q'])):r for r in load(os.path.join(RES,f"dist_{tag}.csv"))}
    pern=load(os.path.join(RES,f"pern_{tag}.csv"))
    repeat=int(fl(next(iter(dist.values()))['repeat']))
    byq={}
    for r in pern: byq.setdefault(int(fl(r['q'])),[]).append((int(fl(r['n'])),int(fl(r['runs'])),int(fl(r['succ']))))
    out.append(f"\n### config `{tag}` (repeat={repeat}, seed=2024)\n")
    # Table 4
    out.append("**Table 4 — N_top 분포 / Poisson**\n")
    out.append("| q | r1 | mean | var | var/mean | empP0 | e^-mean | P(N>0) | 1-e^-mean | E[N(N-1)] | E[N]^2 | covsum | disp |")
    out.append("|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|:--|")
    for q in sorted(dist):
        r=dist[q]; vm=fl(r['nd_var_over_mean'])
        disp="over" if vm>1.05 else ("under" if vm<0.95 else "~pois")
        out.append(f"| {q} | {fl(r['r1']):.0f} | {fl(r['nd_mean']):.3f} | {fl(r['nd_var']):.3f} | {vm:.3f} | "
                   f"{fl(r['nd_emp_p0']):.3f} | {fl(r['nd_exp_neg_mean']):.3f} | {fl(r['nd_p_gt0']):.3f} | "
                   f"{fl(r['nd_one_minus_exp']):.3f} | {fl(r['nd_factorial_ENN1']):.3f} | {fl(r['nd_poisson_EN2']):.3f} | "
                   f"{fl(r['nd_covsum']):.3f} | {disp} |")
    # Table 5b + model comparison
    out.append("\n**Table 5b — per-class β fit + 후보식 vs Real** "
               "(β = MLE of `Pr[suc|N=n]=1-(1-β)^n`; CI: Wilson95 on Real)\n")
    out.append("| q | fitβ | maxresid | aggP(suc\\|N>0) | Compressed | topExist 1-e^-E[N] | thinned 1-e^-βE[N] | Real±CI | Comp−Real | thin−Real |")
    out.append("|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|")
    for q in sorted(byq):
        rows=sorted(byq[q]); rp=[(n,ru,su) for n,ru,su in rows if n>0]
        beta=fit_beta(rp)
        # max residual over n>0 cells with >=20 runs
        mr=0.0
        for n,ru,su in rp:
            if ru>=20: mr=max(mr,abs(su/ru-(1-(1-beta)**n)))
        r=dist[q]; EN=fl(r['nd_mean']); comp=fl(r['compressed']); real=fl(r['real'])
        topex=1-math.exp(-EN); thin=1-math.exp(-beta*EN)
        tot_ru=sum(ru for _,ru,_ in rp); tot_su=sum(su for _,_,su in rp)
        agg=tot_su/tot_ru if tot_ru else float('nan')
        lo,hi=wilson(round(real*repeat),repeat)
        out.append(f"| {q} | {beta:.3f} | {mr:.3f} | {agg:.3f} | {comp:.3f} | {topex:.3f} | {thin:.3f} | "
                   f"{real:.3f} [{lo:.3f},{hi:.3f}] | {comp-real:+.3f} | {thin-real:+.3f} |")

txt="\n".join(out)
open(os.path.join(HERE,"phase1_tables.md"),"w").write(txt)
print(txt)
