#!/usr/bin/env python3
"""9-config thinned-model validation summary. For each config: per-q beta fit, thinned vs Real,
N_top dispersion. Emits markdown to summary9.md."""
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
    for i in range(1,4000):
        b=i/4000;ll=0
        for n,ru,su in pn:
            if n<=0:continue
            x=min(max(1-(1-b)**n,1e-12),1-1e-12);ll+=su*math.log(x)+(ru-su)*math.log(1-x)
        if ll>bl:bl,best=ll,b
    return best

out=["# 9-config thinned-model 검증 종합 (repeat=2000, seed=2024)\n",
     "각 config에서 q-scan 전체에 대해 thinned=`1-exp(-β·E[N_top])` vs Real, N_top 분산.\n",
     "| config | (m,d,h,w1,w2) | R1 | #q | β 범위 | |thin−Real| mean | |thin−Real| max | |comp−Real| max | var/mean 범위 |",
     "|---|---|--:|--:|--:|--:|--:|--:|--:|"]
allthin=[]; allcomp=[]
for tag in CONFIGS:
    d=load(os.path.join(RES,f"dist_{tag}.csv"))
    pn={}
    for r in load(os.path.join(RES,f"pern_{tag}.csv")):
        pn.setdefault(int(fl(r['q'])),[]).append((int(fl(r['n'])),int(fl(r['runs'])),int(fl(r['succ']))))
    m,dd,h,w1,w2=d[0]['m'],d[0]['d'],d[0]['h'],d[0]['w1'],d[0]['w2']; R1=d[0]['R1']
    betas=[]; thinerr=[]; comperr=[]; vms=[]
    for r in d:
        q=int(fl(r['q'])); EN=fl(r['nd_mean']); real=fl(r['real']); comp=fl(r['compressed'])
        b=fitb([(n,ru,su) for n,ru,su in pn.get(q,[]) if n>0])
        thin=1-math.exp(-b*EN)
        betas.append(b); thinerr.append(abs(thin-real)); comperr.append(abs(comp-real)); vms.append(fl(r['nd_var_over_mean']))
        allthin.append(abs(thin-real)); allcomp.append(abs(comp-real))
    out.append(f"| {tag} | ({m},{dd},{h},{w1},{w2}) | {R1} | {len(d)} | "
               f"{min(betas):.2f}–{max(betas):.2f} | {sum(thinerr)/len(thinerr):.3f} | {max(thinerr):.3f} | "
               f"{max(comperr):.3f} | {min(vms):.2f}–{max(vms):.2f} |")
out.append(f"\n**전체 {len(allthin)}점 종합:** |thin−Real| 평균 {sum(allthin)/len(allthin):.4f}, 최대 {max(allthin):.3f} ; "
           f"|comp−Real| 평균 {sum(allcomp)/len(allcomp):.3f}, 최대 {max(allcomp):.3f}.")
out.append(f"\n→ thinned는 **9개 config × q-scan 전체({len(allthin)}점)**에서 Real을 평균 "
           f"{sum(allthin)/len(allthin):.3f}, 최대 {max(allthin):.3f}로 재현. Compressed는 최대 {max(allcomp):.2f}.")
txt="\n".join(out)
open(os.path.join(HERE,"summary9.md"),"w").write(txt); print(txt)
