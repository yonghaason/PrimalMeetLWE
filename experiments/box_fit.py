#!/usr/bin/env python3
"""Fit a constant box-correction c:  Pr[box] = c / vol_ratio.
box_emp = q2_single/rho (measured).  c = geomean(box_emp * vol_ratio).
Then recompute E[Ntop]_corr = c * (R1/2) * q2^2 / vol_ratio  and Thin."""
import csv, os, math, sys
RES=os.path.join(os.path.dirname(__file__),"results")
RHF=1.05; ELL1=6.0; BETA=0.8  # 예시용 고정값 (per-q는 0.71-0.90)
def fl(x):
    try: return float(x)
    except: return float('nan')
def vol_ratio(q0,r1):
    v=1.0
    for j in range(1,r1+1):
        qj=q0*RHF**(2*(j-1)); v*=qj/min(2*ELL1,qj)
    return v
def load(tag):
    return list(csv.DictReader(open(os.path.join(RES,f"decomp_{tag}.csv"))))

tags=["baseline","tiny","h8w16"]
# per-config and pooled c
allratios=[]
perc={}
for t in tags:
    rs=load(t); rr=[]
    for r in rs:
        q0=fl(r['q']); r1=int(r['r1']); q2s=fl(r['emp_q2_single']); rho=fl(r['emp_rho'])
        if rho<=0 or q2s<=0: continue
        box_emp=q2s/rho; box_cf=1.0/vol_ratio(q0,r1)
        rr.append(box_emp/box_cf)
    perc[t]=math.exp(sum(math.log(x) for x in rr)/len(rr))
    allratios+=rr
cpool=math.exp(sum(math.log(x) for x in allratios)/len(allratios))
print("fitted box constant c = box_emp/box_cf (geomean):")
for t in tags: print(f"  {t:10s}: c={perc[t]:.3f}")
print(f"  POOLED    : c={cpool:.3f}  (min/max ratio {min(allratios):.2f}/{max(allratios):.2f})")

C=cpool
print(f"\nApply pooled c={C:.3f}:  E[Ntop]_corr = c*(R1/2)*q2^2/vol_ratio,  beta={BETA}")
for t in tags:
    rs=load(t)
    print(f"\n#### {t}")
    print(f"{'q':>4} {'r1':>3} | {'empNtop':>8} {'cfN_corr':>9} {'cor/emp':>7} | {'Real':>6} {'Thin_cor':>8} {'|err|':>6}")
    errs=[]
    for r in rs:
        q0=fl(r['q']); r1=int(r['r1']); empN=fl(r['top_target_class_mean']); mN=fl(r['model_Ntop'])
        vr=vol_ratio(q0,r1); cfN=C*mN/vr
        real=fl(r['real']); thin=1-math.exp(-BETA*cfN); e=abs(thin-real); errs.append(e)
        print(f"{q0:>4.0f} {r1:>3} | {empN:>8.3f} {cfN:>9.3f} {cfN/empN if empN>0 else float('nan'):>7.2f} | {real:>6.3f} {thin:>8.3f} {e:>6.3f}")
    print(f"  mean|Thin_cor - Real| = {sum(errs)/len(errs):.3f}")
