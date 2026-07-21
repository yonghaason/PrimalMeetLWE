#!/usr/bin/env python3
"""Diagnose the closed-form factors against directly-measured emp_q2_single, emp_rho.
emp Pr[box]  = q2_single / rho   (since q2_single = Pr[box]*Pr[recon], rho = Pr[recon])
emp Pr[recon]= rho
closed-form:  Pr[box]_cf = 1/vol_ratio ,  Pr[recon]_cf = model_q2
"""
import csv, os, math, sys
RES = os.path.join(os.path.dirname(__file__), "results")
RHF=1.05; ELL1=6.0
def fl(x):
    try: return float(x)
    except: return float('nan')
def vol_ratio(q0,r1):
    v=1.0
    for j in range(1,r1+1):
        qj=q0*RHF**(2*(j-1)); v*=qj/min(2*ELL1,qj)
    return v
def run(tag):
    rows=list(csv.DictReader(open(os.path.join(RES,f"decomp_{tag}.csv"))))
    print(f"\n#### {tag}")
    print(f"{'q':>4} {'r1':>3} | {'box_emp':>9} {'box_cf':>9} {'cf/emp':>7} | "
          f"{'rec_emp':>8} {'rec_cf':>8} {'cf/emp':>7}")
    for r in rows:
        q0=fl(r['q']); r1=int(r['r1'])
        q2s=fl(r['emp_q2_single']); rho=fl(r['emp_rho']); mq2=fl(r['model_q2'])
        box_emp = q2s/rho if rho>0 else float('nan')
        box_cf = 1.0/vol_ratio(q0,r1)
        rec_emp = rho
        rec_cf = mq2
        print(f"{q0:>4.0f} {r1:>3} | {box_emp:>9.5f} {box_cf:>9.5f} {box_cf/box_emp if box_emp>0 else float('nan'):>7.2f} | "
              f"{rec_emp:>8.4f} {rec_cf:>8.4f} {rec_cf/rec_emp if rec_emp>0 else float('nan'):>7.2f}")
if __name__=="__main__":
    for t in (sys.argv[1:] or ["baseline","tiny","h8w16"]):
        if os.path.exists(os.path.join(RES,f"decomp_{t}.csv")): run(t)
