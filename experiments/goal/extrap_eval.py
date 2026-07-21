#!/usr/bin/env python3
"""Extrapolation test: evaluate closed-form models on LARGER configs (R1 >> training max)
not used in fitting. Compares Thin-point / Thin-lower / q2_hat / E[N_top]_hat vs measured.
Outputs results/goal/extrap_eval.csv."""
import csv, os, math, sys
HERE=os.path.dirname(__file__); RES=os.path.join(HERE,"..","results","goal")
sys.path.insert(0, HERE)
import warnings; warnings.filterwarnings("ignore")
import closed_form_candidate as C
def fl(x):
    try:return float(x)
    except:return float('nan')
TAGS=sys.argv[1:] or ["L1","Lmid"]
rows=[]
for tag in TAGS:
    p=os.path.join(RES,f"extend_{tag}.csv")
    if not os.path.exists(p): print(f"[{tag}] missing {p}"); continue
    for r in csv.DictReader(open(p)):
        params=dict(q=int(fl(r['q'])),r1=int(fl(r['r1'])),R1=fl(r['R1']),R2=fl(r['R2']),
            model_top_single=fl(r['model_top_single']),var_over_mean=max(fl(r['var_over_mean']),1.0001))
        real=fl(r['real']); q2e=fl(r['q2_emp']); meanN=fl(r['mean_N'])
        try:
            tp=C.psuc_thin_point(params); q2h=C.q2_hat(params); ENh=C.ENtop_hat(params)
            lo2=C.psuc_thin_lower(params,"second_moment")
        except Exception as e:
            tp=q2h=ENh=lo2=float('nan')
        rows.append(dict(tag=tag,q=params['q'],r1=params['r1'],R1=int(params['R1']),R2=int(params['R2']),
            Real=round(real,4),Compressed=round(fl(r['compressed']),4),
            ThinPoint=round(tp,4),thin_minus_real=round(tp-real,4),
            ThinLow2M=round(lo2,4),low_minus_real=round(lo2-real,4),
            q2_emp=f"{q2e:.2e}",q2_hat=f"{q2h:.2e}",ENtop_emp=round(meanN,3),ENtop_hat=round(ENh,3),
            beta_emp=fl(r['beta_emp'])))
if not rows: print("no data"); sys.exit()
cols=list(rows[0].keys())
with open(os.path.join(RES,"extrap_eval.csv"),"w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=cols); w.writeheader(); [w.writerow(r) for r in rows]
print(f"R1 range in extrapolation set: {min(r['R1'] for r in rows)} – {max(r['R1'] for r in rows)} "
      f"(training max 64,680)\n")
print(f"{'tag':>5} {'q':>3} {'r1':>3} {'R1':>9} {'Real':>6} {'Comp':>6} {'ThinPt':>7} {'tp−real':>8} {'Low2M':>6} {'low−real':>9}")
for r in rows:
    print(f"{r['tag']:>5} {r['q']:>3} {r['r1']:>3} {r['R1']:>9} {r['Real']:>6.3f} {r['Compressed']:>6.3f} "
          f"{r['ThinPoint']:>7.3f} {r['thin_minus_real']:>+8.3f} {r['ThinLow2M']:>6.3f} {r['low_minus_real']:>+9.3f}")
import statistics as st
val=[r for r in rows if r['Real']==r['Real']]
print(f"\nThin-point MAE = {st.mean(abs(r['thin_minus_real']) for r in val):.4f}, "
      f"max overshoot = {max(r['thin_minus_real'] for r in val):+.3f}")
print(f"Compressed MAE = {st.mean(abs(r['Compressed']-r['Real']) for r in val):.4f}")
print(f"Thin-low(2M) max overshoot = {max(r['low_minus_real'] for r in val):+.3f} "
      f"({'valid lower bound' if max(r['low_minus_real'] for r in val)<=0.02 else 'NOT a lower bound here'})")
