#!/usr/bin/env python3
"""GOAL p_ncf^(1): build decomposition table + ratio scaling from bottom_*.csv.
Gap ladder: p_prod(E[A]E[H]) -> E[AH]_unc -> E[AH]_top -> E[class union] vs p_ncf_fit.
Outputs pnc1_decomposition.csv, ratio_scaling_fit.csv, and prints summary."""
import csv, os, math, statistics as st, glob
HERE=os.path.dirname(__file__); RES=os.path.join(HERE,"..","results","goal")
def fl(x):
    try:return float(x)
    except:return float('nan')
rows=[]
for f in sorted(glob.glob(os.path.join(RES,"bottom_*.csv"))):
    for r in csv.DictReader(open(f)):
        if int(fl(r['n_top']))<100: continue   # low-confidence skip
        prod=fl(r['p_prod']); EA=fl(r['E_A_unc']); EH=fl(r['E_H_unc'])
        AHu=fl(r['E_AH_unc']); AHt=fl(r['E_AH_top']); uni=fl(r['E_classunion_top']); fit=fl(r['p_ncf_fit'])
        rows.append(dict(tag=r['tag'],q=int(fl(r['q'])),r1=int(fl(r['r1'])),R1=int(fl(r['R1'])),
            n_top=int(fl(r['n_top'])),
            p_prod=round(prod,4), E_AH_unc=round(AHu,4), E_AH_top=round(AHt,4), E_union=round(uni,4),
            p_ncf_fit=round(fit,4),
            G_joint=round(AHu/(EA*EH),3) if EA*EH>0 else float('nan'),   # correlation
            G_topcond=round(AHt/AHu,3) if AHu>0 else float('nan'),       # top conditioning
            G_class=round(uni/AHt,3) if AHt>0 else float('nan'),         # symmetric union
            union_minus_fit=round(uni-fit,4), real=fl(r['real']), Nsurv=fl(r['N_surv_mean'])))
cols=list(rows[0].keys())
with open(os.path.join(RES,"pnc1_decomposition.csv"),"w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=cols); w.writeheader(); [w.writerow(r) for r in rows]

print(f"{len(rows)} points (n_top>=100). Gap ladder means:")
for k in ['p_prod','E_AH_unc','E_AH_top','E_union','p_ncf_fit']:
    print(f"  {k:12s} mean={st.mean(r[k] for r in rows):.3f}")
print("\nstage ratios (geo-mean):")
for k,desc in [('G_joint','E[AH]/E[A]E[H] (correlation)'),('G_topcond','top-cond'),('G_class','sym union')]:
    v=[r[k] for r in rows if r[k]==r[k] and r[k]>0]
    print(f"  {k:10s} {math.exp(st.mean(math.log(x) for x in v)):.2f}x   ({desc})")
print(f"\nE[union] vs p_ncf_fit: mean(union-fit)={st.mean(r['union_minus_fit'] for r in rows):+.4f}, "
      f"max|.|={max(abs(r['union_minus_fit']) for r in rows):.3f}")
# does union close the gap? (union/fit ~ 1)
ratio=[r['E_union']/r['p_ncf_fit'] for r in rows if r['p_ncf_fit']>0]
print(f"E[union]/p_ncf_fit: mean={st.mean(ratio):.3f} (1.0 = fully explained)")

# ratio scaling: is G_eff = fit/p_prod ~ constant or simple?
print("\nG_eff = p_ncf_fit / p_prod:")
geff=[r['p_ncf_fit']/r['p_prod'] for r in rows if r['p_prod']>0]
print(f"  range {min(geff):.2f}-{max(geff):.2f}, mean {st.mean(geff):.2f}")
with open(os.path.join(RES,"ratio_scaling_fit.csv"),"w",newline="") as f:
    sc=["tag","q","r1","R1","p_prod","p_ncf_fit","G_joint","G_topcond","G_class"]
    w=csv.DictWriter(f,fieldnames=sc); w.writeheader()
    for r in rows: w.writerow({k:r[k] for k in sc})
print("\n-> pnc1_decomposition.csv, ratio_scaling_fit.csv")
