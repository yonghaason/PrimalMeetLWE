#!/usr/bin/env python3
"""Emit LaTeX table fragments for the model-comparison writeup.
Q1 tables use sweep_*.csv; Q2/Q3 tables use decomp_*.csv."""
import csv, glob, os, math
from collections import defaultdict

RES = os.path.join(os.path.dirname(__file__), "results")
def fl(x):
    try: return float(x)
    except: return float("nan")
def load(p):
    with open(p) as f: return list(csv.DictReader(f))

def sweeps():
    out = {}
    for f in sorted(glob.glob(os.path.join(RES, "sweep_*.csv"))):
        if "smoketest" in f: continue
        out[os.path.basename(f)[6:-4]] = load(f)
    return out
def decomps():
    out = {}
    for f in sorted(glob.glob(os.path.join(RES, "decomp_*.csv"))):
        out[os.path.basename(f)[7:-4]] = load(f)
    return out

ORDER = ["tiny","h12","baseline","w2hi","h8w16","d24","d36","m25","m40"]
def keyfn(t): return ORDER.index(t) if t in ORDER else 99

def tbl_q1_ordering():
    S = sweeps()
    print("% ==== Q1 ordering summary ====")
    print(r"\begin{center}\begin{tabular}{lrrrrrr}")
    print(r"\toprule")
    print(r"config & $\Rone$ & $\Rtwo$ & $n$ & $\#(\mathrm{comp}\ge\mathrm{many})$ & "
          r"$\#(\text{comp가 Real에 더 가까움})$ & $\overline{\mathrm{comp}-\mathrm{many}}$\\")
    print(r"\midrule")
    for t in sorted(S, key=keyfn):
        rs = S[t]; n=len(rs)
        R1=rs[0].get("R1",""); R2=rs[0].get("R2","")
        cge=sum(1 for r in rs if fl(r["compressed"])>=fl(r["many"])-1e-9)
        ccl=sum(1 for r in rs if abs(fl(r["compressed"])-fl(r["real"]))<=abs(fl(r["many"])-fl(r["real"])))
        mcm=sum(fl(r["compressed"])-fl(r["many"]) for r in rs)/n
        print(f"{t} & {R1} & {R2} & {n} & {cge} & {ccl} & {mcm:.3f}\\\\")
    print(r"\bottomrule")
    print(r"\end{tabular}\end{center}")

def tbl_q1_jensen(tag="baseline"):
    S = sweeps()
    rs = S[tag]
    print(f"% ==== Q1 Jensen gap, config={tag} ====")
    print(r"\begin{center}\begin{tabular}{rrrrrr}")
    print(r"\toprule")
    print(r"$q$ & $r_1$ & Compressed & Many & Real & comp$-$many\\")
    print(r"\midrule")
    for r in rs:
        print(f"{r['q']} & {r['r1']} & {fl(r['compressed']):.4f} & {fl(r['many']):.4f} & "
              f"{fl(r['real']):.3f} & {fl(r['compressed'])-fl(r['many']):.4f}\\\\")
    print(r"\bottomrule")
    print(r"\end{tabular}\end{center}")

def tbl_q2_decomp(tag="baseline"):
    D = decomps()
    rs = D[tag]
    print(f"% ==== Q2 decomposition, config={tag} ====")
    print(r"\begin{center}\begin{tabular}{rrrrrrrr}")
    print(r"\toprule")
    print(r"$q$ & $r_1$ & Compressed & Real & $\mathbb{E}^{\mathrm{model}}[\Ntop]$ & "
          r"$\mathbb{E}[\Ntop]$ & $\prep^{(1)}\padm^{(1)}\phash^{(1)}$ & $\Pr[\text{suc}\mid\Ntop\!>\!0]$\\")
    print(r"\midrule")
    for r in rs:
        print(f"{r['q']} & {r['r1']} & {fl(r['compressed']):.4f} & {fl(r['real']):.3f} & "
              f"{fl(r['model_Ntop']):.1f} & {fl(r['top_target_class_mean']):.2f} & "
              f"{fl(r['model_bottom_factor']):.5f} & {fl(r['success_given_top_pos']):.3f}\\\\")
    print(r"\bottomrule")
    print(r"\end{tabular}\end{center}")

def tbl_q3_corr(tags=("tiny","baseline","h8w16")):
    D = decomps()
    print(f"% ==== Q3 correlation/over-estimate, configs={tags} ====")
    print(r"\begin{center}\begin{tabular}{lrrrrrr}")
    print(r"\toprule")
    print(r"config & $q$ & $r_1$ & $q_2^{\mathrm{model}}$ & $\qsing$ & "
          r"$q_2^{\mathrm{model}}/\qsing$ & $\rho/\qsing$\\")
    print(r"\midrule")
    for t in tags:
        if t not in D: continue
        rs = D[t]
        for r in rs:
            q2m=fl(r["model_q2"]); q2e=fl(r["emp_q2_single"]); rho=fl(r["emp_rho"])
            qr = q2m/q2e if q2e>0 else float('nan')
            rr = rho/q2e if q2e>0 else float('nan')
            print(f"{t} & {r['q']} & {r['r1']} & {q2m:.4f} & {q2e:.5f} & {qr:.0f} & {rr:.0f}\\\\")
        print(r"\midrule")
    print(r"\bottomrule")
    print(r"\end{tabular}\end{center}")

def tbl_q3_poisson(tag="baseline"):
    D = decomps()
    rs = D[tag]
    print(f"% ==== Q3 Poisson + Real_pred, config={tag} ====")
    print(r"\begin{center}\begin{tabular}{rrrrrr}")
    print(r"\toprule")
    print(r"$q$ & $\mathbb{E}[\Ntop]$ & $\Pr[\Ntop\!>\!0]$ & $1-e^{-\mathbb{E}[\Ntop]}$ & "
          r"Real & $(1-e^{-\mathbb{E}[\Ntop]})\Pr[\text{suc}\mid\Ntop\!>\!0]$\\")
    print(r"\midrule")
    for r in rs:
        eN=fl(r["top_target_class_mean"]); pgt=fl(r["success_given_top_pos"])
        print(f"{r['q']} & {eN:.2f} & {fl(r['top_target_class_posfrac']):.3f} & "
              f"{fl(r['top_target_class_poisson']):.3f} & {fl(r['real']):.3f} & "
              f"{(1-math.exp(-eN))*pgt:.3f}\\\\")
    print(r"\bottomrule")
    print(r"\end{tabular}\end{center}")

if __name__ == "__main__":
    import sys
    name = sys.argv[1] if len(sys.argv)>1 else "all"
    fns = {"q1ord":tbl_q1_ordering,"q1jen":tbl_q1_jensen,"q2":tbl_q2_decomp,
           "q3corr":tbl_q3_corr,"q3pois":tbl_q3_poisson}
    if name=="all":
        for k,fn in fns.items():
            print(f"\n%%%%%%%%%% {k} %%%%%%%%%%"); fn()
    else:
        fns[name]()
