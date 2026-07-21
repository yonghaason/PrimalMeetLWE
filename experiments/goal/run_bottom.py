#!/usr/bin/env python3
"""GOAL p_ncf^(1) discrepancy: collect BottomNCF (E[A],E[H],E[AH] uncond/topcond + class union)
+ p_ncf_fit (beta from per-n) across q. Output results/goal/bottom_{tag}.csv."""
import argparse, subprocess, os, sys, csv, math
HERE=os.path.dirname(__file__); BIN=os.path.join(HERE,"..","..","build","meet_lwe_matrix_goal")
RES=os.path.join(HERE,"..","results","goal")
def kv(l): return {k:v for t in l.split()[1:] if "=" in t for k,v in [t.split("=",1)]}
def fitb(pn):
    best,bl=float('nan'),-1e18
    for i in range(1,2000):
        b=i/2000;ll=0
        for n,ru,su in pn:
            if n<=0:continue
            x=min(max(1-(1-b)**n,1e-12),1-1e-12);ll+=su*math.log(x)+(ru-su)*math.log(1-x)
        if ll>bl:bl,best=ll,b
    return best
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--tag",required=True); ap.add_argument("--m",type=int,required=True)
    ap.add_argument("--d",type=int,required=True); ap.add_argument("--h",type=int,required=True)
    ap.add_argument("--w1",type=int,required=True); ap.add_argument("--w2",type=int,required=True)
    ap.add_argument("--repeat",type=int,default=2000); ap.add_argument("--threads",type=int,default=12)
    ap.add_argument("--seed",type=int,default=2024)
    ap.add_argument("--qs",default="10,12,14,16,18,20,24,28,34,42,50")
    a=ap.parse_args(); qs=[int(x) for x in a.qs.split(",")]
    os.makedirs(RES,exist_ok=True); out=os.path.join(RES,f"bottom_{a.tag}.csv"); rows=[]
    for q in qs:
        cmd=[BIN,"-m",str(a.m),"-d",str(a.d),"-h",str(a.h),"-q",str(q),"-t","2","-C","2",
             "--w1",str(a.w1),"--w2",str(a.w2),"--seed",str(a.seed),
             "--repeat",str(a.repeat),"--repeat-threads",str(a.threads)]
        try: r=subprocess.run(cmd,capture_output=True,text=True,timeout=10800)
        except subprocess.TimeoutExpired: sys.stderr.write(f"[{a.tag}] q={q} TIMEOUT\n"); continue
        be=scan=None; pn=[]
        for ln in r.stdout.splitlines():
            if ln.startswith("BottomNCF"): be=kv(ln)
            elif ln.startswith("ScanSummary"): scan=kv(ln)
            elif ln.startswith("NtopN"):
                d=kv(ln); pn.append((int(float(d['n'])),int(float(d['runs'])),int(float(d['succ']))))
        if be is None or scan is None: sys.stderr.write(f"[{a.tag}] q={q} missing\n"); continue
        beta=fitb([(n,ru,su) for n,ru,su in pn if n>0])
        row=dict(tag=a.tag,q=q,r1=scan['r1'],R1=scan['R1'],R2=scan['R2'],real=scan['real'],
            N_surv_mean=scan['top_target_class_mean'],
            p_adm1=be['p_adm1_model'],p_hash1=be['p_hash1_model'],p_prod=be['p_prod_model'],
            E_A_unc=be['E_A_unc'],E_H_unc=be['E_H_unc'],E_AH_unc=be['E_AH_unc'],
            E_A_top=be['E_A_top'],E_H_top=be['E_H_top'],E_AH_top=be['E_AH_top'],
            E_classunion_top=be['E_classunion_top'],n_top=be['n_top'],
            p_ncf_fit=round(beta,4))
        rows.append(row)
        sys.stderr.write(f"[{a.tag}] q={q} prod={be['p_prod_model']} AH_unc={be['E_AH_unc']} "
                         f"AH_top={be['E_AH_top']} union={be['E_classunion_top']} fit={beta:.3f} n_top={be['n_top']}\n")
    if rows:
        with open(out,"w",newline="") as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0].keys())); w.writeheader(); [w.writerow(x) for x in rows]
    sys.stderr.write(f"[{a.tag}] DONE -> {out}\n")
if __name__=="__main__": main()
