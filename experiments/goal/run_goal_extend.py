#!/usr/bin/env python3
"""Extrapolation test: larger q (and/or larger config), optional fixed r1.
Captures ScanSummary + NtopDist + NtopN + StageBreakdown in one CSV per (q).
Outputs results/goal/extend_{tag}.csv with everything needed to test f(q) and Thin-point at large q."""
import argparse, subprocess, os, sys, csv, math
HERE=os.path.dirname(__file__); BIN=os.path.join(HERE,"..","..","build","meet_lwe_matrix_goal")
RES=os.path.join(HERE,"..","results","goal")
def kv(line): return {k:v for tok in line.split()[1:] if "=" in tok for k,v in [tok.split("=",1)]}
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
    ap.add_argument("--tag",required=True)
    ap.add_argument("--m",type=int,required=True); ap.add_argument("--d",type=int,required=True)
    ap.add_argument("--h",type=int,required=True); ap.add_argument("--w1",type=int,required=True)
    ap.add_argument("--w2",type=int,required=True); ap.add_argument("--C",type=int,default=2)
    ap.add_argument("--repeat",type=int,default=2000); ap.add_argument("--threads",type=int,default=8)
    ap.add_argument("--seed",type=int,default=2024); ap.add_argument("--r1_override",type=int,default=-1)
    ap.add_argument("--qs",default="50,60,70,85,100,120,150,200")
    a=ap.parse_args()
    qs=[int(x) for x in a.qs.split(",")]
    os.makedirs(RES,exist_ok=True); out=os.path.join(RES,f"extend_{a.tag}.csv"); rows=[]
    for q in qs:
        cmd=[BIN,"-m",str(a.m),"-d",str(a.d),"-h",str(a.h),"-q",str(q),"-t","2","-C",str(a.C),
             "--w1",str(a.w1),"--w2",str(a.w2),"--seed",str(a.seed),
             "--repeat",str(a.repeat),"--repeat-threads",str(a.threads)]
        if a.r1_override>0: cmd+=["--r1-override",str(a.r1_override)]
        try: r=subprocess.run(cmd,capture_output=True,text=True,timeout=21600)
        except subprocess.TimeoutExpired: sys.stderr.write(f"[{a.tag}] q={q} TIMEOUT\n"); continue
        scan=nd=sb=None; pern=[]
        for ln in r.stdout.splitlines():
            if ln.startswith("ScanSummary"): scan=kv(ln)
            elif ln.startswith("NtopDist"): nd=kv(ln)
            elif ln.startswith("StageBreakdown"): sb=kv(ln)
            elif ln.startswith("NtopN"):
                d=kv(ln); pern.append((int(float(d['n'])),int(float(d['runs'])),int(float(d['succ']))))
        if scan is None or sb is None:
            sys.stderr.write(f"[{a.tag}] q={q} missing output\n{r.stdout[-300:]}\n"); continue
        beta=fitb([(n,ru,su) for n,ru,su in pern if n>0])
        row=dict(tag=a.tag,q=q,r1=scan['r1'],R1=scan['R1'],R2=scan['R2'],real=scan['real'],
            compressed=scan['compressed'],q2_emp=scan['emp_q2_single'],rho_emp=scan['emp_rho'],
            model_q2=scan['model_q2'],model_top_single=scan['model_top_single'],
            mean_N=nd['mean'],var_N=nd['var'],var_over_mean=nd['var_over_mean'],beta_emp=round(beta,4),
            listincl=sb['listincl_mean'],admiss=sb['admiss_mean'],model_listincl=sb['model_listincl'],
            model_Xtop=sb.get('dedup_Xtop_mean'),top_pair_incl=sb['top_pair_inclusion'])
        # f(q) per coordinate
        li=float(sb['listincl_mean']); ad=float(sb['admiss_mean']); r1=int(scan['r1'])
        # model per-pair admissibility = model_top_single (incl top_pair_incl)... use model_Xtop/listincl
        mx=float(scan['model_q2'])  # placeholder; compute below
        try:
            emp_pp=ad/li; mdl_pp=(float(sb['model_listincl'])*float(scan['model_top_single'])/float(sb['top_pair_inclusion']))/li
            row['f_q_percoord']=round((mdl_pp/emp_pp)**(1.0/r1),3) if (emp_pp>0 and mdl_pp>0) else ''
        except Exception: row['f_q_percoord']=''
        rows.append(row)
        sys.stderr.write(f"[{a.tag}] q={q} r1={row['r1']} real={row['real']} q2_emp={row['q2_emp']} "
                         f"mean_N={row['mean_N']} beta={row['beta_emp']} f_q={row.get('f_q_percoord')}\n")
    if rows:
        with open(out,"w",newline="") as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0].keys())); w.writeheader(); [w.writerow(x) for x in rows]
    sys.stderr.write(f"[{a.tag}] DONE -> {out}\n")
if __name__=="__main__": main()
