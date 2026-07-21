#!/usr/bin/env python3
"""Run box_experiment across q for each config (r1 read from decomp_*.csv),
then combine with emp_rho (measured full rho) and model_q2 (Pr[rec]) to extract
rho_rec = rho / rho_box and compare to Pr[rec]."""
import csv, os, subprocess, sys, math
RES=os.path.join(os.path.dirname(__file__),"results")
BIN=os.path.join(os.path.dirname(__file__),"..","build","box_experiment")
CFG={"baseline":(30,30,10,6),"tiny":(30,30,8,4),"h8w16":(30,30,8,6)}
INST=3000; PAIRS=1000

def parse(out):
    for ln in out.splitlines():
        if ln.startswith("BoxExp"):
            return {k:v for k,v in (t.split("=",1) for t in ln.split()[1:] if "=" in t)}
    return None

def main():
    tag=sys.argv[1]
    m,d,h,w1=CFG[tag]
    dec=list(csv.DictReader(open(os.path.join(RES,f"decomp_{tag}.csv"))))
    out=[]
    for r in dec:
        q=r["q"]; r1=r["r1"]
        cmd=[BIN,"-m",str(m),"-d",str(d),"-h",str(h),"-q",str(q),"--w1",str(w1),
             "--r1",str(r1),"--instances",str(INST),"--pairs",str(PAIRS),"--seed","777"]
        res=subprocess.run(cmd,capture_output=True,text=True,timeout=3600)
        b=parse(res.stdout)
        if not b: sys.stderr.write(f"q={q} fail\n{res.stdout[-300:]}\n"); continue
        rho=float(r["emp_rho"]); q2=float(r["model_q2"]); rho_box=float(b["rho_box"])
        rho_rec= rho/rho_box if rho_box>0 else float("nan")
        row=dict(tag=tag,q=q,r1=r1,pr_box1=b["pr_box1"],rho_box=b["rho_box"],
                 cf_rho_box=b["cf_rho_box"],mean_abs_ms=b["mean_abs_ms"],
                 emp_rho=rho, model_q2=q2, rho_rec=rho_rec,
                 rho_rec_over_prrec=(rho_rec/q2 if q2>0 else float("nan")),
                 box1_cnt=b["box1_cnt"])
        out.append(row)
        sys.stderr.write(f"q={q} r1={r1} rho_box={float(b['rho_box']):.3f} "
              f"cf={float(b['cf_rho_box']):.3f} | rho={rho:.3f} Pr[rec]={q2:.3f} "
              f"rho_rec={rho_rec:.3f} rec/Pr[rec]={rho_rec/q2 if q2>0 else 0:.2f}\n")
    with open(os.path.join(RES,f"box_{tag}.csv"),"w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(out[0].keys())); w.writeheader()
        for row in out: w.writerow(row)
    sys.stderr.write(f"DONE -> box_{tag}.csv\n")

if __name__=="__main__": main()
