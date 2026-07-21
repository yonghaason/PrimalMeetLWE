#!/usr/bin/env python3
"""GOAL Table 6: collect StageBreakdown (candidate->list-included->admissible->dedup) across q.
Dumps results/goal/stage_{tag}.csv."""
import argparse, subprocess, os, sys, csv
HERE=os.path.dirname(__file__)
BIN=os.path.join(HERE,"..","..","build","meet_lwe_matrix_goal")
RES=os.path.join(HERE,"..","results","goal")
def kv(line): return {k:v for tok in line.split()[1:] if "=" in tok for k,v in [tok.split("=",1)]}
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--tag",required=True); ap.add_argument("--m",type=int,required=True)
    ap.add_argument("--d",type=int,required=True); ap.add_argument("--h",type=int,required=True)
    ap.add_argument("--w1",type=int,required=True); ap.add_argument("--w2",type=int,required=True)
    ap.add_argument("--repeat",type=int,default=2000); ap.add_argument("--threads",type=int,default=16)
    ap.add_argument("--seed",type=int,default=2024)
    ap.add_argument("--qs",default="10,12,14,16,18,20,24,28,34,42,50")
    a=ap.parse_args()
    qs=[int(x) for x in a.qs.split(",")]
    os.makedirs(RES,exist_ok=True)
    out=os.path.join(RES,f"stage_{a.tag}.csv"); rows=[]
    for q in qs:
        cmd=[BIN,"-m",str(a.m),"-d",str(a.d),"-h",str(a.h),"-q",str(q),"-t","2","-C","2",
             "--w1",str(a.w1),"--w2",str(a.w2),"--seed",str(a.seed),
             "--repeat",str(a.repeat),"--repeat-threads",str(a.threads)]
        r=subprocess.run(cmd,capture_output=True,text=True,timeout=10800)
        sb=ct=None
        for ln in r.stdout.splitlines():
            if ln.startswith("StageBreakdown"): sb=kv(ln)
            elif ln.startswith("ChildType"): ct=kv(ln)
        if sb is None: sys.stderr.write(f"[{a.tag}] q={q} no StageBreakdown\n"); continue
        row={"tag":a.tag,"q":q,**sb}
        if ct: row["model_Xtop_mean"]=ct.get("model_Xtop_mean")
        rows.append(row)
        sys.stderr.write(f"[{a.tag}] q={q} R2={sb.get('candidate_R2')} listincl={sb.get('listincl_mean')} "
                         f"model_listincl={sb.get('model_listincl')} admiss={sb.get('admiss_mean')} "
                         f"dedup={sb.get('dedup_Xtop_mean')}\n")
    with open(out,"w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0].keys())); w.writeheader()
        for r in rows: w.writerow(r)
    sys.stderr.write(f"[{a.tag}] DONE -> {out}\n")
if __name__=="__main__": main()
