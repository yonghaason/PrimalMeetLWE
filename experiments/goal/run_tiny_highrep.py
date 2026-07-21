#!/usr/bin/env python3
"""§2 high-repeat tiny Scan B (r1_override=5) for overshoot-origin decomposition.
Dumps per (q,seed): real, mean_N, var_N + per-n histogram. Outputs:
  results/goal/tiny_hr_dist.csv  (one row per q,seed: NtopDist fields + real)
  results/goal/tiny_hr_pern.csv  (per q,seed,n)
"""
import subprocess, os, sys, csv
HERE=os.path.dirname(__file__); BIN=os.path.join(HERE,"..","..","build","meet_lwe_matrix_goal")
RES=os.path.join(HERE,"..","results","goal")
def kv(line): return {k:v for tok in line.split()[1:] if "=" in tok for k,v in [tok.split("=",1)]}
M,D,H,W1,W2="30","30","8","4","2"; R1OV="5"
QS=[10,11,12,13,14,15,16,18,20]; SEEDS=[2024,2025,2026]
HEAVY={12:50000,14:50000}; BASE=20000
def main():
    os.makedirs(RES,exist_ok=True)
    drows=[]; prows=[]
    for seed in SEEDS:
        for q in QS:
            rep=HEAVY.get(q,BASE)
            cmd=[BIN,"-m",M,"-d",D,"-h",H,"-q",str(q),"-t","2","-C","2","--w1",W1,"--w2",W2,
                 "--r1-override",R1OV,"--seed",str(seed),"--repeat",str(rep),"--repeat-threads","12"]
            r=subprocess.run(cmd,capture_output=True,text=True,timeout=14400)
            scan=nd=None
            for ln in r.stdout.splitlines():
                if ln.startswith("ScanSummary"): scan=kv(ln)
                elif ln.startswith("NtopDist"): nd=kv(ln)
                elif ln.startswith("NtopN"):
                    d=kv(ln); prows.append({"seed":seed,"q":q,"n":d["n"],"runs":d["runs"],"succ":d["succ"],"p_suc_cond":d["p_suc_cond"]})
            if nd is None: sys.stderr.write(f"seed={seed} q={q} FAIL\n"); continue
            drows.append({"seed":seed,"q":q,"repeat":rep,"r1":nd["r1"],"real":scan["real"],
                          "mean_N":nd["mean"],"var_N":nd["var"],"var_over_mean":nd["var_over_mean"]})
            sys.stderr.write(f"seed={seed} q={q} rep={rep} real={scan['real']} mean={nd['mean']} var/mean={nd['var_over_mean']}\n")
    with open(os.path.join(RES,"tiny_hr_dist.csv"),"w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(drows[0].keys())); w.writeheader(); [w.writerow(x) for x in drows]
    with open(os.path.join(RES,"tiny_hr_pern.csv"),"w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=["seed","q","n","runs","succ","p_suc_cond"]); w.writeheader(); [w.writerow(x) for x in prows]
    sys.stderr.write("DONE tiny_hr\n")
if __name__=="__main__": main()
