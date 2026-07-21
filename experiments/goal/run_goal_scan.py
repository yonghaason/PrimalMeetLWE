#!/usr/bin/env python3
"""GOAL Phase 3 §8: separate q from r1 using --r1-override (already in goal binary).
Scan A: fix q, vary r1 (manual).   Scan B: fix r1, vary q.
Dumps ScanSummary + NtopDist + NtopN-fit(beta) to results/goal/scan{A,B}_{tag}.csv .
"""
import argparse, subprocess, os, sys, csv, math

HERE = os.path.dirname(__file__)
BIN = os.path.join(HERE, "..", "..", "build", "meet_lwe_matrix_goal")
RES = os.path.join(HERE, "..", "results", "goal")

def parse_kv(line):
    return {k: v for tok in line.split()[1:] if "=" in tok for k, v in [tok.split("=", 1)]}

def fit_beta(per_n):
    best, bll = float('nan'), -1e18
    for i in range(1, 4000):
        b = i/4000; ll = 0.0
        for n, ru, su in per_n:
            if n <= 0: continue
            pn = min(max(1-(1-b)**n, 1e-12), 1-1e-12); ll += su*math.log(pn)+(ru-su)*math.log(1-pn)
        if ll > bll: bll, best = ll, b
    return best

def run_one(args, q, r1ov):
    cmd = [BIN, "-m", str(args.m), "-d", str(args.d), "-h", str(args.h),
           "-q", str(q), "-t", "2", "-C", str(args.C),
           "--w1", str(args.w1), "--w2", str(args.w2),
           "--seed", str(args.seed),
           "--repeat", str(args.repeat), "--repeat-threads", str(args.threads)]
    if r1ov > 0: cmd += ["--r1-override", str(r1ov)]
    res = subprocess.run(cmd, capture_output=True, text=True, timeout=10800)
    scan = ndist = None; per_n = []
    for ln in res.stdout.splitlines():
        if ln.startswith("ScanSummary"): scan = parse_kv(ln)
        elif ln.startswith("NtopDist"): ndist = parse_kv(ln)
        elif ln.startswith("NtopN"):
            d = parse_kv(ln); per_n.append((int(float(d['n'])), int(float(d['runs'])), int(float(d['succ']))))
    if scan is None or ndist is None: return None
    beta = fit_beta([(n, ru, su) for n, ru, su in per_n if n > 0])
    return scan, ndist, beta

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["A", "B"], required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--m", type=int, default=30); ap.add_argument("--d", type=int, default=30)
    ap.add_argument("--h", type=int, default=10); ap.add_argument("--w1", type=int, default=6)
    ap.add_argument("--w2", type=int, default=3); ap.add_argument("--C", type=int, default=2)
    ap.add_argument("--repeat", type=int, default=2000); ap.add_argument("--threads", type=int, default=30)
    ap.add_argument("--seed", type=int, default=2024)
    ap.add_argument("--fix_q", type=float, default=16)      # Scan A
    ap.add_argument("--r1_list", default="5,6,7,8,9,10,11,12,14")  # Scan A
    ap.add_argument("--fix_r1", type=int, default=9)        # Scan B
    ap.add_argument("--q_list", default="10,12,14,16,18,20,24,28,34")  # Scan B
    args = ap.parse_args()
    os.makedirs(RES, exist_ok=True)
    out = os.path.join(RES, f"scan{args.mode}_{args.tag}.csv")
    rows = []
    if args.mode == "A":
        items = [(args.fix_q, int(x)) for x in args.r1_list.split(",")]
    else:
        items = [(float(x) if "." in x else int(x), args.fix_r1) for x in args.q_list.split(",")]
    for q, r1ov in items:
        r = run_one(args, q, r1ov)
        if r is None:
            sys.stderr.write(f"[{args.mode}/{args.tag}] q={q} r1ov={r1ov} FAIL\n"); continue
        scan, ndist, beta = r
        row = {"mode": args.mode, "tag": args.tag, "q": q, "r1_override": r1ov,
               "r1_actual": scan.get("r1"), "real": scan.get("real"),
               "compressed": scan.get("compressed"), "many": scan.get("many"),
               "emp_ENtop": ndist.get("mean"), "var_over_mean": ndist.get("var_over_mean"),
               "model_Ntop": scan.get("model_Ntop"), "model_bottom_factor": scan.get("model_bottom_factor"),
               "beta_fit": round(beta, 4), "p_rep1": scan.get("p_rep1"),
               "emp_q2_single": scan.get("emp_q2_single"), "emp_rho": scan.get("emp_rho")}
        rows.append(row)
        sys.stderr.write(f"[{args.mode}/{args.tag}] q={q} r1ov={r1ov} r1act={row['r1_actual']} "
                         f"real={row['real']} comp={row['compressed']} E[N]={row['emp_ENtop']} beta={row['beta_fit']}\n")
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader()
        for r in rows: w.writerow(r)
    sys.stderr.write(f"[{args.mode}/{args.tag}] DONE -> {out}\n")

if __name__ == "__main__":
    main()
