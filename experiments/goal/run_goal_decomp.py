#!/usr/bin/env python3
"""GOAL Phase 1 driver. Runs the SEPARATE goal binary (build/meet_lwe_matrix_goal,
built from experiments/exec/meet_lwe_matrix_goal.cpp) across q for a config and dumps:
  - results/goal/dist_{tag}.csv : per-q ScanSummary + NtopDist fields (N_top distribution)
  - results/goal/pern_{tag}.csv : per-(q,n) NtopN rows (Pr[success | N_top=n])
Does NOT touch the original meet_lwe_matrix.cpp / meet_lwe_matrix_instr.
"""
import argparse, subprocess, os, sys, csv

HERE = os.path.dirname(__file__)
BIN = os.path.join(HERE, "..", "..", "build", "meet_lwe_matrix_goal")
RESULTS = os.path.join(HERE, "..", "results", "goal")

def parse_kv(line, prefix):
    out = {}
    for tok in line.split()[1:]:
        if "=" in tok:
            k, v = tok.split("=", 1)
            out[k] = v
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", required=True)
    ap.add_argument("--m", type=int, required=True)
    ap.add_argument("--d", type=int, required=True)
    ap.add_argument("--h", type=int, required=True)
    ap.add_argument("--w1", type=int, required=True)
    ap.add_argument("--w2", type=int, required=True)
    ap.add_argument("--C", type=int, default=2)
    ap.add_argument("--repeat", type=int, default=2000)
    ap.add_argument("--threads", type=int, default=32)
    ap.add_argument("--seed", type=int, default=2024)
    ap.add_argument("--qs", default="10,12,14,16,18,20,24,28,34,42,50")
    ap.add_argument("--suffix", default="", help="filename suffix, e.g. '5' -> dist5_{tag}.csv")
    args = ap.parse_args()

    qs = [float(x) if "." in x else int(x) for x in args.qs.split(",")]
    os.makedirs(RESULTS, exist_ok=True)
    dist_path = os.path.join(RESULTS, f"dist{args.suffix}_{args.tag}.csv")
    pern_path = os.path.join(RESULTS, f"pern{args.suffix}_{args.tag}.csv")

    dist_rows, pern_rows, keys = [], [], None
    meta = {"tag": args.tag, "m": args.m, "d": args.d, "h": args.h,
            "w1": args.w1, "w2": args.w2, "repeat": args.repeat, "seed": args.seed}
    for q in qs:
        cmd = [BIN, "-m", str(args.m), "-d", str(args.d), "-h", str(args.h),
               "-q", str(q), "-t", "2", "-C", str(args.C),
               "--w1", str(args.w1), "--w2", str(args.w2),
               "--seed", str(args.seed),
               "--repeat", str(args.repeat), "--repeat-threads", str(args.threads)]
        try:
            res = subprocess.run(cmd, capture_output=True, text=True, timeout=10800)
        except subprocess.TimeoutExpired:
            sys.stderr.write(f"[{args.tag}] q={q} TIMEOUT\n"); continue
        scan = ndist = None
        for ln in res.stdout.splitlines():
            if ln.startswith("ScanSummary"): scan = parse_kv(ln, "ScanSummary")
            elif ln.startswith("NtopDist"):  ndist = parse_kv(ln, "NtopDist")
            elif ln.startswith("NtopN"):
                d = parse_kv(ln, "NtopN")
                pern_rows.append({"tag": args.tag, **d})
        if scan is None or ndist is None:
            sys.stderr.write(f"[{args.tag}] q={q} missing output\n{res.stdout[-400:]}\n"); continue
        row = {**meta, **scan, **{f"nd_{k}": v for k, v in ndist.items()}}
        dist_rows.append(row)
        if keys is None: keys = list(row.keys())
        sys.stderr.write(
            f"[{args.tag}] q={q} r1={scan.get('r1')} real={scan.get('real')} "
            f"comp={scan.get('compressed')} mean={ndist.get('mean')} "
            f"var/mean={ndist.get('var_over_mean')} covsum={ndist.get('covsum')}\n")

    with open(dist_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys); w.writeheader()
        for r in dist_rows: w.writerow(r)
    with open(pern_path, "w", newline="") as f:
        pk = ["tag", "q", "n", "runs", "succ", "p_suc_cond"]
        w = csv.DictWriter(f, fieldnames=pk); w.writeheader()
        for r in pern_rows: w.writerow(r)
    sys.stderr.write(f"[{args.tag}] DONE -> {dist_path} , {pern_path}\n")

if __name__ == "__main__":
    main()
