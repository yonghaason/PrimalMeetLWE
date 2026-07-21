#!/usr/bin/env python3
"""Run the INSTRUMENTED binary across q for a config and dump every ScanSummary
key=value pair to a CSV (generic parser)."""
import argparse, subprocess, os, sys, csv

BIN = os.path.join(os.path.dirname(__file__), "..", "build", "meet_lwe_matrix_instr")
RESULTS = os.path.join(os.path.dirname(__file__), "results")

def parse_scan(text):
    for ln in text.splitlines():
        if ln.startswith("ScanSummary"):
            out = {}
            for tok in ln.split()[1:]:
                if "=" in tok:
                    k, v = tok.split("=", 1)
                    out[k] = v
            return out
    return None

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", required=True)
    ap.add_argument("--m", type=int, required=True)
    ap.add_argument("--d", type=int, required=True)
    ap.add_argument("--h", type=int, required=True)
    ap.add_argument("--w1", type=int, required=True)
    ap.add_argument("--w2", type=int, required=True)
    ap.add_argument("--C", type=int, default=2)
    ap.add_argument("--repeat", type=int, default=300)
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--seed", type=int, default=2024)
    ap.add_argument("--qs", default="10,12,14,16,18,20,24,28,34,42,50")
    args = ap.parse_args()

    qs = [float(x) if "." in x else int(x) for x in args.qs.split(",")]
    os.makedirs(RESULTS, exist_ok=True)
    out_path = os.path.join(RESULTS, f"decomp_{args.tag}.csv")

    rows = []
    keys = None
    for q in qs:
        cmd = [BIN, "-m", str(args.m), "-d", str(args.d), "-h", str(args.h),
               "-q", str(q), "-t", "2", "-C", str(args.C),
               "--w1", str(args.w1), "--w2", str(args.w2),
               "--seed", str(args.seed),
               "--repeat", str(args.repeat), "--repeat-threads", str(args.threads)]
        try:
            res = subprocess.run(cmd, capture_output=True, text=True, timeout=5400)
        except subprocess.TimeoutExpired:
            sys.stderr.write(f"[{args.tag}] q={q} TIMEOUT\n"); continue
        scan = parse_scan(res.stdout)
        if scan is None:
            sys.stderr.write(f"[{args.tag}] q={q} no ScanSummary\n{res.stdout[-400:]}\n"); continue
        scan = {"tag": args.tag, "m": args.m, "d": args.d, "h": args.h,
                "w1": args.w1, "w2": args.w2, **scan}
        rows.append(scan)
        if keys is None:
            keys = list(scan.keys())
        sys.stderr.write(
            f"[{args.tag}] q={q} r1={scan.get('r1')} comp={scan.get('compressed')} "
            f"many={scan.get('many')} real={scan.get('real')} "
            f"modelNtop={scan.get('model_Ntop')} empNtop={scan.get('top_target_class_mean')} "
            f"q2m={scan.get('model_q2')} q2e={scan.get('emp_q2_single')} rho={scan.get('emp_rho')}\n")

    with open(out_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow(r)
    sys.stderr.write(f"[{args.tag}] DONE -> {out_path}\n")

if __name__ == "__main__":
    main()
