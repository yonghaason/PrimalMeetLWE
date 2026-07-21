#!/usr/bin/env python3
"""GOAL §7 Table 6 driver: run goal binary across q, capture ChildType line
(target vs unconditional random child X_top) + Real. Writes childtype_{tag}.csv."""
import argparse, subprocess, os, sys, csv
HERE = os.path.dirname(__file__)
BIN = os.path.join(HERE, "..", "..", "build", "meet_lwe_matrix_goal")
RES = os.path.join(HERE, "..", "results", "goal")

def kv(line):
    return {k: v for tok in line.split()[1:] if "=" in tok for k, v in [tok.split("=", 1)]}

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", required=True)
    ap.add_argument("--m", type=int, required=True); ap.add_argument("--d", type=int, required=True)
    ap.add_argument("--h", type=int, required=True); ap.add_argument("--w1", type=int, required=True)
    ap.add_argument("--w2", type=int, required=True); ap.add_argument("--C", type=int, default=2)
    ap.add_argument("--repeat", type=int, default=2000); ap.add_argument("--threads", type=int, default=20)
    ap.add_argument("--seed", type=int, default=2024)
    ap.add_argument("--qs", default="10,12,14,16,18,20,24,28,34,42,50")
    args = ap.parse_args()
    qs = [int(x) for x in args.qs.split(",")]
    os.makedirs(RES, exist_ok=True)
    out = os.path.join(RES, f"childtype_{args.tag}.csv")
    rows, keys = [], None
    for q in qs:
        cmd = [BIN, "-m", str(args.m), "-d", str(args.d), "-h", str(args.h),
               "-q", str(q), "-t", "2", "-C", str(args.C), "--w1", str(args.w1), "--w2", str(args.w2),
               "--seed", str(args.seed), "--repeat", str(args.repeat), "--repeat-threads", str(args.threads)]
        try:
            res = subprocess.run(cmd, capture_output=True, text=True, timeout=10800)
        except subprocess.TimeoutExpired:
            sys.stderr.write(f"[{args.tag}] q={q} TIMEOUT\n"); continue
        ct = scan = None
        for ln in res.stdout.splitlines():
            if ln.startswith("ChildType"): ct = kv(ln)
            elif ln.startswith("ScanSummary"): scan = kv(ln)
        if ct is None:
            sys.stderr.write(f"[{args.tag}] q={q} no ChildType\n"); continue
        row = {"tag": args.tag, "q": q, "real": (scan or {}).get("real"), **ct}
        rows.append(row); keys = keys or list(row.keys())
        sys.stderr.write(f"[{args.tag}] q={q} tgtX={ct.get('tgt_Xtop_mean')} randX={ct.get('rand_Xtop_mean')} "
                         f"modelX={ct.get('model_Xtop_mean')} tgtsurv={ct.get('tgt_survfrac')} randsurv={ct.get('rand_survfrac')}\n")
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys); w.writeheader()
        for r in rows: w.writerow(r)
    sys.stderr.write(f"[{args.tag}] DONE -> {out}\n")

if __name__ == "__main__":
    main()
