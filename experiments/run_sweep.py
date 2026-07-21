#!/usr/bin/env python3
"""Driver: run meet_lwe_matrix q-scans across (m,d,h,w1,w2) configs.

Parses the ScanSummary line and writes one CSV row per (config,q).
Usage:
  python3 run_sweep.py --tag baseline --m 30 --d 30 --h 10 --w1 6 --w2 3 \
      --repeat 200 --threads 16 --qs 10,12,14,16,18,20,22,25,28,32,36,42,50
"""
import argparse, subprocess, re, os, sys, csv

BIN = os.path.join(os.path.dirname(__file__), "..", "build", "meet_lwe_matrix")
RESULTS = os.path.join(os.path.dirname(__file__), "results")

SCAN_KEYS = [
    "q", "r1", "original", "compressed", "many", "real",
    "top_target_class_mean", "top_target_class_posfrac", "top_target_class_poisson",
    "success_given_top_pos", "success_given_top_zero",
    "tracked_top_child_mean", "tracked_top_child_posfrac",
    "tracked_top_child_survivor_frac", "tracked_top_child_survivor_zero_pair_frac",
    "tracked_top_child_model_mean", "tracked_top_child_model_posfrac",
]

def parse_scan(text):
    line = None
    for ln in text.splitlines():
        if ln.startswith("ScanSummary"):
            line = ln
            break
    if line is None:
        return None
    out = {}
    for tok in line.split()[1:]:
        if "=" in tok:
            k, v = tok.split("=", 1)
            out[k] = v
    return out

# also capture calibrated p_rep1, p_hash1/2, p_adm1/2, R1, R2 from the table
def parse_calib(text):
    out = {}
    lines = text.splitlines()
    for i, ln in enumerate(lines):
        if ln.startswith("lv 0:"):
            # lv 0: w, r, ell, b, R_lsh, p_hash, p_adm, -, R, -
            parts = [p.strip().rstrip(",") for p in ln[5:].split(",")]
            try:
                out["R1_lsh"] = parts[4]
                out["p_hash1"] = parts[5]
                out["p_adm1"] = parts[6]
                out["R1"] = parts[8]
            except IndexError:
                pass
        if ln.startswith("lv 1:"):
            parts = [p.strip().rstrip(",") for p in ln[5:].split(",")]
            try:
                out["r1_tab"] = parts[1]
                out["R2_lsh"] = parts[4]
                out["p_hash2"] = parts[5]
                out["p_adm2"] = parts[6]
                out["p_sp1"] = parts[7]
                out["R2"] = parts[8]
                out["p_rep1"] = None  # not in table; derived below
            except IndexError:
                pass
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
    ap.add_argument("--repeat", type=int, default=200)
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--seed", type=int, default=12345)
    ap.add_argument("--qs", default="10,12,14,16,18,20,22,25,28,32,36,42,50")
    args = ap.parse_args()

    qs = [float(x) if "." in x else int(x) for x in args.qs.split(",")]
    os.makedirs(RESULTS, exist_ok=True)
    out_path = os.path.join(RESULTS, f"sweep_{args.tag}.csv")

    fieldnames = ["tag", "m", "d", "h", "w1", "w2", "C", "repeat",
                  "R1", "R2", "R1_lsh", "R2_lsh",
                  "p_hash1", "p_adm1", "p_hash2", "p_adm2", "p_sp1"] + SCAN_KEYS
    with open(out_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for q in qs:
            cmd = [BIN, "-m", str(args.m), "-d", str(args.d), "-h", str(args.h),
                   "-q", str(q), "-t", "2", "-C", str(args.C),
                   "--w1", str(args.w1), "--w2", str(args.w2),
                   "--seed", str(args.seed),
                   "--repeat", str(args.repeat),
                   "--repeat-threads", str(args.threads)]
            try:
                res = subprocess.run(cmd, capture_output=True, text=True, timeout=3600)
            except subprocess.TimeoutExpired:
                sys.stderr.write(f"[{args.tag}] q={q} TIMEOUT\n")
                continue
            scan = parse_scan(res.stdout)
            calib = parse_calib(res.stdout)
            if scan is None:
                sys.stderr.write(f"[{args.tag}] q={q} no ScanSummary\n{res.stdout[-500:]}\n")
                continue
            row = {"tag": args.tag, "m": args.m, "d": args.d, "h": args.h,
                   "w1": args.w1, "w2": args.w2, "C": args.C, "repeat": args.repeat}
            row.update({k: calib.get(k, "") for k in
                        ["R1", "R2", "R1_lsh", "R2_lsh", "p_hash1", "p_adm1",
                         "p_hash2", "p_adm2", "p_sp1"]})
            row.update({k: scan.get(k, "") for k in SCAN_KEYS})
            writer.writerow(row)
            f.flush()
            sys.stderr.write(
                f"[{args.tag}] q={q} r1={scan.get('r1')} "
                f"comp={scan.get('compressed')} many={scan.get('many')} "
                f"real={scan.get('real')} Ntop={scan.get('top_target_class_mean')}\n")
    sys.stderr.write(f"[{args.tag}] DONE -> {out_path}\n")

if __name__ == "__main__":
    main()
