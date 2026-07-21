#!/usr/bin/env python3
"""Compute bit-security under each success-probability model (incl. the added thinned model).
bit-security(model) = work - log2(p_suc_model),  work = best['cost'] + builtin log_p_suc.
Run: PYTHONPATH=<np_shim> python3 run_bitsec.py
"""
import sys, os, io, contextlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from estimator import primal_may

# FHE-style parameter sets (from estimator/logs/ filenames): [n, q, errtype, stddev, w, m]
PARAMS = [
    ("n=2^14 logq=426 w=256", [2**14, 2**426,  'gaussian', 3.19, 256, 2**14]),
    ("n=2^15 logq=699 w=128", [2**15, 2**699,  'gaussian', 3.19, 128, 2**15]),
    ("n=2^15 logq=768 w=192", [2**15, 2**768,  'gaussian', 3.19, 192, 2**15]),
    ("n=2^16 logq=1450 w=64", [2**16, 2**1450, 'gaussian', 3.19,  64, 2**16]),
]
MODELS = [("builtin",   "log_p_suc"),
          ("original",  "log_p_suc_original_model"),
          ("many",      "log_p_suc_many_witness_model"),
          ("posterior", "log_p_suc_posterior_tilted_model"),
          ("thinned",   "log_p_suc_thinned_model")]

only = sys.argv[1:] if len(sys.argv) > 1 else None
for name, p in PARAMS:
    if only and not any(o in name for o in only):
        continue
    with contextlib.redirect_stdout(io.StringIO()):
        best = primal_may(p, t=2)
    g = best.get('guess_details', {})
    builtin = g.get('log_p_suc')
    cost = best.get('cost')
    if builtin is None or cost is None:
        print(f"{name}: no t=2 solution (cost={cost}, log_p_suc={builtin})"); continue
    work = cost + builtin
    print(f"\n### {name}")
    print(f"  work (log2 total cost) = {work:.1f} bits ;  model_E_ntop={g.get('model_E_ntop')}, beta={g.get('thinned_beta')}")
    print(f"  {'model':10s} {'log2 p_suc':>12s} {'bit-security':>13s}")
    base = None
    for mname, key in MODELS:
        lps = g.get(key)
        if lps is None:
            print(f"  {mname:10s} {'None':>12s} {'-':>13s}"); continue
        bitsec = work - lps
        if mname == "builtin": base = bitsec
        delta = "" if base is None else f"  (Δ vs builtin {bitsec-base:+.1f})"
        print(f"  {mname:10s} {lps:12.2f} {bitsec:13.1f}{delta}")
