#!/usr/bin/env python3
"""Bit-security with the THREE-correction p_ncf^(1), WITHOUT touching estimator.py.

Validated model (experiments/goal/, 99 pts, q in [10,50]):
    p_suc = 1 - exp(-p_ncf * E[N_surv])
The estimator's bottom factor is p_ncf = p_adm * p_hash (= E[A]*E[H]); GOAL showed the
true per-class value is ~2x larger via three multiplicative effects:
    (1) correlation  E[AH]/(E[A]E[H])        ~ x1.54   (adm & hash are both fns of same d=[Ms]~e)
    (2) top-conditioning  E[AH|top]/E[AH]    ~ x1.28   (survivors are the small-e tail)
    (3) symmetric union  1-(1-AH)^2 / AH     ~ x1.10   ((s1,s2) and (-s2,-s1): 2nd hash shot)
    => p_ncf: 0.43 -> 0.59 -> 0.74 -> 0.82  (matches measured \hat p_ncf to mean|d|=0.013)

This script reuses estimator.primal_may (UNMODIFIED) and only post-processes the exposed
`model_E_ntop` and `work`, recomputing p_suc for several p_ncf values. It also reports the
ladder so the correction's size is explicit. bit-security = work - log2(p_suc).
"""
import sys, os, io, contextlib
from math import exp, log2
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from estimator import primal_may

# Three measured correction factors (geo-mean over 9 configs x 11 q, n_top>=100).
G_CORR = 1.54           # (1) correlation  E[AH] / E[A]E[H]
G_TOP  = 1.28           # (2) top-conditioning  E[AH|top] / E[AH]
# (3) symmetric union is applied as p -> 1-(1-p)^2 (not a fixed factor; depends on p).

def corrected_p_ncf(p_prod):
    """Apply the three corrections to the model's bottom product p_adm*p_hash."""
    ah      = min(1.0, p_prod * G_CORR)        # (1)
    ah_top  = min(1.0, ah * G_TOP)             # (2)
    return 1.0 - (1.0 - ah_top) ** 2           # (3) two-direction union

def p_suc_thinned(p_ncf, e_ntop):
    x = p_ncf * e_ntop
    return 1.0 if x > 700 else 1.0 - exp(-x)   # avoid overflow; saturates for large x

# FHE-style parameter sets (same as run_bitsec.py): [n, q, errtype, stddev, w, m]
PARAMS = [
    ("n=2^14 logq=426 w=256", [2**14, 2**426,  'gaussian', 3.19, 256, 2**14]),
    ("n=2^15 logq=699 w=128", [2**15, 2**699,  'gaussian', 3.19, 128, 2**15]),
    ("n=2^15 logq=768 w=192", [2**15, 2**768,  'gaussian', 3.19, 192, 2**15]),
    ("n=2^16 logq=1450 w=64", [2**16, 2**1450, 'gaussian', 3.19,  64, 2**16]),
]

# p_ncf scenarios to compare (uncorrected vs each correction stage vs full).
SCEN = [("uncorr  E[A]E[H]=0.43", 0.43),
        ("+corr   E[AH] =0.59",   0.59),
        ("+top    E[AH|t]=0.74",  0.74),
        ("+union  full  =0.82",   0.82),
        ("ceiling p_ncf =1.00",   1.00)]

print("Ladder (small-param regime, the validated derivation):")
print(f"  p_adm*p_hash=0.43 -> corr {corrected_p_ncf.__name__}:")
for base in (0.213, 0.354, 0.441, 0.546, 0.610):
    print(f"    p_prod={base:.3f} -> corrected p_ncf={corrected_p_ncf(base):.3f}")
print()

for name, p in PARAMS:
    with contextlib.redirect_stdout(io.StringIO()):
        best = primal_may(p, t=2)
    g = best.get('guess_details', {})
    builtin = g.get('log_p_suc'); cost = best.get('cost'); e_ntop = g.get('model_E_ntop')
    if builtin is None or cost is None or e_ntop is None:
        print(f"\n### {name}: no t=2 solution"); continue
    work = cost + builtin
    print(f"### {name}")
    print(f"  work = {work:.1f} bits ;  model E[N_surv] = {e_ntop:.2e}")
    print(f"  {'p_ncf scenario':24s} {'log2 p_suc':>11s} {'bit-security':>13s}")
    base_bs = None
    for sname, pncf in SCEN:
        ps = p_suc_thinned(pncf, e_ntop)
        lps = log2(ps) if ps > 0 else None
        if lps is None:
            print(f"  {sname:24s} {'-inf':>11s} {'inf':>13s}"); continue
        bs = work - lps
        if base_bs is None: base_bs = bs
        d = f"  (Δ {bs-base_bs:+.2f})" if base_bs is not None else ""
        print(f"  {sname:24s} {lps:11.3f} {bs:13.1f}{d}")
    print()
