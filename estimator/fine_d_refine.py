#!/usr/bin/env python3
"""Fine-d refinement at each param's argmin C_proj, using the corrected bit-security
(joint+symmetric p_ncf, original-box E[N_surv]).  estimator.py UNCHANGED.

The estimator's binary-search samples d too coarsely (15 of ~16k) and loses ~0.12 bit on d
(scratchpad d-scan).  Here we scan d finely (step 4) around the binary-search optimum, running
the estimator's inner m/beta binary-search per d, and recompute corrected bit-security.
Run: python3 fine_d_refine.py
"""
import sys, os, io, contextlib, inspect, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import estimator as E
from bitsec_joint import eval_config, patch_cproj  # reuse corrected evaluator + C_proj patch

# param -> argmin C_proj from the full sweep
JOBS = [
    ("n=2^14 w=256", [2**14, 2**426,  'gaussian', 3.19, 256, 2**14], 10.0),
    ("n=2^15 w=128", [2**15, 2**699,  'gaussian', 3.19, 128, 2**15], 1.0),
    ("n=2^16 w=64",  [2**16, 2**1450, 'gaussian', 3.19,  64, 2**16], 3.0),
]
_orig = E.meet_LWE_cost

for name, p, cproj in JOBS:
    n, q, sigma = p[0], p[1], p[3]; w, m_ = p[4], p[5]
    E.meet_LWE_cost = patch_cproj(cproj)
    # 1) binary-search optimum -> center d
    with contextlib.redirect_stdout(io.StringIO()):
        best0 = E.primal_may(p, t=2)
    d0 = best0['lat']['d']
    r0 = eval_config(best0, n, q, sigma)
    base_bs = r0['bs'] if r0 else float('inf')
    # 2) fine scan around d0
    best_bs = base_bs; best_d = d0
    for d in range(max(1, d0 - 120), d0 + 121, 4):
        with contextlib.redirect_stdout(io.StringIO()):
            cd = E.cost_d(d, n, q, sigma, w, m_, t=2, param_specified={})
        if cd.get('cost', E.np.inf) == E.np.inf:
            continue
        cd['lat'] = cd.get('lat', {})
        r = eval_config(cd, n, q, sigma)
        if r and r['bs'] < best_bs:
            best_bs = r['bs']; best_d = d
    E.meet_LWE_cost = _orig
    sys.stderr.write(f"[{name}] Cproj={cproj}: binary-d={d0} bs={base_bs:.2f}  ->  "
                     f"fine-d={best_d} bs={best_bs:.2f}  (gain {base_bs-best_bs:+.2f})\n")
    print(f"{name:15s} Cproj={cproj:<4}  binary(d={d0}) {base_bs:6.2f}  ->  "
          f"fine(d={best_d}) {best_bs:6.2f}   [{base_bs-best_bs:+.2f}]")
