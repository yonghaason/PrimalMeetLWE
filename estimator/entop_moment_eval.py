#!/usr/bin/env python3
"""Non-fitting E[N_surv] correction using the estimator's OWN box-filtered list sizes.
estimator.py UNCHANGED (this only reads primal_may output).

Key rigorous facts (no fitted constants):
  * single-element top-survival prob  q_surv = S / fullS = 2^(log_S - log_fullS)
    -- this is the estimator's box-filtered surviving-list fraction (includes the box constraint that
       the mean-plug q2 = many_witness OMITS; that omission is the ~10^11 over-count source).
  * partner conditional (poisson 2a, EXACT):  rho = Pr[box(s2)|box(s1)] = (1 - E|e|/(2*ell))^r1,
    E|e| = sigma*sqrt(2/pi) for a Gaussian residual coord. This replaces the model's independence
    assumption rho = q_surv (which under-counts, partially cancelling the box omission).
  * E[N_surv] = (R1/2) * q_surv * rho.

Compares model_E_ntop vs this corrected value, and the resulting p_suc (p_ncf ~ 0.8).
Run: PYTHONPATH=<np_shim> python3 entop_moment_eval.py
"""
import sys, os, io, contextlib, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from estimator import primal_may

PARAMS = [
    ("n=2^14 logq=426 w=256", [2**14, 2**426,  'gaussian', 3.19, 256, 2**14]),
    ("n=2^15 logq=699 w=128", [2**15, 2**699,  'gaussian', 3.19, 128, 2**15]),
    ("n=2^16 logq=1450 w=64", [2**16, 2**1450, 'gaussian', 3.19,  64, 2**16]),
]
P_NCF = 0.8   # per-class bottom recovery (validated ~0.82); only used to turn E[N_surv] into p_suc

def geti(x, i, default=None):
    try:
        v = x[i]
        return None if v == '-' else float(v)
    except Exception:
        return default

print(f"{'param':26} {'model_Ntop':>11} {'q_surv=S/fullS':>15} {'rho_box':>9} {'E[Nsurv]_corr':>13} "
      f"{'p_suc_model':>11} {'p_suc_corr':>10}")
print("-" * 108)
for name, p in PARAMS:
    sigma = p[3]
    with contextlib.redirect_stdout(io.StringIO()):
        best = primal_may(p, t=2)
    g = best.get('guess_details', {})
    logS = geti(g.get('log_S', []), 1); logfull = geti(g.get('log_fullS', []), 1)
    logR = geti(g.get('log_R', []), 1);  ell = geti(g.get('ell', []), 1)
    r1 = geti(g.get('r', []), 1); mN = g.get('model_E_ntop')
    if None in (logS, logfull, logR, ell, r1):
        print(f"{name:26} incomplete geometry: logS={logS} logfull={logfull} logR={logR} ell={ell} r1={r1}")
        continue
    r1 = int(r1)
    R1 = 2.0 ** logR
    q_surv = 2.0 ** (logS - logfull)                 # box-filtered single survival (estimator's own)
    E_abs = sigma * math.sqrt(2.0 / math.pi)         # E|e_j| for Gaussian coord
    rho = max(0.0, 1.0 - E_abs / (2.0 * ell)) ** r1  # exact box conditional (poisson 2a)
    E_corr = (R1 / 2.0) * q_surv * rho
    psuc_model = 1.0 - math.exp(-min(700, P_NCF * mN))
    psuc_corr = 1.0 - math.exp(-min(700, P_NCF * E_corr)) if E_corr > 0 else 0.0
    print(f"{name:26} {mN:>11.2e} {q_surv:>15.2e} {rho:>9.2e} {E_corr:>13.2e} "
          f"{psuc_model:>11.3f} {psuc_corr:>10.3f}")
