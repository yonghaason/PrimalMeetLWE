#!/usr/bin/env python3
"""Combined cost-min measurement: sweep C_proj with the CORRECTED (box) E[N_surv], allow p_suc<1.
estimator.py UNCHANGED (monkey-patch C_proj + read outputs).

For each C_proj: run primal_may, then
  E[N_surv]_corr = (R1/2) * (S/fullS) * (1 - sigma*sqrt(2/pi)/(2*ell))^r1   (box upper bound, no fitting)
  p_suc         = 1 - exp(-p_ncf * E[N_surv]_corr),   p_ncf = 0.8
  bit-security  = work - log2(p_suc),   work = cost + builtin log_p_suc.
Lower C_proj -> fewer survivors -> E[N_surv]->O(1) -> p_suc<1 (penalty) but smaller lists (cheaper work).
Run: PYTHONPATH=<np_shim> python3 bitsec_cproj_corrected.py
"""
import sys, os, io, contextlib, inspect, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import estimator as E

PARAMS = [
    ("n=2^14 w=256", [2**14, 2**426,  'gaussian', 3.19, 256, 2**14]),
    ("n=2^15 w=128", [2**15, 2**699,  'gaussian', 3.19, 128, 2**15]),
    ("n=2^16 w=64",  [2**16, 2**1450, 'gaussian', 3.19,  64, 2**16]),
]
CPROJ = [0.1, 0.3, 1.0, 3.0, 10.0]
P_NCF = 0.8

_orig = E.meet_LWE_cost
_sig = inspect.signature(_orig)
def patch(c):
    def w(*a, **k):
        b = _sig.bind(*a, **k); b.arguments['C_proj'] = c
        return _orig(*b.args, **b.kwargs)
    return w

def geti(x, i):
    try:
        v = x[i]; return None if v == '-' else float(v)
    except Exception:
        return None

def corrected(best, sigma):
    g = best.get('guess_details', {})
    logS = geti(g.get('log_S', []), 1); logfull = geti(g.get('log_fullS', []), 1)
    logR = geti(g.get('log_R', []), 1);  ell = geti(g.get('ell', []), 1)
    r1 = geti(g.get('r', []), 1); builtin = g.get('log_p_suc'); cost = best.get('cost')
    if None in (logS, logfull, logR, ell, r1, builtin, cost): return None
    R1 = 2.0 ** logR
    q_surv = 2.0 ** (logS - logfull)
    rho = max(0.0, 1.0 - sigma * math.sqrt(2/math.pi) / (2.0 * ell)) ** int(r1)
    EN = (R1 / 2.0) * q_surv * rho
    psuc = 1.0 - math.exp(-min(700, P_NCF * EN)) if EN > 0 else 0.0
    work = cost + builtin
    bs = work - (math.log2(psuc) if psuc > 0 else -1e9)
    return dict(EN=EN, psuc=psuc, work=work, bs=bs)

res = {}
for c in CPROJ:
    E.meet_LWE_cost = patch(c)
    for name, p in PARAMS:
        with contextlib.redirect_stdout(io.StringIO()):
            best = E.primal_may(p, t=2)
        r = corrected(best, p[3]); res[(c, name)] = r
        if r:
            sys.stderr.write(f"[Cproj={c:>4}] {name}: E[Nsurv]={r['EN']:.2e} psuc={r['psuc']:.4f} "
                             f"work={r['work']:.1f} bs={r['bs']:.1f}\n")
        else:
            sys.stderr.write(f"[Cproj={c}] {name}: FAIL\n")
E.meet_LWE_cost = _orig

print("\n### bit-security (corrected E[N_surv], p_suc<1 allowed) vs C_proj\n")
hdr = "param".ljust(16) + "".join(f"Cp={cp:>7}" for cp in CPROJ) + "     min  default"
print(hdr); print("-" * len(hdr))
for name, _ in PARAMS:
    vals = [res.get((c, name)) for c in CPROJ]
    row = name.ljust(16) + "".join((f"{v['bs']:>10.1f}" if v else f"{'-':>10}") for v in vals)
    bss = [v['bs'] for v in vals if v]
    dflt = res.get((10.0, name))
    if bss and dflt:
        row += f"   {min(bss):>6.1f}   {dflt['bs']:>6.1f}"
    print(row)

print("\n### E[N_surv]_corrected vs C_proj (reaches O(1)? -> p_suc<1)\n")
print("param".ljust(16) + "".join(f"Cp={cp:>7}" for cp in CPROJ))
for name, _ in PARAMS:
    row = name.ljust(16)
    for c in CPROJ:
        v = res.get((c, name)); row += (f"{v['EN']:>10.1e}" if v else f"{'-':>10}")
    print(row)
