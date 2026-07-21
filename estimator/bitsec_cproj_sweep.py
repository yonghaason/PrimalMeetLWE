#!/usr/bin/env python3
"""Sweep C_proj (the 'how many representations survive' constant) WITHOUT editing estimator.py.

set_proj_dim (estimator.py:492) keeps projecting until expected survivors drop to ~2*C_proj.
So C_proj is the real knob for E[N_surv] (survivor count), NOT C_lsh/b_lsh (that is hash success).
Currently C_proj=10 -> ~20 survivors -> p_suc~1 (over-provisioned). This sweep lowers C_proj to
project more aggressively (smaller lists / cheaper per-run) accepting p_suc<1, to see if the
cost-optimal point (min: work - log2 p_suc) is below the default.

Method: monkey-patch estimator.meet_LWE_cost to force C_proj=c on every (also recursive) call.
Reports work, model E[N_top], log2(p_suc_thinned), and bit-security(thinned)=work-log2(p_suc).
Run: PYTHONPATH=<np_shim> python3 bitsec_cproj_sweep.py
"""
import sys, os, io, contextlib, inspect
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import estimator as E

PARAMS = [
    ("n=2^14 logq=426 w=256", [2**14, 2**426,  'gaussian', 3.19, 256, 2**14]),
    ("n=2^15 logq=699 w=128", [2**15, 2**699,  'gaussian', 3.19, 128, 2**15]),
    ("n=2^16 logq=1450 w=64", [2**16, 2**1450, 'gaussian', 3.19,  64, 2**16]),
]
CPROJ_LIST = [0.3, 0.5, 1.0, 2.0, 5.0, 10.0]

_orig = E.meet_LWE_cost
_sig = inspect.signature(_orig)
def patch(cproj):
    def wrapped(*args, **kwargs):
        b = _sig.bind(*args, **kwargs); b.arguments['C_proj'] = cproj
        return _orig(*b.args, **b.kwargs)
    return wrapped

def run_one(p):
    with contextlib.redirect_stdout(io.StringIO()):
        best = E.primal_may(p, t=2)
    g = best.get('guess_details', {})
    builtin = g.get('log_p_suc'); cost = best.get('cost')
    if builtin is None or cost is None: return None
    work = cost + builtin
    lps = g.get('log_p_suc_thinned_model')      # log2 p_suc (thinned), None if p_suc<=0
    ent = g.get('model_E_ntop')
    bs = work - lps if lps is not None else None
    return dict(work=work, ent=ent, lps=lps, bs=bs)

results = {}
for c in CPROJ_LIST:
    E.meet_LWE_cost = patch(c)
    for name, p in PARAMS:
        r = run_one(p); results[(c, name)] = r
        if r:
            sys.stderr.write(f"[Cproj={c:>4}] {name}: work={r['work']:.1f} "
                f"E[Ntop]={r['ent']:.2e} log2psuc={r['lps']} bs={r['bs']:.1f}\n")
        else:
            sys.stderr.write(f"[Cproj={c:>4}] {name}: FAIL\n")
E.meet_LWE_cost = _orig

def tbl(key, fmt):
    hdr = "param".ljust(26) + "".join(f"Cp={cp:>6}" for cp in CPROJ_LIST)
    print(hdr); print("-"*len(hdr))
    for name, _ in PARAMS:
        row = name.ljust(26)
        for c in CPROJ_LIST:
            r = results.get((c, name))
            row += (fmt(r[key]) if r and r.get(key) is not None else f"{'-':>9}")
        print(row)

print("\n### bit-security(thinned) vs C_proj\n"); tbl('bs', lambda v: f"{v:>9.1f}")
print("\n### model E[N_top] vs C_proj\n");        tbl('ent', lambda v: f"{v:>9.1e}")
print("\n### raw work vs C_proj\n");               tbl('work', lambda v: f"{v:>9.1f}")
