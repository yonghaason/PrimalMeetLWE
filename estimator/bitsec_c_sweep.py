#!/usr/bin/env python3
"""Sweep the LSH-repeat constant c (= C_lsh) WITHOUT modifying estimator.py.

Method: monkey-patch estimator.meet_LWE_cost so every call uses C_lsh = c (all calls,
including the recursive one, are intercepted -> internally consistent). The jensen hash
table p_jensen_hardcode_* is left at its shipped c=10 values; this is stated as a limitation.
Because c sets R_lsh = ceil(c / p_lsh) (estimator.py:522/543), varying c moves the number of
LSH repeats -> the LSH cost / work. At crypto scale the thinned p_suc is saturated (=1), so the
c-effect on bit-security is via cost, not success.

bit-security(thinned) = work - log2(p_suc_thinned), work = cost + builtin log_p_suc.
Run: PYTHONPATH=<np_shim> python3 bitsec_c_sweep.py
"""
import sys, os, io, contextlib, inspect
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import estimator as E

PARAMS = [
    ("n=2^14 logq=426 w=256", [2**14, 2**426,  'gaussian', 3.19, 256, 2**14]),
    ("n=2^15 logq=699 w=128", [2**15, 2**699,  'gaussian', 3.19, 128, 2**15]),
    ("n=2^16 logq=1450 w=64", [2**16, 2**1450, 'gaussian', 3.19,  64, 2**16]),
]
C_LIST = [2.0, 5.0, 10.0, 20.0, 40.0]

_orig_meet = E.meet_LWE_cost
_sig = inspect.signature(_orig_meet)

def patch_c(c):
    """Return a meet_LWE_cost wrapper that forces C_lsh=c on every (also recursive) call."""
    def wrapped(*args, **kwargs):
        b = _sig.bind(*args, **kwargs)
        b.arguments['C_lsh'] = c
        return _orig_meet(*b.args, **b.kwargs)
    return wrapped

def run_one(p):
    with contextlib.redirect_stdout(io.StringIO()):
        best = E.primal_may(p, t=2)
    g = best.get('guess_details', {})
    builtin = g.get('log_p_suc'); cost = best.get('cost'); ent = g.get('model_E_ntop')
    if builtin is None or cost is None:
        return None
    work = cost + builtin
    lps_thin = g.get('log_p_suc_thinned_model')
    bs_thin = work - lps_thin if lps_thin is not None else None
    # try to read a representative R_lsh from the guess
    rlsh = g.get('R_lsh')
    return dict(work=work, cost=cost, builtin=builtin, Entop=ent,
                bs_thin=bs_thin, lps_thin=lps_thin, rlsh=rlsh)

results = {}
for c in C_LIST:
    E.meet_LWE_cost = patch_c(c)          # inject c (undo after)
    for name, p in PARAMS:
        r = run_one(p)
        results[(c, name)] = r
        rl = r.get('rlsh') if r else None
        sys.stderr.write(f"[c={c:>4}] {name}: work={r['work']:.1f} bs_thin={r['bs_thin']:.1f} "
                         f"E[Ntop]={r['Entop']:.2e} R_lsh={rl}\n" if r else f"[c={c}] {name}: FAIL\n")
E.meet_LWE_cost = _orig_meet              # restore

# ---- table: bit-security (thinned) vs c ----
print("\n### bit-security (thinned model) vs c = C_lsh   [jensen table held at c=10]\n")
hdr = "param".ljust(26) + "".join(f"c={int(c):>7}" for c in C_LIST)
print(hdr); print("-"*len(hdr))
for name, _ in PARAMS:
    row = name.ljust(26)
    for c in C_LIST:
        r = results.get((c, name))
        row += (f"{r['bs_thin']:>8.1f}" if r and r['bs_thin'] is not None else f"{'-':>8}")
    print(row)

print("\n### raw work (= single-run cost) vs c\n")
print(hdr); print("-"*len(hdr))
for name, _ in PARAMS:
    row = name.ljust(26)
    for c in C_LIST:
        r = results.get((c, name))
        row += (f"{r['work']:>8.1f}" if r else f"{'-':>8}")
    print(row)
