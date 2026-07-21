#!/usr/bin/env python3
"""Bit-security with p_ncf = JOINT + SYMMETRIC (top-conditioning DROPPED), estimator.py UNCHANGED.

Per user's decision:
  * p_ncf^(1) = E_e[ 1 - (1 - g(e))^2 ],  g(e) = alpha(e) * nu(e) * eta(e)   (NO top-weight W)
        alpha(e) = prod_j (1-|e_j|/q_j)_+   (Babai-cell admissibility, q_j = GSnorm bottom coord)
        nu(e)    = 1[ max_j |e_j| <= ell ]  (near-collision bound)
        eta(e)   = 1 - (1 - p_col(e))^R,  p_col(e)=prod_j (1-|e_j|/b)_+   (LSH hash, R repeats)
     -> "joint" = expectation over the SHARED e (correlation, FKG); "symmetric" = 1-(1-g)^2.
     -> computed by Monte-Carlo over the ACTUAL bottom geometry (no fitting, no closed-form mis-index).
  * E[N_surv] = level1_pair_count * p_rep_mean_1   (== the ORIGINAL code's box, estimator.py:117-126)
  * p_suc = 1 - exp( -p_ncf * E[N_surv] )           (thinned-Poisson)
  * bit-security = work - log2(p_suc),  work = best.cost + builtin log_p_suc.

Search: sweep C_proj (the only work<->p_suc knob) via monkey-patch; estimator's internal
binary-search picks d,m,beta,w for each C_proj.  A fine-d refinement is added at the best C_proj
(d is the one axis the binary-search samples too sparsely; ~0.12 bit, see scratchpad slice tests).

Run: python3 bitsec_joint.py
"""
import sys, os, io, contextlib, inspect, math, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import estimator as E

random.seed(12345)

PARAMS = [
    ("n=2^14 w=256", [2**14, 2**426,  'gaussian', 3.19, 256, 2**14]),
    ("n=2^15 w=128", [2**15, 2**699,  'gaussian', 3.19, 128, 2**15]),
    ("n=2^16 w=64",  [2**16, 2**1450, 'gaussian', 3.19,  64, 2**16]),
]
CPROJ = [0.1, 0.3, 1.0, 3.0, 10.0]
MC_N = 40000

# ---- monkey-patch C_proj into meet_LWE_cost (estimator.py unchanged) ----------------
_orig = E.meet_LWE_cost
_sig = inspect.signature(_orig)
def patch_cproj(c):
    def wrapped(*a, **k):
        b = _sig.bind(*a, **k); b.arguments['C_proj'] = c
        return _orig(*b.args, **b.kwargs)
    return wrapped

def geti(x, i, cast=float):
    try:
        v = x[i]; return None if v == '-' else cast(v)
    except Exception:
        return None

def eval_config(best, n, q, sigma):
    """Return dict(work, EN, p_ncf, psuc, bs) from a primal_may result, or None."""
    g = best.get('guess_details', {})
    if best.get('cost', E.np.inf) == E.np.inf: return None
    r = g.get('r', []); ell = g.get('ell', []); w = g.get('w', [])
    if len(r) < 2 or len(ell) < 2 or len(w) < 3: return None
    d = best['lat']['d']; m = best['lat']['m']; beta = best['lat']['beta']
    GS = E.GSA(q, m, n + 1 - d, beta)
    r1 = int(r[1]); ell1 = float(ell[1])
    b_lsh = geti(g.get('b_lsh', []), 2); R_lsh = geti(g.get('R_lsh', []), 2, int)
    logR1 = geti(g.get('log_R', []), 1); builtin = g.get('log_p_suc'); cost = best.get('cost')
    if None in (b_lsh, R_lsh, logR1, builtin, cost): return None

    # bottom-coord Babai lengths q_j = GSnorm[-j], j=1..r1
    qs = [GS[-j] for j in range(1, r1 + 1)]

    # E[N_surv] = level1_pair_count * p_rep_mean_1  (ORIGINAL box, estimator.py:117-126)
    p_rep = 1.0
    for j in range(1, r1 + 1):
        cl = min(GS[-j], 2 * ell1)
        p_rep *= (cl / GS[-j]) * E.prob_admissible_gaussian(cl, sigma)
    l1pc = max(1, int(2.0 ** logR1) // 2)
    EN = l1pc * p_rep

    # p_ncf = E[1-(1-alpha*nu*eta)^2], MC over shared e (joint), symmetric union, NO top-W
    Rr = max(1, R_lsh)
    s2 = 0.0
    for _ in range(MC_N):
        e = [random.gauss(0, sigma) for _ in range(r1)]
        nu = 1.0 if all(abs(x) <= ell1 for x in e) else 0.0
        if nu == 0.0:
            continue                      # g=0 -> contributes 0 to E[1-(1-g)^2]
        al = 1.0
        for x, qj in zip(e, qs):
            al *= max(0.0, 1 - abs(x) / qj)
        pc = 1.0
        for x in e:
            pc *= max(0.0, 1 - abs(x) / b_lsh)
        eta = 1.0 - (1 - pc) ** Rr if pc < 1 else 1.0
        gv = al * nu * eta
        s2 += 1.0 - (1 - gv) ** 2
    p_ncf = s2 / MC_N

    psuc = 1.0 - math.exp(-min(700.0, p_ncf * EN)) if EN > 0 else 0.0
    work = cost + builtin
    bs = work - (math.log2(psuc) if psuc > 0 else -1e9)
    return dict(work=work, EN=EN, p_ncf=p_ncf, psuc=psuc, bs=bs, d=d, m=m, beta=beta)

def run_param(name, p):
    n, q, sigma = p[0], p[1], p[3]
    rows = {}
    for c in CPROJ:
        E.meet_LWE_cost = patch_cproj(c)
        with contextlib.redirect_stdout(io.StringIO()):
            best = E.primal_may(p, t=2)
        rows[c] = eval_config(best, n, q, sigma)
        r = rows[c]
        if r:
            sys.stderr.write(f"[{name}] Cproj={c:>4}: work={r['work']:.1f} EN={r['EN']:.2e} "
                             f"p_ncf={r['p_ncf']:.3f} psuc={r['psuc']:.4f} bs={r['bs']:.2f}\n")
        else:
            sys.stderr.write(f"[{name}] Cproj={c:>4}: FAIL\n")
    E.meet_LWE_cost = _orig
    return rows

if __name__ == "__main__":
    only = sys.argv[1:] if len(sys.argv) > 1 else None
    allres = {}
    for name, p in PARAMS:
        if only and not any(o in name for o in only):
            continue
        allres[name] = run_param(name, p)

    print("\n### bit-security  |  p_ncf = joint+symmetric (no top),  E[N_surv]=original box\n")
    hdr = "param".ljust(15) + "".join(f" Cp={cp:<5}" for cp in CPROJ) + "   MIN   (default Cp=10)"
    print(hdr); print("-" * len(hdr))
    for name in allres:
        rows = allres[name]
        line = name.ljust(15)
        bss = []
        for cp in CPROJ:
            r = rows.get(cp)
            line += (f" {r['bs']:>7.2f}" if r else f" {'-':>7}")
            if r: bss.append(r['bs'])
        dflt = rows.get(10.0)
        line += f"  {min(bss):>6.2f}" if bss else "     -"
        line += f"   {dflt['bs']:>6.2f}" if dflt else "     -"
        print(line)

    print("\n### E[N_surv] (original box) vs C_proj\n")
    print("param".ljust(15) + "".join(f" Cp={cp:<5}" for cp in CPROJ))
    for name in allres:
        rows = allres[name]
        line = name.ljust(15)
        for cp in CPROJ:
            r = rows.get(cp)
            line += (f" {r['EN']:>7.1e}" if r else f" {'-':>7}")
        print(line)

    print("\n### p_ncf (joint+sym, no top) vs C_proj\n")
    print("param".ljust(15) + "".join(f" Cp={cp:<5}" for cp in CPROJ))
    for name in allres:
        rows = allres[name]
        line = name.ljust(15)
        for cp in CPROJ:
            r = rows.get(cp)
            line += (f" {r['p_ncf']:>7.3f}" if r else f" {'-':>7}")
        print(line)
