#!/usr/bin/env python3
"""GOAL Q7: closed-form candidate for P_joint = E[A(d)*H(d)] via 1D integrals (inclusion-exclusion).
NO empirical same-run values: takes only model parameters (sigma, ell0, per-coord LSH block b_i, R_lsh)
and the per-coordinate residual distribution (Gaussian on box coords, uniform on top-constrained coords).

  A(d) = prod_i 1[|d_i| <= ell0]          (admissibility / near-collision)
  C(d) = prod_i (1 - |d_i|/b_i)_+         (Lemma 5 single-hash collision; non-LSH coords -> factor 1)
  H(d) = 1 - (1-C(d))^R
  P_joint = E[A H] = sum_{k=1}^R (-1)^{k+1} C(R,k) prod_i I_{i,k},
            I_{i,k} = E_{d_i}[ 1[|d_i|<=ell0] * c_i(d_i)^k ].
Effective:  p_ncf_eff = 1 - (1 - G_top * P_joint)^2   (G_top ~ 1.28 top-conditioning; union = 1-(1-.)^2).
"""
import math

def _quad(f, lo, hi, n=400):
    h = (hi - lo) / n; s = 0.5 * (f(lo) + f(hi))
    for i in range(1, n): s += f(lo + i * h)
    return s * h

def _phi(x, sig): return math.exp(-x * x / (2 * sig * sig)) / (sig * math.sqrt(2 * math.pi))

def I_ik_gauss(k, sig, ell0, b, is_lsh):
    """E_{d~N(0,sig)}[ 1[|d|<=ell0] * ((1-|d|/b)_+)^k ]  (k>=1; non-LSH coord -> c=1)."""
    if not is_lsh:
        return _quad(lambda x: _phi(x, sig), -ell0, ell0)
    hi = min(ell0, b)
    return _quad(lambda x: _phi(x, sig) * (max(0.0, 1 - abs(x) / b) ** k), -hi, hi)

def I_ik_unif(k, half, ell0, b, is_lsh):
    """E_{d~U[-half,half]}[ 1[|d|<=ell0]*((1-|d|/b)_+)^k ]."""
    dens = 1.0 / (2 * half)
    if not is_lsh:
        return dens * 2 * min(half, ell0)
    hi = min(ell0, b, half)
    return _quad(lambda x: dens * (max(0.0, 1 - abs(x) / b) ** k), -hi, hi)

def P_joint(coords, R):
    """coords: list of dicts {dist:'gauss'|'unif', sig/half, ell0, b, is_lsh}."""
    total = 0.0
    for k in range(1, R + 1):
        prod = 1.0
        for c in coords:
            if c['dist'] == 'gauss':
                prod *= I_ik_gauss(k, c['sig'], c['ell0'], c['b'], c['is_lsh'])
            else:
                prod *= I_ik_unif(k, c['half'], c['ell0'], c['b'], c['is_lsh'])
        total += ((-1) ** (k + 1)) * math.comb(R, k) * prod
        if abs(math.comb(R, k) * prod) < 1e-18 and k > 5:
            break
    return total

def p_ncf_eff(coords, R, G_top=1.28):
    pj = P_joint(coords, R)
    return 1.0 - (1.0 - min(1.0, G_top * pj)) ** 2, pj

if __name__ == "__main__":
    # ILLUSTRATIVE demo of the mechanism only (correlation E[AH] > E[A]E[H]).
    # Tight ell0/b chosen so E[A],E[H]<1 (the real collapse regime). NOT calibrated to a specific (config,q):
    # exact per-coord geometry must come from the binary; empirical validation is in pnc1_decomposition.csv.
    sig = 3.19; ell0 = 1.6 * sig
    coords = [dict(dist='gauss', sig=sig, ell0=ell0, b=2.2 * sig, is_lsh=True) for _ in range(6)] \
           + [dict(dist='gauss', sig=sig, ell0=ell0, b=2.2 * sig, is_lsh=False) for _ in range(3)]
    R = 6
    pj = P_joint(coords, R)
    # marginal product E[A]*E[H] for comparison (independent approx)
    EA = 1.0
    for c in coords:
        EA *= _quad(lambda x: _phi(x, sig), -ell0, ell0)
    C1 = 1.0
    for c in coords:
        if c['is_lsh']:
            C1 *= _quad(lambda x: _phi(x, sig) * max(0.0, 1 - abs(x) / c['b']), -min(ell0, c['b']), min(ell0, c['b']))
    EH = 1 - (1 - C1) ** R
    print(f"demo: P_joint(E[AH]) = {pj:.3f}  vs  E[A]*E[H] = {EA*EH:.3f}  (ratio {pj/(EA*EH):.2f}x)")
    eff, _ = p_ncf_eff(coords, R)
    print(f"      p_ncf_eff = 1-(1-1.28*P_joint)^2 = {eff:.3f}")
    print("NOTE: per-(config,q) exact geometry (r0,r1,ell0,ell1,b_i,R_lsh) must be fed from the binary's")
    print("      calibration; empirical target E[AH]_uncond ~ 0.59 (x1.54 over E[A]E[H]); see pnc1_decomposition.csv.")
