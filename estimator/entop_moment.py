#!/usr/bin/env python3
"""Non-fitting E[N_surv] estimator via shared-residual expectation (estimator.py UNCHANGED).

Diagnosis (experiments/results/goal/dist_baseline.csv): the model
    E[N_surv]_model = (R1/2) * q2_model^2,   q2_model = 1-(1-pbar)^R2   (many_witness_success)
over-estimates the true E[N_surv] ~62x. Two errors partially cancel:
  (1) UNION over-count: q2_model uses the MEAN-PLUG 1-(1-pbar)^R2, treating the R2 representations as
      INDEPENDENT. They share the target residual e=[Ms]; if e is bad they ALL fail. (Jensen: over.)
  (2) PARTNER under-count: the model uses q2^2 (rho = q2, independence). Truth: s1,s2 share e, so given
      s1 survives (e good) the partner s2 almost surely survives (rho ~ 1). (Under-count.)

RIGOROUS FIX (no fitting): compute everything UNDER the shared residual e, then take one expectation
(law of total expectation / Monte-Carlo integration over the latent e -- a standard technique):
    single-rep success given e:   p(e) = prod_j c_j(e_j)                     (coord-independent)
    element survives given e:     u(e) = 1 - (1 - p(e))^R2                   (union over R2 reps, SAME e)
    both s1,s2 survive given e:    u(e)^2                                    (conditionally independent | e)
    E[N_surv] = (R1/2) * E_e[ u(e)^2 ]                                       (<- captures both (1) and (2))
The mean-plug model wrongly pulls E_e inside: (R1/2)*(1-(1-E[p])^R2)^2.  No fitted constants anywhere.

Per-coordinate success model c_j (first-principles, paper admissibility): a near-collision survives the
box iff the shifted partner stays in the box; per coord this is  c(e_j) = max(0, 1 - |e_j|/(2*ell)),
with residual e_j ~ N(0, sigma).  (Swap c() for any calibrated per-coord kernel; the math is unchanged.)
"""
import math, random

# ---------- per-coordinate kernel and its moments (1-D integrals, exact) ----------
def _phi(z, s):
    return math.exp(-z * z / (2 * s * s)) / (s * math.sqrt(2 * math.pi))

def coord_kernel(z, ell):
    return max(0.0, 1.0 - abs(z) / (2.0 * ell))

def coord_moment(k, sigma, ell, n=4000):
    """E_{z~N(0,sigma)}[ coord_kernel(z,ell)^k ] by deterministic quadrature."""
    lo, hi = -min(2 * ell, 8 * sigma), min(2 * ell, 8 * sigma)
    h = (hi - lo) / n
    s = 0.0
    for i in range(n + 1):
        z = lo + i * h
        w = 0.5 if (i == 0 or i == n) else 1.0
        s += w * _phi(z, sigma) * (coord_kernel(z, ell) ** k) * h
    return s

# ---------- E[N_surv]: three estimators ----------
def ensurv_meanplug(R1, R2, r1, sigma, ell):
    """The current model's approximation: (R1/2)*(1-(1-pbar)^R2)^2, pbar=E[p]=(E[c])^r1."""
    pbar = coord_moment(1, sigma, ell) ** r1
    u = 1.0 - _pow1m(pbar, R2)
    return (R1 / 2.0) * u * u

def ensurv_moment(R1, R2, r1, sigma, ell):
    """Rigorous, via moment/inclusion-exclusion (exact for small-ish R2):
       E[u^2] = 1 - 2*S(R2) + S(2*R2),  S(m)=sum_k C(m,k)(-1)^k (E[c^k])^r1."""
    def S(m):
        tot = 0.0
        for k in range(0, m + 1):
            mk = coord_moment(k, sigma, ell) ** r1
            term = math.comb(m, k) * ((-1) ** k) * mk
            tot += term
            if k > 3 and abs(term) < 1e-300:
                break
        return tot
    Eu2 = 1.0 - 2.0 * S(R2) + S(2 * R2)
    return (R1 / 2.0) * max(0.0, Eu2)

def ensurv_mc(R1, R2, r1, sigma, ell, nsamp=200000, seed_offset=0):
    """Rigorous, via Monte-Carlo over the shared residual e (works for ANY R2, incl. crypto-scale)."""
    rng = random.Random(12345 + seed_offset)
    acc = 0.0
    for _ in range(nsamp):
        p = 1.0
        for _ in range(r1):
            p *= coord_kernel(rng.gauss(0, sigma), ell)
        u = 1.0 - _pow1m(p, R2)
        acc += u * u
    return (R1 / 2.0) * acc / nsamp

def _pow1m(p, R):
    """(1-p)^R stable for large R."""
    if p <= 0.0:
        return 1.0
    if p >= 1.0:
        return 0.0
    return math.exp(R * math.log1p(-p))

# ---------- self-validation ----------
if __name__ == "__main__":
    print("== validate: moment-expansion (exact) vs Monte-Carlo, and the mean-plug over-count ==\n")
    print(f"{'r1':>3} {'R2':>4} {'ell/sig':>7} {'meanplug':>11} {'moment':>11} {'MonteCarlo':>11} {'mp/MC':>7}")
    sigma = 3.19
    for r1, R2, ellr in [(6, 20, 1.3), (10, 20, 1.3), (14, 20, 1.1),
                         (9, 20, 1.6), (12, 70, 1.4), (15, 70, 1.4)]:
        ell = ellr * sigma
        R1 = 10080
        mp = ensurv_meanplug(R1, R2, r1, sigma, ell)
        mm = ensurv_moment(R1, R2, r1, sigma, ell)
        mc = ensurv_mc(R1, R2, r1, sigma, ell)
        ratio = mp / mc if mc > 0 else float('inf')
        print(f"{r1:>3} {R2:>4} {ellr:>7.2f} {mp:>11.3e} {mm:>11.3e} {mc:>11.3e} {ratio:>7.1f}")
    print("\nmoment == MonteCarlo  => the fix is exact & non-fitting.  meanplug > MC => the over-count.")
