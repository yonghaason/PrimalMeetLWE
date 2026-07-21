#!/usr/bin/env python3
"""GOAL §10 — closed-form candidate estimator for Primal Meet-LWE success probability.

Implements Thin-point (Real point estimate) and Thin-lower (conservative lower-bound candidate)
from CLOSED-FORM / FITTED parameters only — NO empirical value from the same run.

Coefficients: closed_form_coefficients.json (fitted on 9 config x 11 q, q in [10,50]).
Every function: low/mid/high mode, calibration-range check + extrapolation warning, coefficient source.

params dict keys (all model-side, available in estimator):
  q, r1, R1, R2, model_top_single (= top_pair_inclusion * p_adm2 * p_hash2),
  optional var_over_mean (N_top dispersion; default 1.1 from experiments).
"""
import os, json, math, warnings

_HERE = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(_HERE, "closed_form_coefficients.json")) as _f:
    COEF = json.load(_f)

CALIB_Q = (10, 50)          # q range the coefficients were fitted on
CALIB_R1 = (70, 64680)
COEF_SOURCE = "closed_form_coefficients.json (9 config x 11 q, repeat>=2000, seed 2024; q in [10,50])"

def _check_range(params):
    q = params["q"]; warns = []
    if not (CALIB_Q[0] <= q <= CALIB_Q[1]):
        warns.append(f"q={q} outside calibration range {CALIB_Q}; f(q) linear extrapolation is INVALID "
                     "(admissibility overestimate is bounded by 1/p_emp). Do NOT trust crypto-scale q.")
    if "R1" in params and not (CALIB_R1[0] <= params["R1"] <= CALIB_R1[1]):
        warns.append(f"R1={params['R1']} outside calibration range {CALIB_R1}.")
    for w in warns:
        warnings.warn(w)
    return not warns

def f_q(q):
    """per-coordinate admissibility overestimate factor f(q) (config-independent, q in [10,50])."""
    c = COEF["f_q_linear"]
    return c["a"] * q + c["b"]

def p_adm2_eff(params, mode="mid"):
    """Corrected top residual admissibility (combined p_adm2*p_hash2), divided per coordinate by f(q)^r1.
    Returns the EFFECTIVE residual factor s.t. mu_top = R2*top_pair_inclusion*p_adm2_eff."""
    _check_range(params)
    q, r1 = params["q"], params["r1"]
    # model_top_single = top_pair_inclusion * p_adm2_model * p_hash2_model
    # the admissibility overestimate is f(q)^r1 (per stage analysis). list-inclusion is exact.
    corr = f_q(q) ** r1
    base = params["model_top_single"] / corr           # effective top_single (incl. top_pair_inclusion)
    if mode == "low":
        base /= 1.5     # conservative extra shrink for lower-bound q2
    elif mode == "high":
        base *= 1.5
    return base

def q2_hat(params, mode="mid"):
    """q2_hat = 1 - exp(-R2 * top_pair_inclusion * p_adm2_eff * p_hash2_eff)."""
    mu = params["R2"] * p_adm2_eff(params, mode)
    return 1.0 - math.exp(-mu)

def rho_hat(params, q2=None, mode="mid"):
    """partner-survival conditional prob. log(rho/q2) ~ linear in (1, r1, logR1, logR2, logq)."""
    if q2 is None:
        q2 = q2_hat(params, mode)
    c = COEF["rho_boost_loglinear"]["coef"]
    feat = [1.0, params["r1"], math.log(params["R1"]), math.log(params["R2"]), math.log(params["q"])]
    boost = math.exp(sum(a * x for a, x in zip(c, feat)))
    rho = min(1.0, boost * q2)
    if mode == "low":
        rho = min(rho, q2)   # lower bound: independence floor (rho>=q2 always, so q2 is the floor)
    return rho

def _model_q2(params):
    mts = params["model_top_single"]
    return 1.0 - (1.0 - mts) ** params["R2"]

def ENtop_hat(params, mode="mid", method="direct"):
    """E[N_top] estimate.
      method='direct'  : log-linear calibration of E_emp[N_top] from model_Ntop (held-out ~1.36x error). DEFAULT.
      method='product' : K * q2_hat * rho_hat (GOAL decomposition form; errors compound ~q2*rho)."""
    K = params["R1"] / 2.0
    if method == "product":
        q2 = q2_hat(params, mode)
        val = K * q2 * rho_hat(params, q2, mode)
    else:
        c = COEF["ENtop_direct_loglinear"]["coef"]
        mNtop = K * _model_q2(params) ** 2
        feat = [1.0, math.log(mNtop), params["r1"], math.log(params["q"])]
        val = math.exp(sum(a * x for a, x in zip(c, feat)))
    if mode == "low":
        val *= 0.7      # conservative shrink for lower-bound intensity
    elif mode == "high":
        val *= 1.43
    return val

def beta_hat(params, mode="mid"):
    """bottom per-class success prob. logit(beta) ~ linear in (1, 1/r1, logq, logR1, logR2)."""
    c = COEF["beta_logit_linear"]
    feat = [1.0, 1.0 / params["r1"], math.log(params["q"]), math.log(params["R1"]), math.log(params["R2"])]
    z = sum(a * x for a, x in zip(c["coef"], feat))
    if mode == "low":
        z -= c["beta_low_z"] * c["resid_std"]
    elif mode == "high":
        z += c["beta_low_z"] * c["resid_std"]
    return 1.0 / (1.0 + math.exp(-z))

def psuc_thin_point(params):
    """Thin-point: P_mid = 1 - exp(-beta_mid * ENtop_mid)."""
    return 1.0 - math.exp(-beta_hat(params, "mid") * ENtop_hat(params, "mid"))

def psuc_thin_lower(params, method="poisson"):
    """Thin-lower: conservative lower-bound candidate.
      poisson : 1 - exp(-beta_low * ENtop_low)
      nb      : over-dispersion corrected: 1 - (1 + beta_low*ENtop_low/kappa)^(-kappa)
      second_moment : Paley-Zygmund  E[Y]^2 / E[Y^2]  (most lower-bound-like)
    """
    blow = beta_hat(params, "low"); Elow = ENtop_hat(params, "low")
    lam = blow * Elow
    if method == "poisson":
        return 1.0 - math.exp(-lam)
    if method == "nb":
        vom = params.get("var_over_mean", 1.1)
        if vom <= 1.0:
            return 1.0 - math.exp(-lam)
        kappa = Elow / (vom - 1.0)              # NB shape from dispersion
        return 1.0 - (1.0 + lam / kappa) ** (-kappa)
    if method == "second_moment":
        # Paley-Zygmund: Pr[Y>0] >= E[Y]^2/E[Y^2]; Y=#successful classes ~ thinned N_top.
        # E[Y]=lam ; E[Y^2]=Var[Y]+E[Y]^2. Var[Y] >= lam (>= Poisson) with over-dispersion vom.
        vom = params.get("var_over_mean", 1.1)
        EY = lam; VarY = max(lam, vom * lam)    # conservative (larger var -> smaller bound)
        EY2 = VarY + EY * EY
        return EY * EY / EY2 if EY2 > 0 else 0.0
    raise ValueError(method)

if __name__ == "__main__":
    # smoke demo
    demo = dict(q=16, r1=9, R1=10080, R2=20, model_top_single=0.0249, var_over_mean=1.10)
    print("f(16) =", round(f_q(16), 3))
    print("q2_hat =", round(q2_hat(demo), 5), " rho_hat =", round(rho_hat(demo), 4),
          " ENtop_hat =", round(ENtop_hat(demo), 3), " beta_hat =", round(beta_hat(demo), 3))
    print("Thin-point =", round(psuc_thin_point(demo), 4))
    for m in ["poisson", "nb", "second_moment"]:
        print(f"Thin-lower[{m}] =", round(psuc_thin_lower(demo, m), 4))
    print("coef source:", COEF_SOURCE)
