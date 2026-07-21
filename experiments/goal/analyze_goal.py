#!/usr/bin/env python3
"""GOAL Phase 1 analysis. Consumes results/goal/dist_{tag}.csv and pern_{tag}.csv,
emits GOAL Table 4 (N_top distribution / Poisson) and Table 5 (Pr[success|N_top=n] + beta fit).
CI method: Wilson score interval (95%). beta fit: MLE over per-n binomial likelihood.
"""
import csv, os, math, sys

HERE = os.path.dirname(__file__)
RES = os.path.join(HERE, "..", "results", "goal")

def load(p):
    with open(p) as f: return list(csv.DictReader(f))
def fl(x):
    try: return float(x)
    except: return float('nan')

def wilson(k, n, z=1.96):
    if n == 0: return (float('nan'), float('nan'))
    p = k / n; d = 1 + z*z/n
    c = (p + z*z/(2*n)) / d
    h = (z*math.sqrt(p*(1-p)/n + z*z/(4*n*n))) / d
    return (c-h, c+h)

def fit_beta_mle(per_n):
    """MLE of beta for model Pr[suc|N=n] = 1-(1-beta)^n over observed (n,runs,succ)."""
    best, bestll = None, -1e18
    # grid + refine
    grid = [i/2000 for i in range(1, 2000)]
    for b in grid:
        ll = 0.0
        for n, runs, succ in per_n:
            if n <= 0: continue
            pn = 1 - (1-b)**n
            pn = min(max(pn, 1e-12), 1-1e-12)
            ll += succ*math.log(pn) + (runs-succ)*math.log(1-pn)
        if ll > bestll: bestll, best = ll, b
    return best

def main():
    tags = sys.argv[1:] or ["baseline", "tiny", "h8w16"]
    for tag in tags:
        dp = os.path.join(RES, f"dist_{tag}.csv")
        pp = os.path.join(RES, f"pern_{tag}.csv")
        if not os.path.exists(dp):
            print(f"[{tag}] no dist file yet ({dp})"); continue
        dist = load(dp)
        repeat = int(fl(dist[0]['repeat']))
        print(f"\n{'='*120}\nCONFIG {tag}  (repeat={repeat}, seed={dist[0].get('seed')}, bin=meet_lwe_matrix_goal)")

        # ---------- Table 4: N_top distribution / Poisson ----------
        print("\n[Table 4] N_top distribution & Poisson check")
        print(f"{'q':>3} {'r1':>3} {'mean':>7} {'var':>7} {'var/mean':>8} {'empP0':>7} {'e^-mean':>7} "
              f"{'P(N>0)':>7} {'1-e^-m':>7} {'E[N(N-1)]':>9} {'EN^2':>7} {'covsum':>8} {'Pwilson(N>0)':>16} {'disp':>6}")
        for r in dist:
            q=fl(r['q']); r1=fl(r['r1']); m=fl(r['nd_mean']); v=fl(r['nd_var'])
            vm=fl(r['nd_var_over_mean']); p0=fl(r['nd_emp_p0']); enm=fl(r['nd_exp_neg_mean'])
            pg=fl(r['nd_p_gt0']); ome=fl(r['nd_one_minus_exp']); fac=fl(r['nd_factorial_ENN1'])
            en2=fl(r['nd_poisson_EN2']); cov=fl(r['nd_covsum'])
            lo,hi=wilson(round(pg*repeat), repeat)
            disp = "over" if vm>1.05 else ("under" if vm<0.95 else "~pois")
            print(f"{q:>3.0f} {r1:>3.0f} {m:>7.3f} {v:>7.3f} {vm:>8.3f} {p0:>7.3f} {enm:>7.3f} "
                  f"{pg:>7.3f} {ome:>7.3f} {fac:>9.3f} {en2:>7.3f} {cov:>8.3f} [{lo:.3f},{hi:.3f}] {disp:>6}")

        # ---------- Table 5: Pr[success | N_top=n] + beta fit ----------
        if os.path.exists(pp):
            pern = load(pp)
            byq = {}
            for r in pern:
                q=int(fl(r['q'])); byq.setdefault(q, []).append(
                    (int(fl(r['n'])), int(fl(r['runs'])), int(fl(r['succ']))))
            real_by_q = {int(fl(r['q'])): fl(r['real']) for r in dist}
            mean_by_q = {int(fl(r['q'])): fl(r['nd_mean']) for r in dist}
            print("\n[Table 5] Pr[success | N_top=n]  (per-n, Wilson 95%) and per-q beta fit")
            print(f"{'q':>3} {'n':>3} {'runs':>5} {'succ':>5} {'p_suc|n':>8} {'Wilson95':>16} {'fit 1-(1-b)^n':>13} {'resid':>7}")
            summ = []
            for q in sorted(byq):
                rows = sorted(byq[q])
                rows_pos = [(n,ru,su) for (n,ru,su) in rows if n>0]
                beta = fit_beta_mle(rows_pos) if rows_pos else float('nan')
                tot_runs = sum(ru for _,ru,_ in rows_pos)
                tot_succ = sum(su for _,ru,su in rows_pos)
                agg = tot_succ/tot_runs if tot_runs else float('nan')
                for (n,ru,su) in rows:
                    pc = su/ru if ru else float('nan')
                    lo,hi = wilson(su,ru)
                    fit = (1-(1-beta)**n) if (n>0 and beta==beta) else float('nan')
                    resid = pc-fit if fit==fit else float('nan')
                    print(f"{q:>3} {n:>3} {ru:>5} {su:>5} {pc:>8.3f} [{lo:.3f},{hi:.3f}] {fit:>13.3f} {resid:>7.3f}")
                EN = mean_by_q.get(q, float('nan'))
                pred_thin = 1-math.exp(-beta*EN) if beta==beta else float('nan')
                summ.append((q, beta, agg, pred_thin, real_by_q.get(q,float('nan'))))
            print("\n[Table 5b] per-q beta summary")
            print(f"{'q':>3} {'fit_beta':>8} {'agg P(suc|N>0)':>15} {'1-exp(-b*E[N])':>15} {'Real':>7} {'gap(real-pred)':>15}")
            for q,beta,agg,pred,real in summ:
                print(f"{q:>3} {beta:>8.3f} {agg:>15.3f} {pred:>15.3f} {real:>7.3f} {real-pred:>15.3f}")

if __name__ == "__main__":
    main()
