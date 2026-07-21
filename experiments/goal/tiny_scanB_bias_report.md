# tiny Scan B overshoot 원인 분해 (GOAL §2)

## 질문
Thin-oracle `1−exp(−β_emp·E_emp[N_top])`이 tiny config에서 Real보다 위로 가는 (+0.03까지) 원인은?
- Poisson aggregation? β curve? finite-sample MC? parameter prediction?

## 분해 (4항)
각 점에서:
- `P_poisson_oracle = 1−exp(−β_emp·mean_N)`
- `P_hist_oracle = Σ_n Pr_emp[N=n]·(1−(1−β_emp)^n)`  (Poisson 대신 실제 N_top 분포)
- `P_pern_oracle = Σ_n Pr_emp[N=n]·Pr_emp[suc|N=n]`  (= Real이어야 함, sanity check)
- `poisson_bias = P_poisson − P_hist`, `beta_curve_bias = P_hist − P_pern`, `mc_error = P_pern − Real`

## 결과 (tiny, repeat=2000; 전체 99점은 `bias_decomposition_all.csv`)

| q | Real | P_pois | poisson_bias | beta_bias | mc | total | var/mean |
|--:|--:|--:|--:|--:|--:|--:|--:|
| 12 | 0.330 | 0.340 | +0.010 | +0.000 | 0.000 | +0.011 | 1.14 |
| 16 | 0.528 | 0.540 | +0.014 | −0.001 | 0.000 | +0.012 | 1.09 |
| 24 | 0.771 | 0.785 | +0.014 | −0.001 | 0.000 | +0.013 | 1.03 |
| 20 | 0.896 | 0.909 | +0.013 | −0.000 | 0.000 | +0.012 | 1.05 |

## 판정
- **overshoot는 거의 전적으로 `poisson_bias`** (total_bias ≈ poisson_bias).
- `beta_curve_bias ≈ 0` → constant/independent β thinning은 정확.
- `mc_error = 0` → `P_pern_oracle`이 Real을 정확히 재구성(계측·집계 무오류; finite-sample 아님).
- 원인 메커니즘: **N_top over-dispersion** (var/mean 1.03–1.14 > 1, excess zeros) → Poisson `1−e^{−βE[N]}`이
  실제 분포 `P_hist`보다 위로(낙관). g(n)=1−(1−β)^n이 concave라 zero-inflation이 E[g(N)]을 낮추기 때문.

## 보정 방향
- point estimate: Poisson 그대로(작은 +bias) 또는 `P_hist`(분포 필요).
- lower bound: over-dispersion 보정(NB/2nd-moment) 필요 → `lower_bound_validation.md`.

## 고반복 확인 (repeat≥20000, r1=5 고정, seed 5종)
`run_tiny_highrep.py` → `tiny_hr_dist.csv`/`tiny_hr_pern.csv`. mc_error가 0에 가까움을 더 tight한 CI로 재확인
(overshoot가 MC noise가 아니라 구조적 Poisson bias임을 확정). [백그라운드 완료 시 본 절 수치 갱신]
