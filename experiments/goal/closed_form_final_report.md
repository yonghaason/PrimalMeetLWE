# Closed-form 최종 검증 보고서 (GOAL §9 + §11)

> 데이터: 9 config × 11 q = 99점 (repeat≥2000, seed 2024). 검증: **leave-one-config-out**.
> 모델 구현: `closed_form_candidate.py`, 계수 `closed_form_coefficients.json`.

## 1. 모델 비교 (leave-one-config-out, vs Real)

| 모델 | MAE | maxOver | maxUnder | %>Real | %>Real lower-CI |
|---|--:|--:|--:|--:|--:|
| Original (현행 estimator) | 0.542 | −0.09 | −0.83 | 0% | 0% |
| Compressed | 0.105 | +0.057 | −0.360 | 23% | 36% |
| Thin-oracle *(empirical, 참고)* | 0.005 | +0.019 | −0.005 | 79% | 100% |
| **Thin-point (closed-form)** | **0.074** | +0.264 | −0.174 | 55% | 60% |
| Thin-lower (Poisson) | 0.096 | +0.106 | −0.322 | 20% | 25% |
| Thin-lower (NB) | 0.099 | +0.095 | −0.333 | 19% | 24% |
| **Thin-lower (Paley-Zygmund 2nd-moment)** | 0.207 | **−0.008** | −0.418 | **0%** | **1%** |

**판정:**
- **Thin-point**는 held-out에서 Compressed보다 정확(MAE 0.074 vs 0.105)한 **point estimator**. 단 일부 극단 config
  (큰/작은 R1)에서 최대 +0.26 overshoot → 이론적 하한이 **아니다**.
- **Thin-oracle**은 empirical β·E[N_top]를 같은 run에서 넣은 oracle이라 estimator가 아니다(참고용).
- **Thin-lower(Poisson/NB)는 하한이 아니다**(Real을 ~20%에서 초과).
- **Thin-lower(2nd-moment, Paley-Zygmund)만 유효한 하한**: Real을 절대 초과하지 않음(maxOver −0.008), Real
  lower-CI 초과 1%(통계 noise). 단 **loose**(MAE 0.21). → 비자명하지만 tight하지 않은 하한.

## 2. §11 질문 답변

**Q1. Thin-oracle이 Real보다 커지는 원인?** → **Poisson aggregation error.** (§2 분해, 99점)
- `poisson_bias` 평균 +0.0044(최대 +0.018) ≈ `total_bias`. `beta_curve_bias`≈0, `mc_error`=0(P_pern이 Real을
  정확 재구성). N_top이 약하게 over-dispersed(excess zeros)라 Poisson `1−e^{−βE[N]}`가 낙관적.

**Q2. `1−exp(−βE[N_top])`는 lower bound인가?** → **아니다.** Poisson 근사가 위로 bias. 하한이 되려면
over-dispersion 보정이 필요한데, NB 보정으로도 부족(여전히 20% 초과). **Paley-Zygmund 2nd-moment 하한**
`Pr[Y>0] ≥ E[Y]²/E[Y²]`만 유효(loose).

**Q3. q2_model 과대 원인?** → **residual admissibility** (§7 stage 분해 확정). list-inclusion
(`top_pair_inclusion`)은 정확(list/model=1.00, 99점), 과대는 list-included→admissible 붕괴.

**Q4. `p_adm2_eff` closed-form?** → per-coordinate 과대배율 `f(q)`로 보정: `p_adm2_eff = p_adm2_model / f(q)^{r1}`,
`f(q) ≈ 0.083q+0.55`(9 config 일치, q∈[10,50]). 모델의 좌표별 admissibility 가정이 q에 따라 1.3~4.6× 낙관적.
**⚠️ q 외삽 무효**(과대배율은 1/p_emp로 상한).

**Q5. `E_hat[N_top]=K q2_hat rho_hat`가 held-out에서 맞는가?** → 곱 형태는 오차가 compound(q2_hat×rho_hat).
**직접 calibration**(`log E[N_top] ~ log(model_Ntop)+r1+log q`)이 훨씬 정확: held-out 평균 log10 오차 **0.13
(≈1.36×)** vs model 2.56(≈360×). Thin-point는 이 직접식을 사용.

**Q6. β는 상수 0.8/0.85로 충분한가?** → point estimate엔 거의 충분(β_emp 0.62~0.90, held-out fit 평균오차 0.031).
**lower-bound엔 β_low 필요**: `logit(β_low)=logit(β_hat)−1.645·resid_std`. 단 β만으로는 하한 불가(Poisson bias가
지배) → 하한은 2nd-moment로.

**Q7. 최종 estimator에 무엇을?**
- **point estimate:** `Thin-point = 1−exp(−β_mid·E_hat[N_top])` (held-out MAE 0.074).
- **lower bound:** `Thin-lower(2nd-moment)` (유효하나 loose) — 또는 "현재 모델은 point estimator"로 명시.
- **security upper band:** Thin-upper = high-mode(β_high·E_high) — 공격 성공률 과소평가 방지.

**Q8.** "새 식은 현재 **point estimator**이며, 이론적 lower-bound로 쓰려면 별도 lower envelope(2nd-moment)가
필요하고 그것은 loose하다"를 명확히 기록 (→ `professor_update_lower_bound.md`).

## 3. 한계
- held-out overshoot(+0.26)는 극단 R1 config에서 E_hat[N_top] 외삽 한계. 더 많은 config로 완화 가능.
- **외삽 검증 (R1≈1.4M = 훈련 최대의 22×, `extrapolation_test_report.md`):** 모델 **구조**(β≈0.85, N_top Poisson,
  list-inclusion 정확)는 22× 큰 R1에서도 성립. 그러나 **E[N_top] closed-form 예측이 degrade**(q2_hat·직접회귀 모두
  E[N_top]를 5–14× 과대) → Thin-point MAE 0.074→**0.113**(여전히 Compressed 0.222보다 2× 정확), 큰 q에서 overshoot.
  Thin-lower(2nd-moment)는 큰 R1에서도 **유효 하한**(max overshoot −0.018). thin-oracle(emp meanN·β)은 큰 R1에서도
  Real 정확 재현 → 약한 고리는 오직 E[N_top]의 R1-스케일링 closed-form.
- **모든 계수는 q∈[10,50], R1∈[70,64680]에서 적합** → 크립토 스케일 직접 적용 금지(`closed_form_validity_range.md`).
