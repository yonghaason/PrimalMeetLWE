# 교수님 보고용 — Thinned 모델의 성격 (point estimator vs lower bound)

## 한 줄 요약
**새 thinned 식 `P ≈ 1 − exp(−β·E[N_top])`는 현재 point estimator이며, 이론적 하한(lower bound)이 아닙니다.**
하한으로 쓰려면 별도의 lower envelope를 구성해야 하고, 우리가 찾은 유효한 하한(Paley-Zygmund 2nd-moment)은
유효하지만 loose합니다.

## 근거
1. **Thin-oracle**(empirical β·E[N_top])은 99점에서 Real을 평균오차 0.005로 재현하지만, 일부 점에서 Real보다
   **위로** 갑니다(최대 +0.018). 따라서 그 자체로는 하한이 아닙니다.
2. overshoot의 원인은 분해 결과 **Poisson aggregation error**입니다(poisson_bias 평균 +0.0044). N_top이 약하게
   over-dispersed라 `1−e^{−βE[N]}`가 낙관적입니다. β-curve 오차와 Monte-Carlo 오차는 무시할 수준입니다.
3. **closed-form Thin-point**(empirical 없이 fitted β·E_hat)는 leave-one-config-out에서 MAE 0.074로
   Compressed(0.105)보다 정확하지만, 극단 파라미터에서 +0.26까지 overshoot → 하한 아님.

## 유효한 하한 후보
- **Poisson/NB 하한:** 무효 (Real을 ~20% 점에서 초과).
- **Paley-Zygmund 2nd-moment 하한** `Pr[Y>0] ≥ E[Y]²/E[Y²]`: **유효** (Real을 절대 초과하지 않음, maxOver −0.008;
  Real lower-CI 초과 1%는 통계 noise). 단 **loose**(MAE 0.21) — Original보다는 훨씬 tight하지만 Real과 차이가 큼.

## 권고
- **보안 평가(공격 가능성 상단):** Thin-point 또는 Thin-upper(보수적 high-mode)를 쓴다.
- **증명 가능한 하한이 필요하면:** Paley-Zygmund 하한을 쓰되 loose함을 명시한다.
- 현 단계 표현: "**새 식은 Real을 잘 맞히는 point estimator**이고, 증명형 하한은 2nd-moment로 가능하나 느슨하다."

## 계수의 적용 범위
모든 fitted 계수는 **q∈[10,50], R1∈[70,64680]** (시뮬레이션 가능한 작은 파라미터)에서 적합되었습니다.
크립토 스케일 q로의 직접 외삽은 무효입니다(admissibility 과대배율 f(q)가 1/p로 상한이 있어 선형 외삽 불가).
크립토 스케일 적용에는 f(q)의 진짜 closed-form(box 2ℓ/q 의존) 유도가 선행되어야 합니다.
