# Lower-bound 검증 (GOAL §8)

후보: P_mid(Thin-point), P_low_poisson, P_low_NB, P_low_second_moment, Original, Real.
검증: leave-one-config-out, 99점. 하한 합격 기준 = "모든 점에서 P_low ≤ Real (통계 noise 허용)".

| 후보 | MAE | maxOver(P−Real) | %>Real | %>Real lower-CI | 하한 유효? |
|---|--:|--:|--:|--:|:--|
| Thin-point (P_mid) | 0.074 | +0.264 | 55% | 60% | ❌ point estimator |
| Thin-lower Poisson | 0.096 | +0.106 | 20% | 25% | ❌ |
| Thin-lower NB | 0.099 | +0.095 | 19% | 24% | ❌ |
| **Thin-lower 2nd-moment** | 0.207 | **−0.008** | **0%** | **1%** | ✅ (loose) |
| Original | 0.542 | −0.093 | 0% | 0% | ✅ 이지만 vacuous에 가까움(MAE 0.54) |

## 판정
- **Paley-Zygmund 2nd-moment 하한**만이 비자명한 유효 하한이다.
  `Pr[Y>0] ≥ E[Y]²/E[Y²]`, Y = 성공 class 수, E[Y]=β_low·E_low[N_top], Var[Y] ≥ vom·E[Y] (over-dispersion).
- Original도 Real을 안 넘지만 MAE 0.54로 지나치게 느슨(거의 vacuous). 2nd-moment 하한이 Original보다 명확히 tight.
- Poisson/NB는 over-dispersion을 충분히 보정 못 해 하한이 아니다.

## 결론
"비자명한 하한이 존재하는가?" → **예, Paley-Zygmund 2nd-moment.** 단 loose하므로, point estimate는 Thin-point,
하한은 2nd-moment로 **분리**해 제시한다(GOAL §1 원칙).
