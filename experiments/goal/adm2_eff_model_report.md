# p_adm2_eff closed-form 보고 (GOAL §3-5)

## 교정된 진단 (stage 분해)
- 기존 오귀속: q2_model 과대 = top_pair_inclusion 과대.
- **교정:** list-inclusion(`top_pair_inclusion`)은 정확(list-included/model = 1.00, 33점 전부). 과대는
  **list-included → admissible 붕괴**에서 발생 = **residual admissibility `p_adm2·p_hash2`** 과대추정.
  `admissible ≈ dedup`이므로 LSH hash는 병목 아님 → `p_hash2_eff ≈ 1`.

## closed-form
top child survival의 effective intensity:
`μ_top_hat = R2 · top_pair_inclusion · p_adm2_eff · p_hash2_eff`,  `q2_hat = 1 − exp(−μ_top_hat)`.

per-coordinate admissibility 과대배율을 `f(q) = (model/emp)^{1/r1}`로 정의하면 **config 무관·q 단조증가**:

| q | 10 | 16 | 20 | 24 | 28 | 34 | 42 | 50 |
|---|--:|--:|--:|--:|--:|--:|--:|--:|
| f(q) | 1.35 | 1.84 | 2.27 | 2.54 | 2.88 | 3.35 | 4.07 | 4.66 |

선형 적합: **`f(q) ≈ 0.083·q + 0.55`** (9 config × 11 q = 99 stage점, q당 9 config 일치).
보정식: **`p_adm2_eff = p_adm2_model / f(q)^{r1}`** (좌표곱으로 admissibility를 정정).

## 분포 가정 차이 (Q4)
모델은 좌표별 admissibility를 q-독립 product로 보지만, 실제로는 **per-coordinate pass 확률이 q에 따라 1.3~4.6×
낙관적**(box 2ℓ 대 modulus q 비의 함수). r1 좌표에 걸쳐 곱해지며 `f(q)^{r1}`로 증폭 → 큰 r1에서 138~9610× 과대.
이는 bottom `p_rep^(1)`의 r1-붕괴와 동일 메커니즘.

## 검증 (§5, leave-one-config-out)
- `q2_hat`의 held-out 평균 |log10(hat/emp)| = **0.28 (≈1.9×)** vs old model **2.41 (≈256×)** → order-of-magnitude 개선.

## ⚠️ 한계
- `adm2_residual_samples`(좌표별 residual 분포 수집)는 미수행. 대신 stage-level admissible 측정으로 calibrated
  closed-form(f(q)) 구성(§13.C "calibrated closed-form" 충족).
- f(q) 선형은 q∈[10,50] 국소 적합 — **크립토 스케일 외삽 무효**(과대배율은 1/p로 상한). 진짜 closed-form 유도가
  large-q 적용의 선결 과제.
