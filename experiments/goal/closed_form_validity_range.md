# Closed-form 적용 범위 (calibration validity)

`closed_form_candidate.py`의 모든 계수는 다음 범위의 시뮬레이션 데이터에서 적합되었다.

| 변수 | 적합 범위 | 비고 |
|---|---|---|
| q (modulus) | **10 – 50** | f(q) 선형식의 유효 구간 |
| r1 | 1 – 15 | bottom projection dim |
| R1 = ambiguity(d,w0,w1) | **70 – 64,680** | 9 config |
| R2 = ambiguity(d,w1,w2) | 6 – 960 | |
| repeat | ≥ 2000 (대표점 5000) | Wilson CI |

## 외삽 경고 (코드에 구현된 `_check_range`)
- **q > 50:** `f(q)=0.083q+0.55` 선형 외삽은 **무효**. admissibility 과대배율은 `1/p_emp`로 상한이 있어 q가 커지면
  f(q)는 포화/감속한다. 선형 외삽 시 `f^{r1}` 발산 → q2→0의 비물리적 결과. **크립토 스케일 q(2^数百)엔 절대 사용 금지.**
- **R1 범위 밖:** ENtop_hat·rho_hat·beta_hat의 log-linear 회귀가 외삽됨 → 경고.
- **실측 외삽(R1 22×):** 구조(β·Poisson·list-inclusion)는 성립하나 E[N_top] 예측이 5–14× 과대 → Thin-point가
  큰 q에서 overshoot(MAE 0.11). 즉 **R1 외삽은 E[N_top] closed-form 재설계 후에만** 신뢰. (`extrapolation_test_report.md`)
- 크립토 스케일 estimator를 위해선 (a) f(q)의 진짜 closed-form을 admissibility 모델(prob_admissible의 box 2ℓ/q
  의존)에서 유도, (b) E[N_top]·β의 large-parameter 거동 재검증이 필요하다.

## 함수별 mode
- `mode="mid"`: Real point estimate.
- `mode="low"`: 보수적(하한 방향) — ENtop×0.7, β_low(−1.645σ).
- `mode="high"`: 보안 상단(공격 성공률 과소평가 방지).
