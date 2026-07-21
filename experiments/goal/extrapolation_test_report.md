# 외삽 검증: 큰 파라미터(R1 ≈ 1.0–1.4M, 훈련 최대의 22×)

> 우려: 모든 계수가 q∈[10,50], R1∈[70,64680]에서 적합 → 더 큰 파라미터에서 실제로 맞는지 미검증.
> 실험: w1=8,w2=4 큰 config 2종 (L1: m40 d40 h12, R1=1.40M / Lmid: m36 d36 h12, R1=1.02M),
> q=12–36 transition, repeat=1000, ≤48 cores. (`run_goal_extend.py`, `extrap_eval.py`, `extend_*.csv`)

## 결과 (closed-form, 이 config들은 fitting에 미사용 = 순수 외삽)

| 모델 | MAE | max overshoot | 비고 |
|---|--:|--:|---|
| Compressed | 0.222 | +0.06 | 작은 q에서 심한 undershoot (예: 0.029 vs 0.473) |
| **Thin-point** | **0.113** | +0.275 | Compressed보다 2× 정확하나 큰 q에서 overshoot |
| **Thin-lower(2nd-moment)** | — | **−0.018** | 큰 R1에서도 **유효 하한** (Real 초과 안 함) |

## 진단: 구조는 외삽되고, E[N_top] *예측*만 degrade

큰 R1(22×)에서 직접 측정:
- **list-inclusion = model** (2.99 vs 3.00, 전 점) → `top_pair_inclusion` 외삽 **정확**.
- **β = 0.82–0.90** → 훈련(0.62–0.90)과 동일, **외삽 OK**.
- **N_top var/mean ≈ 1.0** → Poisson **외삽 OK**.
- **admissibility ≈ 0** (rare, repeat=1000로 측정불가) → 메커니즘 일관(붕괴).

→ **모델 형태(β·Poisson·list-inclusion)는 큰 R1에서도 성립.** overshoot의 원인은 **E[N_top]의 closed-form
*회귀 예측*이 R1 외삽에서 과대**추정하는 것뿐. 증거: thin-**oracle**(empirical meanN·β)은 큰 config에서도 Real을
정확히 재현 (예: L1 q=30, meanN=1.66, β=0.86 → 1−exp(−1.43)=0.76 = Real 0.756).

## 결론
1. **새 모델의 구조적 통찰(β≈0.85, N_top Poisson, list-inclusion 정확, 과대=admissibility)은 22× 큰 R1에서도
   robust하게 성립.**
2. **point estimator로서 Thin-point는 외삽 시 degrade(MAE 0.074→0.113)하나 여전히 Compressed보다 2× 정확.**
   degrade의 단일 원인은 `E[N_top]` 회귀의 R1 외삽 과대 → **개선 여지: E[N_top] closed-form을 R1 스케일링이
   정확하도록 재설계**(현재 log-linear 대신 q2_hat=model_q2/f(q)^r1 기반 mechanistic form).
3. **Thin-lower(2nd-moment) 하한은 큰 R1에서도 유효** → 보수적 하한으로 신뢰 가능.
4. ⚠️ 여전히 q∈[12,36] (f(q) 범위 내)에서만 검증. q 자체의 외삽(>50)은 d=30대 config가 포화돼 미검증 — 더 큰
   차원에서 별도 필요.
