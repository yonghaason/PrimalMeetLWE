# Thinned 모델을 estimator에 반영한 bit-security (2026-06-26)

`estimator/estimator.py`에 `log_p_suc_thinned_model`을 **추가**(기존 original/many/posterior 미변경).
`thinned = 1 − exp(−β·E[N_top])`, β=0.85, E[N_top]=model 닫힌형 `(R1/2)·q2_model²`.
계산: `run_bitsec.py` (numpy 미설치 환경이라 `np.inf`만 주는 shim으로 실행).
bit-security = work − log₂(p_suc), work = best['cost'] + builtin log_p_suc.

## 결과 (FHE 파라미터, t=2, σ=3.19)

| param | work(bit) | model E[N_top] | builtin | original | many/posterior | **thinned** | thin−builtin |
|---|--:|--:|--:|--:|--:|--:|--:|
| n=2¹⁴, logq=426, w=256 | 119.3 | 2.3e17 | 120.9 | 135.6 | ∞ | **119.3** | −1.6 |
| n=2¹⁵, logq=699, w=128 | 127.0 | 4.5e12 | 128.9 | 141.4 | ∞ | **127.0** | −1.9 |
| n=2¹⁵, logq=768, w=192 | 127.3 | 2.6e12 | 129.4 | 148.1 | ∞ | **127.3** | −2.1 |
| n=2¹⁶, logq=1450, w=64 | 105.0 | 3.7e19 | 105.3 | 105.7 | ∞ | **105.0** | −0.3 |

## 핵심 해석

1. **모든 셋에서 model E[N_top] ≥ 1e12 (천문학적)** → `thinned p_suc = 1−exp(−0.85·E[N_top]) = 1` (log₂=0)
   → **bit-security = raw work** (성공확률 페널티 0).

2. 따라서 thinned는 **가장 공격자 우호적(=보안 낮은)** 닫힌형 추정:
   builtin보다 **0.3~2.1 bit 낮고**, original보다 **0.4~19 bit 낮다.**
   (many/posterior는 p_suc가 0으로 underflow → 보안 ∞, 즉 크립토 스케일에서 사용 불가.)

3. **포화(p_suc≈1)는 robust:** model E[N_top]가 작은 파라미터에서 60–6000× 과대추정임을 감안해
   1e4로 나눠도 ≥1e8 → 여전히 p_suc≈1. 즉 **크립토 스케일에선 top-existence가 병목이 아니며**,
   thinned는 구조적으로 "공격은 매 run 거의 확실히 성공 → 보안 = 순수 work"를 준다.

4. **이게 builtin/original과 다른 이유:** builtin/original은 bottom-stage 확률(p_ncf, p_rep, p_sp)을 곱해
   1.6~19 bit의 성공 페널티를 매기지만, GOAL 실험(작은 파라미터)에서 **E[N_top]≳3이면 성공이 ~1로 포화**함을
   직접 확인했다(예: baseline q=28 E[N_top]=3.05→Real 0.918, q=34 E[N_top]=5.2→Real 0.987). 크립토 스케일
   E[N_top]≫1이므로 thinned의 p_suc≈1 외삽은 그 관찰과 정합적이고, **builtin/original의 페널티는 보안을
   1~19 bit 과대평가**하는 것으로 보인다(=실제보다 안전하다고 착각).

## ⚠️ 미검증 / 한계
- thinned 형태·β≈0.85는 **작은 파라미터(q=10~50, E[N_top]~0.1~7)에서만 검증**. 포화 영역(p_suc=1)에서의
  외삽은 미검증(다만 포화 영역에선 β 값이 무의미 — E[N_top]≫1이면 어떤 β>0도 p_suc≈1).
- model E[N_top]의 정확한 closed-form calibration(top_pair_inclusion·ρ 보정)은 아직 미도출. 단 포화 영역에선
  결론(보안=work)이 calibration에 둔감.
- 정확히 "공격이 매 run 성공하는가"는 크립토 스케일에서 직접 시뮬레이션 불가(이 한계는 모든 모델 공통).

## 한 줄 요약
**thinned 모델을 그대로 반영하면 위 4개 파라미터의 bit-security는 각각 119.3 / 127.0 / 127.3 / 105.0 bit이며,
이는 현행(builtin)보다 0.3~2.1 bit, original보다 0.4~19 bit 낮다.** (크립토 스케일에선 top-existence 포화로
p_suc≈1이 되어 보안 = 순수 work가 되기 때문.)
