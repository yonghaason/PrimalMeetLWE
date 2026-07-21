# C_proj(생존자 수 상수) 스윕 — E[N_surv] 과다는 튜닝으로 못 없앤다 (2026-07-02)

기존 `estimator.py` 미변경. 새 파일 [estimator/bitsec_cproj_sweep.py](bitsec_cproj_sweep.py)가
`meet_LWE_cost`를 monkey-patch해 `C_proj=c`를 강제. `set_proj_dim`([estimator.py:492](estimator.py#L492))은
projection 차원 $r$을 "기대 생존 표현 수 $\approx 2\,C_{proj}$"가 되도록 잡으므로, **C_proj가 생존자 수의 진짜
손잡이**다(LSH 아님). C_proj$\downarrow$ → 더 공격적으로 projection(더 큰 $r$, 더 작은 리스트) → 생존자↓.

## 결과 — bit-security(thinned) vs C_proj

| param | 0.3 | 0.5 | 1.0 | 2.0 | 5.0 | 10(기본) |
|---|--:|--:|--:|--:|--:|--:|
| n=2¹⁴ w=256 | 119.0 | 119.0 | 119.1 | 119.0 | 118.9 | 119.3 |
| n=2¹⁵ w=128 | 126.0 | 127.3 | 126.1 | 126.9 | 127.3 | 127.0 |
| n=2¹⁶ w=64 | 104.0 | 104.0 | 103.4 | 103.4 | — | 105.0 |

**모든 셀에서 `log2(p_suc)=0` (p_suc=1 포화 유지)**. C_proj를 0.3까지 낮춰도 model E[N_top]은
$10^4$–$10^{23}$로 절대 $O(1)$까지 안 떨어진다(모델 과대추정 때문).

## 해석 — 두 가지가 확정됨

1. **E[N_surv]=10¹²는 LSH 때문이 아니다.** (a) 지배 요인은 $R_1$(조합수)이고, (b) `model_E_ntop`$=(R_1/2)q_2^2$
   \emph{공식이 과대추정}(60–6000배+)한 값이다. 설계 자체는 이미 $set\_proj\_dim$으로 생존자 $\approx2C_{proj}=20$을
   목표(이것도 $\gg1$이라 $p_{suc}\approx1$). C\_lsh 스윕(≤1.4bit)·C\_proj 스윕(≤1.6bit) 모두 bit-security를
   거의 못 움직였다.
2. **FHE bit-security는 격자(lattice)-bound.** 조합/LSH/projection 비용이 격자 비용 \emph{아래}에 깔려 있어,
   생존자 과다(over-provision)는 사실상 공짜이고 줄여도 최대 $\sim1.6$ bit만 깎인다(n=2¹⁶: $105.0\to103.4$).
   $p_{suc}$는 C_proj로도 1 아래로 안 내려간다(모델 과대추정이 $E[N_{surv}]\ge10^4$ 유지).

## 사장님 원칙은 맞으나, 손잡이가 여기가 아님 — 권장 수정

원칙("$p_{suc}$가 1일 필요 없음, 총비용 최소")은 옳다. 다만 순서가 중요하다:
1. **먼저 `model_E_ntop` 과대추정을 고쳐라.** $q_2$가 평균대입 Jensen($1-(1-\bar p)^R$)이라 과대. 이걸 실측/보정된
   $E[N_{surv}]$(설계 목표 $\approx2C_{proj}$)로 바꿔야 $p_{suc}<1$ 영역이 \emph{보이기}라도 한다. 지금은 공식이
   $10^{12}$를 주어 무슨 짓을 해도 포화로 나온다.
2. **그다음 총비용을 결합 최소화:** $\min$ over $(d,w,r,C_{proj},C_{lsh})$ of $\;\mathrm{work}-\log_2 p_{suc}$,
   $\;p_{suc}=1-\exp(-p_{ncf}E[N_{surv}])$, $p_{suc}<1$ 허용.
3. **그러나 진짜 지배 손잡이는 격자/추측 트레이드오프**(추측 차원 $d$, BKZ $\beta$)이지 생존자 수가 아니다.
   생존자를 줄여 이득 보려면 \emph{먼저 격자 비용이 병목이 되어야} 하는데(예: $d$를 키워 격자를 작게), 현재는
   격자가 병목이라 생존자 튜닝으로는 $\lesssim1.6$ bit밖에 안 준다.

## 한 줄
**E[N_surv]=10¹²는 LSH가 아니라 (R₁ 조합수 × 과대추정 공식) 때문이고, 이를 C_proj로 줄여도 bit-security는
$\le1.6$ bit만 변한다(격자-bound, $p_{suc}$ 계속 포화).** 진짜로 보안 추정을 낮추려면 생존자 수가 아니라
격자/추측 차원 $d$를 건드려야 하며, 그 전에 `model_E_ntop` 과대추정부터 고쳐야 한다.
