# $p_{ncf}^{(1)}$의 세 가지 문제 — 정리, 코드 증거, 실제 계산식

표기: 이하 $(1)$ 윗첨자 생략. $s_1,s_2\in\tilde S_1$, $s=s_1-s_2$. bottom residual
$d=[Ms_1]-[Ms_2]=[Ms]\approx e$ (실제 LWE 오차). 두 사건:
- $A(d)$ = admissibility(near-collision 수용): $\prod_j \mathbf 1[\,|d_j|\le \ell^{(1)}\,]$
- $H(d)$ = LSH hash 성공: $1-(1-C(d))^{R_{\mathrm{lsh}}}$, $C(d)=\prod_j(1-|d_j|/b_j)_+$

목표 사건 = "이 class가 bottom에서 $s$를 출력". 모델은 이것을 $p_{adm}\cdot p_{hash}$로 둠.

---

## 1. 실제로 어떤 식으로 계산했나 (= 어디서 곱했나)

### (A) `estimator.py` — bit-security를 내는 본 추정기
| 무엇 | 코드 | 식 |
|---|---|---|
| class 개수 | [estimator.py:88-90](../../estimator/estimator.py#L88) | `R1=ambiguity(d,w0,w1)`, `level1_pair_count = R1//2` |
| $p_{adm}$ | [estimator.py:92-94](../../estimator/estimator.py#L92) | `p_adm_1 = ∏_i prob_admissible_gaussian(GSnorm[-r0+i], stddev)` — 좌표별 **주변(marginal)** 확률의 곱 |
| $p_{hash}$ | [estimator.py:107](../../estimator/estimator.py#L107) | `p_hash_1 = lookup_gaussian_exchange(r0)` — 미리 계산된 hash 충돌 lookup(집계값) |
| **결합** | [estimator.py:417](../../estimator/estimator.py#L417) | **`p_ncf = p_hash * p_adm`** ← 그냥 곱 |
| 본 모델 | [estimator.py:110](../../estimator/estimator.py#L110),[:125](../../estimator/estimator.py#L125) | `... * p_adm_1 * p_hash_1 * ...` ← 역시 두 주변값의 곱 |
| 최종 | [estimator.py:123-126](../../estimator/estimator.py#L123) | `many_witness_success(R1//2, p_rep·p_adm_1·p_hash_1·(...)²)` $=1-(1-\theta)^{R_1/2}$ |

핵심: $p_{adm}$은 **전체 가우시안 $e$-분포 위에서 좌표별로 평균낸 곱**, $p_{hash}$는 **따로 집계한 lookup**.
이 둘을 단순히 곱한다(`p_hash * p_adm`). → **$E[A]\cdot E[H]$** 형태.

### (B) `meet_lwe_matrix.cpp` — 시뮬레이터 안의 해석(theory) 예측
| 코드 | 식 |
|---|---|
| [meet_lwe_matrix.cpp:308-310](../../experiments/exec/meet_lwe_matrix.cpp#L308) | `p_ncf_1 = many_witness_success(R_lsh_1, p_hash_single_1)` $=1-(1-p_c)^{R_{lsh}}$ |
| [meet_lwe_matrix.cpp:324](../../experiments/exec/meet_lwe_matrix.cpp#L324) | `theta = p_rep · p_adm_1 · many_witness_success(2, p_ncf_1·q2_left·q2_right)` |

여기서도 `p_adm_1 · (…p_ncf_1…)` = admissibility와 hash를 **곱**(독립 가정). 줄324의
`many_witness_success(2,·)` $=1-(1-x)^2$는 **두 자식(child)의 top-생존**에 대한 union이지,
대칭 방향(residual)의 union이 아니다.

### (C) `meet_lwe_matrix.cpp` — 실제 공격을 돌리는 ground-truth (왜 실측이 더 높은가)
[meet_lwe_matrix.cpp:46-53](../../experiments/exec/meet_lwe_matrix.cpp#L46):
```cpp
pair<secret,secret> canonical_target_class_pair(left, right){
  pair direct{left, right};
  pair symmetric{negate_secret(right), negate_secret(left)};
  return min(direct, symmetric);          // (s1,s2) ≡ (−s2,−s1) 를 한 class로
}
```
실제 run은 class를 $R_1/2$로 dedupe하지만 survivor list엔 **두 ordering이 물리적으로 다 존재**한다.
그래서 bottom 탐색은 대칭 두 번의 기회를 갖고, within-class 상관·top-조건부도 데이터에 자동 반영된다.
→ 그래서 **실측 $\hat p_{ncf}\approx0.82$ > 공식 $p_{adm}p_{hash}\approx0.43$**.

---

## 2. 세 가지 문제 (다듬은 서술) + "반영 안 됨" 증거 + 측정 배율

### 문제 1 — $p_{adm}$과 $p_{hash}$를 독립으로 곱했다
$A(d)$와 $H(d)$는 **둘 다 $|d|$(=$|e|$)가 작을수록 커지는 같은 $d$의 단조함수**라 양의 상관이다.
모델은 $E[A]\cdot E[H]$로 따로 평균낸 뒤 곱했지만 옳은 값은 $E[A\cdot H]$이다 ($E[AH]\ge E[A]E[H]$).
- **반영 안 됨 증거:** `p_ncf = p_hash * p_adm` ([estimator.py:417](../../estimator/estimator.py#L417));
  C++ theory도 `p_adm_1 · …` ([:324](../../experiments/exec/meet_lwe_matrix.cpp#L324)).
- **문서도 인정:** poisson_model.tex(H2, line 114) "within-pair 상관(adm,coll이 같은 $e$의 단조함수)으로
  marginal 곱보다 $1.2$–$2.3\times$ 커짐은 확인."
- **측정 배율:** $E[AH]/(E[A]E[H]) = $ **×1.54** (전체 geo-mean).

### 문제 2 — $s_1,s_2$가 uniform이 아닌데 전체 공간에서 평균냈다 (top-조건부 누락)
우리가 다루는 $(s_1,s_2)$는 이미 **top 필터를 통과**해 살아남은 것 → $[Ms]\approx e$가 작은 쪽으로 치우친
표본이다. 따라서 $d$도 더 작고 $A,H$가 더 크다. 모델은 $p_{adm}$을 **전체 가우시안 위 주변확률**
(`prob_admissible_gaussian(GSnorm[i], stddev)`)로 계산해 이 조건부 치우침을 버린다.
- **반영 안 됨 증거:** `prob_admissible_gaussian(GSnorm[-r0+i], stddev)`는 무조건부 분포
  ([estimator.py:94](../../estimator/estimator.py#L94)); poisson_model.tex (2b, line 105) "일단 독립을 가정."
- **측정 배율:** $E[AH\mid \text{top}]/E[AH] = $ **×1.28**.

### 문제 3 — 대칭 쌍 $(-s_2,-s_1)$의 두 번째 기회를 빼먹었다
$(s_1,s_2)$와 $(-s_2,-s_1)$는 같은 $s$를 만든다. residual $d$는 둘이 동일하므로 $A(d)$는 공유되지만,
bottom hash는 $y_i=[Ms_i]$의 **절대 위치**에 걸리는 box 경계가 두 ordering에서 달라 **충돌 시도가 두 번**
생긴다. 즉 class 성공은 한 방향 $AH$가 아니라 두 방향의 **union**이어야 한다.
- **R_1/2 질문에 대한 답:** poisson_model.tex(line 44,58,61)와 estimator.py(line 90)는 대칭을
  **개수 절반**($R_1/2$ class)으로만 반영했다. 그러나 그 절반은 단순 **중복 제거**일 뿐이고,
  거기에 따라와야 할 **per-class 성공의 union(두 방향)** 은 반영하지 않았다.
  $R_1/2$로 세면서 per-class를 한 방향 $p_{adm}p_{hash}$로 두면 오히려 **과소**가 된다.
  올바른 짝: $R_1/2$ class × $[\,1-(1-AH)^2\,]$.
- **반영 안 됨 증거:** `p_ncf = p_hash*p_adm`은 한 방향 값 ([estimator.py:417](../../estimator/estimator.py#L417));
  union을 취하는 코드가 없다. ground-truth만 `min(direct,symmetric)`으로 두 방향을 물리적으로 보유
  ([meet_lwe_matrix.cpp:52](../../experiments/exec/meet_lwe_matrix.cpp#L52)).
- **측정 배율:** $E[\text{union}]/E[AH\mid top] = $ **×1.10** (모델 $1-(1-AH)^2$; $A$ 공유로 약간 상한).

---

## 3. 사다리 (0.43 → 0.82): 세 효과를 순서대로 곱하면 실측과 일치

| 단계 | 값 | 배율 | 고친 문제 |
|---|--:|--:|---|
| $E[A]\cdot E[H]$ (모델) | 0.43 | — | 출발 |
| $E[A\cdot H]$ | 0.59 | ×1.54 | 문제 1 (독립→상관) |
| $E[A\cdot H\mid \text{top}]$ | 0.74 | ×1.28 | 문제 2 (top-조건부) |
| $E[\text{두 방향 union}]$ | **0.82** | ×1.10 | 문제 3 (대칭 union) |
| 실측 $\hat p_{ncf}$ | **0.82** | ✓ | — |

전체 9 config × 11 q = 99점에서 $E[\text{union}]$ vs 실측 $\hat p_{ncf}$: 평균 |차| **0.013**, 최대 0.090.
원자료 `experiments/results/goal/pnc1_decomposition.csv`.

**한 줄:** 실제 코드는 $p_{ncf}=p_{adm}\cdot p_{hash}$ — 한 방향의, 무조건부의, 독립 가정 곱. 세 보정
(상관 ×1.54 · top-조건부 ×1.28 · 대칭 union ×1.10)을 넣으면 0.43이 0.82가 되어 시뮬레이션과 맞는다.
