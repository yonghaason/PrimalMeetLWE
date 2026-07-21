# Primal Meet-LWE 성공확률 모델 비교 — 컨텍스트 전달 문서

> 목적: "Analyze Compressed, Many, Real model variations" 연구를 다른 AI가 즉시 이어받아
> 심도 있는 피드백·증명·코딩을 보조할 수 있도록, 지금까지의 맥락과 진행 상황을 통합 정리한다.
> 표기는 가독성을 위해 평문 수식으로 적는다. 정식 LaTeX 판본은
> `primal_meet_lwe_model_comparison.tex`(결과)와 `primal_meet_lwe_discussion_summary.tex`(배경)에 있다.

---

## ⚡ 2026-06-26 UPDATE — GOAL.md(event-level 분해) 실험 결과 (`experiments/goal/REPORT.md`)

repeat=2000, seed=2024, 전용 binary `build/meet_lwe_matrix_goal`(원본 미수정). 핵심:

1. **검증된 estimator 후보식:** `Real ≈ 1 − exp(−β·E[N_top])`, β≈0.8. q-scan 33점 + Scan A(q고정 r1변경) +
   Scan B(r1고정 q변경) **전부에서 Real을 오차 ≤0.018로 재현**(대부분 Wilson 95% CI 이내). Compressed는 같은 점에서 −0.36까지 빗나감.
2. **N_top ≈ Poisson** 확정: var/mean≈1.0–1.1, E[N(N−1)]≈E[N]², 약한 양의 over-dispersion.
3. **⚠️ 기존 "bottom ≈ 자동(P[suc|N_top>0]≈1)" 서술은 부정확 — 교정:** `Pr[suc|N=n]=1−(1−β)^n`가 잘 적합되고
   **per-class β≈0.71–0.90 < 1**. n=1에서 성공 ~0.6–0.87. 높은 P[suc|N>0]은 bottom 자동이 아니라
   **N_top이 종종 ≥2라 β가 누적**된 것. (아래 §3·§5의 해당 서술은 이 교정으로 대체.)
4. **오류상쇄 증명:** ablation M1(top만 empirical 보정)이 ~0으로 붕괴 → Compressed가 가끔 맞는 건 model E[N_top]
   과대 × model bottom factor 과소의 **상쇄**. `p_rep^(1)` misallocation 확정(β를 ~1000–4000× 과소).
5. **gap은 r1(p_rep 좌표곱) 지배:** Scan A에서 q 고정·r1만 7→14로 p_rep 4자릿수 붕괴. model E[N_top]은 real과
   무관하게 움직임(구조적으로 깨짐) → **empirical E[N_top]만 Real을 결정**.
6. **q2_model 과대(138–9610×)의 원인 = residual admissibility (stage 분해로 확정):** S_top 스냅샷으로
   candidate→list-included→admissible→dedup을 직접 측정한 결과, list-included≈model(비율 1.00, 33점 전부)이라
   **top_pair_inclusion(list-inclusion, random-subset)은 정확**하고, 과대는 list-included→admissible 붕괴
   (=`p_adm2·p_hash2`, admissibility는 r1-좌표곱이라 r1↑에서 붕괴)에서 발생. admiss≈dedup이라 hash는 병목 아님.
   조건부/무조건부 혼동도 아님(무조건부 두 측정 일치). [`experiments/goal/table6_stage.md`]

전체 표·스크립트·데이터: `experiments/goal/` (REPORT.md, run_goal_decomp.py, analyze_goal.py, ablation.py,
run_goal_scan.py, results/goal/*.csv).

---

## 1. 연구의 핵심 주제 및 목표

**주제.** Primal lattice 위에서의 **Meet-in-the-Middle LWE 공격(May의 Meet-LWE를 primal embedding에 적용)** 의
*성공확률*을 닫힌 형태(closed-form)로 모델링하는 문제. 같은 공격에 대해 4개의 확률 모델이 존재한다:

- **Original** — 현재 `estimator.py`가 쓰는 single-witness exchange-score 근사 (보수적/낮은 추정).
- **Compressed** — scalar 평균을 비선형 함수에 *먼저* 대입하는 mean-field 점추정.
- **Many** — residual에 의존하는 양을 샘플링해 성공확률을 계산한 뒤 *나중에* 평균.
- **Real** — C++ Monte-Carlo로 공격을 **실제로 시뮬레이션**해 얻은 경험적 ground truth.

**최종 목표.**
1. (학술) 어떤 closed-form 모델이 Real을 가장 잘 근사하는지, **왜** 그런지를 구조적으로 규명한다.
2. (기술) `estimator.py`를 현재의 Original 기반에서 **더 정확한 모델(Compressed 또는 그 보정판)** 기반으로 고쳐서,
   주어진 LWE 파라미터의 **bit-security를 정확히** 산정한다.

**현재까지의 직관적 결론(검증됨):** Compressed가 세 closed-form 중 Real에 가장 가깝다. 단,
"항상 Real보다 약간 작다"는 보편 법칙은 아니며, 부호는 두 상반된 오차의 줄다리기로 결정된다(아래 3장).

---

## 2. 주요 배경지식 및 시스템 모델

### 2.1 공격 구조
- **2-level representation 기법.** secret `s`(ternary, Hamming weight `w`)를 두 단계로 분해해 복원한다.
  - **top stage (level 2):** weight-`w2` ternary 후보 리스트 `S_top`을 만들어 near-collision으로 level-1 후보를 합성.
  - **bottom stage (level 1):** level-1 후보 쌍을 LSH 기반 near-collision filter(NCF)로 묶어 최종 `s`를 출력.
- lattice reduction(BKZ, root-Hermite-factor / blocksize β)로 차원 `d`, GSA norm 프로파일을 만든 뒤
  guessing 차원에서 위 MITM을 돈다. 파라미터: `(m, d, h(=w), w0/w1/w2, r0/r1, ell0/ell1, β, q, σ)`.

### 2.2 핵심 객체와 표기
- `R1 = ambiguity(d, w0, w1)`, `R2 = ambiguity(d, w1, w2)` — 각 단계 representation 다중도(ambiguity).
- **class** = target-specific level-1 witness pair. 클래스 수 `K = R1/2`.
- `q2(s*)` = 고정된 level-1 child `s*`가 top stage를 통과해 살아남을 확률 = `Pr[X_top(s*) > 0]`.
- `X_top(s*)` = `s_a - s_b = s*`를 만족하는 top-level rep-pair가 list-inclusion·admissibility·LSH-NCF를
  모두 통과해 `s*`를 출력한 횟수.
- `N_top` = 최종 target `s`에 대해 top stage 이후 살아남은 witness **class 개수** (child 다중도 `X_top`와 다른 객체).
- 확률 인자(level 1 = bottom, level 2 = top):
  - `p_rep^(1)` : level-1 rep-pair가 residual 조건을 만족할 확률 = `r1`개 좌표의 `(min(q_j,2ℓ1)/q_j)·Pr[admissible]` 곱.
    **작은 q(큰 r1)에서 급격히 붕괴**하는 인자(핵심).
  - `p_rep^(2) ≈ (|S_top|/|W2|)·((|S_top|-1)/(|W2|-1))` : top rep-pair 두 원소가 실제 top list에 포함될 확률.
  - `p_adm^(1)`, `p_adm^(2)` : projected-out / residual-box admissibility.
  - `p_hash^(1)`, `p_hash^(2)` : repeated-LSH hash 성공확률, `E[1-(1-p_single)^{R_lsh}]` 형태.

### 2.3 네 모델의 수식 (코드 = ground truth)

두 개의 비선형 집계 함수가 등장한다:
- top 집계 `g`: `1 - (1 - p_rep2·p_adm2·p_ncf2)^{R2}`
- class-union 집계 `h(t) = 1 - (1 - t)^{R1/2}` (오목/concave).

**Original** (single-witness, exchange surrogate — `estimator.py` 현행):
```
P_orig ≈ p_ex,gauss^(1) · p_adm^(1) · p_hash,gauss^(1) · ( (1-e^-3)·p_adm^(2)·p_hash,unif^(2) )^2
```
`p_rep` 기반 many-witness 모델이 아니라 exchange-score 기반 lower-style 근사.

**Compressed** (scalar mean을 먼저 대입):
```
P_top^comp = 1 - (1 - p_rep2·p_adm2·p_ncf2)^{R2}
θ_comp     = p_rep1·p_adm1 · [ 1 - (1 - p_ncf1·(P_top^comp)^2)^2 ]
P_comp     = 1 - (1 - θ_comp)^{R1/2}          ←  h(E[X]) 꼴
```

**Many** (residual-의존 양을 샘플 후 평균):
```
q2(s*)              = 1 - (1 - p_rep2·p_adm2·p_ncf2(s*))^{R2}
θ_many(e,s1,s2)     = p_rep1(e)·p_adm1 · [ 1 - (1 - p_ncf1(e)·q2(s1)·q2(s2))^2 ]
P_many              = E[ 1 - (1 - θ_many)^{R1/2} ]   ←  E[h(X)] 꼴
```

**Real** = C++ 공격 시뮬레이션의 경험적 성공률.

> 핵심: Compressed는 `h(E[X])`, Many는 `E[h(X)]`. `h`가 오목이므로 **Jensen에 의해 항상 Compressed ≥ Many** (1장·3장).

---

## 3. 현재까지의 진행 상황 및 주요 성과

세 핵심 질문(Q1/Q2/Q3)을 실험으로 검증했고, 결과를 `primal_meet_lwe_model_comparison.tex`(7쪽, 컴파일 완료)에 정리.
실험 규모: **9개 config**(`h∈{8,10,12}, w1∈{4,6}, w2∈{2,3,4}, d∈{24,30,36}, m∈{25,30,40}`), **총 99개 (config,q) 점**.

### Q1 — "Compressed가 Real에 더 가까운 건 우연인가?" → **구조적(Jensen)**
- **99/99 점 전부에서 `Many ≤ Compressed`** (100%). 두 모델은 같은 오목식 `h`를 쓰고 평균을 식 앞/뒤에서
  취하는 차이뿐이라 Jensen으로 항상 성립.
- 두 모델 다 작은/중간 q에서 Real **아래** → 큰 쪽 Compressed가 자동으로 더 가까움(**84/99**에서 더 가까움).
- 예외: `tiny`(작은 R1) config에선 두 모델이 정확해져 Compressed가 Real을 살짝 넘기도 함.

### Q1-후속 — "Compressed ≤ Real이 임의 파라미터에서 항상 성립? 증명 가능?" → **아니오, 반례 존재**
- 99점 중 **Compressed < Real 72%, Compressed > Real 28%**. overshoot(28%)는 전부 **포화 영역**
  (큰 q, 작은 r1, 성공확률 0.8~1.0)에 몰리고 크기 작음(≤ +0.08). undershoot는 작은 q에서 −0.38까지.
- **부호 분해:** `Compressed − Real = (I) + (II)`, `K = R1/2`, `A_j = "class j 성공"`:
  - **(I) marginal 항** = class 하나의 성공확률 오차. 부호 = `sign(θ_comp − θ̄_real)`. 이게 곧 Q2의 두 오차 합:
    top "자식 둘 다 생존" 과대추정(↑) + bottom `p_rep^(1)` 과소추정(↓, 작은 q에서 폭발).
  - **(II) 독립 vs 상관 항** = "K개 class 독립 가정" 효과. **부호 항상 ≥ 0 (FKG/Harris로 증명).** class 성공
    사건들은 공유 randomness(같은 오차 `e`, 같은 `S_top`)의 증가함수 → 양의 상관 → `Pr[∪A_j] ≤ 1−(1−θ̄)^K`.
    즉 독립 가정은 **추정치(Compressed)를 Real 위로** 올린다. 단 크기 작음(N_top이 거의 Poisson, 약한 over-dispersion).
- **결론:** Compressed는 lower-bound로 설계된 모델이 아님(설계상 lower bound는 Original). mean-field 점추정이라
  양방향으로 빗나갈 수 있고, "약간 작다"는 비포화 영역에서 (I)이 (II)를 근소하게 이기는 현상일 뿐 보편 법칙 아님.
  **구조적·점근적 경향은 오히려 작은 overshoot**(FKG 때문).

### Q2 — "작은 q에서 Compressed ≪ Real, 원인 event?" → **bottom-stage `p_rep^(1)` misallocation**
- 가설 H1(모델이 top existence 과소추정) **기각**, H2+H3 **지지**.
- 모델은 `E[N_top]`을 **과대**추정(60~6500×): `E_model[N_top]=(R1/2)·(q2_model)^2`이 실제보다 훨씬 큼.
- 동시에 bottom local factor `p_rep1·p_adm1·p_hash1 ≈ 1e-4`를 class마다 곱하는데, 실제로는
  **한 class가 top을 통과하면 bottom은 거의 항상 성공**(`Pr[suc|N_top>0] ≈ 0.74~1.0`).
- 중간/큰 q에선 top 과대·bottom 과소가 상쇄되어 Compressed ≈ Real. **작은 q에선 r1↑로 `p_rep^(1)` 붕괴가 빨라
  상쇄가 깨지며 Compressed ≪ Real.** (예: baseline q=10 → comp 0.0021 vs real 0.107.)

### Q3 — "Real과 Many의 이론적 차이, 수식, 측정 일치?" → **두 단순화로 수식화, 측정과 일치**
- **진실:** `E[N_top] = (R1/2) · q2_single · ρ`. 여기서 `q2_single` = 특정 자식의 실제 top 생존확률,
  `ρ` = 같은 class 두 자식의 conditional partner-survival(상관).
- Many의 단순화:
  - **#1** `ρ → q2_single` (두 자식 독립 가정). 실제론 `s1−s2=s`가 저무게라 `[Ms1]≈[Ms2]` → 강한 양의 상관.
    크기 = correlation boost `ρ/q2_single` = O(10)(tiny) ~ O(10^3)(h8w16).
  - **#2** `q2_single → q2_model` (random-subset 휴리스틱 과대추정).
- **검증:** 항등식 `q2_single·ρ = E[N_top]/(R1/2)`이 상대오차 **< 1e-4**로 성립.
  `N_top ≈ Poisson` 확인 → **`Real ≈ (1 − e^{−E[N_top]}) · Pr[suc|N_top>0]`** 가 전 q 구간에서 일치.

### 구축된 인프라 (재현용)
- 계측 C++ 바이너리 `build/meet_lwe_matrix_instr` — `experiments/exec/meet_lwe_matrix.cpp`에
  `q2`, `ρ`, `E[N_top]`, bottom-factor, `Pr[suc|N_top>0]` 출력 추가.
- 드라이버/분석: `experiments/run_sweep.py`, `run_decomp.py`, `analyze_q1.py`, `analyze_decomp.py`, `make_tables.py`.
- 원자료: `experiments/results/sweep_*.csv`, `decomp_*.csv`.
- `estimator/estimator.py` 구조 파악 완료: `attach_model_estimates()`(line 67)가
  **Original / Many / Posterior** 3개 모델 확률을 산출. **Compressed는 아직 없음** — 추가 지점.

---

## 4. 주요 제약 조건 및 방법론

1. **Real 측정의 근본 제약.** Real은 공격을 실제로 돌려야 얻어진다 → `q = 10~50` 수준의 **작은 파라미터**에서만
   측정 가능. **실제 암호 파라미터에서의 Real은 직접 측정 불가**(공격이 현실 시간 내 안 끝남). 결론은 외삽이 필요.
2. **estimator는 deterministic/closed-form 지향.** Monte-Carlo는 최소화한다. Compressed는 `p_hash`만 MC이며,
   이는 좌표별 1D 적분으로 **완전 MC-free closed-form 전환 가능**(아래 6장 A). Many는 residual 샘플링이 본질이라 불가.
3. **보안 추정의 방향성(중요).** 모델이 Real을 **과소추정**하면 `1/p`가 커져 **bit-security를 과대평가**
   (낙관적=위험한 방향). Compressed는 비포화 레짐에서 Real을 과소추정하므로, 그대로 쓰면 보안을 몇 bit 부풀릴 수 있음.
   안전을 위해 보수적 보정이 바람직.
4. **검증 일관성 체크를 항상 동반.** 예: 항등식 `q2_single·ρ = E[N_top]/(R1/2)`, Poisson `Pr[N_top>0]≈1−e^{−E[N_top]}`.
   숫자 주장은 완성된 CSV에서만(추정값으로 표 채우지 않기).
5. **문서/소통 스타일.** 문서는 한국어. 채팅 답변에서는 raw LaTeX(`$...$`, `\underbrace`) 대신 읽기 쉬운 평문 수식.

---

## 5. 현재 직면한 한계점 및 미해결 과제

1. **실제 암호 레짐으로의 외삽 미검증.** 메커니즘(r1↑ → `p_rep^(1)` 붕괴 → Compressed 무너짐)은 옮겨갈 것으로
   보이나, **gap의 크기**는 큰 파라미터에서 검증되지 않음. 실제 타깃에서 calibration이 고르는 `r1`이 gap 곡선의
   어디에 떨어지는지가 핵심 미지수.
2. **보정 closed-form 미완.** Q2/Q3에서 구조를 알았으므로, raw Compressed 대신
   `Real ≈ 1 − exp(−E[N_top])` 형태의 보정식(bottom의 잘못 곱한 `p_rep` 제거 + "top 통과 시 bottom≈1" 반영 +
   top은 ρ 보정)을 설계·검증해야 함. 아직 식 확정·검증 안 됨.
3. **FKG 전제의 직접 검증 부재.** (II) 항의 "class 성공사건 양의 상관(positive association)" 전제는 cross-class
   동시 생존을 직접 계측하면 더 엄밀히 확인 가능하나 아직 안 함. (간접적으로 N_top over-dispersion으로만 확인.)
4. **estimator 미반영.** `attach_model_estimates`에 Compressed(또는 보정식)가 아직 구현되지 않음.

---

## 6. 새로운 AI에게 요청하는 구체적 작업 (Action Items)

> 우선순위 순. A/B는 즉시 착수 가능, C/D는 분석·증명.

**A. (코딩, 최우선) `estimator.py`에 Compressed 모델을 closed-form으로 추가.**
- `estimator/estimator.py`의 `attach_model_estimates()`(line 67~)에 `log_p_suc_compressed_model`을 산출하도록 추가.
  재료는 이미 그 함수 안에 거의 다 있음(`R1, R2, p_rep_mean_1, p_adm_1/2, top_pair_inclusion, p_hash_2, ...`).
  2.3절 Compressed 수식(`P_top^comp → θ_comp → P_comp`) 그대로 구현.
- **핵심 서브태스크:** 현재 Many가 의존하는 `p_hash`(좌표별 residual MC `sample_p_hash_probs`)를
  **좌표별 1D 적분으로 대체해 MC 제거.** 좌표 독립성에서
  `p_hash = 1 − Σ_{j=0}^{R_lsh} C(R_lsh,j)(−1)^j ∏_k E[X_k^j]`, `X_k=(1−|e_k|/b_k)_+`.
  각 `E[X_k^j]`는 1D 적분(uniform=해석해, Gaussian=erf/부분적률 또는 값싼 1D 수치적분). `R_lsh`가 작아 항 수도 적음.

**B. (코딩+검증) 보정 closed-form 모델 설계 및 작은 파라미터에서 검증.**
- `Real ≈ (1 − e^{−E[N_top]}) · Pr[suc|N_top>0]` 를 출발점으로, `E[N_top]`을 closed-form으로 표현하고
  (top 과대추정 보정 = ρ 도입/`q2_model→q2_single` 보정), `Pr[suc|N_top>0]≈1`로 두는 보정식을 유도.
- `experiments/results/decomp_*.csv`(이미 `q2_single, ρ, E[N_top], Pr[suc|N_top>0]` 측정값 보유)에 맞춰
  보정식이 Real을 추종하는지 검증. 목표: estimator에 넣을 **MC-free + Real-추종** 단일 식.

**C. (분석) 실제 타깃 LWE 파라미터에서의 gap 정량화.**
- 구체적 `(n, q, σ, h, β/rhf, t)`가 주어졌을 때 calibration이 고르는 `r1`을 계산하고, 그 점이 측정된 gap 곡선
  (포화 vs 비포화)의 어디에 떨어지는지 판정 → "이 레짐에서 Compressed가 Real을 몇 bit 부풀리나" 추정.

**D. (증명, 선택) 이론 엄밀화.**
- (II) 항의 FKG positive-association 전제를 cross-class 동시생존 계측으로 직접 확인.
- "Compressed ≤ Real"의 반례 영역(포화)에서 overshoot 크기의 점근 bound, 또는
  "θ가 정확하면 Real ≤ Compressed"(FKG 방향)의 정식 진술·증명.

---

### 부록: 빠른 시작용 파일 맵
- 배경 이론·기호·모델 정의: `primal_meet_lwe_discussion_summary.tex`
- Q1/Q2/Q3 결과·표·증명: `primal_meet_lwe_model_comparison.tex` (7쪽)
- 공격 구현(계측본): `experiments/exec/meet_lwe_matrix.cpp` → `build/meet_lwe_matrix_instr`
- 측정 데이터: `experiments/results/{sweep,decomp}_*.csv`
- 고칠 대상: `estimator/estimator.py` (`attach_model_estimates`, line 67)
