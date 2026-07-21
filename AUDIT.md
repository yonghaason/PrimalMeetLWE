# 연구 감사(Audit): Compressed / Many / Real 모델

태그 범례: **[정의상 항등식]** · **[엄밀한 정리]** · **[가정하의 정리]** · **[휴리스틱]** · **[실험적 관측]** · **[아직 미검증인 추측]**

데이터 출처: `experiments/results/decomp_{tiny,baseline,h8w16,w2hi}.csv` (계측 binary, `repeat=300`, `seed=2024`,
`run_decomp.py:29,31`), `experiments/results/sweep_*.csv` (9개 config, 각 11점, `repeat=200`, `seed=12345`,
`run_sweep.py:76,78`). 계측 코드는 `experiments/exec/meet_lwe_matrix.cpp`. estimator는 `estimator/estimator.py`.

> 95% CI는 모두 Wald: 성공확률 p̂, trial 수 N에 대해 반폭 `1.96·sqrt(p̂(1−p̂)/N)`. decomp N=300, sweep N=200.

---

## 1. 객체·확률 정의 (시행 단위 / 조건부 / 랜덤성 / 코드 변수)

| 객체 | 정의 | 시행 단위 / 조건 / 랜덤성 | 코드 변수 |
|---|---|---|---|
| **representation** | target `s`를 두 child의 차 `s = x − (x−s)`로 쓰는 한 가지 분해 | 시행 단위 = "한 rep pair" | level별 ambiguity `R[i]` |
| **symmetric representation pair** | `(a, a−s)` 와 그 음수상 `(s−a, −a)`는 같은 class | 두 ordered rep ↔ 1 class | `canonical_target_class_pair` (`:46–53`) |
| **child** | rep pair의 한 원소 `x` (weight `w1`), partner `x−s` | 단위 = top-survivor 하나 | `count_target_child_survival` (`:83–100`) |
| **class** | symmetric로 묶인 target-witness pair `{a, a−s}` | 평균 취하는 단위 (K개) | `count_target_level1_classes` (`:55–67`) |
| **path** | child가 top stage(list inclusion·admissibility·LSH-NCF)를 통과해 `S_top`에 남는 경로 | 조건부 사건 | `top_level_survivors` (`:1004`) |
| **p_rep** = `p_rep^(1)` | bottom rep가 residual box 통과: `∏_{j≤r1} (min(q_j,2ℓ1)/q_j)·Pr[e_j admissible]` | residual `e`에 의존하는 랜덤량(Many) / 평균(Compressed) | `p_rep[1]` (`:786`), 샘플판 `:301–306` |
| **p′** | "이미 top 통과한 child가 추가로 만족해야 할 잔여 인자" (아래 §4에서 정밀화) | 조건부 | — (toy 기호, §3·§4) |
| **q2_single** | 특정 child 하나가 top stage를 통과할 실제 확률 = `Pr[X_top(s*)>0]` | child 단위 평균, 랜덤성 = `(e, S_top, LSH)` | `emp_q2_single` (`:1162`) |
| **rho** | 한 child가 살아남았을 때 **partner도** 살아남을 조건부 확률 | 조건부확률 (§7) | `emp_rho` (`:1164`) |
| **N_top** | target `s`에 대해 top stage 후 살아남은 witness **class 수** | run 단위 정수 RV | `top_target_class_count` (`:984`) |
| **R1** | level-1 ambiguity `ambiguity(d,w0,w1)` | 상수 | `R[1]` (`:566`) |
| **K = R1/2** | symmetric 보정 후 독립 class 수 | 평균 단위 (§5) | `level1_pair_count = R[1]/2` (`:775,1156`) |

---

## 2. 공유 랜덤성 Z와 Real의 정확한 사건식, 세 근사의 유도

**공유 랜덤성** `Z = (e, S_top, H)`:
- `e` = guessing 좌표의 LWE residual error (Gaussian σ),
- `S_top` = top-level list 샘플링 (weight-`w2` ternary에서 추출),
- `H` = LSH hash 함수 randomness (level 1, 2의 repeated hash).

**Real (정확식).** class `j∈{1..K}`의 성공사건을 `A_j(Z)`라 하면 — `A_j` = "class j의 두 child가 모두 `S_top`에
들어가고(top), 그 둘이 bottom NCF로 묶여 `s`를 출력(bottom)":
```
P_real = E_Z[ 1{ ∪_{j=1}^{K} A_j(Z) } ] = Pr_Z[ ∃ j: A_j(Z) ]
```
**[정의상 항등식]** — 이것은 모델이 아니라 공격 성공의 정의. 코드의 `real` 열(`:1188`, `real_success`)이 이 값의
Monte-Carlo 추정(N=repeat).

세 모델은 이 정확식에서 **서로 다른 단순화**로 유도된다 (각 화살표가 어떤 가정인지 명시):

- **Original** **[휴리스틱]**: `A_j`를 single-witness exchange-score surrogate로 대체. `p_rep`-기반 many-witness
  구조를 버리고 `p_ex,gauss·p_adm·p_hash,gauss·((1−e^−3)·p_adm2·p_hash,unif)²` 사용
  (`discussion_summary.tex` §Original; `estimator.py:106–110`). Real과 직접 연결고리 없음 → 보수적 surrogate.
- **Compressed** **[휴리스틱 + 가정]**: (a) `A_j`들을 **독립**으로 가정 → `P_real ≈ 1−∏_j(1−θ_j) = 1−(1−θ̄)^K`
  (FKG 위반, §6·§7), (b) `θ_j`를 **평균 입력**으로 계산한 단일 `θ_comp`로 대체 (mean-field).
  `θ_comp = p_rep1·p_adm1·[1−(1−p_hash1·(q2_model)²)²]`, `P_comp = 1−(1−θ_comp)^K` (`:794–797`).
- **Many** **[휴리스틱 + 가정]**: 독립 가정 (a)는 동일하나, `θ_j(e,s1,s2)`를 **residual `e`마다 샘플링**해
  먼저 `h(θ)`를 만들고 나중에 평균. `P_many = E_e[1−(1−θ_many(e))^K]` (`:323–327`).
  즉 Compressed의 mean-field만 풀고 class 독립은 유지.

**요점** **[실험적 관측]**: Original·Compressed·Many 모두 **class 독립 가정 (a)** 를 공유한다. Real만 `Z`를 통한
class 간 상관을 가진다. 셋의 차이는 (b) 평균을 어디서 취하느냐(§6)와 single-witness냐(Original)일 뿐.

---

## 3. Expr1 vs Expr2가 코드의 어느 계산인가

- **Expr1** `E[1−(1−p_rep)^R]·p′` ↔ "bottom 생존 union을 먼저 묶고, 잔여 인자를 **한 번** 곱함".
- **Expr2** `E[1−(1−p_rep·p′)^R]` ↔ "각 rep가 bottom·잔여를 **동시에** 통과(R번 독립)".

**판정** **[휴리스틱 / toy abstraction]**: 이 두 식은 **실제 코드의 어떤 두 모델에도 1:1로 대응하지 않는다.**
- 실제 Compressed(`:794–797`)는 `θ_comp = p_rep1·p_adm1·[1−(1−p_hash1·q2²)²]` 형태로, `p_rep`를 union **밖**에서
  곱하지만(Expr1 계열) 잔여부는 단순 `·p′`가 아니라 중첩 `1−(1−·)²` 구조다.
- 실제 Real/Many는 child가 path를 통과(top)한 **뒤** bottom이 거의 자동(§4·§10)이라, "rep마다 p′ 독립"(Expr2)도
  정확하지 않다(상관 ρ 존재).
- 따라서 **Expr1→Expr2는 정확한 Original→Compressed 변환이 아니라**, "잔여 인자를 union 안/밖 어디에 두는가"를
  보여주는 **설명용 toy**다. 단, 부등식 방향은 엄밀하다:

**[엄밀한 정리]** 고정 `e`에서 `p,p′∈[0,1]`, 정수 `R≥1`이면 `1−(1−p·p′)^R ≥ [1−(1−p)^R]·p′`.
(R=2: 차 = `p²p′(1−p′) ≥ 0`. 일반 R은 `p′`에 대한 볼록성+경계값으로.) → **Expr2 ≥ Expr1**, 등호는 R=1.

---

## 4. p′의 정확한 조건부확률 정의와 p_rep와의 중복 여부

코드 구조(`θ` 합성, `:794–797` / `:323–324`)를 보면 class 성공 `θ`는 다음으로 분해된다:
```
θ = p_rep^(1) · p_adm^(1) · [ 1 − (1 − p_hash^(1) · q2(s1) · q2(s2))^2 ]
        └── bottom ──┘     └──────────── top(두 child 공동 생존)+bottom hash ─────────┘
```
**p′의 정확한 정의** **[정의상 항등식]** (이 연구에서 쓰는 의미로): `p′ := Pr[class 성공 | 두 child가 이미 top 통과]`.
즉 `θ = (top 통과 확률) × p′` 로 본다면:
- **포함되는 것**: bottom admissibility `p_adm^(1)`, bottom NCF hash `p_hash^(1)`, 그리고 (해석에 따라) bottom rep
  생존 `p_rep^(1)`.
- **포함되지 않는 것**: top child 하나의 생존(`q2_single`)과 두 child 공동 생존은 **p′가 아니라 "top 통과" 쪽**.

**p_rep와의 중복** **[실험적 관측 / 주의]**: 핵심 audit 포인트. 모델은 `p_rep^(1)`을 **class마다 곱하지만**, 측정상
`Pr[suc | N_top>0] = success_given_top_pos`는 **0.66–1.00** (`decomp` 전체, mean 0.903; `:1131`, CSV 열
`success_given_top_pos`). 즉 "top 통과 후 bottom"은 거의 자동이라 `p_rep`를 다시 곱하면 **이중 페널티(misallocation)**.
→ p′는 "top 통과 후 잔여"로 정의하면 `≈ success_given_top_pos ≈ 0.74–1.0`이고, 여기에 `p_rep^(1)`(작은 q에서 ~1e−4)을
또 곱하는 현재 모델은 p′를 과소평가한다. **p_rep는 p′와 개념상 겹치며(둘 다 bottom), 모델은 이를 중복 계상한다.**

---

## 5. 논문 R vs 코드 R/2 (대칭 representation)

**R/2의 이유** **[엄밀한 정리]**: target witness class `{a, a−s}`는 negation 대칭
`(a, a−s) ↦ (s−a, −a)` 하에 불변(둘의 차가 모두 `s`). `canonical_target_class_pair`(`:50–52`)가 `min(direct, symmetric)`로
이 둘을 한 canonical pair로 묶는다. 따라서 `R1`개의 **ordered** rep는 `R1/2`개의 **distinct class**가 된다.

| 객체 | 기호 | 코드 값 | 사용처 |
|---|---|---|---|
| level-1 ordered ambiguity | R1 | `R[1]=ambiguity(d,w0,w1)` (`:566`) | `q2_single` 정규화 분모 `R[1]` (`:1162`) |
| level-1 class 수 | K=R1/2 | `level1_pair_count=R[1]/2` (`:775,1156`) | Compressed/Many 지수, `model_Ntop` (`:792`) |
| level-2 ambiguity | R2 | `R[2]=ambiguity(d,w1,w2)` (`:566`) | top `q2_model` 지수 (`:787`), **반으로 안 나눔** |

- estimator도 동일: `level1_pair_count = max(1, R1//2)` (`estimator.py:90`), top은 `R2` 그대로 (`estimator.py:89`).
- **주의** **[아직 미검증인 추측]**: R2를 반으로 나누지 않는 것이 top에서도 정당한지(top child에 대칭이 없는지)는
  코드 관행일 뿐 본 audit에서 증명하지 않음. 논문 본문의 `R` 표기와 코드 `R/2`의 1:1 대조표는 위가 전부.

---

## 6. Compressed ≥ Many: 실제 구현 수식 기준 검증

**개념 수준 (discussion_summary 수식)** **[가정하의 정리]**: 동일한 `θ(e)`에 대해
`h(t)=1−(1−t)^K`는 오목. Compressed `= h(E_e[θ])`, Many `= E_e[h(θ)]`. Jensen → `h(E[θ]) ≥ E[h(θ)]` →
**Compressed ≥ Many**. 여기서 `X = θ(e,s1,s2)`.

**구현 수준 검증 — 숨은 "곱의 평균 vs 평균의 곱"이 있다** **[가정하의 정리, 단 추가 gap 존재]**:
실제 코드에서 Compressed의 `θ_comp`는 `E_e[θ]`가 **아니다**. `θ_comp`는 평균 입력으로 만든 점값:
- `p_rep1_mean = p_rep[1]` (`:786`, 결정적) vs Many는 `p_rep(e)` 샘플 (`:301–306`),
- `q2_model = 1−(1−top_single)^{R2}` (`:787`, 결정적) vs Many는 `q2_left·q2_right` (독립 샘플, `:318–321`),
- 따라서 `θ_comp = f(평균입력)`, Many 내부는 `E_e[h(f(e))]`.

즉 `Compressed ≥ Many`는 **두 단계**를 요구한다:
1. `E_e[h(θ)] ≤ h(E_e[θ])` — h 오목, **[엄밀]**.
2. `h(E_e[θ]) ≤ h(θ_comp)` ⟺ `E_e[θ] ≤ θ_comp = f(평균입력)` — `f`가 `q2_left·q2_right` 등 **곱**을 포함하므로
   `f(평균) = (E q2)²` vs `E[q2²]`처럼 **추가 Jensen/곱의평균 항**이 숨어 있다. 이 단계는 부호가 자동이 아님.

**판정**: "Compressed=h(E[X]), Many=E[h(X)] 단일 Jensen"은 **개념 모델에선 정리, 실제 구현에선 추가 가정**(위 2)이
필요하다. 다만 경험적으로 **99/99 점에서 `comp ≥ many`** 성립 (`sweep_*.csv`, comp·many 열, 동률 포함) →
**[실험적 관측]**으로는 견고. **엄밀한 보편 정리로는 미증명** → **[아직 미검증인 추측]** (구현 수식 기준).

---

## 7. rho: 조건부확률인가 correlation ratio인가, within vs cross class

**[정의상 항등식]** `emp_rho` (`:1164`) `= left_child_partner_sum / left_child_survivor_sum`
`= P[partner child 생존 | 이 child 생존]` — **조건부확률**이지 Pearson correlation이나 ratio가 아니다.
(독립이면 `rho = q2_single`; 측정값 `rho ≫ q2_single` → 양의 의존.)

**구분** **[실험적 관측]**:
- **within-class child correlation** (= `rho`): 한 class의 두 child `s1, s2`는 `s1−s2 = s` (저무게)라
  `[M s1] ≈ [M s2]` → 강한 양의 상관. 측정 `rho/q2_single`: **tiny 4–12, baseline 172–580, h8w16 565–2964**
  (decomp `emp_rho`/`emp_q2_single`). 이것이 Q3 단순화 #1이 버리는 양.
- **cross-class correlation** (서로 다른 class `A_i, A_j`의 상관): §6의 class 독립 가정 (a)가 버리는 양.
  본 audit에서 **직접 측정 안 함** → `N_top`의 Poisson 적합(§9, over-dispersion ≈ 0)으로 **간접적으로 약함**을
  추정할 뿐 → **[아직 미검증인 추측]**. (within과 cross는 별개 객체이며 혼동 금지.)

---

## 8. q2_single·rho = E[N_top]/K — 독립 검증인가 정의상 항등식인가

**측정 pseudocode**:
```
# per run (반복 300회 누적), top stage 후 survivor 집합 top_level_survivors 에 대해:
for x in survivors:                                   # count_target_child_survival (:92-99)
    if wt(x)==w1 and wt(x-s)==w1:
        left_child_survivors += 1
        if (x-s) in survivors: left_child_partner_survivors += 1
N_top_count = |{ canonical(x, x-s) : x,(x-s) in survivors }|   # count_target_level1_classes (:59-66)
# 집계 (:1162-1165, 1157-1158):
emp_q2_single = Σ left_child_survivors / (repeat · R1)
emp_rho       = Σ left_child_partner_survivors / Σ left_child_survivors
emp_class_both_from_Ntop = (Σ N_top_count / repeat) / (R1/2)
```
CSV 열: `emp_q2_single`, `emp_rho`, `emp_class_both_from_Ntop`, `top_target_class_mean`.

**대수적으로**: `emp_q2_single·emp_rho = Σ left_child_partner_survivors /(repeat·R1)`,
`emp_class_both_from_Ntop = 2·Σ N_top_count /(repeat·R1)`. 두 식이 같으려면
`Σ left_child_partner_survivors = 2·Σ N_top_count` — 이는 negation 대칭(§5)으로 각 class가 2개 ordered child로
세어지기 때문에 **구조적으로 성립**.

**판정** **[정의상 항등식]**: `q2_single·rho = E[N_top]/K`는 **독립 검증이 아니라 정의상(구조적) 항등식**이다.
측정 relerr `|prod − Ntop/K| / (Ntop/K)`: 전 행 **6e−6 ~ 6e−6 (max 5.8e−6, decomp 42행)** — 본질상 0,
잔차는 CSV 6자리 반올림. **이 일치가 검증하는 것은 "계측이 N_top을 두 경로로 일관되게 센다"(self-consistency)뿐,
어떤 모델 가정(독립/Poisson)도 검증하지 않는다.**

---

## 9. N_top의 Poisson 적합도와 FKG 확률공간

**측정된 통계** **[실험적 관측]** (decomp, N=300):
- mean = `top_target_class_mean`, `P0` 대응 = `1 − top_target_class_posfrac`,
  Poisson 예측 `1−e^{−mean} = top_target_class_poisson`.
- 잔차 `posfrac − (1−e^{−mean})`: 42행에 대해 **mean = −0.0074, sd = 0.0176, 범위 [−0.043, +0.047]**.
  P0의 Wald CI 반폭(p≈0.3,N=300) ≈ **0.052**. → 잔차가 1 CI 이내 = **mean·P0 수준에서 Poisson과 일관**, 부호는
  약한 음수(posfrac가 약간 작음 = 매우 약한 over-dispersion → 약한 양의 cross-class 상관과 부합).

**[아직 미검증인 추측]** — **variance, factorial moment, pairwise covariance는 측정하지 않았다.** 계측은 `N_top`의
1차 모멘트(mean)와 `1{N_top>0}`(posfrac)만 누적한다(`:985,992–994`). 따라서 "N_top ~ Poisson"은 **mean↔P0
일치라는 1.5개 제약으로만 검증**된 것이고, 분산/2차 모멘트 기반 완전 검정은 미수행. 완전 검증하려면 per-run
`N_top` 값의 히스토그램(분산·Var/mean·empirical factorial moment)과 class쌍 공분산 계측 추가 필요.

**FKG/Harris 확률공간** **[가정하의 정리]**: 적용 가능한 공간은 `Z=(e, S_top, H)`의 곱공간에 **각 좌표가
부분순서를 갖는 distributive lattice** 구조를 줄 때. class 성공 `A_j`가 `Z`의 **단조(increasing) 사건**이고
`Z`의 성분들이 **양으로 연관(positively associated)**이면 FKG로 `Pr[∩ A_j^c] ≥ ∏Pr[A_j^c]` →
`P_real ≤ 1−(1−θ̄)^K`. **단, `S_top` 샘플링(without-replacement)과 LSH bucket은 음의 연관을 줄 수도 있어
단조·FKG 전제가 자동 성립하지 않는다** → 전제 자체가 **미검증**. (§7 cross-class 상관 직접 측정으로 확인해야 함.)

---

## 10. Pr[success | N_top = n]의 n별 구조

**[아직 미검증인 추측]** — **현재 데이터로 답할 수 없다.** 계측은 `Pr[suc | N_top>0]`의 **집계값 하나만**
(`success_given_top_pos`, `:1131`) 저장하고 **n별로 분해하지 않는다**(`:992–994`는 `>0` 여부만 분기).
- 관측된 집계값: **0.657–1.000 (mean 0.903)**, q·r1 증가(포화)에서 1.0로 증가 (decomp `success_given_top_pos` 열).
- `1−(1−b)^n` 형태가 맞는지 검증하려면 per-run `(N_top=n, success)` 쌍을 n별로 나눠 `b`를 적합해야 하는데,
  그 raw 분해가 저장돼 있지 않음 → **추가 계측 필요**. 현재로선 closed-form 형태 **미확정**.
- 다만 "top 통과 후 bottom 거의 자동"(§4)과 정합 → `b`(class당 bottom 성공)가 **크다(≈0.7–1)**는 정성적
  증거는 있음 **[실험적 관측]**.

---

## 11. q2_model/q2_single 과대평가의 ablation

**[실험적 관측]** 측정 배율 `model_q2 / emp_q2_single` (decomp, CSV 열 `model_q2`,`emp_q2_single`):
- tiny **2–14×**, baseline **120–1052×**, h8w16 **380–6039×**. r1↑에서 급증.

**구성요소 분해** — `q2_model = 1−(1−top_single)^{R2}`, `top_single = top_pair_inclusion·p_adm2·p_hash2`
(`:789`). 과대평가의 후보 인자:
1. **top_pair_inclusion** `≈(|S_top|/|W2|)²` (random-subset 가정) — 실제 child는 무작위 부분집합이 아니라
   특정 residual 구조를 가져 더 낮음. **[휴리스틱, 주된 의심 인자]**
2. **p_hash2** `(3/4)^{r1}`-계열 평균 — r1 지수의존이라 r1↑에서 모델/실제 괴리 확대. **[휴리스틱]**
3. **R2 지수** — `1−(1−x)^{R2}`에서 작은 x를 R2번 union, x의 작은 과대평가가 증폭.

**[아직 미검증인 추측]**: 위 1/2/3 각각의 기여를 **분리 측정한 ablation은 아직 수행 안 함.** 현재 CSV는 합성값
`model_q2`와 경험값 `emp_q2_single`만 있고 중간 인자(top_single만 끈 값 등)를 따로 찍지 않았다. 정확한 ablation은
binary에 `top_single`, `R2`-only, `p_hash2`-only 중간 출력을 추가해야 함.

---

## 12. Expr1 ≤ Real ≤ Expr2는 보편 정리인가

**판정**: **보편 정리 아님** (Compressed ≤ Real부터 깨진다).

- **[실험적 관측]** sweep 99점: **comp < real 71/99 (72%), comp > real 28/99 (28%)**. 즉 상한
  "Real ≤ (큰 쪽)"은 28점에서 반례. 단 overshoot 28점 중 **95% CI를 초과하는 통계적 유의 반례는 1점뿐**
  (tiny, q=18, comp−real = +0.078, CI 반폭 0.064 → 유의). 나머지 27점은 noise 이내.
  undershoot는 71점 중 **54점이 유의** (큰 효과).
- **최소 반례** **[실험적 관측]**: `tiny, q=18, comp=0.768, real=0.690` (sweep_tiny). 포화영역(작은 r1).
- **성립을 위한 충분조건** **[가정하의 정리]**:
  - `Real ≤ Compressed` 방향: (i) class 성공이 `Z`에 단조이고 양으로 연관(§9 FKG 전제) **그리고**
    (ii) marginal이 정확/과대 (`θ_comp ≥ θ̄_real`)면 성립. 포화영역(`p_rep→1`, §4)에서 (ii)가 성립해 overshoot.
  - `Compressed ≤ Real` 방향: 비포화영역에서 (ii)가 **반대로** 무너짐(`p_rep` 과소, §4) → undershoot. 충분조건은
    "`θ_comp` 과소 효과가 FKG over-counting을 압도"인데 이는 q·r1 의존이라 보편 충분조건 없음.
- Expr1/Expr2 자체의 부등식 `Expr1 ≤ Real ≤ Expr2`는 **[아직 미검증인 추측]**: Expr1/Expr2 열이 측정돼 있지
  않아(§3 toy) Real과 직접 비교 불가. ρ가 Expr1(공유)·Expr2(독립) 사이 어디인지로 결정될 것이라는 정성적
  추정만 가능.

---

## 최종: estimator 후보식 (검증된 부분 / calibration 필요 부분)

**구조 (Poisson 분해)**:
```
P_suc ≈ ( 1 − exp( − E[N_top] ) ) · b ,    E[N_top] = K · q2_single · rho ,    K = R1/2
```

### ✅ 검증된 부분 (실험적으로 견고)
- `E[N_top] = K · q2_single · rho` — **[정의상 항등식]** (§8, relerr ~1e−6, N=300).
- `Pr[N_top>0] ≈ 1 − e^{−E[N_top]}` (Poisson, mean↔P0) — **[실험적 관측]** (§9, 잔차 mean −0.007 ±0.018, 1 CI 이내).
- `K = R1/2` (대칭 보정) — **[엄밀한 정리]** (§5).
- "top 통과 후 bottom 거의 자동"으로 `b = Pr[suc|N_top>0]`가 **0.66–1.0** — **[실험적 관측]** (§4·§10).

### ⚠️ Calibration 필요 (모델값 쓰면 안 됨)
- **`q2_single`**: `model_q2`는 2–6000× 과대 (§11). random-subset·p_hash2·R2 인자의 ablation 후
  `r1, q`의 함수로 재적합 필요 — **[아직 미검증인 추측]**.
- **`rho`**: 4–3000× boost, regime 의존 (§7 within-class). `s1−s2=s` 저무게 구조에서 닫힌형 근사 유도 필요 —
  현재 closed-form 없음 — **[아직 미검증인 추측]**.
- **`b = Pr[suc|N_top>0]`**: 0.657–1.0, n별 `1−(1−b)^n` 형태 **미검증** (§10). 보수적으로 `b=1`로 두면
  상한(낙관) → **보안 과대평가 위험**; 하한 쓰려면 per-n 계측 후 적합.
- **cross-class 독립/FKG 전제** (§7·§9): Poisson 형태의 정당성. 직접 측정 안 됨 — **[아직 미검증인 추측]**.

### 보안 방향성 주의 **[실험적 관측]**
모델이 Real을 과소추정(undershoot 72%, 유의 54점)하면 `1/p`↑ → **bit-security 과대평가(낙관=위험)**.
calibration 전의 raw closed-form은 비포화 레짐에서 보안을 부풀릴 수 있음. estimator 반영 시 **보수적 하한**으로
쓰거나, q2_single·rho·b를 측정 데이터로 보정한 뒤 사용.
