# GOAL: bottom 복구확률 p_ncf^(1)의 discrepancy 분석
# 목적: \hat p_ncf^(1) ≈ 0.7–0.9 가 왜 p_adm^(1)·p_hash^(1)보다 큰지 실험적으로 분해하고,
#       ratio \hat p_ncf^(1)/(p_adm^(1) p_hash^(1))가 scaling 가능한지 확인한다.

============================================================
0. Notation 원칙
============================================================

반드시 논문과 교수님 문서의 notation을 우선 사용한다.

논문 notation:
- \tilde S^{(i)} : Algorithm 4에서 실제 공격 과정으로 얻은 level-i list.
- S^{(i)} : ideal/full constrained set.
- p_{\mathrm{adm}}^{(1)} : bottom level에서 target lv-1 rep pair가 coordinate-wise near-collision이 되도록
  modulo-B wrap 없이 admissible한 확률.
- p_{\mathrm{ncf}}^{(1)} : 논문 Theorem 9의 LSH-NCF 성공확률. Algorithm 3 / Lemma 5 / Proposition 6의
  repeated LSH probability에 해당한다.
- b_{\mathrm{lsh}}^{(1)}, R_{\mathrm{lsh}}^{(1)} : bottom NCF의 LSH block length, repetition number.
- \ell^{(0)} : bottom near-collision norm bound.
- r^{(0)} : bottom NCF projection/search dimension.
- r^{(1)}, \ell^{(1)} : lv-1 constraint / top-to-bottom interface 쪽 파라미터.
- R_1 : lv-1 representation ambiguity.
- R_1/2 : symmetric pair를 묶은 lv-1 rep-pair class 수.

교수님 문서 notation:
- target secret: s.
- lv-1 rep pair: (s_1, s_2), where s = s_1 - s_2.
- \tilde S_1 : top NCF 이후 살아남은 lv-1 list. 논문 표기 \tilde S^{(1)}와 동일하게 사용.
- N_{\mathrm{surv}} : top 이후 두 원소 s_1, s_2가 모두 \tilde S_1에 있는 lv-1 rep pair class 수.
  기존 GOAL 문서의 N_top과 같은 역할.
- \hat p_{\mathrm{ncf}}^{(1)} : 실험에서 역산 또는 per-n fit으로 얻은 effective bottom 복구확률.
  즉 top을 통과한 lv-1 rep pair 하나가 bottom NCF로 실제 s를 출력할 조건부 확률.

중요한 이름 충돌:
- 논문 p_{\mathrm{ncf}}^{(1)}는 LSH-NCF hash/search 성공확률이다.
- 교수님 문서의 \hat p_{\mathrm{ncf}}^{(1)}는 effective bottom 복구확률이다.
- 혼동을 피하기 위해 모든 표에서는 다음 열 이름을 사용한다.

  p_adm1_model       = 논문 p_{\mathrm{adm}}^{(1)}
  p_hash1_model      = 코드/문서에서 쓰던 repeated LSH hash 성공확률.
                       논문식으로는 p_{\mathrm{ncf}}(Q, chi, ell, b)에 해당.
  p_prod_model       = p_adm1_model * p_hash1_model
  p_ncf1_eff_emp     = 실험에서 측정한 effective bottom 복구확률 \hat p_{\mathrm{ncf}}^{(1)}
  ratio_eff          = p_ncf1_eff_emp / p_prod_model

보고서 본문에서는 "p_hash^(1)"가 논문식 p_ncf^(1)의 LSH 부분임을 첫 페이지에 명시한다.
새로운 용어를 만들지 말고, 불가피한 진단용 이름만 위처럼 표에 한정한다.

============================================================
1. 배경과 핵심 질문
============================================================

교수님 문서의 per-pair 성공확률은 다음이다.

p_pair
=
Pr[s_1 in \tilde S_1]
*
Pr[s_2 in \tilde S_1 | s_1 in \tilde S_1]
*
p_ncf^(1)

여기서 마지막 p_ncf^(1)는 "top을 통과한 lv-1 rep pair가 bottom NCF로 실제 s를 복구하는 effective probability"이다.

현재 실험적으로는:

\hat p_ncf^(1) ≈ 0.7–0.9

반면 자연스러운 모델 후보:

p_adm^(1) * p_hash^(1) ≈ 0.2–0.6

이라 gap이 존재한다.

핵심 질문:

Q1. \hat p_ncf^(1) > p_adm^(1) p_hash^(1) 의 원인은 무엇인가?

Q2. p_adm^(1)와 p_hash^(1)를 평균 후 곱한 것이 문제인가?
즉,
  E[A] E[H]
대신
  E[A H]
를 써야 하는가?

Q3. top을 통과했다는 조건, 즉 s_1,s_2 in \tilde S_1 조건이 bottom residual 분포를 바꾸는가?

Q4. symmetric pair class, 즉 (s_1,s_2)와 (-s_2,-s_1)의 두 방향 기회가 effective p_ncf^(1)를 키우는가?

Q5. ratio_eff = \hat p_ncf^(1)/(p_adm^(1) p_hash^(1))가 q, r^(0), r^(1), R_lsh^(1), b_lsh^(1)/ell^(0), R_1, R_2에 대해 scaling 가능한가?

============================================================
2. 실험에서 측정할 bottom event 정의
============================================================

각 attack run에서 top을 통과한 target lv-1 rep pair class를 추적한다.

대상 class:
- target secret s의 lv-1 rep pair class [(s_1, s_2)].
- symmetric class는 (s_1,s_2)와 (-s_2,-s_1)를 같은 class로 묶는다.

조건:
- top-survived class: s_1 in \tilde S_1 and s_2 in \tilde S_1.
- N_surv = 그런 class 수.

각 top-survived class마다 bottom에서 다음 값을 측정한다.

Let y_1 = [M s_1]_B or [M s_1]_{B,r^(0)}
Let y_2 = [M s_2]_B or [M s_2]_{B,r^(0)}
Let d = y_1 - y_2 in the bottom NCF coordinate domain Q.

논문 Algorithm 3, Lemma 5 notation에 맞춰:
- Q = P(B^*) 또는 실제 코드가 쓰는 projected domain P(B^*_{r^(0)}).
- b = b_lsh^(1).
- R = R_lsh^(1).
- ell = ell^(0).

정의:
A(d) = admissibility event or probability.
       즉 논문 Eq. (13)에서 말하는 modulo-B wrap 없이 coordinate-wise near-collision이 되는 사건.

C(d) = p_lsh(Q, d, b)
     = product_i (1 - |d_i|/b_i)_+
       Lemma 5의 single-hash collision probability.

H(d) = 1 - (1 - C(d))^{R_lsh^(1)}
       repeated LSH가 적어도 한 번 해당 pair를 같은 bucket에 넣을 확률.

Bottom success event:
B_class = bottom NCF가 해당 lv-1 rep pair class로 s를 출력한 사건.

가능하면 실제 hash randomness를 replay하여 B_class를 직접 측정하고,
동시에 analytic H(d)도 계산한다.

============================================================
3. 비교할 네 가지 확률
============================================================

각 config, q, r 파라미터마다 아래 네 값을 모두 계산한다.

(1) 기존 marginal product

P_prod = E[A] * E[H]

보고서 열:
p_adm1_emp_or_model
p_hash1_emp_or_model
p_prod = p_adm1 * p_hash1

이 값이 기존 p_adm^(1) p_hash^(1)에 해당한다.

(2) 같은 residual에 대한 joint expectation

P_joint = E[A * H]

목적:
p_adm과 p_hash가 같은 residual d의 함수이므로,
E[A]E[H]가 아니라 E[AH]를 써야 하는지 확인한다.

비교:
ratio_joint = P_joint / P_prod

만약 ratio_joint가 1.5~3 이상이고, P_joint가 \hat p_ncf^(1)에 가까우면
교수님 추측, 즉 expectation 안에서 곱해야 한다는 설명이 맞다.

(3) top-conditioned joint expectation

P_joint_top = E[A * H | s_1 in \tilde S_1, s_2 in \tilde S_1]

목적:
top을 통과한 class는 무작위 lv-1 rep pair가 아니므로,
bottom residual d의 분포가 더 좋은 쪽으로 bias되는지 확인한다.

비교:
ratio_topcond = P_joint_top / P_joint

만약 P_joint는 작고 P_joint_top이 \hat p_ncf^(1)에 가까우면,
gap의 원인은 top conditioning이다.

(4) class-level symmetric union

한 class에 대해 두 방향:
dir+ = (s_1, s_2)
dir- = (-s_2, -s_1)

각 방향에 대해 A_+(d), H_+(d), A_-(d), H_-(d)를 계산하고,

P_class_analytic =
E[ 1 - (1 - A_+ H_+) (1 - A_- H_-) | top-survived class ]

또는 실제 replay로

P_class_emp =
Pr[B_class | s_1,s_2 in \tilde S_1]

를 측정한다.

비교:
ratio_class = P_class_emp / P_prod

목적:
\hat p_ncf^(1)가 single direction probability가 아니라 class-level union probability인지 확인한다.

============================================================
4. p_ncf^(1) empirical 값을 두 방식으로 측정
============================================================

\hat p_ncf^(1)를 두 방식으로 측정한다.

Method A: per-n fit
N_surv = n일 때,
Pr[success | N_surv = n] ≈ 1 - (1 - \hat p_ncf^(1))^n
으로 beta-like MLE를 구한다.

이 값은 기존 GOAL의 beta와 대응한다.

Method B: class-level direct count
모든 top-survived class를 모아

\hat p_ncf_direct^(1)
=
# {top-survived class that bottom outputs s}
/
# {top-survived class}

를 계산한다.

주의:
한 run에서 여러 class가 동시에 성공할 수 있으므로,
run-level final_success만으로는 class-level direct count가 안 된다.
가능하면 bottom NearCols^(1)에서 target class별 성공 여부를 직접 계측해야 한다.

비교:
- p_ncf_fit^(1)
- p_ncf_direct^(1)
- P_joint
- P_joint_top
- P_class_emp

두 empirical 값이 일치하면 beta 해석이 안정적이다.
불일치하면 per-n thinning model과 class counting 정의를 다시 audit한다.

============================================================
5. 실제 bottom NCF replay 실험
============================================================

Analytic H(d)만으로는 실제 Algorithm 3의 구현 효과를 놓칠 수 있으므로 replay 실험을 수행한다.

각 top-survived class에 대해:
1. 원래 attack run에서 나온 \tilde S_1과 bottom NCF parameters를 저장.
2. 해당 pair의 y_1, y_2, d를 저장.
3. bottom NCF를 같은 \tilde S_1에 대해 여러 independent hash seed로 replay.
4. 실제로 해당 pair가 NearCols^(1)에 들어가는지, 그리고 hamming weight check 후 s를 출력하는지 기록.

출력:
- hash_replay_success
- analytic_H(d)
- admissible_indicator
- actual_bottom_success
- hamming_weight_pass
- duplicate/dedup status

질문:
- analytic H(d)가 실제 replay probability를 맞히는가?
- admissible이면 실제 hash는 거의 1인가?
- p_hash^(1)이 낮게 계산된 이유가 average distribution 때문인가, actual top-survived distribution 때문인가?

============================================================
6. p_adm^(1), p_hash^(1)의 expectation 순서 진단
============================================================

가장 중요한 표를 만든다.

각 config/q에 대해:

columns:
tag
q
r0
r1
R1
R2
R_lsh1
b_lsh1
ell0
num_top_surv_classes
p_adm1_model
p_hash1_model
p_prod_model = p_adm1_model * p_hash1_model

E_A_uncond
E_H_uncond
E_AH_uncond
ratio_joint_uncond = E_AH_uncond / (E_A_uncond*E_H_uncond)

E_A_topcond
E_H_topcond
E_AH_topcond
ratio_joint_topcond = E_AH_topcond / (E_A_topcond*E_H_topcond)

P_class_emp
p_ncf_fit1
ratio_eff_model = p_ncf_fit1 / p_prod_model
ratio_eff_joint = p_ncf_fit1 / E_AH_topcond
ratio_class_model = P_class_emp / p_prod_model

Real
N_surv_mean
N_surv_var_over_mean

필수 판정:
- E_AH_uncond가 p_adm*p_hash보다 얼마나 큰가?
- E_AH_topcond가 E_AH_uncond보다 얼마나 큰가?
- P_class_emp가 E_AH_topcond보다 얼마나 큰가?
- 어떤 단계에서 0.2~0.6이 0.7~0.9로 올라가는가?

============================================================
7. closed-form 후보: E[A H]를 1D 적분으로 계산
============================================================

만약 Q2의 핵심이 E[A]E[H] vs E[AH]라면, p_ncf^(1) closed-form 후보를 만든다.

Let:
A(d) = product_i a_i(d_i)
C(d) = product_i c_i(d_i)
H(d) = 1 - (1 - C(d))^R

Then:
P_joint = E[ A(d) * H(d) ]
        = E[ A(d) * {1 - (1 - C(d))^R} ]

Inclusion-exclusion:
P_joint
=
sum_{k=1}^{R}
(-1)^{k+1} binom(R,k)
E[ A(d) C(d)^k ]

If coordinates are independent:
E[ A(d) C(d)^k ]
=
product_i E[ a_i(d_i) c_i(d_i)^k ]

따라서:
P_joint
=
sum_{k=1}^{R}
(-1)^{k+1} binom(R,k)
product_i I_{i,k}

where:
I_{i,k} = E_{d_i}[ a_i(d_i) c_i(d_i)^k ]

목표:
- I_{i,k}를 uniform / Gaussian / top-conditioned empirical distribution에 대해 계산한다.
- uniform이면 가능하면 closed-form.
- Gaussian이면 1D quadrature 또는 erf/partial moment.
- top-conditioned이면 empirical distribution fit 또는 weighted distribution 후보.

출력:
- p_ncf1_joint_integral.py
- p_ncf1_joint_formula.md
- joint_integral_vs_empirical.csv

비교:
P_joint_integral
vs
E_AH_uncond empirical
vs
E_AH_topcond empirical
vs
p_ncf_fit1

============================================================
8. ratio scaling 실험
============================================================

우선 실험적으로 ratio가 scaling 가능한지 본다.

주요 ratio:
G_eff = \hat p_ncf^(1) / (p_adm^(1) p_hash^(1))
G_joint = E[A H] / (E[A] E[H])
G_topcond = E[A H | top-survived] / E[A H]
G_class = P_class_emp / E[A H | top-survived]

각 ratio를 다음 feature들로 회귀/스케일링한다.

features:
- q
- r0
- r1
- R_lsh^(1)
- b_lsh^(1) / ell^(0)
- R1
- R2
- mean_N_surv
- var_over_mean_N_surv
- p_adm1_model
- p_hash1_model
- p_prod_model

후보 scaling:
S0: constant G_eff by config family
S1: log G_eff = a + b log q + c r0 + d log R_lsh1
S2: log G_eff = a + b log q + c r0 + d log R_lsh1 + e log(b_lsh1/ell0)
S3: logit(p_ncf_eff) = logit(p_prod_model) + Delta
    Delta = a + b log q + c r0 + d log R_lsh1 + e log(b_lsh1/ell0)
S4: p_ncf_eff = min(1, G(q,r0,R_lsh1,b/ell) * p_adm1*p_hash1)
S5: mechanistic joint model P_joint_integral, optionally with top-conditioned correction.

Held-out split:
- leave-one-config-out
- leave-tiny-out
- leave-h8w16-out
- leave-r0-high-out
- leave-r1-high-out
- leave-q-window-out
- train q<=28, test q>=34
- train small R1, test large R1

Metrics:
- relative error of p_ncf_eff
- absolute error of final p_suc using empirical E[N_surv]
- ratio prediction error
- whether predicted p_ncf_eff stays in [0,1]
- whether lower version stays below empirical p_ncf_eff

출력:
- ratio_scaling_fit.csv
- ratio_scaling_coefficients.json
- ratio_scaling_report.md

성공 기준:
- G_eff scaling이 held-out에서 p_ncf_eff를 ±0.05 absolute 또는 1.25× relative 이내로 맞히면 성공.
- 단순 constant ratio로 충분하면 그렇게 보고.
- q/r0/R_lsh dependence가 크면 가장 단순한 안정 모델을 선택.
- scaling이 불안정하면 "p_ncf^(1) closed-form unresolved"로 명시.

============================================================
9. 실험 파라미터 grid
============================================================

기본 configs:
- baseline: m=30, d=30, h=10, w1=6, w2=3
- tiny:     m=30, d=30, h=8,  w1=4, w2=2
- h8w16:   m=30, d=30, h=8,  w1=6, w2=3

확장 configs:
- d24, d36, h12, m25, m40, w2hi
- 가능하면 R1 22× extrapolation configs L1, Lmid도 top-survived class가 충분히 나오면 포함.

q list:
- 10,12,14,16,18,20,24,28,34,42,50

추가 scans:
A. r0 / bottom dimension scan:
   q fixed at 16 or 20.
   vary r0 if code supports.
   목적: p_ncf^(1) ratio가 bottom dimension에 따라 어떻게 scaling되는지 확인.

B. R_lsh1 scan:
   fix q,r0,r1.
   R_lsh1 ∈ {1,2,4,8,16,32,64} or relevant values.
   목적: p_hash 반복 amplification이 실제 bottom success를 설명하는지 확인.

C. b_lsh1 / ell0 scan:
   b_lsh1 / ell0 ∈ {1.5,2,2.5,3,4}
   목적: hash collision factor c_i(d_i)가 ratio에 미치는 영향 확인.

D. top-conditioned vs unconditional bottom residual:
   for each q, collect both:
   - random lv-1 rep pair satisfying s=s1-s2
   - top-survived pair s1,s2 in \tilde S_1
   목적: top conditioning 효과 분리.

Repeat:
- q-scan: repeat >= 2000
- bottom micro-sampling: at least 1e6 residual/pair samples where possible
- top-survived class가 희귀한 점은 repeat >= 10000 or skip with reason
- ratio scaling fit에는 top-survived class count >= 200 이상인 점만 main set으로 사용.
- count < 200인 점은 low-confidence로 표시.

CI:
- Wilson or Clopper-Pearson for direct probabilities.
- bootstrap over attack runs for top-conditioned class quantities.
- delta/bootstrap CI for ratios.

============================================================
10. output files
============================================================

필수 산출물:

1. REPORT_PNCF1_BOTTOM.md
   - 전체 요약
   - p_adm, p_hash 설명
   - p_adm*p_hash와 effective p_ncf gap
   - 원인 분해 결론

2. bottom_event_table.csv
   - 각 top-survived class별 raw event
   - columns:
     tag,q,run_id,class_id,direction,
     top_survived,
     admissible,
     analytic_single_lsh,
     analytic_repeated_hash,
     actual_hash_replay_success,
     bottom_success,
     symmetric_partner_success,
     output_s

3. pnc1_decomposition.csv
   - config/q별 P_prod, P_joint, P_joint_top, P_class, p_ncf_fit1, ratios

4. joint_expectation_report.md
   - E[A]E[H] vs E[AH] 비교
   - 교수님 추측 검증

5. top_conditioning_report.md
   - unconditional vs top-conditioned residual distribution
   - histograms or quantiles of |d_i|/ell, A(d), H(d)

6. symmetric_class_report.md
   - single direction vs symmetric class union
   - whether two-direction union explains remaining gap

7. hash_replay_report.md
   - analytic H(d) vs actual bottom NCF replay
   - implementation mismatch 여부

8. ratio_scaling_fit.csv
   - G_eff, G_joint, G_topcond, G_class and features

9. ratio_scaling_report.md
   - p_ncf_eff/(p_adm*p_hash) scaling 가능성
   - recommended formula or statement "unresolved"

10. p_ncf1_joint_formula.md
   - E[AH] based 1D-integral closed-form candidate
   - derivation using paper Lemma 5 / Proposition 6 notation

11. p_ncf1_joint_integral.py
   - computes P_joint_integral from parameters
   - no empirical same-run values

12. professor_update_pncf1.md
   - 교수님께 보낼 1-page summary
   - notation aligned with paper and poisson_model.tex

============================================================
11. final report must answer
============================================================

최종 보고서에서 반드시 다음 질문에 답한다.

Q1. p_adm^(1) p_hash^(1)와 \hat p_ncf^(1)의 gap은 실제로 얼마인가?
- table by q/config.
- ratio_eff scaling included.

Q2. gap의 주원인은 E[A]E[H] vs E[AH]인가?
- If yes, show P_joint closes the gap.
- If no, quantify remaining gap.

Q3. top-survived conditioning이 중요한가?
- Compare P_joint_uncond vs P_joint_top.

Q4. symmetric class union이 중요한가?
- Compare single direction vs class-level success.

Q5. analytic H(d)가 actual NCF replay를 맞히는가?
- If mismatch exists, identify implementation/dedup/bucket effect.

Q6. p_ncf^(1) / (p_adm^(1) p_hash^(1)) ratio가 scaling 가능한가?
- Provide best simple scaling law.
- Include held-out validation.
- If no stable law, state unresolved.

Q7. p_ncf^(1)의 closed-form 후보를 제시할 수 있는가?
- Preferred candidate:
  P_joint = E[A(d)*(1-(1-C(d))^R)]
- If top conditioning needed, specify correction.
- If class union needed, specify union formula.

Q8. 이 결과가 per-pair 성공확률 모델에 어떻게 들어가는가?
- Final notation:
  p_pair =
  Pr[s1 in \tilde S_1]
  *
  Pr[s2 in \tilde S_1 | s1 in \tilde S_1]
  *
  p_ncf_eff^(1)

Q9. lower-bound 관점에서 안전한가?
- If p_ncf_eff model can overshoot empirical, define p_ncf_low^(1).
- Report whether p_ncf_low^(1) <= empirical lower CI across held-out points.

============================================================
12. completion criteria
============================================================

완료 조건:

A. 논문 notation과 교수님 notation을 혼용하지 않고 명확히 mapping했다.
B. p_adm^(1), p_hash^(1), \hat p_ncf^(1)의 정의가 표에서 분명하다.
C. p_adm*p_hash gap이 config/q별로 정량화되었다.
D. E[A]E[H] vs E[AH] 비교가 완료되었다.
E. top-conditioned residual effect가 분리되었다.
F. symmetric class-level union effect가 분리되었다.
G. actual bottom NCF replay와 analytic H(d)의 비교가 있다.
H. ratio_eff scaling fit이 held-out으로 검증되었다.
I. p_ncf^(1) closed-form 후보 또는 "아직 불가" 결론이 정직하게 제시되었다.
J. professor_update_pncf1.md가 교수님 표기 기반으로 작성되었다.

============================================================
13. caution
============================================================

- p_ncf^(1)라는 이름을 두 의미로 쓰지 말 것.
  논문 p_ncf는 LSH-NCF 확률이고, 교수님 \hat p_ncf^(1)는 effective bottom 복구확률이다.
- Thin-oracle, empirical beta를 closed-form이라고 부르지 말 것.
- ratio scaling은 q∈[10,50]의 실험범위에서만 주장.
- crypto-scale q로 외삽하지 말 것.
- p_ncf_eff가 Real보다 큰 point estimate가 되면 lower-bound가 아니다.
- lower-bound 목적이면 p_ncf_low^(1)와 Paley-Zygmund/second-moment 하한을 별도로 둔다.