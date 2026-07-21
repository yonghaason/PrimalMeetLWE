# 결론: $p_{ncf}^{(1)}$는 정확히 무엇인가

## 한 문장 결론
**bottom 복구확률 $p_{ncf}^{(1)}$의 올바른 값은 $\approx 0.82$이고, 이것은 "한 witness class가 bottom에서 $s$를
출력할 확률"(= class-level union 성공확률)이다. 기존 모델 $p_{adm}^{(1)}p_{hash}^{(1)}\approx0.43$은 이 값을 약 2배
과소추정한 것이며, 그 차이는 세 가지 효과로 정확히 메워진다.**

## 무엇이 틀렸었나
- **기존 식:** $p_{ncf}^{(1)} = p_{adm}^{(1)}\cdot p_{hash}^{(1)} \approx 0.43$  ← **틀림(과소)**
- **실측값:** $\hat p_{ncf}^{(1)} \approx 0.82$ (per-$n$ fit, 그리고 $-\ln(1-\text{Real})/E[N_{surv}]$ 역산과 일치)

## 0.43 → 0.82: 세 단계로 정확히 설명 (직접 측정)
top을 통과한 target rep pair의 bottom residual $d$에서 $A$(admissible), $H$(hash 성공)를 직접 측정한 결과:

| 단계 | 무엇을 고쳤나 | 값 | 배율 |
|---|---|--:|--:|
| ① 기존 $E[A]\cdot E[H]$ | (출발: 모델) | 0.43 | — |
| ② $E[A\cdot H]$ | $A,H$를 따로 평균하지 말고 **같이** 평균 (둘은 같은 $d$라 양의 상관) | 0.59 | ×1.54 |
| ③ $E[A\cdot H \mid \text{top 통과}]$ | top을 통과한 pair는 $d$가 더 작음 (조건부) | 0.74 | ×1.28 |
| ④ $E[\text{두 방향 union}]$ | 한 class의 $(s_1,s_2)$와 $(-s_2,-s_1)$, 두 번의 기회 | **0.82** | ×1.10 |
| ⑤ 실측 $\hat p_{ncf}^{(1)}$ | | **0.82** | ✓ |

**④ = ⑤** (전체 99점에서 $E[\text{union}]/\hat p_{ncf}^{(1)} = 1.005$, max 차 0.09). → 완전히 설명됨.

## 핵심 자료: baseline의 $q$별 사다리 (repeat=2000)

| $q$ | $p_{adm}p_{hash}$ | $E[AH]$ | $E[AH\mid top]$ | $E[union]$ | $\hat p_{ncf}^{(1)}$(실측) |
|--:|--:|--:|--:|--:|--:|
| 10 | 0.213 | 0.401 | 0.668 | 0.717 | 0.714 |
| 16 | 0.354 | 0.535 | 0.738 | 0.811 | 0.817 |
| 24 | 0.441 | 0.628 | 0.748 | 0.831 | 0.839 |
| 34 | 0.546 | 0.698 | 0.772 | 0.856 | 0.874 |
| 50 | 0.610 | 0.750 | 0.793 | 0.884 | 0.860 |

(전체 99점 평균: $0.430 \to 0.592 \to 0.744 \to 0.819 \approx 0.816$. 원자료 `pnc1_decomposition.csv`.)

## 왜 이렇게 되나 (직관)
target rep pair의 bottom residual은 $d = [Ms_1]-[Ms_2] = [Ms] \approx e$, 즉 **실제 LWE 오차 $e$ 그 자체**다.
- $A$(admissible)와 $H$(hash 성공)는 \emph{둘 다 $|d|$가 작을수록 커진다}. 모델은 이 둘을 독립으로 보고 평균을
  따로 곱했지만($E[A]E[H]$), 실제로는 같은 작은 $e$에서 둘 다 성공하므로 \emph{같이} 봐야 한다($E[AH]$). → ②
- top을 통과한 pair는 애초에 $e$가 작은 instance라서 $d$가 더 작다. → ③
- 한 class는 부호 대칭으로 두 방향을 갖고 둘의 residual이 같아, 사실상 \emph{두 번 시도}한다. → ④

## 이것이 모델에 들어가는 방식
$$ p_{pair} = \Pr[s_1\in\tilde S_1]\cdot \Pr[s_2\in\tilde S_1\mid s_1\in\tilde S_1]\cdot p_{ncf}^{(1)},
   \qquad p_{ncf}^{(1)} \approx 0.82\ (\text{not }0.43). $$
$$ p_{suc} \approx 1 - \exp\!\big(-p_{ncf}^{(1)}\, E[N_{surv}]\big). $$

## closed-form 후보 (실험값 없이)
$$ p_{ncf,eff}^{(1)} \approx 1-\big(1-G_{top}\,P_{joint}\big)^2,\quad
   P_{joint}=E[A(d)\,(1-(1-C(d))^R)]\ (\text{1D 적분}),\ G_{top}\approx1.28. $$
- $P_{joint}$(상관 ②) = closed-form. 1D 적분이 상관 배율 1.53× ≈ 실측 1.54×를 재현(`p_ncf1_joint_integral.py`).
- $G_{top}$(③) ≈ 1.28 = calibrated 상수(해석형 미도출). union(④) = $1-(1-\cdot)^2$ mechanistic.
- 적용범위 $q\in[10,50]$.
