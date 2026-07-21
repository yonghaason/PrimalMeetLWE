# 교수님 보고: bottom 복구확률 $\hat p_{\mathrm{ncf}}^{(1)}\approx0.8$ discrepancy 해결

## 질문 (poisson_model.tex H2)
per-pair 성공확률 $p_{\mathrm{pair}}=\Pr[s_1\in\tilde S_1]\,\Pr[s_2\in\tilde S_1\mid s_1\in\tilde S_1]\,p_{\mathrm{ncf}}^{(1)}$에서,
실험 역산 $\hat p_{\mathrm{ncf}}^{(1)}\approx0.7$–$0.9$가 자연스러운 후보 $p_{\mathrm{adm}}^{(1)}p_{\mathrm{hash}}^{(1)}\approx0.2$–$0.6$
보다 큰 이유.

## 답: 3중 효과로 완전히 설명됨 (9 config × 11 q = 99점)
top을 통과한 target rep pair의 bottom residual $d=[Ms]\approx e$에서 $A(d)$(admissibility),
$H(d)=1-(1-C(d))^{R_{\mathrm{lsh}}}$를 직접 측정.

| 단계 | 값 | 배율 |
|---|--:|--:|
| $p_{\mathrm{adm}}^{(1)}p_{\mathrm{hash}}^{(1)}=E[A]E[H]$ | 0.43 | — |
| $E[A\,H]$ (상관) | 0.59 | ×1.54 |
| $E[A\,H\mid \text{top-survived}]$ | 0.74 | ×1.28 |
| $E[\text{class union}]$ (대칭 2방향) | 0.82 | ×1.10 |
| $\hat p_{\mathrm{ncf}}^{(1)}$ (per-$n$ fit) | 0.82 | ✓ |

$E[\text{union}]/\hat p_{\mathrm{ncf}}^{(1)}=1.005$. **교수님 추측($E[A]E[H]$ 대신 $E[AH]$)이 맞고**, 거기에 두 가지가
더 있다: (i) top-survival이 $d$를 작게 bias(×1.28), (ii) 한 class의 두 방향 $(s_1,s_2),(-s_2,-s_1)$이 같은 $d$를
공유하는 union(×1.10). 셋을 곱하면 $0.43\to0.82$로 정확히 메워진다.

## closed-form 후보
$p_{\mathrm{ncf,eff}}^{(1)}\approx 1-(1-G_{\mathrm{top}}\,P_{\mathrm{joint}})^2$, where
$P_{\mathrm{joint}}=E[A(d)(1-(1-C(d))^R)]=\sum_k(-1)^{k+1}\binom{R}{k}\prod_i I_{i,k}$ (1D 적분, closed-form),
$G_{\mathrm{top}}\approx1.28$ (top-conditioning, calibrated). 1D 적분이 상관 효과를 재현함을 확인(데모 비율 1.53× ≈ 실측 1.54×).

## 한계
- $G_{\mathrm{top}}\approx1.28$의 해석적 형태는 미도출(현재 calibrated 상수; $q$ 의존 약함).
- 적용범위 $q\in[10,50]$. crypto-scale 외삽 금지.
- analytic $H(d)$ 대신 실제 bottom NCF replay 검증(Q5)은 후속.
