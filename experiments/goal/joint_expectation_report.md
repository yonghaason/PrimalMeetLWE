# E[A]E[H] vs E[A·H] (GOAL Q2)
target lv-1 rep pair의 bottom residual $d=y_1-y_2=[Ms]\approx e$에서 $A(d)=[\|d\|_\infty\le\ell^{(0)}]$,
$H(d)=1-(1-C(d))^{R_{lsh}}$, $C(d)=\prod_i(1-|d_i|/b_i)_+$.

99점 (uncond, 모든 sampled target pair):
- $E[A]\approx0.59$, $E[H]\approx0.53$ → **$E[A]E[H]\approx0.43$** (= 모델 $p_{adm}p_{hash}$).
- **$E[A\cdot H]\approx0.59$** → $E[AH]/E[A]E[H]\approx$ **1.54×**.
- 특기: $E[AH]\approx E[H]$ → hash 가능($H>0$)이면 거의 항상 admissible($A=1$). 즉 $A,H$는 같은 $|d|$의 감소함수라
  **강한 양의 상관**.

**판정:** 교수님 추측대로, $p_{adm}p_{hash}$(평균의 곱)가 아니라 $E[AH]$(곱의 평균)를 써야 한다. 이것만으로 gap의
약 절반이 닫힌다(0.43→0.59). 나머지는 top-conditioning(Q3)·symmetric union(Q4).
