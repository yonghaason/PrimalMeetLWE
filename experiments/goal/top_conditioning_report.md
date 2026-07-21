# top-conditioned residual 효과 (GOAL Q3)
무작위 target rep pair vs top을 통과한($s_1,s_2\in\tilde S_1$) target rep pair의 bottom $d$ 비교.

99점:
- $E[AH]$ uncond $\approx0.59$ → $E[AH \mid \text{top-survived}]\approx0.74$. 비율 **1.28×**.
- 해석: top을 통과하려면 $[Ms_1],[Ms_2]$가 top box를 만족해야 하고, 이는 $d=[Ms]$를 더 작은 쪽으로 bias시킨다
  (top survival과 bottom admissibility가 같은 작은 오차 $e$를 공유). 따라서 top-survived pair의 bottom 성공률이
  무작위 pair보다 높다.

**판정:** top-conditioning은 유의미(×1.28). 무작위 pair 기준 모델은 이 bias를 놓쳐 과소추정.
