# symmetric class union 효과 (GOAL Q4)
한 lv-1 rep pair class는 두 방향 $(s_1,s_2)$와 $(-s_2,-s_1)$를 갖는다. 두 방향의 bottom residual은
$d_+ = [Ms_1]-[Ms_2]$, $d_- = [M(-s_2)]-[M(-s_1)] = [Ms_1]-[Ms_2] = d_+$ 로 **동일**하다(부호 대칭).
따라서 class-level 성공 = $1-(1-A_+H_+)(1-A_-H_-) = 1-(1-AH)^2$.

99점:
- $E[AH\mid top]\approx0.74$ → $E[1-(1-AH)^2 \mid top]\approx0.82$. 비율 **1.10×**.
- 이 union까지 넣으면 $E[\text{union}]\approx0.819 \approx \hat p_{ncf}^{(1)}=0.816$ (`union/fit`=1.005).

**판정:** symmetric union이 남은 gap을 메워 $\hat p_{ncf}^{(1)}$를 완전히 설명. $\hat p_{ncf}^{(1)}$는 single-direction
확률이 아니라 **class-level union 확률**이다.
