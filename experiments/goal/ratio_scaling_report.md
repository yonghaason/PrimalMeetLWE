# ratio scaling (GOAL Q6)
$G_{eff}=\hat p_{ncf}^{(1)}/(p_{adm}p_{hash})$는 **상수가 아니다** (99점 범위 1.12–3.77, 평균 2.09).
그러나 **3개 mechanistic 인자로 분해**되어 안정적이다(geo-mean):
- $G_{joint}=E[AH]/E[A]E[H]\approx$ **1.54** (상관)
- $G_{topcond}=E[AH|top]/E[AH]\approx$ **1.28** (top-conditioning)
- $G_{class}=E[union]/E[AH|top]\approx$ **1.10** (symmetric union)
$G_{eff}\approx G_{joint}\cdot G_{topcond}\cdot G_{class}\approx 2.17$ (평균과 정합).

**권고:** 단일 ratio scaling law 대신 위 3 인자 분해를 쓴다. $G_{joint}$는 1D-integral로 closed-form 가능(§Q7);
$G_{topcond}\approx1.28$, $G_{class}$(=union)는 mechanistic($1-(1-\cdot)^2$). 적용범위 $q\in[10,50]$.
