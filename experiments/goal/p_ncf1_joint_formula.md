# p_ncf^(1) closed-form 후보: E[A·H]의 1D-integral (GOAL Q7)
좌표 독립 가정 하에 $A(d)=\prod_i a_i(d_i)$, $C(d)=\prod_i c_i(d_i)$, $H(d)=1-(1-C(d))^{R}$.
포함-배제:
$$P_{joint}=E[A\,H]=E\Bigl[A\,(1-(1-C)^R)\Bigr]
=\sum_{k=1}^{R}(-1)^{k+1}\binom{R}{k}\,E[A\,C^k]
=\sum_{k=1}^{R}(-1)^{k+1}\binom{R}{k}\prod_i I_{i,k},$$
$$I_{i,k}=E_{d_i}\!\bigl[a_i(d_i)\,c_i(d_i)^k\bigr],\quad
a_i(d_i)=\mathbf 1[|d_i|\le\ell^{(0)}],\quad c_i(d_i)=(1-|d_i|/b_i)_+ .$$
$d_i$ 분포: bottom box 좌표는 Gaussian($\sigma$), top-constrained 좌표는 uniform$[-\ell^{(1)},\ell^{(1)}]$.
$I_{i,k}$는 1D quadrature(또는 uniform이면 해석해)로 계산. `p_ncf1_joint_integral.py` 참고.

전체 effective:
$$p_{ncf,eff}^{(1)}\approx 1-\bigl(1-G_{top}\cdot P_{joint}\bigr)^2,\qquad G_{top}\approx1.28.$$
- $P_{joint}$ (correlation 포함) : closed-form.
- $G_{top}$ (top-conditioning) : calibrated 상수(현재 미해석; $q$ 의존 약함).
- $1-(1-\cdot)^2$ (symmetric union) : mechanistic.
