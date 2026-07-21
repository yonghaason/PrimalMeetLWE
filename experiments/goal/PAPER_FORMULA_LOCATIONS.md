# 논문(PrimalMeetLWE.pdf)에서 $p_{ncf}=p_{adm}\cdot p_{hash}$ 위치와 정의

(순수 파이썬으로 PDF 텍스트 추출해 확인. octal escape 디코딩: `\050`=(, `\051`=), `\003`=$^*$,
`\033`=$\sigma$, `\001`=$\cdot$, `\024`=$\le$, `\037`=$\chi$, `\040`=$\leftarrow$, `\000`=$-$.)

## 1. 핵심 정의식 — **Proposition 6, Eq (7)** (§5 Near-Collision Finding, 증명 §B)

논문은 NCF 성공확률 함수를 이렇게 정의한다:
$$
p_{ncf}(Q,\chi,\ell,b)\;:=\;
\underbrace{\Pr_{e\leftarrow\chi}\bigl[\|e\|_\infty\le\ell\bigr]}_{\textbf{admissibility}}
\;\cdot\;
\underbrace{\mathbb{E}_{e\leftarrow\chi}\bigl[\,1-(1-p_{lsh}(Q,e,b))^{R}\,\bigr]}_{\textbf{LSH(hash) 성공}}
\qquad(7)
$$
즉 논문의 $p_{ncf}$ 자체가 **(admissibility 확률) $\times$ (LSH가 찾을 기대확률)** 이다.
$\Rightarrow$ 사장님이 들은 "$p_{ncf}=p_{adm}\cdot p_{hash}$"가 바로 이 식. hash는 LSH가 맞다.

> **주의(중요):** Eq (7)은 같은 $e$에 대해 $\Pr[\text{adm}]$과 $\mathbb{E}[\text{hash}]$를
> \emph{따로 평균낸 뒤 곱한다}. 이것이 정확히 $E[A]\cdot E[H]$(독립 가정)이며, GOAL이 찾은
> "결함 1"(상관 무시, $\times1.54$ 과소)이 \textbf{논문 정의식에 그대로 박혀 있음}을 보여준다.
> 옳은 값은 $E[A\cdot H]$.

## 2. 레벨-1 적용 — **Eq (14)** (§6.2.1 Lifting level-0$\to$level-1)
$$
p^{(1)}_{nc}\;=\;p_{adm}\bigl(P(B^*);G_\sigma\bigr)\;\cdot\;
p_{ncf}\bigl(P(B^*);G_\sigma,\ell^{(0)},b^{(1)}_{lsh}\bigr)
\qquad(14)
$$
여기서 논문 기호 $p^{(1)}_{nc}$ = 그 레벨의 near-collision 전체 성공확률.

### 표기 대응 (논문 $\leftrightarrow$ poisson\_model/교수님)
| 논문 | poisson\_model.tex / 교수님 | 의미 |
|---|---|---|
| $p^{(1)}_{nc}$ (Eq 14) | $p_{ncf}^{(1)}$ | bottom 복구 전체 |
| $p_{ncf}(\cdot)$ (Eq 7 함수) | $p_{hash}^{(1)}$ | LSH near-collision 찾기 |
| $p_{adm}$ | $p_{adm}^{(1)}$ | admissibility |
> 그래서 "논문에서 $p_{ncf}=p_{adm}\cdot p_{hash}$"라는 말은, 논문 Eq(7)의 $p_{ncf}$ 정의(=adm$\times$hash)
> 또는 Eq(14)의 $p_{nc}=p_{adm}\cdot p_{ncf}$ 둘 다를 가리킨다. GOAL/교수님 표기로는 전부
> $p_{ncf}^{(1)}=p_{adm}^{(1)}\cdot p_{hash}^{(1)}$.

## 3. $p_{adm}$ 정의 (admissible probability = 오차가 박스 안일 확률)

일반형: $p_{adm}(I_b;\mathcal D)=\Pr_{e\sim\mathcal D}[\,e\in I_b\,]$ (near-collision이 실제로 성립).
닫힌형:
- **Gaussian, Eq (13):** $\displaystyle p_{adm}(I_b;G_\sigma)=\mathrm{erf}(X)+\frac{e^{-X^2}-1}{\sqrt\pi\,X}$,
  $\;X=\dfrac{b}{\sqrt2\,\sigma}$.  (= `prob_admissible_gaussian(b,stddev)`)
- **Uniform, Eq (16):** $\displaystyle p_{adm}\bigl(I_b;U([-\ell,\ell])\bigr)=1-\frac{\ell}{2b}$.
  (= `prob_admissible_uniform(b,e)`)

## 4. $p_{hash}$(=LSH) 정의

단일 랜덤 block-LSH 충돌확률 — **Lemma 5** (§5):
$$
p_{lsh}(Q,e,b)\;:=\;\Pr_{h_c\leftarrow H(Q,b)}\bigl[h_c(y)=h_c(y')\bigr]
\;=\;\prod_{\substack{1\le i\le r\\ n_i>1}}\Bigl(1-\frac{|e_i|}{b_i}\Bigr),
$$
$e=y-y'$, $n_i=\max\{1,\lfloor q_i/b\rfloor\}$, $b_i=q_i/n_i$ (De\-finition 5의 block-LSH $h_c(y)=(\lfloor(y_i+c_i)/b_i\rfloor \bmod n_i)_i$).

$R$회 반복 후 찾을 확률(Eq 7 둘째 인자): $\mathbb{E}_{e\sim\chi}\bigl[1-(1-p_{lsh}(Q,e,b))^{R}\bigr]$.
이것이 poisson\_model.tex의 $C(d)=\prod(1-|d_i|/b_i)_+$, $H(d)=1-(1-C(d))^{R_{lsh}}$와 동일.

## 5. 한 줄
논문 **Eq (7)**(Prop 6)이 $p_{ncf}=\Pr[\text{adm}]\cdot\mathbb{E}[\text{LSH 찾음}]$로 정의하고,
**Eq (14)**가 레벨-1에 적용한다. $p_{adm}$은 Eq(13)/(16), LSH는 Lemma 5. 그리고 Eq(7)이
adm과 hash를 \emph{따로 평균내 곱한} 것이 우리가 지적한 독립 가정(결함 1)의 출처다.
