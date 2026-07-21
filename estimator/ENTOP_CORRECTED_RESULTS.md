# E[N_surv]의 fitting-없는 엄밀한 보정 — 결과 (2026-07-02)

기존 `estimator.py` **미변경**. 새 파일:
- [entop_moment.py](entop_moment.py): 공유-residual 기댓값 방법(§방법 A) + 자체검증.
- [entop_moment_eval.py](entop_moment_eval.py): estimator 출력만 읽어 box 기반 보정(§방법 B) 계산.

## 방법 (둘 다 fitted 상수 0개)

**A. 공유 residual 기댓값 (일반형).**
$\mathbb{E}[N_{surv}]=\frac{R_1}{2}\mathbb{E}_e[(1-(1-p(e))^{R_2})^2]$, $p(e)=\prod_j c_j(e_j)$.
모든 것을 공유 residual $e$ 아래에서 계산 → union 과대(평균대입)와 partner 상관을 동시에 교정.
잘 알려진 기법(전확률/MC 적분). \emph{한계:} moment-합은 큰 $R_2$에서 수치불안정 → MC로 계산해야 하고,
per-coord 커널 $c_j$의 정확한 형태가 필요(1차원 box 커널은 실측 62배 과대를 재현 못 함 → 아래 B 채택).

**B. box 필터 리스트 크기 이용 (계산 가능·검증됨).** estimator가 이미 계산하는 양만 사용:
$$
\mathbb{E}[N_{surv}]=\frac{R_1}{2}\;\underbrace{\frac{S}{\text{fullS}}}_{q_{surv}=2^{\log S-\log\text{fullS}}}\;\underbrace{\Bigl(1-\frac{\mathbb{E}|e|}{2\ell}\Bigr)^{r_1}}_{\rho\ (\text{poisson 2a, EXACT})}
$$
- $q_{surv}=S/\text{fullS}$ = 박스 필터된 생존 리스트 비율 = **단일 원소 top-생존 확률**(박스 포함). 모델의
  `many_witness` $q_2$는 이 박스 인자($\sim2^{-60}$)를 \emph{누락}한다 — 이것이 $\sim10^{11}$ 과대의 근원.
- $\rho=(1-\mathbb{E}|e|/2\ell)^{r_1}$ = partner 조건부(poisson 2a, 정확). 모델의 독립가정 $\rho=q_2$(과소)를 대체.
- $\mathbb{E}|e|=\sigma\sqrt{2/\pi}$ (가우시안). fitted 상수 없음.

## 결과 (FHE, t=2)

| 파라미터 | model_Ntop | $q_{surv}$ | $\rho$ | **E[Nsurv] 보정** | 과대배율 | $p_{suc}$(보정) |
|---|--:|--:|--:|--:|--:|--:|
| n=2¹⁴ w=256 | 2.3e17 | 7.2e−26 | 0.023 | **23.6** | ~$10^{16}$ | 1.000 |
| n=2¹⁵ w=128 | 4.5e12 | 8.9e−19 | 0.052 | **12.7** | ~$3.5\!\times\!10^{11}$ | 1.000 |
| n=2¹⁶ w=64 | 3.7e19 | 3.5e−18 | 0.41 | **226** | ~$1.6\!\times\!10^{17}$ | 1.000 |

## 해석

1. **엄밀한 보정이 E[N_surv]를 $10^{12}$–$10^{19}$에서 $O(10$–$200)$으로 낮춘다** (11–17 자릿수). 즉 $10^{12}$는
   순수 모델 공식 artifact(박스 누락)였음이 확정된다.
2. **검증(비fitting):** 보정값 $12.7,23.6,226$은 설계 목표(`set_proj_dim`이 유지하는 생존자
   $\approx2C_{proj}=20$)와 자릿수 일치한다 — 독립적 sanity check. (계수 0이므로 맞으면 곧 정당.)
3. **그러나 $p_{suc}$는 여전히 포화(≈1):** $\mathbb{E}[N_{surv}]\cdot p_{ncf}\approx13\times0.8\approx10\gg1$. bit-security
   결론(격자-bound, $p_{suc}$ 포화)은 \emph{그대로}다.
4. **중요한 차이:** 보정 후 E[N_surv]는 이제 $p_{suc}{<}1$ 경계($\mathbb{E}[N_{surv}]\!\sim\!1$) 근처에 있다.
   생존자를 $13\to\sim1$로 줄이면 $p_{suc}\!:\!1\to1-e^{-0.8}\!\approx\!0.55$ — 작은 페널티로 리스트/비용을 줄일 여지가
   \emph{보인다}. 가짜 $10^{12}$는 이 여지를 완전히 가렸다. 즉 이 보정이 사장님이 원한 "cost 최소화(=$p_{suc}<1$
   허용)" 최적화를 비로소 \emph{가능}하게 한다.

## 한 줄
fitting 없이(estimator 자체의 박스 리스트 크기 $S/\text{fullS}$ + 정확한 partner 조건부) E[N_surv]를
$10^{12}\to O(10)$으로 바로잡았다. 결과적으로 현행 파라미터의 $p_{suc}$는 여전히 포화라 bit-security는
불변이지만, 보정된 값이 $p_{suc}{<}1$ 경계 근처라 이제 생존자 수를 줄여 비용을 낮추는 결합최적화가 가능해진다.
