# E[N_surv] 과대추정의 진단과 fitting 없는 엄밀한 수정 (2026-07-02)

## 1. 진단 (데이터, `experiments/results/goal/dist_baseline.csv`)

baseline q=10 기준:

| 양 | 실측 | 모델 | 과대배율 |
|---|--:|--:|--:|
| E[N_surv] (top_target_class_mean) | 0.159 | 9.86 (model_Ntop) | **62×** |
| q2 (per-child top 생존) | 3.15e−5 (emp_q2_single) | 0.045 (model_q2) | **1432×** |
| per-rep 단일 성공 $\bar p$ | ~1.6e−6 (역산) | 2.3e−3 | ~1400× |

즉 과대의 대부분은 **per-representation 단일 top-생존 확률**과 그 **$R_2$-witness union**에 있다.

## 2. 근본 원인: 평균대입 독립가정 (mean-plug)

현재 `estimator.py`는
$$q_2 = 1-(1-\bar p)^{R_2},\qquad \bar p=\mathbb{E}_e[p(e)]$$
로 계산한다 (`many_witness_success`). 이는 $R_2$개 표현을 **독립 Bernoulli($\bar p$)** 로 본다.
그러나 표현들은 **같은 target residual $e=[Ms]$** 를 공유한다 — $e$가 나쁘면 \emph{모두} 실패한다.
$f(p)=1-(1-p)^{R_2}$가 오목이므로 Jensen에 의해 $\mathbb{E}_e[1-(1-p(e))^{R_2}]\le 1-(1-\bar p)^{R_2}$
(항상 과대). 게다가 $\bar p$ 자체도 좌표 결합·admissibility를 근사해 과대.

## 3. 엄밀한 수정 (fitting 없음) — moment / 포함–배제 전개

$p(e)=\prod_{j=1}^{r}c_j(e_j)$ (좌표 독립)일 때, 이항정리로 **정확히**:
$$
\boxed{\;q_2 \;=\; \mathbb{E}_e\!\bigl[1-(1-p(e))^{R_2}\bigr]
   \;=\; 1-\sum_{k=0}^{R_2}\binom{R_2}{k}(-1)^k\prod_{j=1}^{r}\mathbb{E}_{e_j}\!\bigl[c_j(e_j)^k\bigr]\;}
$$
각 $\mathbb{E}[c_j^k]$는 (알려진) residual 분포 위 **1차원 적분**. 잘 알려진 기법이고 **fitted 상수 0개**.
mean-plug는 여기서 $\mathbb{E}[c_j^k]\approx(\mathbb{E}c_j)^k$로 근사한 것(= 오류의 출처).

### 검증 (통제 실험, `scratchpad/moment_demo.py`)
공유 오차 $e$, $p(e)=\prod_j(1-|e_j|/2\ell)_+$, $R$-witness union:

| r | R | mean-plug | **moment(전개)** | Monte-Carlo | mp/MC |
|--:|--:|--:|--:|--:|--:|
| 6 | 20 | 0.907 | **0.700** | 0.699 | 1.3 |
| 10| 20 | 0.410 | **0.313** | 0.313 | 1.3 |
| 12| 70 | 0.720 | **0.497** | 0.497 | 1.4 |
| 15| 70 | 0.371 | **0.271** | 0.271 | 1.4 |

**moment 전개 = Monte-Carlo (3–4자리 일치)** → 공식이 정확·비fitting임을 확인. mean-plug은 과대.

## 4. 완전한 fix = (A) 올바른 단일-rep 확률 + (B) moment union

위 통제 예제의 과대는 1.3배지만 실측은 1432배다. 차이는 **단일-rep 성공 $p(e)$의 분포가 실제로는
훨씬 0에 몰려 있어서**(공유 admissibility가 하드에 가까움) union 과대가 커지고, $\bar p$ 자체도 과대이기
때문이다. 따라서 완전한 수정은 두 부분:

- **(A) 단일-rep 확률을 좌표 적분으로 정확히:** 현행 곱 $p_{adm}\cdot p_{hash}$ 대신, 공유 residual $e$의
  좌표별 성공 $c_j(e_j)$(박스·admissibility·hash 기하에서 유도)를 두고 $\mathbb{E}_e$ 및 그 $k$차 모멘트를
  1D 적분으로 계산. 이것이 prior work에서 **fitting했던 $f(q)^{r_1}$ 보정을 대체**한다(비fitting).
- **(B) union을 moment 전개로:** §3 공식.

두 부분 모두 1D 적분만 필요하고 fitted 상수가 없다.

## 5. 구현·검증 권장 (다음 단계)

1. 새 파일 `entop_moment.py` (estimator.py 미변경): estimator의 좌표 기하(GSnorm, $\ell^{(1)}$, $b_{lsh}$,
   오차 $\sigma$)로부터 좌표별 $c_j(\cdot)$와 그 모멘트 $\mathbb{E}[c_j^k]$를 1D 적분, §3으로 $q_2$,
   그리고 $\mathbb{E}[N_{surv}]=(R_1/2)\,q_2\,\rho$ (partner correlation $\rho$도 같은 방식의 조건부 적분).
2. GOAL 9개 config의 `emp_q2_single`, `top_target_class_mean`에 대해 **fitting 없이** 검증
   (계수 0개이므로 맞으면 곧 정당성).
3. estimator에 반영해 $\mathbb{E}[N_{surv}]$가 $O(1)$로 내려가는지, 그때 $p_{suc}<1$을 허용한 결합
   비용최소화(min work$-\log_2 p_{suc}$)에서 bit-security가 어떻게 바뀌는지 측정.

## 한 줄
E[N_surv] 과대는 many-witness의 **평균대입 독립가정**(공유 residual 무시)이 핵심이고, 엄밀한 수정은
**moment/포함–배제 전개**(정확·비fitting, 통제 실험서 MC와 일치)로 union을, **좌표별 1D 적분**으로 단일-rep
확률을 계산하는 것이다. prior의 fitted $f(q)$·회귀계수는 이 좌표 적분으로 전부 대체된다.
