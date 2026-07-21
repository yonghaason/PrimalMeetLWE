# c(=C_lsh) 스윕에 따른 bit-security (2026-07-02)

기존 `estimator.py` **미변경**. 새 파일 [estimator/bitsec_c_sweep.py](bitsec_c_sweep.py)가
`estimator.meet_LWE_cost`를 monkey-patch해 모든 (재귀 포함) 호출에서 `C_lsh=c`를 강제한다.
c는 LSH 반복 수 $R_{lsh}=\lceil c/p_{lsh}\rceil$([estimator.py:522](estimator.py#L522))를 정한다.
jensen 해시표 `p_jensen_hardcode_*`는 c=10 원본 그대로 고정(한계, 아래 참조).
bit-security(thinned) $=$ work $-\log_2 p_{suc}^{thin}$, work $=$ cost $+$ builtin.

## 결과 — bit-security(thinned) vs c

| 파라미터 | c=2 | c=5 | **c=10** | c=20 | c=40 |
|---|--:|--:|--:|--:|--:|
| n=2¹⁴ logq=426 w=256 | 119.3 | 119.3 | **119.3** | 119.3 | 120.5 |
| n=2¹⁵ logq=699 w=128 | 126.7 | 126.9 | **127.0** | 127.3 | 128.1 |
| n=2¹⁶ logq=1450 w=64 | 106.3 | 105.0 | **105.0** | 105.0 | 105.7 |

(raw work 값도 동일 — 크립토 스케일에서 thinned $p_{suc}{=}1$ 포화라 bit-security $=$ work.)

참고 $R_{lsh}$(level-2)와 $\mathbb{E}[N_{top}]$ 변화 (n=2¹⁵ 예):
c=2 → R_lsh=5046, E[Ntop]=1.6e12 ; c=10 → R_lsh=762, E[Ntop]=4.5e12 ; c=40 → R_lsh=264, E[Ntop]=1.9e25.

## 해석

1. **bit-security는 c에 거의 불변**이다: c를 $2\to40$(20배) 바꿔도 최대 $\sim1.4$ bit만 움직인다.
   기본값 c=10은 사실상 평탄역(plateau) 위에 있다.
2. **왜:** (a) 추정기가 $(r,w,\beta,d)$를 \emph{재최적화}해 격자-비용 바닥 근처를 유지하므로 LSH 비용 변화를
   흡수한다; (b) 크립토 스케일에서 $\mathbb{E}[N_{top}]$이 커(스윕 전체에서 최소 $424$, 대부분 $\ge10^{12}$)
   thinned $p_{suc}$가 포화라 성공확률 쪽은 c에 둔감하다.
3. **추세:** c가 클수록 반복이 많아져 work가 미세하게 증가($+\sim1$ bit at c=40). 즉 c를 키우면 공격 비용이
   조금 늘어 보안이 살짝 오른다. c를 줄이면(c=2) 거의 그대로거나 미세하게 낮다.
4. **비단조 예외:** n=2¹⁶은 c=2에서 106.3 → c=5–20에서 105.0 → c=40에서 105.7. 중간에서 최적화가 살짝 더
   싼 config를 찾은 것.

## 한계
- jensen 해시표(p_hash)는 c=10 값 고정. 이는 builtin $\log_2 p_{suc}$에만 들어가고 raw 비용엔 안 들어가며,
  크립토 스케일에서 성공이 포화라 결론(c-불변)에 영향 없다. c의 \emph{비용}($R_{lsh}$) 효과는 추정기의 실제
  machinery로 정확히 반영됨.
- MC로 jensen표를 c별로 재계산 시도(scratchpad/jensen\_repro.py)는 c=10에서 원본과 대체로 일치하나($\pm0.05$)
  정확히 재현되진 않아, 방법론 불일치를 피하려 고정을 택함.

## 한 줄
**c(=C_lsh)를 2~40으로 스윕해도 FHE 4셋의 bit-security는 $\le1.4$ bit만 변한다.** c는 민감한 손잡이가
아니며(추정기가 재최적화로 흡수 + 성공확률 포화), 기본 c=10은 평탄역에 있다. 키우면 미세하게 보안↑(비용↑).
