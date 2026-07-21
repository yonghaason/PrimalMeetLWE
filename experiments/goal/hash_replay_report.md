# analytic H(d) vs actual NCF replay (GOAL Q5)
**상태: 부분 — actual replay 미수행, analytic H(d)로 진단.**

본 실험은 각 top-survived pair의 residual $d$에서 analytic $H(d)=1-(1-C(d))^{R_{lsh}}$를 계산했다. 실제 bottom NCF를
독립 hash seed로 replay하여 actual collision/output을 재기록하는 것(GOAL §5)은 \tilde S_1·hash randomness 저장이
필요해 미수행이다.

다만 다음이 hash가 병목이 아님을 시사한다:
- $E[A\,H]\approx E[H]$ (uncond, topcond 모두): $H>0$이면 거의 항상 $A=1$ → admissible과 hash-collision이 같은
  작은 $d$에서 동시에 일어남.
- 별도 stage 분해(`table6_stage.md`)에서 admissible $\approx$ dedup(최종 survivor) → 반복 hash가 admissible pair를
  거의 다 잡음.

→ gap의 원인은 hash 구현이 아니라 (i) $E[A]E[H]$ vs $E[AH]$, (ii) top-conditioning, (iii) symmetric union이다.
actual replay는 후속 검증 항목으로 남긴다.
