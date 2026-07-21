# GOAL 작업 결과 — 봐야 할 파일 안내 (2026-06-26)

> "Real–이론 성공확률 gap을 event-level로 분해"한 작업(GOAL.md)의 결과 인덱스.
> **원본 파일은 미수정**이며 모든 산출물은 새 파일(`_goal` 접미사 / `experiments/goal/`)에 있다.

## ① 결과부터 보려면 (이 2개면 충분)
| 파일 | 내용 |
|---|---|
| **`new_model.pdf`** | 정식 결과 문서(PDF). 논문식 비교표 + Real/thin/Compressed/Many 곡선그래프(3 config) + §9 개선 막대그래프. **여기부터 보면 됨.** |
| **`experiments/goal/REPORT.md`** | 같은 내용의 마크다운 종합본. GOAL 12개 섹션 전부 + §11 7문항 답 + 표 원수치. |

## ② 핵심 결론 (한 줄)
`Real ≈ 1 − exp(−β·E[N_top])`, β≈0.8 — **9개 config × q-scan(99점)** + Scan A/B + 대표점 repeat=5000 전부에서
|thin−Real| 평균 0.005, 최대 0.018 (R1 70–64680). 9-config 종합표 `summary9.md`.

## ③ 문서 (LaTeX / 컨텍스트)
| 파일 | 내용 |
|---|---|
| `new_model.tex` | `new_model.pdf`의 소스 (`primal_meet_lwe_discussion_summary.tex`와 동일 형식). lualatex로 컴파일. |
| `CONTEXT_HANDOFF.md` | 연구 전체 맥락 + 2026-06-26 UPDATE 절(이번 결과·"bottom 자동→β≈0.8 누적" 교정). |
| `AUDIT.md` | 이전 감사 문서(주장별 태그·코드라인·CI). 본 작업의 출발점. |

## ④ 계측 코드 (무엇을 측정했나)
| 파일 | 내용 |
|---|---|
| `experiments/exec/meet_lwe_matrix_goal.cpp` | **GOAL 전용 계측본.** 원본 대비 추가: N_top 분포(분산·factorial moment), per-n 성공 히스토그램(`NtopDist`/`NtopN` 출력). |
| `build/meet_lwe_matrix_goal` | 위 컴파일 바이너리 (`meet_lwe_matrix_instr`와 분리). |
| `experiments/exec/meet_lwe_matrix.cpp` | **원본 — 미수정(복원됨).** 참고용. |

## ⑤ 드라이버·분석 스크립트 (어떻게 돌렸나)
| 파일 | 역할 |
|---|---|
| `experiments/goal/run_goal_decomp.py` | q-scan 실행 → `dist_*.csv`,`pern_*.csv` (repeat=2000), `--suffix 5` → `dist5_*`(repeat=5000) |
| `experiments/goal/run_goal_scan.py` | Scan A(q고정·r1변경)/B(r1고정·q변경), `--r1-override` 이용 |
| `experiments/goal/analyze_goal.py` | 표4(N_top Poisson)·표5(Pr[suc\|N=n] β fit) 출력 |
| `experiments/goal/ablation.py` | M0→M1→M2 오류상쇄 ablation |
| `experiments/goal/make_compare.py` | 논문식 비교표 + 그래프 좌표 생성 |
| `experiments/goal/make_table6.py` | §7 X_top mismatch + q_cond/q_uncond |
| `experiments/goal/table9_representative.py` | §9 대표 파라미터 표 (`r5` 인자→repeat=5000) |
| `experiments/goal/run_goal_childtype.py` | §7 child-type(target vs random child X_top) 실행 |
| `experiments/goal/make_childtype_table.py` | §7 child-type 표 (`table6_childtype.md`) |
| `experiments/goal/summary9.py` | 9-config thinned 검증 종합 (`summary9.md`) |
| `experiments/goal/run_expand.sh` | 6개 추가 config(d24/d36/h12/m25/m40/w2hi) decomp 실행 |
| `experiments/goal/run_goal_scan.py` | Scan A/B(q·r1 분리), `--r1-override`. baseline+tiny+h8w16 |
| `experiments/goal/scan_summary.py` | Scan A/B 종합 (`scan_summary.md`) — 3-config β상수·p_rep붕괴 |
| `experiments/goal/run_goal_stage.py` | §7 Table 6 stage별(candidate→list-incl→admissible→dedup) → `stage_*.csv`, `table6_stage.md` |

## ⑥ 원자료 (CSV)
`experiments/results/goal/` :
- `dist_{baseline,tiny,h8w16}.csv` / `pern_*` — repeat=2000 전체 q-scan (N_top 분포·per-n)
- `dist5_*` / `pern5_*` — repeat=5000 대표점
- `scanA_baseline.csv` / `scanB_baseline.csv` — q·r1 분리 스캔
- 생성표: `phase1_tables.md`, `phase2_ablation.md`, `table6_q.md`, `table9.md`(2000), `table95.md`(5000)

## ⑥-b Closed-form estimator (GOAL 재작성판: Thin-point / Thin-lower 분리)
| 파일 | 내용 |
|---|---|
| **`closed_form_candidate.py`** | **estimator 구현** — p_adm2_eff, q2_hat, rho_hat, ENtop_hat(직접/곱), beta_hat, psuc_thin_point, psuc_thin_lower(poisson/nb/2nd-moment). mode low/mid/high, 외삽 경고. |
| `closed_form_coefficients.json` | fitted 계수 (f(q), rho, beta, 직접 ENtop) |
| `closed_form_final_report.md` | **핵심 보고서** — 모델 비교(leave-1-config-out) + §11 7문항 답 |
| `professor_update_lower_bound.md` | 교수님 보고용: "point estimator이지 lower bound 아님" |
| `lower_bound_validation.md` | 하한 후보 검증 (2nd-moment만 유효, loose) |
| `adm2_eff_model_report.md` | p_adm2_eff = p_adm2_model/f(q)^r1, f(q)≈0.083q+0.49 |
| `closed_form_validity_range.md` | 적용범위 q∈[10,50], 크립토 외삽 금지 |
| `tiny_scanB_bias_report.md` | overshoot=Poisson aggregation 분해 |
| build 스크립트 | `build_bias.py`(§2), `build_models.py`(§4-7), `build_final.py`(§8-9) |
| 데이터 | `bias_decomposition_all.csv`, `q2_closed_form_eval.csv`, `ENtop_hat_eval.csv`, `rho_fit.csv`, `beta_{hat,low}_eval.csv`, `lower_bound_candidates.csv`, `closed_form_final_eval.csv`, `adm2_eff_fit.csv`, `stage_*.csv` |

**외삽 검증 (R1 22× larger, extrapolation_test_report.md):** 구조(β·Poisson·list-inclusion) 성립, E[N_top] 예측만 degrade → Thin-point MAE 0.11(Compressed 0.22보다 2× 정확), 2nd-moment 하한 유효.

**핵심 결과 (held-out, leave-1-config-out):** Thin-point MAE 0.074 (< Compressed 0.105) = point estimator;
Thin-lower(Paley-Zygmund 2nd-moment)만 유효 하한(Real 초과 0%)이나 loose(MAE 0.21). Thin overshoot 원인 = Poisson aggregation.

## ⑦ 아직 안 한 것 (선택, estimator 식엔 불필요)
- §3의 `α=Pr[C_j]`/`τ=Pr[T_j|C_j]` 단독 분리, §7 Table 6의 child-type·stage별 분해, Scan C/D의 tiny/h8w16 확장
  — 모두 NCF 내부 새 카운터가 필요한 deep instrumentation.
- (다음 본 단계) 검증식 `1−exp(−β·E[N_top])`을 `estimator/estimator.py`에 closed-form 반영.
