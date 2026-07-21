#!/usr/bin/env python3
"""GOAL §7 Table 6 child-type comparison: target-conditioned vs unconditional random child X_top.
Reads childtype_{tag}.csv (from run_goal_childtype.py)."""
import csv, os
HERE=os.path.dirname(__file__); RES=os.path.join(HERE,"..","results","goal")
def load(p):
    with open(p) as f: return list(csv.DictReader(f))
def fl(x):
    try:return float(x)
    except:return float('nan')
out=["# §7 Table 6 — child-type 비교: target-conditioned vs unconditional random child\n",
     "X_top = top rep-pairs가 그 child를 출력한 횟수. `model`=R2·top_single(binomial mean).\n",
     "질문: target child가 평균(random) child와 다른 분포인가? + 모델 과대는 어디서?\n"]
for tag in ["baseline","tiny","h8w16"]:
    p=os.path.join(RES,f"childtype_{tag}.csv")
    if not os.path.exists(p):
        out.append(f"\n### {tag}: (no data yet)\n"); continue
    rows=load(p)
    out.append(f"\n### {tag}\n")
    out.append("| q | r1 | tgt X_top | rand X_top | tgt/rand | model X_top | model/tgt | tgt surv | rand surv |")
    out.append("|--:|--:|--:|--:|--:|--:|--:|--:|--:|")
    for r in rows:
        q=fl(r['q']); r1=fl(r['r1']); tx=fl(r['tgt_Xtop_mean']); rx=fl(r['rand_Xtop_mean'])
        mx=fl(r['model_Xtop_mean']); ts=fl(r['tgt_survfrac']); rs=fl(r['rand_survfrac'])
        tr = tx/rx if rx>0 else float('nan'); mt = mx/tx if tx>0 else float('nan')
        out.append(f"| {q:.0f} | {r1:.0f} | {tx:.2e} | {rx:.2e} | {tr:.1f} | {mx:.3f} | {mt:.0f} | {ts:.2e} | {rs:.2e} |")
out.append("\n**판정:** tgt/rand≈1이면 target child가 평균 child와 사실상 동일(조건화 무관) → 모델 과대(model/tgt)는 "
           "전적으로 top_pair_inclusion(random-subset 가정) 때문. tgt/rand>1이면 target child가 더 잘 생존(조건화 효과).\n")
txt="\n".join(out)
open(os.path.join(HERE,"table6_childtype.md"),"w").write(txt); print(txt)
