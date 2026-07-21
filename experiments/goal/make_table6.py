#!/usr/bin/env python3
"""GOAL §7 Table 6 (partial): X_top binomial mismatch for target-conditioned children,
from existing tracked_top_child_* instrumentation. Also the q_cond/q_uncond (§3/§11-Q3) view."""
import csv, os
HERE=os.path.dirname(__file__); RES=os.path.join(HERE,"..","results","goal")
def load(p):
    with open(p) as f: return list(csv.DictReader(f))
def fl(x):
    try:return float(x)
    except:return float('nan')
out=["# §7 Table 6 (partial) — X_top binomial mismatch (target-conditioned child)\n",
     "child type = target-conditioned (tracked children sampled from target level-1 pairs).\n",
     "`Bin-model` = R2·top_single (binomial mean), `model q2`=1-(1-top_single)^R2.\n"]
for tag in ["baseline","tiny","h8w16"]:
    rows=load(os.path.join(RES,f"dist_{tag}.csv"))
    out.append(f"\n### {tag}\n")
    out.append("| q | r1 | R2 | empX_top mean | Bin-model mean | ratio(model/emp) | emp Pr[X>0] | model q2 | ratio | surv&0pair |")
    out.append("|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|")
    for r in rows:
        q=fl(r['q']); r1=fl(r['r1']); R2=fl(r['R2'])
        em=fl(r['tracked_top_child_mean']); mm=fl(r['tracked_top_child_model_mean'])
        ep=fl(r['tracked_top_child_posfrac']); mp=fl(r['tracked_top_child_model_posfrac'])
        z=fl(r['tracked_top_child_survivor_zero_pair_frac'])
        rm=mm/em if em>0 else float('nan'); rp=mp/ep if ep>0 else float('nan')
        out.append(f"| {q:.0f} | {r1:.0f} | {R2:.0f} | {em:.2e} | {mm:.3f} | {rm:.0f} | {ep:.2e} | {mp:.3f} | {rp:.0f} | {z:.3f} |")
# q_cond vs q_uncond view
out.append("\n# §3/§11-Q3 — q_cond vs q_uncond (target child top survival)\n")
out.append("`q_uncond` = emp_q2_single (survivors/R1, 무조건부). `model q2` = model per-child top survival.\n")
out.append("`tracked posfrac` = Pr[sampled target child survives] (역시 무조건부). 둘이 일치하면 model의 과대는 조건부/무조건부 혼동이 아님.\n")
for tag in ["baseline"]:
    rows=load(os.path.join(RES,f"dist_{tag}.csv"))
    out.append("\n### baseline\n")
    out.append("| q | q_uncond(emp_q2_single) | tracked posfrac | model q2 | model/emp |")
    out.append("|--:|--:|--:|--:|--:|")
    for r in rows:
        q=fl(r['q']); qu=fl(r['emp_q2_single']); tp=fl(r['tracked_top_child_posfrac']); mq=fl(r['model_q2'])
        out.append(f"| {q:.0f} | {qu:.2e} | {tp:.2e} | {mq:.3f} | {mq/qu if qu>0 else float('nan'):.0f} |")
txt="\n".join(out)
open(os.path.join(HERE,"table6_q.md"),"w").write(txt); print(txt)
