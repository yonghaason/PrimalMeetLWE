#!/usr/bin/env python3
"""GOAL §8+§9 final validation: all models, leave-one-config-out, metrics.
Outputs closed_form_final_eval.csv, lower_bound_candidates.csv, and prints a summary."""
import csv, os, math, statistics as st
HERE=os.path.dirname(__file__); RES=os.path.join(HERE,"..","results","goal")
CONFIGS=["baseline","tiny","h8w16","d24","d36","h12","m25","m40","w2hi"]
def load(p):
    with open(p) as f: return list(csv.DictReader(f))
def fl(x):
    try:return float(x)
    except:return float('nan')
def fitb(pn):
    best,bl=float('nan'),-1e18
    for i in range(1,2000):
        b=i/2000;ll=0
        for n,ru,su in pn:
            if n<=0:continue
            x=min(max(1-(1-b)**n,1e-12),1-1e-12);ll+=su*math.log(x)+(ru-su)*math.log(1-x)
        if ll>bl:bl,best=ll,b
    return best
def ols(X,y):
    n=len(X[0]);A=[[0.0]*n for _ in range(n)];bb=[0.0]*n
    for xi,yi in zip(X,y):
        for a in range(n):
            bb[a]+=xi[a]*yi
            for c in range(n):A[a][c]+=xi[a]*xi[c]
    Mx=[r[:]+[bb[i]] for i,r in enumerate(A)]
    for col in range(n):
        piv=max(range(col,n),key=lambda r:abs(Mx[r][col]));Mx[col],Mx[piv]=Mx[piv],Mx[col]
        if abs(Mx[col][col])<1e-12:Mx[col][col]=1e-12
        d=Mx[col][col];Mx[col]=[v/d for v in Mx[col]]
        for r in range(n):
            if r!=col:
                f=Mx[r][col];Mx[r]=[a-f*b for a,b in zip(Mx[r],Mx[col])]
    return [Mx[i][n] for i in range(n)]
def pred(c,x): return sum(a*xi for a,xi in zip(c,x))
def logit(x): return math.log(x/(1-x))
def ilogit(z): return 1/(1+math.exp(-z))
def wilson_lo(p,n,z=1.645):
    if n<=0: return 0.0
    d=1+z*z/n; c=(p+z*z/(2*n))/d; h=(z*math.sqrt(p*(1-p)/n+z*z/(4*n*n)))/d; return max(0.0,c-h)

# gather
pts=[]
for tag in CONFIGS:
    dist={int(fl(r['q'])):r for r in load(os.path.join(RES,f"dist_{tag}.csv"))}
    pern={}
    for r in load(os.path.join(RES,f"pern_{tag}.csv")):
        pern.setdefault(int(fl(r['q'])),[]).append((int(fl(r['n'])),int(fl(r['runs'])),int(fl(r['succ']))))
    sf=os.path.join(RES,f"stage_{tag}.csv"); stage={int(fl(r['q'])):r for r in load(sf)} if os.path.exists(sf) else {}
    for q,d in dist.items():
        bpos=[(n,ru,su) for n,ru,su in pern.get(q,[]) if n>0]
        if not bpos: continue
        p=dict(tag=tag,q=q,r1=int(fl(d['r1'])),R1=fl(d['R1']),R2=fl(d['R2']),meanN=fl(d['nd_mean']),
            vom=fl(d['nd_var_over_mean']),beta_emp=fitb(bpos),model_q2=fl(d['model_q2']),
            model_top_single=fl(d['model_top_single']),real=fl(d['real']),
            original=fl(d['original']),compressed=fl(d['compressed']),repeat=int(fl(d['repeat'])))
        if q in stage:
            s=stage[q];li=fl(s['listincl_mean'])
            p['emp_pp']=fl(s['admiss_mean'])/li if li else float('nan')
            p['mdl_pp']=fl(s.get('model_Xtop_mean',0))/li if li else float('nan')
        pts.append(p)

def fit_fold(tr):
    sp=[p for p in tr if p.get('emp_pp',0)>0 and p.get('mdl_pp',0)>0]
    fa,fb=ols([[p['q'],1.0] for p in sp],[ (p['mdl_pp']/p['emp_pp'])**(1.0/p['r1']) for p in sp]) if sp else (0.083,0.488)
    ef=lambda p:[1.0,math.log(p['R1']/2*p['model_q2']**2),p['r1'],math.log(p['q'])]
    ec=ols([ef(p) for p in tr],[math.log(p['meanN']) for p in tr])
    bp=[p for p in tr if 0<p['beta_emp']<1]
    bf=lambda p:[1.0,1.0/p['r1'],math.log(p['q']),math.log(p['R1']),math.log(p['R2'])]
    bc=ols([bf(p) for p in bp],[logit(p['beta_emp']) for p in bp])
    rstd=st.pstdev([logit(p['beta_emp'])-pred(bc,bf(p)) for p in bp])
    return dict(fa=fa,fb=fb,ec=ec,ef=ef,bc=bc,bf=bf,rstd=rstd)

def preds(p,M):
    K=p['R1']/2.0
    ENt=math.exp(pred(M['ec'],M['ef'](p)))               # direct E[N_top] mid
    z=pred(M['bc'],M['bf'](p)); bmid=ilogit(z); blow=ilogit(z-1.645*M['rstd'])
    ENlow=0.7*ENt
    tp=1-math.exp(-bmid*ENt)
    lam=blow*ENlow
    lp=1-math.exp(-lam)
    vom=max(p['vom'],1.0001)
    kap=ENlow/(vom-1.0) if vom>1 else 1e9
    lnb=1-(1+lam/kap)**(-kap) if vom>1 else lp
    EY=lam; VarY=max(lam,vom*lam); l2m=EY*EY/(VarY+EY*EY) if EY>0 else 0.0
    # thin-oracle for reference
    toq=1-math.exp(-p['beta_emp']*p['meanN'])
    return dict(ENt=ENt,bmid=bmid,blow=blow,thin_point=tp,thin_oracle=toq,
                low_pois=lp,low_nb=lnb,low_2m=l2m)

rows=[]
for hold in CONFIGS:
    tr=[p for p in pts if p['tag']!=hold]; M=fit_fold(tr)
    for p in [p for p in pts if p['tag']==hold]:
        P=preds(p,M); rlo=wilson_lo(p['real'],p['repeat'])
        rows.append(dict(tag=p['tag'],q=p['q'],r1=p['r1'],Real=round(p['real'],4),RealLoCI=round(rlo,4),
            Original=round(p['original'],4),Compressed=round(p['compressed'],4),
            ThinOracle=round(P['thin_oracle'],4),ThinPoint=round(P['thin_point'],4),
            ThinLowPois=round(P['low_pois'],4),ThinLowNB=round(P['low_nb'],4),ThinLow2M=round(P['low_2m'],4),
            ENtop_hat=round(P['ENt'],3),ENtop_emp=round(p['meanN'],3),beta_mid=round(P['bmid'],3)))
cols=list(rows[0].keys())
with open(os.path.join(RES,"closed_form_final_eval.csv"),"w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=cols);w.writeheader();[w.writerow(r) for r in rows]
with open(os.path.join(RES,"lower_bound_candidates.csv"),"w",newline="") as f:
    lc=["tag","q","r1","Real","RealLoCI","ThinLowPois","ThinLowNB","ThinLow2M","Original"]
    w=csv.DictWriter(f,fieldnames=lc);w.writeheader();[w.writerow({k:r[k] for k in lc}) for r in rows]

def metrics(key):
    e=[r[key]-r['Real'] for r in rows]
    mae=st.mean(abs(x) for x in e); over=max(e); under=min(e)
    frac_above=sum(1 for r in rows if r[key]>r['Real'])/len(rows)
    frac_above_ci=sum(1 for r in rows if r[key]>r['RealLoCI'])/len(rows)
    return mae,over,under,frac_above,frac_above_ci
print(f"{'model':12s} {'MAE':>7} {'maxOver':>8} {'maxUnder':>9} {'%>Real':>7} {'%>RealLoCI':>10}")
for k in ['Original','Compressed','ThinOracle','ThinPoint','ThinLowPois','ThinLowNB','ThinLow2M']:
    mae,ov,un,fa,fc=metrics(k)
    print(f"{k:12s} {mae:>7.4f} {ov:>+8.3f} {un:>+9.3f} {fa*100:>6.0f}% {fc*100:>9.0f}%")
print("\n-> closed_form_final_eval.csv, lower_bound_candidates.csv  (leave-one-config-out)")
