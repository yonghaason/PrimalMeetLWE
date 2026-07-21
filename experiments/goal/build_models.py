#!/usr/bin/env python3
"""GOAL §4-7 closed-form parameter models (pure-Python OLS; no numpy).
Builds: p_adm2_eff (f(q)), q2_hat, rho_hat, beta_hat/beta_low.
Leave-one-config-out validation. Writes eval CSVs + coefficients.json."""
import csv, os, math, json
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
# ---- pure-python OLS (normal equations, Gaussian elimination) ----
def ols(X,y):
    n=len(X[0]); A=[[0.0]*n for _ in range(n)]; bb=[0.0]*n
    for xi,yi in zip(X,y):
        for a in range(n):
            bb[a]+=xi[a]*yi
            for c in range(n): A[a][c]+=xi[a]*xi[c]
    # solve A coef = bb
    M=[row[:]+[bb[i]] for i,row in enumerate(A)]
    for col in range(n):
        piv=max(range(col,n),key=lambda r:abs(M[r][col]))
        M[col],M[piv]=M[piv],M[col]
        if abs(M[col][col])<1e-12: M[col][col]=1e-12
        d=M[col][col]; M[col]=[v/d for v in M[col]]
        for r in range(n):
            if r!=col:
                f=M[r][col]; M[r]=[a-f*b for a,b in zip(M[r],M[col])]
    return [M[i][n] for i in range(n)]
def predict(coef,x): return sum(c*xi for c,xi in zip(coef,x))

# ---------- gather all points ----------
pts=[]
for tag in CONFIGS:
    dist={int(fl(r['q'])):r for r in load(os.path.join(RES,f"dist_{tag}.csv"))}
    pern={}
    for r in load(os.path.join(RES,f"pern_{tag}.csv")):
        pern.setdefault(int(fl(r['q'])),[]).append((int(fl(r['n'])),int(fl(r['runs'])),int(fl(r['succ']))))
    stagef=os.path.join(RES,f"stage_{tag}.csv")
    stage={int(fl(r['q'])):r for r in load(stagef)} if os.path.exists(stagef) else {}
    for q,d in dist.items():
        bpos=[(n,ru,su) for n,ru,su in pern.get(q,[]) if n>0]
        if not bpos: continue
        p=dict(tag=tag,q=q,r1=int(fl(d['r1'])),R1=fl(d['R1']),R2=fl(d['R2']),
            q2_emp=fl(d['emp_q2_single']),rho_emp=fl(d['emp_rho']),beta_emp=fitb(bpos),
            meanN=fl(d['nd_mean']),model_q2=fl(d['model_q2']),model_top_single=fl(d['model_top_single']),
            p_adm2=fl(d['p_adm2']),p_hash2=fl(d['p_hash2']),real=fl(d['real']),compressed=fl(d['compressed']))
        if q in stage:
            s=stage[q]; li=fl(s['listincl_mean']); ad=fl(s['admiss_mean'])
            p['emp_padm_perpair']=ad/li if li else float('nan')   # empirical p_adm2*p_hash2 per list-incl pair
            p['model_padm_perpair']=fl(s.get('model_Xtop_mean',0))/li if li else float('nan')
            p['top_pair_incl']=fl(s['model_listincl'])/fl(s['candidate_R2'])
        pts.append(p)
print(f"gathered {len(pts)} points ({len([p for p in pts if 'emp_padm_perpair' in p])} with stage)")

coeffs={}

# ========== §4 p_adm2_eff : f(q) per-coordinate admissibility overestimate ==========
spts=[p for p in pts if p.get('emp_padm_perpair',0)>0 and p.get('model_padm_perpair',0)>0]
# f(q) = (model/emp)^(1/r1); fit f = a*q+b
fq=[((p['model_padm_perpair']/p['emp_padm_perpair'])**(1.0/p['r1']),p['q']) for p in spts]
Xf=[[q,1.0] for _,q in fq]; yf=[f for f,_ in fq]
fa,fb=ols(Xf,yf)
coeffs['f_q_linear']={'a':fa,'b':fb,'form':'f(q)=a*q+b','range_q':[10,50],
    'note':'per-coordinate admissibility overestimate; p_adm2_eff = model_padm / f(q)^r1'}
resf=[abs(f-(fa*q+fb)) for f,q in fq]
print(f"[§4] f(q)=({fa:.4f})q+({fb:.3f}); stage pts={len(spts)}; max|resid|={max(resf):.3f}")

# ========== §6 rho_hat : log(boost) ~ a + b*r1 + c*logR1 + d*logR2 + e*logq ==========
rpts=[p for p in pts if p['q2_emp']>0 and p['rho_emp']>0]
def rfeat(p): return [1.0,p['r1'],math.log(p['R1']),math.log(p['R2']),math.log(p['q'])]
Xr=[rfeat(p) for p in rpts]; yr=[math.log(p['rho_emp']/p['q2_emp']) for p in rpts]
rcoef=ols(Xr,yr)
coeffs['rho_boost_loglinear']={'coef':rcoef,'feat':['1','r1','logR1','logR2','logq'],
    'form':'log(rho/q2) = c·feat ; rho_hat=min(1, exp(pred)*q2_hat)'}
# leave-one-config-out rho eval
rho_rows=[]
for hold in CONFIGS:
    tr=[p for p in rpts if p['tag']!=hold]; te=[p for p in rpts if p['tag']==hold]
    if not te: continue
    cc=ols([rfeat(p) for p in tr],[math.log(p['rho_emp']/p['q2_emp']) for p in tr])
    for p in te:
        boost=math.exp(predict(cc,rfeat(p))); rho_hat=min(1.0,boost*p['q2_emp'])
        rho_rows.append(dict(tag=p['tag'],q=p['q'],r1=p['r1'],rho_emp=round(p['rho_emp'],4),
            rho_hat=round(rho_hat,4),boost_emp=round(p['rho_emp']/p['q2_emp'],3),boost_hat=round(boost,3),
            logerr=round(math.log(max(rho_hat,1e-9)/p['rho_emp']),3)))
with open(os.path.join(RES,"rho_fit.csv"),"w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(rho_rows[0].keys())); w.writeheader(); [w.writerow(r) for r in rho_rows]
import statistics as st
print(f"[§6] rho leave-1-config-out: mean|logerr|={st.mean([abs(r['logerr']) for r in rho_rows]):.3f}")

# ========== §7 beta_hat / beta_low : logit(beta) ~ a + b/r1 + c logq + d logR1 + e logR2 ==========
bpts=[p for p in pts if 0<p['beta_emp']<1]
def bfeat(p): return [1.0,1.0/p['r1'],math.log(p['q']),math.log(p['R1']),math.log(p['R2'])]
def logit(x): return math.log(x/(1-x))
def ilogit(z): return 1/(1+math.exp(-z))
Xb=[bfeat(p) for p in bpts]; yb=[logit(p['beta_emp']) for p in bpts]
bcoef=ols(Xb,yb)
# residual std for lower band
resid=[logit(p['beta_emp'])-predict(bcoef,bfeat(p)) for p in bpts]
rstd=st.pstdev(resid)
coeffs['beta_logit_linear']={'coef':bcoef,'feat':['1','1/r1','logq','logR1','logR2'],
    'resid_std':rstd,'beta_low_z':1.645,'form':'logit(beta)=c·feat ; beta_low=ilogit(pred-1.645*std)'}
beta_rows=[]
for hold in CONFIGS:
    tr=[p for p in bpts if p['tag']!=hold]; te=[p for p in bpts if p['tag']==hold]
    if not te: continue
    cc=ols([bfeat(p) for p in tr],[logit(p['beta_emp']) for p in tr])
    rr=[logit(p['beta_emp'])-predict(cc,bfeat(p)) for p in tr]; rs=st.pstdev(rr)
    for p in te:
        z=predict(cc,bfeat(p)); bmid=ilogit(z); blow=ilogit(z-1.645*rs)
        beta_rows.append(dict(tag=p['tag'],q=p['q'],r1=p['r1'],beta_emp=round(p['beta_emp'],4),
            beta_mid=round(bmid,4),beta_low=round(blow,4),beta_const085=0.85))
with open(os.path.join(RES,"beta_hat_eval.csv"),"w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(beta_rows[0].keys())); w.writeheader(); [w.writerow(r) for r in beta_rows]
# beta_low must not exceed beta_emp (no-overshoot on beta)
nov=sum(1 for r in beta_rows if r['beta_low']<=r['beta_emp']+1e-9)
print(f"[§7] beta leave-1-out: mean|beta_mid-emp|={st.mean([abs(r['beta_mid']-r['beta_emp']) for r in beta_rows]):.3f}; "
      f"beta_low<=emp in {nov}/{len(beta_rows)}")
with open(os.path.join(RES,"beta_low_eval.csv"),"w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=["tag","q","r1","beta_emp","beta_low"]); w.writeheader()
    [w.writerow({k:r[k] for k in ["tag","q","r1","beta_emp","beta_low"]}) for r in beta_rows]

# ========== §5 q2_hat eval (closed-form via f(q)) ==========
def q2hat_of(p, fa_, fb_):
    mu = p['R2'] * p['model_top_single'] / ((fa_*p['q']+fb_)**p['r1'])
    return 1.0 - math.exp(-mu)
q2_rows=[]
for hold in CONFIGS:
    tr=[p for p in spts if p['tag']!=hold]; te=[p for p in pts if p['tag']==hold and p['q2_emp']>0]
    if not tr or not te: continue
    fqt=[((p['model_padm_perpair']/p['emp_padm_perpair'])**(1.0/p['r1']),p['q']) for p in tr]
    ca,cb=ols([[q,1.0] for _,q in fqt],[f for f,_ in fqt])
    for p in te:
        qh=q2hat_of(p,ca,cb)
        q2_rows.append(dict(tag=p['tag'],q=p['q'],r1=p['r1'],q2_emp=f"{p['q2_emp']:.3e}",
            q2_model=f"{p['model_q2']:.3e}",q2_hat=f"{qh:.3e}",
            log_model_over_emp=round(math.log10(p['model_q2']/p['q2_emp']),2) if p['q2_emp']>0 else '',
            log_hat_over_emp=round(math.log10(qh/p['q2_emp']),2) if (p['q2_emp']>0 and qh>0) else ''))
if q2_rows:
    with open(os.path.join(RES,"q2_closed_form_eval.csv"),"w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(q2_rows[0].keys())); w.writeheader(); [w.writerow(r) for r in q2_rows]
    mh=st.mean([abs(r['log_hat_over_emp']) for r in q2_rows if r['log_hat_over_emp']!=''])
    mm=st.mean([abs(r['log_model_over_emp']) for r in q2_rows if r['log_model_over_emp']!=''])
    print(f"[§5] q2_hat leave-1-out mean|log10(hat/emp)|={mh:.3f}  vs model {mm:.3f}")

# ========== §6b DIRECT E[N_top] calibration (avoids q2*rho compounding) ==========
# log(E_emp[N_top]) ~ a + b*log(model_Ntop) + c*r1 + d*log q   (model_Ntop = K*model_q2^2)
epts=[p for p in pts if p['meanN']>0]
def efeat(p):
    K=p['R1']/2.0; mNtop=K*p['model_q2']**2
    return [1.0, math.log(mNtop), p['r1'], math.log(p['q'])]
Xe=[efeat(p) for p in epts]; ye=[math.log(p['meanN']) for p in epts]
ecoef=ols(Xe,ye)
coeffs['ENtop_direct_loglinear']={'coef':ecoef,'feat':['1','log(K*model_q2^2)','r1','logq'],
    'form':'log E[N_top] = c·feat'}
en_rows=[]
for hold in CONFIGS:
    tr=[p for p in epts if p['tag']!=hold]; te=[p for p in epts if p['tag']==hold]
    if not te: continue
    cc=ols([efeat(p) for p in tr],[math.log(p['meanN']) for p in tr])
    for p in te:
        Edir=math.exp(predict(cc,efeat(p)))
        # product method (q2_hat * rho_hat)
        en_rows.append(dict(tag=p['tag'],q=p['q'],r1=p['r1'],
            ENtop_emp=round(p['meanN'],4),ENtop_direct=round(Edir,4),
            model_Ntop=round(p['R1']/2.0*p['model_q2']**2,2),
            logerr_direct=round(math.log10(Edir/p['meanN']),3),
            logerr_model=round(math.log10((p['R1']/2.0*p['model_q2']**2)/p['meanN']),3)))
with open(os.path.join(RES,"ENtop_hat_eval.csv"),"w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(en_rows[0].keys())); w.writeheader(); [w.writerow(r) for r in en_rows]
print(f"[§6b] ENtop direct leave-1-out mean|log10(hat/emp)|={st.mean([abs(r['logerr_direct']) for r in en_rows]):.3f} "
      f"vs model {st.mean([abs(r['logerr_model']) for r in en_rows]):.3f}")

json.dump(coeffs,open(os.path.join(HERE,"closed_form_coefficients.json"),"w"),indent=2)
print("\n-> q2_closed_form_eval.csv, ENtop_hat_eval.csv, rho_fit.csv, beta_hat_eval.csv, beta_low_eval.csv, closed_form_coefficients.json")
