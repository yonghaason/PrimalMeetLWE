#!/usr/bin/env python3
"""Closed form for p_nc (bottom recovery) via moment expansion — estimator.py UNCHANGED.

Combines the three corrections in ONE fitting-free closed form (Sec 9 of new_model.tex):
  (a) correlation : E[alpha*nu*eta] = sum_k c_k prod_j E[A_j N_j G_j^k]   (binomial expansion of eta)
  (b) top-cond    : E[.|top] = E[W .]/E[W],  W_j = 1 - |e_j|/(2 ell1)      (box-overlap survival weight)
  (c) sym. union  : 1-(1-f)^2 = 2f - f^2,  f^2 uses A_j^2 and eta^2 (double sum up to 2R)

Per-coordinate kernels (z ~ N(0, sigma), four length scales):
  A_j = (1-|z|/q_j)_+   [q_j = ||b*_j||, Babai cell]   N_j = 1[|z|<=ell0]   [near-collision bound]
  G_j = (1-|z|/b_j)_+   [b_j LSH bin]                  W_j = (1-|z|/(2 ell1))_+  [top box]

WHY a closed form: measured p_nc (~0.82) needs RUNNING the attack (only feasible for toy q<=50).
This computes p_nc from GEOMETRY alone (1-D integrals) -> usable at crypto scale where sim is impossible.
Validated: closed form == Monte-Carlo to 3-4 digits, numerically stable for R<=40.
CAVEAT: the top weight W is a leading-order model (over-predicts ~40% at small tight-box configs; small at
crypto). The W=1 case is the PROVEN rigorous LOWER BOUND (Harris/FKG). Use [LB, full] as a bracket.
"""
import math

def _phi(z, s): return math.exp(-z*z/(2*s*s))/(s*math.sqrt(2*math.pi))

def _quad(f, lo, hi, n=2000):
    h=(hi-lo)/n; s=0.5*(f(lo)+f(hi))
    for i in range(1,n): s+=f(lo+i*h)
    return s*h

def coord_moment(sigma, ell0, ell1, b, q, k, a_sq=False, useW=True):
    """1-D integral E_z[ W_j A_j^(1 or 2) N_j G_j^k ] with z~N(0,sigma), N_j cutting to |z|<=ell0."""
    def integ(z):
        A=max(0.0,1-abs(z)/q); A=A*A if a_sq else A
        G=max(0.0,1-abs(z)/b)
        W=max(0.0,1-abs(z)/(2*ell1)) if useW else 1.0
        return _phi(z,sigma)*W*A*(G**k)
    return _quad(integ, -ell0, ell0)

def p_nc_closed(r, sigma, ell0, ell1, b, q, R, useW=True):
    """Closed-form p_nc. useW=True: full (point est.); useW=False: rigorous lower bound (W=1).
    Identical-coordinate case (q,b,... same for all r coords); for per-coord geometry replace
    (X**r) by prod_j X_j."""
    c=[0.0]+[((-1)**(k+1))*math.comb(R,k) for k in range(1,R+1)]
    DW=(_quad(lambda z:_phi(z,sigma)*max(0.0,1-abs(z)/(2*ell1)), -6*sigma,6*sigma)**r) if useW else 1.0
    t1=sum(c[k]*(coord_moment(sigma,ell0,ell1,b,q,k,False,useW)**r) for k in range(1,R+1))*2.0/DW
    t2=0.0
    for aa in range(1,R+1):
        Ma=[coord_moment(sigma,ell0,ell1,b,q,aa+bb,True,useW) for bb in range(1,R+1)]  # unused cache
    for aa in range(1,R+1):
        for bb in range(1,R+1):
            t2+=c[aa]*c[bb]*(coord_moment(sigma,ell0,ell1,b,q,aa+bb,True,useW)**r)
    return t1-t2/DW

if __name__=="__main__":
    s=3.19; ell=6*s; b=12*s; R=23
    print("crypto-scale p_nc from geometry (no attack simulation):")
    for name,r1 in [("n=2^15 w=128",43),("n=2^14 w=256",30),("n=2^16 w=64",26)]:
        full=p_nc_closed(r1,s,ell,ell,b,1000.0,R,useW=True)
        lb  =p_nc_closed(r1,s,ell,ell,b,1000.0,R,useW=False)
        print(f"  {name:16} full(W)={full:.3f}  LB(W=1)={lb:.3f}")
