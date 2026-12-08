# Round 6: long-term nominal debt, geometric maturity F_k = F*omega^k (k>=0), market value at normal prices V=60.
# Lower bound (Theorem M-CB-L(a)): b_L = sum beta^k F_k/(tau*Pibar^k*d) <= S(M).
# Attainment check: zero-rate-episode continuation, K optimized, backing tau*sum beta^k m_k >= sum beta^k m_k F_k/P_{t+k}.
import numpy as np, math, sys
from zlbpolicy import path, beta, tau, Pibar
from cbbound import Mmin
def gap(lam,d,K,F,om,H):
    pv,m,P,err=path(lam,d,K,H=H); k=np.arange(len(m))
    return tau*np.sum(beta**k*m) - np.sum(beta**k*m*F*om**k/P), m
def best(d,K,F,om):
    H=K+2500; lo,hi=1e-12,1e6
    for _ in range(45):
        mid=math.sqrt(lo*hi)
        if gap(mid,d,K,F,om,H)[0]>=0: lo=mid
        else: hi=mid
    return gap(lo,d,K,F,om,H)[1].max()
V=60.0
for d in [float(x) for x in sys.argv[1:]]:
    for om in [0.0,0.9,0.95,0.99]:
        F=V*(1-beta*om); bL=F/(tau*d*(1-beta*om/Pibar)); lb=Mmin(bL)
        K0=math.log(lb)/math.log(Pibar/beta); cache={}
        def f(K):
            if K not in cache: cache[K]=best(d,K,F,om)
            return cache[K]
        lo_,hi_=max(0,int(0.4*K0)),int(2.0*K0)+3
        while hi_-lo_>3:
            m1=lo_+(hi_-lo_)//3; m2=hi_-(hi_-lo_)//3
            if f(m1)<=f(m2): hi_=m2
            else: lo_=m1
        Kb=min(range(lo_,hi_+1),key=f)
        print(f"d={d:g} omega={om}: b_L={bL:.4g} (short-debt b={V/(tau*d):.4g}) lower bound M={lb:.4g}  episode M={f(Kb):.4g} (K={Kb}) ratio={f(Kb)/lb:.3f}",flush=True)
