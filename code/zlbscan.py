import math, sys
from zlbpolicy import path, beta, tau, Pibar, a
from cbbound import Mmin
from minboom import lammax
def best(d,D,K,iters=45):
    b=D/(d*tau); lo,hi=1e-12,1e6
    for _ in range(iters):
        mid=math.sqrt(lo*hi); pv=path(mid,d,K,H=K+2500)[0]
        if pv>=b: lo=mid
        else: hi=mid
    pv,m,P,err=path(lo,d,K,H=K+2500); return m.max(), 1/(lo*d)
D=60.0
for d in [float(x) for x in sys.argv[1:]]:
    lb=Mmin(D/(d*tau)); lm=lammax((D-tau*d)/beta,d); Mpeg=1/(lm*d)
    K0=math.log(lb)/math.log(Pibar/beta)
    cache={}
    def f(K):
        if K not in cache: cache[K]=best(d,D,K)[0]
        return cache[K]
    # golden-ish integer search on [0.5K0, 1.6K0]
    lo_,hi_=max(0,int(0.5*K0)),int(1.6*K0)+2
    while hi_-lo_>3:
        m1=lo_+(hi_-lo_)//3; m2=hi_-(hi_-lo_)//3
        if f(m1)<=f(m2): hi_=m2
        else: lo_=m1
    Kb=min(range(lo_,hi_+1),key=f); Mb=f(Kb)
    print(f"d={d:g} bound={lb:.5g} zlb={Mb:.5g} (K={Kb}, K0={K0:.1f}) peg={Mpeg:.5g} zlb/bound={Mb/lb:.4f} peg/zlb={Mpeg/Mb:.4f}",flush=True)
