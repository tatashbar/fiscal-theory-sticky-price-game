# Round 10: sustained off-path hikes with long debt. Path: beta(1+i) = Ph for n quarters, then i = 0 for K quarters,
# then the neutral peg. Reports range R, the peak boom c/c* = m_end/min m and the deepest slump = max m/m_end.
import numpy as np, math, sys
from ldfront import path, backing, beta, Pibar, tau
def g2(n,Ph,K,H):
    g=np.ones(H)
    for k in range(1,H):
        g[k]=g[k-1]*((1/Ph) if k<=n else (1/beta if k<=n+K else 1.0))
    return g
def solve(d,F,om,n,Ph,K):
    g=g2(n,Ph,K,n+K+700); lo,hi=1e-14,1e10
    for _ in range(55):
        mid=math.sqrt(lo*hi); m,P,err=path(mid,d,g)
        if backing(m,P,F,om)>=0: lo=mid
        else: hi=mid
    m,P,err=path(lo,d,g); me=m[-1]
    return m.max()/m.min(), me/m.min(), m.max()/me, err
if __name__=="__main__":
    d=float(sys.argv[1]); om=float(sys.argv[2]); F=60*(1-beta*om)
    ns=[int(x) for x in sys.argv[3].split(',')]; Phs=[float(x) for x in sys.argv[4].split(',')]; Ks=[int(x) for x in sys.argv[5].split(',')]
    res=[]
    for n in ns:
        for Ph in Phs:
            for K in Ks:
                R,boom,slump,err=solve(d,F,om,n,Ph,K); res.append((R,n,Ph,K,boom,slump,err))
    res.sort()
    for r in res[:3]:
        print(f"d={d:g} omega={om}: R={r[0]:.5g} n={r[1]} beta(1+i)={r[2]} (i={100*(r[2]/beta-1):.2f}%/q) K={r[3]} boom={r[4]:.4g} slump={r[5]:.4g} err={r[6]:.0e}",flush=True)
