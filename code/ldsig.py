# Round 12: CRRA utility u'(c) = c^{-sigma}, linear labor cost (L), mu*chi = 1, c* = 1 at lambda*P = 1.
# Consumption c = (lambda P)^{-1/sigma}. Reset: mu*chi/p = weighted mean of lambda with weights (beta*theta)^j c_j P_j^eta,
# i.e. p = sum (bt)^j lam^{-1/s} P^{eta-1/s} / sum (bt)^j lam^{1-1/s} P^{eta-1/s}. sigma = 1 reproduces ldfront.path.
# Backing and the range R are in marginal-utility units m_k = lambda_{t+k}P_{t+k}/(lambda_t d); consumption range = R^{1/sigma}.
import numpy as np, math, sys
from ldfront import bfilt, ffilt, backing, beta, theta, eta, tau, Pibar
def path(lam_t,d,g,sig):
    H=len(g); lam=lam_t*g; Lam=lam[-1]
    k=np.arange(H); P=np.minimum(d*Pibar**k,np.maximum(1/Lam,d)); P[0]=d
    e=eta-1/sig; bt=beta*theta
    for it in range(4000):
        # scale to avoid overflow: work with logs relative to the last period
        lw=-np.log(lam)/sig+e*np.log(P); lw-=lw[-1]
        w=np.exp(lw)
        tw=bt/(1-bt)   # tail: lam, P constant after H
        num=bfilt(w,bt,tw); den=bfilt(w*lam,bt,tw*Lam)
        p=num/den
        Y=ffilt((1-theta)*p[1:]**(1-eta),theta,d**(1-eta))
        Pn=np.concatenate(([d],Y**(1/(1-eta))))
        err=np.max(np.abs(np.log(Pn/P))); P=0.5*P+0.5*Pn
        if err<1e-11: break
    m=lam*P/(lam_t*d)
    return m,P,err
def g2(n,Ph,K,H):
    g=np.ones(H)
    for k in range(1,H):
        g[k]=g[k-1]*((1/Ph) if k<=n else (1/beta if k<=n+K else 1.0))
    return g
def solve(d,F,om,n,K,sig,Ph=None,tail=700):
    Ph=Pibar if Ph is None else Ph
    g=g2(n,Ph,K,n+K+tail); lo,hi=1e-14,1e10
    for _ in range(55):
        mid=math.sqrt(lo*hi); m,P,err=path(mid,d,g,sig)
        if backing(m,P,F,om)>=0: lo=mid
        else: hi=mid
    m,P,err=path(lo,d,g,sig)
    return m.max()/m.min(), m[-1]/m.min(), m.max()/m[-1], err
if __name__=="__main__":
    d=float(sys.argv[1]); om=float(sys.argv[2]); sig=float(sys.argv[3]); F=60*(1-beta*om)
    ns=[int(x) for x in sys.argv[4].split(',')]; Ks=[int(x) for x in sys.argv[5].split(',')]
    res=[]
    for n in ns:
        for K in Ks:
            r=solve(d,F,om,n,K,sig); res.append((r[0],n,K)+r[1:]); print(f"  n={n} K={K} R={r[0]:.6g} err={r[3]:.0e}",flush=True)
    res.sort(); r=res[0]
    print(f"BEST d={d:g} omega={om} sigma={sig}: R={r[0]:.6g} n={r[1]} K={r[2]} boom={r[3]:.5g} slump={r[4]:.5g} err={r[5]:.0e}")
