# Rounds 9-10: long-debt frontier. Off-path continuation after deflation to d: arbitrary lambda multipliers g_k
# (lambda_{t+k} = lambda_t * g_k), i>=0 means g_{k+1} <= g_k / beta. Log utility, (L), mu*chi=1.
# Debt: F_k = F*omega^k due at t+k (k>=0), market value at normal prices V: F = V(1-beta*omega).
# Backing: sum beta^k m_k (tau - F_k/P_{t+k}) >= 0, m_k = lambda_{t+k}P_{t+k}/(lambda_t d). Range R = max m / min m.
import numpy as np, math, sys
beta,theta,eta,tau=0.99,0.75,6.0,1.0
Pibar=theta**(-1/(eta-1))
def bfilt(x,c,tailval):   # y_s = x_s + c*y_{s+1}, y_{H} = tailval  (blockwise, stable)
    H=len(x); y=np.empty(H); carry=tailval; B=80
    for e in range(H,0,-B):
        s0=max(0,e-B); xb=x[s0:e]; n=len(xb); j=np.arange(n)
        w=c**j; cs=np.cumsum((w*xb)[::-1])[::-1]
        y[s0:e]=cs/w + carry*c**(n-j)
        carry=y[s0]
    return y
def ffilt(x,c,y0):        # y_s = c*y_{s-1} + x_s, y_{-1}=y0
    H=len(x); y=np.empty(H); carry=y0; B=80
    for s0 in range(0,H,B):
        xb=x[s0:s0+B]; n=len(xb); j=np.arange(n)
        w=c**(-j); cs=np.cumsum(w*xb)
        y[s0:s0+n]=cs/w + carry*c**(j+1)
        carry=y[s0+n-1]
    return y
def path(lam_t,d,g):
    H=len(g); lam=lam_t*g; Lam=lam[-1]; pbar=1/Lam   # neutral peg at the end: lam constant
    k=np.arange(H)
    P=np.minimum(d*Pibar**k,np.maximum(pbar,d)); P[0]=d
    for it in range(3000):
        x1=P**(eta-1)/lam; x2=P**(eta-1)
        t1=P[-1]**(eta-1)/Lam*beta*theta/(1-beta*theta); t2=P[-1]**(eta-1)*beta*theta/(1-beta*theta)
        num=bfilt(x1,beta*theta,t1); den=bfilt(x2,beta*theta,t2)
        p=num/den
        Y=ffilt((1-theta)*p[1:]**(1-eta),theta,d**(1-eta))
        Pn=np.concatenate(([d],Y**(1/(1-eta))))
        err=np.max(np.abs(np.log(Pn/P))); P=0.5*P+0.5*Pn
        if err<1e-11: break
    m=lam*P/(lam_t*d)
    return m,P,err
def backing(m,P,F,om):
    H=len(m); k=np.arange(H)
    tail=beta**H*m[-1]*(tau/(1-beta) - F*om**H/P[-1]/(1-beta*om))  # P constant after H
    return np.sum(beta**k*m*(tau-F*om**k/P))+tail
def gseq(K,J,delta,H,spos=None):
    # zero rate for k<K (lambda grows 1/beta), at step K->K+1 multiply by delta (delta<1: rate spike), then neutral
    g=np.ones(H); 
    for k in range(1,H):
        g[k]=g[k-1]*(1/beta if k<=K else 1.0)*(delta if k==(K+1 if spos is None else spos) else 1.0)
    return g
def solve(d,F,om,K,delta,H,spos=None):
    g=gseq(K,0,delta,H,spos); lo,hi=1e-12,1e8
    for _ in range(50):
        mid=math.sqrt(lo*hi); m,P,err=path(mid,d,g)
        if backing(m,P,F,om)>=0: lo=mid
        else: hi=mid
    m,P,err=path(lo,d,g)
    return m.max()/m.min(), m.max(), m.min(), err
if __name__=="__main__":
    d=float(sys.argv[1]); om=float(sys.argv[2]); V=60.0; F=V*(1-beta*om); SPOS=int(sys.argv[5]) if len(sys.argv)>5 else None
    import itertools
    res=[]
    for K in [int(x) for x in sys.argv[3].split(',')]:
        for delta in [float(x) for x in sys.argv[4].split(',')]:
            R,U,L,err=solve(d,F,om,K,delta,K+700,SPOS)
            res.append((R,K,delta,U,L,err)); print(f"  K={K} delta={delta} R={R:.5g} max m={U:.4g} min m={L:.4g} err={err:.0e}",flush=True)
    R,K,delta,U,L,err=min(res)
    print(f"BEST d={d:g} omega={om}: R={R:.5g} K={K} delta={delta} U={U:.4g} L={L:.4g}")
