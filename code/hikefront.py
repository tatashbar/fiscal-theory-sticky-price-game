# Round 7: frontier (Theorem F) when the on-path peg is beta(1+i)=Pi'. Off path: i=0 for K periods, then back to the peg.
import numpy as np, math, sys
from cbbound import Mmin
beta,theta,eta,tau=0.99,0.75,6.0,1.0
Pibar=theta**(-1/(eta-1))
def path(lam_t,d,K,Pi,H=None):
    H=H or K+900
    k=np.arange(H+1).astype(float)
    lam=lam_t*beta**(-np.minimum(k,K))*Pi**(-np.maximum(k-K,0))
    P=np.minimum(d*Pibar**k,1/lam); P[0]=d
    g=beta*theta*Pi**(eta-1); gn=g*Pi
    for it in range(800):
        nt=P[-1]**(eta-1)/lam[-1]*gn/(1-gn); dt=P[-1]**(eta-1)*g/(1-g)
        num=np.empty(H+1); den=np.empty(H+1)
        for s in range(H,-1,-1):
            nt=P[s]**(eta-1)/lam[s]+beta*theta*nt; dt=P[s]**(eta-1)+beta*theta*dt; num[s]=nt; den[s]=dt
        p=num/den; Pn=np.empty(H+1); Pn[0]=d
        for s in range(1,H+1):
            Pn[s]=(theta*Pn[s-1]**(1-eta)+(1-theta)*p[s]**(1-eta))**(1/(1-eta))
        err=np.max(np.abs(np.log(Pn/P))); P=0.4*P+0.6*Pn
        if err<1e-11: break
    m=lam*P/(lam_t*d)
    pv=np.sum(beta**k*m)+beta**H*m[-1]*beta/(1-beta)
    return pv,m,err
def best(d,D,K,Pi):
    b=D/(d*tau); lo,hi=1e-10,1e10
    for _ in range(55):
        mid=math.sqrt(lo*hi); pv,m,err=path(mid,d,K,Pi)
        if pv>=b: lo=mid
        else: hi=mid
    pv,m,err=path(lo,d,K,Pi); return m.max(),err
if __name__=="__main__":
    d=float(sys.argv[1]); Pi=float(sys.argv[2]); D=60.0
    lb=Mmin(D/(d*tau)); K0=int(math.log(lb)/math.log(Pibar/beta))
    res=[]
    for K in range(max(0,K0-6),K0+10,2):
        M,err=best(d,D,K,Pi); res.append((M,K,err)); print(f"  K={K} M={M:.5g} err={err:.0e}",flush=True)
    M,K,err=min(res)
    for K2 in [K-1,K+1]:
        if K2>=0: M2,e2=best(d,D,K2,Pi); res.append((M2,K2,e2))
    M,K,err=min(res)
    print(f"RESULT d={d:g} Pi'={Pi} bound={lb:.5g} frontier M={M:.5g} K={K} ratio={M/lb:.4f}",flush=True)
