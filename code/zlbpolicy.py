# Round 5: ZLB-episode policy. After a deflation to d (node before households choose c_t),
# set i=0 for K periods (lambda grows at 1/beta), then peg. Log utility, (L), mu*chi=1, c*=1.
# Find smallest boom c_t (=M) that backs debt D with taxes at tau from t on.
import numpy as np, math
from minboom import lammax, beta, theta, eta, tau, Pibar, a
def path(lam_t,d,K,H=None):
    H = H or K+3000
    k=np.arange(H+1); lam=lam_t*beta**(-np.minimum(k,K)); Lam=lam[-1]; pbar=1/Lam
    P=np.minimum(d*Pibar**k, pbar); P[0]=d
    for it in range(500):
        # resets from backward recursion (index 0 = date t; resets at t are bygones)
        num=np.empty(H+1); den=np.empty(H+1)
        nt=pbar**(eta-1)/Lam/(1-beta*theta); dt=pbar**(eta-1)/(1-beta*theta)
        for s in range(H,-1,-1):
            nt=P[s]**(eta-1)/lam[s]+beta*theta*nt; dt=P[s]**(eta-1)+beta*theta*dt
            num[s]=nt; den[s]=dt
        p=num/den
        Pn=np.empty(H+1); Pn[0]=d
        for s in range(1,H+1):
            Pn[s]=(theta*Pn[s-1]**(1-eta)+(1-theta)*p[s]**(1-eta))**(1/(1-eta))
        err=np.max(np.abs(np.log(Pn/P))); P=0.5*P+0.5*Pn
        if err<1e-12: break
    m=lam*P/(lam_t*d)            # = u'(c_{t+k})/u'(c_t)
    pv=np.sum(beta**k*m)+beta**H*m[-1]*beta/(1-beta)   # real PV per unit tax, in units of P_t
    return pv, m, P, err
def best(d,D,K):
    b=D/(d*tau)
    lo,hi=1e-12,1e12   # lam_t; c_t=1/(lam_t d); pv decreasing in lam_t? bisect on log
    for _ in range(80):
        mid=math.sqrt(lo*hi); pv,m,P,err=path(mid,d,K)
        if pv>=b: lo=mid
        else: hi=mid
    pv,m,P,err=path(lo,d,K)
    return 1/(lo*d), m.max(), err
if __name__=="__main__":
    from cbbound import Mmin
    D=60.0
    for d in [0.1,0.01,1e-3,1e-4]:
        b=D/(d*tau); lb=Mmin(b)
        lm=lammax((D-tau*d)/beta,d); Mpeg=1/(lm*d)
        res=[]
        Kmax=int(2*math.log(Mpeg)/math.log(Pibar/beta))+5
        for K in range(0,Kmax+1,max(1,Kmax//25)):
            ct,M,err=best(d,D,K); res.append((M,K,ct,err))
        Mb,Kb,ctb,errb=min(res)
        # refine around Kb
        for K in range(max(0,Kb-Kmax//25),Kb+Kmax//25+1):
            ct,M,err=best(d,D,K); res.append((M,K,ct,err))
        Mb,Kb,ctb,errb=min(res)
        print(f"d={d:g} bound={lb:.4g} peg={Mpeg:.4g} zlb-episode M={Mb:.4g} (K={Kb}, c_t={ctb:.4g}, err={errb:.0e}) ratio zlb/bound={Mb/lb:.3f} peg/zlb={Mpeg/Mb:.3f}",flush=True)
