# period-T price of the nu-episode continuation from P_{T-1}=1 (log, (L), mu chi=1): check monotone in nu
import numpy as np
from minboom import beta, theta, eta
def PT(nu,K,Pm=1.0,H=None):
    H=H or K+2500
    k=np.arange(H+1)  # index 0 = T-1 (given), 1..H = T..
    lam=np.empty(H+1); lam[0]=np.nan; j=k[1:]-1; lam[1:]=nu*beta**(-np.minimum(j,K))
    Lam=lam[-1]; pbar=1/Lam; P=np.full(H+1,pbar); P[0]=Pm
    for it in range(600):
        num=np.empty(H+1); den=np.empty(H+1)
        nt=pbar**(eta-1)/Lam/(1-beta*theta); dt=pbar**(eta-1)/(1-beta*theta)
        for s in range(H,0,-1):
            nt=P[s]**(eta-1)/lam[s]+beta*theta*nt; dt=P[s]**(eta-1)+beta*theta*dt; num[s]=nt; den[s]=dt
        Pn=P.copy()
        for s in range(1,H+1): Pn[s]=(theta*Pn[s-1]**(1-eta)+(1-theta)*(num[s]/den[s])**(1-eta))**(1/(1-eta))
        err=np.max(np.abs(np.log(Pn[1:]/P[1:]))); P=0.5*P+0.5*Pn
        if err<1e-11: break
    return P[1]
for K in []:
    nus=np.exp(np.linspace(np.log(1e-3),np.log(1e3),41))
    v=[PT(n,K,H=K+800) for n in nus]
    dif=np.diff(v); print(K, "strictly decreasing:", bool(np.all(dif<0)), f"range {v[0]:.4g}..{v[-1]:.4g}")
print("check non-increasing, strict where unsaturated")
for K in [0,20,68,150]:
    nus=np.exp(np.linspace(np.log(1e-2),np.log(1e2),61))
    v=np.array([PT(n,K,H=K+800) for n in nus]); dif=np.diff(v)
    unsat=v[:-1]<1.0592238*(1-1e-9)
    print(K, "nonincreasing:",bool(np.all(dif<=1e-14)), "strict where unsaturated:", bool(np.all(dif[unsat]<0)))
