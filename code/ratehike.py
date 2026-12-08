# Round 7: permanent, unexpected rise in the peg at date 0 (beta(1+i) from 1 to Pi'), log utility, (L), mu*chi=1.
# Selected (fiscal-theory) outcome: lambda_k = lambda_0 * Pi'^{-k}; lambda_0 pinned by valuation of nominal debt
# with geometric maturity F_k = F*omega^k (omega=0: one-period). Real surplus s fixed. Initial steady state P_{-1}=1.
import numpy as np, math
beta,theta,eta=0.99,0.75,6.0
def prices(lam0,Pi,H=2500):
    k=np.arange(H); lam=lam0*Pi**(-k.astype(float))
    P=(1/lam)*0.5+0.5   # guess
    for it in range(2000):
        # tail beyond H: P grows at Pi, lam falls at Pi -> sum_j (beta theta)^j P^{eta-1}/lam and P^{eta-1}
        g=beta*theta*Pi**(eta-1); gn=g*Pi
        nt=P[-1]**(eta-1)/lam[-1]*gn/(1-gn); dt=P[-1]**(eta-1)*g/(1-g)
        num=np.empty(H); den=np.empty(H)
        for s in range(H-1,-1,-1):
            nt=P[s]**(eta-1)/lam[s]+beta*theta*nt; dt=P[s]**(eta-1)+beta*theta*dt; num[s]=nt; den[s]=dt
        p=num/den; Pn=np.empty(H); prev=1.0
        for s in range(H):
            prev=(theta*prev**(1-eta)+(1-theta)*p[s]**(1-eta))**(1/(1-eta)); Pn[s]=prev
        err=np.max(np.abs(np.log(Pn/P))); P=0.5*P+0.5*Pn
        if err<1e-12: break
    return P,lam,err
def solve(Pi,omega,s=1.0):
    F=s*(1-beta*omega)/(1-beta)
    lhs=F/(1-beta*omega/Pi)
    def resid(l0):
        P,lam,err=prices(l0,Pi); k=np.arange(len(P))
        tail=(beta/Pi)**len(P)*P[-1]*Pi/(1-beta)   # P grows at Pi beyond H
        return s*(np.sum((beta/Pi)**k*P)+tail)-lhs
    lo,hi=0.2,5.0
    for _ in range(50):
        m=math.sqrt(lo*hi)
        if resid(m)>0: lo=m   # prices too high -> raise lambda
        else: hi=m
    P,lam,err=prices(lo,Pi); return P,lam,err
if __name__=="__main__":
    Pi=1.01
    print("permanent rise in the peg: beta(1+i) from 1 to",Pi,"(per period)")
    for om in [0.0,0.9,0.95,0.98]:
        P,lam,err=solve(Pi,om); c=1/(lam*P); infl=P/np.concatenate(([1.0],P[:-1]))
        print(f"omega={om}: err={err:.0e} P0={P[0]:.4f} inflation k=0..7: "+" ".join(f"{100*(x-1):.2f}" for x in infl[:8])+f"  ... k=40: {100*(infl[40]-1):.2f}  output c0={c[0]:.4f} c4={c[4]:.4f} c40={c[40]:.4f}",flush=True)
