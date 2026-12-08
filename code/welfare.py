# Round 13: discounted period-utility loss of an off-path continuation, relative to the target (c = N = Delta = 1).
# Period utility ln c - chi N^{1+phi}/(1+phi), N = c*Delta, chi = 1/mu = (eta-1)/eta (mu*chi = 1). sigma = 1.
import sys, math, numpy as np, lcurv
from ldfront import beta, eta, backing
chi=(eta-1)/eta
def loss(d,om,n,K,phi=0.0,tail=700):
    F=60*(1-beta*om); g=lcurv.g2(n,K,n+K+tail); lo,hi=1e-14,1e10
    for _ in range(50):
        mid=math.sqrt(lo*hi); m,P,err,it,c,D=lcurv.path_c(mid,d,g,1.0,phi)
        if backing(m,P,F,om)>=0: lo=mid
        else: hi=mid
    m,P,err,it,c,D=lcurv.path_c(lo,d,g,1.0,phi); N=c*D; k=np.arange(len(c))
    u=np.log(c)-chi*N**(1+phi)/(1+phi); u0=-chi/(1+phi)
    L=np.sum(beta**k*(u0-u))+beta**len(c)*(u0-u[-1])/(1-beta)
    return L, m.max()/m.min(), D.max(), N.max(), int(N.argmax()), err
if __name__=="__main__":
    d=float(sys.argv[1]); om=float(sys.argv[2]); phi=float(sys.argv[3])
    for nk in sys.argv[4:]:
        n,K=map(int,nk.split(':'))
        L,R,Dm,Nm,kN,err=loss(d,om,n,K,phi)
        print(f"d={d:g} om={om} phi={phi} n={n} K={K}: loss={L:.4g} R={R:.4g} maxDelta={Dm:.3g} maxN={Nm:.4g} at k={kN} err={err:.0e}",flush=True)
