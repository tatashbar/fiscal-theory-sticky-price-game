# Round 12b: convex labor cost v'(N) = chi N^phi, common labor market, CRRA u'(c) = c^{-sigma}.
# Normalization mu*chi = 1, so lambda*P = 1, c = N = Delta = 1 at the target.
# Reset: p_s = sum_j (bt)^j c P^eta N^phi / sum_j (bt)^j c P^eta lambda  (mu x weighted mean of the nominal wage N^phi/lambda).
# Dispersion: Delta_s = theta Delta_{s-1} (P_s/P_{s-1})^eta + (1-theta)(p_s/P_s)^{-eta}; labor N = c Delta.
# The node t: P_{t-1} = 1 and Delta_{t-1} = 1, resetters at t post the price that gives P_t = d.
import numpy as np, math, sys
from ldfront import bfilt, ffilt, backing, beta, theta, eta, tau, Pibar
import os
DAMP=float(os.environ.get("LC_DAMP","0.3"))
def path_c(lam_t,d,g,sig,phi,damp=None,itmax=int(os.environ.get("LC_IT","20000"))):
    damp=DAMP if damp is None else damp
    H=len(g); lam=lam_t*g; Lam=lam[-1]; bt=beta*theta
    k=np.arange(H); P=np.minimum(d*Pibar**k,np.maximum(1/Lam,d)); P[0]=d
    p0=((d**(1-eta)-theta)/(1-theta))**(1/(1-eta))
    for it in range(itmax):
        c=(lam*P)**(-1/sig)
        # resets from the previous iteration's P (p_s for s>=1), dispersion forward
        if it==0: p=np.maximum(P,1/lam)
        D=np.empty(H); D[0]=theta*d**eta+(1-theta)*(p0/d)**(-eta)
        for s in range(1,H): D[s]=theta*D[s-1]*(P[s]/P[s-1])**eta+(1-theta)*(p[s]/P[s])**(-eta)
        N=c*D
        lw=np.log(c)+eta*np.log(P); lw-=lw[-1]; w=np.exp(lw)
        tw=bt/(1-bt)
        num=bfilt(w*N**phi,bt,tw*N[-1]**phi); den=bfilt(w*lam,bt,tw*Lam)
        pn=num/den
        p=pn if it==0 else np.exp((1-damp)*np.log(p)+damp*np.log(pn))
        Y=ffilt((1-theta)*p[1:]**(1-eta),theta,d**(1-eta))
        Pn=np.concatenate(([d],Y**(1/(1-eta))))
        err=max(np.max(np.abs(np.log(Pn/P))),np.max(np.abs(np.log(pn/p))))
        P=np.exp((1-damp)*np.log(P)+damp*np.log(Pn))
        if err<1e-10: break
    m=lam*P/(lam_t*d)
    return m,P,err,it,c,D
def g2(n,K,H):
    g=np.ones(H)
    for k in range(1,H): g[k]=g[k-1]*((1/Pibar) if k<=n else (1/beta if k<=n+K else 1.0))
    return g
def solve(d,F,om,n,K,sig,phi,tail=700):
    g=g2(n,K,n+K+tail); lo,hi=1e-14,1e10
    for _ in range(50):
        mid=math.sqrt(lo*hi); m,P,err,it,c,D=path_c(mid,d,g,sig,phi)
        if backing(m,P,F,om)>=0: lo=mid
        else: hi=mid
    m,P,err,it,c,D=path_c(lo,d,g,sig,phi)
    return m.max()/m.min(), m[-1]/m.min(), m.max()/m[-1], err, c.max()/c.min(), D.max()
if __name__=="__main__":
    import time; t0=time.time()
    g=g2(0,76,776); m,P,err,it,c,D=path_c(1/(103*0.01),0.01,g,1.0,0.0)
    print("phi=0 check: R",m.max()/m.min(),"err",err,"it",it,time.time()-t0)
    for phi in (0.5,1.0):
        t0=time.time(); m,P,err,it,c,D=path_c(1/(103*0.01),0.01,g,1.0,phi)
        print(f"phi={phi}: max m {m.max():.4g} min m {m.min():.4g} end {m[-1]:.4g} err {err:.1e} it {it} maxD {D.max():.3g} t {time.time()-t0:.1f}s")
