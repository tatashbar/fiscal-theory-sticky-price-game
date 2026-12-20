# Sharper lower bound (Theorem L-LB): the LP over m with the climb limit m_{k+1} <= (Pibar/beta) m_k.
# Coefficients c_k = tau - F_k/(d Pibar^k) are an upper bound on tau - F_k/P_{t+k} (P_{t+k} <= Pibar^k d).
# For coefficients that change sign once (negative, then positive), the LP optimum over
# {m_0 = 1, L <= m_k <= U, m_{k+1} <= rho m_k} is: m_k = L until a switch j, then climb at rho to U. (integer switch dates only; see ldbound3.py)
import numpy as np, math
beta,theta,eta,tau=0.99,0.75,6.0,1.0
Pibar=theta**(-1/(eta-1)); rho=Pibar/beta; H=2500; k=np.arange(H).astype(float)
def best_obj(U,L,c):
    w=beta**k*c; out=-np.inf
    # candidate: climb from m_0 = 1 directly
    m=np.minimum(U,rho**k); out=max(out,np.sum(w*m))
    lr=np.log(rho)
    for j in range(1,H-1):
        e=np.clip(k-j,0,None)
        m=np.minimum(U,np.exp(np.log(L)+e*lr)); m[0]=1.0
        out=max(out,np.sum(w*m))
        if L*rho**max(0,0)>U: break
    return out
def Rmin(d,F,om):
    with np.errstate(over='ignore'):
        c=tau-F*om**k/(d*Pibar**k)
    c=np.nan_to_num(c,neginf=-1e300)
    best=np.inf; arg=None
    for L in np.exp(np.linspace(np.log(0.05),0,40)):
        lo,hi=1.0,1e10
        if best_obj(hi,L,c)<0: continue
        for _ in range(45):
            mid=math.sqrt(lo*hi)
            if best_obj(mid,L,c)>=0: hi=mid
            else: lo=mid
        if hi/L<best: best=hi/L; arg=(hi,L)
    return best,arg
if __name__=="__main__":
    import sys
    V=60.0; d=float(sys.argv[1])
    for om in [0.0,0.9,0.95,0.99]:
        F=V*(1-beta*om); R,(U,L)=Rmin(d,F,om)
        print(f"d={d} omega={om}: sharper lower bound R={R:.4g} (U={U:.4g}, L={L:.3f})",flush=True)
