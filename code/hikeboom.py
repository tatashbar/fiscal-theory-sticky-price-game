# Round 7: minimum off-path boom (Theorem M class: peg strategies, capped taxes) when the peg is
# beta(1+i) = Pi' >= 1. Nominal discount 1/R with R = Pi'/beta. Log utility, (L), mu*chi = 1, tau_bar = 1.
import numpy as np, math
beta,theta,eta=0.99,0.75,6.0
Pibar=theta**(-1/(eta-1))
def path(lam,d,Pi,H=900):
    k=np.arange(H); lamk=lam*Pi**(-k.astype(float))      # lambda from t+1 on
    P=np.minimum(Pibar**(k+1)*d,(1/lamk))                 # guess
    for it in range(3000):
        g=beta*theta*Pi**(eta-1); gn=g*Pi
        nt=P[-1]**(eta-1)/lamk[-1]*gn/(1-gn); dt=P[-1]**(eta-1)*g/(1-g)
        num=np.empty(H); den=np.empty(H)
        for s in range(H-1,-1,-1):
            nt=P[s]**(eta-1)/lamk[s]+beta*theta*nt; dt=P[s]**(eta-1)+beta*theta*dt; num[s]=nt; den[s]=dt
        p=num/den; Pn=np.empty(H); prev=d
        for s in range(H):
            prev=(theta*prev**(1-eta)+(1-theta)*p[s]**(1-eta))**(1/(1-eta)); Pn[s]=prev
        err=np.max(np.abs(np.log(Pn/P))); P=0.3*P+0.7*Pn
        if err<1e-11: break
    return P,lamk,err
def V(lam,d,Pi,H=900):
    P,lamk,err=path(lam,d,Pi,H); R=Pi/beta; k=np.arange(H)
    tail=R**(-H)*P[-1]*Pi/(1-beta)
    return np.sum(R**(-k)*P)+tail,P,lamk,err
def lambar(D,d,Pi):
    R=Pi/beta; lo,hi=1e-8,1e3
    for _ in range(60):
        m=math.sqrt(lo*hi); v=V(m,d,Pi)[0]
        if d+v/R>=D: lo=m
        else: hi=m
    return lo
def cstar(Pi):
    P,lamk,err=path(1.0,1.0,Pi,H=600); c=1/(lamk*P); return c[-1]
if __name__=="__main__":
    D=60.0
    for Pi in [1.0,1.005,1.01]:
        a=math.log(1/beta)/math.log(Pibar/Pi); cs=cstar(Pi)
        out=[]
        for d in [1e-2,1e-3,1e-4]:
            L=lambar(D,d,Pi); v,P,lamk,err=V(L,d,Pi); out.append((d,L,1/(L*P[0])/cs,err))
        ex=[math.log(out[i+1][2]/out[i][2])/math.log(10) for i in range(2)]
        print(f"Pi'={Pi}: a'={a:.4f} 1/(1-a')={1/(1-a):.4f} c*={cs:.4f} | "+" ".join(f"d={o[0]:g}: boom={o[2]:.4g} (err {o[3]:.0e})" for o in out)+f" | local exps {ex[0]:.3f} {ex[1]:.3f}",flush=True)
