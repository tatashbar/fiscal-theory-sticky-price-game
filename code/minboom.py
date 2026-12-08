import math
beta,theta,eta,tau=0.99,0.75,6.0,1.0
Pibar=theta**(-1/(eta-1)); a=math.log(1/beta)/math.log(Pibar)
def V(lam,d,K=6000):
    pbar=1.0/lam; s=0.0; P=d; bk=1.0
    for k in range(K):
        P=(theta*P**(1-eta)+(1-theta)*pbar**(1-eta))**(1/(1-eta)); s+=bk*P; bk*=beta
        if bk<1e-14: break
    return tau*s
def lammax(Dnext,d):
    if V(1.0,d)>=Dnext and V(1e6,d)<Dnext: pass
    lo,hi=1e-14,1e8
    for _ in range(300):
        m=math.sqrt(lo*hi)
        if V(m,d)>=Dnext: lo=m
        else: hi=m
    return lo
if __name__=="__main__":
    print(f"Pibar={Pibar:.5f} a={a:.4f} predicted exponent 1/(1-a)={1/(1-a):.4f}")
    D=60.0; prev=None
    rows=[]
    for d in [0.5,0.1,0.05,0.01,1e-3,1e-4,1e-5,1e-6]:
        lm=lammax((D-tau*d)/beta,d); la=lammax(D/beta,d)
        P1=lambda lam:(theta*d**(1-eta)+(1-theta)*(1/lam)**(1-eta))**(1/(1-eta))
        bm=1/(lm*P1(lm)); ba=1/(la*P1(la))
        rows.append((d,lm,bm,ba))
        slope="" if prev is None else f" local exponent {math.log(bm/prev[1])/math.log(prev[0]/d):.3f}"
        print(f"d={d:g} lam_max={lm:.4g} minboom={bm:.4g} sigmaA_boom={ba:.4g} ratio={ba/bm:.6f} sigma2_minboom={max(bm,1)**0.5:.3g}{slope}")
        prev=(d,bm)
