# R_LP with L = 1 (the minimizer in every case computed). Searches integer switch dates only: a partial first increase lowers R_LP at omega = 0.99 from 625.661 to 625.607 (d = 0.001) and from 146530.49 to 146530.25 (d = 1e-5); no entry of Table 4 changes.
import numpy as np, math, sys
beta,theta,eta,tau=0.99,0.75,6.0,1.0
Pibar=theta**(-1/(eta-1)); rho=Pibar/beta
def RLP(d,F,om,H=3000):
    k=np.arange(H).astype(float)
    with np.errstate(over='ignore',divide='ignore'):
        c=tau-F*om**k/(d*Pibar**k)
    c=np.nan_to_num(c,neginf=-1e300); w=beta**k*c
    def best(U):
        lU=math.log(U); out=np.sum(w*np.minimum(U,rho**k))
        cw=np.cumsum(w[::-1])[::-1]
        for j in range(1,H-1):
            e=k[j:]-j; m=np.minimum(lU,e*math.log(rho))
            v=np.sum(w[:j])+np.sum(w[j:]*np.exp(m))
            out=max(out,v)
            if j*math.log(rho)>lU+50 and v<out-abs(out)*1e-9 and j>400: break
        return out
    lo,hi=1.0,1e14
    for _ in range(60):
        mid=math.sqrt(lo*hi)
        if best(mid)>=0: hi=mid
        else: lo=mid
    return hi
if __name__=="__main__":
    om=float(sys.argv[1]); F=60*(1-beta*om)
    for d in [float(x) for x in sys.argv[2:]]:
        print(f"omega={om} d={d:g}: R_LP={RLP(d,F,om):.6g}",flush=True)
