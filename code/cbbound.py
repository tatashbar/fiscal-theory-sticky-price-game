# Theorem M-CB: lower bound on peak-to-trough dispersion M = sup_k u'(c_{t+k})/u'(c_t)
# for ANY joint strategy with i>=0, taxes in [0,tau], no default/transfers.
# b = D/(d*tau) <= S(M) = sum_k beta^k min((Pibar/beta)^k, M)
import math
from minboom import V, lammax, beta, Pibar, a, tau
def S(M,K=100000):
    s=0.0; g=1.0; bk=1.0
    for k in range(K):
        s+=bk*min(g,M); g*=Pibar/beta; bk*=beta
        if g>M and bk*M<1e-14: break
    return s
def Mmin(b):
    lo,hi=1.0,1e30
    for _ in range(300):
        m=math.sqrt(lo*hi)
        if S(m)>=b: hi=m
        else: lo=m
    return hi
if __name__=="__main__":
    D=60.0
    print(f"1+a={1+a:.4f}  1/(1-a)={1/(1-a):.4f}")
    prev=None
    for d in [0.1,0.01,1e-3,1e-4,1e-5,1e-6]:
        b=D/(d*tau); Ml=Mmin(b)
        lm=lammax((D-tau*d)/beta,d); Mpeg=1/(lm*d)
        sl="" if prev is None else f" exps lb {math.log(Ml/prev[1])/math.log(prev[0]/d):.3f} peg {math.log(Mpeg/prev[2])/math.log(prev[0]/d):.3f}"
        print(f"d={d:g} b={b:.3g} lowerbound M={Ml:.4g} peg M={Mpeg:.4g} ratio={Mpeg/Ml:.3f} sigma2: {Ml**0.5:.3g} vs {Mpeg**0.5:.3g}{sl}")
        prev=(d,Ml,Mpeg)
