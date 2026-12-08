# Local search over (n, K) for the H(n,K) path under CRRA sigma (ldsig.solve). Prints the best path.
import sys, ldsig
from ldfront import beta
d=float(sys.argv[1]); om=float(sys.argv[2]); sig=float(sys.argv[3]); n0=int(sys.argv[4]); K0=int(sys.argv[5])
F=60*(1-beta*om); cache={}
def R(n,K):
    if n<0 or K<0: return 1e300
    if (n,K) not in cache: cache[(n,K)]=ldsig.solve(d,F,om,n,K,sig)[0]
    return cache[(n,K)]
n,K=n0,K0
while True:
    best=min(((R(n+a,K+b),n+a,K+b) for a in (-1,0,1) for b in (-2,-1,0,1,2)))
    if best[1:]==(n,K): break
    n,K=best[1],best[2]
for b in (-3,3,4,5,6): R(n,K+b)
print(f"BEST d={d:g} omega={om} sigma={sig}: R={R(n,K):.6g} n={n} K={K}  (evaluated {len(cache)})",flush=True)
