import sys, lcurv
from ldfront import beta
d=float(sys.argv[1]); om=float(sys.argv[2]); sig=float(sys.argv[3]); phi=float(sys.argv[4])
ns=[int(x) for x in sys.argv[5].split(',')]; Ks=[int(x) for x in sys.argv[6].split(',')]
F=60*(1-beta*om)
for n in ns:
    for K in Ks:
        R,boom,slump,err,crange,Dmax=lcurv.solve(d,F,om,n,K,sig,phi)
        print(f"d={d:g} om={om} sig={sig} phi={phi} n={n} K={K}: R={R:.5g} boom={boom:.4g} slump={slump:.4g} maxDelta={Dmax:.3g} err={err:.0e}",flush=True)
