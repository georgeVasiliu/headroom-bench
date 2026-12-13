import numpy as np, random, time, sys
from lib import *

rng=np.random.default_rng(12345)
def descent(x, M, maxit=100000):
    x=x.copy()
    G=M@x
    E=int(D+ x@G)
    for it in range(maxit):
        d=-4*x*G
        i=int(np.argmin(d))
        if d[i]>=0: break
        E+=int(d[i])
        G-=2*x[i]*M[:,i]
        x[i]=-x[i]
    return x,E

best=None; bestE=10**18
t0=time.time()
for restart in range(300):
    x=rng.integers(0,2,N)*2-1
    x=x.astype(np.int64)
    x,E=descent(x,M)
    if E<bestE:
        bestE=E; best=x.copy()
        print(restart,bestE, "%.1fs"%(time.time()-t0))
        s=''.join('+' if v>0 else '-' for v in best)
        open('best.txt','w').write(s+'\n')
print("final",bestE)
