import numpy as np, time
from lib import *
rng=np.random.default_rng(999)
def descent(x, maxit=100000):
    x=x.copy(); G=M@x
    E=int(D+ x@G)
    for it in range(maxit):
        d=-4*x*G
        i=int(np.argmin(d))
        if d[i]>=0: break
        E+=int(d[i]); G-=2*x[i]*M[:,i]; x[i]=-x[i]
    return x,E
bestE=10**18; best=None
t0=time.time()
for restart in range(30000):
    x=(rng.integers(0,2,N)*2-1).astype(np.int64)
    x,E=descent(x)
    if E<bestE:
        bestE=E; best=x.copy()
        print(restart,bestE,"%.1fs"%(time.time()-t0),flush=True)
        open('best.txt','w').write(''.join('+' if v>0 else '-' for v in best)+'\n')
print("final",bestE)
