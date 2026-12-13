import numpy as np, time, sys
from lib import *
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 1)
TL=float(sys.argv[2]) if len(sys.argv)>2 else 30.0
t0=time.time()

def single_descent(x,G,E):
    while True:
        a=-4*x*G
        i=int(np.argmin(a))
        if a[i]>=0: return E
        E+=int(a[i]); G-=2*x[i]*M[:,i]; x[i]=-x[i]

def pair_descent(x,G,E):
    while True:
        a=-4*x*G
        P=a[:,None]+a[None,:]+8*M*(x[:,None]*x[None,:])
        np.fill_diagonal(P,1)
        k=int(np.argmin(P)); i,j=divmod(k,N)
        if P[i,j]>=0: return E
        E+=int(P[i,j])
        G-=2*(x[i]*M[:,i]+x[j]*M[:,j])
        x[i]=-x[i]; x[j]=-x[j]
        E=single_descent(x,G,E)
        if time.time()-t0>TL: return E

def full(x):
    G=M@x; E=int(D+x@G)
    E=single_descent(x,G,E)
    E=pair_descent(x,G,E)
    return E

bestE=10**18; best=None
# start from current best file if exists
try:
    s=open('best.txt').read().strip()
    if len(s)==N:
        best=np.array([1 if c=='+' else -1 for c in s],dtype=np.int64)
        G=M@best; bestE=int(D+best@G)
except Exception: pass
print('start',bestE,flush=True)

it=0
while time.time()-t0<TL:
    it+=1
    if best is None or rng.random()<0.5:
        x=(rng.integers(0,2,N)*2-1).astype(np.int64)
    else:
        x=best.copy()
        k=int(rng.integers(2,30))
        idx=rng.choice(N,k,replace=False)
        x[idx]=-x[idx]
    E=full(x)
    if E<bestE:
        bestE=E; best=x.copy()
        open('best.txt','w').write(''.join('+' if v>0 else '-' for v in best)+'\n')
        print(it,bestE,"%.1fs"%(time.time()-t0),flush=True)
print('final',bestE,'iters',it)
