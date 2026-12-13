import numpy as np, time
from lib import *
M32=M.astype(np.int32)
# top-K M per row excluding self
K=40
Ms=M32.copy()
np.fill_diagonal(Ms,-1)
topM=np.argsort(-Ms,axis=1)[:,:K]   # (N,K)
rows=np.arange(N)[:,None]
Mg=M32[rows,topM]                   # (N,K)
Xg=(np.arange(N)[:,None]*0)  # placeholder

def scan(x,a):
    # candidates: topM plus the 40 smallest a
    neg=np.argsort(a)[:40]
    cand=np.concatenate([topM, np.tile(neg,(N,1))],axis=1)  # (N,80)
    Mc=M32[rows,cand]
    ac=a[cand]
    xc=x[cand]
    P=a[:,None]+ac+8*Mc*(x[:,None]*xc)
    # exclude self-pairs
    P[cand==rows]=1
    k=np.argmin(P); i,j=divmod(k,P.shape[1])
    return int(P[i,j]), i, int(cand[i,j])

def single_descent(x,G,E):
    while True:
        a=-4*x*G
        i=int(np.argmin(a))
        if a[i]>=0: return E
        E+=int(a[i]); G-=2*x[i]*M32[:,i]; x[i]=-x[i]

def pair_descent_fast(x,G,E,maxt=200):
    for _ in range(maxt):
        a=-4*x*G
        v,i,j=scan(x,a)
        if v>=0: return E
        E+=v
        G-=2*(x[i]*M32[:,i]+x[j]*M32[:,j])
        x[i]=-x[i]; x[j]=-x[j]
        E=single_descent(x,G,E)
    return E

if __name__=='__main__':
    rng=np.random.default_rng(5)
    t0=time.time()
    for trial in range(5):
        x=(rng.integers(0,2,N)*2-1).astype(np.int32)
        G=M32@x; E=int(D+x.astype(np.int64)@(M@x.astype(np.int64)))
        E=single_descent(x,G,E)
        t1=time.time()
        E=pair_descent_fast(x,G,E)
        print(trial,E,"pair time %.3f"%(time.time()-t1),flush=True)
    print("total",time.time()-t0)
