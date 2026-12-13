import numpy as np, sys, time
N=650
A=np.load('A.npy'); diag=np.diag(A).copy()
def E(x): return int(x@A@x)
def tabu(x, iters, tenure, seed=0, best=None, bestx=None, tlimit=None):
    rng=np.random.default_rng(seed)
    Ax=A@x; cur=E(x)
    if best is None: best=cur; bestx=x.copy()
    tabuuntil=np.zeros(N+1,dtype=np.int64)
    t0=time.time()
    for it in range(iters):
        d=-4*x*Ax+4*diag
        allowed=tabuuntil<=it
        dd=np.where(allowed,d,10**12)
        a=int(np.argmin(dd))
        if not allowed[a] or cur+d[a]>=best:
            # aspiration: check best allowed move that beats best
            cand=np.where((d<0)&(allowed),d,10**12)
            if dd[a]>=0 and cand.min()<10**12:
                a=int(np.argmin(cand))
        cur+=int(d[a])
        v=int(x[a]); x[a]=-v; Ax=Ax-2*v*A[:,a]
        tabuuntil[a]=it+tenure+rng.integers(0,tenure//2+1)
        if cur<best:
            best=cur; bestx=x.copy()
        if tlimit and it%1000==0 and time.time()-t0>tlimit: break
    return bestx,best,cur,x
x=np.load('x_rand.npy')
best=None;bestx=None
for round in range(4):
    bestx,best,cur,x=tabu(x, 200000, tenure=60, seed=round, best=best, bestx=bestx)
    print("round",round,"best",best,"cur",cur,flush=True)
    np.save('x_tabu2.npy',bestx)
    x=bestx.copy()
    # perturb
    rng=np.random.default_rng(100+round)
    for _ in range(15): 
        a=rng.integers(1,N+1); x[a]=-x[a]
print("final",best,E(bestx))
np.save('x_tabu2.npy',bestx)
