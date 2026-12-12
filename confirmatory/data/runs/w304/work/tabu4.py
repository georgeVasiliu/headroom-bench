import numpy as np, time
N=650
A=np.load('A.npy'); diag=np.diag(A).copy()
def E(x): return int(x@A@x)
def tabu(x, iters, tenure, seed=0, best=None, bestx=None, deadline=None):
    rng=np.random.default_rng(seed)
    Ax=A@x; cur=E(x)
    if best is None: best=cur; bestx=x.copy()
    tu=np.zeros(N+1,dtype=np.int64)
    for it in range(iters):
        if deadline and time.time()>deadline: break
        d=-4*x*Ax+4*diag
        allowed=tu<=it
        dd=np.where(allowed,d,10**12)
        a=int(np.argmin(dd))
        if dd[a]>=0:
            cand=np.where((d<0)&allowed,d,10**12)
            if cand.min()<10**12: a=int(np.argmin(cand))
        cur+=int(d[a])
        v=int(x[a]); x[a]=-v; Ax=Ax-2*v*A[:,a]
        tu[a]=it+tenure+rng.integers(0,tenure//2+1)
        if cur<best: best=cur; bestx=x.copy()
    return bestx,best,x
bestx=np.load('x_best.npy'); best=E(bestx)
print("start",best,flush=True)
T0=time.time(); DL=T0+70
rng=np.random.default_rng(11); rnd=0
while time.time()<DL:
    mode=rnd%4
    if mode==3:  # diversify: fresh random
        x=np.zeros(N+1,dtype=np.int64); x[1:]=rng.choice([-1,1],N)
        bx,b2,_=tabu(x,200000,tenure=int(rng.integers(20,90)),seed=rnd,deadline=DL)
        if b2<best: best=b2; bestx=bx.copy()
    else:
        x=bestx.copy()
        k=int(rng.integers(3,25))
        for _ in range(k):
            a=int(rng.integers(1,N+1)); x[a]=-x[a]
        bx,b2,_=tabu(x,300000,tenure=int(rng.integers(20,90)),seed=rnd,best=best,bestx=bestx,deadline=DL)
        if b2<best: best=b2; bestx=bx.copy()
    rnd+=1
    print(rnd,"mode",mode,"best",best,round(time.time()-T0,1),flush=True)
    np.save('x_best.npy',bestx)
print("FINAL",best)
