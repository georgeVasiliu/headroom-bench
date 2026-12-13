import numpy as np, time, sys
N=650
W=np.load('W.npy'); Wd=np.diag(W).copy()
Wf=W.astype(np.float64)
def E(x): return int(round(x.astype(np.float64)@Wf@x.astype(np.float64)))
def descent(x):
    x=x.copy(); g=W@x-Wd*x
    while True:
        delta=-4*x*g
        k=int(np.argmin(delta))
        if delta[k]>=0: break
        x[k]=-x[k]; g=g+2*W[:,k]*x[k]; g[k]=0
    return x
def tabu(x0,iters,tenure,rng):
    x=x0.copy(); g=W@x-Wd*x
    cur=int(x@W@x); best=cur; bx=x.copy()
    tabu_until=np.zeros(N+1,dtype=np.int64)
    for it in range(iters):
        delta=-4*x*g
        # forbidden
        m=tabu_until>it
        # aspiration: allow if would beat global best
        d=delta.copy()
        d[m & (cur+delta>=best)]=0  # hmm not right: aspiration means allow if improving best
        cand=np.where(m,d+ (0 if True else 0),delta)
        # simpler: set tabu deltas to +inf unless aspiration
        dd=delta.copy()
        asp = m & (cur+delta<best)
        dd[m & ~asp]=10**9
        k=int(np.argmin(dd))
        if dd[k]>=10**9:  # all tabu
            tabu_until[:]=0; dd=delta; k=int(np.argmin(dd))
        x[k]=-x[k]; cur+=int(delta[k]); g=g+2*W[:,k]*x[k]; g[k]=0
        tabu_until[k]=it+tenure+int(rng.integers(0,5))
        if cur<best:
            best=cur; bx=x.copy()
    return bx,best
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0)
seed=int(sys.argv[2]) if len(sys.argv)>2 else 0
tlim=float(sys.argv[3]) if len(sys.argv)>3 else 20.0
f=np.load('best_mult2.npy')
x=descent(f); print("descent from mult2:",int(x@W@x))
t0=time.time(); best=(int(x@W@x),x.copy())
while time.time()-t0<tlim:
    x0=best[1] if rng.random()<0.5 else descent(rng.choice([-1,1],size=N+1).astype(np.int64)*np.ones(N+1,dtype=np.int64))
    x0[0]=0
    bx,b=tabu(x0,3000,12,rng)
    if b<best[0]:
        best=(b,bx.copy()); print("improved",b,round(time.time()-t0,2),flush=True)
        np.save('best_full.npy',bx)
print("BEST",best[0])
