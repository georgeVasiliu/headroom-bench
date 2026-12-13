import numpy as np, time, sys
N=650
W=np.load('W.npy')[1:,1:]
Wd=np.diag(W).copy()
def descent(x,g=None):
    if g is None: g=W@x
    E=int(x@g)
    while True:
        d=-4*x*(g-Wd*x)
        i=int(np.argmin(d))
        if d[i]>=0: return x,g,E
        xi=x[i]; x[i]=-xi; g+=W[:,i]*(-2*xi); E+=d[i]
def anneal(x,steps,T0,T1,seed=0):
    rng=np.random.default_rng(seed)
    g=W@x; E=int(x@g); bst=E; bx=x.copy()
    for t in range(steps):
        T=T0*(T1/T0)**(t/steps)
        i=int(rng.integers(N)); xi=x[i]
        delta=-4*xi*(g[i]-Wd[i]*xi)
        if delta<=0 or rng.random()<np.exp(-delta/T):
            x[i]=-xi; g+=W[:,i]*(-2*xi); E+=delta
            if E<bst: bst=E; bx=x.copy()
    return bx,bst
t0=time.time()
rng=np.random.default_rng(int(sys.argv[1]))
best=10**18; bx=None
for r in range(10**6):
    if bx is None or r%3==0:
        x=rng.choice([-1,1],N).astype(np.int64)
    else:
        x=bx.copy()
        idx=rng.choice(N,rng.integers(2,60),replace=False); x[idx]*=-1
    x,E=anneal(x,30000,200,0.5,seed=int(rng.integers(1<<30)))
    x,g,E=descent(x)
    if E<best:
        best=E; bx=x.copy()
        print(r,"best",best,"t=%.1f"%(time.time()-t0),flush=True)
        np.save('best%d.npy'%int(sys.argv[1]),bx)
    if time.time()-t0>200: break
