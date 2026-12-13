import numpy as np, time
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
    g=W@x; E=int(x@g); best=E; bx=x.copy()
    for t in range(steps):
        T=T0*(T1/T0)**(t/steps)
        i=int(rng.integers(N)); xi=x[i]
        delta=-4*xi*(g[i]-Wd[i]*xi)
        if delta<=0 or rng.random()<np.exp(-delta/T):
            x[i]=-xi; g+=W[:,i]*(-2*xi); E+=delta
            if E<best: best=E; bx=x.copy()
    return bx,best
t0=time.time()
rng=np.random.default_rng(7)
x=rng.choice([-1,1],N).astype(np.int64)
x,g,E=descent(x)
print("descent",E,time.time()-t0,flush=True)
best=E;bx=x.copy()
for r in range(30):
    y=best.copy() if r%2 else rng.choice([-1,1],N).astype(np.int64)
    if r%2:
        idx=rng.choice(N,rng.integers(3,40),replace=False)
        y[idx]*=-1
    y,Ey=anneal(y,20000,300,1.0,seed=r)
    y,gy,Ey=descent(y)
    if Ey<best: best=Ey; bx=y.copy(); print(r,"best",best,time.time()-t0,flush=True)
print("final",best,time.time()-t0)
np.save('best.npy',bx)
