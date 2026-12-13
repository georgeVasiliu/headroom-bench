import numpy as np, sys, time
N=650
W=np.load('W.npy')[1:,1:]
Wd=np.diag(W).copy()
def energy(x): return int(x@W@x)

def descent(x, g=None, maxit=100000):
    if g is None: g=W@x
    E=int(x@g)
    for it in range(maxit):
        d=-4*x*(g-Wd*x)
        i=int(np.argmin(d))
        if d[i]>=0: break
        xi=x[i]
        x[i]=-xi
        g+=W[:,i]*(-2*xi)
        E+=d[i]
    return x,g,E

def anneal(x,steps,T0,T1,seed=0):
    rng=np.random.default_rng(seed)
    g=W@x; E=int(x@g)
    best=E; bx=x.copy()
    for t in range(steps):
        T=T0*(T1/T0)**(t/steps)
        i=int(rng.integers(N))
        xi=x[i]
        delta=-4*xi*(g[i]-Wd[i]*xi)
        if delta<=0 or rng.random()<np.exp(-delta/T):
            x[i]=-xi; g+=W[:,i]*(-2*xi); E+=delta
            if E<best: best=E; bx=x.copy()
    return bx,best

t0=time.time()
rng=np.random.default_rng(1)
best=None;bE=10**18
for r in range(20):
    x=rng.choice([-1,1],N).astype(np.int64)
    x,g,E=descent(x)
    if E<bE: bE=E; best=x.copy(); print("restart",r,"E",E,"t",time.time()-t0,flush=True)
print("time",time.time()-t0)
