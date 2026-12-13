import numpy as np, sys, time
N=650
W=np.load('W.npy')
Wd=np.diag(W).copy()
Wf=W.astype(np.float64)
def E(x): return int(x@W@x)
def descent(x,maxit=100000):
    x=x.copy(); g=W@x - Wd*x
    Ecur=int(x@W@x)
    it=0
    while it<maxit:
        delta=-4*x*g
        k=int(np.argmin(delta))
        if delta[k]>=0: break
        x[k]=-x[k]
        g = g - 2*W[:,k]*(-x[k])  # careful
        # after flip x[k] new; g_j' = g_j - 2*W[j,k]*x_k_old = g_j + 2*W[j,k]*x_k_new
        # we already did with -x[k] being old? Let's recompute properly below
        g[k]=0
        it+=1
    return x,Ecur,it
# fix: do simple recompute-based descent to avoid bugs
def descent2(x):
    x=x.copy(); it=0
    g=W@x-Wd*x
    while True:
        delta=-4*x*g
        k=int(np.argmin(delta))
        if delta[k]>=0: break
        xold=x[k]
        x[k]=-xold
        g = g + 2*W[:,k]*x[k]   # g_j += -2*W[j,k]*xold = +2 W[j,k] x_new
        g[k]=0
        it+=1
    return x,int(x@W@x),it
rng=np.random.default_rng(0)
t0=time.time()
best=None
for trial in range(20):
    x=rng.choice([-1,1],size=N+1).astype(np.int64); x[0]=0
    x,e,it=descent2(x)
    if best is None or e<best[0]: best=(e,x.copy()); print("trial",trial,e,it,time.time()-t0,flush=True)
print("best",best[0])
np.save('best_ls.npy',best[1])
