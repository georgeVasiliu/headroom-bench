import numpy as np, time
N=650
def build(ds):
    M=np.zeros((N+1,N+1),dtype=np.int64)
    for d in ds:
        k=N//d
        idx=np.arange(1,k+1)*d
        I=np.arange(1,k+1)
        W=k-np.maximum(I[:,None],I[None,:])+1
        M[np.ix_(idx,idx)]+=W
    return M
def descend(x,M,diag):
    Ax=M@x; d=-4*x*Ax+4*diag
    while True:
        a=int(np.argmin(d))
        if d[a]>=0: break
        v=int(x[a]); x[a]=-v; Ax=Ax-2*v*M[:,a]
        d=-4*x*Ax+4*diag
    return x,int(x@M@x)
rng=np.random.default_rng(1)
for ds in [range(1,3),range(1,4),range(1,6),range(1,11)]:
    M=build(list(ds)); diag=np.diag(M).copy()
    best=None
    t0=time.time()
    for t in range(150):
        x=np.zeros(N+1,dtype=np.int64); x[1:]=rng.choice([-1,1],N)
        x,e=descend(x,M,diag)
        if best is None or e<best: best=e
    print(list(ds),"best joint",best,"time",round(time.time()-t0,2))
