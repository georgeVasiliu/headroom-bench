import numpy as np, time, sys
sys.path.insert(0,'/work')
N=650
# build restricted W for set of d
def buildW(ds):
    M=np.zeros((N+1,N+1),dtype=np.int64)
    for d in ds:
        L=N//d
        for i in range(d,N+1,d):
            for j in range(d,N+1,d):
                M[i,j]+= L-max(i,j)//d+1
    return M
def tabu_M(M,x0,iters,tenure,rng):
    Wd=np.diag(M).copy()
    x=x0.copy(); g=M@x-Wd*x; cur=int(x@M@x); best=cur; bx=x.copy()
    tu=np.zeros(N+1,dtype=np.int64); BIG=10**9
    for it in range(iters):
        delta=-4*x*g
        m=tu>it; asp=m&(cur+delta<best)
        dd=np.where(m&~asp,BIG,delta)
        k=int(np.argmin(dd))
        if dd[k]>=BIG: tu[:]=0; k=int(np.argmin(delta))
        cur+=int(delta[k])
        x[k]=-x[k]; gk=g[k]; g+=2*M[:,k]*x[k]; g[k]=gk
        tu[k]=it+tenure+int(rng.integers(0,tenure//2+1))
        if cur<best: best=cur; bx=x.copy()
    return bx,best
rng=np.random.default_rng(0)
sets=[list(range(1,2)),list(range(1,3)),list(range(1,5)),list(range(1,9)),list(range(1,17)),list(range(1,33)),list(range(1,65)),list(range(1,129)),list(range(1,257))]
for ds in sets:
    M=buildW(ds); best=None
    for t in range(6):
        x0=rng.choice([-1,1],size=N+1).astype(np.int64)
        bx,b=tabu_M(M,x0,30000,12,rng)
        if best is None or b<best: best=b
    print("d up to",max(ds),"restricted min ~",best,flush=True)
