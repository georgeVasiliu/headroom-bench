import numpy as np, sys, time
N=650
A=np.load('A.npy')
diag=np.diag(A).copy()
def E(x): return int(x@A@x)
def Ebrute(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=int(x[i]); E+=t*t
    return E
def tabu(x, iters, tenure=12, seed=0):
    rng=np.random.default_rng(seed)
    Ax=A@x
    cur=E(x); best=cur; bestx=x.copy()
    tabuuntil=np.zeros(N+1,dtype=np.int64)
    for it in range(iters):
        d=-4*x*Ax+4*diag
        allowed=(tabuuntil<=it)
        dd=np.where(allowed,d,10**9)
        a=int(np.argmin(dd))
        # aspiration
        if cur+d[a]>=best:
            # check if any allowed move improves best
            pass
        cur+=int(d[a])
        v=int(x[a]); x[a]=-v; Ax=Ax-2*v*A[:,a]
        tabuuntil[a]=it+tenure+rng.integers(0,5)
        if cur<best:
            best=cur; bestx=x.copy()
    return bestx,best
x=np.load('x_liou_desc.npy')
t0=time.time()
bx,b=tabu(x,100000,tenure=12,seed=1)
print("tabu",b,Ebrute(bx),time.time()-t0)
np.save('x_tabu.npy',bx)
