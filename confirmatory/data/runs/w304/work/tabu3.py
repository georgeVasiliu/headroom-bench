import numpy as np, time
N=650
A=np.load('A.npy'); diag=np.diag(A).copy()
def E(x): return int(x@A@x)
def tabu(x, iters, tenure, seed=0, best=None, bestx=None, deadline=None):
    rng=np.random.default_rng(seed)
    Ax=A@x; cur=E(x)
    if best is None: best=cur; bestx=x.copy()
    tabuuntil=np.zeros(N+1,dtype=np.int64)
    for it in range(iters):
        if deadline and time.time()>deadline: break
        d=-4*x*Ax+4*diag
        allowed=tabuuntil<=it
        dd=np.where(allowed,d,10**12)
        a=int(np.argmin(dd))
        if dd[a]>=0:
            cand=np.where((d<0)&allowed,d,10**12)
            if cand.min()<10**12: a=int(np.argmin(cand))
        cur+=int(d[a])
        v=int(x[a]); x[a]=-v; Ax=Ax-2*v*A[:,a]
        tabuuntil[a]=it+tenure+rng.integers(0,tenure//2+1)
        if cur<best: best=cur; bestx=x.copy()
    return bestx,best,x
def twoflip(x):
    Ax=A@x
    while True:
        d=-4*x*Ax+4*diag
        M=d[:,None]+d[None,:]+8*A*(x[:,None]*x[None,:])
        np.fill_diagonal(M,1)
        M[0,:]=1; M[:,0]=1
        i,j=np.unravel_index(np.argmin(M),M.shape)
        if M[i,j]>=0: break
        for a in (i,j):
            v=int(x[a]); x[a]=-v; Ax=Ax-2*v*A[:,a]
    return x,int(x@A@x)
x=np.load('x_tabu2.npy'); best=E(x); bestx=x.copy()
print("start",best,flush=True)
T0=time.time()
rng=np.random.default_rng(7)
rnd=0
while time.time()-T0<75:
    ten=[30,45,60,80,100][rnd%5]
    bestx,best,xx=tabu(bestx.copy(),300000,ten,seed=rnd,best=best,bestx=bestx,deadline=T0+75)
    rnd+=1
    xb,e2=twoflip(bestx.copy())
    if e2<best: best=e2; bestx=xb.copy()
    print("iter",rnd,"ten",ten,"best",best,"2flip",e2,round(time.time()-T0,1),flush=True)
    np.save('x_best.npy',bestx)
print("FINAL",best)
