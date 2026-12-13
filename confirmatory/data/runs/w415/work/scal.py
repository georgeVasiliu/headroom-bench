import numpy as np, time, sys, math
def buildW(n):
    W=np.zeros((n+1,n+1),dtype=np.float64)
    for d in range(1,n+1):
        L=n//d; idx=np.arange(d,n+1,d); a=np.arange(1,L+1)
        W[np.ix_(idx,idx)]+=(L+1)-np.maximum.outer(a,a)
    return W
def lb(n): return sum((n//d+1)//2 for d in range(1,n+1))
def run(n, tlim, seed=0):
    W=buildW(n); Wc=np.asfortranarray(W)
    diagW=np.diag(W).copy(); diagW[0]=0.0
    COLS=[Wc[:,i].copy() for i in range(n+1)]
    rng=np.random.default_rng(seed)
    def descend(x,g):
        while True:
            delta=-4.0*x*g+4.0*diagW
            i=int(np.argmin(delta))
            if delta[i]>=-1e-9: break
            x[i]=-x[i]; g+=2.0*x[i]*COLS[i]
        return x,g
    t0=time.time(); best=None
    while time.time()-t0<tlim*0.4:
        x=rng.integers(0,2,n+1).astype(np.float64)*2-1; x[0]=0
        g=Wc@x; x,g=descend(x,g); e=float(x@g)
        if best is None or e<best[0]: best=(e,x.copy())
    x=best[1].copy(); g=Wc@x; cur=best[0]; bestx=x.copy()
    while time.time()-t0<tlim:
        k=int(rng.integers(2,8)); y=x.copy(); pos=rng.integers(1,n+1,size=k); y[pos]*=-1.0
        gy=Wc@y; y,gy=descend(y,gy); ey=float(y@gy)
        if ey<=cur+1e-9:
            x,cur=y,ey
            if ey<bestx[0] if False else ey<best[0]:
                best=(ey,y.copy())
        else:
            if rng.random()<0.02: x,cur=best[1].copy(),best[0]
    return best[0]
if __name__=='__main__':
    for n in [20,32,64,128,256,650]:
        t=1.0 if n<100 else (3.0 if n<300 else 8.0)
        e=run(n,t)
        print('n',n,'E',e,'lb',lb(n),'ratio',round(e/lb(n),3),flush=True)
