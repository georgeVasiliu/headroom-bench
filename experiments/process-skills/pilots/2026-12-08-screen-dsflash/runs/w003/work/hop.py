import numpy as np, time, sys
import opt
N=opt.N; W=opt.W; H=opt.H

def rand_init(rng):
    n=N
    while True:
        x=rng.uniform(0,W,n); y=rng.uniform(0,H,n)
        if not ((x>1.0)&(y>1.0)).any(): break
    d=np.hypot(x[:,None]-x[None,:],y[:,None]-y[None,:]); np.fill_diagonal(d,1e9)
    dx=np.maximum(1-x,0); dy=np.maximum(1-y,0)
    cor=np.sqrt(dx*dx+dy*dy)
    wall=np.minimum(np.minimum(x,W-x),np.minimum(y,H-y))
    r=min(0.4*d.min(),0.4*cor.min(),0.4*wall.min(),0.1)
    return np.concatenate([x,y,np.full(n,max(r,1e-3))])

DEAD=0.0
def polish(z,maxiter=250):
    try: res=opt.solve(z,maxiter)
    except Exception: return None
    zz=res.x
    return zz,opt.total(zz),opt.cons(zz).min()

if __name__=='__main__':
    T=float(sys.argv[1]); seed=int(sys.argv[2]) if len(sys.argv)>2 else 0
    rng=np.random.default_rng(seed)
    t0=time.time(); DEAD=t0+T
    best=np.load('/work/best.npy'); bestv=opt.total(best)
    print('start',bestv,flush=True)
    it=0; fails=0
    while time.time()<DEAD-0.2:
        it+=1
        m=rng.integers(0,5)
        if m==0:
            z0=rand_init(rng)
        else:
            sc=[0.005,0.02,0.05,0.15][m-1]
            z0=best.copy()
            z0[:2*N]+=rng.normal(0,1,2*N)*sc*rng.uniform(0.3,1.0)
            z0[:N]=np.clip(z0[:N],0,W); z0[N:2*N]=np.clip(z0[N:2*N],0,H)
            z0[2*N:]=np.maximum(z0[2*N:],1e-6)
            if m==4:
                # smarter: move a few circles
                idx=rng.choice(N,rng.integers(1,5),replace=False)
                z0[idx]+=rng.normal(0,0.08,len(idx))
                z0[2*N+idx]*=rng.uniform(0.6,1.0)
        out=polish(z0)
        if out is None: continue
        z,v,mv=out
        if mv>-1e-9 and v>bestv+1e-10:
            bestv=v; best=z.copy(); np.save('/work/best.npy',best)
            print(it,'%.6f'%v,flush=True)
        if time.time()>DEAD-0.2: break
    print('final',it,bestv)
