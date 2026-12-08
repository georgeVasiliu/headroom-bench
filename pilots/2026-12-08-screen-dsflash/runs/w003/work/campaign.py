import numpy as np, time, sys, math
import opt
from scipy.optimize import minimize
N=opt.N; W=opt.W; H=opt.H

def rand_init(rng):
    n=N
    while True:
        x=rng.uniform(0,W,n); y=rng.uniform(0,H,n)
        ok=(x<=1.0)|(y<=1.0)
        if ok.all(): break
    X=x[:,None]-x[None,:]; Y=y[:,None]-y[None,:]
    D=np.sqrt(X*X+Y*Y); D[D==0]=1e9
    mp=D.min()
    dx=np.maximum(1-x,0); dy=np.maximum(1-y,0)
    cor=np.sqrt(dx*dx+dy*dy)
    wall=np.minimum(np.minimum(x,W-x),np.minimum(y,H-y))
    r=min(0.4*mp, 0.4*cor.min(), 0.4*wall.min(), 0.1)
    r=max(r,1e-3)
    return np.concatenate([x,y,np.full(n,r)])

def refine(z,jitter=0.0,rng=None,vals=None,maxiter=400):
    if jitter>0:
        z=z.copy()
        z[:2*N]+=rng.normal(0,jitter,2*N)
        z[:N]=np.clip(z[:N],0,W); z[N:2*N]=np.clip(z[N:2*N],0,H)
        # make feasible-ish
        z[2*N:]*=0.9
    else:
        if vals is not None:
            z=z.copy(); z[2*N:]=vals
    res=opt.solve(z,maxiter)
    zz=res.x
    return zz, opt.total(zz), opt.cons(zz).min()

bestpath='/work/best.npy'
def load():
    try:
        return np.load(bestpath)
    except Exception:
        return None

if __name__=='__main__':
    T=float(sys.argv[1]); seed=int(sys.argv[2]) if len(sys.argv)>2 else 0
    rng=np.random.default_rng(seed)
    t0=time.time()
    best=load(); bestv=-1 if best is None else opt.total(best)
    print('start best',bestv,flush=True)
    it=0
    while time.time()-t0<T:
        it+=1
        if it%3==1 or best is None:
            z0=rand_init(rng)
        else:
            jitter=rng.choice([0.01,0.03,0.06,0.12])
            z0=best.copy()
            z0[:2*N]+=rng.normal(0,jitter,2*N)
            z0[:N]=np.clip(z0[:N],0,W); z0[N:2*N]=np.clip(z0[N:2*N],0,H)
            z0[2*N:]*=1.0
        try:
            z,v,mv=refine(z0,0,rng=rng)
        except Exception as e:
            continue
        if mv>-1e-9 and v>bestv+1e-9:
            bestv=v;best=z.copy();np.save(bestpath,best)
            print(it,'%.6f'%v,flush=True)
    print('final',it,bestv)
