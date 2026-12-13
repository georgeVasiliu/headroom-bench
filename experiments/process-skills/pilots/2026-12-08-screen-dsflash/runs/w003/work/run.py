import numpy as np, math, time, sys
import lpopt, opt
N=28; W=2.0; H=1.6

def feasible_positions(rng):
    while True:
        x=rng.uniform(0,W,N); y=rng.uniform(0,H,N)
        bad=(x>1.0)&(y>1.0)
        if bad.any(): continue
        d=np.hypot(x[:,None]-x[None,:],y[:,None]-y[None,:])
        np.fill_diagonal(d,1e9)
        if d.min()>0.15: return x,y

def polish(x,y,r):
    z=np.concatenate([x,y,np.maximum(r,1e-6)])
    bestz=z; bestv=-1; bestmv=-1e9
    for jit in [0.0]:
        try:
            res=opt.solve(z,600)
        except Exception:
            return None
        zz=res.x
        v=opt.total(zz); mv=opt.cons(zz).min()
        if mv>-1e-9 and v>bestv: bestv=v; bestz=zz.copy(); bestmv=mv
    return (bestz,bestv,bestmv)

if __name__=='__main__':
    T=float(sys.argv[1]); seed=int(sys.argv[2]) if len(sys.argv)>2 else 0
    rng=np.random.default_rng(seed)
    t0=time.time(); it=0
    bestv=-1; best=None
    try:
        b=np.load('/work/best.npy'); best=b; bestv=opt.total(b)
    except Exception: pass
    print('start',bestv,flush=True)
    while time.time()-t0<T:
        it+=1
        x,y=feasible_positions(rng)
        x,y,g,r=lpopt.ascent(x,y,iters=300)
        if g is None: continue
        out=polish(x,y,r)
        if out is None: continue
        z,v,mv=out
        if v>bestv+1e-9:
            bestv=v; best=z.copy(); np.save('/work/best.npy',best)
            print(it,'%.6f'%v,'lp',('%.4f'%g),flush=True)
    print('final',it,bestv)
