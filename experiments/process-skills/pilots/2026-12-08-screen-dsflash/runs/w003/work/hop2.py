import numpy as np, time, sys
import opt
N=opt.N; W=opt.W; H=opt.H

def write(z,path='/work/solution.txt'):
    x=z[:N]; y=z[N:2*N]; r=z[2*N:]
    lines=["%.15f %.15f %.15f"%(x[i],y[i],r[i]-1e-9) for i in range(N)]
    open(path,'w').write("\n".join(lines)+"\n")

def rand_init(rng):
    while True:
        x=rng.uniform(0,W,N); y=rng.uniform(0,H,N)
        if not ((x>1.0)&(y>1.0)).any(): break
    d=np.hypot(x[:,None]-x[None,:],y[:,None]-y[None,:]); np.fill_diagonal(d,1e9)
    dx=np.maximum(1-x,0); dy=np.maximum(1-y,0)
    cor=np.sqrt(dx*dx+dy*dy)
    wall=np.minimum(np.minimum(x,W-x),np.minimum(y,H-y))
    r=min(0.4*d.min(),0.4*cor.min(),0.4*wall.min(),0.1)
    return np.concatenate([x,y,np.full(N,max(r,1e-3))])

if __name__=='__main__':
    T=float(sys.argv[1]); seed=int(sys.argv[2])
    rng=np.random.default_rng(seed)
    t0=time.time(); DEAD=t0+T
    best=np.load('/work/best.npy'); bestv=opt.total(best)
    it=0
    while time.time()<DEAD-0.25:
        it+=1
        if it%2==0:
            z0=rand_init(rng)
        else:
            z0=best.copy()
            sc=rng.choice([0.25,0.4,0.6])
            z0[:2*N]+=rng.normal(0,sc,2*N)
            z0[:N]=np.clip(z0[:N],0,W); z0[N:2*N]=np.clip(z0[N:2*N],0,H)
            bad=(z0[:N]>1)&(z0[N:2*N]>1)
            z0[:N][bad]=np.minimum(z0[:N][bad],1.0)
            z0[2*N:]=np.full(N,0.03)
        try: res=opt.solve(z0,150)
        except Exception: continue
        z=res.x; v=opt.total(z)
        if opt.cons(z).min()>-1e-9 and v>bestv+1e-10:
            bestv=v; best=z.copy(); np.save('/work/best.npy',best); write(best)
            print(it,'%.6f'%v,flush=True)
    print('final',it,bestv)
