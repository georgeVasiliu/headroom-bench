import numpy as np, time, sys
import opt, polish
N=28; W=2.0; H=1.6
rng=np.random.default_rng(int(sys.argv[2]) if len(sys.argv)>2 else 0)
budget=float(sys.argv[1]) if len(sys.argv)>1 else 60.0

def polish_z(z):
    z=opt.repair(z)
    for _ in range(3):
        r=polish.slsqp(z,maxiter=800)
        z=r.x
        if polish.cons(z).min()< -1e-12:
            z=opt.repair(z)
        else:
            break
    return opt.repair(z)

def kick(z,strength=0.15,k=4):
    z=z.copy()
    idx=rng.choice(N,size=k,replace=False)
    z[3*idx]+=rng.normal(0,strength,k)
    z[3*idx+1]+=rng.normal(0,strength,k)
    z[3*idx+2]*=rng.uniform(0.7,1.0,k)
    z[0::3]=np.clip(z[0::3],0,W); z[1::3]=np.clip(z[1::3],0,H)
    return z

best=-1; bestz=None
t0=time.time(); n=0
# initial: try grid and random starts
cands=[]
while time.time()-t0<budget:
    n+=1
    k=n%3
    if k==0:
        z0=opt.init_grid(rng,0.05)
    elif k==1:
        z0=opt.init_random(rng,0.065)
    else:
        z0=opt.rand_inside(rng)
    z=opt.optimize(z0,weights=(1e2,1e4,1e6),iters=500)
    z=polish_z(z)
    s=z[2::3].sum()
    cands.append(s)
    if s>best:
        best=s; bestz=z.copy()
        np.savetxt('/work/best.txt',bestz.reshape(N,3),fmt='%.17g')
        print('new best',round(best,6),'n',n,'t',round(time.time()-t0,1),flush=True)
    # basin hop from best
    if bestz is not None and time.time()-t0<budget*0.98:
        zb=polish_z(kick(bestz,0.10,3))
        s2=zb[2::3].sum(); cands.append(s2)
        if s2>best:
            best=s2; bestz=zb.copy()
            np.savetxt('/work/best.txt',bestz.reshape(N,3),fmt='%.17g')
            print('new best(bh)',round(best,6),'n',n,'t',round(time.time()-t0,1),flush=True)
np.save('/work/cands.npy',np.array(cands))
print('DONE',best,'trials',n,'median',np.median(cands))
