import numpy as np, time, sys
import opt, polish
N=28; W=2.0; H=1.6
rng=np.random.default_rng(int(sys.argv[2]) if len(sys.argv)>2 else 0)
budget=float(sys.argv[1])
def polish_z(z):
    z=opt.repair(z)
    for _ in range(3):
        r=polish.slsqp(z,maxiter=800); z=r.x
        if polish.cons(z).min() < -1e-12: z=opt.repair(z)
        else: break
    return opt.repair(z)
def kick(z,strength,k,shrink):
    z=z.copy()
    if k>0:
        idx=rng.choice(N,size=min(k,N),replace=False)
        z[3*idx]+=rng.normal(0,strength,len(idx))
        z[3*idx+1]+=rng.normal(0,strength,len(idx))
        z[3*idx+2]*=rng.uniform(0.6,1.0,len(idx))
    if shrink<1: z[2::3]*=shrink
    z[0::3]=np.clip(z[0::3],0,W); z[1::3]=np.clip(z[1::3],0,H)
    return z
best=np.loadtxt('/work/best.txt').ravel()
best=polish_z(best); bs=best[2::3].sum()
print('start',bs,flush=True)
np.savetxt('/work/best.txt',best.reshape(N,3),fmt='%.17g')
t0=time.time(); it=0; fail=0
cur=best.copy(); cs=bs
while time.time()-t0<budget:
    it+=1
    r=rng.random()
    if r<0.45: st,k,sh=0.06,2,1.0
    elif r<0.75: st,k,sh=0.18,4,1.0
    elif r<0.9: st,k,sh=0.35,8,1.0
    else: st,k,sh=0.12,0,0.85
    z=polish_z(kick(cur,st,k,sh))
    s=z[2::3].sum()
    if s>cs-1e-12:
        cur=z; cs=s
        if s>bs:
            best=z.copy(); bs=s
            np.savetxt('/work/best.txt',best.reshape(N,3),fmt='%.17g')
            print('best',round(bs,7),'it',it,'t',round(time.time()-t0,1),flush=True)
        fail=0
    else:
        fail+=1
        if fail>6: cur=best.copy(); cs=bs; fail=0
print('DONE',bs,it)
