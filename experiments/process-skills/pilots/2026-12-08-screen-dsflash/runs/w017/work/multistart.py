import numpy as np, sys, time, random
from solver import solve, cons, N, W, H, write_sol
import verify

def load(path):
    C=[[float(v) for v in l.split()] for l in open(path) if l.strip()]
    z=np.zeros(3*N)
    for k,(x,y,r) in enumerate(C):
        z[3*k]=x;z[3*k+1]=y;z[3*k+2]=r
    return z

def rand_start(rng, mode):
    z=np.zeros(3*N)
    for k in range(N):
        # sample center in L
        while True:
            x=rng.uniform(0.0,W); y=rng.uniform(0.0,H)
            if x>=1 and y>=1: continue
            break
        z[3*k]=x;z[3*k+1]=y;z[3*k+2]=rng.uniform(0.01,0.15)
    return z

def perturb(z,rng,scale):
    z=z.copy()
    for k in range(N):
        z[3*k]+=rng.gauss(0,scale); z[3*k+1]+=rng.gauss(0,scale)
        z[3*k]*=1.0
        z[3*k]=min(max(z[3*k],0.0),W); z[3*k+1]=min(max(z[3*k+1],0.0),H)
        z[3*k+2]*=np.exp(rng.gauss(0,0.25))
    return z

def main(seed_path, tlimit, seed):
    rng=random.Random(seed)
    zb=load(seed_path)
    res,mc=solve(zb); best=-res.fun
    print("seed value",best,mc,flush=True)
    if mc>-1e-12: zb=res.x
    t0=time.time(); it=0
    while time.time()-t0<tlimit:
        it+=1
        u=rng.random()
        if u<0.45:
            z0=perturb(zb,rng,rng.choice([0.02,0.05,0.1,0.2,0.3]))
        elif u<0.62:
            z0=rand_start(rng,0)
        else:
            z0=perturb(zb,rng,rng.choice([0.005,0.01,0.03]))
            # shrink some radii
            for k in rng.sample(range(N),rng.randint(1,4)):
                z0[3*k+2]*=0.5
        r,mc2=solve(z0,maxiter=400)
        if mc2>-1e-11:
            r2,mc3=solve(r.x,maxiter=400)
            if -r2.fun>=-r.fun: r=r2; mc2=mc3
        v=-r.fun
        if mc2>-1e-11 and v>best+1e-9:
            best=v; zb=r.x
            write_sol(zb,'/work/best.txt',shrink=1e-9)
            print("improve",best,"it",it,flush=True)
        if mc2<=-1e-11 and v>best+0.05:
            pass
    print("final",best,"iters",it)

if __name__=='__main__':
    main(sys.argv[1], float(sys.argv[2]), int(sys.argv[3]))
