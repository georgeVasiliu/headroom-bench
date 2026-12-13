import numpy as np, time, sys, os
sys.path.insert(0,'/work')
from core import N,W,Wd,E,init_g,flip,descent
from tabu2 import tabu
tlim=float(sys.argv[1]); seed=int(sys.argv[2]) if len(sys.argv)>2 else 0
rng=np.random.default_rng(seed)
f=np.load('/work/best_mult2.npy')
x0,e0=descent(f)
best=(e0,x0.copy())
if os.path.exists('/work/best_full.npy'):
    y=np.load('/work/best_full.npy'); ey=E(y)
    if ey<best[0]: best=(ey,y.copy())
print("start best",best[0],flush=True)
np.save('/work/best_full.npy',best[1])
t0=time.time(); runs=0
while time.time()-t0<tlim:
    runs+=1
    r=rng.random()
    if r<0.5:
        s=best[1].copy(); k=rng.integers(2,40)
        idx=rng.choice(np.arange(1,N+1),size=k,replace=False); s[idx]=-s[idx]
    elif r<0.8:
        s,_=descent(rng.choice([-1,1],size=N+1).astype(np.int64))
    else:
        s=f.copy(); k=rng.integers(5,120)
        idx=rng.choice(np.arange(1,N+1),size=k,replace=False); s[idx]=-s[idx]
        s,_=descent(s)
    ten=int(rng.integers(7,25))
    bx,b=tabu(s,int(rng.integers(20000,60000)),ten,rng)
    if b<best[0]:
        best=(b,bx.copy()); np.save('/work/best_full.npy',bx)
        print("improved",b,"run",runs,"t",round(time.time()-t0,1),flush=True)
print("BEST",best[0],"runs",runs)
