import numpy as np, time, sys, os
sys.path.insert(0,'/work')
from core import N,W,Wd,E,init_g,flip,descent
from tabu2 import tabu
tlim=float(sys.argv[1]); seed=int(sys.argv[2]) if len(sys.argv)>2 else 0
rng=np.random.default_rng(seed)
f=np.load('/work/best_mult5.npy')
x,e=descent(f)
best=(e,x.copy()); print("seed descent",e,flush=True)
if os.path.exists('/work/best_full2.npy'):
    y=np.load('/work/best_full2.npy'); ey=E(y)
    if ey<best[0]: best=(ey,y.copy()); print("loaded",ey,flush=True)
np.save('/work/best_full2.npy',best[1])
t0=time.time(); runs=0
while time.time()-t0<tlim:
    runs+=1
    r=rng.random()
    if r<0.6:
        s=best[1].copy(); k=int(rng.integers(1,15))
        idx=rng.choice(np.arange(1,N+1),size=k,replace=False); s[idx]=-s[idx]
    else:
        s=f.copy(); k=int(rng.integers(1,30))
        idx=rng.choice(np.arange(1,N+1),size=k,replace=False); s[idx]=-s[idx]
        s,_=descent(s)
    ten=int(rng.integers(6,30)); its=int(rng.integers(80000,200000))
    bx,b=tabu(s,its,ten,rng)
    if b<best[0]:
        best=(b,bx.copy()); np.save('/work/best_full2.npy',bx)
        print("improved",b,"run",runs,"t",round(time.time()-t0,1),flush=True)
print("BEST",best[0],"runs",runs)
