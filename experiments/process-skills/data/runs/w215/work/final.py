import numpy as np, time, sys, os
sys.path.insert(0,'/work')
from core import N,W,Wd,E,init_g,flip,descent
from tabu2 import tabu
Wf=W.astype(np.float64)
def twodesc(x,g):
    x=x.copy(); g=g.copy(); cur=E(x)
    while True:
        d1=(-4.0*x*g).astype(np.float64)
        M2=d1[:,None]+d1[None,:]+8.0*Wf*(x[:,None].astype(np.float64)*x[None,:].astype(np.float64))
        np.fill_diagonal(M2,1.0)
        idx=int(np.argmin(M2)); k,l=divmod(idx,N+1)
        if M2[k,l]>=-0.5: break
        flip(x,g,k); flip(x,g,l)
        cur+=int(round(M2[k,l]))
    return x,cur
def write(x):
    open('/work/solution.txt','w').write(''.join('+' if v>0 else '-' for v in x[1:])+'\n')
tlim=float(sys.argv[1]); seed=int(sys.argv[2]) if len(sys.argv)>2 else 0
rng=np.random.default_rng(seed)
x=np.load('/work/best_full2.npy'); g=init_g(x)
x,e=twodesc(x,g); print("2opt polish",e,flush=True)
x,e2=descent(x)
best=(e2,x.copy()); write(x); np.save('/work/best_full3.npy',x)
print("after descent",e2,flush=True)
t0=time.time(); runs=0
while time.time()-t0<tlim:
    runs+=1
    s=best[1].copy(); k=int(rng.integers(1,12))
    idx=rng.choice(np.arange(1,N+1),size=k,replace=False); s[idx]=-s[idx]
    ten=int(rng.integers(6,26)); its=int(rng.integers(60000,150000))
    bx,b=tabu(s,its,ten,rng)
    bx,b=twodesc(bx,init_g(bx))
    bx,b=descent(bx)
    if b<best[0]:
        best=(b,bx.copy()); write(bx); np.save('/work/best_full3.npy',bx)
        print("improved",b,"run",runs,"t",round(time.time()-t0,1),flush=True)
print("BEST",best[0],"runs",runs)
