import numpy as np, time, sys
N=650
A=np.load('A.npy'); diag=np.load('diagA.npy')
seed=int(sys.argv[1]); TMAX=float(sys.argv[2]); init=sys.argv[3]
rng=np.random.default_rng(seed)
x=np.load(init).astype(np.float64)
g=A@x; E=float(x@g)
bestE=E; bestx=x.copy()
t0=time.time()
T0=float(sys.argv[4]) if len(sys.argv)>4 else 30.0
T1=float(sys.argv[5]) if len(sys.argv)>5 else 1.0
steps=0
while True:
    t=time.time()-t0
    if t>TMAX: break
    T=T0*(T1/T0)**(t/TMAX)
    for _ in range(2000):
        j=int(rng.integers(N))
        xj=x[j]
        d=-4*xj*g[j]+4*diag[j]
        if d<=0 or rng.random()<np.exp(-d/T):
            E+=d
            g-=2*xj*A[:,j]
            x[j]=-xj
            if E<bestE:
                bestE=E; bestx=x.copy()
        steps+=1
    if E<bestE: pass
# final descent
x=bestx.copy(); g=A@x; E=float(x@g)
while True:
    d=-4*x*g+4*diag
    j=int(np.argmin(d))
    if d[j]>=0: break
    xj=x[j]; E+=d[j]; g-=2*xj*A[:,j]; x[j]=-xj
bestE=E; bestx=x.copy()
np.save('sa_best_%d.npy'%seed,bestx)
print('seed',seed,'E',bestE,'steps',steps)
