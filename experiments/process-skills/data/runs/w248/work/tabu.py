import numpy as np, time, sys
N=650
A=np.load('A.npy'); diag=np.load('diagA.npy')
seed=int(sys.argv[1]); TMAX=float(sys.argv[2]); init=sys.argv[3] if len(sys.argv)>3 else ''
rng=np.random.default_rng(seed)
if init:
    x=np.load(init).astype(np.float64)
else:
    x=rng.choice([-1.0,1.0],N)
g=A@x; E=x@g
def energy(x): return float(x@(A@x))
assert abs(energy(x)-E)<0.5
bestE=E; bestx=x.copy()
t0=time.time()
tenure_base=8
tabu=np.zeros(N)
it=0
last_imp=0
while time.time()-t0<TMAX:
    it+=1
    d=-4*x*g+4*diag
    # aspiration
    mask=(tabu>it)
    dd=d.copy()
    if mask.any():
        asp = d+E < bestE
        mask = mask & ~asp
        dd[mask]=np.inf
    j=int(np.argmin(dd))
    # flip
    xj=x[j]
    E+=d[j]
    g-=2*xj*A[:,j]
    x[j]=-xj
    tabu[j]=it+tenure_base+int(rng.integers(0,tenure_base))
    if E<bestE-1e-9:
        bestE=E; bestx=x.copy(); last_imp=it
        np.save('tabu_best_%d.npy'%seed,bestx)
    if it-last_imp>20000:
        # restart from best with perturbation
        x=bestx.copy()
        k=int(rng.integers(3,15)); js=rng.choice(N,k,replace=False); x[js]*=-1
        g=A@x; E=x@g; tabu[:]=0; last_imp=it
print('seed',seed,'bestE',bestE,'iters',it)
print(''.join('+' if v>0 else '-' for v in bestx))
