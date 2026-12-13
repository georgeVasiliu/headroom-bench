import numpy as np, time, sys, itertools
N=650
A=np.load('A.npy'); diag=np.load('diagA.npy')
seed=int(sys.argv[1]); TMAX=float(sys.argv[2]); init=sys.argv[3]; k=int(sys.argv[4])
rng=np.random.default_rng(seed)
x=np.load(init).astype(np.float64)
g=A@x; E=float(x@g)
bestE=E; bestx=x.copy()
allZ=None
def descend(x,g,E):
    while True:
        d=-4*x*g+4*diag
        j=int(np.argmin(d))
        if d[j]>=0: return E
        xj=x[j]; E+=d[j]; g-=2*xj*A[:,j]; x[j]=-xj
Z=((np.arange(2**k)[:,None]>>np.arange(k)[None,:])&1)*2-1.0
t0=time.time(); it=0
E=descend(x,g,E)
if E<bestE: bestE=E; bestx=x.copy()
while time.time()-t0<TMAX:
    it+=1
    mode=rng.integers(3)
    if mode==0:
        S=rng.choice(N,k,replace=False)
    elif mode==1:
        st=int(rng.integers(0,N-k+1)); S=np.arange(st,st+k)
    else:
        d=int(rng.integers(1,40)); cand=np.arange(d-1,N,d)
        if len(cand)<k: continue
        S=rng.choice(cand,k,replace=False)
    AS=A[np.ix_(S,S)]
    xs=x[S]
    b=g[S]-AS@xs
    vals=np.einsum('ij,ij->i',Z@AS,Z)+2*(Z@b)
    i=int(np.argmin(vals))
    if vals[i] < -1e-9:
        x[S]=Z[i]
        g=A@x; E=float(x@g)
        E=descend(x,g,E)
        if E<bestE:
            bestE=E; bestx=x.copy(); np.save('lns_best_%d.npy'%seed,bestx)
            print('best',bestE,round(time.time()-t0,2),'it',it,flush=True)
print('seed',seed,'best',bestE,'it',it)
