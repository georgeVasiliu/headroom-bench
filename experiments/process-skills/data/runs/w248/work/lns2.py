import numpy as np, time, sys
N=650
A=np.load('A.npy'); diag=np.load('diagA.npy')
seed=int(sys.argv[1]); TMAX=float(sys.argv[2]); init=sys.argv[3]
rng=np.random.default_rng(seed)
x=np.load(init).astype(np.float64)
g=A@x; E=float(x@g)
bestE=E; bestx=x.copy()
def descend(x,g,E):
    while True:
        d=-4*x*g+4*diag
        j=int(np.argmin(d))
        if d[j]>=0: return E
        xj=x[j]; E+=d[j]; g-=2*xj*A[:,j]; x[j]=-xj
K=15
Z=((np.arange(2**K)[:,None]>>np.arange(K)[None,:])&1)*2-1.0
t0=time.time(); it=0
while time.time()-t0<TMAX:
    it+=1
    r=rng.random()
    if r<0.15:
        k=int(rng.integers(3,14)); js=rng.choice(N,k,replace=False)
        for j in js:
            xj=x[j]; E+=-4*xj*g[j]+4*diag[j]; g-=2*xj*A[:,j]; x[j]=-xj
        E=descend(x,g,E)
        if E>bestE+25:
            x=bestx.copy(); g=A@x; E=float(x@g)
        continue
    mode=rng.integers(3)
    if mode==0: S=rng.choice(N,K,replace=False)
    elif mode==1:
        st=int(rng.integers(0,N-K+1)); S=np.arange(st,st+K)
    else:
        d=int(rng.integers(1,40)); cand=np.arange(d-1,N,d)
        if len(cand)<K: continue
        S=rng.choice(cand,K,replace=False)
    AS=A[np.ix_(S,S)]; b=g[S]-AS@x[S]
    vals=np.einsum('ij,ij->i',Z@AS,Z)+2*(Z@b)
    i=int(np.argmin(vals))
    if vals[i]<-1e-9:
        x[S]=Z[i]; g=A@x; E=float(x@g); E=descend(x,g,E)
        if E<bestE:
            bestE=E; bestx=x.copy(); np.save('lns2_best_%d.npy'%seed,bestx)
            print('best',bestE,round(time.time()-t0,2),'it',it,flush=True)
print('seed',seed,'best',bestE,'it',it)
