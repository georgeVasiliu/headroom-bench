import numpy as np, time, sys
N=650
A=np.load('A.npy'); diag=np.load('diagA.npy')
seed=int(sys.argv[1]); TMAX=float(sys.argv[2]); init=sys.argv[3]
KMAX=int(sys.argv[4]) if len(sys.argv)>4 else 40
TH=float(sys.argv[5]) if len(sys.argv)>5 else 12.0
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
def pair_improve(x,g,E):
    while True:
        d=-4*x*g+4*diag
        M=d[:,None]+d[None,:]+8*A*(x[:,None]*x[None,:])
        np.fill_diagonal(M,np.inf)
        k=int(np.argmin(M))
        i,j=divmod(k,N)
        if M[i,j]>=0: return E
        for q in (i,j):
            xj=x[q]; E+=-4*xj*g[q]+4*diag[q]; g-=2*xj*A[:,q]; x[q]=-xj
        E=descend(x,g,E)
t0=time.time(); it=0; cur=E; noimp=0
E=pair_improve(x,g,E)
if E<bestE: bestE=E; bestx=x.copy(); print('pair improved to',E,flush=True)
while time.time()-t0<TMAX:
    it+=1
    k=int(rng.integers(3,KMAX))
    js=rng.choice(N,k,replace=False)
    for j in js:
        xj=x[j]; E+=-4*xj*g[j]+4*diag[j]; g-=2*xj*A[:,j]; x[j]=-xj
    E=descend(x,g,E)
    if E<bestE:
        E=pair_improve(x,g,E)
        bestE=E; bestx=x.copy(); cur=E; noimp=0
        np.save('ils2_best_%d.npy'%seed,bestx)
        print('best',bestE,round(time.time()-t0,2),'it',it,flush=True)
    elif E<=cur+TH:
        cur=E; noimp+=1
    else:
        x=bestx.copy(); g=A@x; E=float(x@g); cur=E; noimp+=1
    if noimp>4000:
        x=bestx.copy(); g=A@x; E=float(x@g); cur=E; noimp=0
print('seed',seed,'best',bestE,'iters',it)
