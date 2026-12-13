import numpy as np, time, sys
N=650
A=np.load('A.npy'); diag=np.load('diagA.npy')
seed=int(sys.argv[1]); TMAX=float(sys.argv[2]); init=sys.argv[3]
rng=np.random.default_rng(seed)
x=np.load(init).astype(np.float64)
g=A@x; E=float(x@g)
def direct(x): return float(x@(A@x))
assert abs(direct(x)-E)<1e-6
bestE=E; bestx=x.copy()
def flip(x,g,E,j):
    xj=x[j]
    E+=-4*xj*g[j]+4*diag[j]
    g-=2*xj*A[:,j]
    x[j]=-xj
    return E
def descend(x,g,E):
    while True:
        d=-4*x*g+4*diag
        j=int(np.argmin(d))
        if d[j]>=0: return E,j
        E=flip(x,g,E,j)
def pair_improve(x,g,E):
    # one best improving 2-flip, repeated
    while True:
        d=-4*x*g+4*diag
        M=d[:,None]+d[None,:]+8*A*(x[:,None]*x[None,:])
        np.fill_diagonal(M,np.inf)
        k=int(np.argmin(M))
        i,j=divmod(k,N)
        if M[i,j]>=0: return E
        E=flip(x,g,E,i); E=flip(x,g,E,j)
        E,_=descend(x,g,E)
t0=time.time(); it=0; cur=E
while time.time()-t0<TMAX:
    it+=1
    k=int(rng.integers(2,26))
    js=rng.choice(N,k,replace=False)
    for j in js: E=flip(x,g,E,j)
    E,_=descend(x,g,E)
    if E<bestE:
        E=pair_improve(x,g,E)
        bestE=E; bestx=x.copy()
        np.save('ils_best_%d.npy'%seed,bestx)
        print('best',bestE,round(time.time()-t0,2),'it',it,flush=True)
        cur=E
    elif E<=cur+8:
        cur=E
    else:
        x=bestx.copy(); g=A@x; E=float(x@g); cur=E
print('seed',seed,'best',bestE,'iters',it)
print(''.join('+' if v>0 else '-' for v in bestx))
