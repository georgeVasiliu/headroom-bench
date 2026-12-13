import numpy as np, time, sys
from lib import *
M32=M.astype(np.int32)
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 1)
TL=float(sys.argv[2]) if len(sys.argv)>2 else 30.0
t0=time.time()
def single_descent(x,G,E):
    while True:
        a=-4*x*G
        i=int(np.argmin(a))
        if a[i]>=0: return E
        E+=int(a[i]); G-=2*x[i]*M32[:,i]; x[i]=-x[i]
def pair_descent(x,G,E):
    while True:
        a=-4*x*G
        P=a[:,None]+a[None,:]+8*M32*(x[:,None]*x[None,:])
        np.fill_diagonal(P,1)
        k=int(np.argmin(P)); i,j=divmod(k,N)
        if P[i,j]>=0: return E
        E+=int(P[i,j])
        G-=2*(x[i]*M32[:,i]+x[j]*M32[:,j])
        x[i]=-x[i]; x[j]=-x[j]
        E=single_descent(x,G,E)
def best_triple(x,G,E,ncand=150):
    a=(-4*x*G).astype(np.int64)
    P=a[:,None]+a[None,:]+8*M.astype(np.int64)*(x[:,None]*x[None,:])
    np.fill_diagonal(P,1)
    flat=np.argsort(P,axis=None)[:ncand]
    bestv=0; bestS=None
    for k in flat:
        i,j=divmod(int(k),N)
        if P[i,j]>=0: break
        C=a[i]+a[j]+8*M[i,j]*x[i]*x[j]
        v=C+a+8*x*(M[:,i]*x[i]+M[:,j]*x[j])
        v[i]=1; v[j]=1
        kk=int(np.argmin(v))
        if v[kk]<bestv: bestv=int(v[kk]); bestS=(i,j,kk)
    return bestv,bestS
s=open('best.txt').read().strip()
x=np.array([1 if c=='+' else -1 for c in s],dtype=np.int32)
G=M32@x; E=int(D+x.astype(np.int64)@(M@x.astype(np.int64)))
print('load',E,flush=True)
E=single_descent(x,G,E); E=pair_descent(x,G,E)
print('after descent',E,flush=True)
it=0
while time.time()-t0<TL:
    it+=1
    v,S=best_triple(x,G,E)
    if S is None:
        # random 4-flip perturbation
        idx=rng.choice(N,4,replace=False)
        for i in idx:
            G-=2*x[i]*M32[:,i]; x[i]=-x[i]
        E=int(D+x.astype(np.int64)@(M@x.astype(np.int64)))
        E=single_descent(x,G,E); E=pair_descent(x,G,E)
        continue
    i,j,k=S
    for t in (i,j,k):
        G-=2*x[t]*M32[:,t]; x[t]=-x[t]
    E+=v
    E=single_descent(x,G,E); E=pair_descent(x,G,E)
    print(it,E,"%.1f"%(time.time()-t0),flush=True)
    if E<6571:
        open('best.txt','w').write(''.join('+' if vv>0 else '-' for vv in x)+'\n')
print('final',E)
