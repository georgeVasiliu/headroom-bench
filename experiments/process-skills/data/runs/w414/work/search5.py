import numpy as np, time, sys
from lib import *
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 1)
TL=float(sys.argv[2]) if len(sys.argv)>2 else 30.0
t0=time.time()
Mi=M
def sub_descent(u,G,A,n):
    while True:
        a=-4*u*G
        i=int(np.argmin(a))
        if a[i]>=0: break
        G-=2*u[i]*A[:,i]; u[i]=-u[i]
    while True:
        a=-4*u*G
        P=a[:,None]+a[None,:]+8*A*(u[:,None]*u[None,:])
        np.fill_diagonal(P,1)
        k=int(np.argmin(P)); i,j=divmod(k,n)
        if P[i,j]>=0: break
        G-=2*(u[i]*A[:,i]+u[j]*A[:,j])
        u[i]=-u[i]; u[j]=-u[j]
        while True:
            a=-4*u*G
            ii=int(np.argmin(a))
            if a[ii]>=0: break
            G-=2*u[ii]*A[:,ii]; u[ii]=-u[ii]
    return u
def solve_block(x,S):
    n=len(S); idx=np.asarray(S)
    mask=np.ones(N,bool); mask[idx]=False
    comp=np.nonzero(mask)[0]
    A=Mi[np.ix_(idx,idx)]
    b=Mi[np.ix_(idx,comp)]@x[comp]
    u=x[idx].copy(); G=A@u+b
    u=sub_descent(u,G,A,n)
    x=x.copy(); x[idx]=u
    return x
def full_descent(x):
    G=Mi@x
    while True:
        a=-4*x*G
        i=int(np.argmin(a))
        if a[i]>=0: break
        G-=2*x[i]*Mi[:,i]; x[i]=-x[i]
    while True:
        a=-4*x*G
        P=a[:,None]+a[None,:]+8*Mi*(x[:,None]*x[None,:])
        np.fill_diagonal(P,1)
        k=int(np.argmin(P)); i,j=divmod(k,N)
        if P[i,j]>=0: break
        G-=2*(x[i]*Mi[:,i]+x[j]*Mi[:,j])
        x[i]=-x[i]; x[j]=-x[j]
        while True:
            a=-4*x*G
            ii=int(np.argmin(a))
            if a[ii]>=0: break
            G-=2*x[ii]*Mi[:,ii]; x[ii]=-x[ii]
    return x
def Eof(x): return int(D+x@Mi@x)
def lns(x,E,rounds):
    for r in range(rounds):
        rr=rng.random()
        if rr<0.4:
            S=np.arange(0,N,2) if rng.random()<0.5 else np.arange(1,N,2)
        elif rr<0.6:
            S=np.nonzero(rng.random(N)<0.5)[0]
        else:
            S=rng.choice(N,int(rng.integers(80,N)),replace=False)
        xn=solve_block(x,S); En=Eof(xn)
        if En<E: x,E=xn,En
    return x,E
bestE=10**18; best=None
try:
    s=open('best.txt').read().strip()
    if len(s)==N:
        best=np.array([1 if c=='+' else -1 for c in s],dtype=np.int64); bestE=Eof(best)
except Exception: pass
print('start',bestE,flush=True)
it=0
while time.time()-t0<TL:
    it+=1
    if rng.random()<0.6 or best is None:
        x=(rng.integers(0,2,N)*2-1).astype(np.int64)
        x=full_descent(x)
    else:
        x=best.copy(); k=int(rng.integers(2,60))
        idx=rng.choice(N,k,replace=False); x[idx]=-x[idx]
        x=full_descent(x)
    E=Eof(x)
    x,E=lns(x,E,6)
    if E<bestE:
        bestE=E; best=x.copy()
        open('best.txt','w').write(''.join('+' if v>0 else '-' for v in best)+'\n')
        print(it,bestE,"%.1fs"%(time.time()-t0),flush=True)
print('final',bestE,'iters',it)
