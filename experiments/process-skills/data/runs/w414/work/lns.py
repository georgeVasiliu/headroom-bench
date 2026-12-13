import numpy as np, time, sys
from lib import *
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 1)
TL=float(sys.argv[2]) if len(sys.argv)>2 else 30.0
t0=time.time()
Mi=M  # int64
def sub_descent(u,G,A,n):
    # G = A u + b already
    while True:
        a=-4*u*G
        i=int(np.argmin(a))
        if a[i]>=0: break
        G-=2*u[i]*A[:,i]; u[i]=-u[i]
    # pair moves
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
    u=x[idx].copy()
    G=A@u+b
    u=sub_descent(u,G,A,n)
    x=x.copy(); x[idx]=u
    return x

s=open('best.txt').read().strip()
x=np.array([1 if c=='+' else -1 for c in s],dtype=np.int64)
def Eof(x): return int(D+x@Mi@x)
E=Eof(x); print('load',E,flush=True)
bestE=E; best=x.copy()
it=0
while time.time()-t0<TL:
    it+=1
    r=rng.random()
    if r<0.35:
        S=np.arange(0,N,2) if rng.random()<0.5 else np.arange(1,N,2)
    elif r<0.55:
        S=np.nonzero(rng.random(N)<0.5)[0]
    else:
        k=int(rng.integers(N//4,N))
        S=rng.choice(N,k,replace=False)
    xn=solve_block(x,S)
    En=Eof(xn)
    if En<=E:
        x=xn; E=En
        if E<bestE:
            bestE=E; best=x.copy()
            open('best.txt','w').write(''.join('+' if v>0 else '-' for v in best)+'\n')
            print(it,bestE,"%.1fs"%(time.time()-t0),flush=True)
print('final',bestE,'iters',it)
