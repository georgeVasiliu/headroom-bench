import numpy as np, time, sys
N=650
c=np.array([N//m for m in range(1,N+1)],dtype=np.int64)
def Eof(x):
    S=np.cumsum(x); return int(np.sum(c*S*S))
def make_R(mode):
    rows=[]
    if mode=='cm':  # completely multiplicative: rows = primes, R[p,n]=1 iff p|n
        primes=[]
        for n in range(2,N+1):
            if all(n%p for p in primes if p*p<=n): primes.append(n)
        R=np.zeros((len(primes),N),dtype=np.int64)
        for i,p in enumerate(primes):
            R[i,p-1::p]=1
    else:  # multiplicative on prime powers: rows = (p,e), R=1 iff p^e||n
        R=[]
        for p in range(2,N+1):
            if all(p%q for q in range(2,int(p**0.5)+1)):
                e=1; pe=p
                while pe<=N:
                    r=np.zeros(N,dtype=np.int64)
                    for n in range(pe,N+1,pe):
                        t=n; k=0
                        while t%p==0: t//=p; k+=1
                        if k==e: r[n-1]=1
                    R.append(r)
                    e+=1; pe*=p
        R=np.array(R)
    return R
def search(R, tlimit, seed, out):
    rng=np.random.default_rng(seed)
    rows,n=R.shape
    def build(b): return (-1)**((b@R)%2)
    def Tmat(x): return np.cumsum(R*x[None,:],axis=1)
    best=[10**9,None]
    t0=time.time(); ntrial=0
    while time.time()-t0<tlimit:
        ntrial+=1
        b=rng.integers(0,2,rows)
        x=build(b); E=Eof(x)
        improved=True
        while improved:
            improved=False
            S=np.cumsum(x); T=Tmat(x)
            dl=4*((T*T)@c - T@(c*S))
            i=int(np.argmin(dl))
            if dl[i]<0:
                b[i]^=1; x=build(b); E=Eof(x); improved=True
        # ILS kicks
        for kick in range(30):
            b2=b.copy()
            k=rng.integers(1,6)
            idx=rng.choice(rows,k,replace=False); b2[idx]^=1
            x=build(b2); E=Eof(x)
            improved=True
            while improved:
                improved=False
                S=np.cumsum(x); T=Tmat(x)
                dl=4*((T*T)@c - T@(c*S))
                i=int(np.argmin(dl))
                if dl[i]<0:
                    b2[i]^=1; x=build(b2); E=Eof(x); improved=True
            if E<E:
                b,E=b2,E
            if E<best[0]:
                best=[E,x.copy()]
                print("   ",out,E,flush=True)
    return best
if __name__=='__main__':
    mode=sys.argv[1]; tl=float(sys.argv[2])
    R=make_R(mode); print(mode,"rows",len(R))
    b=search(R,tl,int(sys.argv[3]),mode)
    np.save('fam_%s.npy'%mode,b[1])
    print(mode,"best",b[0])
