import numpy as np, time, sys
N=650
spf=np.zeros(N+1,dtype=np.int64)
for i in range(2,N+1):
    if spf[i]==0:
        for j in range(i,N+1,i):
            if spf[j]==0: spf[j]=i
primes=[i for i in range(2,N+1) if spf[i]==i]
P_=len(primes)
I=np.zeros((P_,N))
for j,p in enumerate(primes):
    for n in range(p,N+1,p):
        m=n;c=0
        while m%p==0: m//=p;c+=1
        if c%2==1: I[j,n-1]=1.0
w=(N//np.arange(1,N+1)).astype(np.float64)
oddidx=[np.nonzero(I[j])[0]+1 for j in range(P_)]
def Eof(f):
    P=np.cumsum(f[1:]).astype(np.float64)
    return float(w@(P*P))
def state(f):
    F=f[1:].astype(np.float64)
    A=np.cumsum(I*F,axis=1)
    P=np.cumsum(F)
    return A,P
def deltas(A,P):
    return -4.0*(A@(w*P))+4.0*((A*A)@w)
def greedy(f):
    f=f.copy()
    while True:
        A,P=state(f); d=deltas(A,P)
        j=int(np.argmin(d))
        if d[j]>=-0.5: break
        f[oddidx[j]]=-f[oddidx[j]]
    return f,Eof(f)
tlim=float(sys.argv[1]); seed=int(sys.argv[2]) if len(sys.argv)>2 else 0
rng=np.random.default_rng(seed)
best=(10**9,None)
for fn in ['/work/best_mult3.npy','/work/best_mult2.npy']:
    try:
        f=np.load(fn); g,e=greedy(f)
        print(fn,"greedy->",e,flush=True)
        if e<best[0]: best=(e,g.copy()); np.save('/work/best_mult4.npy',g)
    except Exception as ex: print(ex)
t0=time.time(); it=0
while time.time()-t0<tlim:
    it+=1
    s=best[1].copy()
    k=int(rng.integers(2,7))
    js=rng.choice(P_,size=k,replace=False)
    for j in js: s[oddidx[j]]=-s[oddidx[j]]
    g,e=greedy(s)
    if e<best[0]:
        best=(e,g.copy()); np.save('/work/best_mult4.npy',g)
        print("best",e,"it",it,"t",round(time.time()-t0,1),flush=True)
print("BEST",best[0],"iters",it)
