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
    P=np.cumsum(f[1:]).astype(np.float64); return float(w@(P*P))
def greedy(f):
    f=f.copy()
    while True:
        F=f[1:].astype(np.float64)
        A=np.cumsum(I*F,axis=1); P=np.cumsum(F)
        d=-4.0*(A@(w*P))+4.0*((A*A)@w)
        j=int(np.argmin(d))
        if d[j]>=-0.5: break
        f[oddidx[j]]=-f[oddidx[j]]
    return f,Eof(f)
tlim=float(sys.argv[1]); seed=int(sys.argv[2]) if len(sys.argv)>2 else 0
rng=np.random.default_rng(seed)
best=(10**9,None)
for fn in ['/work/best_mult5.npy','/work/best_mult4.npy']:
    try:
        f=np.load(fn); g,e=greedy(f)
        if e<best[0]: best=(e,g.copy())
    except Exception as ex: print(ex)
np.save('/work/best_mult6.npy',best[1]); print("start",best[0],flush=True)
t0=time.time(); rounds=0
while time.time()-t0<tlim:
    rounds+=1
    f=best[1].copy() if rounds%3 else best[1].copy()
    P=np.cumsum(f[1:]).astype(np.float64); e=Eof(f)
    T=25.0
    nst=180000
    for it in range(nst):
        jj=int(rng.integers(P_))

        ii=oddidx[jj]
        D=np.zeros(N+1); D[ii]=-2.0*f[ii]
        Pn=P+np.cumsum(D[1:])
        e2=float(w@(Pn*Pn))
        if e2<=e or rng.random()<np.exp((e-e2)/T):
            f[ii]=-f[ii]; P=Pn; e=e2
        T*=0.99997
        if T<0.6: T=0.6
    g,e2=greedy(f)
    if e2<best[0]:
        best=(e2,g.copy()); np.save('/work/best_mult6.npy',g)
        print("best",e2,"round",rounds,"t",round(time.time()-t0,1),flush=True)
    if time.time()-t0>tlim: break
print("BEST",best[0],"rounds",rounds)
