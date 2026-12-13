import numpy as np, time, sys
N=650
spf=np.zeros(N+1,dtype=np.int64)
for i in range(2,N+1):
    if spf[i]==0:
        for j in range(i,N+1,i):
            if spf[j]==0: spf[j]=i
primes=[i for i in range(2,N+1) if spf[i]==i]
idx={}
for p in primes:
    lst=[]
    for n in range(p,N+1,p):
        m=n;c=0
        while m%p==0: m//=p;c+=1
        if c%2==1: lst.append(n)
    idx[p]=np.array(lst)
w=(N//np.arange(1,N+1)).astype(np.float64)
def build(sgn):
    f=np.ones(N+1,dtype=np.int64)
    for n in range(2,N+1):
        p=spf[n]; f[n]=f[n//p]*sgn[p]
    return f
def Eof(f):
    P=np.cumsum(f[1:]).astype(np.float64)
    return float(w@(P*P))
def eP(f):
    return np.cumsum(f[1:]).astype(np.float64)
tlim=float(sys.argv[1]); seed=int(sys.argv[2]) if len(sys.argv)>2 else 0
rng=np.random.default_rng(seed)
best=None
# start from best_mult2
f0=np.load('/work/best_mult2.npy')
best=(Eof(f0),f0.copy())
t0=time.time()
rnd=0
while time.time()-t0<tlim:
    rnd+=1
    if rnd==1:
        f=f0.copy()
    else:
        sgn={p:int(rng.choice([-1,1])) for p in primes}
        f=build(sgn)
    P=eP(f); e=Eof(f)
    T=300.0
    nsteps=60000
    for it in range(nsteps):
        p=primes[rng.integers(len(primes))]
        ii=idx[p]
        D=np.zeros(N+1); D[ii]=-2.0*f[ii]
        cP=np.cumsum(D[1:])
        Pn=P+cP
        e2=float(w@(Pn*Pn))
        if e2<=e or rng.random()<np.exp((e-e2)/T):
            f[ii]=-f[ii]; P=Pn; e=e2
            if e<best[0]:
                best=(e,f.copy()); np.save('/work/best_mult3.npy',f)
                print("best",e,"round",rnd,"it",it,"t",round(time.time()-t0,1),flush=True)
        T*=0.99985
        if T<1.5: T=1.5
print("BEST",best[0],"rounds",rnd)
