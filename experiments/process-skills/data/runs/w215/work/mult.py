import numpy as np
N=650
# sieve
lam=np.zeros(N+1,dtype=np.int64)
spf=np.zeros(N+1,dtype=np.int64)
for i in range(2,N+1):
    if spf[i]==0:
        for j in range(i,N+1,i):
            if spf[j]==0: spf[j]=i
def Eof(f):
    P=0;E=0
    for m in range(1,N+1):
        P+=f[m]; E+=(N//m)*P*P
    return E
# Liouville
lam[1]=1
for n in range(2,N+1):
    p=spf[n]; lam[n]=-lam[n//p]
print("Liouville E",Eof(lam))
# Mobius-like: f(p)=-1 for all p, f(p^2)=+1 same as Liouville. Try f(p^k)=(-1)^k... same.
# Thue-Morse as completely mult? no.
# random completely multiplicative
rng=np.random.default_rng(0)
primes=[i for i in range(2,N+1) if spf[i]==i]
best=None
for t in range(2000):
    sgn={p:(1 if rng.random()<0.5 else -1) for p in primes}
    f=np.ones(N+1,dtype=np.int64)
    for n in range(2,N+1):
        p=spf[n]; f[n]=f[n//p]*sgn[p]
    e=Eof(f)
    if best is None or e<best[0]: best=(e,f.copy())
print("random mult best",best[0])
