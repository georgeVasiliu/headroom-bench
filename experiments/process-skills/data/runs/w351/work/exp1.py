import numpy as np
n=650
def energy(x):
    x=np.asarray(x,dtype=np.int64); E=0
    for d in range(1,n+1):
        c=np.cumsum(x[d-1::d]); E+=int((c*c).sum())
    return E
# build C matrix check
g=np.zeros((n+1,n+1),dtype=np.int64)
for i in range(1,n+1):
    for j in range(i,n+1):
        from math import gcd
        gg=gcd(i,j); M=j; s=0
        for d in range(1,gg+1):
            if gg%d==0: s+= n//d+1-M//d
        g[i,j]=s
Cii=sum(g[i,i] for i in range(1,n+1))
print('Cii const',Cii)
def energy2(x):
    x=np.asarray(x,dtype=np.int64)
    s=Cii
    for i in range(1,n+1):
        for j in range(i+1,n+1):
            s+=2*g[i,j]*x[i-1]*x[j-1]
    return s
rng=np.random.default_rng(1)
for t in range(3):
    x=rng.choice([-1,1],n)
    print(energy(x),energy2(x))
# periodic patterns
best=(10**18,None)
for p in range(1,15):
    M=1<<p
    bits=((np.arange(M)[:,None]>>np.arange(p)[None,:])&1)*2-1
    X=bits[:,np.arange(n)%p].astype(np.int64)
    E=np.zeros(M,dtype=np.int64)
    for d in range(1,n+1):
        c=np.cumsum(X[:,d-1::d],axis=1)
        E+=(c*c).sum(axis=1)
    k=int(E.argmin())
    print('p',p,'bestE',int(E[k]),'pattern',X[k,:p])
    if E[k]<best[0]: best=(int(E[k]),X[k].copy())
print('BEST periodic',best[0])
np.save('best_per.npy',best[1])
