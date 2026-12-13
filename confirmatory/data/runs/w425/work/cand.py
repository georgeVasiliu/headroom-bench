import numpy as np
from math import gcd
N=650
def energy(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i-1]; E+=t*t
    return E
def omega(n):
    c=0;p=2;k=n
    while p*p<=k:
        while k%p==0:k//=p;c+=1
        p+=1
    if k>1:c+=1
    return c
def v2(n):
    c=0
    while n%2==0: n//=2;c+=1
    return c
cands={}
n=np.arange(1,N+1)
cands['alt']=(-1.0)**(n+1)
cands['thue']=np.array([(-1)**(bin(i).count('1')) for i in n],float)
cands['liou']=np.array([(-1)**omega(i) for i in n],float)
cands['v2']=np.array([(-1)**v2(i) for i in n],float)
cands['alt*v2']=cands['alt']*cands['v2']
cands['alt*thue']=cands['alt']*cands['thue']
cands['alt*liou']=cands['alt']*cands['liou']
# period p patterns
for p in range(2,13):
    best=None
    rng=np.random.RandomState(0)
    for t in range(60):
        pat=rng.choice([1,-1],p)
        x=np.array([pat[(i-1)%p] for i in n])
        e=energy(x)
        if best is None or e<best[0]: best=(e,pat.copy())
    cands['per%d'%p]=np.array([best[1][(i-1)%p] for i in n])
for k,v in sorted(cands.items(),key=lambda kv:energy(kv[1])):
    print(k,energy(v))
    open('c_%s.txt'%k,'w').write(''.join('+' if a>0 else '-' for a in v)+'\n')
