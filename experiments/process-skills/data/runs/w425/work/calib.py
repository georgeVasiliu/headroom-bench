import numpy as np
N=650
def energy(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i-1]; E+=t*t
    return E
x=np.random.RandomState(1).choice([1,-1],N)
print('random',energy(x))
print('alt',energy(np.array([1 if i%2 else -1 for i in range(N)])))
tm=np.array([1 if bin(i).count('1')%2==0 else -1 for i in range(N)])
print('thue',energy(tm))
# liouville
def liou(n):
    c=0;k=n;p=2
    while p*p<=k:
        while k%p==0: k//=p; c+=1
        p+=1
    if k>1: c+=1
    return -1 if c%2 else 1
lam=np.array([liou(i) for i in range(1,N+1)])
print('liouville',energy(lam))
F=np.cumsum(lam); print('maxF',np.abs(F).max(), F[:20])
