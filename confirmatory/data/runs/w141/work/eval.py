import sys
N=650
def energy(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i-1]
            E+=t*t
    return E
def lb():
    tot=0
    for d in range(1,N+1):
        L=N//d
        tot+=(L+1)//2
    return tot
print("lower bound",lb())
import math
def liouville(n):
    # (-1)^Omega(n)
    cnt=0
    m=n
    p=2
    while p*p<=m:
        while m%p==0:
            m//=p; cnt+=1
        p+=1
    if m>1: cnt+=1
    return -1 if cnt%2 else 1
def tm(i):
    return -1 if bin(i).count('1')%2 else 1
cands={
 'alt': [(-1)**i for i in range(1,N+1)],
 'liouville':[liouville(i) for i in range(1,N+1)],
 'thuemorse0':[tm(i-1) for i in range(1,N+1)],
 'thuemorse1':[tm(i) for i in range(1,N+1)],
 'allplus':[1]*N,
}
import random
random.seed(1)
cands['random']=[random.choice([1,-1]) for _ in range(N)]
for k,v in cands.items():
    print(k, energy(v))
