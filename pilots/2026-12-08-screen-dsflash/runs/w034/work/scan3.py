import numpy as np, json
def sc(A):
    A=np.asarray(A,dtype=np.int64)
    return int(np.unique(A[:,None]+A[None,:]).size), int(np.unique(A[:,None]*A[None,:]).size)
def core23(n):
    while n%2==0: n//=2
    while n%3==0: n//=3
    return n
# precompute core for range
NM=200000
core=np.zeros(NM+1,dtype=np.int64)
for L in range(2,300):
    # find M with count 100
    lo,hi=1,NM
    def cnt(M):
        c=0
        for n in range(1,M+1):
            m=n
            while m%2==0: m//=2
            while m%3==0: m//=3
            if m<=L: c+=1
        return c
    break
res=[]
def build(L,cap=200000):
    A=[]
    # generate n = 2^a 3^b m, m<=L, m coprime to 6
    for m in range(1,L+1):
        if m%2==0 or m%3==0: continue
        p=m
        while p<=cap:
            q=p
            while q<=cap:
                A.append(q); q*=3
            p*=2
    return A
for L in range(2,200):
    A=build(L,30000)
    if not A: continue
    A=sorted(set(A))
    if len(A)<100: continue
    A=A[:100]
    s,p=sc(A)
    res.append((s+p,s,p,L,A[-1]))
res.sort()
for r in res[:12]: print(r)
