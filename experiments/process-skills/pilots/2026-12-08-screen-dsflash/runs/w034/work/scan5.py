import numpy as np, json, itertools
def sc(A):
    A=np.asarray(A,dtype=np.int64)
    return int(np.unique(A[:,None]+A[None,:]).size), int(np.unique(A[:,None]*A[None,:]).size)
def build(L,primes,cap):
    A=[]
    for m in range(1,min(L,cap)+1):
        if any(m%q==0 for q in primes): continue
        stack=[m]
        while stack:
            v=stack.pop()
            A.append(v)
            for q in primes:
                if v*q<=cap: stack.append(v*q)
    return sorted(set(A))
res=[]
sets=[(2,3,5,7),(2,3,5,7,11),(2,3,5,11),(2,5,7),(2,3,7,5,11,13),(2,3,5,7),(2,3,5,7,11,13)]
for primes in sets:
    cap=6000
    for L in range(2,90):
        A=build(L,primes,cap)
        if len(A)<100: continue
        A=A[:100]
        s,p=sc(A)
        res.append((s+p,s,p,primes,L,A[-1]))
res.sort(key=lambda r:r[0])
print(len(res))
for r in res[:15]: print(r)
