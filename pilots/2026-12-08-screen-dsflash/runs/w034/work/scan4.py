import numpy as np, json, itertools
def sc(A):
    A=np.asarray(A,dtype=np.int64)
    return int(np.unique(A[:,None]+A[None,:]).size), int(np.unique(A[:,None]*A[None,:]).size)
res=[]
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
    return A
for primes in [(2,),(2,3),(2,5),(3,),(2,3,5),(2,3,7),(2,5,3)]:
    cap=4000
    for L in range(2,120):
        A=sorted(set(build(L,primes,cap)))
        if len(A)<100: continue
        A=A[:100]
        s,p=sc(A)
        res.append((s+p,s,p,primes,L,A[-1]))
res.sort(key=lambda r:r[0])
seen=set(); out=[]
for r in res:
    out.append(r)
print(len(res))
for r in out[:15]: print(r)
json.dump([list(map(str,r[:5]))+[r[5]] for r in out[:20]],open('c4.json','w'))
