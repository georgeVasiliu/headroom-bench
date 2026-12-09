import itertools, time
LIM=10**9
PR=[2,3,5,7,11,13,17,19,23,29,31]
def smooths(primes, cap):
    vals=[1]
    for p in primes:
        nv=[]
        for v in vals:
            x=v
            while x<=cap:
                nv.append(x); x*=p
        vals=nv
    return sorted(set(vals))
def score(A):
    n=len(A); s=set(); p=set()
    for i in range(n):
        ai=A[i]
        for j in range(i,n):
            s.add(ai+A[j]); p.add(ai*A[j])
    return len(s),len(p)
best=[]
t=time.time()
for k in [3,4,5,6]:
    for ps in itertools.combinations(PR[:7],k):
        if ps[0]!=2: continue
        S=smooths(ps, 3000)
        if len(S)<100: continue
        A=S[:100]
        s,p=score(A)
        best.append((s+p,s,p,ps,max(A)))
best.sort()
for b in best[:20]: print(b)
print("time",time.time()-t)
