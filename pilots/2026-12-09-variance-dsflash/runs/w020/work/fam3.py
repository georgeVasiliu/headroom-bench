from math import gcd
def ev(A):
    n=len(A); S=set(); P=set()
    for i in range(n):
        ai=A[i]
        for j in range(i,n):
            S.add(ai+A[j]); P.add(ai*A[j])
    return len(S),len(P)
def gen(P,m,M):
    # numbers n<=N of form prod p^a * m, m coprime to P and m<=M ; take 100 smallest
    res=[]
    for mm in range(1,M+1):
        if any(mm%p==0 for p in P): continue
        x=mm
        # multiply by P-smooth parts
        stack=[x]
        seen=set()
        while stack:
            y=stack.pop()
            if y in seen: continue
            seen.add(y)
            res.append(y)
            for p in P:
                if y*p<=10**7: stack.append(y*p)
    res=sorted(set(res))
    return res
best=None
for P in [[2],[2,3],[2,5],[2,3,5]]:
  for M in [1,3,5,7,9,11,13,15,17,19,21,23,25,27,29,31,33,35,37,39,41,45,49,55,63,81,101]:
    R=gen(P,M,M)
    if len(R)<100: continue
    A=R[:100]
    s,p=ev(A)
    if best is None or s+p<best[0]: best=(s+p,tuple(P),M,s,p)
    print(P,M,s,p,s+p,10100-s-p)
print("BEST",best)
