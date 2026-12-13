def ev(A):
    n=len(A); S=set(); P=set()
    for i in range(n):
        ai=A[i]
        for j in range(i,n):
            S.add(ai+A[j]); P.add(ai*A[j])
    return len(S),len(P)
def gen(P,M):
    res=[]
    for mm in range(1,M+1):
        if any(mm%p==0 for p in P): continue
        stack=[mm]; seen=set()
        while stack:
            y=stack.pop()
            if y in seen: continue
            seen.add(y); res.append(y)
            for p in P:
                if y*p<=10**7: stack.append(y*p)
    return sorted(set(res))
out=[]
for P in [[2],[2,3],[2,5],[2,3,5],[3],[3,2],[2,7],[2,3,7]]:
  for M in list(range(1,60))+[61,63,65,71,81,91,101]:
    R=gen(P,M)
    if len(R)<100: continue
    A=R[:100]
    s,p=ev(A)
    out.append((s+p,str(P),M,s,p))
out.sort()
for o in out[:20]: print(o, 10100-o[0])
