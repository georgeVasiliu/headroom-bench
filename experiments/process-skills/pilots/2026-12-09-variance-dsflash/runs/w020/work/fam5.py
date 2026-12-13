def ev(A):
    n=len(A); S=set(); P=set()
    for i in range(n):
        ai=A[i]
        for j in range(i,n):
            S.add(ai+A[j]); P.add(ai*A[j])
    return len(S),len(P)
def smooth(P,lim):
    res=set([1]); stack=[1]
    while stack:
        y=stack.pop()
        for p in P:
            z=y*p
            if z<=lim and z not in res:
                res.add(z); stack.append(z)
    return sorted(res)
def coarse(P,M):
    return [m for m in range(1,M+1) if all(m%p for p in P)]
out=[]
for P in [[2,3,5,7],[2,3,5,7,11],[2,3,5,7,11,13],[2,3,5],[2,3]]:
  for M in [1,7,11,13,17,19,23,29,31,37,41,43,47]:
    C=coarse(P,M)
    lim=10**7
    cand=set()
    for c in C:
        for t in smooth(P,lim//c):
            cand.add(t*c)
    R=sorted(cand)
    if len(R)<100: 
        print(P,M,"only",len(R)); continue
    A=R[:100]
    s,p=ev(A)
    out.append((s+p,str(P),M,s,p,max(A),len(R)))
out.sort()
for o in out[:25]: print(o,10100-o[0])
