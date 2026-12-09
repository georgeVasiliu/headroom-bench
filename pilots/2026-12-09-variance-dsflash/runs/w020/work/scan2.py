import itertools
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
res=[]
primes=[2,3,5,7,11,13,17,19,23,29,31,37]
for k in [2,3,4,5,6]:
  P=primes[:k]
  base=smooth(P,10**7)
  cc=[m for m in range(1,25) if all(m%p for p in P)]
  Cs=[[1]]+[[1,c] for c in cc[1:]]+[[1,c,c*c] for c in cc[1:]]+[[1,c,d] for c,d in itertools.combinations(cc[1:],2)]
  for C in Cs:
      cand=set()
      for c in C:
          for t in base:
              if t*c>10**6: break
              cand.add(t*c)
      R=sorted(cand)
      if len(R)<100: continue
      A=R[:100]
      s,p=ev(A)
      res.append((s+p,str(P),str(C),s,p,max(A)))
res.sort()
for r in res[:25]: print(r,10100-r[0])
