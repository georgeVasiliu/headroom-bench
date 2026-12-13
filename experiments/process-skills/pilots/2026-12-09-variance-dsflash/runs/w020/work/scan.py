import itertools, sys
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
primes=[2,3,5,7,11,13,17,19,23,29,31]
res=[]
for k in [2,3,4,5]:
  P=primes[:k]
  base=smooth(P,10**7)
  # coarse candidates coprime to P, up to 30
  cc=[m for m in range(1,31) if all(m%p for p in P)]
  # try coarse sets: {1}, {1,c}, {1,c,c^2}, {1,c,c',...} 
  Cs=[[1]]
  for c in cc[1:]:
      Cs.append([1,c]); Cs.append([1,c,c*c])
  for c1,c2 in itertools.combinations(cc[1:],2):
      Cs.append([1,c1,c2])
  for c1,c2,c3 in itertools.combinations(cc[1:],3):
      Cs.append([1,c1,c2,c3])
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
for r in res[:15]: print(r,10100-r[0])
