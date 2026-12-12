def E(a):
    n=len(a); e=0
    for k in range(1,n):
        c=sum(a[i]*a[i+k] for i in range(n-k)); e+=c*c
    return e
def chi(p):
    s=[0]*p
    for i in range(1,p): s[(i*i)%p]=1
    for i in range(1,p):
        if s[i]==0: s[i]=-1
    return s
p=179; s=chi(p)
best=None
for zero in (1,-1):
  base=[zero]+s[1:]
  for r in range(p):
    rot=base[r:]+base[:r]
    for drop in range(p):
      a=rot[:drop]+rot[drop+1:]
      e=E(a)
      if best is None or e<best[0]: best=(e,r,drop,zero,a)
print("p=179 legendre best E over rotations/deletions:",best[0],"MF",2*179*179/(2*best[0]), "score",15842000000//best[0])
print(''.join('+' if x>0 else '-' for x in best[4]))
