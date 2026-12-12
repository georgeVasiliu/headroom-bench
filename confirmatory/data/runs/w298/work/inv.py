import cmath, itertools
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
S=set(); cur=P
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    S.add(norm(cur)); S.add(norm([(-x,y) for x,y in cur]))
S=sorted(S)
found=[]
for p in range(1,17):
  for q in range(1,17):
    freqs=[]
    for u in range(p):
      for v in range(q):
        if u==0 and v==0: continue
        ok=True
        for s in S:
          F=sum(cmath.exp(-2j*cmath.pi*(u*a/p+v*b/q)) for a,b in s)
          if abs(F)>1e-9: ok=False;break
        if ok: freqs.append((u,v))
    if freqs:
      found.append((p,q,freqs))
for f in found[:20]: print(f)
print("count",len(found))
