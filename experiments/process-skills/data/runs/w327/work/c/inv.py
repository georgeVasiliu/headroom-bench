import cmath, itertools
base=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def orients():
    res=set()
    cur=list(base)
    for r in range(4):
        cur=[(y,-x) for (x,y) in cur]
        for v in (cur,[(-x,y) for (x,y) in cur]):
            mx=min(c[0] for c in v);my=min(c[1] for c in v)
            res.add(tuple(sorted((x-mx,y-my) for x,y in v)))
    return sorted(res)
O=orients()
print(len(O),"orientations")
found=[]
for p in range(2,25):
  for q in range(2,25):
    for a in range(p):
      for b in range(q):
        if a==0 and b==0: continue
        ok=True
        for o in O:
            s=sum(cmath.exp(2j*cmath.pi*(a*x/p+b*y/q)) for x,y in o)
            if abs(s)>1e-9: ok=False;break
        if ok: found.append((p,q,a,b))
print("character invariants:",found[:50], len(found))
