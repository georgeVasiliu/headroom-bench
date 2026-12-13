from itertools import product
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
cur=list(P); shapes=set()
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
SHAPES=sorted(shapes)
N=47
for mod in (2,3,4,5,7,8,9,11,13):
  for a,b in product(range(mod),range(mod)):
    if a==0 and b==0: continue
    vecs=[]
    for s in SHAPES:
        cnt=[0]*mod
        for (x,y) in s: cnt[(a*x+b*y)%mod]+=1
        vecs.append(tuple(cnt))
    # invariant up to cyclic shift?
    def shifts(v):
        return [tuple(v[(i-k)%mod] for i in range(mod)) for k in range(mod)]
    base=vecs[0]
    ok=all(any(v==w for w in shifts(base)) for v in vecs)
    if ok:
        print("mod",mod,"a,b",a,b,"multiset",base)
