P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
S=set(); cur=P
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    S.add(norm(cur)); S.add(norm([(-x,y) for x,y in cur]))
S=sorted(S)
def torus(W,H):
    n=W*H
    rows=set()
    for s in S:
        for dx in range(W):
            for dy in range(H):
                m=frozenset(((x+dx)%W,(y+dy)%H) for x,y in s)
                if len(m)==7: rows.add(tuple(sorted(m)))
    rows=[sorted(y*W+x for (x,y) in r) for r in rows]
    cellrows=[[] for _ in range(n)]
    for i,r in enumerate(rows):
        for c in r: cellrows[c].append(i)
    def rec(unc, chosen):
        if not unc: return list(chosen)
        c=min(unc, key=lambda cc: sum(1 for i in cellrows[cc] if all(p in unc for p in rows[i])))
        opts=[i for i in cellrows[c] if all(p in unc for p in rows[i])]
        if not opts: return None
        for i in opts:
            r=rec(unc-set(rows[i]), chosen+[i])
            if r is not None: return r
        return None
    r=rec(frozenset(range(n)),[])
    if r is None: return None
    return [[(c%W,c//W) for c in rows[i]] for i in r]
import json,sys
W,H=7,14
sol=torus(W,H)
print("torus sol pieces",len(sol))
# unroll: period W in x, H in y
B=47
best=None
for sx in range(W):
  for sy in range(H):
    pieces=[]
    for px in range(-2, B//W+3):
      for py in range(-2, B//H+3):
        for pc in sol:
          cells=[(x+sx+px*W, y+sy+py*H) for (x,y) in pc]
          if all(0<=x<B and 0<=y<B for x,y in cells):
            pieces.append(cells)
    # dedupe
    seen=set(); u=[]
    for pc in pieces:
      k=tuple(sorted(pc))
      if k in seen: continue
      seen.add(k); u.append(pc)
    cov=set()
    ok=True
    for pc in u:
      for c in pc:
        if c in cov: ok=False
        cov.add(c)
    if not ok: continue
    if best is None or len(u)>len(best): best=u
print("best fully-inside pieces:",len(best))
with open('per_sol.txt','w') as f:
    for pc in best:
        f.write(' '.join('%d %d'%(x,y) for x,y in pc)+'\n')
print("holes:",47*47-len(best)*7)
