import json,sys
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
    return [frozenset((c%W,c//W) for c in rows[i]) for i in r]
W,H=7,14
sol=torus(W,H)
print("pieces",len(sol))
genuine=[]
for pc in sol:
    found=None
    for s in S:
        for tx in range(-4,W+1):
            for ty in range(-4,H+1):
                if frozenset(((x+tx)%W,(y+ty)%H) for x,y in s)==pc:
                    found=[(x+tx,y+ty) for x,y in s]; break
            if found: break
        if found: break
    assert found is not None
    genuine.append(found)
json.dump(genuine,open('gen7x14.json','w'))
B=47
best=None
for sx in range(W):
  for sy in range(H):
    pieces=set()
    for px in range(-2,B//W+3):
      for py in range(-2,B//H+3):
        for pc in genuine:
          cells=[(x+sx+px*W, y+sy+py*H) for (x,y) in pc]
          if all(0<=x<B and 0<=y<B for x,y in cells):
            pieces.add(tuple(sorted(cells)))
    cov=set(); ok=True
    for pc in pieces:
      for c in pc:
        if c in cov: ok=False
        cov.add(c)
    if not ok: continue
    if best is None or len(pieces)>len(best): best=pieces
print("best fully-inside genuine pieces:",len(best))
with open('per_sol.txt','w') as f:
    for pc in sorted(best):
        f.write(' '.join('%d %d'%(x,y) for x,y in pc)+'\n')
print("holes:",B*B-len(best)*7)
