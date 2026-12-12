import random, sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=P
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
def torus_tiling(W,H):
    n=W*H
    pls=set()
    for s in shapes:
        for dx in range(W):
            for dy in range(H):
                cells=frozenset(((x+dx)%W,(y+dy)%H) for x,y in s)
                if len(cells)==7: pls.add(cells)
    pls=sorted(pls)
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    masks=[sum(1<<idx[c] for c in p) for p in pls]
    bycell=[[] for _ in range(n)]
    for k,m in enumerate(masks):
        for i in range(n):
            if m>>i&1: bycell[i].append(m)
    full=(1<<n)-1
    sol=[]
    def rec(cov):
        if cov==full: return True
        i=0
        while cov>>i&1: i+=1
        for m in bycell[i]:
            if m&cov==0:
                sol.append(m)
                if rec(cov|m): return True
                sol.pop()
        return False
    assert rec(0)
    out=[]
    for m in sol:
        out.append([cells[i] for i in range(n) if m>>i&1])
    return out
fund=torus_tiling(7,14)
print("fund pieces",len(fund))
N=47
best=None
for ox in range(7):
  for oy in range(14):
    pieces=[]
    for pc in fund:
        for a in range(-2,9):
            for b in range(-2,5):
                px=ox+7*a; py=oy+14*b
                cs=[(x+px,y+py) for x,y in pc]
                if all(0<=x<N and 0<=y<N for x,y in cs) and norm(cs) in shapes:
                    pieces.append(cs)
    # dedupe
    pieces=[tuple(sorted(c)) for c in pieces]
    pieces=list(dict.fromkeys(pieces))
    if best is None or len(pieces)>len(best): best=pieces; bestoff=(ox,oy)
print("best offset",bestoff,"pieces",len(best),"covered",7*len(best))
import json
json.dump([[list(c) for c in p] for p in best],open("/work/pattern.json","w"))
