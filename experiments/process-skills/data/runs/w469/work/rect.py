import sys
P=((0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1))
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
shapes=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
print(len(shapes))
for s in shapes: print(s)
def tile(W,H,limit=1):
    N=W*H
    if N%7: return None
    idx={(x,y):y*W+x for x in range(W) for y in range(H)}
    pls=[]
    for s in shapes:
        w=max(a for a,b in s)+1; h=max(b for a,b in s)+1
        for dx in range(W-w+1):
            for dy in range(H-h+1):
                cells=[idx[(x+dx,y+dy)] for x,y in s]
                pls.append(cells)
    byc=[[] for _ in range(N)]
    for i,p in enumerate(pls):
        for c in p: byc[c].append(i)
    covered=[False]*N
    res=[]
    def rec(rem):
        if rem==0: return True
        best=None;bl=None
        for c in range(N):
            if not covered[c]:
                lst=[i for i in byc[c] if not any(covered[x] for x in pls[i])]
                if not lst: return False
                if bl is None or len(lst)<bl:
                    bl=len(lst);best=lst
                    if bl==1: break
        for i in best:
            for c in pls[i]: covered[c]=True
            res.append(i)
            if rec(rem-7): return True
            res.pop()
            for c in pls[i]: covered[c]=False
        return False
    if rec(N):
        return [pls[i] for i in res]
    return None
import itertools
for W,H in [(7,4),(4,7),(7,7),(5,7),(7,5),(7,8),(8,7),(7,14),(14,7),(5,14),(7,6),(6,7),(7,2),(2,7),(7,3),(3,7),(7,1)]:
    if W*H%7: continue
    r=tile(W,H)
    print(W,H,'OK' if r else 'FAIL')
