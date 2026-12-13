import sys
from functools import lru_cache
base=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((p[0]-mx,p[1]-my) for p in c))
shapes=set()
cur=base
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
def tile(W,H):
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    n=len(cells)
    if n%7: return None
    pls=[]
    for s in shapes:
        mw=max(p[0] for p in s); mh=max(p[1] for p in s)
        for dx in range(W-mw):
            for dy in range(H-mh):
                pls.append(tuple(idx[(p[0]+dx,p[1]+dy)] for p in s))
    # exact cover by first-empty-cell DFS
    cover=[0]*n
    sol=[]
    def rec(used):
        # find first empty
        try: i=used.index(0)
        except ValueError: return True
        for p in pls:
            if i in p and all(used[c]==0 for c in p):
                for c in p: used[c]=1
                sol.append(p)
                if rec(used): return True
                sol.pop()
                for c in p: used[c]=0
        return False
    ok=rec(cover)
    return sol if ok else None
for (W,H) in [(7,4),(4,7),(7,7),(7,3),(7,2),(7,1),(14,1),(7,5),(7,6),(7,8),(7,12),(5,7),(3,7),(6,7),(7,9),(7,10),(2,7),(7,14),(21,2),(7,28),(1,7)]:
    if W*H%7: continue
    r=tile(W,H)
    print(W,H,'tileable' if r else 'no')
