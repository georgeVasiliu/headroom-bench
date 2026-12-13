import sys
from itertools import product
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)
print(len(shapes))
R,C=4,7
pls=[]
for s in shapes:
    w=max(c[0] for c in s); h=max(c[1] for c in s)
    for r in range(R-h):
        for c in range(C-w):
            pls.append(frozenset((r+y,c+x) for (x,y) in s))
print("placements",len(pls))
# exact cover
cells=[(r,c) for r in range(R) for c in range(C)]
byfirst={}
for p in pls:
    m=min(p); byfirst.setdefault(m,[]).append(p)
board=set()
def dfs():
    free=[c for c in cells if c not in board]
    if not free: return []
    f=free[0]
    for p in byfirst.get(f,[]):
        if board & p: continue
        board.update(p)
        r=dfs()
        if r is not None: return [p]+r
        board.difference_update(p)
    return None
print(dfs())
