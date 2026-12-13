P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted(((c[0]-mx)%100,(c[1]-my)%100) for c in cells))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)
import sys
K=int(sys.argv[1])
pls=[]
for s in shapes:
    w=max(c[0] for c in s); h=max(c[1] for c in s)
    for r in range(K):
        for c in range(K):
            pls.append(frozenset((((r+y)%K),((c+x)%K)) for (x,y) in s))
print("K",K,"placements",len(pls))
cells=[(r,c) for r in range(K) for c in range(K)]
byfirst={}
for p in pls: byfirst.setdefault(min(p),[]).append(p)
board=set()
sol=[]
def dfs():
    free=[c for c in cells if c not in board]
    if not free: return True
    f=free[0]
    for p in byfirst.get(f,[]):
        if board & p: continue
        board.update(p); sol.append(p)
        if dfs(): return True
        sol.pop(); board.difference_update(p)
    return False
import time
t=time.time()
r=dfs()
print("found",r,time.time()-t)
