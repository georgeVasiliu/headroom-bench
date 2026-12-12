import sys
from functools import lru_cache
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
def solve(W,H,count_only=True):
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    full=(1<<(W*H))-1
    placements=[]
    for s in shapes:
        sw=max(p[0] for p in s)+1; sh=max(p[1] for p in s)+1
        for ox in range(W-sw+1):
            for oy in range(H-sh+1):
                m=0
                for (dx,dy) in s:
                    m|=1<<idx[(ox+dx,oy+dy)]
                placements.append(m)
    placements=list(set(placements))
    by_cell=[[] for _ in cells]
    for m in placements:
        for i in range(W*H):
            if m>>i&1: by_cell[i].append(m)
    for l in by_cell: l.sort()
    cnt=0
    def rec(used):
        nonlocal cnt
        if used==full:
            return True
        # first empty cell
        i=0
        while used>>i&1: i+=1
        for m in by_cell[i]:
            if (m & used)==0:
                if rec(used|m): return True
        return False
    return rec(0)
for W in range(2,17):
    for H in range(2,17):
        if W*H%7: continue
        if W>H: continue
        ok=solve(W,H)
        print(W,H,ok,flush=True)
