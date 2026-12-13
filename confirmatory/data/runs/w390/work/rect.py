import sys
from functools import lru_cache

PIECE=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
def orientations():
    s=set()
    cur=list(PIECE)
    for _ in range(4):
        cur=[(y,-x) for (x,y) in cur]
        s.add(norm(cur)); s.add(norm([(-x,y) for (x,y) in cur]))
    return sorted(s)

def placements(W,H):
    shapes=orientations()
    pls=[]
    for sh in shapes:
        mx=max(c[0] for c in sh); my=max(c[1] for c in sh)
        for dx in range(W-mx):
            for dy in range(H-my):
                cells=tuple(sorted((c[0]+dx,c[1]+dy) for c in sh))
                pls.append(cells)
    return sorted(set(pls))

def solve(W,H,limit=1):
    pls=placements(W,H)
    n=W*H
    idx={}
    for i in range(n): idx[(i%W,i//W)]=i
    pm=[]
    for cells in pls:
        m=0
        for c in cells: m|=1<<idx[c]
        pm.append(m)
    full=(1<<n)-1
    sols=[]
    def rec(covered, chosen):
        if len(sols)>=limit: return
        if covered==full:
            sols.append(list(chosen)); return
        # find first uncovered cell
        u=(~covered)&full
        # lowest bit
        low=u & (-u)
        cands=[m for m in pm if m&low and (m&covered)==0]
        for m in cands:
            chosen.append(m)
            rec(covered|m, chosen)
            chosen.pop()
            if len(sols)>=limit: return
    rec(0,[])
    return sols,pm

for (W,H) in [(7,1),(7,2),(7,3),(7,4),(7,5),(7,6),(7,7),(14,1),(14,2),(14,3),(14,4),(4,7),(2,7),(3,7)]:
    s,_=solve(W,H,1)
    print(W,H,"tileable" if s else "no")
