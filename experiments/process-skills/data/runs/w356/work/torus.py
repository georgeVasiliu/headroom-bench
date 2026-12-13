import sys
from collections import defaultdict
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def orient(P):
    shapes=set(); cur=list(P)
    for _ in range(4):
        cur=[(y,-x) for (x,y) in cur]
        for s in (cur,[(-x,y) for x,y in cur]):
            mx=min(c[0] for c in s); my=min(c[1] for c in s)
            shapes.add(tuple(sorted((x-mx,y-my) for x,y in s)))
    return sorted(shapes)
S=orient(P)
def tile(W,H,verbose=False):
    pls=set()
    for s in S:
        for dx in range(W):
            for dy in range(H):
                m=0
                for (x,y) in s:
                    m|=1<<(((y+dy)%H)*W+(x+dx)%W)
                pls.add(m)
    pls=list(pls)
    full=(1<<(W*H))-1
    bycell=defaultdict(list)
    for m in pls:
        mm=m
        while mm:
            b=mm&-mm; j=b.bit_length()-1; bycell[j].append(m); mm^=b
    sys.setrecursionlimit(100000)
    def dfs(cov):
        if cov==full: return True
        free=(~cov)&full
        i=(free&-free).bit_length()-1
        for m in bycell[i]:
            if m&cov==0:
                if dfs(cov|m): return True
        return False
    return dfs(0)
for W in range(1,15):
    for H in range(W,15):
        if (W*H)%7: continue
        print(W,H,tile(W,H),flush=True)
