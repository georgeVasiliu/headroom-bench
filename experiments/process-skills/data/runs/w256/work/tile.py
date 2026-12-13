import sys
from functools import lru_cache
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
print("num orientations",len(shapes))
def tile(W,H):
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    pl=[]
    for s in shapes:
        for ox in range(W):
            for oy in range(H):
                cs=[(x+ox,y+oy) for x,y in s]
                if all(0<=x<W and 0<=y<H for x,y in cs):
                    pl.append(sum(1<<idx[c] for c in cs))
    full=(1<<(W*H))-1
    bycell=[[] for _ in range(W*H)]
    for p in pl:
        m=p
        while m:
            b=m&-m; i=b.bit_length()-1; bycell[i].append(p); m^=b
    seen=set()
    def rec(used):
        if used==full: return True
        if used in seen: return False
        # lowest uncovered cell
        i=0
        while used>>i & 1: i+=1
        for p in bycell[i]:
            if p & used==0:
                if rec(used|p): return True
        seen.add(used); return False
    return rec(0)
for (W,H) in [(7,4),(4,7),(7,7),(5,7),(7,5),(7,2),(2,7),(7,3),(3,7),(7,1),(1,7),(7,6),(6,7),(7,8),(8,7),(14,4),(28,2)]:
    if W*H%7: print(W,H,"area not divisible"); continue
    print(W,H,tile(W,H))
