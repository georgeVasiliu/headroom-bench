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
print("num orientations",len(S))
for s in S: print(s)
def tile(W,H,limit=1):
    pls=[]
    for s in S:
        w=max(c[0] for c in s)+1; h=max(c[1] for c in s)+1
        for dx in range(W-w+1):
            for dy in range(H-h+1):
                m=0
                for (x,y) in s: m|=1<<((y+dy)*W+x+dx)
                pls.append(m)
    full=(1<<(W*H))-1
    bycell=defaultdict(list)
    for m in pls:
        mm=m
        while mm:
            b=mm&-mm; j=b.bit_length()-1; bycell[j].append(m); mm^=b
    sys.setrecursionlimit(10000)
    sols=[]
    def dfs(cov):
        if cov==full:
            sols.append(1); return len(sols)>=limit
        free=(~cov)&full
        i=(free&-free).bit_length()-1
        for m in bycell[i]:
            if m&cov==0:
                if dfs(cov|m): return True
        return False
    return dfs(0)
for W in range(1,29):
    for H in range(W,29):
        if (W*H)%7: continue
        r=tile(W,H)
        print(W,H,r,flush=True)
