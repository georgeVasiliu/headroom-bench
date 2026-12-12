import sys
from collections import defaultdict
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
shapes=set()
cur=P
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    for s in (cur,[(-x,y) for x,y in cur]):
        mx=min(c[0] for c in s); my=min(c[1] for c in s)
        shapes.add(tuple(sorted((x-mx,y-my) for x,y in s)))

def tile_torus(w,h,limit=200000):
    N=w*h
    full=(1<<N)-1
    pls=set()
    for sh in shapes:
        sw=max(c[0] for c in sh)+1; shh=max(c[1] for c in sh)+1
        if sw>w or shh>h: continue
        for dx in range(w):
            for dy in range(h):
                m=0
                for (x,y) in sh:
                    m|=1<<(((y+dy)%h)*w+((x+dx)%w))
                pls.add(m)
    bylow=defaultdict(list)
    for m in pls:
        low=(m & -m).bit_length()-1
        bylow[low].append(m)
    sol=[]
    nodes=[0]
    sys.setrecursionlimit(10000)
    def dfs(occ):
        nodes[0]+=1
        if nodes[0]>limit: raise TimeoutError
        if occ==full: return True
        inv=~occ & full
        low=(inv & -inv).bit_length()-1
        for m in bylow.get(low,[]):
            if m & occ==0:
                sol.append(m)
                if dfs(occ|m): return True
                sol.pop()
        return False
    try:
        ok=dfs(0)
    except TimeoutError:
        return 'T',nodes[0]
    return ('Y' if ok else '.'),nodes[0]

for h in range(1,15):
    res=[]
    for w in range(7,40):
        if (w*h)%7: res.append('-'); continue
        r,n=tile_torus(w,h)
        res.append(r)
    print(h,''.join(res))
