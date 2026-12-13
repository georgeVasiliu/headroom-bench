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

def tile(w,h,limit=2000000):
    N=w*h
    full=(1<<N)-1
    pls=set()
    for sh in shapes:
        sw=max(c[0] for c in sh)+1; shh=max(c[1] for c in sh)+1
        if sw>w or shh>h: continue
        for dx in range(w-sw+1):
            for dy in range(h-shh+1):
                m=0
                for (x,y) in sh:
                    m|=1<<((y+dy)*w+(x+dx))
                pls.add(m)
    bylow=defaultdict(list)
    for m in pls:
        low=(m & -m).bit_length()-1
        bylow[low].append(m)
    sol=[]; nodes=[0]
    sys.setrecursionlimit(100000)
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
        return 'T',nodes[0],None
    return ('Y' if ok else '.'),nodes[0],sol

for (w,h) in [(7,14),(14,7),(5,14),(14,5),(7,21),(21,7),(14,14),(5,42),(42,5),(7,28),(10,7),(7,35)]:
    r,n,s=tile(w,h)
    print(w,h,r,n)
