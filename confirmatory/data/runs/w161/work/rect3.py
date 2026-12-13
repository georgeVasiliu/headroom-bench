import sys
from collections import defaultdict
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
shapes=set(); cur=P
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    for s in (cur,[(-x,y) for x,y in cur]):
        mx=min(c[0] for c in s); my=min(c[1] for c in s)
        shapes.add(tuple(sorted((x-mx,y-my) for x,y in s)))
def tile(w,h,limit=400000):
    N=w*h; full=(1<<N)-1
    pls=set()
    for sh in shapes:
        sw=max(c[0] for c in sh)+1; shh=max(c[1] for c in sh)+1
        if sw>w or shh>h: continue
        for dx in range(w-sw+1):
            for dy in range(h-shh+1):
                m=0
                for (x,y) in sh: m|=1<<((y+dy)*w+(x+dx))
                pls.add(m)
    bylow=defaultdict(list)
    for m in pls:
        low=(m&-m).bit_length()-1; bylow[low].append(m)
    nodes=[0]
    sys.setrecursionlimit(100000)
    def dfs(occ):
        nodes[0]+=1
        if nodes[0]>limit: raise TimeoutError
        if occ==full: return True
        inv=~occ&full; low=(inv&-inv).bit_length()-1
        for m in bylow.get(low,[]):
            if m&occ==0:
                if dfs(occ|m): return True
        return False
    try: ok=dfs(0)
    except TimeoutError: return 'T',nodes[0]
    return ('Y' if ok else '.'),nodes[0]
for (w,h) in [(14,21),(21,14),(7,42),(42,7),(14,28),(28,14),(21,21),(21,28),(28,28),(35,35),(47,42),(42,42),(7,49),(49,7)]:
    print(w,h,tile(w,h))
