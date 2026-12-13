import sys
from functools import lru_cache
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def orient():
    cur=list(P); out=set()
    for _ in range(4):
        for mir in (0,1):
            q=[((-x if mir else x),y) for (x,y) in cur]
            mx=min(a for a,b in q); my=min(b for a,b in q)
            out.add(tuple(sorted((a-mx,b-my) for a,b in q)))
        cur=[(y,-x) for (x,y) in cur]
    return sorted(out)
OR=orient()
def solve(W,H):
    cells=W*H
    idx=lambda x,y: y*W+x
    pls=[]
    for s in OR:
        wmax=max(a for a,b in s); hmax=max(b for a,b in s)
        for dy in range(H-hmax+1):
            for dx in range(W-wmax+1):
                m=0
                for a,b in s: m|=1<<idx(a+dx,b+dy)
                pls.append(m)
    full=(1<<cells)-1
    # index placements by cell
    bycell=[[] for _ in range(cells)]
    for i,m in enumerate(pls):
        mm=m
        while mm:
            b=(mm&-mm).bit_length()-1; mm&=mm-1
            bycell[b].append(i)
    cnt=[0]
    sol=[]
    def rec(used):
        if used==full: return True
        cnt[0]+=1
        if cnt[0]>3000000: return None
        # MRV
        best=None;bo=None
        rem=full&~used
        mm=rem
        while mm:
            b=(mm&-mm).bit_length()-1; mm&=mm-1
            opts=[i for i in bycell[b] if pls[i]&used==0]
            if best is None or len(opts)<len(best):
                best=opts;bo=b
                if len(opts)==0: break
        if not best: return False
        for i in best:
            sol.append(i)
            r=rec(used|pls[i])
            if r: return True
            if r is None: return None
            sol.pop()
        return False
    r=rec(0)
    return r,cnt[0]
for (W,H) in [(7,7),(7,4),(14,7),(7,14),(21,7),(14,14),(7,8),(8,7),(9,7),(7,9),(4,7),(11,7),(21,21)]:
    if W*H>120: 
        print(W,H,"skip"); continue
    r,c=solve(W,H)
    print(W,H,"area",W*H,"tileable" if r else "NO", "nodes",c)
