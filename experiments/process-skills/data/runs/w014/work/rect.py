import sys
from functools import lru_cache
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
def orientations():
    s=set(); cur=list(P)
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        s.add(norm(cur)); s.add(norm([(-x,y) for x,y in cur]))
    return sorted(s)
ORI=orientations()
def placements(W,H):
    out=[]
    for o in ORI:
        w=max(a for a,b in o)+1; h=max(b for a,b in o)+1
        for dx in range(W-w+1):
            for dy in range(H-h+1):
                out.append(tuple((a+dx)*H+(b+dy) for a,b in o))
    return out
def solve(W,H,limit=1):
    N=W*H
    full=(1<<N)-1
    pls=placements(W,H)
    bycell=[[] for _ in range(N)]
    for i,p in enumerate(pls):
        m=0
        for c in p: m|=1<<c
        for c in p: bycell[c].append(m)
    sols=[]
    def rec(cov,depth):
        if cov==full:
            sols.append(list(cur)); return len(sols)>=limit
        # first empty
        rem=(~cov)&full
        c=(rem & -rem).bit_length()-1
        for m in bycell[c]:
            if m & cov: continue
            cur.append(m)
            if rec(cov|m,depth+1): return True
            cur.pop()
        return False
    cur=[]
    rec(0,0)
    return sols
if __name__=='__main__':
    for (W,H) in [(4,7),(7,4),(5,7),(7,5),(3,7),(7,3),(7,7),(6,7),(7,6),(4,14),(8,7),(14,4)]:
        s=solve(W,H,limit=1)
        print(W,H,'TILED' if s else 'no')
