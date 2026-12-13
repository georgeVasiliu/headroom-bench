import sys
from functools import lru_cache
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
S=set(); cur=P
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    S.add(norm(cur)); S.add(norm([(-x,y) for x,y in cur]))
S=sorted(S)
def solve(W,H):
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    rows=[]
    for s in S:
        mw=max(x for x,y in s); mh=max(y for x,y in s)
        for dx in range(W-mw):
            for dy in range(H-mh):
                m=0
                ok=True
                for (x,y) in s:
                    c=(x+dx,y+dy)
                    if c not in idx: ok=False;break
                    m|=1<<idx[c]
                if ok: rows.append(m)
    full=(1<<len(cells))-1
    rows=list(set(rows))
    from functools import lru_cache
    def rec(occ):
        if occ==full: return []
        # first free cell
        i=0
        while occ>>i&1: i+=1
        for r in rows:
            if r>>i&1 and not (r&occ):
                res=rec(occ|r)
                if res is not None: return [r]+res
        return None
    return rec(0)
for (W,H) in [(4,7),(8,7),(12,7),(6,7),(5,7),(5,14),(7,7)]:
    r=solve(W,H)
    print(W,H,"YES" if r else "NO")
