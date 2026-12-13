import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
def rots(c):
    out=set(); cur=list(c)
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        out.add(norm(cur)); out.add(norm([(-x,y) for x,y in cur]))
    return sorted(out)
S=rots(P)
def tile(W,H):
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    N=len(cells)
    if N%7: return None
    # placements
    pl=[]
    for s in S:
        mw=max(a for a,b in s); mh=max(b for a,b in s)
        for dx in range(W-mw):
            for dy in range(H-mh):
                cs=tuple(idx[(x+dx,y+dy)] for x,y in s)
                pl.append(cs)
    cover=[[] for _ in range(N)]
    for i,cs in enumerate(pl):
        for c in cs: cover[c].append(i)
    used=[False]*N
    sol=[]
    def rec():
        # pick first unused
        best=-1;bc=None
        for c in range(N):
            if not used[c]:
                if not cover[c]: return False
                if bc is None or len(cover[c])<bc:
                    bc=len(cover[c]); best=c
                    if bc==0: return False
        if best<0: return True
        for i in cover[best]:
            cs=pl[i]
            if any(used[c] for c in cs): continue
            for c in cs: used[c]=True
            sol.append(i)
            if rec(): return True
            sol.pop()
            for c in cs: used[c]=False
        return False
    if rec(): return [pl[i] for i in sol]
    return None
for W,H in [(7,4),(4,7),(7,2),(2,7),(7,7),(7,8),(7,5),(5,7),(7,6),(6,7),(7,9),(7,3),(3,7),(14,7),(7,10),(7,11),(7,12),(7,13),(7,14)]:
    r=tile(W,H)
    print(W,H,"area",W*H, "OK" if r else "no", len(r) if r else "")
    sys.stdout.flush()
