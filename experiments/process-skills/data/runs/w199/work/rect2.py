import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)
def tile(W,H,limit=200000):
    N=W*H
    full=(1<<N)-1
    # precompute placements as bitmask list per cell
    bycell=[[] for _ in range(N)]
    pls=[]
    for s in shapes:
        mw=max(a for a,b in s)+1; mh=max(b for a,b in s)+1
        for ox in range(W-mw+1):
            for oy in range(H-mh+1):
                m=0
                for (a,b) in s: m|=1<<((oy+b)*W+ox+a)
                pls.append(m)
                for i in range(N):
                    if m>>i&1: bycell[i].append(m)
    sol=[]
    def rec(occ,cnt):
        if occ==full: return True
        if cnt>limit: raise StopIteration
        # first free
        i=0
        while occ>>i&1: i+=1
        for m in bycell[i]:
            if m&occ==0:
                sol.append(m)
                if rec(occ|m,cnt+1): return True
                sol.pop()
        return False
    try:
        ok=rec(0,0)
    except StopIteration:
        return None
    return sol if ok else False
for W in range(1,15):
    for H in range(1,15):
        if W*H%7 or W*H>112: continue
        r=tile(W,H)
        print(W,H, 'YES' if r else ('TIMEOUT' if r is None else 'no'), flush=True)
