P=((0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1))
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((p[0]-mx,p[1]-my) for p in c))
S=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    S.add(norm(cur)); S.add(norm([(-x,y) for x,y in cur]))
S=sorted(S)
def tile(W,H,limit=1):
    n=W*H
    placements=[]
    for sh in S:
        for ox in range(W):
            for oy in range(H):
                placements.append(frozenset(((ox+dx)%W,(oy+dy)%H) for dx,dy in sh))
    placements=list(set(placements))
    pl=[sorted(((x%W)*H+(y%H) for x,y in p)) for p in placements]
    placements=[frozenset(t) for t in pl]
    bycell=[[] for _ in range(n)]
    for pi,p in enumerate(placements):
        for c in p: bycell[c].append(pi)
    cover=[-1]*n; sols=[]; sel=[]
    def rec():
        best=-1;bo=None
        for c in range(n):
            if cover[c]==-1:
                opts=[pi for pi in bycell[c] if all(cover[k]==-1 for k in placements[pi])]
                if not opts: return
                if bo is None or len(opts)<len(bo):
                    best=c;bo=opts
                    if len(opts)==1: break
        if best==-1:
            sols.append(list(sel)); return
        for pi in bo:
            for k in placements[pi]: cover[k]=pi
            sel.append(pi); rec(); sel.pop()
            for k in placements[pi]: cover[k]=-1
            if len(sols)>=limit: return
    rec()
    return sols,placements
import sys
for W in range(2,15):
    for H in range(W,15):
        if (W*H)%7: continue
        s,_=tile(W,H,1)
        print(W,H,"TILE" if s else "-", flush=True)
