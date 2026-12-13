import sys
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
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    placements=[]
    for sh in S:
        w=max(p[0] for p in sh)+1; h=max(p[1] for p in sh)+1
        for ox in range(W-w+1):
            for oy in range(H-h+1):
                placements.append(frozenset(idx[(ox+dx,oy+dy)] for dx,dy in sh))
    n=len(cells)
    bycell=[[] for _ in range(n)]
    for pi,pl in enumerate(placements):
        for c in pl: bycell[c].append(pi)
    cover=[-1]*n  # -1 uncovered
    sols=[]
    def rec(count):
        # find uncovered cell with fewest options
        best=-1;bestopts=None
        for c in range(n):
            if cover[c]==-1:
                opts=[pi for pi in bycell[c] if all(cover[k]==-1 for k in placements[pi])]
                if not opts: return
                if bestopts is None or len(opts)<len(bestopts):
                    best=c;bestopts=opts
                    if len(opts)==1: break
        if best==-1:
            sols.append(list(solsel))
            return
        for pi in bestopts:
            for k in placements[pi]: cover[k]=pi
            solsel.append(pi)
            rec(count+1)
            solsel.pop()
            for k in placements[pi]: cover[k]=-1
            if len(sols)>=limit: return
    solsel=[]
    rec(0)
    return sols

for H in range(1,25):
    for W in range(H,26):
        if (W*H)%7 or W*H>210: continue
        s=tile(W,H,1)
        if s: print("TILE",W,H,W*H//7)
