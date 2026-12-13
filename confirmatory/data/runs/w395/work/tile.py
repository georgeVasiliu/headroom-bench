import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
shapes=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)

def tile(W,H,limit=1):
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    N=len(cells)
    placements=[]
    for s in shapes:
        sw=max(c[0] for c in s); sh=max(c[1] for c in s)
        for oy in range(H-sh):
            for ox in range(W-sw):
                pl=tuple(idx[(ox+dx,oy+dy)] for dx,dy in s)
                placements.append(pl)
    # adjacency: for each cell, placements covering it
    bycell=[[] for _ in range(N)]
    for pi,pl in enumerate(placements):
        for c in pl: bycell[c].append(pi)
    used=[False]*N
    sols=[]
    order=sorted(range(N))
    def rec():
        # find first uncovered cell
        c=-1
        for i in range(N):
            if not used[i]: c=i;break
        if c<0:
            return True
        for pi in bycell[c]:
            pl=placements[pi]
            if any(used[x] for x in pl): continue
            for x in pl: used[x]=True
            sols.append(pl)
            if rec(): return True
            sols.pop()
            for x in pl: used[x]=False
        return False
    if rec():
        return sols
    return None

for H in range(1,10):
    for W in range(H,20):
        if (W*H)%7: continue
        s=tile(W,H)
        if s is not None:
            print("tileable",W,H,len(s))
