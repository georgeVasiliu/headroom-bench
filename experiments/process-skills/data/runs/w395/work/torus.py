import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)

def torus(W,H):
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    N=len(cells)
    placements=[]
    for s in shapes:
        for oy in range(H):
            for ox in range(W):
                pl=frozenset(idx[((ox+dx)%W,(oy+dy)%H)] for dx,dy in s)
                if len(pl)==7: placements.append(tuple(pl))
    bycell=[[] for _ in range(N)]
    for pi,pl in enumerate(placements):
        for c in pl: bycell[c].append(pi)
    used=[False]*N; sol=[]
    def rec():
        c=-1
        for i in range(N):
            if not used[i]: c=i;break
        if c<0: return True
        for pi in bycell[c]:
            pl=placements[pi]
            if any(used[x] for x in pl): continue
            for x in pl: used[x]=True
            sol.append(pl)
            if rec(): return True
            sol.pop()
            for x in pl: used[x]=False
        return False
    return sol if rec() else None

for H in range(1,15):
    for W in range(H,15):
        if (W*H)%7: continue
        s=torus(W,H)
        print(W,H,'OK' if s else 'no', flush=True)
