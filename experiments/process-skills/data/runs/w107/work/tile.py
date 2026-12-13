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
def placements(W,H):
    pl={}
    for s in shapes:
        w=max(c[0] for c in s)+1; h=max(c[1] for c in s)+1
        for ty in range(H-h+1):
            for tx in range(W-w+1):
                cells=tuple(sorted((ty+dy)*W+(tx+dx) for dx,dy in s))
                for c in cells: pl.setdefault(c,[]).append(cells)
    return pl
def tile(W,H,limit=1):
    if (W*H)%7: return None
    pl=placements(W,H)
    occ=[0]*(W*H)
    sols=[]
    def rec(n):
        if len(sols)>=limit: return
        # first empty cell
        try: c=occ.index(0)
        except ValueError:
            sols.append(list(cur)); return
        for cells in pl.get(c,()):
            if any(occ[x] for x in cells): continue
            for x in cells: occ[x]=1
            cur.append(cells)
            rec(n+1)
            cur.pop()
            for x in cells: occ[x]=0
            if len(sols)>=limit: return
    cur=[]
    rec(0)
    return sols
for W in range(3,15):
    for H in range(3,15):
        if W>H: continue
        if (W*H)%7: continue
        s=tile(W,H,1)
        print(W,H,'TILE' if s else 'no')
