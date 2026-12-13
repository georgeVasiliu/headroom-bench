import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
shapes=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
print(len(shapes))
for s in shapes: print(s)

def placements(W,H):
    res=[]
    for s in shapes:
        for dx in range(W):
            for dy in range(H):
                cells=[(x+dx,y+dy) for x,y in s]
                if all(0<=x<W and 0<=y<H for x,y in cells):
                    res.append(cells)
    return res

def tile(W,H,limit=2):
    # exact cover all cells; return list of solutions (up to limit)
    pl=placements(W,H)
    idx={}
    for i,cells in enumerate(pl):
        for c in cells: idx.setdefault(c,[]).append(i)
    covered=[False]*(W*H)
    def cid(c): return c[1]*W+c[0]
    sols=[]
    def rec(cnt):
        if len(sols)>=limit: return
        if cnt==0:
            sols.append([]); return
        # find uncovered cell with fewest options
        best=None;bestopts=None
        for y in range(H):
            for x in range(W):
                if not covered[cid((x,y))]:
                    opts=[i for i in idx.get((x,y),[]) if all(not covered[cid(c)] for c in pl[i])]
                    if bestopts is None or len(opts)<len(bestopts):
                        best=(x,y);bestopts=opts
                        if not opts: break
            else: continue
            break
        if not bestopts: return
        for i in bestopts:
            cells=pl[i]
            for c in cells: covered[cid(c)]=True
            rec(cnt-len(cells))
            for c in cells: covered[cid(c)]=False
            if len(sols)>=limit: return
    rec(W*H)
    return sols,pl

for (W,H) in [(7,7),(5,7),(4,7),(3,7),(2,7),(7,4),(7,5),(7,3),(6,7),(7,6),(7,8),(8,7),(7,9),(9,7),(7,14),(14,7),(10,7),(7,10),(11,7),(7,11),(13,7),(7,13),(7,2),(7,1),(1,7)]:
    sols,pl=tile(W,H,1)
    print(W,H,'tileable' if sols else 'NO', len(pl))
