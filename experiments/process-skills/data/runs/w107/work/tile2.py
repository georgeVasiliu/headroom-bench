def makeshapes(P):
    def norm(cells):
        mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
        return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
    shapes=set(); cur=list(P)
    for _ in range(4):
        cur=[(y,-x) for (x,y) in cur]
        shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
    return sorted(shapes)
def tile(P,W,H,limit=1):
    shapes=makeshapes(P); k=len(P)
    if (W*H)%k: return None
    pl={}
    for s in shapes:
        w=max(c[0] for c in s)+1; h=max(c[1] for c in s)+1
        for ty in range(H-h+1):
            for tx in range(W-w+1):
                cells=tuple(sorted((ty+dy)*W+(tx+dx) for dx,dy in s))
                for c in cells: pl.setdefault(c,[]).append(cells)
    occ=[0]*(W*H); sols=[]; cur=[]
    def rec():
        if len(sols)>=limit: return
        try: c=occ.index(0)
        except ValueError:
            sols.append(list(cur)); return
        for cells in pl.get(c,()):
            if any(occ[x] for x in cells): continue
            for x in cells: occ[x]=1
            cur.append(cells); rec(); cur.pop()
            for x in cells: occ[x]=0
            if len(sols)>=limit: return
    rec()
    return sols
# sanity: straight tromino tiles 3x3
print('sanity', bool(tile([(0,0),(1,0),(2,0)],3,3)))
# sanity2: L tromino tiles 2x3
print('sanity2', bool(tile([(0,0),(1,0),(0,1)],2,3)))
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
for W,H in [(3,7),(7,7),(4,7),(14,14),(7,4),(5,7),(6,7),(7,9),(2,7),(1,7),(7,3)]:
    print(W,H,bool(tile(P,W,H,1)))
