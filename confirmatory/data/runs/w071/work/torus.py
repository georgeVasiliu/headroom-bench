P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)

def torus_tile(W,H,limit=1):
    pl=set()
    for s in shapes:
        for dx in range(W):
            for dy in range(H):
                cells=frozenset(((x+dx)%W,(y+dy)%H) for x,y in s)
                if len(cells)==7: pl.add(cells)
    pl=[tuple(sorted(c)) for c in pl]
    idx={}
    for i,cells in enumerate(pl):
        for c in cells: idx.setdefault(c,[]).append(i)
    covered=set()
    def cid(c): return c[1]*W+c[0]
    cov=[False]*(W*H)
    sols=[]
    def rec(cnt):
        if len(sols)>=limit: return
        if cnt==0:
            sols.append(1); return
        bestopts=None
        for y in range(H):
            for x in range(W):
                if not cov[cid((x,y))]:
                    opts=[i for i in idx.get((x,y),[]) if all(not cov[cid(c)] for c in pl[i])]
                    if bestopts is None or len(opts)<len(bestopts):
                        bestopts=opts
                        if not opts: break
            else: continue
            break
        if not bestopts: return
        for i in bestopts:
            for c in pl[i]: cov[cid(c)]=True
            rec(cnt-7)
            for c in pl[i]: cov[cid(c)]=False
            if sols: return
    rec(W*H)
    return bool(sols),len(pl)

for W in range(1,15):
    for H in range(1,15):
        if (W*H)%7: continue
        ok,n=torus_tile(W,H)
        print(W,H,'TORUS-YES' if ok else 'no',n)
