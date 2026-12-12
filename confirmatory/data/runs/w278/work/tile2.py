import sys,time
sys.setrecursionlimit(100000)
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
def solve(W,H,limit=1,tlim=20):
    t0=time.time()
    grid=[0]*(W*H)
    sols=[]
    nodes=0
    def rec(placed):
        nonlocal nodes
        nodes+=1
        if time.time()-t0>tlim: raise TimeoutError
        if len(sols)>=limit: return
        i=0
        while i<W*H and grid[i]: i+=1
        if i==W*H:
            sols.append(list(placed)); return
        x0,y0=i%W,i//W
        for s in shapes:
            for (ox,oy) in s:
                cells=[(x-ox+x0,y-oy+y0) for (x,y) in s]
                ok=True
                for (x,y) in cells:
                    if x<0 or y<0 or x>=W or y>=H or grid[y*W+x]: ok=False;break
                if ok:
                    for (x,y) in cells: grid[y*W+x]=1
                    placed.append(cells)
                    rec(placed)
                    placed.pop()
                    for (x,y) in cells: grid[y*W+x]=0
                    if len(sols)>=limit: return
    try:
        rec([])
    except TimeoutError:
        return None,nodes
    return sols,nodes
for (W,H) in [(8,14),(9,14),(10,14),(11,14),(12,14),(13,14),(14,14),(15,14),(16,14),(8,21),(9,21),(10,21)]:
    if (W*H)%7: print(W,H,"area"); continue
    s,n=solve(W,H,1,15)
    print(W,H,("TILE" if s else ("no" if s is not None else "timeout")),n,flush=True)
