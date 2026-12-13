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
def solve(W,H,tlim=8,extra=None):
    t0=time.time()
    grid=[0]*(W*H); sols=[]
    def rec(placed):
        if time.time()-t0>tlim: raise TimeoutError
        i=0
        while i<W*H and grid[i]: i+=1
        if i==W*H: sols.append(list(placed)); return True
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
                    if rec(placed): return True
                    placed.pop()
                    for (x,y) in cells: grid[y*W+x]=0
        return False
    try: rec([])
    except TimeoutError: return None
    return sols[0] if sols else None
for (W,H) in [(5,7),(5,14),(5,21),(5,28),(4,7),(4,14),(6,7),(6,14),(7,14),(5,5)]:
    if (W*H)%7: print(W,H,"area"); continue
    s=solve(W,H,6)
    print(W,H,("TILE" if s else ("no" if s is None else "timeout")),flush=True)
