import sys,time
PIECE=((0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1))
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(PIECE)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
def solve(W,H,tlim=5):
    N=W*H
    if N%7: return None
    occ=[0]*H; full=(1<<W)-1
    t0=time.time()
    def dfs():
        if time.time()-t0>tlim: raise TimeoutError
        y=None
        for yy in range(H):
            if occ[yy]!=full: y=yy;break
        if y is None: return True
        row=occ[y]; x=0
        while row>>x&1: x+=1
        for s in shapes:
            for (ax,ay) in s:   # which cell of shape maps to (x,y)
                ox=x-ax; oy=y-ay
                ok=True; cells=[]
                for (dx,dy) in s:
                    px=(ox+dx)%W; py=(oy+dy)%H
                    if occ[py]>>px&1: ok=False;break
                    cells.append((px,py))
                if not ok: continue
                if len(set(cells))!=7: continue
                for px,py in cells: occ[py]|=1<<px
                if dfs(): return True
                for px,py in cells: occ[py]&=~(1<<px)
        return False
    try:
        return dfs()
    except TimeoutError:
        return 'TIMEOUT'
for (W,H) in [(7,3),(7,4),(7,5),(7,6),(7,7),(7,8),(7,9),(7,10),(7,11),(7,12),(7,14),(14,7),(4,7),(5,7),(8,7),(9,7),(6,7),(21,7),(14,14)]:
    r=solve(W,H,3)
    print(W,H,r,flush=True)
