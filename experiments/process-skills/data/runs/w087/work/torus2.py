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
def solve(W,H,tlim=20):
    N=W*H
    occ=[0]*H; full=(1<<W)-1; sol=[]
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
            for (ax,ay) in s:
                ox=x-ax; oy=y-ay
                ok=True; cells=[]
                for (dx,dy) in s:
                    px=(ox+dx)%W; py=(oy+dy)%H
                    if occ[py]>>px&1: ok=False;break
                    cells.append((px,py))
                if not ok: continue
                if len(set(cells))!=7: continue
                for px,py in cells: occ[py]|=1<<px
                sol.append(cells)
                if dfs(): return True
                sol.pop()
                for px,py in cells: occ[py]&=~(1<<px)
        return False
    try:
        ok=dfs()
    except TimeoutError:
        return None
    return sol if ok else None
sol=solve(7,14,20)
print(len(sol))
g=[['.']*7 for _ in range(14)]
import string
for i,cells in enumerate(sol):
    for x,y in cells: g[y][x]=string.ascii_uppercase[i%26]
for r in g: print(''.join(r))
# also verify period in x=7 and y=14 fine
