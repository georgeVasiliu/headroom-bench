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
def solve(W,H,tlim=20,seed=1):
    occ=[0]*H; full=(1<<W)-1; sol=[]; t0=time.time()
    def dfs():
        if time.time()-t0>tlim: raise TimeoutError
        y=None
        for yy in range(H):
            if occ[yy]!=full: y=yy;break
        if y is None: return True
        x=0
        while occ[y]>>x&1: x+=1
        for s in shapes:
            for (ax,ay) in s:
                ox=x-ax; oy=y-ay; ok=True; cells=[]
                for (dx,dy) in s:
                    px=(ox+dx)%W; py=(oy+dy)%H
                    if occ[py]>>px&1: ok=False;break
                    cells.append((px,py))
                if not ok or len(set(cells))!=7: continue
                for px,py in cells: occ[py]|=1<<px
                sol.append(cells)
                if dfs(): return True
                sol.pop()
                for px,py in cells: occ[py]&=~(1<<px)
        return False
    try:
        ok=dfs()
    except TimeoutError: return None
    return sol if ok else None
sol=solve(7,14)
W,H=7,14
def unwrap(cells):
    for (cx,cy) in cells:
        c=[]
        for x,y in cells:
            dx=(x-cx)%W; 
            if dx>W//2: dx-=W
            dy=(y-cy)%H
            if dy>H//2: dy-=H
            c.append((dx,dy))
        if max(p[0] for p in c)-min(p[0] for p in c)<=3 and max(p[1] for p in c)-min(p[1] for p in c)<=3:
            mx=min(p[0] for p in c); my=min(p[1] for p in c)
            return [(x-mx,y-my) for x,y in c]
    return None
placements=[unwrap(c) for c in sol]
assert all(p is not None for p in placements), [i for i,p in enumerate(placements) if p is None]
N=47
res=[]
for sx in range(W):
    for sy in range(H):
        cnt=0
        used=[[0]*N for _ in range(N)]
        for i in range(-1,N//W+2):
            for j in range(-1,N//H+2):
                for pl in placements:
                    ox=i*W+sx; oy=j*H+sy
                    cells=[(ox+a,oy+b) for a,b in pl]
                    if all(0<=x<N and 0<=y<N for x,y in cells):
                        if all(used[y][x]==0 for x,y in cells):
                            for x,y in cells: used[y][x]=1
                            cnt+=1
        free=sum(1 for y in range(N) for x in range(N) if not used[y][x])
        res.append((cnt,sx,sy,free))
res.sort(reverse=True)
print(res[:6])
