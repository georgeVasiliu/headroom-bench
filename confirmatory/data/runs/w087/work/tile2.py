import sys,time
sys.setrecursionlimit(100000)
PIECE=((0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1))
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(PIECE)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
# precompute for each shape: anchor cell (min row-major) and offsets relative to anchor
SH=[]
for s in shapes:
    a=min(s,key=lambda p:(p[1],p[0]))
    SH.append([(dx-a[0],dy-a[1]) for dx,dy in s])

def solve(W,H,limit=1,tlim=10):
    N=W*H
    if N%7: return 0,[]
    board=[0]*H; full=(1<<W)-1; sols=[]; cur_pl=[]
    t0=time.time()
    def dfs():
        if len(sols)>=limit or time.time()-t0>tlim: return True
        y=None
        for yy in range(H):
            if board[yy]!=full: y=yy;break
        if y is None: sols.append(1); return True
        row=board[y]; x=0
        while row>>x&1: x+=1
        for s in SH:
            pl=[]; ok=True
            for dx,dy in s:
                px=x+dx; py=y+dy
                if px<0 or px>=W or py<0 or py>=H: ok=False;break
                if board[py]>>px&1: ok=False;break
                pl.append((px,py))
            if not ok: continue
            for px,py in pl: board[py]|=1<<px
            if dfs():
                for px,py in pl: board[py]&=~(1<<px)
                return True
            for px,py in pl: board[py]&=~(1<<px)
        return False
    dfs()
    return len(sols),time.time()-t0

for (W,H) in [(7,4),(4,7),(7,8),(14,4),(4,14),(7,12),(7,16),(28,7),(7,47),(7,20),(14,7),(21,7),(7,28)]:
    n,t=solve(W,H,1,8)
    print(W,H,'TILE' if n else 'NO', round(t,2))
