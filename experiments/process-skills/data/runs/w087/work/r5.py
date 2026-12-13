import time
PIECE=((0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1))
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(PIECE)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
SH=[]
for s in shapes:
    a=min(s,key=lambda p:(p[1],p[0]))
    SH.append([(dx-a[0],dy-a[1]) for dx,dy in s])
def solve(W,H,tlim=8):
    N=W*H
    if N%7: return None
    board=[0]*H; full=(1<<W)-1; sol=[]; t0=time.time()
    def dfs():
        if time.time()-t0>tlim: raise TimeoutError
        y=None
        for yy in range(H):
            if board[yy]!=full: y=yy;break
        if y is None: return True
        x=0
        while board[y]>>x&1: x+=1
        for s in SH:
            pl=[];ok=True
            for dx,dy in s:
                px=x+dx; py=y+dy
                if px<0 or px>=W or py<0 or py>=H: ok=False;break
                if board[py]>>px&1: ok=False;break
                pl.append((px,py))
            if not ok: continue
            for px,py in pl: board[py]|=1<<px
            if dfs(): return True
            for px,py in pl: board[py]&=~(1<<px)
        return False
    try:
        ok=dfs()
    except TimeoutError: return 'T/O'
    return ok
for (W,H) in [(5,14),(14,5),(5,21),(21,5),(5,28),(6,14),(8,14),(9,14),(10,14),(11,14),(12,14),(13,14)]:
    print(W,H,solve(W,H,6),flush=True)
