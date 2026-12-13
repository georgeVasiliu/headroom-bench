import sys
from functools import lru_cache
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
sh=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    sh.add(norm(cur)); sh.add(norm([(-x,y) for x,y in cur]))
SH=sorted(sh)

def tile(W,H,limit=10**7):
    grid=[[0]*W for _ in range(H)]
    sol=[]
    nodes=[0]
    def dfs(count):
        nodes[0]+=1
        if nodes[0]>limit: raise TimeoutError
        # find first empty
        pos=None
        for y in range(H):
            for x in range(W):
                if not grid[y][x]: pos=(x,y); break
            if pos: break
        if pos is None: return True
        x0,y0=pos
        for s in SH:
            ok=True
            for (dx,dy) in s:
                x=x0+dx; y=y0+dy
                if x>=W or y>=H or grid[y][x]: ok=False;break
            if not ok: continue
            for (dx,dy) in s: grid[y0+dy][x0+dx]=1
            sol.append([(x0+dx,y0+dy) for dx,dy in s])
            if dfs(count+1): return True
            sol.pop()
            for (dx,dy) in s: grid[y0+dy][x0+dx]=0
        return False
    try:
        r=dfs(0)
    except TimeoutError:
        return None
    return sol if r else False

for W in range(1,15):
    for H in range(W,15):
        if (W*H)%7: continue
        r=tile(W,H)
        print(W,H, (len(r) if r else r), flush=True)
