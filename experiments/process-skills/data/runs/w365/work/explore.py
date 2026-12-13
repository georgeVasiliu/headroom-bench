import sys
from functools import lru_cache
P=((0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1))
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)
print(len(shapes),"orientations")
for s in shapes: print(s)

def tileable(W,H,timeout_cells=10**9):
    # backtracking: fill first empty cell
    grid=[[0]*W for _ in range(H)]
    sols=[]
    def rec(count):
        # find first empty
        pos=None
        for y in range(H):
            for x in range(W):
                if grid[y][x]==0:
                    pos=(x,y); break
            if pos: break
        if pos is None:
            return True
        x0,y0=pos
        for s in shapes:
            # try placing with some cell at (x0,y0)
            for i,(sx,sy) in enumerate(s):
                ox=x0-sx; oy=y0-sy
                cells=[(ox+a,oy+b) for a,b in s]
                if all(0<=a<W and 0<=b<H and grid[b][a]==0 for a,b in cells):
                    for a,b in cells: grid[b][a]=1
                    if rec(count+1): return True
                    for a,b in cells: grid[b][a]=0
        return False
    ok=rec(0)
    return ok,grid

for (W,H) in [(7,4),(7,5),(7,6),(7,7),(7,8),(7,2),(7,3),(4,7),(5,7),(8,7),(14,4),(14,8),(21,4),(47,7),(5,14),(47,14),(47,21)]:
    if W*H%7: print(W,H,"area not mult of 7"); continue
    ok,g=tileable(W,H)
    print(W,H,ok)
    if ok:
        for row in g: print(''.join(str(c) for c in row))
