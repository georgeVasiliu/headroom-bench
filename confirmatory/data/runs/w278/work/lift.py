import sys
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
W,H=7,14
grid=[[0]*W for _ in range(H)]
sol=[]
def rec():
    # first empty
    for y in range(H):
        for x in range(W):
            if not grid[y][x]:
                x0,y0=x,y; break
        else: continue
        break
    else:
        return True
    for s in shapes:
        for (ox,oy) in s:
            cells=[((x-ox+x0)%W,(y-oy+y0)%H) for (x,y) in s]
            if len(set(cells))<7: continue
            if any(grid[b][a] for a,b in cells): continue
            for a,b in cells: grid[b][a]=1
            sol.append(cells)
            if rec(): return True
            sol.pop()
            for a,b in cells: grid[b][a]=0
    return False
assert rec()
print("torus pieces",len(sol))
# lift
pieces=[]
for cells in sol:
    # pick a lift: choose reps to minimize coords
    for dx in range(0,W):
        pass
    base=cells[0]
    pcs=[(x,y) for x,y in cells]
    # unwrap relative to base
    pts=[]
    for (x,y) in pcs:
        xx=x; yy=y
        while xx-base[0]>W//2: xx-=W
        while xx-base[0]<-W//2: xx+=W
        while yy-base[1]>H//2: yy-=H
        while yy-base[1]<-H//2: yy+=H
        pts.append((xx,yy))
    pieces.append(pts)
# check shapes valid
def ispiece(pts):
    return norm(pts) in shapes
assert all(ispiece(p) for p in pieces), "bad lift"
best=0; bestinfo=None
for sx in range(W):
    for sy in range(H):
        n=0; covered=0
        for pts in pieces:
            for i in range(-5,6):
                for j in range(-5,6):
                    t=[(x+sx+i*W, y+sy+j*H) for x,y in pts]
                    if all(0<=x<47 and 0<=y<47 for x,y in t): n+=1
        if n>best: best=n; bestinfo=(sx,sy)
print("best pieces fully inside 47x47:",best,bestinfo)
