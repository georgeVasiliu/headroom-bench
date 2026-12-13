import sys
sys.setrecursionlimit(10000)
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
orients=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    orients.add(norm(cur)); orients.add(norm([(-x,y) for x,y in cur]))
orients=sorted(orients)
N=47
def solve_region(x0,y0,W,H,limit=5000000):
    pls=[]
    for o in orients:
        for dx in range(x0,x0+W):
            for dy in range(y0,y0+H):
                cs=[(x+dx,y+dy) for x,y in o]
                if all(x0<=x<x0+W and y0<=y<y0+H for x,y in cs):
                    pls.append(frozenset(cs))
    pls=list(set(pls))
    ee=[(x,y) for y in range(y0,y0+H) for x in range(x0,x0+W) if x%2==0 and y%2==0]
    bycell={c:[p for p in pls if c in p] for c in ee}
    need=len(ee)//3
    sol=[]
    def rec(used,chosen):
        if len(chosen)==need: return True
        for c in ee:
            if c not in used:
                first=c; break
        else: return False
        for p in bycell[first]:
            if not (p & used):
                chosen.append(p)
                if rec(used|p,chosen): return True
                chosen.pop()
        return False
    ok=rec(frozenset(),sol)
    return sol if ok else None

pieces=[]
ok=True
def add(x0,y0,W,H):
    global ok
    s=solve_region(x0,y0,W,H)
    if s is None:
        print("FAIL",x0,y0,W,H); ok=False; return
    pieces.extend([sorted(p) for p in s])

for j in range(7):          # y 0..41, boxes of height 6
    for i in range(11):     # x 0..43, boxes of width 4
        add(4*i,6*j,4,6)
    add(44,6*j,3,6)         # last column 3 wide
for i in range(10):         # bottom strip y42..46, x 0..39
    add(4*i,42,4,5)
add(40,42,7,5)              # corner
print("pieces",len(pieces),"ok",ok)
cells=set()
for p in pieces:
    for c in p:
        assert c not in cells, ("overlap",c)
        cells.add(c)
with open("solution.txt","w") as f:
    for p in pieces:
        f.write(" ".join("%d %d"%(x,y) for x,y in p)+"\n")
print("total cells",len(cells))
