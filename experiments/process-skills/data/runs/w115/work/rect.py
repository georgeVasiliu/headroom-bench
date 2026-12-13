import sys
P=((0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1))
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
print(len(shapes))
for s in shapes: print(s)
# exact cover tiling of W x H rectangle
import sys
def tile(W,H,verbose=False):
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    N=len(cells)
    if N%7: return None
    # DLX-ish: recursive with first empty cell
    occ=[False]*N
    sol=[]
    def rec(k):
        if k==N//7: return True
        # find first free cell
        i=0
        while i<N and occ[i]: i+=1
        if i>=N: return False
        x,y=cells[i]
        for s in shapes:
            for (dx,dy) in [(0,0)]:
                pass
            # try placing shape with one of its cells at (x,y)
            for (px,py) in s:
                ox=x-px; oy=y-py
                cl=[(ox+a,oy+b) for a,b in s]
                ok=True; ids=[]
                for (cx,cy) in cl:
                    if not(0<=cx<W and 0<=cy<H): ok=False;break
                    j=idx[(cx,cy)]
                    if occ[j]: ok=False;break
                    ids.append(j)
                if ok:
                    for j in ids: occ[j]=True
                    sol.append(cl)
                    if rec(k+1): return True
                    sol.pop()
                    for j in ids: occ[j]=False
        return False
    if rec(0): return sol
    return None
for H in range(1,20):
    for W in range(1,20):
        if (W*H)%7: continue
        r=tile(W,H)
        print(W,H,'YES' if r else 'no',flush=True)
