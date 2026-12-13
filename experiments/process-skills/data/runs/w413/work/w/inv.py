# GF(2) invariants: find colorings c with sum over any placement = K (same for all placements)
import itertools
N=47
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((p[0]-mx,p[1]-my) for p in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)
pls=[]
for sh in shapes:
    w=max(a for a,b in sh); h=max(b for a,b in sh)
    for dy in range(N-h):
        for dx in range(N-w):
            m=0
            for (a,b) in sh: m|=1<<((dy+b)*N+dx+a)
            pls.append(m)
print("placements",len(pls))
# equations: sum c_i over p + K = 0. unknown index 2209 = K
rows=[]
for m in pls:
    rows.append(m | (1<<2209))
# gaussian elimination over GF2
pivots={}
for r in rows:
    cur=r
    while cur:
        b=cur.bit_length()-1
        if b in pivots:
            cur^=pivots[b]
        else:
            pivots[b]=cur; break
print("rank",len(pivots))
# free variables
free=[i for i in range(2210) if i not in pivots]
print("free count",len(free))
# build a solution for each free var
sols=[]
for fv in free:
    x=1<<fv
    # back substitute: for pivots in increasing order
    for b in sorted(pivots):
        row=pivots[b]
        if (row & x).bit_count()%2:
            x|=1<<b
    sols.append(x)
for s in sols[:10]:
    cells=[i for i in range(2209) if s>>i&1]
    K=(s>>2209)&1
    print("K",K,"ncells",len(cells),"sample",cells[:20])
