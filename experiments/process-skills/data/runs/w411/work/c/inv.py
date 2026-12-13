from fractions import Fraction as F
import itertools
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
print("num orientations",len(shapes))
def kernel(m):
    # unknowns w[x][y], index x*m+y
    rows=[]
    for (dx,dy) in itertools.product(range(m),repeat=2):
        for s in shapes:
            r=[0]*(m*m)
            for (x,y) in s:
                r[((x+dx)%m)*m+((y+dy)%m)]+=1
            rows.append(r)
    # gaussian elimination over Q -> nullspace
    n=m*m
    piv=[]
    R=[[F(v) for v in r] for r in rows]
    ri=0
    for c in range(n):
        pr=None
        for i in range(ri,len(R)):
            if R[i][c]!=0: pr=i;break
        if pr is None: continue
        R[ri],R[pr]=R[pr],R[ri]
        pv=R[ri][c]
        R[ri]=[v/pv for v in R[ri]]
        for i in range(len(R)):
            if i!=ri and R[i][c]!=0:
                f=R[i][c]
                R[i]=[a-f*b for a,b in zip(R[i],R[ri])]
        piv.append(c); ri+=1
        if ri==len(R): break
    free=[c for c in range(n) if c not in piv]
    basis=[]
    for fc in free:
        v=[F(0)]*n
        v[fc]=F(1)
        for i,c in enumerate(piv):
            v[c]=-R[i][fc]
        basis.append(v)
    return basis
for m in range(2,13):
    b=kernel(m)
    print(m, "nullity", len(b))
