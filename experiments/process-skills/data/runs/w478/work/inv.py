from fractions import Fraction as F
from itertools import product
PIECE=((0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1))
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
def orient():
    s=set(); cur=list(PIECE)
    for _ in range(4):
        cur=[(y,-x) for (x,y) in cur]
        s.add(norm(cur)); s.add(norm([(-x,y) for (x,y) in cur]))
    return sorted(s)
S=orient()
def nullspace(p,q):
    # unknowns f[i][j], i<p, j<q ; equations: for each orientation, each translation: sum f - c = 0
    # include c as unknown index pq
    n=p*q+1
    eqs=[]
    for s in S:
        for tx in range(p):
            for ty in range(q):
                row=[0]*n
                for (x,y) in s:
                    idx=((x+tx)%p)*q+((y+ty)%q)
                    row[idx]+=1
                row[p*q]-=1
                eqs.append(row)
    # gaussian elimination
    rows=[r[:] for r in eqs]
    piv=[]
    r=0
    for col in range(n):
        pr=None
        for i in range(r,len(rows)):
            if rows[i][col]!=0: pr=i;break
        if pr is None: continue
        rows[r],rows[pr]=rows[pr],rows[r]
        pv=rows[r][col]
        rows[r]=[F(x)/pv for x in rows[r]]
        for i in range(len(rows)):
            if i!=r and rows[i][col]!=0:
                f=rows[i][col]
                rows[i]=[a-f*b for a,b in zip(rows[i],rows[r])]
        piv.append(col); r+=1
        if r==len(rows): break
    free=[c for c in range(n) if c not in piv]
    basis=[]
    for fc in free:
        v=[F(0)]*n
        v[fc]=F(1)
        for i,pc in enumerate(piv):
            v[pc]=-rows[i][fc]
        basis.append(v)
    return basis, free, n
for p in range(2,9):
    for q in range(2,9):
        basis,free,n=nullspace(p,q)
        if basis:
            print(p,q,"dim",len(basis))
