from fractions import Fraction as F
import itertools
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
def shapes():
    s=set(); cur=P
    for _ in range(4):
        cur=[(b,-a) for a,b in cur]
        s.add(norm(cur)); s.add(norm([(-a,b) for a,b in cur]))
    return [list(x) for x in s]
SH=shapes()
def nullspace(px,py):
    n=px*py
    rows=[]
    for sh in SH:
        for u in range(px):
            for v in range(py):
                r=[0]*n
                for a,b in sh:
                    r[((a+u)%px)*py+((b+v)%py)]+=1
                rows.append(r)
    # gaussian elimination over Q
    rows=[r for r in rows]
    piv=[]; rr=0
    for c in range(n):
        pr=None
        for i in range(rr,len(rows)):
            if rows[i][c]!=0: pr=i;break
        if pr is None: continue
        rows[rr],rows[pr]=rows[pr],rows[rr]
        pv=rows[rr][c]
        rows[rr]=[F(x,pv) for x in rows[rr]]
        for i in range(len(rows)):
            if i!=rr and rows[i][c]!=0:
                f=rows[i][c]
                rows[i]=[a-f*b for a,b in zip(rows[i],rows[rr])]
        piv.append(c); rr+=1
        if rr==len(rows): break
    free=[c for c in range(n) if c not in piv]
    basis=[]
    for fc in free:
        vec=[F(0)]*n
        vec[fc]=F(1)
        for i,c in enumerate(piv):
            vec[c]=-rows[i][fc]
        basis.append(vec)
    return basis,piv
for px,py in [(2,2),(2,4),(4,4),(3,3),(3,6),(6,6),(2,7),(7,7),(4,7),(7,4),(4,8),(8,4),(3,2),(6,3),(2,3)]:
    b,piv=nullspace(px,py)
    print(px,py,'nullity',len(b))
