import numpy as np
from scipy.optimize import linprog
PIECE=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
def orientations():
    s=set(); cur=list(PIECE)
    for _ in range(4):
        cur=[(y,-x) for (x,y) in cur]
        s.add(norm(cur)); s.add(norm([(-x,y) for (x,y) in cur]))
    return sorted(s)
ORS=orientations()
N=47
def bound(p,q):
    nv=p*q
    rows=[]
    for sh in ORS:
        for dx in range(p):
            for dy in range(q):
                row=np.zeros(nv)
                for (x,y) in sh:
                    row[((x+dx)%p)*q+((y+dy)%q)]+=1
                rows.append(row)
    A=np.array(rows)
    # cost: count of board cells with each residue
    c=np.zeros(nv)
    for x in range(N):
        for y in range(N):
            c[(x%p)*q+(y%q)]+=1
    res=linprog(c,A_ub=-A,b_ub=-np.ones(len(A)),bounds=[(0,None)]*nv,method='highs')
    return res.fun,res.x
for (p,q) in [(2,2),(3,3),(4,4),(5,5),(6,6),(7,7),(7,2),(2,7),(7,14),(14,7),(4,7),(7,4),(5,7),(7,5),(6,7),(7,6),(8,7),(7,8),(3,7),(7,3)]:
    try:
        v,x=bound(p,q)
        print(p,q,round(v,4))
    except Exception as e:
        print(p,q,"err",e)
