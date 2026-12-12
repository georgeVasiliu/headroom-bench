import numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
P=((0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1))
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
def build(W,H):
    pls=[]
    for s in shapes:
        w=max(x for x,y in s); h=max(y for x,y in s)
        for dx in range(W-w):
            for dy in range(H-h):
                pls.append([ (x+dx)*H+(y+dy) for x,y in s])
    return pls
import sys
W=H=int(sys.argv[1]) if len(sys.argv)>1 else 47
pls=build(W,H)
NC=W*H
rows=[];cols=[]
for j,p in enumerate(pls):
    for c in p: rows.append(c); cols.append(j)
A=sp.csr_matrix((np.ones(len(rows)),(rows,cols)),shape=(NC,len(pls)))
res=linprog(-np.ones(len(pls)),A_ub=A,b_ub=np.ones(NC),bounds=(0,1),method='highs')
print("status",res.status,"LP bound",-res.fun, "pieces floor", np.floor(-res.fun+1e-9))
x=res.x
print("fractional vars:",np.sum((x>1e-6)&(x<1-1e-6)), "ones:",np.sum(x>1-1e-6))
