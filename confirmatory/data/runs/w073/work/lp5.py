import numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
N=47
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)
placements=[]
for s in shapes:
    w=max(c[0] for c in s)+1; h=max(c[1] for c in s)+1
    for ox in range(N-w+1):
        for oy in range(N-h+1):
            placements.append([(c[0]+ox,c[1]+oy) for c in s])
np_=len(placements)
rows=[];cols=[];vals=[]
for j,pl in enumerate(placements):
    for (x,y) in pl:
        rows.append(x*N+y); cols.append(j); vals.append(1.0)
A=sp.csr_matrix((vals,(rows,cols)),shape=(N*N,np_))
res=linprog(-np.ones(np_),A_ub=A,b_ub=np.ones(N*N),bounds=(0,None),method='highs')
x=res.x
print("sum",x.sum(),"max row",(A@x).max())
# dual check: try even/odd weighting
w=np.zeros(N*N)
for xx in range(N):
    for yy in range(N):
        if (xx+yy)%2==0: w[xx*N+yy]=0.25
print("dual obj",w.sum())
print("min placement weight",min(w[np.array([c[0]*N+c[1] for c in pl])].sum() for pl in placements))
