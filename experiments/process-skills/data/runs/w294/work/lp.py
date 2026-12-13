import numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
N=47
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
plc=[]
for s in shapes:
    w=max(x for x,y in s); h=max(y for x,y in s)
    for dx in range(N-w):
        for dy in range(N-h):
            plc.append([(x+dx)*N+(y+dy) for x,y in s])
m=len(plc); n=N*N
rows=[];cols=[]
for j,p in enumerate(plc):
    for c in p: rows.append(c); cols.append(j)
A=sp.csr_matrix((np.ones(len(rows)),(rows,cols)),shape=(n,m))
res=linprog(-np.ones(m),A_ub=A,b_ub=np.ones(n),bounds=(0,None),method='highs')
print(res.status,res.message)
print("LP bound (pieces):", -res.fun)
