import numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
N=47; NN=N*N
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
pls=[]
for s in shapes:
    w=max(c[0] for c in s)+1; h=max(c[1] for c in s)+1
    for ty in range(N-h+1):
        for tx in range(N-w+1):
            pls.append([(ty+dy)*N+(tx+dx) for dx,dy in s])
M=len(pls)
rows=[];cols=[]
for j,p in enumerate(pls):
    for c in p: rows.append(c); cols.append(j)
A=sp.csr_matrix((np.ones(len(rows)),(rows,cols)),shape=(NN,M))
c=-np.ones(M)
res=linprog(c,A_ub=A,b_ub=np.ones(NN),bounds=(0,1),method='highs')
print(res.status,res.message)
print('LP bound',-res.fun)
# dual
y=res.ineqlin.marginals  # <=0 for <= constraints
w=-np.array(y)
print('dual sum',w.sum(), 'min',w.min(),'max',w.max())
np.save('dual.npy',w)
np.save('frac.npy',res.x)
