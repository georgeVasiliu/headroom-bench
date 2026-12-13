import numpy as np
from scipy.sparse import lil_matrix, csr_matrix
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
pls=[]
for s in shapes:
    mx=max(c[0] for c in s); my=max(c[1] for c in s)
    for oy in range(N-my):
        for ox in range(N-mx):
            pls.append(tuple((oy+dy)*N+(ox+dx) for dx,dy in s))
M=len(pls); print("placements",M)
A=lil_matrix((N*N,M))
for j,pl in enumerate(pls):
    for c in pl: A[c,j]=1
A=csr_matrix(A)
c=-np.ones(M)
res=linprog(c,A_ub=A,b_ub=np.ones(N*N),bounds=(0,1),method='highs')
print(res.status,res.message)
print("LP bound:",-res.fun)
np.save('/work/lpsol.npy',res.x)
