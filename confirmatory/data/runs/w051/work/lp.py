import numpy as np
from scipy.sparse import lil_matrix, csr_matrix
from scipy.optimize import linprog
N=47
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
rows=[]
for s in shapes:
    mx=max(c[0] for c in s); my=max(c[1] for c in s)
    for ty in range(N-my):
        for tx in range(N-mx):
            rows.append([ (ty+c[1])*N+(tx+c[0]) for c in s])
R=len(rows)
A=lil_matrix((N*N,R))
for j,r in enumerate(rows):
    for c in r: A[c,j]=1
c=-np.ones(R)
res=linprog(c,A_ub=csr_matrix(A),b_ub=np.ones(N*N),bounds=(0,1),method='highs')
print(res.status,res.message)
print('LP bound', -res.fun)
