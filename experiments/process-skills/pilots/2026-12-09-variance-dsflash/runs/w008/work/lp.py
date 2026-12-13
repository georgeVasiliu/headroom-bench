import numpy as np
from scipy.optimize import linprog
from scipy.sparse import lil_matrix, csr_matrix
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((p[0]-mx,p[1]-my) for p in c))
S=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    S.add(norm(cur)); S.add(norm([(-x,y) for (x,y) in cur]))
S=sorted(S)
N=47
placements=[]
for s in S:
    w=max(c[0] for c in s)+1; h=max(c[1] for c in s)+1
    for ox in range(N-w+1):
        for oy in range(N-h+1):
            cells=[(ox+a,oy+b) for a,b in s]
            placements.append(cells)
print("placements",len(placements))
# dual: max 1^T w  s.t. sum_{c in p} w_c <= 1 for all p, w>=0
# variables 2209, constraints len(placements)
rows=[];cols=[];data=[]
for j,p in enumerate(placements):
    for (x,y) in p:
        rows.append(j);cols.append(y*N+x);data.append(1.0)
A=csr_matrix((data,(rows,cols)),shape=(len(placements),N*N))
c=-np.ones(N*N)
res=linprog(c,A_ub=A,b_ub=np.ones(len(placements)),bounds=(0,None),method='highs')
print(res.status,res.message)
print("bound",-res.fun)
w=res.x.reshape(N,N)
print("nonzero cells",(w>1e-9).sum())
np.save('w.npy',w)
