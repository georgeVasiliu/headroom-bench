import numpy as np, itertools, time
from scipy.sparse import csr_matrix
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
N=47
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
S=set(); cur=P
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    S.add(norm(cur)); S.add(norm([(-x,y) for x,y in cur]))
S=sorted(S)
placements=[]
for s in S:
    w=max(a for a,b in s)+1; h=max(b for a,b in s)+1
    for ox in range(N-w+1):
        for oy in range(N-h+1):
            cells=[(ox+a)*N+(oy+b) for a,b in s]
            placements.append(cells)
print("placements",len(placements))
M=len(placements)
rows=[];cols=[]
for j,cells in enumerate(placements):
    for c in cells:
        rows.append(c); cols.append(j)
data=np.ones(len(rows))
A=csr_matrix((data,(rows,cols)),shape=(N*N,M))
c=-np.ones(M)
t=time.time()
res=linprog(c,A_ub=A,b_ub=np.ones(N*N),bounds=(0,1),method='highs')
print("LP bound",-res.fun,"time",time.time()-t)
np.save('/work/placements.npy',np.array(placements,dtype=np.int32))
