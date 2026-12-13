import numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
N=47
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cs):
    mx=min(c[0] for c in cs); my=min(c[1] for c in cs)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cs))
sh=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    sh.add(norm(cur)); sh.add(norm([(-x,y) for (x,y) in cur]))
sh=sorted(sh)
pls=[]
for s in sh:
    mx=max(c[0] for c in s); my=max(c[1] for c in s)
    for tx in range(N-mx):
        for ty in range(N-my):
            pls.append([(tx+a)*N+(ty+b) for a,b in s])
print("placements",len(pls))
rows=[];cols=[]
for j,p in enumerate(pls):
    for c in p: rows.append(c); cols.append(j)
data=np.ones(len(rows))
A=sp.csr_matrix((data,(rows,cols)),shape=(N*N,len(pls)))
c=-np.ones(len(pls))
res=linprog(c,A_ub=A,b_ub=np.ones(N*N),bounds=(0,None),method='highs')
print(res.status,res.message)
print("LP bound",-res.fun)
