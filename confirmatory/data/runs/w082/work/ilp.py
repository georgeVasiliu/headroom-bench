import numpy as np, scipy.sparse as sp
from scipy.optimize import milp, LinearConstraint, Bounds
import time
N=47
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((p[0]-mx,p[1]-my) for p in c))
S=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    S.add(norm(cur)); S.add(norm([(-x,y) for x,y in cur]))
S=sorted(S)
placements=[]
for s in S:
    w=max(p[0] for p in s); h=max(p[1] for p in s)
    for dx in range(N-w):
        for dy in range(N-h):
            placements.append([ (x+dx)+(y+dy)*N for x,y in s])
print("nvar",len(placements))
nv=len(placements)
rows=[];cols=[]
for j,pl in enumerate(placements):
    for c in pl:
        rows.append(c); cols.append(j)
A=sp.csr_matrix((np.ones(len(rows)),(rows,cols)),shape=(N*N,nv))
c=-np.ones(nv)
con=LinearConstraint(A, -np.inf*np.ones(N*N), np.ones(N*N))
t=time.time()
res=milp(c, constraints=[con], integrality=np.ones(nv), bounds=Bounds(0,1), options={'time_limit':40,'disp':True,'mip_rel_gap':0})
print(res.status, res.message, -res.fun, time.time()-t)
x=res.x
sol=[placements[j] for j in range(nv) if x[j]>0.5]
print(len(sol))
np.save('sol_ilp.npy', np.array(sol))
