import numpy as np, time, sys, json
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix, csr_matrix
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
N=47
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
def orients():
    s=set(); cur=P[:]
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        s.add(norm(cur)); s.add(norm([(-x,y) for x,y in cur]))
    return [list(o) for o in s]
O=orients()
placements=[]
for o in O:
    mw=max(x for x,y in o); mh=max(y for x,y in o)
    for dx in range(N-mw):
        for dy in range(N-mh):
            placements.append([(x+dx)*N+(y+dy) for x,y in o])
print('placements',len(placements))
nv=len(placements)
rows=[];cols=[]
for j,p in enumerate(placements):
    for c in p:
        rows.append(c); cols.append(j)
data=np.ones(len(rows))
A=csr_matrix((data,(rows,cols)),shape=(N*N,nv))
c=-np.ones(nv)
cons=LinearConstraint(A, -np.inf, np.ones(N*N))
integrality=np.ones(nv)
bounds=Bounds(0,1)
t=time.time()
res=milp(c=c,constraints=[cons],integrality=integrality,bounds=bounds,
         options={'time_limit':55,'mip_rel_gap':0.0,'disp':True,'presolve':True})
print('status',res.status,res.message,'obj',res.fun,'time',time.time()-t)
x=np.round(res.x).astype(int)
sel=[placements[j] for j in range(nv) if x[j]>0.5]
print('pieces',len(sel))
with open('/work/milp_sol.json','w') as f: json.dump(sel,f)
