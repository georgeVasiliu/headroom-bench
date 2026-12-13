import json,numpy as np,scipy.sparse as sp
from scipy.optimize import milp,LinearConstraint,Bounds
pl=json.load(open('placements.json'))
n=len(pl); N=47
rows=[];cols=[]
for j,p in enumerate(pl):
    for (x,y) in p:
        rows.append(y*N+x); cols.append(j)
data=np.ones(len(rows))
A=sp.csr_matrix((data,(rows,cols)),shape=(N*N,n))
c=-np.ones(n)
res=milp(c=c,constraints=LinearConstraint(A,-np.inf,1),integrality=np.ones(n),bounds=Bounds(0,1),
         options={'time_limit':100,'mip_rel_gap':0.0,'disp':True,'presolve':True})
print(res.status,res.message,res.fun)
x=np.round(res.x).astype(int)
sel=[pl[j] for j in range(n) if x[j]==1]
print("pieces",len(sel))
used=set()
for p in sel: used|=set(p)
print("cells",len(used))
with open('sol_milp.txt','w') as f:
    for p in sel:
        f.write(' '.join(f"{a} {b}" for (a,b) in p)+'\n')
