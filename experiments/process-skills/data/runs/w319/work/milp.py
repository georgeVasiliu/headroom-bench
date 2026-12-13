import numpy as np, time, sys
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix, csr_matrix
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=P
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
N=47
pls=[]
for s in shapes:
    sw=max(x for x,y in s)+1; sh=max(y for x,y in s)+1
    for dx in range(N-sw+1):
        for dy in range(N-sh+1):
            cells=[(x+dx)*N+(y+dy) for x,y in s]
            pls.append(cells)
print('placements',len(pls), flush=True)
# sparse constraints
rows=[]; cols=[]
for j,p in enumerate(pls):
    for c in p:
        rows.append(c); cols.append(j)
A=csr_matrix((np.ones(len(rows)),(rows,cols)),shape=(N*N,len(pls)))
c=-np.ones(len(pls))
res=milp(c=c,integrality=np.ones(len(pls)),bounds=Bounds(0,1),constraints=LinearConstraint(A,-np.inf,1),options={'time_limit':50,'mip_rel_gap':0.0,'disp':True,'presolve':True})
print(res.status,res.message,res.fun, flush=True)
x=np.round(res.x).astype(int)
sel=[j for j in range(len(pls)) if x[j]>0.5]
print('selected',len(sel), flush=True)
with open('/work/best.txt','w') as f:
    for j in sel:
        p=pls[j]
        f.write(' '.join(f'{c//N} {c%N}' for c in p)+'\n')
