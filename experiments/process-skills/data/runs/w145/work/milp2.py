import numpy as np, sys, time
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix
N=47
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cs):
    mx=min(c[0] for c in cs); my=min(c[1] for c in cs)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cs))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)
pls=[]
for s in shapes:
    w=max(c[0] for c in s)+1; h=max(c[1] for c in s)+1
    for tx in range(N-w+1):
        for ty in range(N-h+1):
            pls.append([(x+tx)*N+(y+ty) for (x,y) in s])
n=len(pls)
rows=[];cols=[];vals=[]
for j,cells in enumerate(pls):
    for c in cells:
        rows.append(c); cols.append(j); vals.append(1.0)
A=csr_matrix((vals,(rows,cols)),shape=(N*N,n))
c=-np.ones(n)
integ=np.ones(n)
t0=time.time()
res=milp(c,constraints=LinearConstraint(A,-np.inf,1.0),integrality=integ,bounds=Bounds(0,1),
         options={'time_limit':float(sys.argv[1]),'mip_rel_gap':0.0,'disp':True,'presolve':True})
print('elapsed',time.time()-t0,'status',res.status,res.message,flush=True)
x=res.x
sel=[pls[j] for j in range(n) if x[j]>0.5]
print('pieces',len(sel),flush=True)
with open('milp_sol.txt','w') as f:
    for cells in sel:
        f.write(' '.join('%d %d'%(cc//N,cc%N) for cc in cells)+'\n')
