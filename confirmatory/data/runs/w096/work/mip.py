import numpy as np, sys, time
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix
N=47
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
shapes=set(); cur=P
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
pls=[]
for s in shapes:
    mx=max(a for a,b in s); my=max(b for a,b in s)
    for y in range(N-my):
        for x in range(N-mx):
            pls.append([ (y+b)*N+(x+a) for a,b in s])
n=len(pls); print("placements",n)
rows=[];cols=[]
for j,p in enumerate(pls):
    for c in p: rows.append(c);cols.append(j)
A=coo_matrix((np.ones(len(rows)),(rows,cols)),shape=(N*N,n)).tocsr()
tl=float(sys.argv[1])
t0=time.time()
res=milp(c=-np.ones(n),constraints=LinearConstraint(A,-np.inf,1.0),integrality=np.ones(n),bounds=Bounds(0,1),options={'time_limit':tl,'mip_rel_gap':0.0,'disp':False,'threads':1,'presolve':True})
print(res.status,res.message,res.fun,time.time()-t0)
x=np.round(res.x).astype(int)
sel=[j for j in range(n) if x[j]>0]
print("count",len(sel))
with open('sol_mip.txt','w') as f:
    for j in sel:
        f.write(' '.join('%d %d'%(c%N,c//N) for c in pls[j])+'\n')
