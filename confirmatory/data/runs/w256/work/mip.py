import numpy as np, sys, time
from scipy.sparse import csr_matrix, vstack
from scipy.optimize import milp, LinearConstraint, Bounds
W=H=47; NC=W*H
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
pls=[]
for s in shapes:
    bw=max(x for x,y in s); bh=max(y for x,y in s)
    for ox in range(W-bw):
        for oy in range(H-bh):
            pls.append([(x+ox)+W*(y+oy) for x,y in s])
N=len(pls); print("placements",N)
rows=[];cols=[]
for j,p in enumerate(pls):
    for c in p: rows.append(c); cols.append(j)
A=csr_matrix((np.ones(len(rows)),(rows,cols)),shape=(NC,N))
c=-np.ones(N)
t=time.time()
tl=float(sys.argv[1]) if len(sys.argv)>1 else 60
res=milp(c,constraints=LinearConstraint(A,-np.inf,1),integrality=np.ones(N),bounds=Bounds(0,1),
         options={"time_limit":tl,"mip_rel_gap":0.0,"disp":False,"presolve":True})
print("status",res.status,res.message,"time",time.time()-t)
print("fun",res.fun, "bound", getattr(res,'mip_dual_bound',None), "gap", getattr(res,'mip_gap',None))
x=np.round(res.x).astype(int)
sel=[j for j in range(N) if x[j]>0.5]
print("count",len(sel))
with open("/work/mip_sol.txt","w") as f:
    for j in sel:
        f.write(" ".join("%d %d"%(c%W,c//W) for c in pls[j])+"\n")
