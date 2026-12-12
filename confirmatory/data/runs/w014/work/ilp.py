import numpy as np, scipy.sparse as sp
from scipy.optimize import milp, LinearConstraint, Bounds
import sys, time
N=47; CELLS=N*N
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
s=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    s.add(norm(cur)); s.add(norm([(-x,y) for x,y in cur]))
ORI=sorted(s)
pls=[]
for o in ORI:
    w=max(a for a,b in o); h=max(b for a,b in o)
    for dx in range(N-w):
        for dy in range(N-h):
            pls.append([(a+dx)*N+(b+dy) for a,b in o])
n=len(pls)
print("placements",n,flush=True)
rows=[];cols=[]
for j,p in enumerate(pls):
    for c in p:
        rows.append(c); cols.append(j)
data=np.ones(len(rows))
A=sp.csr_matrix((data,(rows,cols)),shape=(CELLS,n))
tl=float(sys.argv[1]) if len(sys.argv)>1 else 30.0
t0=time.time()
res=milp(c=-np.ones(n),constraints=LinearConstraint(A,-np.inf*np.ones(CELLS),np.ones(CELLS)),
         integrality=np.ones(n),bounds=Bounds(0,1),
         options={'time_limit':tl,'mip_rel_gap':0.0,'disp':True})
print(res.status,res.message,res.fun,time.time()-t0,flush=True)
if res.x is not None:
    x=np.round(res.x)
    sel=[j for j in range(n) if x[j]>0.5]
    print("selected",len(sel))
    with open('ilp_sol.txt','w') as f:
        for j in sel:
            f.write(' '.join('%d %d'%(c//N,c%N) for c in pls[j])+'\n')
    np.save('ilp_x.npy',x)
