import numpy as np, scipy.sparse as sp, time, sys
from scipy.optimize import milp, LinearConstraint, Bounds
N=47
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)
PL=[]
for s in shapes:
    mw=max(c[0] for c in s)+1; mh=max(c[1] for c in s)+1
    for ty in range(N-mh+1):
        for tx in range(N-mw+1):
            PL.append(tuple((tx+c[0],ty+c[1]) for c in s))
# dedupe
PL=list(dict.fromkeys(PL))
print('placements',len(PL),flush=True)
n=len(PL)
rows=[];cols=[]
for j,pl in enumerate(PL):
    for (x,y) in pl:
        rows.append(y*N+x); cols.append(j)
data=np.ones(len(rows))
A=sp.csr_matrix((data,(rows,cols)),shape=(N*N,n))
# add parity row: sum over even-cell incidence = 4*sum x <= 1105
ev=np.array([sum(1 for (x,y) in pl if ((x+y)&1)==0) for pl in PL],dtype=float)
A2=sp.vstack([A, sp.csr_matrix(ev.reshape(1,n))]).tocsr()
lb=np.zeros(N*N+1); ub=np.ones(N*N+1); ub[-1]=1105.0
c=-np.ones(n)
tl=float(sys.argv[1]) if len(sys.argv)>1 else 60
t0=time.time()
res=milp(c=c, constraints=LinearConstraint(A2,lb,ub), integrality=np.ones(n),
         bounds=Bounds(0,1), options={'time_limit':tl,'disp':True,'mip_rel_gap':0.0,'presolve':True})
print('status',res.status,res.message,'fun',res.fun,'time',time.time()-t0,flush=True)
if res.x is not None:
    sel=[PL[j] for j in range(n) if res.x[j]>0.5]
    print('pieces',len(sel))
    with open('milp_sol.txt','w') as f:
        for pl in sel:
            f.write(' '.join('%d %d'%c for c in pl)+'\n')
