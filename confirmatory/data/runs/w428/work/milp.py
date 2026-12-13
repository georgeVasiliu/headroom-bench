import numpy as np, scipy.sparse as sp, sys
from scipy.optimize import milp, LinearConstraint, Bounds
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cs):
    mx=min(c[0] for c in cs); my=min(c[1] for c in cs)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cs))
sh=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    sh.add(norm(cur)); sh.add(norm([(-x,y) for (x,y) in cur]))
sh=sorted(sh)
def solve(N,tl):
    pls=[]
    for s in sh:
        mx=max(c[0] for c in s); my=max(c[1] for c in s)
        for tx in range(N-mx):
            for ty in range(N-my):
                pls.append([(tx+a)*N+(ty+b) for a,b in s])
    rows=[];cols=[]
    for j,p in enumerate(pls):
        for c in p: rows.append(c);cols.append(j)
    A=sp.csr_matrix((np.ones(len(rows)),(rows,cols)),shape=(N*N,len(pls)))
    res=milp(-np.ones(len(pls)),constraints=LinearConstraint(A,-np.inf,1),integrality=np.ones(len(pls)),bounds=Bounds(0,1),options={'time_limit':tl,'mip_rel_gap':0.0,'disp':False})
    k=int(round(-res.fun)) if res.fun is not None else 0
    print(N,"np",len(pls),"best",k,"area_bound",N*N//7,"status",res.status,res.message,flush=True)
    return k,res
N=int(sys.argv[1]); tl=float(sys.argv[2])
solve(N,tl)
