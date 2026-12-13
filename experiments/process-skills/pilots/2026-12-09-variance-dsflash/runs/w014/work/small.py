import numpy as np
from math import gcd
from scipy.sparse import coo_matrix
from scipy.optimize import milp, LinearConstraint, Bounds
def solve(N,tl=20):
    V=N*N
    edges=set()
    for qx in range(N):
        for qy in range(N):
            for vx in range(-N,N+1):
                for vy in range(-N,N+1):
                    if vx==0 and vy==0: continue
                    ax,ay,bx,by=qx+vx,qy+vy,qx+3*vx,qy+3*vy
                    if not(0<=ax<N and 0<=ay<N and 0<=bx<N and 0<=by<N): continue
                    edges.add(tuple(sorted((qx*N+qy,ax*N+ay,bx*N+by))))
    edges=sorted(edges)
    ne=len(edges)
    rows=[e for e in range(ne) for _ in range(3)]
    cols=[v for e in edges for v in e]
    A=coo_matrix((np.ones(3*ne),(rows,cols)),shape=(ne,V)).tocsr()
    res=milp(c=-np.ones(V),constraints=LinearConstraint(A,-np.inf,np.full(ne,2.0)),
             integrality=np.ones(V),bounds=Bounds(0,1),options={'time_limit':tl,'mip_rel_gap':0})
    x=np.round(res.x).astype(int) if res.x is not None else None
    return -res.fun, ne, (x.sum() if x is not None else None), res.mip_dual_bound
for N in range(2,11):
    v,ne,cnt,db=solve(N,20)
    print(N, "opt~",v,"edges",ne,"cnt",cnt,"dual",db, flush=True)
