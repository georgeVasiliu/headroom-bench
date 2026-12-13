import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix
def solve(n, tlim=60):
    trip=[]
    for ex in range(-n+1,n):
        for ey in range(-n+1,n):
            if ex==0 and ey==0: continue
            for tx in range(n):
                for ty in range(n):
                    bx,by=tx+ex,ty+ey; cx,cy=tx+3*ex,ty+3*ey
                    if 0<=bx<n and 0<=by<n and 0<=cx<n and 0<=cy<n:
                        trip.append((tx*n+ty,bx*n+by,cx*n+cy))
    V=n*n
    A=csr_matrix((np.ones(3*len(trip)),(np.repeat(np.arange(len(trip)),3),np.array(trip).ravel())),shape=(len(trip),V))
    res=milp(c=-np.ones(V),constraints=LinearConstraint(A,-np.inf,2),integrality=np.ones(V),bounds=Bounds(0,1),options={'time_limit':tlim,'mip_rel_gap':0})
    x=np.round(res.x).astype(int)
    return -res.fun, res.mip_dual_bound, x, n
for n in [6,8,10]:
    f,b,x,nn=solve(n,25)
    print("n",n,"opt",round(f),"bound",b)
    for y in range(nn-1,-1,-1):
        print(''.join('#' if x[y*nn+xx] else '.' for xx in range(nn)))
    print()
