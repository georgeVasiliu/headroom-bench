import numpy as np, scipy.sparse as sp, sys, time
from scipy.optimize import milp, LinearConstraint, Bounds
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)
for N in [int(a) for a in sys.argv[1:]]:
    pl=[]
    for s in shapes:
        w=max(x for x,y in s)+1; h=max(y for x,y in s)+1
        for dx in range(N-w+1):
            for dy in range(N-h+1):
                pl.append([ (x+dx)*N+(y+dy) for x,y in s])
    rows=[];cols=[]
    for j,p in enumerate(pl):
        for c in p: rows.append(c); cols.append(j)
    A=sp.csr_matrix((np.ones(len(rows)),(rows,cols)),shape=(N*N,len(pl)))
    t=time.time()
    r=milp(-np.ones(len(pl)),constraints=LinearConstraint(A,-np.inf,1.0),
           integrality=np.ones(len(pl)),bounds=Bounds(0,1),
           options={'time_limit':float(sys.argv[-1]) if False else 20,'disp':False})
    print(N, N*N//7, "obj",-r.fun, r.status, r.message[:60], "%.1fs"%(time.time()-t), flush=True)
