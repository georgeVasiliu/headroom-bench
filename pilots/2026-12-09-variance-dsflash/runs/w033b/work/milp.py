import numpy as np, sys, time
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix
N=23; V=N*N
# build triples
trip=set()
for p in range(V):
    px,py=p%N,p//N
    for q in range(V):
        if q==p: continue
        qx,qy=q%N,q//N
        sx,sy=px+2*qx,py+2*qy
        if sx%3 or sy%3: continue
        r=(sy//3)*N+sx//3
        trip.add(tuple(sorted((p,q,r))))
trip=sorted(trip)
print("triples",len(trip),flush=True)
rows=np.repeat(np.arange(len(trip)),3)
cols=np.array(trip,dtype=np.int64).ravel()
data=np.ones(len(rows))
A=csr_matrix((data,(rows,cols)),shape=(len(trip),V))
c=-np.ones(V)
cons=LinearConstraint(A, -np.inf, 2.0)
bnds=Bounds(np.zeros(V),np.ones(V))
t0=time.time()
# LP relaxation first
res=milp(c,constraints=cons,bounds=bnds,integrality=np.zeros(V),options={'time_limit':20})
print("LP",res.status,res.fun, -res.fun if res.fun is not None else None, time.time()-t0,flush=True)
if res.x is not None:
    np.save('/work/lp.npy',res.x)
    x=res.x
    print("LP frac count",np.sum((x>1e-6)&(x<1-1e-6)))
tl=float(sys.argv[1]) if len(sys.argv)>1 else 40
res2=milp(c,constraints=cons,bounds=bnds,integrality=np.ones(V),options={'time_limit':tl,'mip_rel_gap':0.0})
print("MILP",res2.status,res2.fun,res2.message,time.time()-t0,flush=True)
if res2.x is not None:
    sel=[i for i in range(V) if res2.x[i]>0.5]
    print("size",len(sel))
    np.save('/work/milp.npy',res2.x)
    with open('/work/milp_sol.txt','w') as f:
        for i in sel: f.write("%d %d\n"%(i%N,i//N))
