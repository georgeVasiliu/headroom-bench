import numpy as np, time
from scipy.sparse import coo_matrix
from scipy.optimize import milp, LinearConstraint, Bounds
A=np.load('lineA.npy'); b=np.load('lineb.npy')
A=coo_matrix(A)
print(A.shape)
t0=time.time()
res=milp(c=-np.ones(529),constraints=LinearConstraint(A,-np.inf,b),integrality=np.ones(529),bounds=Bounds(0,1),
         options={'time_limit':100.0,'mip_rel_gap':0.0,'disp':False,'presolve':True})
print("status",res.status,res.message,"time",time.time()-t0)
print("fun",-res.fun)
if res.x is not None:
    x=np.round(res.x).astype(int)
    print("ones",x.sum())
    pts=[(i//23,i%23) for i in range(529) if x[i]]
    open('milp_sol.txt','w').write('\n'.join('%d %d'%p for p in pts)+'\n')
