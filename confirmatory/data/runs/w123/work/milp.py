import numpy as np, pickle, scipy.sparse as sp, sys, time
from scipy.optimize import milp, LinearConstraint, Bounds
A,plist=pickle.load(open('model.pkl','rb'))
m=A.shape[1]
tl=float(sys.argv[1])
t0=time.time()
res=milp(c=-np.ones(m), constraints=LinearConstraint(A, -np.inf*np.ones(A.shape[0]), np.ones(A.shape[0])),
         integrality=np.ones(m), bounds=Bounds(0,1), options={'time_limit':tl,'mip_rel_gap':0.0,'disp':False})
print("status",res.status,res.message,"time",time.time()-t0)
print("fun",res.fun, "bound", getattr(res,'mip_dual_bound',None), getattr(res,'mip_gap',None))
if res.x is not None:
    sel=[j for j in range(m) if res.x[j]>0.5]
    print("pieces",len(sel))
    with open('milp_sol.txt','w') as f:
        for j in sel:
            f.write(' '.join('%d %d'%(c//47,c%47) for c in plist[j])+'\n')
