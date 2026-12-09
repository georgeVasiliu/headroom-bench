import pickle, numpy as np, scipy.sparse as sp
from scipy.optimize import milp, LinearConstraint, Bounds
import sys,time
tl=float(sys.argv[1]) if len(sys.argv)>1 else 30
trip=list(pickle.load(open('/work/trip.pkl','rb')))
N=23
idx={ (x,y):x*N+y for x in range(N) for y in range(N)}
rows=[];cols=[]
for i,t in enumerate(trip):
    for p in t:
        rows.append(i); cols.append(idx[p])
data=np.ones(len(rows))
A=sp.csr_matrix((data,(rows,cols)),shape=(len(trip),N*N))
c=-np.ones(N*N)
res=milp(c, integrality=np.ones(N*N), bounds=Bounds(0,1),
         constraints=LinearConstraint(A, -np.inf, 2), options={'time_limit':tl,'mip_rel_gap':0.0,'disp':True})
print(res.message, res.fun, res.mip_gap)
x=np.round(res.x).astype(int)
pts=[(i//N,i%N) for i in range(N*N) if x[i]>0.5]
print('size',len(pts))
open('/work/milp_sol.txt','w').write('\n'.join(f'{a} {b}' for a,b in pts)+'\n')
