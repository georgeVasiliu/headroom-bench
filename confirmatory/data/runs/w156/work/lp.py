import json,numpy as np,scipy.sparse as sp
from scipy.optimize import linprog
pl=json.load(open('placements.json'))
n=len(pl); N=47
# dual: min sum w_c, s.t. A^T w >= 1, w>=0  where A is cell x placement incidence
rows=[];cols=[]
for j,p in enumerate(pl):
    for (x,y) in p:
        rows.append(y*N+x); cols.append(j)
data=np.ones(len(rows))
A=sp.csr_matrix((data,(rows,cols)),shape=(N*N,n))
res=linprog(c=np.ones(N*N),A_ub=-A.T,b_ub=-np.ones(n),bounds=(0,None),method='highs')
print(res.status,res.message,res.fun)
w=res.x.reshape(N,N)
np.save('dualw.npy',w)
print(np.round(w,3))
