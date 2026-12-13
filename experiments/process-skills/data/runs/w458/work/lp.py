import json, numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
pl=json.load(open('place.json'))[0]
N=47
rows=[];cols=[]
for j,p in enumerate(pl):
    for c in p:
        rows.append(c); cols.append(j)
data=np.ones(len(rows))
A=sp.csr_matrix((data,(rows,cols)),shape=(N*N,len(pl)))
res=linprog(-np.ones(len(pl)),A_ub=A,b_ub=np.ones(N*N),bounds=(0,1),method='highs')
print(res.status,res.message)
print("LP bound",-res.fun)
