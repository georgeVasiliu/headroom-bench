import numpy as np, json, time
from scipy.sparse import coo_matrix
from scipy.optimize import linprog
edges=json.load(open('edges.json'))
ne=len(edges)
rows=[e for e in range(ne) for _ in range(3)]
cols=[v for e in edges for v in e]
A=coo_matrix((np.ones(3*ne),(rows,cols)),shape=(ne,529)).tocsr()
print("nnz",A.nnz,"max",A.max())
x=0.5*np.ones(529); print("max edge sum",(A@x).max())
t0=time.time()
res=linprog(-np.ones(529),A_ub=A,b_ub=np.full(ne,2.0),bounds=(0,1),method='highs')
print("LP obj",-res.fun,"time",time.time()-t0)
np.save('lp_x.npy',res.x)
