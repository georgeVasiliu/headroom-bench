import numpy as np, pickle, time
from scipy.sparse import csr_matrix
from scipy.optimize import linprog
N=47
pl=pickle.load(open('pl.pkl','rb')); n=len(pl)
rows=[];cols=[]
for j,cells in enumerate(pl):
    for c in cells: rows.append(c);cols.append(j)
A=csr_matrix((np.ones(len(rows),dtype=float),(rows,cols)),shape=(N*N,n))
t=time.time()
res=linprog(-np.ones(n),A_ub=A,b_ub=np.ones(N*N),bounds=(0,1),method='highs')
print("LP bound",-res.fun,"time",time.time()-t)
from scipy.sparse import save_npz
save_npz('A.npz',A)
