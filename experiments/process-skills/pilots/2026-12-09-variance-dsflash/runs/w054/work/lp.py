import numpy as np, pickle
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
trip=pickle.load(open('triples.pkl','rb'))
m=len(trip); V=529
rows=np.repeat(np.arange(m),3); cols=np.array(trip).ravel()
A=csr_matrix((np.ones(3*m),(rows,cols)),shape=(m,V))
res=linprog(-np.ones(V),A_ub=A,b_ub=2*np.ones(m),bounds=[(0,1)]*V,method='highs')
print(res.status,res.message,-res.fun)
