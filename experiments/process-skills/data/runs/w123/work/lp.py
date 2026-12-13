import numpy as np, pickle, scipy.sparse as sp
from scipy.optimize import linprog
A,plist=pickle.load(open('model.pkl','rb'))
m=A.shape[1]
c=-np.ones(m)
res=linprog(c,A_ub=A,b_ub=np.ones(A.shape[0]),bounds=(0,1),method='highs')
print(res.status,res.message)
print("LP bound",-res.fun)
