import numpy as np
from scipy.optimize import linprog
caps=np.array([576,552,552,529],float)  # A=(0,0) B=(0,1) C=(1,0) D=(1,1)
V=[(3,3,0,1),(3,3,1,0),(3,1,3,0),(3,0,3,1),(1,3,0,3),(0,3,1,3),(1,0,3,3),(0,1,3,3)]
A=np.array(V,float).T   # 4 x 8
res=linprog(-np.ones(8),A_ub=A,b_ub=caps,bounds=[(0,None)]*8,method='highs')
print("LP bound from 4-class structure:",-res.fun)
print("multiplicities:",np.round(res.x,3))
