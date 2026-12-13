import numpy as np,time,math
N=650
A=np.load('A.npy').astype(np.float64)
Af=A
def Ef(x):
    x=np.asarray(x,dtype=np.float64)
    return float(x@(Af@x))
x=np.array([1.0,-1.0]*325)
t=time.time()
for _ in range(2000): Ef(x)
print('per eval us',(time.time()-t)/2000*1e6)
# check accuracy vs exact
import core
print(Ef(x), core.E_of(x))
