import numpy as np,time,random
from core import *
x=np.load('best_sturm.npy').astype(np.int64)
print('sturm E',E_of(x))
pd=per_d(x); o=sorted(range(1,N+1),key=lambda d:-pd[d-1])
print('top d',o[:10],[pd[d-1] for d in o[:10]])
g=A@x; x,g=descend(x,g)
print('after descend',int(x@g))
np.save('x_desc.npy',x)
