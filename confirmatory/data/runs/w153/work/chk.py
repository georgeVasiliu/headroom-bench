import numpy as np
from core import *
x=np.load('x_desc.npy')
pd=per_d(x); o=sorted(range(1,N+1),key=lambda d:-pd[d-1])
print('E',E_of(x),'top',[(d,pd[d-1]) for d in o[:12]])
print('sum small d',sum(pd[:20]))
viol=sum(1 for d in range(1,326) if x[2*d-1]!=-x[d-1])
print('doubling violations',viol,'of 325')
