import numpy as np
N=650
A=np.load('A.npy').astype(np.float64)
s=open('best.txt').read().strip()
x=np.array([1 if c=='+' else -1 for c in s],dtype=np.int64)
def per_d(x):
    return [int((np.cumsum(x[d-1::d])**2).sum()) for d in range(1,N+1)]
pd=per_d(x); o=sorted(range(1,N+1),key=lambda d:-pd[d-1])
print('E',int(x@A@x))
print('top',[(d,pd[d-1]) for d in o[:15]])
print('viol doubling',sum(1 for d in range(1,326) if x[2*d-1]!=-x[d-1]))
w,v=np.linalg.eigh(A)
print('eig lowest',w[:6],'LB',650*w[0])
for k in range(3):
    y=np.where(v[:,k]>=0,1,-1).astype(np.int64)
    print('eiground',k,int(y@A@y))
np.save('x_best.npy',x)
