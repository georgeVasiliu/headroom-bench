import numpy as np
N=650
A=np.zeros((N,N))
for d in range(1,N+1):
    K=N//d
    for m in range(1,K+1):
        idx=np.arange(1,m+1)*d-1
        A[np.ix_(idx,idx)]+=1
w,v=np.linalg.eigh(A)
print("min eig",w[:5])
print("max eig",w[-3:])
print("N*min",N*w[0])
x=v[:,0]
print("sum of x",x.sum())
r=np.sign(x); r[r==0]=1
E=r@A@r
print("rounded E",E)
# random rounding
best=1e18
for _ in range(2000):
    r=np.where(np.random.rand(N)< (1+x)/2,1,-1)
    E=r@A@r
    if E<best: best=E
print("rand round best",best)
