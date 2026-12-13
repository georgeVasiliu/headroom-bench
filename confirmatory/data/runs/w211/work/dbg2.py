import numpy as np
rng=np.random.default_rng(1)
n=8
B=rng.integers(0,5,(n,n)); B=(B+B.T)//2
x=rng.integers(0,2,n)*2-1
print("B",B); print("x",x)
print("E",x@B@x)
for i in range(n):
    y=x.copy(); y[i]=-y[i]
    print(i, y@B@y - x@B@x, -2*x[i]*(B[i]@x - B[i,i]*x[i]))
