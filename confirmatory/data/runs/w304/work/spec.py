import numpy as np
N=650
A=np.load('A.npy')
w=np.linalg.eigvalsh(A)
print("eigs min 10:",w[:10])
print("eigs max:",w[-3:])
print("trace",w.sum())
x=np.load('x_rand.npy')
print("E",int(x@A@x))
# per-d contributions
for d in list(range(1,21))+[32,64,100,325,650]:
    t=0;e=0
    for i in range(d,N+1,d):
        t+=int(x[i]); e+=t*t
    print(d, N//d, e)
