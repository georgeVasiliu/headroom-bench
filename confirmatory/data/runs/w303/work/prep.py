import numpy as np
N=650
# A_ij = sum_{d | gcd(i,j)} (L_d - max(i,j)/d + 1)
A=np.zeros((N,N),dtype=np.int64)
L=[0]*(N+1)
for d in range(1,N+1): L[d]=N//d
for i in range(1,N+1):
    for j in range(1,N+1):
        import math
        g=math.gcd(i,j)
        s=0
        for d in range(1,g+1):
            if g%d==0:
                s+= L[d] - max(i,j)//d + 1
        A[i-1,j-1]=s
np.save('A.npy',A)
def energy(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d-1,N,d):
            t+=x[i]
            E+=t*t
    return E
rng=np.random.default_rng(1)
for _ in range(3):
    x=rng.choice([-1,1],N)
    print(energy(x), x.astype(np.int64)@A@x.astype(np.int64))
