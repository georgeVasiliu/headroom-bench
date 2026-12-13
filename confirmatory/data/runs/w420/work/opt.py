import numpy as np, sys, time
N=650
# build A
A=np.zeros((N,N),dtype=np.int64)
for d in range(1,N+1):
    L=N//d
    idx=np.arange(1,L+1)*d   # positions (1-based) d,2d,...,Ld
    for a in range(L):
        i=idx[a]
        # contribution to A[i-1, j-1] for j=idx[b]
        for b in range(L):
            j=idx[b]
            A[i-1,j-1]+= L-max(a,b)
# check symmetry
assert (A==A.T).all()
def energy_np(x):
    tot=0
    for d in range(1,N+1):
        cs=np.cumsum(x[d-1::d]); tot+=int(np.sum(cs*cs))
    return tot
rng=np.random.default_rng(1)
x=rng.choice(np.array([-1,1],dtype=np.int64),N)
print("check", energy_np(x), int(x@(A@x)))
np.save('A.npy',A)
