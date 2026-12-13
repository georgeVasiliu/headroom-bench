import numpy as np, itertools
N=650
M=np.zeros((N,N))
for d in range(1,N+1):
    L=N//d
    k=np.arange(1,L+1)
    B=(L+1)-np.maximum.outer(k,k)
    idx=d*k-1
    M[np.ix_(idx,idx)]+=B
np.save('M.npy',M)
w,V=np.linalg.eigh(M)
print("eig min",w[:5])
print("lower bound from eig", w[0]*N)
# check on alternating / thuemorse
def energy(x):
    x=np.asarray(x,dtype=float)
    return x@M@x
print("alt",energy([(-1)**i for i in range(1,N+1)]))
print("diag sum", np.trace(M))
