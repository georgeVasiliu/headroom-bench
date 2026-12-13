import numpy as np
from math import gcd
N=650
sigma=np.zeros(N+1,dtype=np.int64)
for d in range(1,N+1):
    for m in range(d,N+1,d):
        sigma[m]+=d
print("diag sum",sigma[1:].sum())
# build c_ij
i=np.arange(1,N+1)
C=np.zeros((N,N))
for a in range(1,N+1):
    for b in range(1,N+1):
        if a==b: continue
        g=gcd(a,b)
        C[a-1,b-1]=min(a,b)*sigma[g]/g
A=np.diag(sigma[1:].astype(float))+C  # E = x^T A x with A symmetric offdiag = C? careful
# E = sum_i sigma_i + 2 sum_{i<j} c_ij x_i x_j  => matrix M with M_ii=sigma_i, M_ij=c_ij
M=np.diag(sigma[1:].astype(float))+C
w=np.linalg.eigvalsh(M)
print("eig min,max",w[0],w[-1])
print("N*lmin",N*w[0])
# random energies
rng=np.random.default_rng(1)
best=1e18
for _ in range(200):
    x=rng.choice([-1,1],N)
    e=x@M@x
    best=min(best,e)
print("random best",best, "score",int(1e9//best))
# sign of eigenvector of min eigenvalue
w2,V=np.linalg.eigh(M)
x=np.sign(V[:,0]); x[x==0]=1
print("eig sign round", x@M@x)
np.save('M.npy',M)
