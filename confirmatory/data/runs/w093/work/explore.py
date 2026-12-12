import numpy as np
N=650
def energy(x):
    x=np.asarray(x,dtype=np.int64)
    E=0
    for d in range(1,N+1):
        s=np.cumsum(x[d-1::d])
        E+=int((s*s).sum())
    return E
rng=np.random.default_rng(1)
best=None
for t in range(20):
    x=rng.integers(0,2,N)*2-1
    e=energy(x)
    if best is None or e<best[0]: best=(e,x)
print("random best E",best[0], "score",10**9//best[0])
# alternating
alt=np.array([1 if i%2==0 else -1 for i in range(N)])
print("alt E",energy(alt))
p4=np.array([1,1,-1,-1][i%4] for i in range(N)) if False else np.array([[1,1,-1,-1][i%4] for i in range(N)])
print("p4 E",energy(p4))
# build C matrix
A=np.zeros((N,N))
for d in range(1,N+1):
    idx=np.arange(d,N+1,d)
    A[idx-1,d-1]=1
C=A.T@A
print("C shape",C.shape, "C[0,0]",C[0,0])
w=np.linalg.eigvalsh(C)
print("eigs min",w[:6], "max",w[-3:])
print("LB", w[0]*N)
