import numpy as np
N=650
A=np.zeros((N+1,N+1),dtype=np.int64)
for d in range(1,N+1):
    idx=list(range(d,N+1,d)); L=len(idx)
    # contribution: for positions a,b (1..L): (L-max(a,b)+1)
    for a in range(1,L+1):
        for b in range(1,L+1):
            A[idx[a-1],idx[b-1]] += L-max(a,b)+1
print("diag", A[1,1], A[2,2], A[650,650])
Af=A[1:,1:].astype(float)
w=np.linalg.eigvalsh(Af)
print("eig min/max", w[0], w[-1], "N*lmin", N*w[0])
np.save("A.npy", A)
# quick greedy local search from random
def energy(x):
    s=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i-1]
            s+=t*t
    return s
def descend(x):
    x=x.copy()
    while True:
        h=x@Af  # includes diag
        dk=-4*x*h+4*np.diag(Af)
        k=np.argmin(dk)
        if dk[k]<0: x[k]=-x[k]
        else: return x
best=None
for t in range(5):
    x=np.random.choice([-1.0,1.0],N)
    x=descend(x); e=energy(x.astype(int))
    print("run",t,"E",e)
    if best is None or e<best[0]: best=(e,x.copy())
print("best",best[0])
