import numpy as np, itertools
N=650
# build A
A=np.zeros((N+1,N+1),dtype=np.int64)
for d in range(1,N+1):
    n=N//d
    for i in range(1,n+1):
        # weight for pair (i,j): n-max(i,j)+1
        pass
# faster: for each d, add outer structure
for d in range(1,N+1):
    n=N//d
    idx=np.arange(1,n+1)*d
    # weight matrix W[i,j]=n-max(i,j)+1
    W=np.minimum.outer(np.arange(1,n+1),np.arange(1,n+1))
    W=(n+1)-W
    A[np.ix_(idx,idx)]+=W
A=A[1:,1:]
print("trace",np.trace(A), "sym", (A==A.T).all())
x=np.zeros(N,dtype=np.int64)
def E(x): return int(x@(A@x))
def directE(x):
    xx=np.concatenate(([0],x))
    tot=0
    for d in range(1,N+1):
        p=np.cumsum(xx[d::d])
        tot+=int((p*p).sum())
    return tot
# Liouville
lam=np.ones(N+1,dtype=np.int64)
for i in range(2,N+1):
    k=i;c=0
    p=2
    while p*p<=k:
        while k%p==0: k//=p;c+=1
        p+=1
    if k>1:c+=1
    lam[i]= -1 if c%2 else 1
xL=lam[1:]
print("liouville",E(xL),directE(xL))
rng=np.random.default_rng(1)
xr=rng.choice([-1,1],N)
print("random",E(xr),directE(xr))
alt=np.array([1 if i%2==1 else -1 for i in range(1,N+1)])
print("alt",E(alt),directE(alt))
ev=np.linalg.eigvalsh(A.astype(float))
print("lam_min",ev[0],"relax bound",ev[0]*N)
