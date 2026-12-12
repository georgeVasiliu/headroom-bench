import numpy as np, time
N=650
A=np.load('A.npy')
Af=A.astype(np.float64)
diag=np.diag(Af).copy()
def E(x): return int(x@(A@x))
def descent(x,maxit=200000):
    y=Af@x
    for it in range(maxit):
        d=-4*x*y+4*diag
        k=int(np.argmin(d))
        if d[k]>=0: break
        y-=2*x[k]*Af[:,k]
        x[k]=-x[k]
    return x
rng=np.random.default_rng(7)
t=time.time()
best=None
for trial in range(20):
    x=rng.choice([-1.0,1.0],N)
    x=descent(x)
    e=E(x.astype(np.int64))
    if best is None or e<best[0]: best=(e,x.copy())
print("best greedy",best[0], "score",10**9//best[0], "time",time.time()-t)
ev,evec=np.linalg.eigh(Af)
for i in range(5):
    v=evec[:,i]
    for s in range(3):
        x=np.sign(v+rng.normal(0,0.5,N))
        x=x+ (x==0)
        x=descent(x)
        print("eig",i,s,E(x.astype(np.int64)))
np.save('bestgreedy.npy',best[1])
