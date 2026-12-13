import numpy as np, time
N=650
A=np.load('A.npy'); Af=A.astype(np.float64); diag=np.diag(Af).copy()
def E(x): return int(x.astype(np.int64)@(A@x.astype(np.int64)))
def descent(x,maxit=10**7):
    x=x.astype(np.float64).copy(); y=Af@x
    while True:
        d=-4*x*y+4*diag
        k=int(np.argmin(d))
        if d[k]>=0: break
        y-=2*x[k]*Af[:,k]; x[k]=-x[k]
    return x
tm=np.array([1.0 if bin(i).count('1')%2==0 else -1.0 for i in range(N)])
xt=descent(tm); print("descent from TM:",E(xt))
rng=np.random.default_rng(3)
t=time.time(); best=(10**18,None)
for trial in range(300):
    x=descent(rng.choice([-1.0,1.0],N))
    e=E(x)
    if e<best[0]: best=(e,x.copy())
print("300 random descents best",best[0],"time",time.time()-t)
np.save('best2.npy',best[1])
xx=np.concatenate(([0],best[1].astype(int)))
print([ (d,int((np.cumsum(xx[d::d])**2).sum())) for d in range(1,16)])
