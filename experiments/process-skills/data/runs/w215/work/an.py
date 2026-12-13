import numpy as np, time
N=650
W=np.load('W.npy'); Wd=np.diag(W).copy()
def descent(x):
    x=x.copy(); g=W@x-Wd*x
    while True:
        delta=-4*x*g
        k=int(np.argmin(delta))
        if delta[k]>=0: break
        x[k]=-x[k]
        g=g+2*W[:,k]*x[k]; g[k]=0
    return x,int(x@W@x)
rng=np.random.default_rng(1)
t0=time.time(); best=None; hist=[]
for t in range(500):
    x=rng.choice([-1,1],size=N+1).astype(np.int64); x[0]=0
    x,e=descent(x); hist.append(e)
    if best is None or e<best[0]: best=(e,x.copy())
print("time",time.time()-t0,"best",best[0])
hist=np.array(hist); print("min",hist.min(),"median",np.median(hist),"mean",hist.mean())
x=best[1]
print(''.join('+' if v>0 else '-' for v in x[1:]))
# per-d contributions
for d in [1,2,3,4,5,6,7,8,9,10,12,16,20]:
    t=0;c=0
    for i in range(d,N+1,d):
        t+=x[i]; c+=t*t
    print(d,c)
