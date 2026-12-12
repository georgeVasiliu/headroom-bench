import numpy as np
N=650
K=np.zeros((N,N),dtype=np.int64)
for d in range(1,N+1):
    L=N//d; idx=np.arange(d,N+1,d); k=idx//d
    K[np.ix_(idx-1,idx-1)]+=L-np.maximum.outer(k,k)+1
Kd=K.diagonal().copy()
rng=np.random.default_rng(7)
best=None
res=[]
for trial in range(6):
    x=(rng.integers(0,2,N)*2-1).astype(np.int64)
    g=K@x; E=int(x@g)
    while True:
        delta=-2*x*g+2*Kd
        i=int(np.argmin(delta))
        if delta[i]>=0: break
        E+=int(delta[i]); xi=x[i]; g-=2*xi*K[:,i]; x[i]=-xi
    res.append(E)
    print(trial,E,flush=True)
print("best",min(res))
