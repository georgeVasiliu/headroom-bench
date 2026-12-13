import numpy as np
N=650
W=np.load('W.npy'); Wd=np.diag(W).copy()
def descent(x):
    x=x.copy(); g=W@x-Wd*x
    while True:
        delta=-4*x*g
        k=int(np.argmin(delta))
        if delta[k]>=0: break
        x[k]=-x[k]; g=g+2*W[:,k]*x[k]; g[k]=0
    return x,int(x@W@x)
f=np.load('best_mult.npy')
x=descent(f); print("descend from mult:",x[1])
# check that f is indeed multiplicative
spf=np.zeros(N+1,dtype=np.int64)
for i in range(2,N+1):
    if spf[i]==0:
        for j in range(i,N+1,i):
            if spf[j]==0: spf[j]=i
ok=all(f[n]==f[n//spf[n]]*f[spf[n]] for n in range(2,N+1)); print("multiplicative:",ok)
print(''.join('+' if v>0 else '-' for v in f[1:]))
