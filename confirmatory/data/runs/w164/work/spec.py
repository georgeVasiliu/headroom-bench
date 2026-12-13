import numpy as np
N=650
rows=[]
for d in range(1,N+1):
    L=N//d
    for m in range(1,L+1):
        r=np.zeros(N)
        r[d-1::d][:m]=1.0
        rows.append(r)
A=np.array(rows)
print("A",A.shape)
W=A.T@A
w,V=np.linalg.eigh(W)
print("eigmin..5",w[:5])
print("650*lam_min =",650*w[0])
v=V[:,0]
print("v stats: max",v.max(),"min",v.min())
# rounding heuristics
x=np.sign(v)
def E(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d-1,N,d):
            t+=x[i];E+=t*t
    return E
print("round sign E=",E(x))
# best threshold among shifts
best=None
for thr in np.percentile(v,np.arange(0,101,2)):
    xx=np.where(v>thr,1,-1)
    e=E(xx)
    if best is None or e<best[0]: best=(e,thr)
print("best thr",best)
np.save('vmin.npy',v)
