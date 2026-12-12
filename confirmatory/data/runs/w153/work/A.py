import numpy as np
N=650
A=np.zeros((N,N),dtype=np.int64)
for d in range(1,N+1):
    nd=N//d
    w=np.arange(nd,0,-1,dtype=np.int64)
    idx=d*np.arange(1,nd+1)-1
    A[np.ix_(idx,idx)]+=np.minimum.outer(w,w)
np.save('A.npy',A)
print(A.max(),A.min(),np.diag(A)[:10])
def E_of(x):
    x=np.asarray(x,dtype=np.int64)
    return int(x@A@x)
def per_d(x):
    out=[]
    for d in range(1,N+1):
        s=np.cumsum(x[d-1::d]); out.append(int((s*s).sum()))
    return out
thue=np.array([1 if bin(i).count('1')%2==0 else -1 for i in range(N)],dtype=np.int64)
print(E_of(thue), sum(per_d(thue)))
pd=per_d(thue)
o=sorted(range(1,N+1),key=lambda d:-pd[d-1])
print(o[:25]); print([pd[d-1] for d in o[:25]])
print("sum d=1..10", sum(pd[:10]))
