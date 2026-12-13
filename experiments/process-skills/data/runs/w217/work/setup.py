import numpy as np
N=650
# build A
A=np.zeros((N+1,N+1),dtype=np.int64)
# A_ij = sum_{d | gcd(i,j)} max(0, N//d - max(i,j)//d + 1)
for d in range(1,N+1):
    idx=np.arange(d,N+1,d)
    nd=N//d
    # for i,j in idx: contribution max(0, nd - max(i,j)//d +1) = nd - max(i//d,j//d)+1
    q=idx//d  # 1..nd
    M=np.maximum.outer(q,q)
    A[np.ix_(idx,idx)] += (nd-M+1)
np.save('A.npy',A)
print(A.shape, A[1,1], A.diagonal()[:10])
# check by comparing E for random x
import numpy as np
x=np.random.default_rng(5).choice([-1,1],N+1).astype(np.int64); x[0]=0
E=x@A@x
# brute
def Eb(x):
    tot=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i];tot+=t*t
    return tot
print(E,Eb(x))
