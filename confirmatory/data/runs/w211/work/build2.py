import numpy as np
N=650
A=np.zeros((N+1,N+1),dtype=np.int64)
for d in range(1,N+1):
    M=N//d
    idx=np.arange(1,M+1)*d
    C=np.zeros((M,M),dtype=np.int64)
    l=np.arange(1,M+1); v=M-l+1
    C[:]=v[None,:]
    C=np.triu(C,0)          # includes diagonal j==l: M-j+1
    C=C+C.T
    np.fill_diagonal(C, np.diag(C)//2)
    A[np.ix_(idx,idx)]+=C
np.save('A.npy',A)
print("tr",np.trace(A))
def energy(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]; E+=t*t
    return E
x=np.zeros(N+1,dtype=np.int64); x[1:]=[1 if i%2 else -1 for i in range(1,N+1)]
print("check", x@A@x, energy(x))
print("sym", (A==A.T).all())
