import numpy as np, math
N=650
def buildA():
    A=np.zeros((N+1,N+1),dtype=np.int64)
    for d in range(1,N+1):
        M=N//d
        idx=np.arange(1,M+1)*d
        # contribution for j<l: M-l+1  (l is 1-based multiplier)
        C=np.zeros((M,M),dtype=np.int64)
        l=np.arange(1,M+1)
        v=M-l+1
        # C[j,l] = v[l] for j<l
        C[:]=v[None,:]
        np.fill_diagonal(C,0)
        C=np.triu(C,1)
        C=C+C.T
        A[np.ix_(idx,idx)]+=C
    return A
A=buildA()
np.save('A.npy',A)
tr=int(np.trace(A))
print("tr",tr)
def energy(x):  # x: 1..N array
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]
            E+=t*t
    return E
x=np.zeros(N+1,dtype=np.int64)
x[1:]=[1 if i%2 else -1 for i in range(1,N+1)]
q=tr+sum(2*A[i,k]*x[i]*x[k] for i in range(1,N+1) for k in range(i+1,N+1))
print("check", q, energy(x))
