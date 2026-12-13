import numpy as np
N=650

A=np.zeros((N+1,N+1))
for d in range(1,N+1):
    m=N//d
    idx=np.arange(d,N+1,d)   # indices d,2d,...,md
    a=np.arange(1,m+1)
    # weight M - max(a,b)+1
    W=m-np.maximum.outer(a,a)+1
    A[np.ix_(idx,idx)]+=W
A=A[1:,1:]
# check E
x=np.array([1 if c=='+' else -1 for c in open('arch_best.txt').read() if c in '+-'],float)
print("E from A:",x@A@x)
w,V=np.linalg.eigh(A)
print("smallest eigvals:",w[:8])
print("650*lam:",650*w[0])
np.save('A.npy',A)
np.save('V.npy',V)
np.save('w.npy',w)
