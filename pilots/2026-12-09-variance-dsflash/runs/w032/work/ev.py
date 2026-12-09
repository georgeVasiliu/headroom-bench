import numpy as np
def ev(A):
    A=np.asarray(A,dtype=np.int64)
    s=np.unique(A[:,None]+A[None,:])
    p=np.unique(A[:,None]*A[None,:])
    return len(s),len(p)
def tot(A):
    s,p=ev(A); return s+p
