import numpy as np
def score(A):
    A=np.asarray(A,dtype=np.int64)
    s=np.unique(A[:,None]+A[None,:]).size
    p=np.unique(A[:,None]*A[None,:]).size
    return int(s),int(p)
def oddpart(n):
    while n%2==0: n//=2
    return n
