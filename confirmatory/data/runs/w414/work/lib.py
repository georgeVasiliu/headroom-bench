import numpy as np
from math import gcd
N=650

def energy_direct(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i-1]
            E+=t*t
    return E

def build_M():
    # indices 1..N stored at 0..N-1
    M=np.zeros((N,N),dtype=np.int64)
    D=0
    # for each d, add contribution to pairs of multiples
    for d in range(1,N+1):
        L=N//d
        D+=L*(L+1)//2
        # pair (a*d, b*d), a<b, coefficient (L-b+1)
        idx=np.arange(1,L+1)*d-1
        for b in range(2,L+1):
            coef=L-b+1
            M[idx[b-1],idx[:b-1]]+=coef
            M[idx[:b-1],idx[b-1]]+=coef
    return M,D

M,D=build_M()
def energy_M(x):
    x=np.asarray(x,dtype=np.int64)
    return int(D+ x@M@x)
